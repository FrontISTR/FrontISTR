!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------

module hecmw_solver_iterative
contains
  !
  !C***
  !C*** hecmw_solve_nn
  !C***
  !
  subroutine hecmw_solve_iterative (hecMESH, hecMAT)

    use hecmw_util
    use hecmw_solver_CG
    use hecmw_solver_PipeCG
    use hecmw_solver_GroppCG
    use hecmw_solver_BiCGSTAB
    use hecmw_solver_GMRES
    use hecmw_solver_GMRESR
    use hecmw_solver_GMRESREN
    use hecmw_solver_GPBiCG
    use hecmw_solver_CR
    use m_hecmw_solve_error
    use hecmw_solver_las
    use hecmw_precond
    use hecmw_matrix_misc
    use hecmw_solver_misc

    implicit none

    type (hecmwST_matrix), target :: hecMAT
    type (hecmwST_local_mesh) :: hecMESH

    integer(kind=kint) :: error
    integer(kind=kint) :: ITER, METHOD, PRECOND, NSET, METHOD2, METHOD_SYM
    integer(kind=kint) :: iterPREmax
    integer(kind=kint) :: ITERlog, TIMElog
    real(kind=kreal)   :: RESID, SIGMA_DIAG, THRESH, FILTER, resid2
    real(kind=kreal)   :: TIME_setup, TIME_comm, TIME_sol, TR
    real(kind=kreal)   :: time_Ax, time_precond

    integer(kind=kint) :: NREST, NCOLOR_IN
    real(kind=kreal)   :: OMEGA

    integer(kind=kint) :: auto_sigma_diag
    real(kind=kreal), allocatable :: X0(:)

    ! a solve with a reused preconditioner is cut off after this many times the iterations of the solve
    ! that set it up. It must exceed the growth without a stale preconditioner: up to 2.7 times in a
    ! frictional contact (tutorial/10_contact_2tubes), as the first Newton iteration converges faster
    integer(kind=kint), parameter :: CUTOFF_FACTOR = 4
    integer(kind=kint) :: nrecycle0, maxit0, maxit_first, niter_setup
    logical :: reused, setup_now, by_method_sym
    character(len=64) :: reason
    logical, save :: warned_unsymmetric = .false., warned_no_precond = .false.

    !C PARAMETERs
    ITER      = hecmw_mat_get_iter(hecMAT)
    METHOD    = hecmw_mat_get_method(hecMAT)
    METHOD2   = hecmw_mat_get_method2(hecMAT)
    METHOD_SYM= hecmw_mat_get_method_sym(hecMAT)
    PRECOND   = hecmw_mat_get_precond(hecMAT)
    NSET      = hecmw_mat_get_nset(hecMAT)
    iterPREmax= hecmw_mat_get_iterpremax(hecMAT)
    NREST     = hecmw_mat_get_nrest(hecMAT)
    ITERlog   = hecmw_mat_get_iterlog(hecMAT)
    TIMElog   = hecmw_mat_get_timelog(hecMAT)
    TIME_setup= 0.d0
    TIME_comm = 0.d0
    TIME_sol  = 0.d0
    RESID     = hecmw_mat_get_resid(hecMAT)
    SIGMA_DIAG= hecmw_mat_get_sigma_diag(hecMAT)
    THRESH    = hecmw_mat_get_thresh(hecMAT)
    FILTER    = hecmw_mat_get_filter(hecMAT)
    if (SIGMA_DIAG.lt.0.d0) then
      auto_sigma_diag= 1
      SIGMA_DIAG= 1.d0
    else
      auto_sigma_diag= 0
    endif

    ! the control file reaches Iarray and Rarray without passing through the setters, so the
    ! ranges that they enforce have to be applied here as well
    NCOLOR_IN = hecmw_mat_get_ncolor_in(hecMAT)
    call hecmw_mat_set_ncolor_in(hecMAT, NCOLOR_IN)
    OMEGA     = hecmw_mat_get_omega(hecMAT)
    call hecmw_mat_set_omega(hecMAT, OMEGA)
    if (auto_sigma_diag.eq.0) call hecmw_mat_set_sigma_diag(hecMAT, SIGMA_DIAG)

    !C ERROR CHECK
    call hecmw_solve_check_zerodiag(hecMESH, hecMAT) !C-- ZERO DIAGONAL component

    if (iterPREmax <= 0 .and. .not. warned_no_precond) then
      call hecmw_solve_error(hecMESH, HECMW_SOLVER_ERROR_NO_PRECOND)
      warned_no_precond = .true.
    endif

    ! the caller judges the symmetry, the same on all ranks. It is kept as it is for the solves that follow,
    ! whatever method is used here
    if (.not. hecMAT%symmetric .and. .not. warned_unsymmetric .and. &
         (METHOD==1 .or. METHOD==7 .or. METHOD==8 .or. METHOD==9)) then
      call hecmw_solve_error(hecMESH, HECMW_SOLVER_ERROR_UNSYM_MAT)
      warned_unsymmetric = .true.
    endif
    by_method_sym = hecMAT%symmetric .and. METHOD_SYM > 0 .and. METHOD_SYM /= METHOD
    if (by_method_sym) METHOD = METHOD_SYM

    !C-- RECYCLE SETTING OF PRECONDITIONER
    nrecycle0 = hecmw_mat_get_nrecycle_precond(hecMAT)
    call hecmw_mat_recycle_precond_setting(hecMAT)
    ! a preconditioner built at every solve never lowers Iarray(98), so no reuse is counted for it
    reused = hecmw_mat_get_nrecycle_precond(hecMAT) > nrecycle0
    setup_now = hecmw_mat_get_flag_numfact(hecMAT) >= 1 .or. hecmw_mat_get_flag_symbfact(hecMAT) >= 1
    maxit0 = hecmw_mat_get_iter(hecMAT)
    maxit_first = maxit0
    niter_setup = hecmw_mat_get_niter_precond_setup(hecMAT)
    if (reused .and. niter_setup > 0) maxit_first = min(maxit0, CUTOFF_FACTOR*niter_setup)
    call hecmw_mat_set_iter(hecMAT, maxit_first)

    !C ITERATIVE solver
    error=0
    ! retries start again from this initial guess; the solution of a diverged attempt can be far off
    allocate(X0(size(hecMAT%X)))
    X0(:) = hecMAT%X(:)
    !! Auto Sigma_diag loop
    do
      call hecmw_mat_set_flag_converged(hecMAT, 0)
      call hecmw_mat_set_flag_diverged(hecMAT, 0)
      if (auto_sigma_diag.eq.1) call hecmw_mat_set_sigma_diag(hecMAT, SIGMA_DIAG)

      call hecmw_matvec_clear_timer()
      call hecmw_precond_clear_timer()
      call hecmw_solve_iterative_printmsg(hecMESH,hecMAT,METHOD)

      select case(METHOD)
        case (1)  !--CG
          call hecmw_solve_CG( hecMESH, hecMAT, ITER, RESID, error, TIME_setup, TIME_sol, TIME_comm )
        case (2)  !--BiCGSTAB
          call hecmw_solve_BiCGSTAB( hecMESH,hecMAT, ITER, RESID, error,TIME_setup, TIME_sol, TIME_comm )
        case (3)  !--GMRES
          call hecmw_solve_GMRES( hecMESH,hecMAT, ITER, RESID, error, TIME_setup, TIME_sol, TIME_comm )
        case (4)  !--GPBiCG
          call hecmw_solve_GPBiCG( hecMESH,hecMAT, ITER, RESID, error, TIME_setup, TIME_sol, TIME_comm )
        case (5)  !--GMRESR
          call hecmw_solve_GMRESR( hecMESH,hecMAT, ITER, RESID, error, TIME_setup, TIME_sol, TIME_comm )
        case (6)  !--GMRESREN
          call hecmw_solve_GMRESREN( hecMESH,hecMAT, ITER, RESID, error, TIME_setup, TIME_sol, TIME_comm )
        case (7)  !--CR
          call hecmw_solve_CR( hecMESH, hecMAT, ITER, RESID, error, TIME_setup, TIME_sol, TIME_comm )
        case (8)  !--PipeCG
          call hecmw_solve_PipeCG( hecMESH, hecMAT, ITER, RESID, error, TIME_setup, TIME_sol, TIME_comm )
        case (9)  !--GroppCG
          call hecmw_solve_GroppCG( hecMESH, hecMAT, ITER, RESID, error, TIME_setup, TIME_sol, TIME_comm )
        case default
          error = HECMW_SOLVER_ERROR_INCONS_PC  !!未定義なMETHOD!!
          call hecmw_solve_error (hecMESH, error)
      end select
      call hecmw_mat_set_iter(hecMAT, maxit0)

      ! a reused preconditioner that did not bring convergence is set up again from the current matrix, once,
      ! before the remedies below. ITER and error are the same on all ranks, and so is the decision
      if (reused .and. (error==HECMW_SOLVER_ERROR_NOCONV_MAXIT .or. error==HECMW_SOLVER_ERROR_DIVERGE_PC &
           .or. error==HECMW_SOLVER_ERROR_DIVERGE_NAN)) then
        if (error==HECMW_SOLVER_ERROR_NOCONV_MAXIT .and. maxit_first < maxit0) then
          write(reason,'(a,i0,a)') 'more than ', CUTOFF_FACTOR, ' times the iterations when it was set up'
        elseif (error==HECMW_SOLVER_ERROR_NOCONV_MAXIT) then
          reason = 'maximum number of iterations'
        elseif (error==HECMW_SOLVER_ERROR_DIVERGE_PC) then
          reason = 'indefinite preconditioner'
        else
          reason = 'NaN'
        endif
        ! a solver that ran through its loop reports one more than the iterations done
        if (hecMESH%my_rank.eq.0) write(*,'(a,i0,3a)') '### reused preconditioner set up again after ', &
             min(ITER, maxit_first), ' iterations (', trim(reason), ') and solved again'
        reused = .false.
        setup_now = .true.
        call hecmw_mat_set_flag_numfact(hecMAT, 1)
        call hecmw_mat_reset_nrecycle_precond(hecMAT)
        hecMAT%X(:) = X0(:)
        cycle
      endif

      if (error==HECMW_SOLVER_ERROR_DIVERGE_PC .or. error==HECMW_SOLVER_ERROR_DIVERGE_MAT &
           .or. error==HECMW_SOLVER_ERROR_DIVERGE_NAN) then
        call hecmw_mat_set_flag_diverged(hecMAT, 1)
        ! only the first attempt is cut off
        maxit_first = maxit0
        if ((PRECOND>=10 .and. PRECOND<20) .and. iterPREmax>0 .and. auto_sigma_diag==1 .and. SIGMA_DIAG<2.d0) then
          SIGMA_DIAG = SIGMA_DIAG + 0.1
          if (hecMESH%my_rank.eq.0) write(*,*) 'Increasing SIGMA_DIAG to', SIGMA_DIAG
          ! a preconditioner already set up is reused unless numerical setup is requested
          call hecmw_mat_set_flag_numfact(hecMAT, 1)
          reused = .false.
          hecMAT%X(:) = X0(:)
          cycle
        elseif (by_method_sym .or. ((METHOD==1 .or. METHOD==8 .or. METHOD==9) .and. METHOD2>1)) then
          if (auto_sigma_diag.eq.1) then
            SIGMA_DIAG = 1.0
            if (PRECOND>=10 .and. PRECOND<20) call hecmw_mat_set_flag_numfact(hecMAT, 1)
          endif
          if (by_method_sym) then
            ! a symmetric matrix can still be indefinite, which METHOD may be able to solve
            METHOD = hecmw_mat_get_method(hecMAT)
            by_method_sym = .false.
          else
            METHOD = METHOD2
            ! switch only once: METHOD2 may itself be PipeCG or GroppCG
            METHOD2 = 0
          endif
          hecMAT%X(:) = X0(:)
          cycle
        endif
      endif

      if (auto_sigma_diag.eq.1) call hecmw_mat_set_sigma_diag(hecMAT, -1.d0)
      exit
    enddo
    deallocate(X0)
    if (setup_now) call hecmw_mat_set_niter_precond_setup(hecMAT, ITER)

    if (error.ne.0) then
      call hecmw_solve_error (hecMESH, error)
    endif

    ! the residual is computed with the arrays merged by hecmw_mat_integrate, as in the solver, so that a solution
    ! accepted there is not rejected here by rounding; with SCALING on, the solver judged the scaled system, whose
    ! residual cannot be computed again without rounding after the system is scaled back
    if (hecmw_mat_get_scaling(hecMAT) == 0) then
      resid2 = hecmw_rel_resid_L2(hecMESH,hecMAT)
    else
      resid2 = RESID
    endif

    ! once the merged arrays are gone, matvec (direct solvers, assembly, contact) uses the separate blocks
    if (associated(hecMAT%A)) deallocate(hecMAT%A)
    if (associated(hecMAT%indexA)) deallocate(hecMAT%indexA)
    if (associated(hecMAT%itemA)) deallocate(hecMAT%itemA)

    if (hecMESH%my_rank.eq.0 .and. (ITERlog.eq.1 .or. TIMElog.ge.1)) then
      write(*,"(a,1pe12.5)")'### Relative residual =', resid2
    endif
    if (resid2 < hecmw_mat_get_resid(hecMAT)) call hecmw_mat_set_flag_converged(hecMAT, 1)

    time_Ax = hecmw_matvec_get_timer()
    time_precond = hecmw_precond_get_timer()

    if (hecMESH%my_rank.eq.0 .and. TIMElog.ge.1) then
      TR= (TIME_sol-TIME_comm)/(TIME_sol+1.d-24)*100.d0
      write (*,'(/a)')          '### summary of linear solver'
      write (*,'(i10,a, 1pe16.6)')      ITER, ' iterations  ', RESID
      write (*,'(a, 1pe16.6 )') '    set-up time      : ', TIME_setup
      write (*,'(a, 1pe16.6 )') '    solver time      : ', TIME_sol
      write (*,'(a, 1pe16.6 )') '    solver/comm time : ', TIME_comm
      write (*,'(a, 1pe16.6 )') '    solver/matvec    : ', time_Ax
      write (*,'(a, 1pe16.6 )') '    solver/precond   : ', time_precond
      if (ITER > 0) &
        write (*,'(a, 1pe16.6 )') '    solver/1 iter    : ', TIME_sol / ITER
      write (*,'(a, 1pe16.6/)') '    work ratio (%)   : ', TR
    endif

    call hecmw_output_flops(hecMESH, hecMAT, ITER, time_Ax)

  end subroutine hecmw_solve_iterative

  subroutine hecmw_output_flops(hecMESH, hecMAT, count_Ax, time_Ax)
    use hecmw_util
    use m_hecmw_comm_f
    use hecmw_matrix_misc
    use hecmw_solver_misc
    implicit none
    type (hecmwST_local_mesh) :: hecMESH
    type(hecmwST_matrix) :: hecMAT
    integer(kint) :: N, NP, NDOF, NPU, NPL, NZ
    integer(kint) :: base, i, count_Ax
    real(kreal) :: time_Ax, size_matrix, flop_matrix, size_vector, memory_size, tmp, num
    real(kreal) :: t_max, t_min, t_avg, t_sd
    character(2) :: SI(0:6) = ['  ',' K',' M',' G',' T',' P',' E']

    if(hecmw_mat_get_timelog(hecMAT) /= 2) return !> VERBOSE

    N = hecMAT%N
    NP = hecMAT%NP
    NDOF = hecMAT%NDOF
    NPU = hecMAT%indexU(N)
    NPL = hecMAT%indexL(N)
    NZ = N + NPU + NPL

    size_matrix = kreal*NZ*NDOF**2 & !> hecMAT%A
                + kint*(NPU+NPL) & !> hecMAT%item
                + kint*2*(N+1) !> hecMAT%index
    size_vector = kreal*N*NDOF & !> y
                + kreal*NP*NDOF !> x
    memory_size = size_matrix + size_vector
    flop_matrix = 2.0d0*NZ*NDOF**2 !> count operations of add and multiply

    call hecmw_allreduce_R1(hecMESH, memory_size, hecmw_sum)
    call hecmw_allreduce_R1(hecMESH, flop_matrix, hecmw_sum)

    base = 1000 ! or 1024
    num = memory_size
    i = int(log(num) / log(dble(base)))
    tmp = 1.0d0/base**i * num
    if(hecMESH%my_rank == 0)then
      write (*,"(a,f11.3,a,a)") "memory amount of coef. matrix: ", tmp, SI(i),"B"
    endif

    num = count_Ax*memory_size/time_Ax
    i = int(log(num) / log(dble(base)))
    tmp = 1.0d0/base**i * num
    call hecmw_time_statistics(hecMESH, tmp, t_max, t_min, t_avg, t_sd)
    if(hecMESH%my_rank == 0)then
      write(*,"(a,f11.3,a,a)") "matvec memory band width     : ", tmp, SI(i),"B/s"
      write(*,"(a,f11.3)") '  Max     :',t_max
      write(*,"(a,f11.3)") '  Min     :',t_min
      write(*,"(a,f11.3)") '  Avg     :',t_avg
      write(*,"(a,f11.3)") '  Std Dev :',t_sd
    endif

    num = count_Ax*flop_matrix/time_Ax
    i = int(log(num) / log(dble(base)))
    tmp = 1.0d0/base**i * num
    call hecmw_time_statistics(hecMESH, tmp, t_max, t_min, t_avg, t_sd)
    if(hecMESH%my_rank == 0)then
      write(*,"(a,f11.3,a,a)") "matvec FLOPs                 : ", tmp, SI(i),"FLOPs"
      write(*,"(a,f11.3)") '  Max     :',t_max
      write(*,"(a,f11.3)") '  Min     :',t_min
      write(*,"(a,f11.3)") '  Avg     :',t_avg
      write(*,"(a,f11.3)") '  Std Dev :',t_sd
    endif
  end subroutine hecmw_output_flops

  subroutine hecmw_solve_check_zerodiag (hecMESH, hecMAT)
    use hecmw_util
    use hecmw_matrix_misc
    use m_hecmw_solve_error
    use m_hecmw_comm_f
    implicit none
    type (hecmwST_local_mesh) :: hecMESH
    type (hecmwST_matrix), target :: hecMAT
    integer (kind=kint)::PRECOND,iterPREmax,i,j,error
    PRECOND   = hecmw_mat_get_precond(hecMAT)
    iterPREmax= hecmw_mat_get_iterpremax(hecMAT)
    !C
    !C-- ZERO DIAGONAL component
    error= 0
    do i= 1, hecMAT%N
      do j = 1, hecMAT%NDOF
        if (dabs(hecMAT%D(hecMAT%NDOF*hecMAT%NDOF*(i-1)+(j-1)*(hecMAT%NDOF+1)+1)).eq.0.d0) then
          error=HECMW_SOLVER_ERROR_ZERO_DIAG
        end if
      end do
    enddo

    call hecmw_allreduce_I1 (hecMESH, error, hecmw_max)
    if (error.ne.0 .and. (PRECOND.lt.10 .and. iterPREmax.gt.0)) then
      call hecmw_solve_error (hecMESH, error)
    endif

  end subroutine hecmw_solve_check_zerodiag

  function hecmw_solve_check_zerorhs (hecMESH, hecMAT)
    use hecmw_util
    use hecmw_matrix_misc
    use m_hecmw_solve_error
    use m_hecmw_comm_f
    implicit none
    type (hecmwST_local_mesh) :: hecMESH
    type (hecmwST_matrix), target :: hecMAT
    real(kind=kreal),    dimension(1) :: RHS
    integer (kind=kint)::PRECOND,iterPREmax,i,j,error
    logical :: hecmw_solve_check_zerorhs

    PRECOND   = hecmw_mat_get_precond(hecMAT)
    iterPREmax= hecmw_mat_get_iterpremax(hecMAT)
    !C
    !C-- ZERO RHS norm
    error= 0
    hecmw_solve_check_zerorhs = .false.

    RHS(1)= 0.d0
    do i= 1, hecMAT%N
      do j = 1, hecMAT%NDOF
        RHS(1)=RHS(1) + hecMAT%B(hecMAT%NDOF*(i-1)+j)**2
      end do
    enddo
    if (hecMESH%mpc%n_mpc > 0) then
      do i= 1, hecMESH%mpc%n_mpc
        RHS(1)= RHS(1) + hecMESH%mpc%mpc_const(i)**2
      enddo
    endif
    call hecmw_allreduce_R (hecMESH, RHS, 1, hecmw_sum)

    if (RHS(1).eq.0.d0) then
      error= HECMW_SOLVER_ERROR_ZERO_RHS
      call hecmw_solve_error (hecMESH, error)
      hecMAT%X(:)=0.d0
      hecmw_solve_check_zerorhs = .true.
    endif

  end function hecmw_solve_check_zerorhs

  subroutine hecmw_solve_iterative_printmsg (hecMESH, hecMAT, METHOD)
    use hecmw_util
    use hecmw_solver_misc
    use hecmw_matrix_misc

    implicit none
    type (hecmwST_local_mesh) :: hecMESH
    type (hecmwST_matrix), target :: hecMAT
    integer(kind=kint) :: METHOD
    integer(kind=kint) :: ITER, PRECOND, NSET, iterPREmax, NREST,NBFGS
    integer(kind=kint) :: ITERlog, TIMElog

    character(len=30) :: msg_precond
    character(len=30) :: msg_method

    ITER      = hecmw_mat_get_iter(hecMAT)
    ! METHOD    = hecmw_mat_get_method(hecMAT)
    PRECOND   = hecmw_mat_get_precond(hecMAT)
    NSET      = hecmw_mat_get_nset(hecMAT)
    iterPREmax= hecmw_mat_get_iterpremax(hecMAT)
    NREST     = hecmw_mat_get_nrest(hecMAT)
    NBFGS     = hecmw_mat_get_nbfgs(hecMAT)
    ITERlog= hecmw_mat_get_iterlog(hecMAT)
    TIMElog= hecmw_mat_get_timelog(hecMAT)

    select case(METHOD)
      case (1)  !--CG
        msg_method="CG"
      case (2)  !--BiCGSTAB
        msg_method="BiCGSTAB"
      case (3)  !--GMRES
        msg_method="GMRES"
      case (4)  !--GPBiCG
        msg_method="GPBiCG"
      case (5)  
        if (NBFGS==0) then
           msg_method="GMRESR"
        else
           msg_method="SUP-GMRESR"
        endif
      case (6)  
        msg_method="GMRESR-EN"
      case (7)  !--CR
        msg_method="CR"
      case (8)  !--PipeCG
        msg_method="PipeCG"
      case (9)  !--GroppCG
        msg_method="GroppCG"
      case default
        msg_method="Unlabeled"
    end select
    select case(PRECOND)
      case (1,2)
        msg_precond="SSOR"
      case (3)
        msg_precond="DIAG"
      case (5)
        msg_precond="ML"
      case (7)
        msg_precond="DirectMUMPS"
      case (10, 11, 12)
        write(msg_precond,"(a,i0,a)") "ILU(",PRECOND-10,")"
      case (20)
        msg_precond="SAINV"
      case (21)
        msg_precond="RIF"
      case (22)
        msg_precond="SAAMG"
      case default
        msg_precond="Unlabeled"
    end select
    if (iterPREmax <= 0) msg_precond="no preconditioning"   ! whatever PRECOND is
    if (hecMESH%my_rank.eq.0 .and. (ITERlog.eq.1 .or. TIMElog.ge.1)) then
      write (*,'(a,i0,a,i0,a,a,a,a,a,i0)') '### ',hecMAT%NDOF,'x',hecMAT%NDOF,' BLOCK ', &
        &   trim(msg_method),", ",trim(msg_precond),", ", iterPREmax
    end if
  end subroutine hecmw_solve_iterative_printmsg

end module hecmw_solver_iterative
