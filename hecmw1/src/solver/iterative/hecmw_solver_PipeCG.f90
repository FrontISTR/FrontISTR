!C
!C*** module hecmw_solver_PipeCG
!C
module hecmw_solver_PipeCG

  public :: hecmw_solve_PipeCG

contains
  !C
  !C*** Pipelined CG
  !C
  subroutine hecmw_solve_PipeCG( hecMESH, hecMAT, ITER, RESID, error, &
      &                          Tset, Tsol, Tcomm )

    use hecmw_util
    use m_hecmw_solve_error
    use m_hecmw_comm_f
    use hecmw_matrix_misc
    use hecmw_solver_misc
    use hecmw_solver_las
    use hecmw_solver_scaling
    use hecmw_precond
    use hecmw_jad_type
    use hecmw_estimate_condition

    implicit none

    type(hecmwST_local_mesh) :: hecMESH
    type(hecmwST_matrix) :: hecMAT
    integer(kind=kint), intent(inout) :: ITER, error
    real(kind=kreal), intent(inout) :: RESID, Tset, Tsol, Tcomm

    integer(kind=kint) :: N, NP, NDOF, NNDOF
    integer(kind=kint) :: my_rank
    integer(kind=kint) :: ITERlog, TIMElog
    real(kind=kreal), pointer :: B(:), X(:)

    real(kind=kreal), dimension(:,:), allocatable :: WW

    integer(kind=kint), parameter :: R  = 1
    integer(kind=kint), parameter :: U  = 2
    integer(kind=kint), parameter :: V  = 3
    integer(kind=kint), parameter :: Q  = 4
    integer(kind=kint), parameter :: P  = 5
    integer(kind=kint), parameter :: Z  = 6
    integer(kind=kint), parameter :: L  = 7
    integer(kind=kint), parameter :: M  = 8
    integer(kind=kint), parameter :: S  = 9
    integer(kind=kint), parameter :: WK = 10

    integer(kind=kint) :: MAXIT

    real(kind=kreal) :: TOL
    integer(kind=kint) :: i
    real(kind=kreal) :: S_TIME, S1_TIME, E_TIME, E1_TIME
    real(kind=kreal) :: START_TIME, END_TIME
    real(kind=kreal) :: BNRM2, DNRM2
    real(kind=kreal) :: ALPHA, ALPHA1, BETA
    real(kind=kreal) :: GAMMA, GAMMA1, DELTA, DENOM
    real(kind=kreal) :: CG(4)
    real(kind=kreal) :: t_max, t_min, t_avg, t_sd
    integer(kind=kint) :: ESTCOND
    real(kind=kreal), allocatable :: D(:), E(:)
    integer(kind=kint) :: n_indef_precond
    logical :: restart_p

    integer(kind=kint) :: N_ITER_RECOMPUTE_R
    integer(kind=kint), parameter :: N_ITER_RECOMPUTE_R_DEFAULT = 50
    !C----- a replaced {r} is not orthogonal to the old {p}, and near the attainable accuracy the iteration diverges if it keeps
    !C----- that {p}.  The periodic replacement restarts {p} only when {r} moved by more than this ratio: restarting earlier slows
    !C----- the iteration down
    real(kind=kreal), parameter :: RESTART_GAP_RATIO = 0.1d0

    call hecmw_barrier(hecMESH)
    S_TIME = HECMW_WTIME()

    N = hecMAT%N
    NP = hecMAT%NP
    NDOF = hecMAT%NDOF
    NNDOF = N * NDOF
    my_rank = hecMESH%my_rank
    X => hecMAT%X
    B => hecMAT%B

    ITERlog = hecmw_mat_get_iterlog(hecMAT)
    TIMElog = hecmw_mat_get_timelog(hecMAT)
    MAXIT = hecmw_mat_get_iter(hecMAT)
    TOL = hecmw_mat_get_resid(hecMAT)
    ESTCOND = hecmw_mat_get_estcond(hecMAT)

    N_ITER_RECOMPUTE_R = hecmw_mat_get_recompute_residual( hecMAT )
    if (N_ITER_RECOMPUTE_R == 0) N_ITER_RECOMPUTE_R = N_ITER_RECOMPUTE_R_DEFAULT
    !C----- negative: never recompute periodically.  i stops at MAXIT, so mod() below is never 0
    if (N_ITER_RECOMPUTE_R < 0) N_ITER_RECOMPUTE_R = MAXIT + 1

    error = 0
    ITER = 0
    n_indef_precond = 0
    restart_p = .false.
    CG(4) = 0.0d0
    GAMMA1 = 1.0d0
    ALPHA1 = 1.0d0

    allocate(WW(NDOF*NP, 10))
    WW = 0.0d0

    call hecmw_solver_scaling_fw(hecMESH, hecMAT, Tcomm)
    call hecmw_mat_integrate(hecMAT)

    if (hecmw_mat_get_usejad(hecMAT).ne.0) then
      call hecmw_JAD_INIT(hecMAT)
    endif

    if (ESTCOND /= 0 .and. hecMESH%my_rank == 0) then
      allocate(D(MAXIT), E(MAXIT-1))
    endif

    call hecmw_precond_setup(hecMAT, hecMESH, 1)

    call hecmw_matresid(hecMESH, hecMAT, X, B, WW(:,R), Tcomm)
    call hecmw_InnerProduct_R(hecMESH, NDOF, B, B, BNRM2, Tcomm)
    if (BNRM2.eq.0.0d0) then
      MAXIT = 0
      RESID = 0.0d0
      X = 0.0d0
    else
      call hecmw_precond_apply(hecMESH, hecMAT, WW(:,R), WW(:,U), WW(:,WK), Tcomm)
      call hecmw_matvec(hecMESH, hecMAT, WW(:,U), WW(:,V), Tcomm)
    endif

    E_TIME = HECMW_WTIME()
    if (TIMElog.eq.2) then
      call hecmw_time_statistics(hecMESH, E_TIME-S_TIME, t_max, t_min, t_avg, t_sd)
      if (hecMESH%my_rank.eq.0) then
        write(*,*) 'Time solver setup'
        write(*,*) '  Max     :', t_max
        write(*,*) '  Min     :', t_min
        write(*,*) '  Avg     :', t_avg
        write(*,*) '  Std Dev :', t_sd
      endif
      Tset = t_max
    else
      Tset = E_TIME-S_TIME
    endif

    Tcomm = 0.0d0
    call hecmw_barrier(hecMESH)
    S1_TIME = HECMW_WTIME()

    do i = 1, MAXIT
      call hecmw_InnerProduct_R_nocomm(hecMESH, NDOF, WW(:,R), WW(:,U), CG(1))
      call hecmw_InnerProduct_R_nocomm(hecMESH, NDOF, WW(:,V), WW(:,U), CG(2))
      call hecmw_InnerProduct_R_nocomm(hecMESH, NDOF, WW(:,R), WW(:,R), CG(3))
      START_TIME = HECMW_WTIME()
      call hecmw_allreduce_R(hecMESH, CG, 4, HECMW_SUM)
      END_TIME = HECMW_WTIME()
      Tcomm = Tcomm + END_TIME-START_TIME

      GAMMA = CG(1)
      DELTA = CG(2)
      DNRM2 = CG(3)
      restart_p = CG(4) > RESTART_GAP_RATIO**2 * DNRM2
      RESID = dsqrt(DNRM2/BNRM2)

      if (i.eq.1 .and. RESID.le.TOL) exit

      if (i.gt.1) then
        ITER = i-1
        if (my_rank.eq.0 .and. ITERlog.eq.1) write(*,'(i7, 1pe16.6)') ITER, RESID
        if (RESID.le.TOL) then
          if (mod(ITER,N_ITER_RECOMPUTE_R).eq.0) exit
          call hecmw_matresid(hecMESH, hecMAT, X, B, WW(:,R), Tcomm)
          call hecmw_InnerProduct_R(hecMESH, NDOF, WW(:,R), WW(:,R), DNRM2, Tcomm)
          RESID = dsqrt(DNRM2/BNRM2)
          if (RESID.le.TOL) exit
          restart_p = .true.

          call hecmw_precond_apply(hecMESH, hecMAT, WW(:,R), WW(:,U), WW(:,WK), Tcomm)
          call hecmw_matvec(hecMESH, hecMAT, WW(:,U), WW(:,V), Tcomm)
          call hecmw_InnerProduct_R_nocomm(hecMESH, NDOF, WW(:,R), WW(:,U), CG(1))
          call hecmw_InnerProduct_R_nocomm(hecMESH, NDOF, WW(:,V), WW(:,U), CG(2))
          call hecmw_InnerProduct_R_nocomm(hecMESH, NDOF, WW(:,R), WW(:,R), CG(3))
          START_TIME = HECMW_WTIME()
          call hecmw_allreduce_R(hecMESH, CG, 3, HECMW_SUM)
          END_TIME = HECMW_WTIME()
          Tcomm = Tcomm + END_TIME-START_TIME
          GAMMA = CG(1)
          DELTA = CG(2)
          DNRM2 = CG(3)
          RESID = dsqrt(DNRM2/BNRM2)
        endif
      endif

      if (GAMMA.eq.0.0d0) then
        error = HECMW_SOLVER_ERROR_DIVERGE_PC
        ITER = i
        exit
      elseif (GAMMA.ne.GAMMA) then
        error = HECMW_SOLVER_ERROR_DIVERGE_NAN
        ITER = i
        exit
      elseif (i.gt.1 .and. GAMMA*GAMMA1.le.0.0d0) then
        n_indef_precond = n_indef_precond + 1
        if (n_indef_precond.ge.3) then
          error = HECMW_SOLVER_ERROR_DIVERGE_PC
          ITER = i
          exit
        endif
      endif

      call hecmw_precond_apply(hecMESH, hecMAT, WW(:,V), WW(:,M), WW(:,WK), Tcomm)
      call hecmw_matvec(hecMESH, hecMAT, WW(:,M), WW(:,L), Tcomm)

      if (i.gt.1 .and. .not.restart_p) then
        BETA = GAMMA/GAMMA1
        DENOM = DELTA-BETA*GAMMA/ALPHA1
      else
        BETA = 0.0d0
        DENOM = DELTA
        restart_p = .false.
      endif

      if (DENOM.le.0.0d0) then
        error = HECMW_SOLVER_ERROR_DIVERGE_MAT
        ITER = i
        exit
      elseif (DENOM.ne.DENOM) then
        error = HECMW_SOLVER_ERROR_DIVERGE_NAN
        ITER = i
        exit
      endif
      ALPHA = GAMMA/DENOM

      call hecmw_xpay_R(NNDOF, BETA, WW(:,L), WW(:,Z))
      call hecmw_xpay_R(NNDOF, BETA, WW(:,M), WW(:,Q))
      call hecmw_xpay_R(NNDOF, BETA, WW(:,V), WW(:,S))
      call hecmw_xpay_R(NNDOF, BETA, WW(:,U), WW(:,P))

      call hecmw_axpy_R(NNDOF, ALPHA, WW(:,P), X)
      call hecmw_axpy_R(NNDOF, -ALPHA, WW(:,S), WW(:,R))
      !C----- CG(4) is reduced with the inner products at the top of the next iteration
      if (mod(i,N_ITER_RECOMPUTE_R).eq.0) then
        call hecmw_matresid(hecMESH, hecMAT, X, B, WW(:,WK), Tcomm)
        call hecmw_axpy_R(NNDOF, -1.0d0, WW(:,WK), WW(:,R))
        call hecmw_InnerProduct_R_nocomm(hecMESH, NDOF, WW(:,R), WW(:,R), CG(4))
        call hecmw_copy_R(NNDOF, WW(:,WK), WW(:,R))
        call hecmw_precond_apply(hecMESH, hecMAT, WW(:,R), WW(:,U), WW(:,WK), Tcomm)
        call hecmw_matvec(hecMESH, hecMAT, WW(:,U), WW(:,V), Tcomm)
      else
        call hecmw_axpy_R(NNDOF, -ALPHA, WW(:,Q), WW(:,U))
        call hecmw_axpy_R(NNDOF, -ALPHA, WW(:,Z), WW(:,V))
        CG(4) = 0.0d0
      endif

      ITER = i
      if (ESTCOND /= 0 .and. hecMESH%my_rank == 0) then
        if (i.eq.1) then
          D(1) = 1.0d0/ALPHA
        else
          D(i) = 1.0d0/ALPHA+BETA/ALPHA1
          E(i-1) = dsqrt(BETA)/ALPHA1
        endif
        if (mod(i,ESTCOND).eq.0) call hecmw_estimate_condition_CG(i, D, E)
      endif

      GAMMA1 = GAMMA
      ALPHA1 = ALPHA

      if (i.eq.MAXIT) then
        call hecmw_matresid(hecMESH, hecMAT, X, B, WW(:,R), Tcomm)
        call hecmw_InnerProduct_R(hecMESH, NDOF, WW(:,R), WW(:,R), DNRM2, Tcomm)
        RESID = dsqrt(DNRM2/BNRM2)
        if (my_rank.eq.0 .and. ITERlog.eq.1) write(*,'(i7, 1pe16.6)') ITER, RESID
        if (RESID.gt.TOL) error = HECMW_SOLVER_ERROR_NOCONV_MAXIT
      endif
    enddo

    call hecmw_solver_scaling_bk(hecMAT)

    START_TIME = HECMW_WTIME()
    call hecmw_update_R(hecMESH, X, hecMAT%NP, hecMAT%NDOF)
    END_TIME = HECMW_WTIME()
    Tcomm = Tcomm + END_TIME-START_TIME

    deallocate(WW)

    if (hecmw_mat_get_usejad(hecMAT).ne.0) then
      call hecmw_JAD_FINALIZE(hecMAT)
    endif

    if (ESTCOND /= 0 .and. hecMESH%my_rank == 0) then
      if (error.eq.0 .and. ITER.gt.0) call hecmw_estimate_condition_CG(ITER, D, E)
      deallocate(D, E)
    endif

    E1_TIME = HECMW_WTIME()
    if (TIMElog.eq.2) then
      call hecmw_time_statistics(hecMESH, E1_TIME-S1_TIME, t_max, t_min, t_avg, t_sd)
      if (hecMESH%my_rank.eq.0) then
        write(*,*) 'Time solver iterations'
        write(*,*) '  Max     :', t_max
        write(*,*) '  Min     :', t_min
        write(*,*) '  Avg     :', t_avg
        write(*,*) '  Std Dev :', t_sd
      endif
      Tsol = t_max
    else
      Tsol = E1_TIME-S1_TIME
    endif

  end subroutine hecmw_solve_PipeCG

end module hecmw_solver_PipeCG