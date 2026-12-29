!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> \brief This module provides functions to solve sparse system of
!> \linear equations in the case of contact analysis using standard
!> \Lagrange multiplier algorithm

module m_solve_LINEQ_contact

  use hecmw_util
  use m_solve_LINEQ_MKL_contact
  use m_solve_LINEQ_MUMPS_contact
  use m_solve_LINEQ_mf_contact
  use m_solve_LINEQ_contact_elim
  use hecmw_matrix_misc
  use m_hecmw_comm_f
  use hecmw_ebc_defer
  use hecmw_solver_las

  implicit none

  private
  public :: solve_LINEQ_contact_init
  public :: solve_LINEQ_contact
  public :: matvec_LINEQ_contact

contains

  !> \brief This subroutine
  subroutine solve_LINEQ_contact_init(hecMESH,hecMAT,is_sym)
    type (hecmwST_local_mesh)                :: hecMESH        !< hecmw mesh
    type (hecmwST_matrix)                    :: hecMAT         !< type hecmwST_matrix
    logical :: is_sym
    integer(kind=kint) :: contact_elim, solver_type, loglevel, myrank
    logical :: writelog

    contact_elim = hecmw_mat_get_contact_elim(hecMAT)
    solver_type = hecmw_mat_get_solver_type(hecMAT)
    loglevel = max(0, hecmw_mat_get_loglevel(hecMAT)) ! LOGLEVEL is -1 when not given
    myrank = hecmw_comm_get_rank()
    writelog = (myrank==0 .and. loglevel>0)

    if( contact_elim==0 )then ! auto
      if( solver_type==1 )then ! iterative
        contact_elim=1
      else ! direct
        contact_elim=-1
      endif
      call hecmw_mat_set_contact_elim(hecMAT,contact_elim)
    endif

    ! without a Lagrange multiplier anywhere (ALAGRANGE, or SLAGRANGE before any activation)
    ! there is no saddle point part to keep, so the single-process limitation of the
    ! no-elimination DIRECTmf path does not apply: the elimination path solves the plain
    ! distributed matrix as is. The stored CONTACT_ELIM is not changed, so the limitation
    ! still guards the solves after multipliers appear.
    if( contact_elim/=1 .and. solver_type==7 .and. hecmw_comm_get_size() > 1 )then
      if( .not. any_lagrange(hecMESH, hecMAT) ) contact_elim = 1
    endif

    if( contact_elim==1 )then
      if( writelog ) write(*,*) 'solve contact with elimination'
      call solve_LINEQ_contact_elim_init(hecMAT,is_sym)
    else
      if( writelog ) write(*,*) 'solve contact without elimination'
      if( solver_type==1 )then
        write(*,*) 'ERROR: iterative solver without elimination not available in contact analysis'
        call hecmw_abort(hecmw_comm_get_comm(), HECMW_EXIT_SOLVER_SETUP)
      else if( solver_type==3 )then
        call solve_LINEQ_MKL_contact_init(hecMESH,is_sym)
      elseif( solver_type==5 ) then
        call solve_LINEQ_mumps_contact_init(is_sym)
      elseif( solver_type==7 ) then
        if( hecmw_comm_get_size() > 1) then
          write(*,*) 'ERROR: !SOLVER,METHOD=DIRECTmf not available in parallel contact analysis',&
              ' without elimination; specify CONTACT_ELIM=1 or use MUMPS or DIRECTmkl instead'
          call hecmw_abort(hecmw_comm_get_comm(), HECMW_EXIT_SOLVER_SETUP)
        endif
        call solve_LINEQ_mf_contact_init(is_sym)
      else
        write(*,*) 'ERROR: specified solver not available in contact analysis without elimination;',&
            ' please use MUMPS or DIRECTmkl instead'
        call hecmw_abort(hecmw_comm_get_comm(), HECMW_EXIT_SOLVER_SETUP)
      endif
    endif
  end subroutine solve_LINEQ_contact_init


  !> \brief Solve the linear equations with the Lagrange multipliers. A failure is reported by the flags of hecMAT as
  !> hecmw_solve does
  subroutine solve_LINEQ_contact(hecMESH,hecMAT,hecEBC,rf,is_contact_active)

    type (hecmwST_local_mesh)                :: hecMESH        !< hecmw mesh
    type (hecmwST_matrix)                    :: hecMAT         !< type hecmwST_matrix
    type (hecmwST_ebc)                       :: hecEBC         !< prescribed displacements imposed after the MPC processing
    real(kind=kreal), optional               :: rf
    logical                                  :: is_contact_active

    real(kind=kreal)                         :: factor
    real(kind=kreal) :: t1, t2, resid
    integer(kind=kint) :: ndof, istat
    integer(kind=kint) :: contact_elim, solver_type

    contact_elim = hecmw_mat_get_contact_elim(hecMAT)
    solver_type = hecmw_mat_get_solver_type(hecMAT)

    ! the same bypass as the init: no multiplier anywhere means no saddle point part
    if( contact_elim/=1 .and. solver_type==7 .and. hecmw_comm_get_size() > 1 )then
      if( .not. any_lagrange(hecMESH, hecMAT) ) contact_elim = 1
    endif

    factor = 1.0d0
    if( present(rf) )factor = rf

    t1 = hecmw_wtime()

    istat = 0
    ! the direct solvers below report a failure by istat and do not touch these flags;
    ! the elimination branch overwrites them with the result of the eliminated system, and
    ! reports by istat that the system could not be made
    call hecmw_mat_set_flag_converged(hecMAT, 1)
    call hecmw_mat_set_flag_diverged(hecMAT, 0)
    if( contact_elim==1 )then
      call solve_LINEQ_contact_elim(hecMESH,hecMAT,hecEBC,is_contact_active,istat)
    else
      if( solver_type==1 )then
        write(*,*) 'ERROR: iterative solver without elimination not available in contact analysis'
        call hecmw_abort(hecmw_comm_get_comm(), HECMW_EXIT_SOLVER_SETUP)
      elseif( solver_type==3 )then
        call solve_LINEQ_MKL_contact(hecMESH,hecMAT,hecEBC,istat)
      elseif( solver_type==5 ) then
        call solve_LINEQ_mumps_contact(hecMESH,hecMAT,hecEBC,istat)
      elseif( solver_type==7 ) then
        if( hecmw_comm_get_size() > 1) then
          write(*,*) 'ERROR: !SOLVER,METHOD=DIRECTmf not available in parallel contact analysis',&
              ' without elimination; specify CONTACT_ELIM=1 or use MUMPS or DIRECTmkl instead'
          call hecmw_abort(hecmw_comm_get_comm(), HECMW_EXIT_SOLVER_SETUP)
        else
          call solve_LINEQ_mf_contact(hecMESH,hecMAT,hecEBC,istat)
        endif
      else
        write(*,*) 'ERROR: specified solver not available in contact analysis without elimination;',&
            ' please use MUMPS or DIRECTmkl instead'
        call hecmw_abort(hecmw_comm_get_comm(), HECMW_EXIT_SOLVER_SETUP)
      endif
    endif

    ! a positive value is a warning of MUMPS, which gives a solution
    if( contact_elim/=1 .and. istat>=0 )then
      if( .not. is_solution_finite(hecMESH, hecMAT) )then
        if( hecmw_comm_get_rank()==0 ) write(*,"(a)") 'ERROR: the solution of the direct solver is not finite'
        istat = -1
      endif
    endif
    if( istat < 0 )then
      call hecmw_mat_set_flag_converged(hecMAT, 0)
      call hecmw_mat_set_flag_diverged(hecMAT, 1)
      hecMAT%X = 0.0d0
      if( associated(hecMAT%lagmat%X_lagrange) ) hecMAT%lagmat%X_lagrange = 0.0d0
      return
    endif

    ndof = hecMAT%NDOF
    call hecmw_update_R(hecMESH,hecMAT%X,hecMESH%n_node, ndof)

    ! the final residual of every direct solver is printed here, as hecmw_solve does on the
    ! other paths; the solvers print at most the history of their own refinement
    if( contact_elim/=1 .and. hecmw_mat_get_iterlog(hecMAT) > 0 )then
      resid = rel_resid_lagrange(hecMESH,hecMAT)
      if( hecmw_comm_get_rank()==0 ) write(*,"(a,1pe12.5)") '### Relative residual =', resid
    endif

    t2 = hecmw_wtime()
    if (hecmw_mat_get_timelog(hecMAT) .ge. 1) then
      if ( hecmw_comm_get_rank() ==0) write(*,*) ' solve time :', t2 - t1
    endif

    hecMAT%X=factor*hecMAT%X
    if( associated(hecMAT%lagmat%X_lagrange) ) hecMAT%lagmat%X_lagrange=factor*hecMAT%lagmat%X_lagrange

  end subroutine solve_LINEQ_contact


  !> a Lagrange multiplier exists on some rank (the saddle point part is present)
  logical function any_lagrange(hecMESH, hecMAT)
    type (hecmwST_local_mesh)      :: hecMESH
    type (hecmwST_matrix)          :: hecMAT
    integer(kind=kint) :: n

    n = hecMAT%lagmat%num_lagrange
    call hecmw_allreduce_I1(hecMESH, n, hecmw_max)
    any_lagrange = n > 0
  end function any_lagrange

  !> a direct solver can return NaN without an error
  logical function is_solution_finite(hecMESH, hecMAT)
    type (hecmwST_local_mesh)      :: hecMESH
    type (hecmwST_matrix)          :: hecMAT
    integer(kind=kint) :: n, nbad

    n = hecMAT%N*hecMAT%NDOF
    nbad = count(.not. (abs(hecMAT%X(1:n)) <= huge(1.0d0)))
    n = hecMAT%lagmat%num_lagrange
    if( n > 0 ) nbad = nbad + count(.not. (abs(hecMAT%lagmat%X_lagrange(1:n)) <= huge(1.0d0)))
    call hecmw_allreduce_I1(hecMESH, nbad, hecmw_max)
    is_solution_finite = nbad == 0
  end function is_solution_finite


  !> relative residual of the system with the Lagrange multiplier rows, measured on the matrices
  !> the solver input is built from
  function rel_resid_lagrange(hecMESH, hecMAT) result(resid)
    type (hecmwST_local_mesh), intent(in) :: hecMESH
    type (hecmwST_matrix),     intent(in) :: hecMAT
    real(kind=kreal) :: resid

    integer(kind=kint) :: ndof, nndof, npndof, i, jdof, j, l
    real(kind=kreal), allocatable :: y(:), bc(:)
    real(kind=kreal) :: bi, rl, sums(2)

    ndof = hecMAT%NDOF
    nndof = hecMAT%N*ndof
    npndof = hecMAT%NP*ndof

    allocate(y(npndof), bc(npndof))
    call matvec_LINEQ_contact(hecMESH, hecMAT, hecMAT%X, hecMAT%lagmat%X_lagrange, y)

    ! the external rows have entries that are this rank's share of the rows of the owner rank
    do i = 1, npndof
      bc(i) = hecMAT%B(i)
    enddo
    call hecmw_assemble_R(hecMESH, bc, hecMAT%NP, ndof)

    sums(:) = 0.0d0
    do i = 1, nndof
      bi = bc(i)
      sums(1) = sums(1) + (bi - y(i))**2
      sums(2) = sums(2) + bi**2
    enddo

    do i = 1, hecMAT%lagmat%num_lagrange
      rl = hecMAT%lagmat%B_lagrange(i)
      do l = hecMAT%lagmat%indexL_lagrange(i-1)+1, hecMAT%lagmat%indexL_lagrange(i)
        j = hecMAT%lagmat%itemL_lagrange(l)
        do jdof = 1, ndof
          rl = rl - hecMAT%lagmat%AL_lagrange(ndof*(l-1)+jdof)*hecMAT%X(ndof*(j-1)+jdof)
        enddo
      enddo
      sums(1) = sums(1) + rl**2
      sums(2) = sums(2) + hecMAT%lagmat%B_lagrange(i)**2
    enddo

    call hecmw_allreduce_R(hecMESH, sums, 2, hecmw_sum)
    if( .not. (sums(2) > 0.0d0) ) sums(2) = 1.0d0
    resid = sqrt(sums(1)/sums(2))

    deallocate(y, bc)
  end function rel_resid_lagrange

  !> y = K x + Bu lag of the rows of the internal nodes, with K and the columns Bu of the Lagrange multipliers of hecMAT.
  !> The rows of the external nodes hold this rank's share of the rows of the owner rank, unlike in hecmw_matvec.
  subroutine matvec_LINEQ_contact(hecMESH, hecMAT, x, lag, y)
    type (hecmwST_local_mesh), intent(in) :: hecMESH
    type (hecmwST_matrix),     intent(in) :: hecMAT
    real(kind=kreal), intent(inout) :: x(:)   !< its values of the external nodes are updated
    real(kind=kreal), pointer, intent(in) :: lag(:)  !< can be null without a Lagrange multiplier
    real(kind=kreal), intent(out)   :: y(:)

    integer(kind=kint) :: ndof, ndof2, i, idof, jdof, j, k, l, irow
    real(kind=kreal), allocatable :: yc(:)

    ndof = hecMAT%NDOF
    ndof2 = ndof*ndof

    call hecmw_matvec(hecMESH, hecMAT, x, y)

    allocate(yc(hecMAT%NP*ndof))
    yc(:) = 0.0d0
    do i = hecMAT%N+1, hecMAT%NP
      do idof = 1, ndof
        irow = ndof*(i-1)+idof
        do jdof = 1, ndof
          yc(irow) = yc(irow) + hecMAT%D(ndof2*(i-1)+ndof*(idof-1)+jdof)*x(ndof*(i-1)+jdof)
        enddo
        do k = hecMAT%indexL(i-1)+1, hecMAT%indexL(i)
          j = hecMAT%itemL(k)
          do jdof = 1, ndof
            yc(irow) = yc(irow) + hecMAT%AL(ndof2*(k-1)+ndof*(idof-1)+jdof)*x(ndof*(j-1)+jdof)
          enddo
        enddo
        do k = hecMAT%indexU(i-1)+1, hecMAT%indexU(i)
          j = hecMAT%itemU(k)
          do jdof = 1, ndof
            yc(irow) = yc(irow) + hecMAT%AU(ndof2*(k-1)+ndof*(idof-1)+jdof)*x(ndof*(j-1)+jdof)
          enddo
        enddo
      enddo
    enddo
    if( hecMAT%lagmat%num_lagrange > 0 )then
      do i = 1, hecMAT%NP
        do l = hecMAT%lagmat%indexU_lagrange(i-1)+1, hecMAT%lagmat%indexU_lagrange(i)
          j = hecMAT%lagmat%itemU_lagrange(l)
          do idof = 1, ndof
            irow = ndof*(i-1)+idof
            yc(irow) = yc(irow) + hecMAT%lagmat%AU_lagrange(ndof*(l-1)+idof)*lag(j)
          enddo
        enddo
      enddo
    endif
    call hecmw_assemble_R(hecMESH, yc, hecMAT%NP, ndof)

    do i = 1, hecMAT%N*ndof
      y(i) = y(i) + yc(i)
    enddo
    deallocate(yc)
  end subroutine matvec_LINEQ_contact


end module m_solve_LINEQ_contact
