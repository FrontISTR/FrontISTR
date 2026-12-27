!-------------------------------------------------------------------------------
! Copyright (c) 2026 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> This module provides linear equation solver interface of DIRECTmf for
!! contact problems using Lagrange multiplier without elimination.
module m_solve_LINEQ_mf_contact
  use hecmw_util
  use m_hecmw_comm_f
  use hecmw_matrix_misc
  use hecmw_matrix_ass
  use hecmw_matrix_dump
  use hecmw_solver_direct_mf
  use hecmw_ebc_defer

  private
  public :: solve_LINEQ_mf_contact_init
  public :: solve_LINEQ_mf_contact

  logical, save :: INITIALIZED = .false.
  logical, save :: NEED_ANALYSIS = .true.
  logical, save :: IS_SYMMETRIC = .true.
  !> the saddle-point system as a 1-DOF-block matrix: the numeric stage of DIRECTmf loads
  !> values through uniform NDOF blocks only, and the scalar Lagrange rows cannot join the
  !> node blocks, so the whole system is expanded to DOF granularity instead
  type (hecmwST_matrix), save :: mfMAT
  !> how hecmw_direct_mf_factor identifies the rows of mfMAT
  integer(kind=kint), allocatable, save :: ROW_ID(:), ROW_OWNER(:)

  !> refinement defaults of this path; the refinement runs by default because the first
  !> factorization after a contact activation can leave the residual near 1e-8
  integer(kind=kint), parameter :: MFC_IR_STEPS = 5
  real(kind=kreal), parameter :: MFC_IR_TOL = 1.0d-8

contains

  subroutine solve_LINEQ_mf_contact_init(is_sym)
    implicit none
    logical, intent(in) :: is_sym

    if (INITIALIZED) then
      call hecmw_mat_finalize(mfMAT)
      INITIALIZED = .false.
    endif
    call hecmw_mat_init(mfMAT)
    IS_SYMMETRIC = is_sym
    NEED_ANALYSIS = .true.
    INITIALIZED = .true.
  end subroutine solve_LINEQ_mf_contact_init

  subroutine solve_LINEQ_mf_contact(hecMESH,hecMAT,hecEBC,istat)
    implicit none
    type (hecmwST_local_mesh), intent(inout) :: hecMESH
    type (hecmwST_matrix), intent(inout) :: hecMAT
    type (hecmwST_ebc), intent(inout) :: hecEBC
    integer(kind=kint), intent(out) :: istat
    integer(kind=kint) :: ntdf, npndof, mpc_method, iterlog, timelog, irmax, it, i, row, dof
    character(len=64) :: place
    real(kind=kreal) :: bnrm, rnrm, rprev, irtol, t1, t2
    real(kind=kreal), allocatable :: rr(:), dd(:), xp(:)
    ! the unit hecmw_solve passes to the direct solvers for error messages
    integer(kind=kint), parameter :: imsg = 51

    mpc_method = hecmw_mat_get_mpc_method(hecMAT)
    if (mpc_method < 1 .or. 3 < mpc_method) then
      mpc_method = 1
      call hecmw_mat_set_mpc_method(hecMAT,mpc_method)
    endif
    if (mpc_method /= 1) then
      write(*,*) 'ERROR: MPCMETHOD other than penalty is not available for DIRECTmf solver', &
          ' in contact analysis without elimination'
      call hecmw_abort(hecmw_comm_get_comm(), HECMW_EXIT_SOLVER_SETUP)
    endif
    call hecmw_mat_ass_equation(hecMESH, hecMAT)
    call hecmw_mat_ass_equation_rhs(hecMESH, hecMAT)
    call hecmw_ebc_apply(hecMESH, hecMAT, hecEBC)

    call hecmw_mat_dump(hecMAT, hecMESH)

    if (NEED_ANALYSIS) then
      call mf_contact_set_profile(hecMAT)
      NEED_ANALYSIS = .false.
    endif

    call mf_contact_set_values(hecMAT)
    npndof = hecMAT%NP*hecMAT%NDOF
    ntdf = npndof + hecMAT%lagmat%num_lagrange
    mfMAT%B(1:npndof) = hecMAT%B(1:npndof)
    do i = 1, hecMAT%lagmat%num_lagrange
      mfMAT%B(npndof+i) = hecMAT%lagmat%B_lagrange(i)
    enddo
    mfMAT%Iarray(97) = 1
    mfMAT%symmetric = IS_SYMMETRIC

    call hecmw_direct_mf_factor(mfMAT, ROW_ID, ROW_OWNER, imsg, istat, row, dof)
    if (istat /= 0) then
      if (row <= npndof) then
        write(place,'(a,i0,a,i0)') 'node ', hecMESH%global_node_ID((row-1)/hecMAT%NDOF + 1), &
          ' dof ', mod(row-1, hecMAT%NDOF) + 1
      else
        write(place,'(a,i0)') 'Lagrange multiplier ', row - npndof
      endif
      call hecmw_mf_print_no_pivot(imsg, place)
      return
    endif
    call hecmw_direct_mf_solve(mfMAT, imsg, mfMAT%B, mfMAT%X)

    ! refine on the saddle-point system itself: the refinement of hecmw_solve_direct_mf measures
    ! its norms through the mesh, which does not cover the Lagrange rows
    irmax = hecMAT%Iarray(44)
    if (irmax == 0) irmax = MFC_IR_STEPS
    if (irmax > 0) then
      iterlog = hecmw_mat_get_iterlog(hecMAT)
      timelog = hecmw_mat_get_timelog(hecMAT)
      irtol = hecMAT%Rarray(42)
      if (.not. (irtol > 0.0d0)) irtol = MFC_IR_TOL
      allocate(rr(ntdf), dd(ntdf), xp(ntdf))
      bnrm = sqrt(dot_product(mfMAT%B(1:ntdf), mfMAT%B(1:ntdf)))
      t1 = hecmw_wtime()
      rprev = huge(rprev)
      do it = 1, irmax
        call mf_contact_resid(ntdf, mfMAT%X, mfMAT%B, rr)
        rnrm = sqrt(dot_product(rr(1:ntdf), rr(1:ntdf))) / max(bnrm, tiny(bnrm))
        if (iterlog > 0) write(*,'(a,i0,a,1pe11.4)') '[DIRECTmf]: refinement ', it - 1, ': residual = ', rnrm
        if (rnrm <= irtol) exit
        ! a step that grew the residual would hand back a worse solution than it got,
        ! so the step is undone and the sweep stops with a warning
        if (rnrm > rprev) then
          mfMAT%X(1:ntdf) = xp(1:ntdf)
          write(*,'(a,1pe11.4)') '[DIRECTmf]: WARNING: refinement diverged, reverted to residual = ', rprev
          exit
        endif
        rprev = rnrm
        xp(1:ntdf) = mfMAT%X(1:ntdf)
        call hecmw_direct_mf_solve(mfMAT, imsg, rr, dd)
        mfMAT%X(1:ntdf) = mfMAT%X(1:ntdf) + dd(1:ntdf)
      enddo
      t2 = hecmw_wtime()
      if (timelog > 0) write(*,'(a,f10.3,a)') '[DIRECTmf]: refinement done (', t2 - t1, ' sec)'
      deallocate(rr, dd, xp)
    endif

    hecMAT%X(1:npndof) = mfMAT%X(1:npndof)
    do i = 1, hecMAT%lagmat%num_lagrange
      hecMAT%lagmat%X_lagrange(i) = mfMAT%X(npndof+i)
    enddo

    call hecmw_mat_dump_solution(hecMAT)
  end subroutine solve_LINEQ_mf_contact

  !> Build the DOF-granularity profile of the saddle-point system: the scalar expansion of
  !> hecMAT followed by the Lagrange rows. Both halves are always built (the factorization
  !> reads whichever half an entry lands in after permutation, and the structure must stay
  !> mirrored); the Lagrange couplings of hecMAT%lagmat are mirrored by construction.
  subroutine mf_contact_set_profile(hecMAT)
    implicit none
    type (hecmwST_matrix), intent(in) :: hecMAT
    integer(kind=kint) :: np, ndof, nlag, ntdf, npl, npu
    integer(kind=kint) :: i, j, k, l, cl, cu

    np = hecMAT%NP
    ndof = hecMAT%NDOF
    nlag = hecMAT%lagmat%num_lagrange
    ntdf = np*ndof + nlag
    npl = hecMAT%NPL*ndof*ndof + np*ndof*(ndof-1)/2
    npu = hecMAT%NPU*ndof*ndof + np*ndof*(ndof-1)/2
    if (nlag > 0) then
      npl = npl + hecMAT%lagmat%numL_lagrange*ndof
      npu = npu + hecMAT%lagmat%numU_lagrange*ndof
    endif

    call hecmw_mat_finalize(mfMAT)
    mfMAT%N = ntdf
    mfMAT%NP = ntdf
    mfMAT%NDOF = 1
    mfMAT%NPL = npl
    mfMAT%NPU = npu
    allocate(mfMAT%indexL(0:ntdf), mfMAT%indexU(0:ntdf))
    allocate(mfMAT%itemL(npl), mfMAT%itemU(npu))
    allocate(mfMAT%D(ntdf), mfMAT%AL(npl), mfMAT%AU(npu))
    allocate(mfMAT%B(ntdf), mfMAT%X(ntdf))
    if (allocated(ROW_ID)) deallocate(ROW_ID, ROW_OWNER)
    allocate(ROW_ID(ntdf), ROW_OWNER(2*ntdf))
    do i = 1, ntdf
      ROW_ID(i) = i
      ROW_OWNER(2*i-1) = i
      ROW_OWNER(2*i) = hecmw_comm_get_rank()
    enddo

    cl = 0
    cu = 0
    mfMAT%indexL(0) = 0
    mfMAT%indexU(0) = 0
    do i = 1, np
      do j = 1, ndof
        do l = hecMAT%indexL(i-1)+1, hecMAT%indexL(i)
          do k = 1, ndof
            cl = cl + 1
            mfMAT%itemL(cl) = (hecMAT%itemL(l)-1)*ndof + k
          enddo
        enddo
        do k = 1, j-1
          cl = cl + 1
          mfMAT%itemL(cl) = (i-1)*ndof + k
        enddo
        do k = j+1, ndof
          cu = cu + 1
          mfMAT%itemU(cu) = (i-1)*ndof + k
        enddo
        do l = hecMAT%indexU(i-1)+1, hecMAT%indexU(i)
          do k = 1, ndof
            cu = cu + 1
            mfMAT%itemU(cu) = (hecMAT%itemU(l)-1)*ndof + k
          enddo
        enddo
        if (nlag > 0) then
          do l = hecMAT%lagmat%indexU_lagrange(i-1)+1, hecMAT%lagmat%indexU_lagrange(i)
            cu = cu + 1
            mfMAT%itemU(cu) = np*ndof + hecMAT%lagmat%itemU_lagrange(l)
          enddo
        endif
        mfMAT%indexL((i-1)*ndof+j) = cl
        mfMAT%indexU((i-1)*ndof+j) = cu
      enddo
    enddo
    do i = 1, nlag
      do l = hecMAT%lagmat%indexL_lagrange(i-1)+1, hecMAT%lagmat%indexL_lagrange(i)
        do k = 1, ndof
          cl = cl + 1
          mfMAT%itemL(cl) = (hecMAT%lagmat%itemL_lagrange(l)-1)*ndof + k
        enddo
      enddo
      mfMAT%indexL(np*ndof+i) = cl
      mfMAT%indexU(np*ndof+i) = cu
    enddo

    mfMAT%Iarray = hecMAT%Iarray
    mfMAT%Rarray = hecMAT%Rarray
    if (mfMAT%Iarray(43) /= 0) then
      ! the user asked for BLR, so the fallback is reported regardless of LOGLEVEL
      if (hecmw_comm_get_rank() == 0) write(*,*) &
        '[DIRECTmf]: BLR is not available in contact analysis without elimination; disabled'
    endif
    mfMAT%Iarray(43) = 0
    mfMAT%Iarray(48) = 0
    mfMAT%Iarray(98) = 1
  end subroutine mf_contact_set_profile

  !> Load the values in the order the profile was built. The Lagrange diagonal stays zero;
  !> the delayed pivoting of the factorization handles it.
  subroutine mf_contact_set_values(hecMAT)
    implicit none
    type (hecmwST_matrix), intent(in) :: hecMAT
    integer(kind=kint) :: np, ndof, nlag
    integer(kind=kint) :: i, j, k, l, cl, cu

    np = hecMAT%NP
    ndof = hecMAT%NDOF
    nlag = hecMAT%lagmat%num_lagrange

    cl = 0
    cu = 0
    do i = 1, np
      do j = 1, ndof
        do l = hecMAT%indexL(i-1)+1, hecMAT%indexL(i)
          do k = 1, ndof
            cl = cl + 1
            mfMAT%AL(cl) = hecMAT%AL(((l-1)*ndof+j-1)*ndof+k)
          enddo
        enddo
        do k = 1, j-1
          cl = cl + 1
          mfMAT%AL(cl) = hecMAT%D(((i-1)*ndof+j-1)*ndof+k)
        enddo
        mfMAT%D((i-1)*ndof+j) = hecMAT%D(((i-1)*ndof+j-1)*ndof+j)
        do k = j+1, ndof
          cu = cu + 1
          mfMAT%AU(cu) = hecMAT%D(((i-1)*ndof+j-1)*ndof+k)
        enddo
        do l = hecMAT%indexU(i-1)+1, hecMAT%indexU(i)
          do k = 1, ndof
            cu = cu + 1
            mfMAT%AU(cu) = hecMAT%AU(((l-1)*ndof+j-1)*ndof+k)
          enddo
        enddo
        if (nlag > 0) then
          do l = hecMAT%lagmat%indexU_lagrange(i-1)+1, hecMAT%lagmat%indexU_lagrange(i)
            cu = cu + 1
            mfMAT%AU(cu) = hecMAT%lagmat%AU_lagrange((l-1)*ndof+j)
          enddo
        endif
      enddo
    enddo
    do i = 1, nlag
      mfMAT%D(np*ndof+i) = 0.0d0
      do l = hecMAT%lagmat%indexL_lagrange(i-1)+1, hecMAT%lagmat%indexL_lagrange(i)
        do k = 1, ndof
          cl = cl + 1
          mfMAT%AL(cl) = hecMAT%lagmat%AL_lagrange((l-1)*ndof+k)
        enddo
      enddo
    enddo
  end subroutine mf_contact_set_values

  !> r = b - A x on the scalar system (both halves stored)
  subroutine mf_contact_resid(ntdf, x, b, r)
    implicit none
    integer(kind=kint), intent(in) :: ntdf
    real(kind=kreal), intent(in) :: x(:), b(:)
    real(kind=kreal), intent(out) :: r(:)
    integer(kind=kint) :: i, l
    real(kind=kreal) :: s

    do i = 1, ntdf
      s = mfMAT%D(i)*x(i)
      do l = mfMAT%indexL(i-1)+1, mfMAT%indexL(i)
        s = s + mfMAT%AL(l)*x(mfMAT%itemL(l))
      enddo
      do l = mfMAT%indexU(i-1)+1, mfMAT%indexU(i)
        s = s + mfMAT%AU(l)*x(mfMAT%itemU(l))
      enddo
      r(i) = b(i) - s
    enddo
  end subroutine mf_contact_resid

end module m_solve_LINEQ_mf_contact
