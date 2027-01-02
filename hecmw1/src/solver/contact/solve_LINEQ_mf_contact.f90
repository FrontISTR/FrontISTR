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
  !> node blocks, so the whole system is expanded to DOF granularity instead. Its rows are the
  !> DOFs of the internal nodes, the Lagrange multipliers of this rank, and the DOFs of the
  !> external nodes, so that the rows this rank owns come first. The external rows hold what
  !> the contact of this rank adds to the rows of their owners
  type (hecmwST_matrix), save :: mfMAT
  !> how hecmw_direct_mf_factor identifies the rows of mfMAT: the DOFs of a node have the id of
  !> the node, the multipliers have none (0)
  integer(kind=kint), allocatable, save :: ROW_ID(:), ROW_OWNER(:)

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
    integer(kind=kint) :: nndof, npndof, nlag, mpc_method, i
    type (hecmwST_mf_row) :: row
    character(len=64) :: place
    real(kind=kreal), allocatable :: b(:)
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
      call mf_contact_set_profile(hecMESH, hecMAT)
      NEED_ANALYSIS = .false.
    endif

    call mf_contact_set_values(hecMAT)
    nndof = hecMAT%N*hecMAT%NDOF
    npndof = hecMAT%NP*hecMAT%NDOF
    nlag = hecMAT%lagmat%num_lagrange
    ! the external part of B is, like the external rows, added to the owner's
    allocate(b(npndof))
    b(1:npndof) = hecMAT%B(1:npndof)
    call hecmw_assemble_R(hecMESH, b, hecMAT%NP, hecMAT%NDOF)
    mfMAT%B(1:nndof) = b(1:nndof)
    deallocate(b)
    do i = 1, nlag
      mfMAT%B(nndof+i) = hecMAT%lagmat%B_lagrange(i)
    enddo
    mfMAT%Iarray(97) = 1
    mfMAT%symmetric = IS_SYMMETRIC

    call hecmw_direct_mf_factor(mfMAT, ROW_ID, ROW_OWNER, .true., imsg, istat, row)
    if (istat /= 0) then
      if (row%id /= 0) then
        write(place,'(a,i0,a,i0)') 'node ', row%id, ' dof ', row%place
        call hecmw_mf_print_no_pivot(imsg, place)
      else
        write(place,'(a,i0)') 'Lagrange multiplier ', row%place
        call hecmw_mf_print_no_pivot(imsg, place, row%rank)
      endif
      return
    endif
    ! the refinement runs by default because the first factorization after a contact activation
    ! can leave the residual near 1e-8
    call hecmw_direct_mf_solve(mfMAT, imsg, .true., mfMAT%B, mfMAT%X)

    hecMAT%X(1:nndof) = mfMAT%X(1:nndof)
    do i = 1, nlag
      hecMAT%lagmat%X_lagrange(i) = mfMAT%X(nndof+i)
    enddo

    call hecmw_mat_dump_solution(hecMAT)
  end subroutine solve_LINEQ_mf_contact

  !> Build the DOF-granularity profile of the saddle-point system: the scalar expansion of
  !> hecMAT and the Lagrange rows. Both halves are always built (the factorization
  !> reads whichever half an entry lands in after permutation, and the structure must stay
  !> mirrored); the Lagrange couplings of hecMAT%lagmat are mirrored by construction.
  subroutine mf_contact_set_profile(hecMESH, hecMAT)
    implicit none
    type (hecmwST_local_mesh), intent(in) :: hecMESH
    type (hecmwST_matrix), intent(in) :: hecMAT
    integer(kind=kint) :: n, np, ndof, nlag, ntdf, npl, npu
    integer(kind=kint) :: i, j, k, l, cl, cu, irow, next_l, next_u

    n = hecMAT%N
    np = hecMAT%NP
    ndof = hecMAT%NDOF
    nlag = hecMAT%lagmat%num_lagrange
    ntdf = np*ndof + nlag
    npl = hecMAT%NPL*ndof*ndof + np*ndof*(ndof-1)/2
    npu = hecMAT%NPU*ndof*ndof + np*ndof*(ndof-1)/2
    if (nlag > 0) then
      ! the multipliers stand before the external nodes, so their couplings with them change sides
      next_l = count(hecMAT%lagmat%itemL_lagrange(1:hecMAT%lagmat%numL_lagrange) > n)
      next_u = hecMAT%lagmat%indexU_lagrange(np) - hecMAT%lagmat%indexU_lagrange(n)
      npl = npl + (hecMAT%lagmat%numL_lagrange - next_l + next_u)*ndof
      npu = npu + (hecMAT%lagmat%numU_lagrange - next_u + next_l)*ndof
    endif

    call hecmw_mat_finalize(mfMAT)
    mfMAT%N = n*ndof + nlag
    mfMAT%NP = ntdf
    mfMAT%NDOF = 1
    mfMAT%NPL = npl
    mfMAT%NPU = npu
    allocate(mfMAT%indexL(0:ntdf), mfMAT%indexU(0:ntdf))
    allocate(mfMAT%itemL(npl), mfMAT%itemU(npu))
    allocate(mfMAT%D(ntdf), mfMAT%AL(npl), mfMAT%AU(npu))
    allocate(mfMAT%B(ntdf), mfMAT%X(ntdf))
    mfMAT%B(1:ntdf) = 0.0d0
    mfMAT%X(1:ntdf) = 0.0d0
    if (allocated(ROW_ID)) deallocate(ROW_ID, ROW_OWNER)
    allocate(ROW_ID(ntdf), ROW_OWNER(2*ntdf))
    ROW_ID(1:ntdf) = 0
    ROW_OWNER(1:2*ntdf) = 0
    do i = 1, np
      do k = 1, ndof
        irow = mf_contact_row(hecMAT, i) + k
        ROW_ID(irow) = hecMESH%global_node_ID(i)
        ROW_OWNER(2*irow-1) = (hecMESH%node_ID(2*i-1)-1)*ndof + k
        ROW_OWNER(2*irow) = hecMESH%node_ID(2*i)
      enddo
    enddo

    cl = 0
    cu = 0
    mfMAT%indexL(0) = 0
    mfMAT%indexU(0) = 0
    do i = 1, n
      call set_node_rows(i)
    enddo
    do i = 1, nlag
      do l = hecMAT%lagmat%indexL_lagrange(i-1)+1, hecMAT%lagmat%indexL_lagrange(i)
        j = hecMAT%lagmat%itemL_lagrange(l)
        do k = 1, ndof
          if (j <= n) then
            cl = cl + 1
            mfMAT%itemL(cl) = mf_contact_row(hecMAT, j) + k
          else
            cu = cu + 1
            mfMAT%itemU(cu) = mf_contact_row(hecMAT, j) + k
          endif
        enddo
      enddo
      mfMAT%indexL(n*ndof+i) = cl
      mfMAT%indexU(n*ndof+i) = cu
    enddo
    do i = n+1, np
      call set_node_rows(i)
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

  contains

    subroutine set_node_rows(i0)
      integer(kind=kint), intent(in) :: i0
      integer(kind=kint) :: i1, j0, k0, l0

      i1 = mf_contact_row(hecMAT, i0)
      do j0 = 1, ndof
        do l0 = hecMAT%indexL(i0-1)+1, hecMAT%indexL(i0)
          do k0 = 1, ndof
            cl = cl + 1
            mfMAT%itemL(cl) = mf_contact_row(hecMAT, hecMAT%itemL(l0)) + k0
          enddo
        enddo
        do k0 = 1, j0-1
          cl = cl + 1
          mfMAT%itemL(cl) = i1 + k0
        enddo
        do k0 = j0+1, ndof
          cu = cu + 1
          mfMAT%itemU(cu) = i1 + k0
        enddo
        do l0 = hecMAT%indexU(i0-1)+1, hecMAT%indexU(i0)
          do k0 = 1, ndof
            cu = cu + 1
            mfMAT%itemU(cu) = mf_contact_row(hecMAT, hecMAT%itemU(l0)) + k0
          enddo
        enddo
        if (nlag > 0) then
          do l0 = hecMAT%lagmat%indexU_lagrange(i0-1)+1, hecMAT%lagmat%indexU_lagrange(i0)
            if (i0 <= n) then
              cu = cu + 1
              mfMAT%itemU(cu) = n*ndof + hecMAT%lagmat%itemU_lagrange(l0)
            else
              cl = cl + 1
              mfMAT%itemL(cl) = n*ndof + hecMAT%lagmat%itemU_lagrange(l0)
            endif
          enddo
        endif
        mfMAT%indexL(i1+j0) = cl
        mfMAT%indexU(i1+j0) = cu
      enddo
    end subroutine set_node_rows

  end subroutine mf_contact_set_profile

  !> Load the values in the order the profile was built. The Lagrange diagonal stays zero;
  !> the delayed pivoting of the factorization handles it.
  subroutine mf_contact_set_values(hecMAT)
    implicit none
    type (hecmwST_matrix), intent(in) :: hecMAT
    integer(kind=kint) :: ndof, nlag
    integer(kind=kint) :: i, k, l, cl, cu

    ndof = hecMAT%NDOF
    nlag = hecMAT%lagmat%num_lagrange

    cl = 0
    cu = 0
    do i = 1, hecMAT%N
      call set_node_rows(i)
    enddo
    do i = 1, nlag
      mfMAT%D(hecMAT%N*ndof+i) = 0.0d0
      do l = hecMAT%lagmat%indexL_lagrange(i-1)+1, hecMAT%lagmat%indexL_lagrange(i)
        do k = 1, ndof
          if (hecMAT%lagmat%itemL_lagrange(l) <= hecMAT%N) then
            cl = cl + 1
            mfMAT%AL(cl) = hecMAT%lagmat%AL_lagrange((l-1)*ndof+k)
          else
            cu = cu + 1
            mfMAT%AU(cu) = hecMAT%lagmat%AL_lagrange((l-1)*ndof+k)
          endif
        enddo
      enddo
    enddo
    do i = hecMAT%N+1, hecMAT%NP
      call set_node_rows(i)
    enddo

  contains

    subroutine set_node_rows(i0)
      integer(kind=kint), intent(in) :: i0
      integer(kind=kint) :: j0, k0, l0

      do j0 = 1, ndof
        do l0 = hecMAT%indexL(i0-1)+1, hecMAT%indexL(i0)
          do k0 = 1, ndof
            cl = cl + 1
            mfMAT%AL(cl) = hecMAT%AL(((l0-1)*ndof+j0-1)*ndof+k0)
          enddo
        enddo
        do k0 = 1, j0-1
          cl = cl + 1
          mfMAT%AL(cl) = hecMAT%D(((i0-1)*ndof+j0-1)*ndof+k0)
        enddo
        mfMAT%D(mf_contact_row(hecMAT, i0)+j0) = hecMAT%D(((i0-1)*ndof+j0-1)*ndof+j0)
        do k0 = j0+1, ndof
          cu = cu + 1
          mfMAT%AU(cu) = hecMAT%D(((i0-1)*ndof+j0-1)*ndof+k0)
        enddo
        do l0 = hecMAT%indexU(i0-1)+1, hecMAT%indexU(i0)
          do k0 = 1, ndof
            cu = cu + 1
            mfMAT%AU(cu) = hecMAT%AU(((l0-1)*ndof+j0-1)*ndof+k0)
          enddo
        enddo
        if (nlag > 0) then
          do l0 = hecMAT%lagmat%indexU_lagrange(i0-1)+1, hecMAT%lagmat%indexU_lagrange(i0)
            if (i0 <= hecMAT%N) then
              cu = cu + 1
              mfMAT%AU(cu) = hecMAT%lagmat%AU_lagrange((l0-1)*ndof+j0)
            else
              cl = cl + 1
              mfMAT%AL(cl) = hecMAT%lagmat%AU_lagrange((l0-1)*ndof+j0)
            endif
          enddo
        endif
      enddo
    end subroutine set_node_rows

  end subroutine mf_contact_set_values

  !> The rows of node i in mfMAT start after this one: the multipliers stand between the internal
  !> and the external nodes
  pure function mf_contact_row(hecMAT, i) result(irow)
    implicit none
    type (hecmwST_matrix), intent(in) :: hecMAT
    integer(kind=kint), intent(in) :: i
    integer(kind=kint) :: irow

    irow = (i-1)*hecMAT%NDOF
    if (i > hecMAT%N) irow = irow + hecMAT%lagmat%num_lagrange
  end function mf_contact_row

end module m_solve_LINEQ_mf_contact
