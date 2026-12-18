!-------------------------------------------------------------------------------
! Copyright (c) 2026 FrontISTR Commons
! This software is released under the MIT License, see License.txt
!-------------------------------------------------------------------------------
! SA-AMG unit test : distributed aggregation of a node coupled only to halo nodes
!
! The local operator has 6 internal nodes and 1 halo node (column 7):
!   * nodes 1-2-3-4 form a chain, and node 4 is coupled to halo node 7;
!   * node 5 is coupled only to halo node 7;
!   * node 6 has no off-diagonal coupling.
! Verifies that hecmw_saamg_coarsen_struct puts node 5 into the aggregate of
! node 4 (through halo node 7), keeps node 6 excluded, and that the tentative
! prolongator then reproduces the near-kernel on node 5.
!-------------------------------------------------------------------------------
program test_step11
  use hecmw_precond_SAAMG_util
  use hecmw_precond_SAAMG_matrix
  use hecmw_precond_SAAMG_comm
  use hecmw_precond_SAAMG_core
  implicit none

  integer(kind=kint), parameter :: nint = 6, nnode = 7
  integer(kind=kint) :: npass, nfail
  type(hecmwST_saamg_bcsr) :: A, phat_ext
  type(hecmwST_saamg_comm) :: cmt, cmt_c
  integer(kind=kint), allocatable :: aggr(:), agg_loc(:)
  real(kind=kreal),   allocatable :: bfine(:,:), bcoarse(:,:), bc(:), y(:)
  integer(kind=kint) :: naggr_local, ncnode
  integer(kind=kint) :: ti(14), tj(14)
  real(kind=kreal)   :: tv(14)

  npass = 0; nfail = 0

  ti = (/ 1, 1, 2, 2, 2, 3, 3, 3, 4, 4, 4, 5, 5, 6 /)
  tj = (/ 1, 2, 1, 2, 3, 2, 3, 4, 3, 4, 7, 5, 7, 6 /)
  tv = (/ 2.0d0, -1.0d0, -1.0d0, 2.0d0, -1.0d0, -1.0d0, 2.0d0, -1.0d0, &
          -1.0d0, 2.0d0, -1.0d0, 2.0d0, -1.0d0, 1.0d0 /)
  call hecmw_saamg_bcsr_from_triplets(nint, nnode, 1, ti, tj, tv, 14, A)

  call hecmw_saamg_comm_init_serial(cmt, nint, 1)
  cmt%nnode = nnode

  call hecmw_saamg_coarsen_struct(A, cmt, 1, 9, 0.0d0, 1, aggr, naggr_local, &
       agg_loc, ncnode, cmt_c)

  call check('node 5 (coupled only to a halo node) is aggregated', aggr(5) > 0, &
       npass, nfail)
  call check('node 5 joins the aggregate of node 4 (through the halo node)', &
       aggr(5) == aggr(4), npass, nfail)
  call check('node 6 (no off-diagonal coupling) stays excluded', aggr(6) == 0, &
       npass, nfail)

  allocate(bfine(nint, 1)); bfine = 1.0d0
  call hecmw_saamg_tentative_ext(cmt, 1, 1, bfine, aggr, naggr_local, agg_loc, &
       ncnode, phat_ext, bcoarse)
  allocate(bc(ncnode), y(nnode)); bc = 0.0d0
  bc(1:naggr_local) = bcoarse(1:naggr_local, 1)
  call hecmw_saamg_matvec(phat_ext, bc, y)
  call check('P-hat B_c = B_f on node 5', abs(y(5) - 1.0d0) < 1.0d-12, npass, nfail)

  deallocate(aggr, agg_loc, bfine, bcoarse, bc, y)
  call hecmw_saamg_bcsr_free(phat_ext)
  call hecmw_saamg_comm_free(cmt_c)
  call hecmw_saamg_comm_free(cmt)
  call hecmw_saamg_bcsr_free(A)

  write(*,'(/,a,i0,a,i0,a)') '=== Step 11: ', npass, ' passed, ', nfail, ' failed ==='
  if (nfail > 0) stop 1

contains

  subroutine check(name, cond, npass, nfail)
    character(len=*),   intent(in)    :: name
    logical,            intent(in)    :: cond
    integer(kind=kint), intent(inout) :: npass, nfail
    if (cond) then
      npass = npass + 1; write(*,'(a,a)') '  [PASS] ', name
    else
      nfail = nfail + 1; write(*,'(a,a)') '  [FAIL] ', name
    end if
  end subroutine check

end program test_step11
