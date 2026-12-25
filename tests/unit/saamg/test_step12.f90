!-------------------------------------------------------------------------------
! Copyright (c) 2026 FrontISTR Commons
! This software is released under the MIT License, see License.txt
!-------------------------------------------------------------------------------
! SA-AMG unit test : a matrix from which the preconditioner cannot be made
!
! The setup and the refresh must return an error, not stop, for a matrix with a
! singular diagonal block, a negative definite matrix, and a matrix with NaN; so
! must the dense coarsest factorization of a singular matrix.  After the error the
! hierarchy is empty, and a setup from a good matrix gives the same preconditioner
! as one that has never failed.
!-------------------------------------------------------------------------------
program test_step12
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
  use hecmw_precond_SAAMG_util
  use hecmw_precond_SAAMG_matrix
  use hecmw_precond_SAAMG_param
  use hecmw_precond_SAAMG_comm
  use hecmw_precond_SAAMG_coarse
  use hecmw_precond_SAAMG_core
  implicit none

  integer(kind=kint), parameter :: nxy = 32, n = nxy*nxy
  type(hecmwST_saamg_bcsr) :: A, Abad
  type(hecmwST_saamg_params) :: prm
  type(hecmwST_saamg_hier) :: dh, dhref
  type(hecmwST_saamg_comm) :: cmt
  real(kind=kreal) :: bfine(n,1), r(n), z(n), zref(n)
  integer(kind=kint) :: npass, nfail, i, ierr

  npass = 0; nfail = 0
  bfine = 1.0d0
  do i = 1, n
    r(i) = sin(0.7d0*real(i,kreal))
  end do
  call build_grid(4.5d0, 1.0d0, 4.5d0, A)
  call hecmw_saamg_comm_init_serial(cmt, A%nbrow, A%nb)
  call hecmw_saamg_setup(A, cmt, bfine, 1, prm, dhref, ierr=ierr)
  call check('setup from a good matrix returns no error', ierr == 0)
  call hecmw_saamg_apply(dhref, r, zref)

  call build_grid(4.5d0, 1.0d0, 0.0d0, Abad)
  call try_bad('a diagonal block is 0')
  call build_grid(-4.5d0, -1.0d0, -4.5d0, Abad)
  call try_bad('negative definite')
  call build_grid(4.5d0, 1.0d0, ieee_value(1.0d0, ieee_quiet_nan), Abad)
  call try_bad('NaN')
  call check_coarse(.true.)
  call check_coarse(.false.)

  call hecmw_saamg_free(dhref)
  call hecmw_saamg_comm_free(cmt)
  call hecmw_saamg_bcsr_free(A); call hecmw_saamg_bcsr_free(Abad)

  write(*,'(/,a,i0,a,i0,a)') '=== Step 12: ', npass, ' passed, ', nfail, ' failed ==='
  if (nfail > 0) stop 1

contains

  !> Set up from Abad, then from A, refresh to Abad, and set up from A again.
  subroutine try_bad(name)
    character(len=*), intent(in) :: name
    call hecmw_saamg_setup(Abad, cmt, bfine, 1, prm, dh, ierr=ierr)
    call check('setup returns an error: '//name, ierr /= 0)
    call check('  the hierarchy is empty', dh%nlevel == 0 .and. .not. allocated(dh%lev))
    call setup_good()
    call hecmw_saamg_refresh(dh, Abad, bfine, ierr)
    call check('refresh returns an error: '//name, ierr /= 0)
    call check('  the hierarchy is empty', dh%nlevel == 0 .and. .not. allocated(dh%lev))
    call setup_good()
    call hecmw_saamg_free(dh)
  end subroutine try_bad

  subroutine setup_good()
    call hecmw_saamg_setup(A, cmt, bfine, 1, prm, dh, ierr=ierr)
    z = 0.0d0
    if (ierr == 0) call hecmw_saamg_apply(dh, r, z)
    call check('  setup from the good matrix after the error', ierr == 0 .and. all(z == zref))
  end subroutine setup_good

  subroutine check_coarse(symmetric)
    logical, intent(in) :: symmetric
    type(hecmwST_saamg_bcsr) :: Ac
    type(hecmwST_saamg_coarse) :: cs
    real(kind=kreal) :: d(2,2)
    d = 1.0d0
    call hecmw_saamg_bcsr_from_dense(d, 2, 1, Ac)
    call hecmw_saamg_coarse_setup(Ac, symmetric, cs, ierr)
    call check('dense factorization of a singular matrix returns an error', ierr /= 0)
    call hecmw_saamg_coarse_free(cs)
    call hecmw_saamg_bcsr_free(Ac)
  end subroutine check_coarse

  subroutine check(name, cond)
    character(len=*), intent(in) :: name
    logical,          intent(in) :: cond
    if (cond) then
      npass = npass + 1; write(*,'(a,a)') '  [PASS] ', name
    else
      nfail = nfail + 1; write(*,'(a,a)') '  [FAIL] ', name
    end if
  end subroutine check

  !> 5-point grid operator with the diagonal diag and the coupling -off, except
  !! that the diagonal of one node is dmid.
  subroutine build_grid(diag, off, dmid, A)
    real(kind=kreal),         intent(in)    :: diag, off, dmid
    type(hecmwST_saamg_bcsr), intent(inout) :: A
    integer(kind=kint) :: ti(5*n), tj(5*n), ix, iy, id, nt
    real(kind=kreal) :: tv(5*n)
    logical :: keep(5)
    call hecmw_saamg_bcsr_free(A)
    nt = 0
    do iy = 1, nxy
      do ix = 1, nxy
        id = (iy-1)*nxy + ix
        ti(nt+1:nt+5) = id
        tj(nt+1:nt+5) = (/ id, id-1, id+1, id-nxy, id+nxy /)
        tv(nt+1:nt+5) = (/ merge(dmid, diag, id == n/2), -off, -off, -off, -off /)
        keep = (/ .true., ix > 1, ix < nxy, iy > 1, iy < nxy /)
        tj(nt+1:nt+count(keep)) = pack(tj(nt+1:nt+5), keep)
        nt = nt + count(keep)
      end do
    end do
    call hecmw_saamg_bcsr_from_triplets(n, n, 1, ti, tj, tv, nt, A)
  end subroutine build_grid

end program test_step12
