!-------------------------------------------------------------------------------
! Copyright (c) 2026 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
! Checks the interpolation of Table_DICTS:
!  - a table whose rows hold the same value gives that value itself at any point,
!    with one and with two dependent variables, and so does the gradient
!  - a table of a linear function gives the function inside the range and the end
!    values outside it
! Equal values must come out exactly, since lambda*(v2-v1) = 0.
! Linear values are exact here if every operation rounds correctly. Not every build ensures that,
! so they are compared within 8 epsilon.
program test_table
  use hecmw_util
  use Table_DICTS
  implicit none

  integer(kind=kint) :: nfail, ntest
  integer(kind=kint), parameter :: npoint = 10000

  nfail = 0
  ntest = 0

  call check_equal_1d( 'equal_1d', [1.d-6, 5.34d-6, 0.3d0, 7.7d4] )
  call check_equal_2d( 'equal_2d', [1.d-6, 5.34d-6, 0.3d0, 7.7d4] )
  call check_equal_grad( 'equal_grad', [1.d-6, 5.34d-6, 0.3d0, 7.7d4] )
  call check_linear_1d()
  call check_linear_2d()

  write(*,'(a,i0,a,i0)') 'test_table: failed ', nfail, ' of ', ntest
  if( nfail > 0 ) stop 1

contains

  subroutine report( name, ok, detail )
    character(len=*), intent(in) :: name, detail
    logical, intent(in)          :: ok
    ntest = ntest+1
    if( ok ) then
      write(*,'(a,a,a,a)') 'PASS ', name, ': ', trim(detail)
    else
      nfail = nfail+1
      write(*,'(a,a,a,a)') 'FAIL ', name, ': ', trim(detail)
    endif
  end subroutine report

  !> a dictionary holding one table under the key 'T'
  subroutine make_dict( dict, ndp, fval )
    type(DICT_STRUCT), pointer   :: dict
    integer, intent(in)          :: ndp
    real(kind=kreal), intent(in) :: fval(:,:)
    type(DICT_DATA) :: table
    call init_table( table, ndp, size(fval,1), size(fval,2), fval )
    call dict_create( dict, 'INIT', DICT_NULL )
    call dict_add_key( dict, 'T', table )
    call finalize_table( table )
  end subroutine make_dict

  !> rows (value, temperature) with the same value at 0 and 600
  subroutine check_equal_1d( name, vals )
    character(len=*), intent(in) :: name
    real(kind=kreal), intent(in) :: vals(:)
    type(DICT_STRUCT), pointer :: dict
    real(kind=kreal) :: fval(2,2), outa(1)
    logical :: ierr
    integer(kind=kint) :: k, i, nbad
    character(len=128) :: detail
    do k = 1, size(vals)
      fval(:,1) = [vals(k), 0.d0]
      fval(:,2) = [vals(k), 600.d0]
      call make_dict( dict, 1, fval )
      nbad = 0
      do i = 1, npoint
        call fetch_TableData( 'T', dict, outa, ierr, [600.d0*i/(npoint+1)] )
        if( ierr .or. abs(outa(1)-vals(k)) > 0.d0 ) nbad = nbad+1
      enddo
      call dict_destroy( dict )
      write(detail,'(a,es10.3,a,i0,a,i0)') 'value ', vals(k), ', differs at ', nbad, ' of ', npoint
      call report( name, nbad == 0, detail )
    enddo
  end subroutine check_equal_1d

  !> rows (value, inner, outer) with the same value at the four corners
  subroutine check_equal_2d( name, vals )
    character(len=*), intent(in) :: name
    real(kind=kreal), intent(in) :: vals(:)
    type(DICT_STRUCT), pointer :: dict
    real(kind=kreal) :: fval(3,4), outa(1)
    logical :: ierr
    integer(kind=kint) :: k, i, nbad
    character(len=128) :: detail
    do k = 1, size(vals)
      fval(:,1) = [vals(k), 0.d0, 0.d0]
      fval(:,2) = [vals(k), 1.d0, 0.d0]
      fval(:,3) = [vals(k), 0.d0, 600.d0]
      fval(:,4) = [vals(k), 1.d0, 600.d0]
      call make_dict( dict, 2, fval )
      nbad = 0
      do i = 1, npoint
        call fetch_TableData( 'T', dict, outa, ierr, [600.d0*i/(npoint+1), 0.37d0] )
        if( ierr .or. abs(outa(1)-vals(k)) > 0.d0 ) nbad = nbad+1
      enddo
      call dict_destroy( dict )
      write(detail,'(a,es10.3,a,i0,a,i0)') 'value ', vals(k), ', differs at ', nbad, ' of ', npoint
      call report( name, nbad == 0, detail )
    enddo
  end subroutine check_equal_2d

  !> rows (value, inner, outer) whose gradient along the inner variable is the same at both outer values
  subroutine check_equal_grad( name, vals )
    character(len=*), intent(in) :: name
    real(kind=kreal), intent(in) :: vals(:)
    type(DICT_STRUCT), pointer :: dict
    real(kind=kreal) :: fval(3,4), grad, outa
    logical :: ierr
    integer(kind=kint) :: k, i, nbad
    character(len=128) :: detail
    do k = 1, size(vals)
      fval(:,1) = [1.d0, 0.d0, 0.d0]
      fval(:,2) = [1.d0+vals(k), 1.d0, 0.d0]
      fval(:,3) = [1.d0, 0.d0, 600.d0]
      fval(:,4) = [1.d0+vals(k), 1.d0, 600.d0]
      grad = (fval(1,2)-fval(1,1))/(fval(2,2)-fval(2,1))
      call make_dict( dict, 2, fval )
      nbad = 0
      do i = 1, npoint
        call fetch_TableGrad( 'T', [600.d0*i/(npoint+1), 0.37d0], dict, outa, ierr )
        if( ierr .or. abs(outa-grad) > 0.d0 ) nbad = nbad+1
      enddo
      call dict_destroy( dict )
      write(detail,'(a,es10.3,a,i0,a,i0)') 'gradient ', grad, ', differs at ', nbad, ' of ', npoint
      call report( name, nbad == 0, detail )
    enddo
  end subroutine check_equal_grad

  !> v = 1+3T/600 between 0 and 600
  subroutine check_linear_1d()
    type(DICT_STRUCT), pointer :: dict
    real(kind=kreal) :: fval(2,2), outa(1), t(3), expected(3)
    logical :: ierr, ok
    integer(kind=kint) :: i
    character(len=128) :: detail
    fval(:,1) = [1.d0, 0.d0]
    fval(:,2) = [4.d0, 600.d0]
    call make_dict( dict, 1, fval )
    t = [-50.d0, 150.d0, 700.d0]
    expected = [1.d0, 1.75d0, 4.d0]
    do i = 1, 3
      call fetch_TableData( 'T', dict, outa, ierr, [t(i)] )
      ok = .not. ierr .and. abs(outa(1)-expected(i)) <= 8*epsilon(1.d0)*abs(expected(i))
      write(detail,'(a,f7.1,a,es23.15)') 'T = ', t(i), ', value ', outa(1)
      call report( 'linear_1d', ok, detail )
    enddo
    call dict_destroy( dict )
  end subroutine check_linear_1d

  !> v = 1+2x+3T/600 on 0 <= x <= 1, 0 <= T <= 600
  subroutine check_linear_2d()
    type(DICT_STRUCT), pointer :: dict
    real(kind=kreal) :: fval(3,4), outa(1)
    logical :: ierr, ok
    character(len=128) :: detail
    fval(:,1) = [1.d0, 0.d0, 0.d0]
    fval(:,2) = [3.d0, 1.d0, 0.d0]
    fval(:,3) = [4.d0, 0.d0, 600.d0]
    fval(:,4) = [6.d0, 1.d0, 600.d0]
    call make_dict( dict, 2, fval )
    call fetch_TableData( 'T', dict, outa, ierr, [300.d0, 0.5d0] )
    ok = .not. ierr .and. abs(outa(1)-3.5d0) <= 8*epsilon(1.d0)*3.5d0
    write(detail,'(a,es23.15)') 'T = 300, x = 0.5, value ', outa(1)
    call report( 'linear_2d', ok, detail )
    call dict_destroy( dict )
  end subroutine check_linear_2d

end program test_table
