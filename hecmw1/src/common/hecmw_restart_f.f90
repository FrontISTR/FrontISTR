!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> \brief I/O and Utility

module hecmw_restart
  use hecmw_util
  implicit none

contains

  !C=============================================================================
  !C Write restart data to file
  !C=============================================================================
  subroutine hecmw_restart_add_int(src, n_data)
    integer(kind=kint),dimension(:) :: src
    integer(kind=kint) :: n_data,ierr

    call hecmw_restart_add_int_if(src, n_data, ierr)
    if(ierr /= 0) call hecmw_abort(hecmw_comm_get_comm())
  end subroutine hecmw_restart_add_int


  subroutine hecmw_restart_add_real(src, n_data)
    real(kind=kreal),dimension(:) :: src
    integer(kind=kint) :: n_data,ierr

    call hecmw_restart_add_real_if(src, n_data, ierr)
    if(ierr /= 0) call hecmw_abort(hecmw_comm_get_comm())
  end subroutine hecmw_restart_add_real


  subroutine hecmw_restart_write()
    integer(kind=kint) :: ierr

    call hecmw_restart_write_if(ierr)
    if(ierr /= 0) call hecmw_abort(hecmw_comm_get_comm())
  end subroutine hecmw_restart_write


  subroutine hecmw_restart_write_by_name(name_ID)
    integer(kind=kint) :: ierr
    character(len=HECMW_NAME_LEN) :: name_ID

    call hecmw_restart_write_by_name_if(name_ID, ierr)
    if(ierr /= 0) call hecmw_abort(hecmw_comm_get_comm())
  end subroutine hecmw_restart_write_by_name


  !C=============================================================================
  !C Read restart data from file
  !C=============================================================================
  subroutine hecmw_restart_open()
    integer(kind=kint) :: ierr

    call hecmw_restart_open_if(ierr)
    if(ierr /= 0) call hecmw_abort(hecmw_comm_get_comm())
  end subroutine hecmw_restart_open


  subroutine hecmw_restart_open_by_name(name_ID)
    integer(kind=kint) :: ierr
    character(len=HECMW_NAME_LEN) :: name_ID

    call hecmw_restart_open_by_name_if(name_ID, ierr)
    if(ierr /= 0) call hecmw_abort(hecmw_comm_get_comm())
  end subroutine hecmw_restart_open_by_name


  subroutine hecmw_restart_close()
    integer(kind=kint) :: ierr

    call hecmw_restart_close_if(ierr)
    if(ierr /= 0) call hecmw_abort(hecmw_comm_get_comm())
  end subroutine hecmw_restart_close


  logical function hecmw_restart_has_more()
    integer(kind=kint) :: has_more, ierr

    call hecmw_restart_has_more_if(has_more, ierr)
    if( ierr /= 0 ) call hecmw_abort(hecmw_comm_get_comm())
    hecmw_restart_has_more = has_more /= 0
  end function hecmw_restart_has_more


  subroutine hecmw_restart_read_int(dst)
    integer(kind=kint) :: ierr
    integer(kind=kint),dimension(:) :: dst

    call hecmw_restart_read_int_if(dst, ierr)
    if(ierr /=0) call hecmw_abort(hecmw_comm_get_comm())
  end subroutine hecmw_restart_read_int


  subroutine hecmw_restart_read_real(dst)
    integer(kind=kint) :: ierr
    real(kind=kreal),dimension(:) :: dst

    call hecmw_restart_read_real_if(dst, ierr)
    if(ierr /=0) call hecmw_abort(hecmw_comm_get_comm())
  end subroutine hecmw_restart_read_real

end module hecmw_restart

