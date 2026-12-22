!-------------------------------------------------------------------------------
! Copyright (c) 2020 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------

!----------------------------------------------------------------------
!> @brief HECMW_ORDERING_METIS is a program for the Nested Dissection
!         ordering provided by Metis
!----------------------------------------------------------------------
module hecmw_ordering_metis
  use hecmw_util
  implicit none

  private
  public :: hecmw_ordering_metis_nodend

  ! implemented in hecmw_ordering_metis_c.c
  interface
    function hecmw_ordering_metis_NodeND_c(neqns, xadj, adj0, perm, invp) &
        bind(c,name='HECMW_ordering_metis_NodeND')
      use iso_c_binding
      integer(c_int) :: hecmw_ordering_metis_NodeND_c
      integer(c_int), value :: neqns
      integer(c_int), intent(in) :: xadj(*), adj0(*)
      integer(c_int), intent(out) :: perm(*), invp(*)
    end function hecmw_ordering_metis_NodeND_c
  end interface

contains

  !======================================================================!
  !> @brief hecmw_ordering_metis_NodeND
  !======================================================================!
  subroutine hecmw_ordering_metis_NodeND(Neqns,Xadj,Adj0,Perm,Invp)
    implicit none
    !------
    integer(kind=kint), intent(in):: NEQns
    integer(kind=kint), intent(in):: Adj0(:)
    integer(kind=kint), intent(in):: Xadj(:)
    integer(kind=kint), intent(out):: Perm(:)
    integer(kind=kint), intent(out):: Invp(:)
    !------
#ifdef HECMW_WITH_METIS

    integer(kind=kint):: ierror

    ierror = hecmw_ordering_metis_NodeND_c(Neqns,Xadj,Adj0,Perm,Invp)
    if ( ierror/=0 ) then
      write(*,'(a,i0)') 'ERROR: METIS_NodeND failed with return code ', ierror
      call hecmw_abort(hecmw_comm_get_comm())
    endif

#else
    write(*,*) 'ERROR: METIS not available'
    call hecmw_abort(hecmw_comm_get_comm(), HECMW_EXIT_SOLVER_SETUP)
#endif
  end subroutine hecmw_ordering_metis_NodeND

end module hecmw_ordering_metis
