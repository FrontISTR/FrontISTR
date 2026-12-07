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

    integer(kind=kint), allocatable:: vwght(:), Xadj_c(:), Adj_c(:)
    integer(kind=kint):: options(40)
    integer(kind=kint):: nadj, ierror

    nadj = Xadj(Neqns+1) - 1
    allocate(vwght(Neqns),stat=ierror)
    if ( ierror/=0 ) stop "ALLOCATION ERROR, vwght: SUB. gennd"
    allocate(Xadj_c(Neqns+1),Adj_c(nadj),stat=ierror)
    if ( ierror/=0 ) stop "ALLOCATION ERROR, Xadj_c: SUB. gennd"

    vwght(:)=1

    ! the index of METIS_OPTION_NUMBERING differs between METIS 5 releases; pass the graph in the default 0-based numbering
    Xadj_c(:) = Xadj(1:Neqns+1) - 1
    Adj_c(:) = Adj0(1:nadj) - 1

    call METIS_SetDefaultOptions(options)

    call METIS_NodeND(Neqns,Xadj_c,Adj_c,vwght,options,Perm,Invp)

    Perm(1:Neqns) = Perm(1:Neqns) + 1
    Invp(1:Neqns) = Invp(1:Neqns) + 1

    deallocate(vwght, Xadj_c, Adj_c)

#else
    stop "METIS not available"
#endif
  end subroutine hecmw_ordering_metis_NodeND

end module hecmw_ordering_metis
