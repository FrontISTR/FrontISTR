!-------------------------------------------------------------------------------
! Copyright (c) 2026 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> \brief This module contains the procedures common to the displacement, velocity and
!> acceleration boundary conditions in dynamic analysis

module m_dynamic_bc_util
  use m_fstr
  implicit none

contains

  !C***
  !> Return the current-configuration coordinate of the rotation center node group.
  !C***
  subroutine get_rotcenter_coord(hecMESH, fstrSOLID, ig, ndof, ccoord)
    type(hecmwST_local_mesh)       :: hecMESH
    type(fstr_solid)               :: fstrSOLID
    integer(kind=kint), intent(in) :: ig, ndof
    real(kind=kreal), intent(out)  :: ccoord(3)

    integer(kind=kint) :: idof
    real(kind=kreal)   :: cdisp(3)

    ccoord = 0.d0
    cdisp  = 0.d0
    do idof = 1, min(ndof,3)
      ccoord(idof) = hecmw_ngrp_get_totalvalue(hecMESH, ig, 3, idof, hecMESH%node)
      cdisp(idof)  = hecmw_ngrp_get_totalvalue(hecMESH, ig, ndof, idof, fstrSOLID%unode)
    enddo
    ccoord = ccoord + cdisp
  end subroutine get_rotcenter_coord

end module m_dynamic_bc_util
