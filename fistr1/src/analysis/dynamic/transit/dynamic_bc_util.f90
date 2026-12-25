!-------------------------------------------------------------------------------
! Copyright (c) 2026 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> \brief This module contains the procedures common to the displacement, velocity and
!> acceleration boundary conditions in dynamic analysis

module m_dynamic_bc_util
  use m_fstr
  implicit none

  !> One node group of !BOUNDARY, !VELOCITY or !ACCELERATION
  type tBCGroup
    logical            :: active       !< whether it is active in the step
    integer(kind=kint) :: iS0, iE0     !< range of its nodes in node_group%grp_item
    integer(kind=kint) :: idofS, idofE !< range of its DOFs, up to the nodal DOF
    real(kind=kreal)   :: val          !< value in the input as set by get_bc_group, until the caller applies the amplitude to it
  end type tBCGroup

contains

  !> Get the ig0-th group of !BOUNDARY (flag_u=1), !VELOCITY (2) or !ACCELERATION (3)
  subroutine get_bc_group(cstep, hecMESH, fstrSOLID, flag_u, ig0, bc)
    integer(kind=kint), intent(in)       :: cstep  !< current step
    type(hecmwST_local_mesh), intent(in) :: hecMESH
    type(fstr_solid), intent(in)         :: fstrSOLID
    integer(kind=kint), intent(in)       :: flag_u !< as in fstr_get_amplitude_dyn
    integer(kind=kint), intent(in)       :: ig0
    type(tBCGroup), intent(out)          :: bc

    integer(kind=kint) :: ig, ityp, grpid

    select case( flag_u )
      case( 1 )
        ig     = fstrSOLID%BOUNDARY_ngrp_ID(ig0)
        grpid  = fstrSOLID%BOUNDARY_ngrp_GRPID(ig0)
        ityp   = fstrSOLID%BOUNDARY_ngrp_type(ig0)
        bc%val = fstrSOLID%BOUNDARY_ngrp_val(ig0)
      case( 2 )
        ig     = fstrSOLID%VELOCITY_ngrp_ID(ig0)
        grpid  = fstrSOLID%VELOCITY_ngrp_GRPID(ig0)
        ityp   = fstrSOLID%VELOCITY_ngrp_type(ig0)
        bc%val = fstrSOLID%VELOCITY_ngrp_val(ig0)
      case default
        ig     = fstrSOLID%ACCELERATION_ngrp_ID(ig0)
        grpid  = fstrSOLID%ACCELERATION_ngrp_GRPID(ig0)
        ityp   = fstrSOLID%ACCELERATION_ngrp_type(ig0)
        bc%val = fstrSOLID%ACCELERATION_ngrp_val(ig0)
    end select

    bc%active = fstr_isBoundaryActive( fstrSOLID, grpid, cstep )
    bc%iS0 = hecMESH%node_group%grp_index(ig-1) + 1
    bc%iE0 = hecMESH%node_group%grp_index(ig  )
    bc%idofS = ityp/10
    bc%idofE = min(ityp - bc%idofS*10, hecMESH%n_dof)
  end subroutine get_bc_group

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
