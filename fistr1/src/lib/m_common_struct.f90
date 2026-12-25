!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> This modules defines common structures for fem analysis
module m_common_struct
  implicit none
  integer, parameter, private :: kreal = kind(0.0d0)

  type tLocalCoordSys
    character(len=128) :: sys_name
    integer            :: sys_type !< type of material or local coordinate system;
    !< first digit: 1- Cartesian 2- Cylinder 3- Sphere
    !< second digit: 0- coordinate; 1-nodes  2-local nodes
    integer            :: node_ID(3) !< nodes' ID
    real(kind=kreal)   :: CoordSys(3, 3) !< variables when second digit=0
  end type tLocalCoordSys

  type(tLocalCoordSys), pointer, save :: g_LocalCoordSys(:) => null()

  type tRotInfo
    integer :: n_rot
    type(tRotCond), pointer :: conds(:)
  end type

  type tRotCond
    logical :: active
    integer :: center_ngrp_id
    integer :: torque_ngrp_id
    real(kind=kreal) :: vec(3)
  end type

contains

  !> if need to fetch global nodes' coordinate
  logical function isCoordNeeds( coordsys )
    type(tLocalCoordSys), intent(in) :: coordsys

    integer stype
    isCoordNeeds = .false.
    stype = mod( coordsys%sys_type, 10 )
    if( stype==0 ) isCoordNeeds = .true.
  end function

  !> setup of coordinate system
  subroutine set_localcoordsys(coords, coordsys, outsys, ierr)
    use m_utilities, only: cross_product
    real(kind=kreal), intent(inout)  :: coords(:, :) ! coord needs to define local coord sys
    type(tLocalCoordSys), intent(in) :: coordsys
    real(kind=kreal), intent(out)    :: outsys(3, 3)
    integer, intent(out)             :: ierr

    real(kind=kreal) :: f, xyza(3), xyzb(3), xyzc(3)
    integer :: stype

    ierr = 0
    stype = mod( coordsys%sys_type, 10 )

    if( stype==0 ) then  ! given coordinates
      outsys = coordsys%CoordSys
    elseif( stype>=1 ) then    ! given nodes id
      xyza = coords(1,:)-coords(3,:)
      xyzb = coords(2,:)-coords(3,:)
      call cross_product(xyza,xyzb,xyzc)
      f = dsqrt( dot_product( xyza, xyza ) )
      outsys(1,:) = xyza/f
      f = dsqrt( dot_product( xyzc, xyzc ) )
      outsys(3,:) = xyzc/f
      call cross_product(outsys(3,:), outsys(1,:), outsys(2,:) )
    endif
  end subroutine

  subroutine fstr_RotInfo_init(n, rinfo)
    integer, intent(in) :: n
    type(tRotInfo), intent(inout) :: rinfo

    integer :: i

    if( n < 1 ) return

    rinfo%n_rot = n
    allocate(rinfo%conds(n))
    do i=1,n
      rinfo%conds(i)%active = .false.
      rinfo%conds(i)%center_ngrp_id = -1
      rinfo%conds(i)%torque_ngrp_id = -1
      rinfo%conds(i)%vec(1:3) = 0.d0
    enddo
  end subroutine

  !> Put the value of a group with ROT_CENTER into the rotation rid. Its DOFs give the axis
  subroutine fstr_RotInfo_set(rinfo, rid, center_ngrp_id, torque_ngrp_id, ityp, val)
    type(tRotInfo), intent(inout) :: rinfo
    integer, intent(in)           :: rid
    integer, intent(in)           :: center_ngrp_id
    integer, intent(in)           :: torque_ngrp_id
    integer, intent(in)           :: ityp !< first DOF*10 + last DOF
    real(kind=kreal), intent(in)  :: val

    integer :: idof

    if( .not. rinfo%conds(rid)%active ) then
      rinfo%conds(rid)%active = .true.
      rinfo%conds(rid)%center_ngrp_id = center_ngrp_id
      rinfo%conds(rid)%torque_ngrp_id = torque_ngrp_id
    endif
    do idof = ityp/10, mod(ityp,10)
      rinfo%conds(rid)%vec(mod(idof-1,3)+1) = val
    enddo
  end subroutine

  subroutine fstr_RotInfo_finalize(rinfo)
    type(tRotInfo), intent(inout) :: rinfo

    rinfo%n_rot = 0
    if( associated(rinfo%conds)) deallocate(rinfo%conds)
  end subroutine

end module
