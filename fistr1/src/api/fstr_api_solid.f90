!-------------------------------------------------------------------------------
! Copyright (c) 2026 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------

module fstr_api_solid
  use iso_c_binding
  use m_fstr
  implicit none

contains

  !> @brief Generating solid analysis handler
  !! @return Solid analysis handler of type(c_ptr)
  type(c_ptr) function fstr_api_solid_new() &
    bind(C,name='fstr_api_solid_new')
    implicit none
    type(fstr_solid), pointer :: fstrSOLID => null()
    allocate(fstrSOLID)
    call fstr_nullify_fstr_solid(fstrSOLID)
    fstr_api_solid_new = c_loc(fstrSOLID)
  end function

  !> @brief Destroying the solid analysis handler
  !! @param[in] solid : Solid analysis handler
  subroutine fstr_api_solid_delete(solid) &
    bind(C,name='fstr_api_solid_delete')
    use m_fstr_setup
    implicit none
    type(c_ptr), value :: solid
    type(fstr_solid), pointer :: fstrSOLID
    call c_f_pointer(cptr=solid, fptr=fstrSOLID)
    call fstr_solid_finalize( fstrSOLID )
    deallocate( fstrSOLID )
  end subroutine

  !> @brief Initialize of the solid analysis derived type
  !! @param[in] solid : A solid analysis handler
  !! @param[in] mesh : A mesh handler
  !! @param[in] param : A parameter handler
  subroutine fstr_api_solid_init(solid,mesh,param) &
    bind(C,name='fstr_api_solid_init')
    use m_fstr_setup
    implicit none

    type(c_ptr), value :: solid
    type(c_ptr), value :: mesh
    type(c_ptr), value :: param
    type(hecmwST_local_mesh), pointer :: hecMESH
    type(fstr_solid), pointer :: fstrSOLID
    type(fstr_param), pointer :: fstrPARAM

    call c_f_pointer(cptr=mesh, fptr=hecMESH)
    call c_f_pointer(cptr=solid, fptr=fstrSOLID)
    call c_f_pointer(cptr=param, fptr=fstrPARAM)

    call fstr_solid_init(fstrSOLID)
    call fstr_solid_init_section(hecMESH,fstrSOLID,fstrPARAM)
    call fstr_solid_init_output(fstrSOLID)
  end subroutine

  !> @brief Retrieve number of material properties
  !! @param[in] solid : A solid analysis handler
  !! @return Number of material properties
  integer(c_int) function fstr_api_solid_nmaterial_tot(solid) &
    bind(C,name='fstr_api_solid_nmaterial_tot')
    implicit none
    type(c_ptr), value :: solid
    type(fstr_solid), pointer :: fstrSOLID
    call c_f_pointer(cptr=solid, fptr=fstrSOLID)
    fstr_api_solid_nmaterial_tot = 0
    if( associated(fstrSOLID%materials) ) then
      fstr_api_solid_nmaterial_tot = size(fstrSOLID%materials)
    endif
  end function

  !> @brief Generate and initialize material properties
  !! @param[in] solid : A solid analysis handler
  !! @param[in] n : Number of materials
  subroutine fstr_api_solid_init_material(solid,n) &
    bind(C,name='fstr_api_solid_init_material')
    implicit none
    type(c_ptr), value :: solid
    integer(c_int), value, intent(in) :: n
    type(fstr_solid), pointer :: fstrSOLID
    integer :: i

    call c_f_pointer(cptr=solid, fptr=fstrSOLID)
    allocate( fstrSOLID%materials( n ) )
    do i = 1, n
      call initMaterial(fstrSOLID%materials(i))
    enddo
  end subroutine

  integer(c_int) function fstr_api_solid_boundary_ngrp_tot(solid) &
    bind(C,name='fstr_api_solid_boundary_ngrp_tot')
    implicit none
    type(c_ptr), value :: solid
    type(fstr_solid), pointer :: fstrSOLID
    call c_f_pointer(cptr=solid, fptr=fstrSOLID)
    fstr_api_solid_boundary_ngrp_tot = fstrSOLID%BOUNDARY_ngrp_tot
  end function

  subroutine fstr_api_solid_init_boundary(solid,ngrp_tot) &
    bind(C,name='fstr_api_solid_init_boundary')
    implicit none
    type(c_ptr), value :: solid
    integer(c_int), value :: ngrp_tot
    type(fstr_solid), pointer :: fstrSOLID
    call c_f_pointer(cptr=solid, fptr=fstrSOLID)
    fstrSOLID%BOUNDARY_ngrp_tot = ngrp_tot
    allocate( fstrSOLID%BOUNDARY_ngrp_GRPID(ngrp_tot) )
    allocate( fstrSOLID%BOUNDARY_ngrp_ID(ngrp_tot) )
    allocate( fstrSOLID%BOUNDARY_ngrp_type(ngrp_tot) )
    allocate( fstrSOLID%BOUNDARY_ngrp_amp(ngrp_tot) )
    allocate( fstrSOLID%BOUNDARY_ngrp_val(ngrp_tot) )
    allocate( fstrSOLID%BOUNDARY_ngrp_istot(ngrp_tot) )
  end subroutine

  subroutine fstr_api_solid_set_boundary(solid,i,grpid,id,type,amp,val,istot) &
    bind(C,name='fstr_api_solid_set_boundary')
    implicit none
    type(c_ptr), value :: solid
    integer(c_int), value :: i
    integer(c_int), value :: grpid
    integer(c_int), value :: id
    integer(c_int), value :: type
    integer(c_int), value :: amp
    real(c_double), value :: val
    integer(c_int), value :: istot
    type(fstr_solid), pointer :: fstrSOLID
    call c_f_pointer(cptr=solid, fptr=fstrSOLID)
    fstrSOLID%BOUNDARY_ngrp_GRPID(i) = grpid
    fstrSOLID%BOUNDARY_ngrp_ID(i) = id
    fstrSOLID%BOUNDARY_ngrp_type(i) = type
    fstrSOLID%BOUNDARY_ngrp_amp(i) = amp
    fstrSOLID%BOUNDARY_ngrp_val(i) = val
    fstrSOLID%BOUNDARY_ngrp_istot(i) = istot
  end subroutine

  subroutine fstr_api_solid_get_boundary(solid,i,grpid,id,type,amp,val,istot) &
    bind(C,name='fstr_api_solid_get_boundary')
    implicit none
    type(c_ptr), value :: solid
    integer(c_int), value :: i
    integer(c_int) :: grpid
    integer(c_int) :: id
    integer(c_int) :: type
    integer(c_int) :: amp
    real(c_double) :: val
    integer(c_int) :: istot
    type(fstr_solid), pointer :: fstrSOLID
    call c_f_pointer(cptr=solid, fptr=fstrSOLID)
    grpid = fstrSOLID%BOUNDARY_ngrp_GRPID(i)
    id = fstrSOLID%BOUNDARY_ngrp_ID(i)
    type = fstrSOLID%BOUNDARY_ngrp_type(i)
    amp = fstrSOLID%BOUNDARY_ngrp_amp(i)
    val = fstrSOLID%BOUNDARY_ngrp_val(i)
    istot = fstrSOLID%BOUNDARY_ngrp_istot(i)
  end subroutine

  integer(c_int) function fstr_api_solid_velocity_ngrp_tot(solid) &
    bind(C,name='fstr_api_solid_velocity_ngrp_tot')
    implicit none
    type(c_ptr), value :: solid
    type(fstr_solid), pointer :: fstrSOLID
    call c_f_pointer(cptr=solid, fptr=fstrSOLID)
    fstr_api_solid_velocity_ngrp_tot = fstrSOLID%VELOCITY_ngrp_tot
  end function

  subroutine fstr_api_solid_init_velocity(solid,ngrp_tot,type) &
    bind(C,name='fstr_api_solid_init_velocity')
    implicit none
    type(c_ptr), value :: solid
    integer(c_int), value :: ngrp_tot
    integer(c_int), value :: type
    type(fstr_solid), pointer :: fstrSOLID
    call c_f_pointer(cptr=solid, fptr=fstrSOLID)
    fstrSOLID%VELOCITY_type=type
    fstrSOLID%VELOCITY_ngrp_tot=ngrp_tot
    allocate( fstrSOLID%VELOCITY_ngrp_GRPID(ngrp_tot) )
    allocate( fstrSOLID%VELOCITY_ngrp_ID(ngrp_tot) )
    allocate( fstrSOLID%VELOCITY_ngrp_type(ngrp_tot) )
    allocate( fstrSOLID%VELOCITY_ngrp_amp(ngrp_tot) )
    allocate( fstrSOLID%VELOCITY_ngrp_val(ngrp_tot) )
  end subroutine

  subroutine fstr_api_solid_set_velocity(solid,i,grpid,id,type,amp,val) &
    bind(C,name='fstr_api_solid_set_velocity')
    implicit none
    type(c_ptr), value :: solid
    integer(c_int), value :: i
    integer(c_int), value :: grpid
    integer(c_int), value :: id
    integer(c_int), value :: type
    integer(c_int), value :: amp
    real(c_double), value :: val
    type(fstr_solid), pointer :: fstrSOLID
    call c_f_pointer(cptr=solid, fptr=fstrSOLID)
    fstrSOLID%VELOCITY_ngrp_GRPID(i) = grpid
    fstrSOLID%VELOCITY_ngrp_ID(i) = id
    fstrSOLID%VELOCITY_ngrp_type(i) = type
    fstrSOLID%VELOCITY_ngrp_amp(i) = amp
    fstrSOLID%VELOCITY_ngrp_val(i) = val
  end subroutine

  subroutine fstr_api_solid_get_velocity(solid,i,grpid,id,type,amp,val) &
    bind(C,name='fstr_api_solid_get_velocity')
    implicit none
    type(c_ptr), value :: solid
    integer(c_int), value :: i
    integer(c_int) :: grpid
    integer(c_int) :: id
    integer(c_int) :: type
    integer(c_int) :: amp
    real(c_double) :: val
    type(fstr_solid), pointer :: fstrSOLID
    call c_f_pointer(cptr=solid, fptr=fstrSOLID)
    grpid = fstrSOLID%VELOCITY_ngrp_GRPID(i)
    id = fstrSOLID%VELOCITY_ngrp_ID(i)
    type = fstrSOLID%VELOCITY_ngrp_type(i)
    amp = fstrSOLID%VELOCITY_ngrp_amp(i)
    val = fstrSOLID%VELOCITY_ngrp_val(i)
  end subroutine

  integer(c_int) function fstr_api_solid_acceleration_ngrp_tot(solid) &
    bind(C,name='fstr_api_solid_acceleration_ngrp_tot')
    implicit none
    type(c_ptr), value :: solid
    type(fstr_solid), pointer :: fstrSOLID
    call c_f_pointer(cptr=solid, fptr=fstrSOLID)
    fstr_api_solid_acceleration_ngrp_tot = fstrSOLID%ACCELERATION_ngrp_tot
  end function

  subroutine fstr_api_solid_init_acceleration(solid,ngrp_tot,type) &
    bind(C,name='fstr_api_solid_init_acceleration')
    implicit none
    type(c_ptr), value :: solid
    integer(c_int), value :: ngrp_tot
    integer(c_int), value :: type
    type(fstr_solid), pointer :: fstrSOLID
    call c_f_pointer(cptr=solid, fptr=fstrSOLID)
    fstrSOLID%ACCELERATION_type=type
    fstrSOLID%ACCELERATION_ngrp_tot=ngrp_tot
    allocate( fstrSOLID%ACCELERATION_ngrp_GRPID(ngrp_tot) )
    allocate( fstrSOLID%ACCELERATION_ngrp_ID(ngrp_tot) )
    allocate( fstrSOLID%ACCELERATION_ngrp_type(ngrp_tot) )
    allocate( fstrSOLID%ACCELERATION_ngrp_amp(ngrp_tot) )
    allocate( fstrSOLID%ACCELERATION_ngrp_val(ngrp_tot) )
  end subroutine

  subroutine fstr_api_solid_set_acceleration(solid,i,grpid,id,type,amp,val) &
    bind(C,name='fstr_api_solid_set_acceleration')
    implicit none
    type(c_ptr), value :: solid
    integer(c_int), value :: i
    integer(c_int), value :: grpid
    integer(c_int), value :: id
    integer(c_int), value :: type
    integer(c_int), value :: amp
    real(c_double), value :: val
    type(fstr_solid), pointer :: fstrSOLID
    call c_f_pointer(cptr=solid, fptr=fstrSOLID)
    fstrSOLID%ACCELERATION_ngrp_GRPID(i) = grpid
    fstrSOLID%ACCELERATION_ngrp_ID(i) = id
    fstrSOLID%ACCELERATION_ngrp_type(i) = type
    fstrSOLID%ACCELERATION_ngrp_amp(i) = amp
    fstrSOLID%ACCELERATION_ngrp_val(i) = val
  end subroutine

  subroutine fstr_api_solid_get_acceleration(solid,i,grpid,id,type,amp,val) &
    bind(C,name='fstr_api_solid_get_acceleration')
    implicit none
    type(c_ptr), value :: solid
    integer(c_int), value :: i
    integer(c_int) :: grpid
    integer(c_int) :: id
    integer(c_int) :: type
    integer(c_int) :: amp
    real(c_double) :: val
    type(fstr_solid), pointer :: fstrSOLID
    call c_f_pointer(cptr=solid, fptr=fstrSOLID)
    grpid = fstrSOLID%ACCELERATION_ngrp_GRPID(i)
    id = fstrSOLID%ACCELERATION_ngrp_ID(i)
    type = fstrSOLID%ACCELERATION_ngrp_type(i)
    amp = fstrSOLID%ACCELERATION_ngrp_amp(i)
    val = fstrSOLID%ACCELERATION_ngrp_val(i)
  end subroutine

  integer(c_int) function fstr_api_solid_cload_ngrp_tot(solid) &
    bind(C,name='fstr_api_solid_cload_ngrp_tot')
    implicit none
    type(c_ptr), value :: solid
    type(fstr_solid), pointer :: fstrSOLID
    call c_f_pointer(cptr=solid, fptr=fstrSOLID)
    fstr_api_solid_cload_ngrp_tot = fstrSOLID%CLOAD_ngrp_tot
  end function

  subroutine fstr_api_solid_init_cload(solid,ngrp_tot) &
    bind(C,name='fstr_api_solid_init_cload')
    implicit none
    type(c_ptr), value :: solid
    integer(c_int), value :: ngrp_tot
    type(fstr_solid), pointer :: fstrSOLID
    call c_f_pointer(cptr=solid, fptr=fstrSOLID)
    fstrSOLID%CLOAD_ngrp_tot=ngrp_tot
    allocate( fstrSOLID%CLOAD_ngrp_GRPID(ngrp_tot) )
    allocate( fstrSOLID%CLOAD_ngrp_ID(ngrp_tot) )
    allocate( fstrSOLID%CLOAD_ngrp_DOF(ngrp_tot) )
    allocate( fstrSOLID%CLOAD_ngrp_amp(ngrp_tot) )
    allocate( fstrSOLID%CLOAD_ngrp_val(ngrp_tot) )
  end subroutine

  subroutine fstr_api_solid_set_cload(solid,i,grpid,id,dof,amp,val) &
    bind(C,name='fstr_api_solid_set_cload')
    implicit none
    type(c_ptr), value :: solid
    integer(c_int), value :: i
    integer(c_int), value :: grpid
    integer(c_int), value :: id
    integer(c_int), value :: dof
    integer(c_int), value :: amp
    real(c_double), value :: val
    type(fstr_solid), pointer :: fstrSOLID
    call c_f_pointer(cptr=solid, fptr=fstrSOLID)
    fstrSOLID%CLOAD_ngrp_GRPID(i) = grpid
    fstrSOLID%CLOAD_ngrp_ID(i) = id
    fstrSOLID%CLOAD_ngrp_DOF(i) = dof
    fstrSOLID%CLOAD_ngrp_amp(i) = amp
    fstrSOLID%CLOAD_ngrp_val(i) = val
  end subroutine

  subroutine fstr_api_solid_get_cload(solid,i,grpid,id,dof,amp,val) &
    bind(C,name='fstr_api_solid_get_cload')
    implicit none
    type(c_ptr), value :: solid
    integer(c_int), value :: i
    integer(c_int) :: grpid
    integer(c_int) :: id
    integer(c_int) :: dof
    integer(c_int) :: amp
    real(c_double) :: val
    type(fstr_solid), pointer :: fstrSOLID
    call c_f_pointer(cptr=solid, fptr=fstrSOLID)
    grpid = fstrSOLID%CLOAD_ngrp_GRPID(i)
    id = fstrSOLID%CLOAD_ngrp_ID(i)
    dof = fstrSOLID%CLOAD_ngrp_DOF(i)
    amp = fstrSOLID%CLOAD_ngrp_amp(i)
    val = fstrSOLID%CLOAD_ngrp_val(i)
  end subroutine

  integer(c_int) function fstr_api_solid_dload_ngrp_tot(solid) &
    bind(C,name='fstr_api_solid_dload_ngrp_tot')
    implicit none
    type(c_ptr), value :: solid
    type(fstr_solid), pointer :: fstrSOLID
    call c_f_pointer(cptr=solid, fptr=fstrSOLID)
    fstr_api_solid_dload_ngrp_tot = fstrSOLID%DLOAD_ngrp_tot
  end function

  subroutine fstr_api_solid_init_dload(solid,ngrp_tot,follow) &
    bind(C,name='fstr_api_solid_init_dload')
    implicit none
    type(c_ptr), value :: solid
    integer(c_int), value :: ngrp_tot
    integer(c_int), value :: follow
    type(fstr_solid), pointer :: fstrSOLID
    call c_f_pointer(cptr=solid, fptr=fstrSOLID)
    fstrSOLID%DLOAD_ngrp_tot=ngrp_tot
    fstrSOLID%DLOAD_follow=follow
    allocate( fstrSOLID%DLOAD_ngrp_GRPID(ngrp_tot) )
    allocate( fstrSOLID%DLOAD_ngrp_ID(ngrp_tot) )
    allocate( fstrSOLID%DLOAD_ngrp_LID(ngrp_tot) )
    allocate( fstrSOLID%DLOAD_ngrp_amp(ngrp_tot) )
    allocate( fstrSOLID%DLOAD_ngrp_params(0:6,ngrp_tot) )
  end subroutine

  subroutine fstr_api_solid_set_dload(solid,i,grpid,id,lid,amp,params) &
    bind(C,name='fstr_api_solid_set_dload')
    implicit none
    type(c_ptr), value :: solid
    integer(c_int), value :: i
    integer(c_int), value :: grpid
    integer(c_int), value :: id
    integer(c_int), value :: lid
    integer(c_int), value :: amp
    real(c_double) :: params(*)
    type(fstr_solid), pointer :: fstrSOLID
    integer :: j
    call c_f_pointer(cptr=solid, fptr=fstrSOLID)
    fstrSOLID%DLOAD_ngrp_GRPID(i) = grpid
    fstrSOLID%DLOAD_ngrp_ID(i) = id
    fstrSOLID%DLOAD_ngrp_LID(i) = lid
    fstrSOLID%DLOAD_ngrp_amp(i) = amp
    fstrSOLID%DLOAD_ngrp_params(0:6,i) = params(1:7)
  end subroutine

  subroutine fstr_api_solid_get_dload(solid,i,grpid,id,lid,amp,params) &
    bind(C,name='fstr_api_solid_get_dload')
    implicit none
    type(c_ptr), value :: solid
    integer(c_int), value :: i
    integer(c_int) :: grpid
    integer(c_int) :: id
    integer(c_int) :: lid
    integer(c_int) :: amp
    real(c_double) :: params(*)
    type(fstr_solid), pointer :: fstrSOLID
    integer :: j
    call c_f_pointer(cptr=solid, fptr=fstrSOLID)
    grpid = fstrSOLID%DLOAD_ngrp_GRPID(i)
    id = fstrSOLID%DLOAD_ngrp_ID(i)
    lid = fstrSOLID%DLOAD_ngrp_LID(i)
    amp = fstrSOLID%DLOAD_ngrp_amp(i)
    params(1:7) = fstrSOLID%DLOAD_ngrp_params(0:6,i)
  end subroutine

  integer(c_int) function fstr_api_solid_temp_ngrp_tot(solid) &
    bind(C,name='fstr_api_solid_temp_ngrp_tot')
    implicit none
    type(c_ptr), value :: solid
    type(fstr_solid), pointer :: fstrSOLID
    call c_f_pointer(cptr=solid, fptr=fstrSOLID)
    fstr_api_solid_temp_ngrp_tot = fstrSOLID%TEMP_ngrp_tot
  end function

  subroutine fstr_api_solid_init_temp(solid,ngrp_tot,irres,tstep,interval,rtype,factor) &
    bind(C,name='fstr_api_solid_init_temp')
    implicit none
    type(c_ptr), value :: solid
    integer(c_int), value :: ngrp_tot
    integer(c_int), value :: irres
    integer(c_int), value :: tstep
    integer(c_int), value :: interval
    integer(c_int), value :: rtype
    real(c_double), value :: factor
    type(fstr_solid), pointer :: fstrSOLID
    call c_f_pointer(cptr=solid, fptr=fstrSOLID)
    fstrSOLID%TEMP_ngrp_tot=ngrp_tot
    fstrSOLID%TEMP_irres=irres
    fstrSOLID%TEMP_tstep=tstep
    fstrSOLID%TEMP_interval=interval
    fstrSOLID%TEMP_rtype=rtype
    fstrSOLID%TEMP_FACTOR=factor
    allocate( fstrSOLID%TEMP_ngrp_GRPID(ngrp_tot) )
    allocate( fstrSOLID%TEMP_ngrp_ID(ngrp_tot) )
    allocate( fstrSOLID%TEMP_ngrp_val(ngrp_tot) )
  end subroutine

  subroutine fstr_api_solid_set_temp(solid,i,grpid,id,val) &
    bind(C,name='fstr_api_solid_set_temp')
    implicit none
    type(c_ptr), value :: solid
    integer(c_int), value :: i
    integer(c_int), value :: grpid
    integer(c_int), value :: id
    real(c_double), value :: val
    type(fstr_solid), pointer :: fstrSOLID
    call c_f_pointer(cptr=solid, fptr=fstrSOLID)
    fstrSOLID%TEMP_ngrp_GRPID(i) = grpid
    fstrSOLID%TEMP_ngrp_ID(i) = id
    fstrSOLID%TEMP_ngrp_val(i) = val
  end subroutine

  subroutine fstr_api_solid_get_temp(solid,i,grpid,id,val) &
    bind(C,name='fstr_api_solid_get_temp')
    implicit none
    type(c_ptr), value :: solid
    integer(c_int), value :: i
    integer(c_int) :: grpid
    integer(c_int) :: id
    real(c_double) :: val
    type(fstr_solid), pointer :: fstrSOLID
    call c_f_pointer(cptr=solid, fptr=fstrSOLID)
    grpid = fstrSOLID%TEMP_ngrp_GRPID(i)
    id = fstrSOLID%TEMP_ngrp_ID(i)
    val = fstrSOLID%TEMP_ngrp_val(i)
  end subroutine

  integer(c_int) function fstr_api_solid_spring_ngrp_tot(solid) &
    bind(C,name='fstr_api_solid_spring_ngrp_tot')
    implicit none
    type(c_ptr), value :: solid
    type(fstr_solid), pointer :: fstrSOLID
    call c_f_pointer(cptr=solid, fptr=fstrSOLID)
    fstr_api_solid_spring_ngrp_tot = fstrSOLID%SPRING_ngrp_tot
  end function

  subroutine fstr_api_solid_init_spring(solid,ngrp_tot) &
    bind(C,name='fstr_api_solid_init_spring')
    implicit none
    type(c_ptr), value :: solid
    integer(c_int), value :: ngrp_tot
    type(fstr_solid), pointer :: fstrSOLID
    call c_f_pointer(cptr=solid, fptr=fstrSOLID)
    fstrSOLID%SPRING_ngrp_tot=ngrp_tot
    allocate( fstrSOLID%SPRING_ngrp_GRPID(ngrp_tot) )
    allocate( fstrSOLID%SPRING_ngrp_ID(ngrp_tot) )
    allocate( fstrSOLID%SPRING_ngrp_DOF(ngrp_tot) )
    allocate( fstrSOLID%SPRING_ngrp_amp(ngrp_tot) )
    allocate( fstrSOLID%SPRING_ngrp_val(ngrp_tot) )
    allocate( fstrSOLID%SPRING_incremental(ngrp_tot) )
  end subroutine

  subroutine fstr_api_solid_set_spring(solid,i,grpid,id,dof,amp,val,incremental) &
    bind(C,name='fstr_api_solid_set_spring')
    implicit none
    type(c_ptr), value :: solid
    integer(c_int), value :: i
    integer(c_int), value :: grpid
    integer(c_int), value :: id
    integer(c_int), value :: dof
    integer(c_int), value :: amp
    real(c_double), value :: val
    integer(c_int), value :: incremental
    type(fstr_solid), pointer :: fstrSOLID
    call c_f_pointer(cptr=solid, fptr=fstrSOLID)
    fstrSOLID%SPRING_ngrp_GRPID(i) = grpid
    fstrSOLID%SPRING_ngrp_ID(i) = id
    fstrSOLID%SPRING_ngrp_DOF(i) = dof
    fstrSOLID%SPRING_ngrp_amp(i) = amp
    fstrSOLID%SPRING_ngrp_val(i) = val
    fstrSOLID%SPRING_incremental(i) = incremental
  end subroutine

  subroutine fstr_api_solid_get_spring(solid,i,grpid,id,dof,amp,val,incremental) &
    bind(C,name='fstr_api_solid_get_spring')
    implicit none
    type(c_ptr), value :: solid
    integer(c_int), value :: i
    integer(c_int) :: grpid
    integer(c_int) :: id
    integer(c_int) :: dof
    integer(c_int) :: amp
    real(c_double) :: val
    integer(c_int) :: incremental
    type(fstr_solid), pointer :: fstrSOLID
    call c_f_pointer(cptr=solid, fptr=fstrSOLID)
    grpid = fstrSOLID%SPRING_ngrp_GRPID(i)
    id = fstrSOLID%SPRING_ngrp_ID(i)
    dof = fstrSOLID%SPRING_ngrp_DOF(i)
    amp = fstrSOLID%SPRING_ngrp_amp(i)
    val = fstrSOLID%SPRING_ngrp_val(i)
    incremental = fstrSOLID%SPRING_incremental(i)
  end subroutine

end module
