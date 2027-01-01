!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> \brief This module provides subroutines to store the data read from the cards
!! of solid analysis in fstr_solid: boundary conditions are appended, contact
!! pairs are checked and initialized, and steps are linked to the parameters
!! given by name. The subroutines that the readers of any input file format can
!! call belong here. They take the values already read, and read no input file.
!! The checks after all the cards are read do not belong here:
!! fstr_setup_finish calls them.
!! header_name is the card name shown in error messages. A blank name of
!! amplitude or rotation center means that it is not given.
module m_fstr_solid_append
  use m_fstr
  use hecmw_setup_util, only &
    : node_grp_name_to_id_ex &
    , elem_grp_name_to_id_ex &
    , surf_grp_name_to_id_ex &
    , hecmw_streqr &
    , hecmw_expand_integer_array &
    , hecmw_expand_real_array
  use fstr_setup_util, only &
    : amp_name_to_id &
    , dload_grp_name_to_id_ex &
    , fstr_setup_util_err_stop
  implicit none

contains

  !> Fix the convergence criteria of a step from !STEP and the !CONVERG_PARAM it refers to
  subroutine fstr_setup_step_convergence( stepinfo, cpname, cnvparam, istep )
    implicit none
    type( step_info ), intent(inout)  :: stepinfo       !< step info
    character(len=*), intent(in)      :: cpname         !< CONVERGPARAM of !STEP
    type( tParamConverg ), intent(in) :: cnvparam(0:)   !< !CONVERG_PARAM read so far; 0 gives none
    integer(kind=kint), intent(in)    :: istep          !< step number

    integer(kind=kint) :: i, id
    character(len=128) :: msg

    id = 0
    if( len_trim(cpname) > 0 ) then
      do i=1,ubound(cnvparam,1)
        if( hecmw_streqr( cnvparam(i)%name, cpname ) ) then
          id = i; exit
        endif
      enddo
      if( id == 0 ) then
        call fstr_setup_util_err_stop( &
          '### Error: CONVERG_PARAM referred to by STEP is not defined before it : '//trim(cpname) )
      endif
    endif

    call setup_stepInfo_converg( stepinfo, cnvparam(id) )

    if( .not. any( stepinfo%cnv_check(kcnvResidual:kcnvCorrection, kcnvTranslation:kcnvRotation, :) ) ) then
      write(msg,'(a,i0)') '### Error: RESIDUAL and CORRECTION are all SKIP in step : ', istep
      call fstr_setup_util_err_stop( trim(msg) )
    endif

  end subroutine fstr_setup_step_convergence

  !> Links step_ctrl(istep), whose step is already read, to !TIME_POINTS, !AUTOINC_PARAM and
  !> !CONVERG_PARAM given by name, and keeps the !DYNAMIC time increment for a fixed increment without DTIME.
  subroutine fstr_setup_step_links( fstrPARAM, fstrSOLID, fstrDYNAMIC, istep, tp_name, ainc_name, cnv_name, &
      & dtime_given )
    implicit none
    type(fstr_param)               :: fstrPARAM
    type(fstr_solid)               :: fstrSOLID
    type(fstr_dynamic)             :: fstrDYNAMIC
    integer(kind=kint), intent(in) :: istep          !< step number
    character(len=*), intent(in)   :: tp_name        !< name of !TIME_POINTS
    character(len=*), intent(in)   :: ainc_name      !< name of !AUTOINC_PARAM
    character(len=*), intent(in)   :: cnv_name       !< name of !CONVERG_PARAM
    logical, intent(in)            :: dtime_given    !< the second line of !STEP is given

    integer(kind=kint) :: i

    call fstr_setup_step_convergence( fstrSOLID%step_ctrl(istep), cnv_name, fstrPARAM%cnvparam, istep )
    ! For DYNAMIC fixed-increment: without DTIME, keep the !DYNAMIC time increment while preserving !STEP duration.
    ! fstr_ctrl_get_ISTEP sets initdt=1/num_substep when DTIME is omitted, which is wrong for DYNAMIC.
    ! Only override initdt/mindt/maxdt; keep elapsetime and num_substep as-is.
    if( fstrPARAM%solution_type==kstDYNAMIC .and. &
      & fstrSOLID%step_ctrl(istep)%inc_type == stepFixedInc ) then
      if( .not. dtime_given ) fstrSOLID%step_ctrl(istep)%initdt = fstrDYNAMIC%t_delta
      fstrSOLID%step_ctrl(istep)%mindt       = fstrSOLID%step_ctrl(istep)%initdt
      fstrSOLID%step_ctrl(istep)%maxdt       = fstrSOLID%step_ctrl(istep)%initdt
    endif
    if( associated(fstrPARAM%timepoints) ) then
      do i=1,size(fstrPARAM%timepoints)
        if( hecmw_streqr( fstrPARAM%timepoints(i)%name, tp_name ) ) then
          fstrSOLID%step_ctrl(istep)%timepoint_id = i; exit
        endif
      enddo
    endif
    if( associated(fstrPARAM%ainc) ) then
      do i=1,size(fstrPARAM%ainc)-1
        if( hecmw_streqr( fstrPARAM%ainc(i)%name, ainc_name ) ) then
          fstrSOLID%step_ctrl(istep)%AincParam_id = i; exit
        endif
      enddo
    endif
  end subroutine fstr_setup_step_links

  !-----------------------------------------------------------------------------!
  !> Append !BOUNDARY                                                           !
  !-----------------------------------------------------------------------------!
  !> With n = 0, only the group of rotation center is counted.
  subroutine fstr_solid_append_boundary( hecMESH, fstrSOLID, header_name, gid, istot, rotc_name, &
      amp_name, n, grp_names, dof_ids, dof_ide, vals )
    implicit none
    type(hecmwST_local_mesh), target          :: hecMESH
    type(fstr_solid)                          :: fstrSOLID
    character(len=*), intent(in)              :: header_name
    integer(kind=kint), intent(in)            :: gid
    integer(kind=kint), intent(in)            :: istot
    character(len=HECMW_NAME_LEN), intent(in) :: rotc_name
    character(len=HECMW_NAME_LEN), intent(in) :: amp_name
    integer(kind=kint), intent(in)            :: n
    character(len=HECMW_NAME_LEN), intent(in) :: grp_names(:)
    integer(kind=kint), intent(in)            :: dof_ids(:)
    integer(kind=kint), intent(in)            :: dof_ide(:)
    real(kind=kreal), intent(in)              :: vals(:)

    character(len=HECMW_NAME_LEN) :: rotc(1)
    integer(kind=kint) :: amp_id, rotc_id(1), n_rotc
    integer(kind=kint) :: i, old_size, new_size

    rotc_id = -1
    n_rotc = -1
    if( rotc_name /= ' ' ) then
      if( istot /= 0 ) call fstr_setup_util_err_stop( 'fstr control file error : '//header_name// &
        ' : rotational boundary cannot be specified with total value' )
      fstrSOLID%BOUNDARY_ngrp_rot = fstrSOLID%BOUNDARY_ngrp_rot + 1
      n_rotc = fstrSOLID%BOUNDARY_ngrp_rot
      rotc(1) = rotc_name
      call node_grp_name_to_id_ex( hecMESH, header_name//',ROT_CENTER=', 1, rotc, rotc_id )
    endif

    if( n == 0 ) return
    old_size = fstrSOLID%BOUNDARY_ngrp_tot
    new_size = old_size + n
    fstrSOLID%BOUNDARY_ngrp_tot = new_size
    call hecmw_expand_integer_array (fstrSOLID%BOUNDARY_ngrp_GRPID, old_size, new_size )
    call hecmw_expand_integer_array (fstrSOLID%BOUNDARY_ngrp_ID,    old_size, new_size )
    call hecmw_expand_integer_array (fstrSOLID%BOUNDARY_ngrp_type,  old_size, new_size )
    call hecmw_expand_real_array    (fstrSOLID%BOUNDARY_ngrp_val,   old_size, new_size )
    call hecmw_expand_integer_array (fstrSOLID%BOUNDARY_ngrp_amp,   old_size, new_size )
    call hecmw_expand_integer_array (fstrSOLID%BOUNDARY_ngrp_istot, old_size, new_size )
    call hecmw_expand_integer_array (fstrSOLID%BOUNDARY_ngrp_rotID, old_size, new_size )
    call hecmw_expand_integer_array (fstrSOLID%BOUNDARY_ngrp_centerID, old_size, new_size )

    call amp_name_to_id( hecMESH, header_name, amp_name, amp_id )
    fstrSOLID%BOUNDARY_ngrp_GRPID(old_size+1:new_size) = gid
    call node_grp_name_to_id_ex( hecMESH, header_name, n, grp_names, fstrSOLID%BOUNDARY_ngrp_ID(old_size+1:))
    fstrSOLID%BOUNDARY_ngrp_istot(old_size+1:new_size) = istot

    ! set up information about rotation ( default value is set if ROT_CENTER is not given.)
    fstrSOLID%BOUNDARY_ngrp_rotID(old_size+1:) = n_rotc
    fstrSOLID%BOUNDARY_ngrp_centerID(old_size+1:) = rotc_id(1)

    do i = 1, n
      if( (dof_ids(i) < 1).or.(6 < dof_ids(i)).or.(dof_ide(i) < 1).or.(6 < dof_ide(i)) ) then
        call fstr_setup_util_err_stop( 'fstr control file error : '//header_name// &
          ' : range of dof_ids and dof_ide is from 1 to 6' )
      end if
      if( n_rotc > 0 .and. hecMESH%n_dof == 2 ) then
        if( dof_ids(i) /= dof_ide(i) .or. mod(dof_ids(i),3) /= 0 ) call fstr_setup_util_err_stop( &
          'fstr control file error : '//header_name//' : ROT_CENTER of a 2D model takes only dof 3 or 6 (about the z-axis)' )
      end if
      fstrSOLID%BOUNDARY_ngrp_val(old_size+i) = vals(i)
      fstrSOLID%BOUNDARY_ngrp_type(old_size+i) = 10 * dof_ids(i) + dof_ide(i)
      fstrSOLID%BOUNDARY_ngrp_amp(old_size+i) = amp_id
    end do

  end subroutine fstr_solid_append_boundary

  !-----------------------------------------------------------------------------!
  !> Append !CLOAD                                                              !
  !-----------------------------------------------------------------------------!
  !> With n = 0, only the group of rotation center is counted.
  subroutine fstr_solid_append_cload( hecMESH, fstrSOLID, header_name, gid, rotc_name, &
      amp_name, n, grp_names, dofs, vals )
    implicit none
    type(hecmwST_local_mesh), target          :: hecMESH
    type(fstr_solid)                          :: fstrSOLID
    character(len=*), intent(in)              :: header_name
    integer(kind=kint), intent(in)            :: gid
    character(len=HECMW_NAME_LEN), intent(in) :: rotc_name
    character(len=HECMW_NAME_LEN), intent(in) :: amp_name
    integer(kind=kint), intent(in)            :: n
    character(len=HECMW_NAME_LEN), intent(in) :: grp_names(:)
    integer(kind=kint), intent(in)            :: dofs(:)
    real(kind=kreal), intent(in)              :: vals(:)

    character(len=HECMW_NAME_LEN) :: rotc(1)
    integer(kind=kint) :: amp_id, rotc_id(1), n_rotc
    integer(kind=kint) :: i, old_size, new_size
    integer(kind=kint) :: ngrp_id, nnode_grp
    character(len=HECMW_MSG_LEN) :: msg(2)

    rotc_id = -1
    n_rotc = -1
    if( rotc_name /= ' ' ) then
      fstrSOLID%CLOAD_ngrp_rot = fstrSOLID%CLOAD_ngrp_rot + 1
      n_rotc = fstrSOLID%CLOAD_ngrp_rot
      rotc(1) = rotc_name
      call node_grp_name_to_id_ex( hecMESH, header_name//',ROT_CENTER=', 1, rotc, rotc_id )
    endif

    if( n == 0 ) return
    old_size = fstrSOLID%CLOAD_ngrp_tot
    new_size = old_size + n
    fstrSOLID%CLOAD_ngrp_tot = new_size
    call hecmw_expand_integer_array ( fstrSOLID%CLOAD_ngrp_GRPID, old_size, new_size )
    call hecmw_expand_integer_array ( fstrSOLID%CLOAD_ngrp_ID,  old_size, new_size )
    call hecmw_expand_integer_array ( fstrSOLID%CLOAD_ngrp_DOF, old_size, new_size )
    call hecmw_expand_real_array    ( fstrSOLID%CLOAD_ngrp_val, old_size, new_size )
    call hecmw_expand_integer_array ( fstrSOLID%CLOAD_ngrp_amp, old_size, new_size )
    call hecmw_expand_integer_array ( fstrSOLID%CLOAD_ngrp_rotID, old_size, new_size )
    call hecmw_expand_integer_array ( fstrSOLID%CLOAD_ngrp_centerID, old_size, new_size )

    ! set up information about torque load ( default value is set if ROT_CENTER is not given.)
    fstrSOLID%CLOAD_ngrp_rotID(old_size+1:) = n_rotc
    fstrSOLID%CLOAD_ngrp_centerID(old_size+1:) = rotc_id(1)

    call amp_name_to_id( hecMESH, header_name, amp_name, amp_id )
    do i=1,n
      if( dofs(i) < 1 .or. 6 < dofs(i) ) call fstr_setup_util_err_stop( &
        'fstr control file error : '//header_name//' : range of dof_id is from 1 to 6' )
      if( n_rotc > 0 .and. hecMESH%n_dof == 2 .and. mod(dofs(i),3) /= 0 ) call fstr_setup_util_err_stop( &
        'fstr control file error : '//header_name//' : ROT_CENTER of a 2D model takes only dof 3 or 6 (about the z-axis)' )
      fstrSOLID%CLOAD_ngrp_amp(old_size+i) = amp_id
      fstrSOLID%CLOAD_ngrp_DOF(old_size+i) = dofs(i)
      fstrSOLID%CLOAD_ngrp_val(old_size+i) = vals(i)
    end do
    fstrSOLID%CLOAD_ngrp_GRPID(old_size+1:new_size) = gid
    call node_grp_name_to_id_ex( hecMESH, header_name, n, grp_names, fstrSOLID%CLOAD_ngrp_ID(old_size+1:))

    ! the refinement adds nodes to the group, so the load given to each node of the group
    ! sums up to more than intended before the refinement
    if( hecMESH%n_refine > 0 ) then
      do i=1,n
        ngrp_id = fstrSOLID%CLOAD_ngrp_ID(old_size+i)
        nnode_grp = hecmw_ngrp_get_number(hecMESH, ngrp_id)
        if( nnode_grp > 1 .and. hecMESH%my_rank == 0 ) then
          msg(1) = ' ### Warning: '//header_name//' on a refined mesh'
          write(msg(2),'(a,a,a,i0,a)') '   node group "', trim(hecMESH%node_group%grp_name(ngrp_id)), &
            '" now has ', nnode_grp, ' nodes; the same load is applied to each of them'
          write(*,'(/a/a/)') trim(msg(1)), trim(msg(2))
          write(ILOG,'(/a/a/)') trim(msg(1)), trim(msg(2))
        endif
      enddo
    endif

  end subroutine fstr_solid_append_cload

  !-----------------------------------------------------------------------------!
  !> Reset !DLOAD                                                        !
  !-----------------------------------------------------------------------------!

  subroutine fstr_expand_dload_array( array, old_size, new_size )
    implicit none
    real(kind=kreal), pointer :: array(:,:)
    integer(kind=kint) :: old_size, new_size, i, j
    real(kind=kreal), pointer :: temp(:,:)

    if( old_size >= new_size ) then
      return
    end if

    if( associated( array ) ) then
      allocate(temp(0:6, old_size))
      temp = array
      deallocate(array)
      allocate(array(0:6, new_size))
      array = 0
      do i=1,old_size
        do j=0,6
          array(j,i) = temp(j,i)
        end do
      end do
      deallocate(temp)
    else
      allocate(array(0:6, new_size))
      array = 0
    end if
  end subroutine fstr_expand_dload_array

  !-----------------------------------------------------------------------------!
  !> Append !DLOAD                                                              !
  !-----------------------------------------------------------------------------!
  !> follow is one value shared by all the DLOAD conditions; each call with n > 0 overwrites it.
  subroutine fstr_solid_append_dload( hecMESH, fstrSOLID, header_name, gid, follow, &
      amp_name, n, grp_names, lids, params )
    implicit none
    type(hecmwST_local_mesh), target          :: hecMESH
    type(fstr_solid)                          :: fstrSOLID
    character(len=*), intent(in)              :: header_name
    integer(kind=kint), intent(in)            :: gid
    integer(kind=kint), intent(in)            :: follow
    character(len=HECMW_NAME_LEN), intent(in) :: amp_name
    integer(kind=kint), intent(in)            :: n
    character(len=HECMW_NAME_LEN), intent(in) :: grp_names(:)
    integer(kind=kint), intent(in)            :: lids(:)
    real(kind=kreal), intent(in)              :: params(0:,:)

    logical, allocatable :: fg_surface(:)
    integer(kind=kint) :: amp_id
    integer(kind=kint) :: i, j, old_size, new_size

    if( n == 0 ) return
    old_size = fstrSOLID%DLOAD_ngrp_tot
    new_size = old_size + n
    fstrSOLID%DLOAD_ngrp_tot = new_size
    call hecmw_expand_integer_array ( fstrSOLID%DLOAD_ngrp_GRPID, old_size, new_size )
    call hecmw_expand_integer_array ( fstrSOLID%DLOAD_ngrp_ID,  old_size, new_size )
    call hecmw_expand_integer_array ( fstrSOLID%DLOAD_ngrp_LID, old_size, new_size )
    call hecmw_expand_integer_array ( fstrSOLID%DLOAD_ngrp_amp, old_size, new_size )
    call fstr_expand_dload_array ( fstrSOLID%DLOAD_ngrp_params, old_size, new_size )

    allocate( fg_surface(n) )
    call amp_name_to_id( hecMESH, header_name, amp_name, amp_id )
    fstrSOLID%DLOAD_follow = follow
    do i=1,n
      fstrSOLID%DLOAD_ngrp_amp(old_size+i) = amp_id
      fstrSOLID%DLOAD_ngrp_LID(old_size+i) = lids(i)
      do j=0, 6
        fstrSOLID%DLOAD_ngrp_params(j,old_size+i) = params(j,i)
      end do
      fg_surface(i) =  ( lids(i) == 100 )
    end do
    fstrSOLID%DLOAD_ngrp_GRPID(old_size+1:new_size) = gid
    call dload_grp_name_to_id_ex( hecMESH, n, grp_names, fg_surface, fstrSOLID%DLOAD_ngrp_ID(old_size+1:))
    deallocate( fg_surface )

  end subroutine fstr_solid_append_dload

  !-----------------------------------------------------------------------------!
  !> Append !TEMPERATURE                                                        !
  !-----------------------------------------------------------------------------!
  !> Not used for the temperature read from a result (TEMP_irres > 0).
  subroutine fstr_solid_append_temperature( hecMESH, fstrSOLID, header_name, gid, n, grp_names, vals )
    implicit none
    type(hecmwST_local_mesh), target          :: hecMESH
    type(fstr_solid)                          :: fstrSOLID
    character(len=*), intent(in)              :: header_name
    integer(kind=kint), intent(in)            :: gid
    integer(kind=kint), intent(in)            :: n
    character(len=HECMW_NAME_LEN), intent(in) :: grp_names(:)
    real(kind=kreal), intent(in)              :: vals(:)

    integer(kind=kint) :: i, old_size, new_size

    if( n == 0 ) return
    old_size = fstrSOLID%TEMP_ngrp_tot
    new_size = old_size + n
    call hecmw_expand_integer_array ( fstrSOLID%TEMP_ngrp_GRPID, old_size, new_size )
    call hecmw_expand_integer_array ( fstrSOLID%TEMP_ngrp_ID, old_size, new_size )
    call hecmw_expand_real_array    ( fstrSOLID%TEMP_ngrp_val,old_size, new_size )

    do i = 1, n
      fstrSOLID%TEMP_ngrp_val(old_size+i) = vals(i)
    enddo
    fstrSOLID%TEMP_ngrp_GRPID(old_size+1:new_size) = gid
    fstrSOLID%TEMP_ngrp_tot = new_size
    call node_grp_name_to_id_ex( hecMESH, header_name, n, grp_names, fstrSOLID%TEMP_ngrp_ID(old_size+1:))

  end subroutine fstr_solid_append_temperature

  !-----------------------------------------------------------------------------!
  !> Append !SPRING                                                             !
  !-----------------------------------------------------------------------------!
  subroutine fstr_solid_append_spring( hecMESH, fstrSOLID, header_name, gid, incremental, &
      amp_name, n, grp_names, dofs, vals )
    implicit none
    type(hecmwST_local_mesh), target          :: hecMESH
    type(fstr_solid)                          :: fstrSOLID
    character(len=*), intent(in)              :: header_name
    integer(kind=kint), intent(in)            :: gid
    integer(kind=kint), intent(in)            :: incremental
    character(len=HECMW_NAME_LEN), intent(in) :: amp_name
    integer(kind=kint), intent(in)            :: n
    character(len=HECMW_NAME_LEN), intent(in) :: grp_names(:)
    integer(kind=kint), intent(in)            :: dofs(:)
    real(kind=kreal), intent(in)              :: vals(:)

    integer(kind=kint) :: amp_id
    integer(kind=kint) :: i, old_size, new_size

    if( n == 0 ) return
    old_size = fstrSOLID%SPRING_ngrp_tot
    new_size = old_size + n
    fstrSOLID%SPRING_ngrp_tot = new_size
    call hecmw_expand_integer_array ( fstrSOLID%SPRING_ngrp_GRPID, old_size, new_size )
    call hecmw_expand_integer_array ( fstrSOLID%SPRING_ngrp_ID,  old_size, new_size )
    call hecmw_expand_integer_array ( fstrSOLID%SPRING_ngrp_DOF, old_size, new_size )
    call hecmw_expand_real_array    ( fstrSOLID%SPRING_ngrp_val, old_size, new_size )
    call hecmw_expand_integer_array ( fstrSOLID%SPRING_ngrp_amp, old_size, new_size )
    call hecmw_expand_integer_array ( fstrSOLID%SPRING_incremental, old_size, new_size )

    call amp_name_to_id( hecMESH, header_name, amp_name, amp_id )
    do i=1,n
      if( dofs(i) < 1 .or. 6 < dofs(i) ) call fstr_setup_util_err_stop( &
        'fstr control file error : '//header_name//' : range of dof_id is from 1 to 6' )
      fstrSOLID%SPRING_ngrp_amp(old_size+i) = amp_id
      fstrSOLID%SPRING_ngrp_DOF(old_size+i) = dofs(i)
      fstrSOLID%SPRING_ngrp_val(old_size+i) = vals(i)
    end do
    fstrSOLID%SPRING_ngrp_GRPID(old_size+1:new_size) = gid
    call node_grp_name_to_id_ex( hecMESH, header_name, n, grp_names, fstrSOLID%SPRING_ngrp_ID(old_size+1:))
    fstrSOLID%SPRING_incremental(old_size+1:new_size) = incremental

  end subroutine fstr_solid_append_spring

  !-----------------------------------------------------------------------------!
  !> Append !VELOCITY                                                           !
  !-----------------------------------------------------------------------------!
  !> With n = 0, only the group of rotation center is counted.
  !> vtype is one value shared by all the VELOCITY conditions; each call with n > 0 overwrites it.
  subroutine fstr_solid_append_velocity( hecMESH, fstrSOLID, fstrDYNAMIC, header_name, gid, vtype, &
      rotc_name, amp_name, n, grp_names, dof_ids, dof_ide, vals )
    implicit none
    type(hecmwST_local_mesh), target          :: hecMESH
    type(fstr_solid)                          :: fstrSOLID
    type(fstr_dynamic)                        :: fstrDYNAMIC
    character(len=*), intent(in)              :: header_name
    integer(kind=kint), intent(in)            :: gid
    integer(kind=kint), intent(in)            :: vtype
    character(len=HECMW_NAME_LEN), intent(in) :: rotc_name
    character(len=HECMW_NAME_LEN), intent(in) :: amp_name
    integer(kind=kint), intent(in)            :: n
    character(len=HECMW_NAME_LEN), intent(in) :: grp_names(:)
    integer(kind=kint), intent(in)            :: dof_ids(:)
    integer(kind=kint), intent(in)            :: dof_ide(:)
    real(kind=kreal), intent(in)              :: vals(:)

    character(len=HECMW_NAME_LEN) :: rotc(1)
    integer(kind=kint) :: amp_id, rotc_id(1), n_rotc
    integer(kind=kint) :: i, j, old_size, new_size

    rotc_id = -1
    n_rotc = -1
    if( rotc_name /= ' ' ) then
      fstrSOLID%VELOCITY_ngrp_rot = fstrSOLID%VELOCITY_ngrp_rot + 1
      n_rotc = fstrSOLID%VELOCITY_ngrp_rot
      rotc(1) = rotc_name
      call node_grp_name_to_id_ex( hecMESH, header_name//',ROT_CENTER=', 1, rotc, rotc_id )
    endif

    if( n == 0 ) return
    old_size = fstrSOLID%VELOCITY_ngrp_tot
    new_size = old_size + n
    fstrSOLID%VELOCITY_ngrp_tot = new_size

    call hecmw_expand_integer_array (fstrSOLID%VELOCITY_ngrp_GRPID, old_size, new_size )
    call hecmw_expand_integer_array (fstrSOLID%VELOCITY_ngrp_ID  , old_size, new_size )
    call hecmw_expand_integer_array (fstrSOLID%VELOCITY_ngrp_type, old_size, new_size )
    call hecmw_expand_real_array    (fstrSOLID%VELOCITY_ngrp_val , old_size, new_size )
    call hecmw_expand_integer_array (fstrSOLID%VELOCITY_ngrp_amp , old_size, new_size )
    call hecmw_expand_integer_array (fstrSOLID%VELOCITY_ngrp_rotID, old_size, new_size )
    call hecmw_expand_integer_array (fstrSOLID%VELOCITY_ngrp_centerID, old_size, new_size )

    fstrSOLID%VELOCITY_type = vtype
    if( vtype == kbcInitial ) fstrDYNAMIC%VarInitialize = .true.
    call amp_name_to_id( hecMESH, header_name, amp_name, amp_id )
    call node_grp_name_to_id_ex( hecMESH, header_name, &
      n, grp_names, fstrSOLID%VELOCITY_ngrp_ID(old_size+1:))
    fstrSOLID%VELOCITY_ngrp_GRPID(old_size+1:new_size) = gid

    ! set up information about rotation ( default value is set if ROT_CENTER is not given.)
    fstrSOLID%VELOCITY_ngrp_rotID(old_size+1:) = n_rotc
    fstrSOLID%VELOCITY_ngrp_centerID(old_size+1:) = rotc_id(1)

    j = old_size+1
    do i = 1, n
      if( (dof_ids(i) < 1).or.(6 < dof_ids(i)).or.(dof_ide(i) < 1).or.(6 < dof_ide(i)) ) then
        call fstr_setup_util_err_stop( 'fstr control file error : '//header_name// &
          ' : range of dof_ids and dof_ide is from 1 to 6' )
      end if
      if( n_rotc > 0 .and. hecMESH%n_dof == 2 ) then
        if( dof_ids(i) /= dof_ide(i) .or. mod(dof_ids(i),3) /= 0 ) call fstr_setup_util_err_stop( &
          'fstr control file error : '//header_name//' : ROT_CENTER of a 2D model takes only dof 3 or 6 (about the z-axis)' )
      end if
      fstrSOLID%VELOCITY_ngrp_type(j) = 10 * dof_ids(i) + dof_ide(i)
      fstrSOLID%VELOCITY_ngrp_amp(j) = amp_id
      fstrSOLID%VELOCITY_ngrp_val(old_size+i) = vals(i)
      j = j+1
    end do

  end subroutine fstr_solid_append_velocity

  !-----------------------------------------------------------------------------!
  !> Append !ACCELERATION                                                       !
  !-----------------------------------------------------------------------------!
  !> atype is one value shared by all the ACCELERATION conditions; each call with n > 0 overwrites it.
  subroutine fstr_solid_append_acceleration( hecMESH, fstrSOLID, fstrDYNAMIC, header_name, gid, atype, &
      amp_name, n, grp_names, dof_ids, dof_ide, vals )
    implicit none
    type(hecmwST_local_mesh), target          :: hecMESH
    type(fstr_solid)                          :: fstrSOLID
    type(fstr_dynamic)                        :: fstrDYNAMIC
    character(len=*), intent(in)              :: header_name
    integer(kind=kint), intent(in)            :: gid
    integer(kind=kint), intent(in)            :: atype
    character(len=HECMW_NAME_LEN), intent(in) :: amp_name
    integer(kind=kint), intent(in)            :: n
    character(len=HECMW_NAME_LEN), intent(in) :: grp_names(:)
    integer(kind=kint), intent(in)            :: dof_ids(:)
    integer(kind=kint), intent(in)            :: dof_ide(:)
    real(kind=kreal), intent(in)              :: vals(:)

    integer(kind=kint) :: amp_id
    integer(kind=kint) :: i, j, old_size, new_size

    if( n == 0 ) return
    old_size = fstrSOLID%ACCELERATION_ngrp_tot
    new_size = old_size + n
    fstrSOLID%ACCELERATION_ngrp_tot = new_size

    call hecmw_expand_integer_array (fstrSOLID%ACCELERATION_ngrp_GRPID, old_size, new_size )
    call hecmw_expand_integer_array (fstrSOLID%ACCELERATION_ngrp_ID  , old_size, new_size )
    call hecmw_expand_integer_array (fstrSOLID%ACCELERATION_ngrp_type, old_size, new_size )
    call hecmw_expand_real_array    (fstrSOLID%ACCELERATION_ngrp_val , old_size, new_size )
    call hecmw_expand_integer_array (fstrSOLID%ACCELERATION_ngrp_amp , old_size, new_size )

    fstrSOLID%ACCELERATION_type = atype
    if( atype == kbcInitial )fstrDYNAMIC%VarInitialize = .true.
    call amp_name_to_id( hecMESH, header_name, amp_name, amp_id )
    call node_grp_name_to_id_ex( hecMESH, header_name, &
      n, grp_names, fstrSOLID%ACCELERATION_ngrp_ID(old_size+1:))
    fstrSOLID%ACCELERATION_ngrp_GRPID(old_size+1:new_size) = gid

    j = old_size+1
    do i = 1, n
      if( (dof_ids(i) < 1).or.(6 < dof_ids(i)).or.(dof_ide(i) < 1).or.(6 < dof_ide(i)) ) then
        call fstr_setup_util_err_stop( 'fstr control file error : '//header_name// &
          ' : range of dof_ids and dof_ide is from 1 to 6' )
      end if
      fstrSOLID%ACCELERATION_ngrp_type(j) = 10 * dof_ids(i) + dof_ide(i)
      fstrSOLID%ACCELERATION_ngrp_amp(j) = amp_id
      fstrSOLID%ACCELERATION_ngrp_val(old_size+i) = vals(i)
      j = j+1
    end do

  end subroutine fstr_solid_append_acceleration

  !-----------------------------------------------------------------------------!
  !> Append !COUPLE                                                             !
  !-----------------------------------------------------------------------------!
  subroutine fstr_solid_append_couple( hecMESH, fstrSOLID, fstrPARAM, header_name, n, grp_names )
    implicit none
    type(hecmwST_local_mesh), target          :: hecMESH
    type(fstr_solid)                          :: fstrSOLID
    type(fstr_param)                          :: fstrPARAM
    character(len=*), intent(in)              :: header_name
    integer(kind=kint), intent(in)            :: n
    character(len=HECMW_NAME_LEN), intent(in) :: grp_names(:)

    integer(kind=kint) :: old_size, new_size

    if( n == 0 ) return
    old_size = fstrSOLID%COUPLE_ngrp_tot
    new_size = old_size + n
    fstrSOLID%COUPLE_ngrp_tot = new_size

    call hecmw_expand_integer_array ( fstrSOLID%COUPLE_ngrp_ID,  old_size, new_size )

    call surf_grp_name_to_id_ex( hecMESH, header_name, &
      n, grp_names, fstrSOLID%COUPLE_ngrp_ID(old_size+1:))

    fstrPARAM%fg_couple = 1

  end subroutine fstr_solid_append_couple

  !-----------------------------------------------------------------------------!
  !> Append !ELEMENT_ACTIVATION                                                 !
  !-----------------------------------------------------------------------------!
  subroutine fstr_solid_append_element_activation( hecMESH, fstrSOLID, header_name, gid, &
      amp_name, eps, measure, state, n, grp_names, thlow, thup )
    implicit none
    type(hecmwST_local_mesh), target          :: hecMESH
    type(fstr_solid)                          :: fstrSOLID
    character(len=*), intent(in)              :: header_name
    integer(kind=kint), intent(in)            :: gid
    character(len=HECMW_NAME_LEN), intent(in) :: amp_name
    real(kind=kreal), intent(in)              :: eps
    integer(kind=kint), intent(in)            :: measure
    integer(kind=kint), intent(in)            :: state
    integer(kind=kint), intent(in)            :: n
    character(len=HECMW_NAME_LEN), intent(in) :: grp_names(:)
    real(kind=kreal), intent(in)              :: thlow(:)
    real(kind=kreal), intent(in)              :: thup(:)

    integer(kind=kint) :: amp_id
    integer(kind=kint) :: i, old_size, new_size

    if( n == 0 ) return
    old_size = fstrSOLID%elemact%ELEMACT_egrp_tot
    new_size = old_size + n
    fstrSOLID%elemact%ELEMACT_egrp_tot = new_size

    call hecmw_expand_integer_array ( fstrSOLID%elemact%ELEMACT_egrp_GRPID, old_size, new_size )
    call hecmw_expand_integer_array ( fstrSOLID%elemact%ELEMACT_egrp_ID,  old_size, new_size )
    call hecmw_expand_integer_array ( fstrSOLID%elemact%ELEMACT_egrp_amp, old_size, new_size )
    call hecmw_expand_real_array ( fstrSOLID%elemact%ELEMACT_egrp_eps, old_size, new_size )
    call hecmw_expand_integer_array ( fstrSOLID%elemact%ELEMACT_egrp_depends, old_size, new_size )
    call hecmw_expand_real_array ( fstrSOLID%elemact%ELEMACT_egrp_ts_lower, old_size, new_size )
    call hecmw_expand_real_array ( fstrSOLID%elemact%ELEMACT_egrp_ts_upper, old_size, new_size )
    call hecmw_expand_integer_array ( fstrSOLID%elemact%ELEMACT_egrp_state, old_size, new_size )

    call amp_name_to_id( hecMESH, header_name, amp_name, amp_id )
    do i=1,n
      fstrSOLID%elemact%ELEMACT_egrp_amp(old_size+i) = amp_id
      fstrSOLID%elemact%ELEMACT_egrp_eps(old_size+i) = eps
    end do
    fstrSOLID%elemact%ELEMACT_egrp_GRPID(old_size+1:new_size) = gid
    fstrSOLID%elemact%ELEMACT_egrp_depends(old_size+1:new_size) = measure
    fstrSOLID%elemact%ELEMACT_egrp_ts_lower(old_size+1:new_size) = thlow(1:n)
    fstrSOLID%elemact%ELEMACT_egrp_ts_upper(old_size+1:new_size) = thup(1:n)
    fstrSOLID%elemact%ELEMACT_egrp_state(old_size+1:new_size) = state

    call elem_grp_name_to_id_ex( hecMESH, header_name, n, grp_names, fstrSOLID%elemact%ELEMACT_egrp_ID(old_size+1:))

  end subroutine fstr_solid_append_element_activation

  !-----------------------------------------------------------------------------!
  !> Initialize !CONTACT                                                        !
  !-----------------------------------------------------------------------------!
  !> Checks and initializes contacts(is+1:is+n), whose pairs are already read. cparam_name is the
  !> name of !CONTACT_PARAM; the default parameters are used if it is not found. iprop_name is the name of
  !> the interaction property, whose friction and penalties replace those of the pairs if it is not blank.
  subroutine fstr_solid_init_contacts( hecMESH, fstrSOLID, fstrPARAM, is, n, cparam_name, smoothing, iprop_name )
    implicit none
    type(hecmwST_local_mesh), pointer         :: hecMESH
    type(fstr_solid)                          :: fstrSOLID
    type(fstr_param)                          :: fstrPARAM
    integer(kind=kint), intent(in)            :: is
    integer(kind=kint), intent(in)            :: n
    character(len=HECMW_NAME_LEN), intent(in) :: cparam_name
    integer(kind=kint), intent(in)            :: smoothing
    character(len=HECMW_NAME_LEN), intent(in) :: iprop_name

    integer(kind=kint) :: i, cparam_id, iprop_id
    integer(kind=kint) :: ss_nslav, ss_nmas_vis, ss_nmas_glob, ss_bad   ! MORTAR=YES visibility guard scratch
    logical :: isOK

    cparam_id = 0
    do i=1,size(fstrPARAM%contactparam)-1
      if( hecmw_streqr( fstrPARAM%contactparam(i)%name, cparam_name ) ) then
        cparam_id = i; exit
      endif
    enddo
    iprop_id = 0
    if( iprop_name /= '' ) then
      do i=1,size(fstrPARAM%intprop)
        if( hecmw_streqr( fstrPARAM%intprop(i)%name, iprop_name ) ) then
          iprop_id = i; exit
        endif
      enddo
      if( iprop_id == 0 ) call fstr_setup_util_err_stop( '### Error: !CONTACT : INTERACTION_PROPERTY='// &
        trim(iprop_name)//' is not defined before !CONTACT' )
    endif
    do i=1,n
      fstrSOLID%contacts(is+i)%smoothing = smoothing
      if( .not. fstr_contact_check( fstrSOLID%contacts(is+i), hecMESH ) ) then
        write(*,*) '### Error: Inconsistence in contact and surface definition : ' , i+is
        write(ILOG,*) '### Error: Inconsistence in contact and surface definition : ', i+is
        stop HECMW_EXIT_MODEL
      else if( fstrSOLID%contacts(is+i)%ctype == HECMW_CONTACT_TYPE_NODE_ELEM ) then
        call fstr_setup_util_err_stop( '### Error: !CONTACT refers to the embed pair : '// &
          trim(fstrSOLID%contacts(is+i)%pair_name) )
      else
        if( fstrSOLID%contacts(is+i)%method == CONTACTN2S .and. fstrSOLID%contacts(is+i)%algtype /= CONTACTTIED ) &
          call fstr_solid_check_slave_faces( hecMESH, fstrSOLID%contacts(is+i) )
        isOK = fstr_contact_init( fstrSOLID%contacts(is+i), hecMESH, fstrPARAM%contactparam(cparam_id))
        ! !CONTACT_ALGO, FRICTION_CONE=FOLLOW gives up the symmetry of the ALagrange
        ! friction terms; see getContactStiffness_Alag
        fstrSOLID%contacts(is+i)%symmetric = .not. fstrPARAM%fric_cone_follow
        fstrSOLID%contacts(is+i)%eps_fric_band = fstrPARAM%eps_fric_band
      endif
      if( iprop_id > 0 ) then
        if( fstrSOLID%contacts(is+i)%algtype == CONTACTTIED .and. fstrPARAM%intprop(iprop_id)%fcoeff > 0.d0 &
          & .and. hecMESH%my_rank == 0 ) then
          write(*,'(/a/)')    ' ### Warning: !CONTACT : the friction of INTERACTION_PROPERTY='// &
            trim(iprop_name)//' is not used with INTERACTION=TIED'
          write(ILOG,'(/a/)') ' ### Warning: !CONTACT : the friction of INTERACTION_PROPERTY='// &
            trim(iprop_name)//' is not used with INTERACTION=TIED'
        endif
        ! the area of the slave nodes is taken from the slave surface group, which NODE-SURF pairs do not have
        if( fstrPARAM%intprop(iprop_id)%penalty_type == kcpABSOLUTE .and. &
          & fstrSOLID%contacts(is+i)%method == CONTACTN2S .and. fstrSOLID%contacts(is+i)%surf_id1_sgrp <= 0 ) then
          write(*,*)    '### Error: !PENALTY, TYPE=ABSOLUTE needs a slave surface : ', i+is
          write(ILOG,*) '### Error: !PENALTY, TYPE=ABSOLUTE needs a slave surface : ', i+is
          write(*,*)    '           Define the contact pair by !CONTACT PAIR, TYPE=SURF-SURF.'
          write(ILOG,*) '           Define the contact pair by !CONTACT PAIR, TYPE=SURF-SURF.'
          stop HECMW_EXIT_MODEL
        endif
        call fstr_contact_set_property( fstrSOLID%contacts(is+i), fstrPARAM%intprop(iprop_id), hecMESH )
      endif
      if( fstrSOLID%contacts(is+i)%method == CONTACTS2S ) then
        ! Only the static path is wired for MORTAR=YES. The implicit dynamic solver calls
        ! the shared scan / matrix connectivity / stiffness routines, so the pair would be
        ! dispatched to the mortar code, but it never calls fstr_begin_lambda_txn /
        ! fstr_commit_lambda_txn and the multipliers would not advance over the substeps.
        ! The explicit solver applies the NODE-SURF scan to every pair regardless of the
        ! method. Both would be silent, so this must be an error.
        ! ELEMCHECK and NZPROF run no analysis at all (fstr_input_precheck returns before
        ! the solver dispatch and never touches the contact pairs), so they are let through.
        if( fstrPARAM%solution_type /= kstSTATIC .and. &
          & fstrPARAM%solution_type /= kstPRECHECK .and. &
          & fstrPARAM%solution_type /= kstNZPROF ) then
          write(*,*)    '### Error: MORTAR=YES is supported only in static analysis : ', i+is
          write(ILOG,*) '### Error: MORTAR=YES is supported only in static analysis : ', i+is
          write(*,*)    '           Specify !SOLUTION, TYPE=STATIC or TYPE=NLSTATIC.'
          write(ILOG,*) '           Specify !SOLUTION, TYPE=STATIC or TYPE=NLSTATIC.'
          stop HECMW_EXIT_MODEL
        endif
        ! Restart is not supported. The restart file keeps the node-level contact state
        ! only (contacts(i)%states over contacts(i)%slave), so the segment states in
        ! slave_surf and the converged multipliers are not saved. A resumed run would
        ! start with every segment free and without the warm start, and the initial scan
        ! is skipped on restart, so the difference would be silent.
        if( fstrSOLID%restart_nout < 0 ) then
          write(*,*)    '### Error: MORTAR=YES does not support restart : ', i+is
          write(ILOG,*) '### Error: MORTAR=YES does not support restart : ', i+is
          write(*,*)    '           The contact state of mortar pairs is not saved in the restart file.'
          write(ILOG,*) '           The contact state of mortar pairs is not saved in the restart file.'
          stop HECMW_EXIT_MODEL
        endif
        if( fstrPARAM%contact_algo == kcaSLagrange ) then
          write(*,*)    '### Error: MORTAR=YES is not supported with !CONTACT_ALGO TYPE=SLAGRANGE : ', i+is
          write(ILOG,*) '### Error: MORTAR=YES is not supported with !CONTACT_ALGO TYPE=SLAGRANGE : ', i+is
          stop HECMW_EXIT_MODEL
        endif
        if( fstrSOLID%contacts(is+i)%surf_id1_sgrp <= 0 ) then
          write(*,*)    '### Error: MORTAR=YES requires !CONTACT_PAIR TYPE=SURF-SURF : ', i+is
          write(ILOG,*) '### Error: MORTAR=YES requires !CONTACT_PAIR TYPE=SURF-SURF : ', i+is
          stop HECMW_EXIT_MODEL
        endif
        ! Only finite sliding is implemented. With any other INTERACTION the per-integration
        ! point tracking is skipped, and with it the activation of the slave segment, so the
        ! assembly sees every segment as free and no contact force is produced at all
        ! (a silent no-op). INTERACTION defaults to SSLID, so this must be an error.
        if( fstrSOLID%contacts(is+i)%algtype /= CONTACTFSLID ) then
          write(*,*)    '### Error: MORTAR=YES is supported only with INTERACTION=FSLID : ', i+is
          write(ILOG,*) '### Error: MORTAR=YES is supported only with INTERACTION=FSLID : ', i+is
          write(*,*)    '           Specify INTERACTION=FSLID on !CONTACT (the default is SSLID).'
          write(ILOG,*) '           Specify INTERACTION=FSLID on !CONTACT (the default is SSLID).'
          stop HECMW_EXIT_MODEL
        endif
        if( fstrSOLID%contacts(is+i)%smoothing /= kcsNONE ) then
          write(*,*)    '### Error: MORTAR=YES is not supported with SMOOTHING= : ', i+is
          write(ILOG,*) '### Error: MORTAR=YES is not supported with SMOOTHING= : ', i+is
          stop HECMW_EXIT_MODEL
        endif
        ! Visibility guard: the mortar integral of a slave segment needs every master face
        ! it can project onto, so a rank owning slave faces must see the entire master
        ! surface (owned + ghost), which !PARTITION, CONTACT_OWNER=SLAVE provides. Verified
        ! by comparing the visible master count with the global owned-only count.
        ! Serial (np=1) skips the block, so the numerical path is unchanged.
        if( hecmw_comm_get_size() > 1 ) then
          ss_nslav     = size( fstrSOLID%contacts(is+i)%slave_surf )
          ss_nmas_vis  = size( fstrSOLID%contacts(is+i)%master )
          ss_nmas_glob = fstrSOLID%contacts(is+i)%n_master_owned
          call hecmw_allreduce_I1( hecMESH, ss_nmas_glob, hecmw_sum )
          ! a slave-owning rank must see every master face; flag incomplete ghost
          if( ss_nslav > 0 .and. ss_nmas_vis /= ss_nmas_glob ) then
            ss_bad = 1
          else
            ss_bad = 0
          endif
          call hecmw_allreduce_I1( hecMESH, ss_bad, hecmw_max )
          if( ss_bad /= 0 ) then
            write(*,*)    '### Error: MORTAR=YES contact pair has incomplete master ghost : ', i+is
            write(ILOG,*) '### Error: MORTAR=YES contact pair has incomplete master ghost : ', i+is
            write(*,*)    '           A rank owning slave faces cannot see the full master surface.'
            write(ILOG,*) '           A rank owning slave faces cannot see the full master surface.'
            write(*,*)    '           Re-partition the mesh with !PARTITION, CONTACT_OWNER=SLAVE,'
            write(ILOG,*) '           Re-partition the mesh with !PARTITION, CONTACT_OWNER=SLAVE,'
            write(*,*)    '           or run serial (np=1).'
            write(ILOG,*) '           or run serial (np=1).'
            stop HECMW_EXIT_MODEL
          endif
        endif
      endif
    enddo

  end subroutine fstr_solid_init_contacts

  !> Stops if the slave surface of the node-to-surface contact has a face of a second-order solid element, or its
  !> nodes have all the corner nodes of such a face. A pressure on the face can give tensile forces at its corner
  !> nodes, which the contact would release from the master surface. A tie does not release them. Some of the corner
  !> nodes alone do not stop, since they can be the nodes of a first-order element next to it.
  subroutine fstr_solid_check_slave_faces( hecMESH, contact )
    use elementInfo, only : fe_tet10n, fe_tet10nc, fe_prism15n, fe_hex20n, fe_tri6n, fe_tri6nc, &
      getNumberOfSubface, getSubFace
    implicit none
    type(hecmwST_local_mesh), pointer :: hecMESH
    type(tContact), intent(in)        :: contact

    integer(kind=kint) :: k, e, etype, stype, ncorner, face(8)
    logical, allocatable :: slave(:)

    if( contact%surf_id1_sgrp > 0 ) then
      do k = hecMESH%surf_group%grp_index(contact%surf_id1_sgrp-1)+1, hecMESH%surf_group%grp_index(contact%surf_id1_sgrp)
        e = hecMESH%surf_group%grp_item(2*k-1)
        if( is_second_order( hecMESH%elem_type(e) ) ) call err_stop( 'a face', e )
      enddo
      return
    endif

    allocate( slave(hecMESH%n_node) )
    slave(:) = .false.
    do k = hecMESH%node_group%grp_index(contact%surf_id1-1)+1, hecMESH%node_group%grp_index(contact%surf_id1)
      slave( hecMESH%node_group%grp_item(k) ) = .true.
    enddo
    do e = 1, hecMESH%n_elem
      etype = hecMESH%elem_type(e)
      if( .not. is_second_order( etype ) ) cycle
      do k = 1, getNumberOfSubface( etype )
        call getSubFace( etype, k, stype, face )
        ncorner = merge( 3, 4, stype == fe_tri6n .or. stype == fe_tri6nc )
        if( all( slave( hecMESH%elem_node_item( hecMESH%elem_node_index(e-1) + face(1:ncorner) ) ) ) ) &
          call err_stop( 'the corner nodes of a face', e )
      enddo
    enddo

  contains

    logical function is_second_order( etype )
      integer(kind=kint), intent(in) :: etype
      is_second_order = etype == fe_tet10n .or. etype == fe_tet10nc .or. etype == fe_prism15n .or. etype == fe_hex20n
    end function is_second_order

    subroutine err_stop( what, e )
      character(len=*), intent(in)   :: what
      integer(kind=kint), intent(in) :: e
      character(len=2*HECMW_MSG_LEN) :: msg
      write( msg, '(a,i0,a,i0,a)' ) '### Error: the slave surface of the contact pair '//trim(contact%pair_name)// &
        ' has '//what//' of element ', hecMESH%global_elem_ID(e), ' (type ', hecMESH%elem_type(e), &
        '), but a second-order face is supported only by the tied contact and by the surface-to-surface contact'// &
        ' (MORTAR=YES of !CONTACT, TYPE=MORTAR of *CONTACT PAIR)'
      call fstr_setup_util_err_stop( trim(msg) )
    end subroutine err_stop
  end subroutine fstr_solid_check_slave_faces

  !-----------------------------------------------------------------------------!
  !> Initialize !EMBED                                                          !
  !-----------------------------------------------------------------------------!
  !> Checks and initializes embeds(is+1:is+n), whose pairs are already read. cparam_name is the
  !> name of !CONTACT_PARAM; the default parameters are used if it is not found.
  subroutine fstr_solid_init_embeds( hecMESH, fstrSOLID, fstrPARAM, is, n, cparam_name, smoothing )
    implicit none
    type(hecmwST_local_mesh), pointer         :: hecMESH
    type(fstr_solid)                          :: fstrSOLID
    type(fstr_param)                          :: fstrPARAM
    integer(kind=kint), intent(in)            :: is
    integer(kind=kint), intent(in)            :: n
    character(len=HECMW_NAME_LEN), intent(in) :: cparam_name
    integer(kind=kint), intent(in)            :: smoothing

    integer(kind=kint) :: i, cparam_id
    logical :: isOK

    cparam_id = 0
    do i=1,size(fstrPARAM%contactparam)-1
      if( hecmw_streqr( fstrPARAM%contactparam(i)%name, cparam_name ) ) then
        cparam_id = i; exit
      endif
    enddo
    do i=1,n
      fstrSOLID%embeds(is+i)%smoothing = smoothing
      if( .not. fstr_contact_check( fstrSOLID%embeds(is+i), hecMESH ) ) then
        write(*,*) '### Error: Inconsistence in contact and surface definition : ' , i+is
        write(ILOG,*) '### Error: Inconsistence in contact and surface definition : ', i+is
        stop HECMW_EXIT_MODEL
      else if( fstrSOLID%embeds(is+i)%ctype /= HECMW_CONTACT_TYPE_NODE_ELEM ) then
        call fstr_setup_util_err_stop( '### Error: !EMBED refers to the contact pair : '// &
          trim(fstrSOLID%embeds(is+i)%pair_name) )
      else
        isOK = fstr_embed_init( fstrSOLID%embeds(is+i), hecMESH, fstrPARAM%contactparam(cparam_id))
      endif
    enddo

  end subroutine fstr_solid_init_embeds

end module m_fstr_solid_append
