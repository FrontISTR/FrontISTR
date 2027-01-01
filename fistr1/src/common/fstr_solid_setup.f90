!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> \brief This module provides subroutines to read the cards of solid analysis
!! into fstr_solid. Boundary conditions are appended, and the contact pairs
!! already read are checked and initialized, independently of the input file
!! format.
!! header_name is the card name shown in error messages. A blank name of
!! amplitude or rotation center means that it is not given.
module m_fstr_solid_setup
  use m_fstr
  use hecmw_setup_util, only &
    : node_grp_name_to_id_ex &
    , elem_grp_name_to_id_ex &
    , surf_grp_name_to_id_ex &
    , hecmw_streqr &
    , hecmw_expand_integer_array &
    , hecmw_expand_real_array
  use fstr_setup_util, only &
    : fstr_param_pack &
    , fstr_card_slot &
    , fstr_ctrl_err_stop &
    , amp_name_to_id &
    , dload_grp_name_to_id_ex &
    , fstr_setup_util_err_stop &
    , get_local_member_index
  use fstr_ctrl_common
  use fstr_ctrl_static
  use fstr_ctrl_dynamic
  use fstr_ctrl_material
  use fstr_ctrl_util_f
  implicit none

contains

  !-----------------------------------------------------------------------------!
  !> Read in !STEP                                                             !
  !-----------------------------------------------------------------------------!

  subroutine fstr_setup_STEP( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P
    character(HECMW_NAME_LEN) :: amp
    integer(kind=kint) :: amp_id

    integer(kind=kint) :: rcode, iproc

    amp = ' '
    rcode = fstr_ctrl_get_STEP( ctrl, amp, iproc )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    call amp_name_to_id( P%MESH, '!STEP', amp, amp_id )
    !    P%SOLID%NLSTATIC_ngrp_amp = amp_id;

  end subroutine fstr_setup_STEP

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

  !> Read in !WRITE before fstr_setup_prepare and set fg_result and fg_visual.
  subroutine fstr_setup_WRITE_flags( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    type(t_output_ctrl) :: outctrl
    integer(kind=kint) :: islog, result, visual, femap

    if( fstr_ctrl_get_output( ctrl, outctrl, islog, result, visual, femap ) /= 0 ) call fstr_ctrl_err_stop
    if( visual==1 ) P%PARAM%fg_visual= 1
    if( result==1 ) P%PARAM%fg_result = 1
  end subroutine fstr_setup_WRITE_flags

  !> Read in !WRITE after fstr_setup_prepare and store the output controls.
  !> fg_result and fg_visual are set by fstr_setup_WRITE_flags before fstr_setup_prepare.
  subroutine fstr_setup_WRITE_store( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    type(fstr_solid), pointer :: fstrSOLID
    type(t_output_ctrl) :: outctrl
    integer(kind=kint) :: islog, result, visual, femap, c_output, ierror, i
    character(len=HECMW_FILENAME_LEN) :: logfileNAME
    character(len=256) :: msg

    fstrSOLID => P%SOLID
    write( logfileNAME, '(i5,''.log'')' ) myrank

    if( fstr_ctrl_get_output( ctrl, outctrl, islog, result, visual, femap ) /= 0 ) call fstr_ctrl_err_stop
    if( islog == 1 ) then
      c_output=1
      outctrl%filename = trim(logfileNAME)
      outctrl%filenum = ILOG
      call fstr_copy_outctrl(fstrSOLID%output_ctrl(c_output), outctrl)
    endif
    if( femap == 1 ) then
      c_output=2
      write( outctrl%filename, '(a,i0,a)') 'utable.',myrank,'.dat'
      outctrl%filenum = IUTB
      call fstr_copy_outctrl(fstrSOLID%output_ctrl(c_output), outctrl)
      open( unit=outctrl%filenum, file=outctrl%filename, status='REPLACE', iostat=ierror )
      if( ierror /= 0 ) then
        write(*,*) 'Warning: cannot open output file: ', trim(outctrl%filename)
      endif
      do i=1,P%MESH%node_group%n_grp
        if( hecmw_streqr( P%MESH%node_group%grp_name(i), outctrl%outinfo%grp_id_name ) ) then
          fstrSOLID%output_ctrl(c_output)%outinfo%grp_id = i
          exit
        endif
      enddo
      if( fstrSOLID%output_ctrl(c_output)%outinfo%grp_id <= 0 ) then
        write(msg,*) '### Error: !WRITE : Node group "', trim(outctrl%outinfo%grp_id_name), '" does not exist.'
        call fstr_setup_util_err_stop(msg)
      endif
    endif
    if( result == 1 ) then
      c_output=3
      call fstr_copy_outctrl(fstrSOLID%output_ctrl(c_output), outctrl)
    endif
    if( visual == 1 ) then
      c_output=4
      call fstr_copy_outctrl(fstrSOLID%output_ctrl(c_output), outctrl)
    endif
  end subroutine fstr_setup_WRITE_store

  !-----------------------------------------------------------------------------!
  !> Read in !COUPLE                                                          !
  !-----------------------------------------------------------------------------!

  subroutine fstr_setup_COUPLE( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P
    integer(kind=kint) :: rcode
    character(HECMW_NAME_LEN), pointer :: grp_id_name(:)
    integer(kind=kint) :: n

    if( P%SOLID%file_type /= kbcfFSTR ) return

    n = fstr_ctrl_get_data_line_n( ctrl )
    if( n == 0 ) return

    allocate( grp_id_name(n))
    rcode = fstr_ctrl_get_COUPLE( ctrl,           &
      P%PARAM%fg_couple_type,       &
      P%PARAM%fg_couple_first,      &
      P%PARAM%fg_couple_window,     &
      grp_id_name, HECMW_NAME_LEN  )
    if( rcode /= 0 ) call fstr_ctrl_err_stop

    call fstr_solid_append_couple( P%MESH, P%SOLID, P%PARAM, '!COUPLE', n, grp_id_name )

    deallocate( grp_id_name )

  end subroutine fstr_setup_COUPLE

  !> Read in !ELEMENT_ACTIVATION
  subroutine fstr_setup_ELEMENT_ACTIVATION( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode
    character(HECMW_NAME_LEN) :: amp
    character(HECMW_NAME_LEN), pointer :: grp_id_name(:)
    integer(kind=kint) :: n
    integer(kind=kint) :: gid, mode, measure, state
    real(kind=kreal)   :: eps
    real(kind=kreal), pointer :: thlow(:), thup(:)

    gid = 1
    rcode = fstr_ctrl_get_param_ex( ctrl, 'GRPID ',  '# ',            0, 'I', gid  )
    if( rcode /= 0 ) call fstr_ctrl_err_stop

    n = fstr_ctrl_get_data_line_n( ctrl )
    if( n == 0 ) return

    allocate( grp_id_name(n), thlow(n), thup(n) )
    amp = ' '
    eps = 1.d-3
    rcode = fstr_ctrl_get_ELEMENT_ACTIVATION( ctrl, amp, eps, grp_id_name, mode, measure, state, thlow, thup )
    if( rcode /= 0 ) call fstr_ctrl_err_stop

    call fstr_solid_append_element_activation( P%MESH, P%SOLID, '!ELEMENT_ACTIVATION', gid, &
      amp, eps, measure, state, n, grp_id_name, thlow, thup )

    deallocate( grp_id_name, thlow, thup )
  end subroutine fstr_setup_ELEMENT_ACTIVATION

  !-----------------------------------------------------------------------------!
  !> Read in !STATIC(old)                                                           !
  !-----------------------------------------------------------------------------!

  subroutine fstr_setup_STATIC( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P
    integer(kind=kint) :: rcode

    integer :: nout, nout_monit,node_monit_1 ,elem_monit_1 ,intg_monit_1
    integer :: ipt, idx_elpl, iout_list(6)
    real(kind=kreal) :: sig_y0, h_dash
    real(kind=kreal) :: DT, ETIME, EPS ! dummy
    integer :: ITMAX ! dummy
    type(fstr_card_slot) :: slot

    slot = P%STATE%slot
    if( slot%first > 1 ) then
      write(*,*)
    endif

    ipt = 0
    if( fstr_ctrl_get_param_ex( ctrl, 'TYPE ', 'INFINITESIMAL,NLGEOM,INFINITE ', 0, 'P', ipt  )/=0 )  &
      return
    if( ipt == 2 ) P%PARAM%nlgeom = .true.

    ! for backward compatibility
    if( ipt == 3 ) then
      write(*,*) "Warning : !STATIC : parameter 'TYPE=INFINITE' is deprecated." &
           & //  " Please use the replacement parameter 'TYPE=INFINITESIMAL'"
    endif

    rcode = fstr_ctrl_get_STATIC( ctrl, &
      DT, ETIME, ITMAX, EPS, P%SOLID%restart_nout, &
      idx_elpl, &
      iout_list, &
      sig_y0, h_dash, &
      nout, nout_monit, node_monit_1, &
      elem_monit_1, intg_monit_1 )

    if( rcode /= 0 ) call fstr_ctrl_err_stop

  end subroutine fstr_setup_STATIC

  !-----------------------------------------------------------------------------!
  !> Read in !REFTEMP                                                          !
  !-----------------------------------------------------------------------------!

  subroutine fstr_setup_REFTEMP( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode

    rcode = fstr_ctrl_get_REFTEMP( ctrl, P%SOLID%ref_temp )
    if( rcode /= 0 ) call fstr_ctrl_err_stop

  end subroutine fstr_setup_REFTEMP

  !-----------------------------------------------------------------------------!
  !> Read in !BOUNDARY                                                    !
  !-----------------------------------------------------------------------------!

  subroutine fstr_setup_BOUNDARY( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode
    character(HECMW_NAME_LEN) :: amp, rotc_name(1)
    character(HECMW_NAME_LEN), pointer :: grp_id_name(:)
    integer(kind=kint),pointer :: dof_ids (:)
    integer(kind=kint),pointer :: dof_ide (:)
    real(kind=kreal),pointer :: val_ptr(:)
    integer(kind=kint) :: n

    integer(kind=kint) :: gid, istot

    gid = 1
    rcode = fstr_ctrl_get_param_ex( ctrl, 'GRPID ',  '# ',            0, 'I', gid  )
    if( rcode /= 0 ) call fstr_ctrl_err_stop

    istot = 0
    rcode = fstr_ctrl_get_param_ex( ctrl, 'TOTAL ', '# ', 0, 'E', istot )
    if( rcode /= 0 ) call fstr_ctrl_err_stop

    ! get center of torque load
    rotc_name = ' '
    rcode = fstr_ctrl_get_param_ex( ctrl, 'ROT_CENTER ', '# ', 0, 'S', rotc_name )
    if( rcode /= 0 ) call fstr_ctrl_err_stop

    ! ENTIRE -----------------------------------------------
    P%SOLID%file_type = kbcfFSTR

    n = fstr_ctrl_get_data_line_n( ctrl )
    allocate( grp_id_name(n) )
    allocate( dof_ids (n) )
    allocate( dof_ide (n) )
    allocate( val_ptr(n) )

    amp = ' '
    val_ptr = 0.0d0
    if( n > 0 ) then
      rcode = fstr_ctrl_get_BOUNDARY( ctrl, amp, grp_id_name, HECMW_NAME_LEN, dof_ids, dof_ide, val_ptr)
      if( rcode /= 0 ) call fstr_ctrl_err_stop
    endif
    call fstr_solid_append_boundary( P%MESH, P%SOLID, '!BOUNDARY', gid, istot, rotc_name(1), &
      amp, n, grp_id_name, dof_ids, dof_ide, val_ptr )

    deallocate( grp_id_name )
    deallocate( dof_ids )
    deallocate( dof_ide )
    deallocate( val_ptr )
    nullify( grp_id_name )
    nullify( dof_ids )
    nullify( dof_ide )
    nullify( val_ptr )

  end subroutine fstr_setup_BOUNDARY

  !-----------------------------------------------------------------------------!
  !> Read in !CLOAD                                                           !
  !-----------------------------------------------------------------------------!

  subroutine fstr_setup_CLOAD( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode
    character(HECMW_NAME_LEN) :: amp, rotc_name(1)
    character(HECMW_NAME_LEN), pointer :: grp_id_name(:)
    real(kind=kreal),pointer :: val_ptr(:)
    integer(kind=kint),pointer :: id_ptr(:)
    integer(kind=kint) :: n
    integer(kind=kint) :: gid

    if( P%SOLID%file_type /= kbcfFSTR ) return
    gid = 1
    rcode = fstr_ctrl_get_param_ex( ctrl, 'GRPID ',  '# ',            0, 'I', gid  )
    if( rcode /= 0 ) call fstr_ctrl_err_stop

    ! get center of torque load
    rotc_name = ' '
    rcode = fstr_ctrl_get_param_ex( ctrl, 'ROT_CENTER ', '# ', 0, 'S', rotc_name )
    if( rcode /= 0 ) call fstr_ctrl_err_stop

    n = fstr_ctrl_get_data_line_n( ctrl )
    allocate( grp_id_name(n))
    allocate( id_ptr(n) )
    allocate( val_ptr(n) )
    amp = ' '
    id_ptr = 0
    val_ptr = 0.0d0
    if( n > 0 ) then
      rcode = fstr_ctrl_get_CLOAD( ctrl, amp, grp_id_name, HECMW_NAME_LEN, id_ptr, val_ptr )
      if( rcode /= 0 ) call fstr_ctrl_err_stop
    endif
    call fstr_solid_append_cload( P%MESH, P%SOLID, '!CLOAD', gid, rotc_name(1), &
      amp, n, grp_id_name, id_ptr, val_ptr )

    deallocate( grp_id_name )
    deallocate( id_ptr )
    deallocate( val_ptr )
    nullify( grp_id_name )
    nullify( id_ptr )
    nullify( val_ptr )

  end subroutine fstr_setup_CLOAD

  !-----------------------------------------------------------------------------!
  !> Read in !TRANSFORM                                                         !
  !-----------------------------------------------------------------------------!

  subroutine fstr_setup_TRANSFORM( ctrl, P )
    use hecmw_setup_util, only &
      : hecmw_expand_integer_array &
      , hecmw_expand_real_array
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode, itype, n, ig, local_id, nfound
    character(HECMW_NAME_LEN) :: grp_id_name(1)
    real(kind=kreal) :: a(3), b(3), c(3)
    character(len=HECMW_MSG_LEN) :: msg

    grp_id_name(1) = ' '
    rcode = fstr_ctrl_get_param_ex( ctrl, 'NGRP ', '# ', 1, 'S', grp_id_name(1) )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    itype = 1
    rcode = fstr_ctrl_get_param_ex( ctrl, 'TYPE ', 'R,C ', 0, 'P', itype )
    if( rcode /= 0 ) call fstr_ctrl_err_stop

    ! fstr_ctrl_get_data_ex ignores values beyond its format. Blanks are separators too in
    ! the count, so that blanks after a trailing comma are not counted as a value.
    if( fstr_ctrl_get_data_line_n( ctrl ) /= 1 .or. fstr_ctrl_get_data_n_in_line( ctrl, 1, ' , ' ) /= 6 ) then
      write(msg,'(3a)') '### Error: !TRANSFORM, NGRP=', trim(grp_id_name(1)), &
        ' needs exactly one data line of six values: a1, a2, a3, b1, b2, b3'
      call fstr_setup_util_err_stop( trim(msg) )
    endif
    rcode = fstr_ctrl_get_data_ex( ctrl, 1, 'RRRRRR ', a(1), a(2), a(3), b(1), b(2), b(3) )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    if( itype == 1 ) then
      call cross_product( a, b, c )
      if( dot_product(a, a) == 0.d0 .or. &
        & dsqrt(dot_product(c, c)) <= 1.d-12 * dsqrt(dot_product(a, a)) * dsqrt(dot_product(b, b)) ) then
        write(msg,'(3a)') '### Error: !TRANSFORM, NGRP=', trim(grp_id_name(1)), ', TYPE=R : point a must not be' // &
          ' the origin, and points a and b must not lie on one line through the origin'
        call fstr_setup_util_err_stop( trim(msg) )
      endif
    else
      c = b - a
      if( dsqrt(dot_product(c, c)) <= 1.d-12 * max(dsqrt(dot_product(a, a)), dsqrt(dot_product(b, b))) ) then
        write(msg,'(3a)') '### Error: !TRANSFORM, NGRP=', trim(grp_id_name(1)), ', TYPE=C : the two points on the axis coincide'
        call fstr_setup_util_err_stop( trim(msg) )
      endif
    endif

    n = P%SOLID%TRANSFORM_ngrp_tot + 1
    call hecmw_expand_integer_array( P%SOLID%TRANSFORM_ngrp_ID, n-1, n )
    call hecmw_expand_integer_array( P%SOLID%TRANSFORM_type, n-1, n )
    call hecmw_expand_real_array( P%SOLID%TRANSFORM_ab, 6*(n-1), 6*n )
    P%SOLID%TRANSFORM_ngrp_tot = n
    call node_grp_name_to_id_ex( P%MESH, '!TRANSFORM', 1, grp_id_name, P%SOLID%TRANSFORM_ngrp_ID(n:) )
    ! A node number or a node group with no node in the analysis mesh gives an empty group, as
    ! for !BOUNDARY, but here the conditions meant for those nodes would be taken in global axes
    ig = P%SOLID%TRANSFORM_ngrp_ID(n)
    nfound = P%MESH%node_group%grp_index(ig) - P%MESH%node_group%grp_index(ig-1)
    call hecmw_allreduce_I1( P%MESH, nfound, hecmw_sum )
    if( nfound == 0 ) then
      if( get_local_member_index( P%MESH, 'node', grp_id_name(1), local_id ) >= 0 ) then
        write(msg,'(3a)') '### Error: !TRANSFORM : node ', trim(grp_id_name(1)), ' does not exist.'
      else
        write(msg,'(3a)') '### Error: !TRANSFORM : Node group "', trim(grp_id_name(1)), &
          '" has no node in the analysis mesh.'
      endif
      call fstr_setup_util_err_stop( trim(msg) )
    endif
    P%SOLID%TRANSFORM_type(n) = itype
    P%SOLID%TRANSFORM_ab(6*n-5:6*n-3) = a
    P%SOLID%TRANSFORM_ab(6*n-2:6*n) = b
  end subroutine fstr_setup_TRANSFORM

  !> Read in !DLOAD
  subroutine fstr_setup_DLOAD( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode
    character(HECMW_NAME_LEN) :: amp
    integer(kind=kint) :: follow
    character(HECMW_NAME_LEN), pointer :: grp_id_name(:)
    real(kind=kreal),pointer :: new_params(:,:)
    integer(kind=kint),pointer :: lid_ptr(:)
    integer(kind=kint) :: n
    integer(kind=kint) :: gid

    if( P%SOLID%file_type /= kbcfFSTR ) return

    gid = 1
    rcode = fstr_ctrl_get_param_ex( ctrl, 'GRPID ',  '# ',            0, 'I', gid  )
    if( rcode /= 0 ) call fstr_ctrl_err_stop

    n = fstr_ctrl_get_data_line_n( ctrl )
    if( n == 0 ) return

    allocate( grp_id_name(n))
    allocate( lid_ptr(n) )
    allocate( new_params(0:6,n))
    new_params = 0
    amp = ' '
    follow = P%SOLID%DLOAD_follow
    if( .not. P%PARAM%nlgeom ) follow = 0
    rcode = fstr_ctrl_get_DLOAD( ctrl, amp, follow, &
      grp_id_name, HECMW_NAME_LEN,    &
      lid_ptr, new_params )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    call fstr_solid_append_dload( P%MESH, P%SOLID, '!DLOAD', gid, follow, &
      amp, n, grp_id_name, lid_ptr, new_params )
    deallocate( grp_id_name )
    deallocate( lid_ptr )
    deallocate( new_params )
    nullify( grp_id_name )
    nullify( lid_ptr )
    nullify( new_params )
  end subroutine fstr_setup_DLOAD

  !-----------------------------------------------------------------------------!
  !> Read in !TEMPERATURE                                                  !
  !-----------------------------------------------------------------------------!

  subroutine fstr_setup_TEMPERATURE( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode, gid
    character(HECMW_NAME_LEN), pointer :: grp_id_name(:)
    real(kind=kreal),pointer :: val_ptr(:)
    integer(kind=kint) :: n

    if( P%SOLID%file_type /= kbcfFSTR ) return

    gid = 1
    rcode = fstr_ctrl_get_param_ex( ctrl, 'GRPID ',  '# ',            0, 'I', gid  )
    if( rcode /= 0 ) call fstr_ctrl_err_stop

    n = fstr_ctrl_get_data_line_n( ctrl )
    allocate( grp_id_name(n))
    allocate( val_ptr(n) )
    val_ptr = 0.0d0

    rcode = fstr_ctrl_get_TEMPERATURE( ctrl,      &
      P%SOLID%TEMP_irres,           &
      P%SOLID%TEMP_tstep,           &
      P%SOLID%TEMP_interval,        &
      P%SOLID%TEMP_rtype,           &
      grp_id_name, HECMW_NAME_LEN,  &
      val_ptr )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    if( P%SOLID%TEMP_irres == 0 ) then
      call fstr_solid_append_temperature( P%MESH, P%SOLID, '!TEMPERATURE', gid, n, grp_id_name, val_ptr )
    endif

    deallocate( grp_id_name )
    deallocate( val_ptr )
    nullify( grp_id_name )
    nullify( val_ptr )

  end subroutine fstr_setup_TEMPERATURE

  !-----------------------------------------------------------------------------!
  !> Read in !SPRING                                                            !
  !-----------------------------------------------------------------------------!

  subroutine fstr_setup_SPRING( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode, incremental
    character(HECMW_NAME_LEN) :: amp
    character(HECMW_NAME_LEN), pointer :: grp_id_name(:)
    real(kind=kreal),pointer :: val_ptr(:)
    integer(kind=kint),pointer :: id_ptr(:)
    integer(kind=kint) :: n
    integer(kind=kint) :: gid

    if( P%SOLID%file_type /= kbcfFSTR ) return
    gid = 1
    rcode = fstr_ctrl_get_param_ex( ctrl, 'GRPID ',  '# ',            0, 'I', gid  )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    n = fstr_ctrl_get_data_line_n( ctrl )
    if( n == 0 ) return

    allocate( grp_id_name(n))
    allocate( id_ptr(n) )
    allocate( val_ptr(n) )
    amp = ' '
    incremental = 0
    id_ptr = 0
    val_ptr = 0.0d0
    rcode = fstr_ctrl_get_SPRING( ctrl, amp, grp_id_name, HECMW_NAME_LEN, id_ptr, val_ptr, incremental )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    call fstr_solid_append_spring( P%MESH, P%SOLID, '!SPRING', gid, incremental, &
      amp, n, grp_id_name, id_ptr, val_ptr )

    deallocate( grp_id_name )
    deallocate( id_ptr )
    deallocate( val_ptr )
    nullify( grp_id_name )
    nullify( id_ptr )
    nullify( val_ptr )

  end subroutine fstr_setup_SPRING

  !-----------------------------------------------------------------------------!
  !> Read in !VELOCITY                                                         !
  !-----------------------------------------------------------------------------!

  subroutine fstr_setup_VELOCITY( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode
    integer(kind=kint) :: vType
    character(HECMW_NAME_LEN) :: amp, rotc_name(1)
    character(HECMW_NAME_LEN), pointer :: grp_id_name(:)
    integer(kind=kint),pointer :: dof_ids (:)
    integer(kind=kint),pointer :: dof_ide (:)
    real(kind=kreal),pointer :: val_ptr(:)
    integer(kind=kint) :: n
    integer(kind=kint) :: gid

    gid = 1
    rcode = fstr_ctrl_get_param_ex( ctrl, 'GRPID ',  '# ',  0, 'I', gid  )
    if( rcode /= 0 ) call fstr_ctrl_err_stop

    ! get center of rotation ( same syntax as !BOUNDARY,ROT_CENTER= )
    rotc_name = ' '
    rcode = fstr_ctrl_get_param_ex( ctrl, 'ROT_CENTER ', '# ', 0, 'S', rotc_name )
    if( rcode /= 0 ) call fstr_ctrl_err_stop

    n = fstr_ctrl_get_data_line_n( ctrl )
    allocate( grp_id_name(n))
    allocate( dof_ids (n))
    allocate( dof_ide (n))
    allocate( val_ptr(n) )

    vType = kbcTransit
    amp = ''
    val_ptr = 0.0d0
    if( n > 0 ) then
      rcode = fstr_ctrl_get_VELOCITY( ctrl,  vType, amp,   &
        grp_id_name, HECMW_NAME_LEN,  &
        dof_ids, dof_ide, val_ptr )
      if( rcode /= 0 ) call fstr_ctrl_err_stop
    endif
    call fstr_solid_append_velocity( P%MESH, P%SOLID, P%DYN, '!VELOCITY', gid, vType, rotc_name(1), &
      amp, n, grp_id_name, dof_ids, dof_ide, val_ptr )

    deallocate( grp_id_name )
    deallocate( dof_ids )
    deallocate( dof_ide )
    deallocate( val_ptr )
    nullify( grp_id_name )
    nullify( dof_ids )
    nullify( dof_ide )
    nullify( val_ptr )

  end subroutine fstr_setup_VELOCITY

  !-----------------------------------------------------------------------------!
  !> Read in !ACCELERATION                                                     !
  !-----------------------------------------------------------------------------!

  subroutine fstr_setup_ACCELERATION( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode
    integer(kind=kint) :: aType
    character(HECMW_NAME_LEN) :: amp
    character(HECMW_NAME_LEN), pointer :: grp_id_name(:)
    integer(kind=kint),pointer :: dof_ids (:)
    integer(kind=kint),pointer :: dof_ide (:)
    real(kind=kreal),pointer :: val_ptr(:)
    integer(kind=kint) :: n
    integer(kind=kint) :: gid

    gid = 1
    rcode = fstr_ctrl_get_param_ex( ctrl, 'GRPID ',  '# ',  0, 'I', gid  )
    if( rcode /= 0 ) call fstr_ctrl_err_stop

    n = fstr_ctrl_get_data_line_n( ctrl )
    if( n == 0 ) return

    allocate( grp_id_name(n))
    allocate( dof_ids (n))
    allocate( dof_ide (n))
    allocate( val_ptr(n))

    amp = ' '
    val_ptr = 0.0d0
    rcode = fstr_ctrl_get_ACCELERATION( ctrl,  aType, amp,   &
      grp_id_name, HECMW_NAME_LEN,  &
      dof_ids, dof_ide,  val_ptr)
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    call fstr_solid_append_acceleration( P%MESH, P%SOLID, P%DYN, '!ACCELERATION', gid, aType, &
      amp, n, grp_id_name, dof_ids, dof_ide, val_ptr )

    deallocate( grp_id_name )
    deallocate( dof_ids )
    deallocate( dof_ide )
    deallocate( val_ptr )
    nullify( grp_id_name )
    nullify( dof_ids )
    nullify( dof_ide )
    nullify( val_ptr )
  end subroutine fstr_setup_ACCELERATION

  !-----------------------------------------------------------------------------!
  !> Read in !CONTACT                                                           !
  !-----------------------------------------------------------------------------!
  subroutine fstr_setup_CONTACT( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    type(fstr_param), pointer :: fstrPARAM
    type(fstr_solid), pointer :: fstrSOLID
    integer(kind=kint) :: c_contact, n, k
    real(kind=kreal) :: ee, pp, rho, alpha
    character(len=HECMW_NAME_LEN) :: mName, ipName
    character(len=256) :: msg
    logical :: line_values
    type(fstr_card_slot) :: slot

    slot = P%STATE%slot
    fstrPARAM => P%PARAM
    fstrSOLID => P%SOLID

    n = fstr_ctrl_get_data_line_n( ctrl )
    c_contact = slot%first - 1
    if( .not. fstr_ctrl_get_CONTACT( ctrl, n, fstrSOLID%contacts(slot%first:slot%last)   &
        ,ee, pp, rho, alpha, mName, k, ipName, line_values ) ) then
      write(*,*) '### Error: Fail in read in contact condition : ', c_contact
      call fstr_ctrl_err_stop
    endif
    if( ipName /= '' .and. P%MESH%my_rank == 0 ) then
      msg = ''
      if( line_values ) msg = 'fcoef and factor of the data lines'
      if( ee>0.d0 .or. pp>0.d0 ) msg = 'NPENALTY and TPENALTY'
      if( line_values .and. ( ee>0.d0 .or. pp>0.d0 ) ) msg = 'fcoef and factor of the data lines, NPENALTY and TPENALTY'
      if( msg /= '' ) then
        msg = ' ### Warning: !CONTACT : '//trim(msg)//' are not used with INTERACTION_PROPERTY='//trim(ipName)
        write(*,'(/a/)') trim(msg)
        write(ILOG,'(/a/)') trim(msg)
      endif
    endif
    ! initialize contact condition (cdotp and mut are now obsolete - penalty is in tContact)
    if( rho>0.d0 ) cgn = rho
    if( alpha>0.d0 ) cgt = alpha
    call fstr_solid_init_contacts( P%MESH, fstrSOLID, fstrPARAM, c_contact, n, mName, k, ipName )
    call fstr_setup_check_contact_algo( P, '!CONTACT' )
    ! the pairs have the values of the property now; see fstr_setup_current_intprop
    if( P%STATE%ipid > 0 .and. ipName /= '' ) then
      if( hecmw_streqr( fstrPARAM%intprop(P%STATE%ipid)%name, ipName ) ) P%STATE%ipid_referred = .true.
    endif
  end subroutine fstr_setup_CONTACT

  !-----------------------------------------------------------------------------!
  !> Read in !EMBED                                                             !
  !-----------------------------------------------------------------------------!
  subroutine fstr_setup_EMBED( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    type(fstr_param), pointer :: fstrPARAM
    type(fstr_solid), pointer :: fstrSOLID
    integer(kind=kint) :: c_embed, n, k
    character(len=HECMW_NAME_LEN) :: mName
    type(fstr_card_slot) :: slot

    slot = P%STATE%slot
    fstrPARAM => P%PARAM
    fstrSOLID => P%SOLID

    n = fstr_ctrl_get_data_line_n( ctrl )
    c_embed = slot%first - 1
    if( .not. fstr_ctrl_get_EMBED( ctrl, n, fstrSOLID%embeds(slot%first:slot%last), mName, k ) ) then
      write(*,*) '### Error: Fail in read in embed condition : ', c_embed
      call fstr_ctrl_err_stop
    endif
    call fstr_solid_init_embeds( P%MESH, fstrSOLID, fstrPARAM, c_embed, n, mName, k )
    call fstr_setup_check_contact_algo( P, '!EMBED' )
  end subroutine fstr_setup_EMBED

  !> Stops at the augmented Lagrangian in the implicit time integration, which updates neither its multipliers nor
  !> its reference stiffness. The explicit integration solves the contact by itself, without the algorithm.
  subroutine fstr_setup_check_contact_algo( P, header )
    implicit none
    type(fstr_param_pack), intent(in) :: P
    character(len=*), intent(in) :: header

    if( P%PARAM%solution_type /= kstDYNAMIC .or. P%PARAM%contact_algo /= kcaALagrange ) return
    if( P%DYN%idx_resp /= 1 .or. P%DYN%idx_eqa == 11 ) return
    call fstr_setup_util_err_stop( '### Error: '//header//' : an implicit dynamic analysis needs '// &
      '!CONTACT_ALGO, TYPE=SLAGRANGE (the default is ALAGRANGE)' )
  end subroutine fstr_setup_check_contact_algo

  !-----------------------------------------------------------------------------!
  !> Read in !ISTEP                                                             !
  !-----------------------------------------------------------------------------!
  subroutine fstr_setup_ISTEP( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    type(hecmwST_local_mesh), pointer :: hecMESH
    type(fstr_param), pointer :: fstrPARAM
    type(fstr_solid), pointer :: fstrSOLID
    integer(kind=kint) :: i
    character(len=HECMW_FILENAME_LEN) :: mName, mName2, mName3
    type(fstr_card_slot) :: slot

    slot = P%STATE%slot
    hecMESH => P%MESH
    fstrPARAM => P%PARAM
    fstrSOLID => P%SOLID

    if( .not. fstr_ctrl_get_ISTEP( ctrl, hecMESH, fstrSOLID%step_ctrl(slot%first), mName, mName2, mName3 ) ) then
      write(*,*) '### Error: Fail in read in step definition : ' , slot%first
      call fstr_ctrl_err_stop
    endif
    call fstr_setup_step_convergence( fstrSOLID%step_ctrl(slot%first), mName3, fstrPARAM%cnvparam, slot%first )
    if( associated(fstrPARAM%timepoints) ) then
      do i=1,size(fstrPARAM%timepoints)
        if( hecmw_streqr( fstrPARAM%timepoints(i)%name, mName ) ) then
          fstrSOLID%step_ctrl(slot%first)%timepoint_id = i; exit
        endif
      enddo
    endif
    if( associated(fstrPARAM%ainc) ) then
      do i=1,size(fstrPARAM%ainc)-1
        if( hecmw_streqr( fstrPARAM%ainc(i)%name, mName2 ) ) then
          fstrSOLID%step_ctrl(slot%first)%AincParam_id = i; exit
        endif
      enddo
    endif
  end subroutine fstr_setup_ISTEP

  !-----------------------------------------------------------------------------!
  !> Read in !STEP                                                              !
  !-----------------------------------------------------------------------------!
  !> Read in !STEP of !VERSION 1 or later after fstr_setup_prepare and store the step.
  subroutine fstr_setup_STEP_store( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    type(hecmwST_local_mesh), pointer :: hecMESH
    type(fstr_param), pointer :: fstrPARAM
    type(fstr_solid), pointer :: fstrSOLID
    type(fstr_dynamic), pointer :: fstrDYNAMIC
    character(len=HECMW_FILENAME_LEN) :: mName, mName2, mName3
    logical :: dtime_given
    type(fstr_card_slot) :: slot

    slot = P%STATE%slot
    hecMESH => P%MESH
    fstrPARAM => P%PARAM
    fstrSOLID => P%SOLID
    fstrDYNAMIC => P%DYN

    if( .not. fstr_ctrl_get_ISTEP( ctrl, hecMESH, fstrSOLID%step_ctrl(slot%first), mName, mName2, mName3, &
      & dtime_given ) ) then
      write(*,*) '### Error: Fail in read in step definition : ' , slot%first
      call fstr_ctrl_err_stop
    endif
    call fstr_setup_step_links( fstrPARAM, fstrSOLID, fstrDYNAMIC, slot%first, mName, mName2, mName3, dtime_given )
  end subroutine fstr_setup_STEP_store

  !-----------------------------------------------------------------------------!
  !> Read in !SECTION                                                           !
  !-----------------------------------------------------------------------------!
  subroutine fstr_setup_SECTION( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    type(hecmwST_local_mesh), pointer :: hecMESH
    type(fstr_solid), pointer :: fstrSOLID
    type(fstr_card_slot) :: slot

    slot = P%STATE%slot
    hecMESH => P%MESH
    fstrSOLID => P%SOLID

    if( fstr_ctrl_get_SECTION( ctrl, hecMESH, fstrSOLID%sections )/=0 ) then
      write(*,*) '### Error: Fail in read in SECTION definition : ' , slot%first
      call fstr_ctrl_err_stop
    endif
  end subroutine fstr_setup_SECTION

  !-----------------------------------------------------------------------------!
  !> Read in !ELEMOPT                                                           !
  !-----------------------------------------------------------------------------!
  subroutine fstr_setup_ELEMOPT( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    type(fstr_solid), pointer :: fstrSOLID
    type(fstr_card_slot) :: slot

    slot = P%STATE%slot
    fstrSOLID => P%SOLID

    if( fstr_ctrl_get_ELEMOPT( ctrl, fstrSOLID%elemopt361 )/=0 ) then
      write(*,*) '### Error: Fail in read in ELEMOPT definition : ' , slot%first
      call fstr_ctrl_err_stop
    endif
  end subroutine fstr_setup_ELEMOPT

  !-----------------------------------------------------------------------------!
  !> Read in !MATERIAL                                                          !
  !-----------------------------------------------------------------------------!
  !> P%STATE%cid is set to the material of this card, and P%STATE%cache to the material expected next.
  subroutine fstr_setup_MATERIAL( ctrl, P )
    use mMaterial
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    type(hecmwST_local_mesh), pointer :: hecMESH
    type(fstr_solid), pointer :: fstrSOLID
    integer(kind=kint) :: i, cid, cache
    character(len=HECMW_FILENAME_LEN) :: mName
    type(fstr_card_slot) :: slot

    slot = P%STATE%slot
    hecMESH => P%MESH
    fstrSOLID => P%SOLID
    cache = P%STATE%cache

    if( fstr_ctrl_get_MATERIAL( ctrl, mName )/=0 ) then
      write(*,*) '### Error: Fail in read in material definition : ' , slot%first
      call fstr_ctrl_err_stop
    endif
    cid = 0
    if(cache < hecMESH%material%n_mat) then
      if(hecmw_streqr( hecMESH%material%mat_name(cache), mName ))then
        cid = cache
        cache = cache + 1
      endif
    endif
    if(cid == 0)then
      do i=1,hecMESH%material%n_mat
        if( hecmw_streqr( hecMESH%material%mat_name(i), mName ) ) then
          cid = i
          cache = i + 1
          exit
        endif
      enddo
    endif
    if(cid == 0)then
      write(*,*) '### Error: Fail in read in material definition : ' , slot%first
      call fstr_ctrl_err_stop
    endif
    fstrSOLID%materials(cid)%name = hecMESH%material%mat_name(cid)
    if(slot%first>hecMESH%material%n_mat) call initMaterial( fstrSOLID%materials(cid) )
    P%STATE%cid = cid
    P%STATE%cache = cache
  end subroutine fstr_setup_MATERIAL

  !> Material of the last !MATERIAL, for a material card. Stops at a material card given before the first !MATERIAL.
  integer(kind=kint) function fstr_setup_current_material( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode
    character(len=HECMW_NAME_LEN) :: header_name

    if( P%STATE%cid == 0 ) then
      rcode = fstr_ctrl_get_c_h_name( ctrl, header_name, HECMW_NAME_LEN )
      call fstr_setup_util_err_stop( '### Error: '//trim(header_name)// &
        ' : given before the first !MATERIAL; put it after !MATERIAL, NAME=<material name>' )
    endif
    fstr_setup_current_material = P%STATE%cid
  end function fstr_setup_current_material

  !-----------------------------------------------------------------------------!
  !> Read in !ELASTIC                                                           !
  !-----------------------------------------------------------------------------!
  subroutine fstr_setup_ELASTIC( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    type(fstr_solid), pointer :: fstrSOLID
    integer(kind=kint) :: cid

    cid = fstr_setup_current_material( ctrl, P )
    fstrSOLID => P%SOLID

    if( fstr_ctrl_get_ELASTICITY( ctrl,                                        &
        fstrSOLID%materials(cid)%mtype,       &
        fstrSOLID%materials(cid)%nlgeom_flag, &
        fstrSOLID%materials(cid)%variables,   &
        fstrSOLID%materials(cid)%dict)/=0 ) then
      write(*,*) '### Error: Fail in read in elasticity definition : ' , cid
      call fstr_ctrl_err_stop
    endif
  end subroutine fstr_setup_ELASTIC

  !-----------------------------------------------------------------------------!
  !> Read in !PLASTIC                                                           !
  !-----------------------------------------------------------------------------!
  subroutine fstr_setup_PLASTIC( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    type(fstr_solid), pointer :: fstrSOLID
    integer(kind=kint) :: cid

    cid = fstr_setup_current_material( ctrl, P )
    fstrSOLID => P%SOLID

    if( fstr_ctrl_get_PLASTICITY( ctrl,                                        &
        fstrSOLID%materials(cid)%mtype,       &
        fstrSOLID%materials(cid)%nlgeom_flag, &
        fstrSOLID%materials(cid)%variables,   &
        fstrSOLID%materials(cid)%dict)/=0 ) then
      write(*,*) '### Error: Fail in read in plasticity definition : ' , cid
      call fstr_ctrl_err_stop
    endif
  end subroutine fstr_setup_PLASTIC

  !-----------------------------------------------------------------------------!
  !> Read in !HYPERELASTIC                                                      !
  !-----------------------------------------------------------------------------!
  subroutine fstr_setup_HYPERELASTIC( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    type(fstr_solid), pointer :: fstrSOLID
    integer(kind=kint) :: cid

    cid = fstr_setup_current_material( ctrl, P )
    fstrSOLID => P%SOLID

    if( fstr_ctrl_get_HYPERELASTIC( ctrl,                                        &
        fstrSOLID%materials(cid)%mtype,       &
        fstrSOLID%materials(cid)%nlgeom_flag, &
        fstrSOLID%materials(cid)%variables,   &
        fstrSOLID%materials(cid)%dict)/=0 ) then
      write(*,*) '### Error: Fail in read in hyperelasticity definition : ' , cid
      call fstr_ctrl_err_stop
    endif
  end subroutine fstr_setup_HYPERELASTIC

  !-----------------------------------------------------------------------------!
  !> Read in !VISCOELASTIC                                                      !
  !-----------------------------------------------------------------------------!
  subroutine fstr_setup_VISCOELASTIC( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    type(fstr_solid), pointer :: fstrSOLID
    integer(kind=kint) :: cid

    cid = fstr_setup_current_material( ctrl, P )
    fstrSOLID => P%SOLID

    if( fstr_ctrl_get_VISCOELASTICITY( ctrl,                                        &
        fstrSOLID%materials(cid)%mtype,       &
        fstrSOLID%materials(cid)%nlgeom_flag, &
        fstrSOLID%materials(cid)%dict)/=0 ) then
      write(*,*) '### Error: Fail in read in viscoelasticity definition : ' , cid
      call fstr_ctrl_err_stop
    endif
  end subroutine fstr_setup_VISCOELASTIC

  !-----------------------------------------------------------------------------!
  !> Read in !TRS                                                               !
  !-----------------------------------------------------------------------------!
  subroutine fstr_setup_TRS( ctrl, P )
    use mMaterial
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    type(fstr_solid), pointer :: fstrSOLID
    integer(kind=kint) :: cid

    cid = fstr_setup_current_material( ctrl, P )
    fstrSOLID => P%SOLID

    if( fstrSOLID%materials(cid)%mtype/=VISCOELASTIC ) then
      write(*,*) '### WARNING: TRS can only be defined for viscoelastic material! It is ignored! '
      write(ILOG,*) '### WARNING: TRS can only be defined for viscoelastic material! It is ignored! '
    else
      if( fstr_ctrl_get_TRS( ctrl, fstrSOLID%materials(cid)%mtype, fstrSOLID%materials(cid)%variables)/=0 ) then
        write(*,*) '### Error: Fail in read in TRS definition : ' , cid
        call fstr_ctrl_err_stop
      endif
    endif
  end subroutine fstr_setup_TRS

  !-----------------------------------------------------------------------------!
  !> Read in !CREEP                                                             !
  !-----------------------------------------------------------------------------!
  subroutine fstr_setup_CREEP( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    type(fstr_solid), pointer :: fstrSOLID
    integer(kind=kint) :: cid

    cid = fstr_setup_current_material( ctrl, P )
    fstrSOLID => P%SOLID

    if( fstr_ctrl_get_VISCOPLASTICITY( ctrl,                                        &
        fstrSOLID%materials(cid)%mtype,       &
        fstrSOLID%materials(cid)%nlgeom_flag, &
        fstrSOLID%materials(cid)%dict)/=0 ) then
      write(*,*) '### Error: Fail in read in creep definition : ' , cid
      call fstr_ctrl_err_stop
    endif
  end subroutine fstr_setup_CREEP

  !-----------------------------------------------------------------------------!
  !> Read in !DENSITY                                                           !
  !-----------------------------------------------------------------------------!
  subroutine fstr_setup_DENSITY( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    type(fstr_solid), pointer :: fstrSOLID
    integer(kind=kint) :: cid

    cid = fstr_setup_current_material( ctrl, P )
    fstrSOLID => P%SOLID

    if( fstr_ctrl_get_DENSITY( ctrl, fstrSOLID%materials(cid)%variables )/=0 ) then
      write(*,*) '### Error: Fail in read in density definition : ' , cid
      call fstr_ctrl_err_stop
    endif
  end subroutine fstr_setup_DENSITY

  !-----------------------------------------------------------------------------!
  !> Read in !EXPANSION_COEF                                                    !
  !-----------------------------------------------------------------------------!
  subroutine fstr_setup_EXPANSION_COEFF( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    type(fstr_solid), pointer :: fstrSOLID
    integer(kind=kint) :: cid

    cid = fstr_setup_current_material( ctrl, P )
    fstrSOLID => P%SOLID

    if( fstr_ctrl_get_EXPANSION_COEFF( ctrl, fstrSOLID%materials(cid)%variables, &
        fstrSOLID%materials(cid)%dict)/=0 )  then
      write(*,*) '### Error: Fail in read in expansion coefficient definition : ' , cid
      call fstr_ctrl_err_stop
    endif
  end subroutine fstr_setup_EXPANSION_COEFF

  !-----------------------------------------------------------------------------!
  !> Read in !DAMPING                                                           !
  !-----------------------------------------------------------------------------!
  subroutine fstr_setup_DAMPING( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    type(fstr_solid), pointer :: fstrSOLID
    integer(kind=kint) :: cid

    cid = fstr_setup_current_material( ctrl, P )
    fstrSOLID => P%SOLID

    if( fstr_ctrl_get_RAYLEIGH_DAMPING( ctrl, fstrSOLID%materials(cid)%variables, &
        fstrSOLID%materials(cid)%is_elem_Rayleigh_damping)/=0 )  then
      write(*,*) '### Error: Fail in read in damping definition : ' , cid
      call fstr_ctrl_err_stop
    endif
  end subroutine fstr_setup_DAMPING

  !-----------------------------------------------------------------------------!
  !> Read in !FLUID                                                             !
  !-----------------------------------------------------------------------------!
  subroutine fstr_setup_FLUID( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    type(fstr_solid), pointer :: fstrSOLID
    integer(kind=kint) :: cid

    cid = fstr_setup_current_material( ctrl, P )
    fstrSOLID => P%SOLID

    if( fstr_ctrl_get_FLUID( ctrl,                                 &
        fstrSOLID%materials(cid)%mtype,       &
        fstrSOLID%materials(cid)%nlgeom_flag, &
        fstrSOLID%materials(cid)%variables,   &
        fstrSOLID%materials(cid)%dict)/=0 ) then
      write(*,*) '### Error: Fail in read in fluid definition : ' , cid
      call fstr_ctrl_err_stop
    endif
  end subroutine fstr_setup_FLUID

  !-----------------------------------------------------------------------------!
  !> Read in !CURE_KINETICS                                                      !
  !-----------------------------------------------------------------------------!
  subroutine fstr_setup_CURE_KINETICS( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    type(fstr_solid), pointer :: fstrSOLID
    integer(kind=kint) :: cid
    real(kind=kreal) :: kinetics(6)

    cid = fstr_setup_current_material( ctrl, P )
    fstrSOLID => P%SOLID

    if( fstrSOLID%materials(cid)%mtype /= ELASTIC ) then
      call fstr_setup_util_err_stop( '### Error: !CURE_KINETICS must follow isotropic !ELASTIC' )
    endif
    if( fstr_ctrl_get_CURE_KINETICS( ctrl, -P%MESH%zero_temp, kinetics, fstrSOLID%materials(cid)%dict )/=0 ) then
      write(*,*) '### Error: Fail in read in cure kinetics definition : ' , cid
      call fstr_ctrl_err_stop
    endif
    ! the backward Euler equation brackets its root only with n>0 and m>=0
    if( any(kinetics(1:4) < 0.d0) .or. kinetics(5) < 0.d0 .or. kinetics(6) <= 0.d0 ) then
      call fstr_setup_util_err_stop( '### Error: !CURE_KINETICS requires A1, E1/R, A2, E2/R, m >= 0 and n > 0' )
    endif
    fstrSOLID%materials(cid)%is_curing = .true.
  end subroutine fstr_setup_CURE_KINETICS

  !-----------------------------------------------------------------------------!
  !> Read in !CURE_GEL_POINT                                                     !
  !-----------------------------------------------------------------------------!
  subroutine fstr_setup_CURE_GEL_POINT( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    type(fstr_solid), pointer :: fstrSOLID
    integer(kind=kint) :: cid
    real(kind=kreal) :: alpha_gel

    cid = fstr_setup_current_material( ctrl, P )
    fstrSOLID => P%SOLID

    if( fstr_ctrl_get_CURE_GEL_POINT( ctrl, alpha_gel, fstrSOLID%materials(cid)%dict )/=0 ) then
      write(*,*) '### Error: Fail in read in gel point definition : ' , cid
      call fstr_ctrl_err_stop
    endif
    if( alpha_gel < 0.d0 .or. alpha_gel >= 1.d0 ) then
      call fstr_setup_util_err_stop( '### Error: !CURE_GEL_POINT requires 0 <= degree of cure < 1' )
    endif
  end subroutine fstr_setup_CURE_GEL_POINT

  !-----------------------------------------------------------------------------!
  !> Read in !CURE_SHRINKAGE                                                     !
  !-----------------------------------------------------------------------------!
  subroutine fstr_setup_CURE_SHRINKAGE( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    type(fstr_solid), pointer :: fstrSOLID
    integer(kind=kint) :: cid
    real(kind=kreal) :: shrinkage

    cid = fstr_setup_current_material( ctrl, P )
    fstrSOLID => P%SOLID

    if( fstr_ctrl_get_CURE_SHRINKAGE( ctrl, shrinkage, fstrSOLID%materials(cid)%dict )/=0 ) then
      write(*,*) '### Error: Fail in read in cure shrinkage definition : ' , cid
      call fstr_ctrl_err_stop
    endif
    ! the volume ratio 1-s*alpha of the shrinkage stays positive
    if( shrinkage < 0.d0 .or. shrinkage >= 1.d0 ) then
      call fstr_setup_util_err_stop( '### Error: !CURE_SHRINKAGE requires 0 <= volume shrinkage < 1' )
    endif
  end subroutine fstr_setup_CURE_SHRINKAGE

  !-----------------------------------------------------------------------------!
  !> Read in !SPRING_D                                                          !
  !-----------------------------------------------------------------------------!
  subroutine fstr_setup_SPRING_D( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    type(fstr_solid), pointer :: fstrSOLID
    integer(kind=kint) :: cid

    cid = fstr_setup_current_material( ctrl, P )
    fstrSOLID => P%SOLID

    if( fstr_ctrl_get_SPRING_D( ctrl,                                        &
        fstrSOLID%materials(cid)%mtype,       &
        fstrSOLID%materials(cid)%nlgeom_flag, &
        fstrSOLID%materials(cid)%variables_i,  &
        fstrSOLID%materials(cid)%dict)/=0 ) then
      write(*,*) '### Error: Fail in read in spring_d definition : ' , cid
      call fstr_ctrl_err_stop
    endif
  end subroutine fstr_setup_SPRING_D

  !-----------------------------------------------------------------------------!
  !> Read in !SPRING_A                                                          !
  !-----------------------------------------------------------------------------!
  subroutine fstr_setup_SPRING_A( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    type(fstr_solid), pointer :: fstrSOLID
    integer(kind=kint) :: cid

    cid = fstr_setup_current_material( ctrl, P )
    fstrSOLID => P%SOLID

    if( fstr_ctrl_get_SPRING_A( ctrl,                                        &
        fstrSOLID%materials(cid)%mtype,       &
        fstrSOLID%materials(cid)%nlgeom_flag, &
        fstrSOLID%materials(cid)%variables_i,  &
        fstrSOLID%materials(cid)%dict)/=0 ) then
      write(*,*) '### Error: Fail in read in spring_a definition : ' , cid
      call fstr_ctrl_err_stop
    endif
  end subroutine fstr_setup_SPRING_A

  !-----------------------------------------------------------------------------!
  !> Read in !DASHPOT_D                                                         !
  !-----------------------------------------------------------------------------!
  subroutine fstr_setup_DASHPOT_D( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    type(fstr_solid), pointer :: fstrSOLID
    integer(kind=kint) :: cid

    cid = fstr_setup_current_material( ctrl, P )
    fstrSOLID => P%SOLID

    if( fstr_ctrl_get_DASHPOT_D( ctrl,                                        &
        fstrSOLID%materials(cid)%mtype,       &
        fstrSOLID%materials(cid)%nlgeom_flag, &
        fstrSOLID%materials(cid)%variables_i,  &
        fstrSOLID%materials(cid)%dict)/=0 ) then
      write(*,*) '### Error: Fail in read in dashpot_d definition : ' , cid
      call fstr_ctrl_err_stop
    endif
  end subroutine fstr_setup_DASHPOT_D

  !-----------------------------------------------------------------------------!
  !> Read in !DASHPOT_A                                                         !
  !-----------------------------------------------------------------------------!
  subroutine fstr_setup_DASHPOT_A( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    type(fstr_solid), pointer :: fstrSOLID
    integer(kind=kint) :: cid

    cid = fstr_setup_current_material( ctrl, P )
    fstrSOLID => P%SOLID

    if( fstr_ctrl_get_DASHPOT_A( ctrl,                                        &
        fstrSOLID%materials(cid)%mtype,       &
        fstrSOLID%materials(cid)%nlgeom_flag, &
        fstrSOLID%materials(cid)%variables_i,  &
        fstrSOLID%materials(cid)%dict)/=0 ) then
      write(*,*) '### Error: Fail in read in dashpot_a definition : ' , cid
      call fstr_ctrl_err_stop
    endif
  end subroutine fstr_setup_DASHPOT_A

  !-----------------------------------------------------------------------------!
  !> Read in !USER_MATERIAL                                                     !
  !-----------------------------------------------------------------------------!
  subroutine fstr_setup_USER_MATERIAL( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    type(fstr_solid), pointer :: fstrSOLID
    integer(kind=kint) :: cid

    cid = fstr_setup_current_material( ctrl, P )
    fstrSOLID => P%SOLID

    if( fstr_ctrl_get_USERMATERIAL( ctrl, fstrSOLID%materials(cid)%mtype,   &
        fstrSOLID%materials(cid)%nlgeom_flag, fstrSOLID%materials(cid)%nfstatus, &
        fstrSOLID%materials(cid)%variables(101:) )/=0 ) then
      write(*,*) '### Error: Fail in read in user defined material : ' , cid
      call fstr_ctrl_err_stop
    endif
  end subroutine fstr_setup_USER_MATERIAL

  !-----------------------------------------------------------------------------!
  !> Read in !OUTPUT_RES                                                        !
  !-----------------------------------------------------------------------------!
  subroutine fstr_setup_OUTPUT_RES( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    type(hecmwST_local_mesh), pointer :: hecMESH
    type(fstr_solid), pointer :: fstrSOLID
    integer(kind=kint) :: c_output

    hecMESH => P%MESH
    fstrSOLID => P%SOLID

    c_output=3
    if( .not. fstr_ctrl_get_outitem( ctrl, fstrSOLID%output_ctrl(c_output)%outinfo ) ) then
      write(*,*) '### Error: Fail in read in node output definition : ' , c_output
      call fstr_ctrl_err_stop
    endif
    call fstr_setup_output_group( hecMESH, 'OUTPUT_RES', fstrSOLID%output_ctrl(c_output)%outinfo )
  end subroutine fstr_setup_OUTPUT_RES

  !-----------------------------------------------------------------------------!
  !> Read in !OUTPUT_VIS                                                        !
  !-----------------------------------------------------------------------------!
  subroutine fstr_setup_OUTPUT_VIS( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    type(hecmwST_local_mesh), pointer :: hecMESH
    type(fstr_solid), pointer :: fstrSOLID
    integer(kind=kint) :: c_output

    hecMESH => P%MESH
    fstrSOLID => P%SOLID

    c_output=4
    if( .not. fstr_ctrl_get_outitem( ctrl, fstrSOLID%output_ctrl(c_output)%outinfo ) ) then
      write(*,*) '### Error: Fail in read in element output definition : ' , c_output
      call fstr_ctrl_err_stop
    endif
    call fstr_setup_output_group( hecMESH, 'OUTPUT_VIS', fstrSOLID%output_ctrl(c_output)%outinfo )
  end subroutine fstr_setup_OUTPUT_VIS

  !> Find the group named by GROUP of !OUTPUT_RES or !OUTPUT_VIS among the node groups,
  !> and then among the element groups. GROUP=ALL leaves the output unrestricted.
  subroutine fstr_setup_output_group( hecMESH, header_name, outinfo )
    implicit none
    type(hecmwST_local_mesh), intent(in) :: hecMESH
    character(len=*), intent(in)         :: header_name
    type(output_info), intent(inout)     :: outinfo

    integer(kind=kint) :: i
    character(len=256) :: msg

    outinfo%grp_id = -1
    outinfo%grp_elem = .false.
    if( hecmw_streqr( outinfo%grp_id_name, 'ALL' ) ) return
    do i=1,hecMESH%node_group%n_grp
      if( hecmw_streqr( hecMESH%node_group%grp_name(i), outinfo%grp_id_name ) ) then
        outinfo%grp_id = i
        return
      endif
    enddo
    do i=1,hecMESH%elem_group%n_grp
      if( hecmw_streqr( hecMESH%elem_group%grp_name(i), outinfo%grp_id_name ) ) then
        outinfo%grp_id = i
        outinfo%grp_elem = .true.
        return
      endif
    enddo
    write(msg,*) '### Error: !', header_name, ' : Group "', trim(outinfo%grp_id_name), '" does not exist.'
    call fstr_setup_util_err_stop(msg)
  end subroutine fstr_setup_output_group

  !-----------------------------------------------------------------------------!
  !> Read in !ULOAD                                                             !
  !-----------------------------------------------------------------------------!
  subroutine fstr_setup_ULOAD( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    if( fstr_ctrl_get_USERLOAD( ctrl )/=0 ) then
      write(*,*) '### Error: Fail in read in ULOAD definition : '
      call fstr_ctrl_err_stop
    endif
  end subroutine fstr_setup_ULOAD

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

end module m_fstr_solid_setup
