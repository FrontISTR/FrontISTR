!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> \brief This module provides subroutines to read the cards of solid analysis
!! in the cnt format into fstr_solid. The readers of the cards and what depends
!! on the cnt format belong here. What the readers of any input file format can
!! call belongs to m_fstr_solid_append, even if only this module calls it now.
module m_fstr_solid_setup
  use m_fstr
  use hecmw_setup_util, only &
    : node_grp_name_to_id_ex &
    , hecmw_streqr
  use fstr_setup_util, only &
    : fstr_param_pack &
    , fstr_card_slot &
    , fstr_ctrl_err_stop &
    , amp_name_to_id &
    , fstr_setup_util_err_stop &
    , get_local_member_index
  use m_fstr_solid_append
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

end module m_fstr_solid_setup
