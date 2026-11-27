!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> \brief This module provides functions to read in the analysis data of an inp file
!! and do necessary preparation for following calculation, like m_fstr_setup for a cnt file.
!! hecmw1 reads the mesh, the materials and the sections of the same file,
!! and the material constants that hecmw1 does not read are added here to the materials of the mesh.
!! The cards of the inp format are read in its syntax, and the cards of FrontISTR's own settings
!! are the cnt cards with '*' as the header character, read by the readers of the cnt cards.
module m_fstr_setup_inp
  use m_fstr
  use hecmw_setup_util, only &
    : hecmw_expand_integer_array &
    , hecmw_expand_real_array &
    , hecmw_streqr
  use fstr_setup_util
  use m_fstr_solid_setup, only &
    : fstr_setup_SECTION &
    , fstr_setup_WRITE_flags &
    , fstr_setup_WRITE_store &
    , fstr_setup_EXPANSION_COEFF &
    , fstr_setup_step_links &
    , fstr_solid_append_boundary &
    , fstr_solid_append_cload &
    , fstr_solid_append_temperature
  use m_fstr_param_setup, only &
    : fstr_setup_SOLVER &
    , fstr_setup_NONLINEAR_SOLVER &
    , fstr_setup_AUTOINC_PARAM &
    , fstr_setup_CONVERG_PARAM
  use m_fstr_setup_finish
  use fstr_ctrl_util_f
  use fstr_ctrl_material, only : fstr_ctrl_get_MATERIAL
  implicit none
  private
  public :: fstr_setup_inp

contains

  !=============================================================================!
  !> Read in and initialize the analysis data of an inp file                    !
  !=============================================================================!
  subroutine fstr_setup_inp( inp_filename, hecMESH, hecMAT, fstrPARAM,  &
      fstrSOLID, fstrEIG, fstrHEAT, fstrDYNAMIC, fstrCPL, fstrFREQ )
    character(len=HECMW_FILENAME_LEN) :: inp_filename
    type(hecmwST_local_mesh),target :: hecMESH
    type(hecmwST_matrix),target :: hecMAT
    type(fstr_param),target   :: fstrPARAM
    type(fstr_solid),target   :: fstrSOLID
    type(fstr_eigen),target     :: fstrEIG
    type(fstr_heat),target    :: fstrHEAT
    type(fstr_dynamic),target :: fstrDYNAMIC
    type(fstr_couple),target  :: fstrCPL
    type(fstr_freqanalysis), target :: fstrFREQ

    integer(kind=kint) :: ctrl, rcode
    type(fstr_param_pack) :: P
    type(fstr_card_table) :: T
    integer(kind=kint) :: total(FSTR_CARD_MAX)
    type(fstr_setup_counts) :: counts

    ! packaging
    P%MESH   => hecMESH
    P%MAT    => hecMAT
    P%PARAM  => fstrPARAM
    P%SOLID  => fstrSOLID
    P%EIGEN  => fstrEIG
    P%HEAT   => fstrHEAT
    P%DYN    => fstrDYNAMIC
    P%CPL    => fstrCPL
    P%FREQ   => fstrFREQ

    fstrPARAM%contact_algo = kcaALagrange

    ! Defaults of an inp file: the linear solver is DIRECTmf unless *SOLVER is given,
    ! with the solver type of a direct method as fstr_setup_SOLVER sets it, and the result file is written.
    hecMAT%Iarray(2)  = 106
    hecMAT%Iarray(99) = hecMAT%Iarray(2) - 99
    fstrPARAM%fg_result = kON

    call fstr_setup_inp_cards( T )

    ctrl = fstr_ctrl_open_inp( inp_filename )
    if( ctrl < 0 ) then
      write(*,*) '### Error: Cannot read the inp file : ', trim(inp_filename)
      write(ILOG,*) '### Error: Cannot read the inp file : ', trim(inp_filename)
      call fstr_ctrl_err_stop
    end if

    P%STATE%step = 0
    call fstr_setup_inp_read_cards( ctrl, T, 1, total, P )

    ! ----- the other counts stay 0: the materials are those of the mesh,
    ! and the other cards are not stored in the arrays that fstr_setup_prepare allocates.
    ! The steps are those of a static analysis. An eigen analysis takes the default step, as without *STEP.
    if( P%PARAM%solution_type == kstSTATIC ) counts%steps = fstr_card_total( T, total, 'STEP' )
    counts%autoinc_params = fstr_card_total( T, total, 'AUTOINC_PARAM' )
    counts%converg_params = fstr_card_total( T, total, 'CONVERG_PARAM' )
    if( counts%steps > 0 .and. fstr_card_total( T, total, 'analysis' ) /= counts%steps ) &
      call fstr_setup_util_err_stop( '### Error: *STEP : each step needs one *STATIC' )
    call fstr_setup_inp_groups( P, counts%steps )
    call fstr_setup_prepare( P, counts )
    call fstr_setup_inp_formulation( P )

    ! -----
    rcode = fstr_ctrl_rewind( ctrl )
    P%STATE%step = 0
    call fstr_setup_inp_read_cards( ctrl, T, 2, total, P )
    call fstr_setup_inp_steps( P )

    call fstr_setup_finish( P, counts )
    rcode = fstr_ctrl_close( ctrl )

  end subroutine fstr_setup_inp

  !> Adds the cards of an inp file to the table T, by the names without the '*' of the header.
  !> The cards of the inp format are read in the first reading, so that fstr_setup_prepare knows the analysis type,
  !> the steps and all the boundary conditions. The second reading stores the steps that fstr_setup_prepare allocates,
  !> and the material constants into the materials that fstr_setup_prepare makes from the mesh.
  subroutine fstr_setup_inp_cards( T )
    implicit none
    type(fstr_card_table) :: T

    ! The cards of the inp format. Without *STEP, the conditions go into the default step, as in a cnt file
    ! without !STEP. *STEP also refers by name to *AUTOINC_PARAM and *CONVERG_PARAM read before it.
    ! The analysis cards share a sequence, so that the second one in the step is found.
    call fstr_card_add( T, 'STEP',     first=fstr_setup_inp_STEP, second=fstr_setup_inp_STEP_store )
    call fstr_card_add( T, 'END STEP' )
    call fstr_card_add( T, 'STATIC',   first=fstr_setup_inp_STATIC, second=fstr_setup_inp_STATIC_store, seq='analysis' )
    call fstr_card_add( T, 'FREQUENCY', first=fstr_setup_inp_FREQUENCY, seq='analysis' )
    call fstr_card_add( T, 'BOUNDARY', first=fstr_setup_inp_BOUNDARY )
    call fstr_card_add( T, 'CLOAD',    first=fstr_setup_inp_CLOAD )
    call fstr_card_add( T, 'TEMPERATURE', first=fstr_setup_inp_TEMPERATURE )
    call fstr_card_add( T, 'INITIAL CONDITIONS', first=fstr_setup_inp_INITIAL_CONDITIONS )

    ! The material constants that hecmw1 does not read, stored in the material of the last *MATERIAL
    call fstr_card_add( T, 'MATERIAL',  second=fstr_setup_inp_MATERIAL )
    call fstr_card_add( T, 'EXPANSION', second=fstr_setup_inp_EXPANSION )

    ! FrontISTR's own cards, read as the cnt cards
    call fstr_card_add( T, 'SOLVER',   first=fstr_setup_SOLVER )
    call fstr_card_add( T, 'NONLINEAR_SOLVER', first=fstr_setup_NONLINEAR_SOLVER )
    call fstr_card_add( T, 'AUTOINC_PARAM',    second=fstr_setup_AUTOINC_PARAM )
    call fstr_card_add( T, 'CONVERG_PARAM',    second=fstr_setup_CONVERG_PARAM )
    call fstr_card_add( T, 'SECTION',  second=fstr_setup_SECTION )
    call fstr_card_add( T, 'WRITE',    first=fstr_setup_inp_WRITE, second=fstr_setup_WRITE_store )

    ! Read by hecmw1
    call fstr_card_add( T, 'HEADING' )
    call fstr_card_add( T, 'NODE' )
    call fstr_card_add( T, 'ELEMENT' )
    call fstr_card_add( T, 'NSET' )
    call fstr_card_add( T, 'ELSET' )
    call fstr_card_add( T, 'ELASTIC' )
    call fstr_card_add( T, 'DENSITY' )
    call fstr_card_add( T, 'CONDUCTIVITY' )
    call fstr_card_add( T, 'SPECIFIC HEAT' )
    call fstr_card_add( T, 'SOLID SECTION' )
    call fstr_card_add( T, 'SHELL SECTION' )
    call fstr_card_add( T, 'EQUATION' )
    call fstr_card_add( T, 'AMPLITUDE' )

    ! The controls of the iterations and the times of the output requests, skipped with a warning.
    ! They do not change the results at the end of a step.
    call fstr_card_add( T, 'CONTROLS',       first=fstr_setup_inp_skipped )
    call fstr_card_add( T, 'TIME POINTS',    first=fstr_setup_inp_skipped )

    ! Output requests, skipped with a warning. FrontISTR writes its own result file.
    call fstr_card_add( T, 'NODE PRINT',     first=fstr_setup_inp_output_request )
    call fstr_card_add( T, 'EL PRINT',       first=fstr_setup_inp_output_request )
    call fstr_card_add( T, 'NODE FILE',      first=fstr_setup_inp_output_request )
    call fstr_card_add( T, 'EL FILE',        first=fstr_setup_inp_output_request )
    call fstr_card_add( T, 'CONTACT PRINT',  first=fstr_setup_inp_output_request )
    call fstr_card_add( T, 'CONTACT FILE',   first=fstr_setup_inp_output_request )
    call fstr_card_add( T, 'SECTION PRINT',  first=fstr_setup_inp_output_request )
    call fstr_card_add( T, 'OUTPUT',         first=fstr_setup_inp_output_request )
    call fstr_card_add( T, 'NODE OUTPUT',    first=fstr_setup_inp_output_request )
    call fstr_card_add( T, 'ELEMENT OUTPUT', first=fstr_setup_inp_output_request )
    call fstr_card_add( T, 'CONTACT OUTPUT', first=fstr_setup_inp_output_request )
  end subroutine fstr_setup_inp_cards

  !> Reads the cards of the inp file in order, and calls the reader of each card in the table T for the reading ipass
  !> (1 or 2), as fstr_setup_read_cards does for a cnt file. The first reading stops at a card not in T, since the cards
  !> of the inp format that are not read yet would change the analysis. A parameter of a card of the analysis data that
  !> its reader does not read is skipped with a warning.
  subroutine fstr_setup_inp_read_cards( ctrl, T, ipass, total, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_card_table), intent(in) :: T
    integer(kind=kint), intent(in) :: ipass
    integer(kind=kint), intent(inout) :: total(:)
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode, k, comma, next_comma, i, c
    integer(kind=kint) :: pos(size(total))
    character(len=HECMW_NAME_LEN) :: header_name
    character(len=256) :: header, param
    logical :: supported

    pos(:) = 0
    do
      rcode = fstr_ctrl_get_c_h_name_inp( ctrl, header_name, HECMW_NAME_LEN )
      if( ipass == 1 ) then
        select case( trim(header_name) )
        case( '*STEP', '*END STEP', '*STATIC', '*FREQUENCY', '*BOUNDARY', '*CLOAD', &
            '*TEMPERATURE', '*INITIAL CONDITIONS', '*EXPANSION' )
          rcode = fstr_ctrl_get_line( ctrl, fstr_ctrl_get_c_h_pos(ctrl), header, len(header) )
          if( rcode /= 0 ) call fstr_ctrl_err_stop
          comma = index( header, ',' )
          do while( comma > 0 )
            header = adjustl( header(comma+1:) )
            next_comma = index( header, ',' )
            param = header
            if( next_comma > 0 ) param = header(:next_comma-1)
            if( len_trim(param) > 0 ) then
              i = index( param, '=' )
              if( i > 0 ) param = param(:i-1)
              do i = 1, len_trim(param)
                c = iachar( param(i:i) )
                if( c >= iachar('a') .and. c <= iachar('z') ) param(i:i) = achar( c - iachar('a') + iachar('A') )
              enddo
              supported = .false.
              select case( trim(header_name) )
              case( '*STEP' )
                supported = param == 'NLGEOM' .or. param == 'INC' .or. param == 'AUTOINCPARAM' &
                  .or. param == 'CONVERGPARAM'
              case( '*STATIC' )
                supported = param == 'DIRECT'
              case( '*FREQUENCY' )
                supported = param == 'SOLVER' .or. param == 'STORAGE'
              case( '*BOUNDARY' )
                supported = param == 'AMPLITUDE' .or. param == 'OP' .or. param == 'FIXED'
              case( '*CLOAD' )
                supported = param == 'AMPLITUDE' .or. param == 'OP'
              case( '*TEMPERATURE' )
                supported = param == 'AMPLITUDE' .or. param == 'USER' .or. param == 'SUBMODEL' .or. param == 'FILE' &
                  .or. param == 'INPUT'
              case( '*INITIAL CONDITIONS' )
                supported = param == 'TYPE' .or. param == 'INPUT'
              case( '*EXPANSION' )
                supported = param == 'TYPE' .or. param == 'ZERO'
              end select
              ! FrontISTR cannot shift the time of an amplitude
              if( param == 'TIME DELAY' .and. ( header_name == '*BOUNDARY' .or. header_name == '*CLOAD' ) ) &
                call fstr_setup_inp_err_stop( ctrl, 'TIME DELAY is not supported yet' )
              if( .not. supported ) call fstr_setup_inp_warn( ctrl, P, &
                'unsupported parameter '//trim(param)//' is skipped' )
            endif
            comma = next_comma
          enddo
        end select
      endif
      k = fstr_card_find( T, header_name(2:), P%STATE%version )
      if( k > 0 ) then
        call fstr_card_read( ctrl, T, k, ipass, header_name, pos, total, P )
      else if( ipass == 1 ) then
        call fstr_setup_inp_err_stop( ctrl, 'not supported in an inp file yet' )
      endif
      if( fstr_ctrl_seek_next_header( ctrl ) == 0 ) exit
    end do
    if( ipass == 1 ) total(:) = pos(:)
  end subroutine fstr_setup_inp_read_cards

  !> Stops with msg about the card at the current header of ctrl and its line in the inp file
  subroutine fstr_setup_inp_err_stop( ctrl, msg )
    implicit none
    integer(kind=kint) :: ctrl
    character(len=*), intent(in) :: msg

    integer(kind=kint) :: rcode
    character(len=HECMW_NAME_LEN) :: header_name
    character(len=HECMW_MSG_LEN) :: s

    rcode = fstr_ctrl_get_c_h_name_inp( ctrl, header_name, HECMW_NAME_LEN )
    write( s, '(a,a,a,i0,a,a)' ) '### Error: ', trim(header_name), ' (line:', fstr_ctrl_get_c_h_line_no( ctrl ), &
      ') : ', msg
    call fstr_setup_util_err_stop( trim(s) )
  end subroutine fstr_setup_inp_err_stop

  !> Writes msg about the card at the current header of ctrl and its line in the inp file as a warning
  subroutine fstr_setup_inp_warn( ctrl, P, msg )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P
    character(len=*), intent(in) :: msg

    integer(kind=kint) :: rcode
    character(len=HECMW_NAME_LEN) :: header_name

    if( P%MESH%my_rank /= 0 ) return
    rcode = fstr_ctrl_get_c_h_name_inp( ctrl, header_name, HECMW_NAME_LEN )
    write(*,'(a,a,a,i0,a,a)') ' Warning: ', trim(header_name), ' (line:', fstr_ctrl_get_c_h_line_no( ctrl ), &
      ') : ', msg
  end subroutine fstr_setup_inp_warn

  !> Stops at what, which is not supported yet in an analysis of more than one step. See fstr_setup_inp_STEP.
  subroutine fstr_setup_inp_steps_err_stop( ctrl, what )
    implicit none
    integer(kind=kint) :: ctrl
    character(len=*), intent(in) :: what

    call fstr_setup_inp_err_stop( ctrl, what//' with more than one step is not supported yet' )
  end subroutine fstr_setup_inp_steps_err_stop

  !> OP=NEW of a *BOUNDARY or a *CLOAD in a step is used only on the first card of the name in the step, as in
  !> the inp format. The card is not the first if the groups grpid(1:n) of the conditions read so far have the step.
  subroutine fstr_setup_inp_first_op( ctrl, P, header_name, grpid, n, step, op )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P
    character(len=*), intent(in) :: header_name
    integer(kind=kint), pointer :: grpid(:)
    integer(kind=kint), intent(in) :: n, step
    integer(kind=kint), intent(inout) :: op

    if( n == 0 ) return
    if( .not. any( grpid(1:n) == step ) ) return
    op = 1
    call fstr_setup_inp_warn( ctrl, P, 'OP=NEW is not used, since OP of the first '//header_name//' of a step is used' )
  end subroutine fstr_setup_inp_first_op

  !-----------------------------------------------------------------------------!
  !> Read in *STEP                                                              !
  !-----------------------------------------------------------------------------!
  !> P%STATE%step is set to this step, after the conditions of the previous step replace those of the earlier steps
  !> (fstr_setup_inp_replace). NLGEOM given in the first step makes the analysis geometrically nonlinear,
  !> as NLSTATIC of !SOLUTION, and stays in the later steps as in the inp format. Since a FrontISTR analysis is
  !> geometrically nonlinear in all the steps or in none, NLGEOM given first in a later step stops.
  !> AMPLITUDE= of a condition stops with more than one step, since FrontISTR takes the amplitude again in each step
  !> a condition is active, while the inp format keeps the value at the end of the step in the later steps.
  !> *FREQUENCY stops with more than one step, since an eigen analysis takes the default step. So does *TEMPERATURE,
  !> since the temperatures are not read in the later steps yet.
  subroutine fstr_setup_inp_STEP( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode, is_nlgeom, nlgeom

    call fstr_setup_inp_replace( P )  ! at the end of the previous step
    P%STATE%step = P%STATE%slot%first
    if( P%STATE%step > 1 ) then
      if( P%SOLID%BOUNDARY_ngrp_tot > 0 ) then
        if( any( P%SOLID%BOUNDARY_ngrp_amp(1:P%SOLID%BOUNDARY_ngrp_tot) > 0 ) ) &
          call fstr_setup_inp_steps_err_stop( ctrl, 'AMPLITUDE= of a condition' )
      endif
      if( P%SOLID%CLOAD_ngrp_tot > 0 ) then
        if( any( P%SOLID%CLOAD_ngrp_amp(1:P%SOLID%CLOAD_ngrp_tot) > 0 ) ) &
          call fstr_setup_inp_steps_err_stop( ctrl, 'AMPLITUDE= of a condition' )
      endif
      if( P%PARAM%solution_type == kstEIGEN ) call fstr_setup_inp_steps_err_stop( ctrl, '*FREQUENCY' )
      if( P%SOLID%TEMP_ngrp_tot > 0 ) call fstr_setup_inp_steps_err_stop( ctrl, '*TEMPERATURE' )
    endif

    is_nlgeom = 0
    rcode = fstr_ctrl_get_param_ex( ctrl, 'NLGEOM ', '# ', 0, 'E', is_nlgeom )
    if( is_nlgeom == 0 ) return
    nlgeom = 1
    rcode = fstr_ctrl_get_param_ex( ctrl, 'NLGEOM ', 'YES,NO ', 0, 'P', nlgeom )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    if( nlgeom == 1 ) then
      if( P%STATE%step > 1 .and. .not. P%PARAM%nlgeom ) &
        call fstr_setup_inp_err_stop( ctrl, 'NLGEOM given first in a later step is not supported yet' )
      P%PARAM%nlgeom = .true.
    else if( P%PARAM%nlgeom ) then
      call fstr_setup_inp_warn( ctrl, P, 'NLGEOM=NO is not used, since NLGEOM of an earlier step stays' )
    endif
  end subroutine fstr_setup_inp_STEP

  !> Read in *STEP after fstr_setup_prepare and store the step: INC is the upper bound of the automatic increments
  !> (100 by default), and FrontISTR's own AUTOINCPARAM and CONVERGPARAM refer to *AUTOINC_PARAM and *CONVERG_PARAM
  !> as those of !STEP.
  subroutine fstr_setup_inp_STEP_store( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode, inc
    character(len=HECMW_NAME_LEN) :: ainc_name, cnv_name

    P%STATE%step = P%STATE%slot%first
    if( .not. associated(P%SOLID%step_ctrl) ) return  ! an eigen analysis takes the default step
    inc = 100
    rcode = fstr_ctrl_get_param_ex( ctrl, 'INC ', '# ', 0, 'I', inc )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    if( inc < 1 ) call fstr_setup_inp_err_stop( ctrl, 'INC must be positive' )
    ainc_name = ' '
    rcode = fstr_ctrl_get_param_ex( ctrl, 'AUTOINCPARAM ', '# ', 0, 'S', ainc_name )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    cnv_name = ' '
    rcode = fstr_ctrl_get_param_ex( ctrl, 'CONVERGPARAM ', '# ', 0, 'S', cnv_name )
    if( rcode /= 0 ) call fstr_ctrl_err_stop

    P%SOLID%step_ctrl(P%STATE%step)%num_substep = inc
    ! *STEP has no time increment: that of a static step is read in *STATIC
    call fstr_setup_step_links( P%PARAM, P%SOLID, P%DYN, P%STATE%step, ' ', ainc_name, cnv_name, .false. )
  end subroutine fstr_setup_inp_STEP_store

  !-----------------------------------------------------------------------------!
  !> Read in *STATIC                                                            !
  !-----------------------------------------------------------------------------!
  subroutine fstr_setup_inp_STATIC( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    if( P%STATE%slot%first > max( P%STATE%step, 1 ) ) &
      call fstr_setup_inp_err_stop( ctrl, 'only one analysis card is allowed in a step' )
    if( P%STATE%slot%first < P%STATE%step ) call fstr_setup_inp_err_stop( ctrl, 'each step needs one *STATIC' )

    P%PARAM%solution_type = kstSTATIC
  end subroutine fstr_setup_inp_STATIC

  !> Read in *STATIC after fstr_setup_prepare and store its time increments in the step. The data line is the initial
  !> increment, the time period of the step, and the minimum and the maximum increments, used in a geometrically
  !> nonlinear analysis: DIRECT fixes the increment to the initial one, and the increments are automatic without it.
  !> A step of a linear analysis is solved at once over its time period, at whose end the amplitudes are taken.
  subroutine fstr_setup_inp_STATIC_store( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode, is_direct, k
    real(kind=kreal) :: dt, period, dtmin, dtmax

    k = P%STATE%step
    if( k == 0 ) return
    is_direct = 0
    rcode = fstr_ctrl_get_param_ex( ctrl, 'DIRECT ', '# ', 0, 'E', is_direct )
    dt = 1.0d0
    period = 1.0d0
    dtmin = -1.0d0
    dtmax = 1.0d+30
    if( fstr_ctrl_get_data_line_n( ctrl ) > 0 ) then
      rcode = fstr_ctrl_get_data_ex( ctrl, 1, 'rrrr ', dt, period, dtmin, dtmax )
      if( rcode /= 0 ) call fstr_ctrl_err_stop
    endif
    if( dt <= 0.0d0 .or. period <= 0.0d0 ) &
      call fstr_setup_inp_err_stop( ctrl, 'the time increment and the time period must be positive' )
    if( dtmin < 0.0d0 ) dtmin = min( dt, 1.0d-5*period )

    P%SOLID%step_ctrl(k)%elapsetime = period
    if( .not. P%PARAM%nlgeom ) then
      P%SOLID%step_ctrl(k)%initdt = period
      return
    endif
    P%SOLID%step_ctrl(k)%initdt = dt
    if( is_direct == 1 ) then
      P%SOLID%step_ctrl(k)%inc_type = stepFixedInc
      P%SOLID%step_ctrl(k)%num_substep = max( int( (period + 0.999999999d0*dt)/dt ), 1 )
    else
      P%SOLID%step_ctrl(k)%inc_type = stepAutoInc
      P%SOLID%step_ctrl(k)%mindt = min( dtmin, dt )
      P%SOLID%step_ctrl(k)%maxdt = dtmax
    endif
  end subroutine fstr_setup_inp_STATIC_store

  !-----------------------------------------------------------------------------!
  !> Read in *FREQUENCY                                                         !
  !-----------------------------------------------------------------------------!
  !> The data line is the number of eigenfrequencies, and the lower and the upper value of a frequency range.
  !> The lowest eigenfrequencies are computed whatever the range is, since the range of the inp format only selects
  !> the ones written out. All of them are written to the result file.
  subroutine fstr_setup_inp_FREQUENCY( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode, storage
    real(kind=kreal) :: fmin, fmax
    character(len=HECMW_NAME_LEN) :: solver

    if( P%STATE%step > 1 ) call fstr_setup_inp_steps_err_stop( ctrl, '*FREQUENCY' )
    if( P%STATE%slot%first > 1 ) call fstr_setup_inp_err_stop( ctrl, 'only one analysis card is allowed in a step' )
    if( P%PARAM%nlgeom ) call fstr_setup_inp_err_stop( ctrl, 'NLGEOM is not supported with *FREQUENCY yet' )

    solver = ' '
    rcode = fstr_ctrl_get_param_ex( ctrl, 'SOLVER ', '# ', 0, 'S', solver )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    if( solver == 'MATRIXSTORAGE' ) then
      call fstr_setup_inp_err_stop( ctrl, 'SOLVER=MATRIXSTORAGE is not supported' )
    else if( solver /= ' ' ) then
      call fstr_setup_inp_warn( ctrl, P, 'SOLVER='//trim(solver)// &
        ' is skipped. The linear solver is given by *SOLVER, DIRECTmf by default' )
    endif

    storage = 2
    rcode = fstr_ctrl_get_param_ex( ctrl, 'STORAGE ', 'YES,NO ', 0, 'P', storage )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    if( storage == 1 ) call fstr_setup_inp_warn( ctrl, P, &
      'STORAGE=YES is skipped. The eigenmodes are written to the result file of FrontISTR' )

    fmin = 0.0d0
    fmax = -1.0d0
    rcode = fstr_ctrl_get_data_ex( ctrl, 1, 'Irr ', P%EIGEN%nget, fmin, fmax )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    if( P%EIGEN%nget < 1 ) call fstr_setup_inp_err_stop( ctrl, 'the number of eigenfrequencies must be positive' )
    if( fmin > 0.0d0 .or. fmax >= 0.0d0 ) call fstr_setup_inp_warn( ctrl, P, &
      'the frequency range is skipped. All the eigenmodes computed are written to the result file' )

    P%PARAM%solution_type = kstEIGEN
  end subroutine fstr_setup_inp_FREQUENCY

  !-----------------------------------------------------------------------------!
  !> Read in *BOUNDARY                                                          !
  !-----------------------------------------------------------------------------!
  !> A data line is a node or a node set, the first dof, the last dof (the first dof if omitted)
  !> and the value (0 if omitted). The value is the total displacement, which TYPE=TOTAL of !BOUNDARY takes
  !> from the displacement at the start of the step, and FIXED holds the displacement at the end of the
  !> previous step, as an incremental displacement of 0.
  !> Each dof is an entry of its own, whose group (GRPID) is the step it starts in, 0 in the model data,
  !> until fstr_setup_inp_groups. The entries of the earlier steps and the model data stop at the nodes and dof of
  !> the entries of a step, at the end of the step (fstr_setup_inp_replace_boundary), and all of them with OP=NEW
  !> of the first *BOUNDARY in the step (fstr_setup_inp_first_op), in the first step as well.
  !> P%STATE%boundary_end keeps the step each entry stops in.
  subroutine fstr_setup_inp_BOUNDARY( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode, n, m, i, d, op, is_fixed, istot, step, old_size, f
    character(len=HECMW_NAME_LEN) :: amp, rotc_name, data_fmt
    character(len=HECMW_NAME_LEN), allocatable :: grp_names(:), names(:)
    integer(kind=kint), allocatable :: dof_ids(:), dof_ide(:), dofs(:)
    real(kind=kreal), allocatable :: vals(:), dof_vals(:)

    amp = ' '
    rcode = fstr_ctrl_get_param_ex( ctrl, 'AMPLITUDE ', '# ', 0, 'S', amp )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    if( amp /= ' ' .and. P%STATE%step > 1 ) call fstr_setup_inp_steps_err_stop( ctrl, 'AMPLITUDE= of a condition' )
    op = 1
    rcode = fstr_ctrl_get_param_ex( ctrl, 'OP ', 'MOD,NEW ', 0, 'P', op )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    is_fixed = 0
    rcode = fstr_ctrl_get_param_ex( ctrl, 'FIXED ', '# ', 0, 'E', is_fixed )
    rotc_name = ' '

    n = fstr_ctrl_get_data_line_n( ctrl )
    allocate( grp_names(n), dof_ids(n), dof_ide(n), vals(n) )
    dof_ide = 0
    vals = 0.0d0
    if( n > 0 ) then
      write( data_fmt, '(a,i0,a)' ) 'S', HECMW_NAME_LEN, 'Iir '
      rcode = fstr_ctrl_get_data_array_ex( ctrl, data_fmt, grp_names, dof_ids, dof_ide, vals )
      if( rcode /= 0 ) call fstr_ctrl_err_stop
    endif
    where( dof_ide == 0 ) dof_ide = dof_ids
    istot = 1
    if( is_fixed == 1 ) then
      istot = 0
      vals = 0.0d0
    endif

    m = sum( max( dof_ide - dof_ids + 1, 0 ) )
    allocate( names(m), dofs(m), dof_vals(m) )
    m = 0
    do i = 1, n
      do d = dof_ids(i), dof_ide(i)
        m = m + 1
        names(m) = grp_names(i)
        dofs(m) = d
        dof_vals(m) = vals(i)
      enddo
    enddo

    step = P%STATE%step
    old_size = P%SOLID%BOUNDARY_ngrp_tot
    if( op == 2 .and. step > 0 ) &
      call fstr_setup_inp_first_op( ctrl, P, '*BOUNDARY', P%SOLID%BOUNDARY_ngrp_GRPID, old_size, step, op )
    if( op == 2 .and. step > 0 ) then
      do f = 1, old_size
        if( P%STATE%boundary_end(f) == 0 .and. P%SOLID%BOUNDARY_ngrp_GRPID(f) < step ) P%STATE%boundary_end(f) = step
      enddo
    endif
    call fstr_solid_append_boundary( P%MESH, P%SOLID, '*BOUNDARY', step, istot, rotc_name, &
      amp, m, names, dofs, dofs, dof_vals )
    call hecmw_expand_integer_array( P%STATE%boundary_end, old_size, P%SOLID%BOUNDARY_ngrp_tot )
  end subroutine fstr_setup_inp_BOUNDARY

  !-----------------------------------------------------------------------------!
  !> Read in *CLOAD                                                             !
  !-----------------------------------------------------------------------------!
  !> A data line is a node or a node set, the dof and the value. The group (GRPID) of a load is the step it starts in,
  !> and a load is active to the end, so that FrontISTR keeps its value in the later steps. The loads of a step
  !> replace those of the earlier steps at their nodes and dof, and OP=NEW of the first *CLOAD in the step replaces
  !> all of them, by the loads that cancel them, added at the end of the step (fstr_setup_inp_replace_cload).
  !> The loads given at the same nodes and dof in a step are summed.
  subroutine fstr_setup_inp_CLOAD( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode, n, op, step
    character(len=HECMW_NAME_LEN) :: amp, rotc_name, data_fmt
    character(len=HECMW_NAME_LEN), allocatable :: grp_names(:)
    integer(kind=kint), allocatable :: dofs(:)
    real(kind=kreal), allocatable :: vals(:)

    amp = ' '
    rcode = fstr_ctrl_get_param_ex( ctrl, 'AMPLITUDE ', '# ', 0, 'S', amp )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    if( amp /= ' ' .and. P%STATE%step > 1 ) call fstr_setup_inp_steps_err_stop( ctrl, 'AMPLITUDE= of a condition' )
    op = 1
    rcode = fstr_ctrl_get_param_ex( ctrl, 'OP ', 'MOD,NEW ', 0, 'P', op )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    rotc_name = ' '

    n = fstr_ctrl_get_data_line_n( ctrl )
    allocate( grp_names(n), dofs(n), vals(n) )
    if( n > 0 ) then
      write( data_fmt, '(a,i0,a)' ) 'S', HECMW_NAME_LEN, 'IR '
      rcode = fstr_ctrl_get_data_array_ex( ctrl, data_fmt, grp_names, dofs, vals )
      if( rcode /= 0 ) call fstr_ctrl_err_stop
    endif

    step = max( P%STATE%step, 1 )
    if( op == 2 .and. P%STATE%step > 1 ) &
      call fstr_setup_inp_first_op( ctrl, P, '*CLOAD', P%SOLID%CLOAD_ngrp_GRPID, P%SOLID%CLOAD_ngrp_tot, step, op )
    if( op == 2 .and. P%STATE%step > 1 ) P%STATE%cload_new = step
    call fstr_solid_append_cload( P%MESH, P%SOLID, '*CLOAD', step, rotc_name, &
      amp, n, grp_names, dofs, vals )
  end subroutine fstr_setup_inp_CLOAD

  !-----------------------------------------------------------------------------!
  !> Read in *TEMPERATURE                                                       !
  !-----------------------------------------------------------------------------!
  !> A data line is a node or a node set and its temperature at the end of the step. The temperature gradients of
  !> shells and beams after it are not read. The nodes not given keep their initial temperature.
  !> An analysis of more than one step stops (fstr_setup_inp_STEP).
  subroutine fstr_setup_inp_TEMPERATURE( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode, n, i, is_given
    character(len=HECMW_NAME_LEN) :: data_fmt
    character(len=HECMW_NAME_LEN), allocatable :: grp_names(:)
    real(kind=kreal), allocatable :: vals(:)
    character(len=9), parameter :: params(5) = [ 'AMPLITUDE', 'USER     ', 'SUBMODEL ', 'FILE     ', 'INPUT    ' ]

    if( P%STATE%step > 1 ) call fstr_setup_inp_steps_err_stop( ctrl, '*TEMPERATURE' )
    do i = 1, size(params)
      is_given = 0
      rcode = fstr_ctrl_get_param_ex( ctrl, params(i)//' ', '# ', 0, 'E', is_given )
      if( is_given /= 0 ) call fstr_setup_inp_err_stop( ctrl, trim(params(i))//' is not supported yet' )
    end do
    call fstr_setup_inp_check_constant_materials( ctrl, P )

    n = fstr_ctrl_get_data_line_n( ctrl )
    allocate( grp_names(n), vals(n) )
    if( n > 0 ) then
      write( data_fmt, '(a,i0,a)' ) 'S', HECMW_NAME_LEN, 'R '
      rcode = fstr_ctrl_get_data_array_ex( ctrl, data_fmt, grp_names, vals )
      if( rcode /= 0 ) call fstr_ctrl_err_stop
    endif

    call fstr_solid_append_temperature( P%MESH, P%SOLID, '*TEMPERATURE', 1, n, grp_names, vals )
  end subroutine fstr_setup_inp_TEMPERATURE

  !-----------------------------------------------------------------------------!
  !> Read in *INITIAL CONDITIONS                                                !
  !-----------------------------------------------------------------------------!
  !> hecmw1 reads the initial temperatures of TYPE=TEMPERATURE into the mesh, and FrontISTR uses them as given to every node.
  subroutine fstr_setup_inp_INITIAL_CONDITIONS( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode, n
    character(len=HECMW_NAME_LEN) :: type_name

    type_name = ' '
    rcode = fstr_ctrl_get_param_ex( ctrl, 'TYPE ', '# ', 0, 'S', type_name )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    if( type_name /= 'TEMPERATURE' ) &
      call fstr_setup_inp_err_stop( ctrl, 'TYPE='//trim(type_name)//' is not supported yet' )

    n = 0
    if( P%MESH%hecmw_flag_initcon == 1 ) n = P%MESH%node_init_val_index(P%MESH%n_node)
    if( n /= P%MESH%n_node ) call fstr_setup_inp_err_stop( ctrl, 'the initial temperature must be given to all the nodes' )
    call fstr_setup_inp_check_constant_materials( ctrl, P )
  end subroutine fstr_setup_inp_INITIAL_CONDITIONS

  !> Stops at the card of ctrl if a material constant read by hecmw1 has a table of temperatures, since FrontISTR
  !> takes one value independent of the temperature from the materials of the mesh.
  subroutine fstr_setup_inp_check_constant_materials( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: i

    do i = 1, P%MESH%material%n_mat_subitem
      if( P%MESH%material%mat_table_index(i) - P%MESH%material%mat_table_index(i-1) > 1 ) then
        call fstr_setup_inp_err_stop( ctrl, &
          'not supported yet with a material constant depending on the temperature (*ELASTIC, *DENSITY)' )
      endif
    end do
  end subroutine fstr_setup_inp_check_constant_materials

  !> P%STATE%cid is set to the material of the mesh with the name of this card, or to -1 for a material
  !> that hecmw1 skipped with a warning, whose material cards are not read
  subroutine fstr_setup_inp_MATERIAL( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: i
    character(len=HECMW_FILENAME_LEN) :: mName

    if( fstr_ctrl_get_MATERIAL( ctrl, mName ) /= 0 ) call fstr_ctrl_err_stop
    P%STATE%cid = -1
    do i = 1, P%MESH%material%n_mat
      if( hecmw_streqr( P%MESH%material%mat_name(i), mName ) ) then
        P%STATE%cid = i
        exit
      endif
    end do
  end subroutine fstr_setup_inp_MATERIAL

  !-----------------------------------------------------------------------------!
  !> Read in *EXPANSION                                                         !
  !-----------------------------------------------------------------------------!
  !> Stored by the reader of !EXPANSION_COEF in the material of the last *MATERIAL. Only a coefficient independent of
  !> the temperature is read. Its thermal strain alpha (T - T0) does not depend on ZERO, the reference temperature of
  !> the coefficient, which is not used.
  subroutine fstr_setup_inp_EXPANSION( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode, is_type

    if( P%STATE%cid == 0 ) call fstr_setup_inp_err_stop( ctrl, 'given before *MATERIAL' )
    if( P%STATE%cid < 0 ) return
    is_type = 0
    rcode = fstr_ctrl_get_param_ex( ctrl, 'TYPE ', '# ', 0, 'E', is_type )
    if( is_type /= 0 ) call fstr_setup_inp_err_stop( ctrl, &
      'TYPE is not supported yet; omit it for an isotropic coefficient' )
    if( fstr_ctrl_get_data_line_n( ctrl ) /= 1 ) call fstr_setup_inp_err_stop( ctrl, &
      'only a coefficient independent of the temperature, in one data line, is supported yet' )

    call fstr_setup_EXPANSION_COEFF( ctrl, P )
  end subroutine fstr_setup_inp_EXPANSION

  !-----------------------------------------------------------------------------!
  !> Read in *WRITE                                                             !
  !-----------------------------------------------------------------------------!
  !> The same as !WRITE of a cnt file without VISUAL, since the visualization is set by !VISUAL of a cnt file.
  subroutine fstr_setup_inp_WRITE( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    call fstr_setup_WRITE_flags( ctrl, P )
    if( P%PARAM%fg_visual == kON ) call fstr_setup_inp_err_stop( ctrl, 'VISUAL is not supported in an inp file yet' )
  end subroutine fstr_setup_inp_WRITE

  !> An output request of the inp format, skipped with a warning
  subroutine fstr_setup_inp_output_request( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode
    character(len=HECMW_NAME_LEN) :: header_name

    if( P%MESH%my_rank /= 0 ) return
    rcode = fstr_ctrl_get_c_h_name_inp( ctrl, header_name, HECMW_NAME_LEN )
    write(*,'(a,a,a,i0,a)') ' Warning: ', trim(header_name), ' (line:', fstr_ctrl_get_c_h_line_no( ctrl ), &
      ') is skipped. The results are written to the result file of FrontISTR'
  end subroutine fstr_setup_inp_output_request

  !> A card of the inp format skipped with a warning
  subroutine fstr_setup_inp_skipped( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode
    character(len=HECMW_NAME_LEN) :: header_name

    if( P%MESH%my_rank /= 0 ) return
    rcode = fstr_ctrl_get_c_h_name_inp( ctrl, header_name, HECMW_NAME_LEN )
    write(*,'(a,a,a,i0,a)') ' Warning: ', trim(header_name), ' (line:', fstr_ctrl_get_c_h_line_no( ctrl ), &
      ') is skipped'
  end subroutine fstr_setup_inp_skipped

  !> After the first reading of an inp file of nstep steps, makes the conditions of the last step replace those of
  !> the earlier steps (fstr_setup_inp_replace), and sets the group (GRPID) of each !BOUNDARY entry to the pair of
  !> the step it starts in and the step it stops in, which fstr_setup_inp_steps takes back. The entries of the model
  !> data start in the first step, and are in the group 1 without *STEP.
  subroutine fstr_setup_inp_groups( P, nstep )
    implicit none
    type(fstr_param_pack) :: P
    integer(kind=kint), intent(in) :: nstep

    integer(kind=kint) :: e, s, last

    if( nstep == 0 ) then
      do e = 1, P%SOLID%BOUNDARY_ngrp_tot
        P%SOLID%BOUNDARY_ngrp_GRPID(e) = max( P%SOLID%BOUNDARY_ngrp_GRPID(e), 1 )
      enddo
      if( associated(P%STATE%boundary_end) ) deallocate( P%STATE%boundary_end )
      return
    endif
    call fstr_setup_inp_replace( P )

    do e = 1, P%SOLID%BOUNDARY_ngrp_tot
      s = max( P%SOLID%BOUNDARY_ngrp_GRPID(e), 1 )
      last = P%STATE%boundary_end(e)
      if( last == 0 ) last = nstep + 1
      P%SOLID%BOUNDARY_ngrp_GRPID(e) = fstr_setup_inp_group_id( s, last, nstep )
    enddo
    if( associated(P%STATE%boundary_end) ) deallocate( P%STATE%boundary_end )
  end subroutine fstr_setup_inp_groups

  !> Whether the sum val of loads, whose absolute values sum to scale, is zero up to the round-off of the loads
  !> cancelling each other
  logical function fstr_setup_inp_cancelled( val, scale )
    implicit none
    real(kind=kreal), intent(in) :: val, scale

    fstr_setup_inp_cancelled = abs( val ) <= 1.0d-12*scale
  end function fstr_setup_inp_cancelled

  !> The group (GRPID) of a !BOUNDARY entry active from the step first to the step before last, of nstep steps
  integer(kind=kint) function fstr_setup_inp_group_id( first, last, nstep )
    implicit none
    integer(kind=kint), intent(in) :: first, last, nstep

    fstr_setup_inp_group_id = (last - 1)*nstep + first
  end function fstr_setup_inp_group_id

  !> Makes each step of the inp file take the conditions active in it: the !BOUNDARY entries by the steps in their
  !> groups (fstr_setup_inp_groups), and the loads of the step and the earlier steps.
  subroutine fstr_setup_inp_steps( P )
    implicit none
    type(fstr_param_pack) :: P

    integer(kind=kint) :: nstep, k, e, g, n, i
    integer(kind=kint), allocatable :: groups(:)

    if( .not. associated(P%SOLID%step_ctrl) ) return
    nstep = size(P%SOLID%step_ctrl)
    allocate( groups(max(P%SOLID%BOUNDARY_ngrp_tot, 1)) )
    do k = 1, nstep
      n = 0
      do e = 1, P%SOLID%BOUNDARY_ngrp_tot
        g = P%SOLID%BOUNDARY_ngrp_GRPID(e)
        if( any( groups(1:n) == g ) ) cycle
        if( mod(g-1, nstep) + 1 > k .or. (g-1)/nstep + 1 <= k ) cycle
        n = n + 1
        groups(n) = g
      enddo
      if( n > 0 ) then
        allocate( P%SOLID%step_ctrl(k)%Boundary(n) )
        P%SOLID%step_ctrl(k)%Boundary(:) = groups(1:n)
      endif
      if( P%SOLID%CLOAD_ngrp_tot + P%SOLID%DLOAD_ngrp_tot + P%SOLID%TEMP_ngrp_tot + P%SOLID%SPRING_ngrp_tot > 0 ) then
        allocate( P%SOLID%step_ctrl(k)%Load(k) )
        do i = 1, k
          P%SOLID%step_ctrl(k)%Load(i) = i
        enddo
      endif
    enddo
  end subroutine fstr_setup_inp_steps

  !> At the end of the step P%STATE%step of an inp file, makes the conditions of the step replace those of the
  !> earlier steps at each of their nodes and dofs, as in the inp format: the !BOUNDARY entries stop there
  !> (fstr_setup_inp_replace_boundary), and the loads are cancelled there (fstr_setup_inp_replace_cload).
  !> A node set given in part gets a new node group, made on all the ranks by the counts of fstr_setup_inp_split,
  !> so that all the ranks have the same conditions and node groups, as in a serial analysis.
  subroutine fstr_setup_inp_replace( P )
    implicit none
    type(fstr_param_pack) :: P

    if( P%STATE%step < 2 ) return
    call fstr_setup_inp_replace_boundary( P, P%STATE%step )
    call fstr_setup_inp_replace_cload( P, P%STATE%step )
  end subroutine fstr_setup_inp_replace

  !> Stops in the step k the !BOUNDARY entries of the earlier steps active in it, at the nodes and dofs of the entries
  !> of the step k. An entry of which the step k gives some of the nodes is followed by an entry of the same values
  !> from the step k, of a new node group of the rest of its nodes.
  subroutine fstr_setup_inp_replace_boundary( P, k )
    implicit none
    type(fstr_param_pack) :: P
    integer(kind=kint), intent(in) :: k

    integer(kind=kint) :: n, m, e, f, i, j, nc
    integer(kind=kint), allocatable :: dof(:), cand(:), cgrp(:), cdof(:), part(:)
    logical, allocatable :: use(:), mark(:,:)

    n = P%SOLID%BOUNDARY_ngrp_tot
    if( n == 0 ) return
    if( count( P%SOLID%BOUNDARY_ngrp_GRPID(1:n) == k ) == 0 ) return
    allocate( dof(n), use(n), cand(n) )
    do e = 1, n
      dof(e) = mod( P%SOLID%BOUNDARY_ngrp_type(e), 10 )
      use(e) = P%SOLID%BOUNDARY_ngrp_GRPID(e) < k .and. P%STATE%boundary_end(e) == 0
    enddo
    call fstr_setup_inp_pairs( P%MESH, n, P%SOLID%BOUNDARY_ngrp_ID, dof, use, cand, nc, cgrp, cdof )
    if( nc == 0 ) return

    allocate( mark(maxval(cdof(1:nc)), P%MESH%n_node), part(nc) )
    mark(:,:) = .false.
    do e = 1, n
      if( P%SOLID%BOUNDARY_ngrp_GRPID(e) /= k .or. dof(e) > size(mark, 1) ) cycle
      i = P%SOLID%BOUNDARY_ngrp_ID(e)
      do j = P%MESH%node_group%grp_index(i-1) + 1, P%MESH%node_group%grp_index(i)
        mark( dof(e), P%MESH%node_group%grp_item(j) ) = .true.
      enddo
    enddo
    call fstr_setup_inp_split( P%MESH, nc, cgrp, cdof, mark, .false., 'FSTR_INP_BOUNDARY_', k, part )

    m = 0
    do e = 1, n
      if( cand(e) == 0 ) cycle
      if( part(cand(e)) == 0 ) cycle
      P%STATE%boundary_end(e) = k
      if( part(cand(e)) > 0 ) m = m + 1
    enddo
    if( m == 0 ) return
    call hecmw_expand_integer_array( P%SOLID%BOUNDARY_ngrp_GRPID, n, n + m )
    call hecmw_expand_integer_array( P%SOLID%BOUNDARY_ngrp_ID, n, n + m )
    call hecmw_expand_integer_array( P%SOLID%BOUNDARY_ngrp_type, n, n + m )
    call hecmw_expand_real_array( P%SOLID%BOUNDARY_ngrp_val, n, n + m )
    call hecmw_expand_integer_array( P%SOLID%BOUNDARY_ngrp_amp, n, n + m )
    call hecmw_expand_integer_array( P%SOLID%BOUNDARY_ngrp_istot, n, n + m )
    call hecmw_expand_integer_array( P%SOLID%BOUNDARY_ngrp_rotID, n, n + m )
    call hecmw_expand_integer_array( P%SOLID%BOUNDARY_ngrp_centerID, n, n + m )
    call hecmw_expand_integer_array( P%STATE%boundary_end, n, n + m )
    f = n
    do e = 1, n
      if( cand(e) == 0 ) cycle
      if( part(cand(e)) <= 0 ) cycle
      f = f + 1
      P%SOLID%BOUNDARY_ngrp_GRPID(f) = k
      P%SOLID%BOUNDARY_ngrp_ID(f) = part(cand(e))
      P%SOLID%BOUNDARY_ngrp_type(f) = P%SOLID%BOUNDARY_ngrp_type(e)
      P%SOLID%BOUNDARY_ngrp_val(f) = P%SOLID%BOUNDARY_ngrp_val(e)
      P%SOLID%BOUNDARY_ngrp_amp(f) = P%SOLID%BOUNDARY_ngrp_amp(e)
      P%SOLID%BOUNDARY_ngrp_istot(f) = P%SOLID%BOUNDARY_ngrp_istot(e)
      P%SOLID%BOUNDARY_ngrp_rotID(f) = P%SOLID%BOUNDARY_ngrp_rotID(e)
      P%SOLID%BOUNDARY_ngrp_centerID(f) = P%SOLID%BOUNDARY_ngrp_centerID(e)
    enddo
    P%SOLID%BOUNDARY_ngrp_tot = n + m
  end subroutine fstr_setup_inp_replace_boundary

  !> Adds in the step k the loads that cancel those of the earlier steps at the nodes and dofs of the loads of the
  !> step k, or at all their nodes with OP=NEW of the step (P%STATE%cload_new). The earlier loads of a node group
  !> and a dof are summed, and the load cancelling the sum is given to the group, or to a new node group of the nodes
  !> of the group that the step k gives.
  subroutine fstr_setup_inp_replace_cload( P, k )
    implicit none
    type(fstr_param_pack) :: P
    integer(kind=kint), intent(in) :: k

    integer(kind=kint) :: n, m, e, f, i, j, nc
    integer(kind=kint), allocatable :: cand(:), cgrp(:), cdof(:), part(:), first(:)
    real(kind=kreal), allocatable :: val(:), scale(:)
    logical, allocatable :: use(:), mark(:,:)

    n = P%SOLID%CLOAD_ngrp_tot
    if( n == 0 ) return
    if( P%STATE%cload_new /= k .and. count( P%SOLID%CLOAD_ngrp_GRPID(1:n) == k ) == 0 ) return
    allocate( use(n), cand(n) )
    do e = 1, n
      use(e) = P%SOLID%CLOAD_ngrp_GRPID(e) < k .and. P%SOLID%CLOAD_ngrp_DOF(e) > 0
    enddo
    call fstr_setup_inp_pairs( P%MESH, n, P%SOLID%CLOAD_ngrp_ID, P%SOLID%CLOAD_ngrp_DOF, use, cand, nc, cgrp, cdof )
    if( nc == 0 ) return

    ! the sum of the earlier loads of each pair, which is not cancelled if they cancel each other already
    allocate( val(nc), scale(nc), first(nc) )
    val(:) = 0.0d0
    scale(:) = 0.0d0
    first(:) = 0
    do e = 1, n
      i = cand(e)
      if( i == 0 ) cycle
      val(i) = val(i) + P%SOLID%CLOAD_ngrp_val(e)
      scale(i) = scale(i) + abs( P%SOLID%CLOAD_ngrp_val(e) )
      if( first(i) == 0 ) first(i) = e
    enddo
    m = 0
    do i = 1, nc
      if( fstr_setup_inp_cancelled( val(i), scale(i) ) ) cycle
      m = m + 1
      cgrp(m) = cgrp(i)
      cdof(m) = cdof(i)
      val(m) = val(i)
      first(m) = first(i)
    enddo
    nc = m
    if( nc == 0 ) return

    allocate( part(nc) )
    if( P%STATE%cload_new == k ) then
      part(:) = -1
    else
      allocate( mark(maxval(cdof(1:nc)), P%MESH%n_node) )
      mark(:,:) = .false.
      do e = 1, n
        if( P%SOLID%CLOAD_ngrp_GRPID(e) /= k ) cycle
        if( P%SOLID%CLOAD_ngrp_DOF(e) < 1 .or. P%SOLID%CLOAD_ngrp_DOF(e) > size(mark, 1) ) cycle
        i = P%SOLID%CLOAD_ngrp_ID(e)
        do j = P%MESH%node_group%grp_index(i-1) + 1, P%MESH%node_group%grp_index(i)
          mark( P%SOLID%CLOAD_ngrp_DOF(e), P%MESH%node_group%grp_item(j) ) = .true.
        enddo
      enddo
      call fstr_setup_inp_split( P%MESH, nc, cgrp, cdof, mark, .true., 'FSTR_INP_CLOAD_', k, part )
    endif

    m = count( part(1:nc) /= 0 )
    if( m == 0 ) return
    call hecmw_expand_integer_array( P%SOLID%CLOAD_ngrp_GRPID, n, n + m )
    call hecmw_expand_integer_array( P%SOLID%CLOAD_ngrp_ID, n, n + m )
    call hecmw_expand_integer_array( P%SOLID%CLOAD_ngrp_DOF, n, n + m )
    call hecmw_expand_real_array( P%SOLID%CLOAD_ngrp_val, n, n + m )
    call hecmw_expand_integer_array( P%SOLID%CLOAD_ngrp_amp, n, n + m )
    call hecmw_expand_integer_array( P%SOLID%CLOAD_ngrp_rotID, n, n + m )
    call hecmw_expand_integer_array( P%SOLID%CLOAD_ngrp_centerID, n, n + m )
    f = n
    do i = 1, nc
      if( part(i) == 0 ) cycle
      f = f + 1
      P%SOLID%CLOAD_ngrp_GRPID(f) = k
      P%SOLID%CLOAD_ngrp_ID(f) = cgrp(i)
      if( part(i) > 0 ) P%SOLID%CLOAD_ngrp_ID(f) = part(i)
      P%SOLID%CLOAD_ngrp_DOF(f) = cdof(i)
      P%SOLID%CLOAD_ngrp_val(f) = -val(i)
      P%SOLID%CLOAD_ngrp_amp(f) = P%SOLID%CLOAD_ngrp_amp(first(i))
      P%SOLID%CLOAD_ngrp_rotID(f) = P%SOLID%CLOAD_ngrp_rotID(first(i))
      P%SOLID%CLOAD_ngrp_centerID(f) = P%SOLID%CLOAD_ngrp_centerID(first(i))
    enddo
    P%SOLID%CLOAD_ngrp_tot = n + m
  end subroutine fstr_setup_inp_replace_cload

  !> Gives each condition e used (use(e)) of the n conditions of the node groups grp(:) and the dofs dof(:) the index
  !> cand(e) of its pair of a node group and a dof among the nc distinct pairs (cgrp(:), cdof(:)), and 0 to the others
  subroutine fstr_setup_inp_pairs( hecMESH, n, grp, dof, use, cand, nc, cgrp, cdof )
    implicit none
    type(hecmwST_local_mesh) :: hecMESH
    integer(kind=kint), intent(in) :: n, grp(:), dof(:)
    logical, intent(in) :: use(:)
    integer(kind=kint), intent(out) :: cand(:), nc
    integer(kind=kint), allocatable, intent(out) :: cgrp(:), cdof(:)

    integer(kind=kint) :: e, d, i, nc0
    integer(kind=kint), allocatable :: pair_of(:)

    allocate( cgrp(max(n, 1)), cdof(max(n, 1)), pair_of(hecMESH%node_group%n_grp) )
    cand(1:n) = 0
    pair_of(:) = 0
    nc = 0
    do d = 1, maxval( dof(1:n) )
      nc0 = nc
      do e = 1, n
        if( .not. use(e) .or. dof(e) /= d ) cycle
        if( pair_of(grp(e)) == 0 ) then
          nc = nc + 1
          pair_of(grp(e)) = nc
          cgrp(nc) = grp(e)
          cdof(nc) = d
        endif
        cand(e) = pair_of(grp(e))
      enddo
      do i = nc0 + 1, nc
        pair_of(cgrp(i)) = 0
      enddo
    enddo
  end subroutine fstr_setup_inp_pairs

  !> Finds over all the ranks how the node group cgrp(i) of each of the nc pairs is given by the nodes marked at the
  !> dof cdof(i) (mark(dof, node)): part(i) is 0 if none of its nodes is marked, -1 if all of them are, and otherwise
  !> a new node group of the nodes marked (if marked is .true.) or of those not marked, named by the prefix,
  !> the step k and i. The nodes are counted on the ranks they are internal in, and summed over all the ranks in one
  !> allreduce, so that all the ranks make the same groups, as the node groups are the same on all the ranks.
  subroutine fstr_setup_inp_split( hecMESH, nc, cgrp, cdof, mark, marked, prefix, k, part )
    use hecmw_setup_util, only : append_new_groups
    implicit none
    type(hecmwST_local_mesh), pointer :: hecMESH
    integer(kind=kint), intent(in) :: nc, cgrp(:), cdof(:), k
    logical, intent(in) :: mark(:,:), marked
    character(len=*), intent(in) :: prefix
    integer(kind=kint), intent(out) :: part(:)

    integer(kind=kint) :: i, j, inode, n_new, m, first_id
    integer(kind=kint), allocatable :: cnt(:), new_index(:), new_list(:)
    character(len=HECMW_NAME_LEN), allocatable :: new_name(:)

    ! the nodes of the group of each pair and those marked
    allocate( cnt(2*nc) )
    cnt(:) = 0
    do i = 1, nc
      do j = hecMESH%node_group%grp_index(cgrp(i)-1) + 1, hecMESH%node_group%grp_index(cgrp(i))
        inode = hecMESH%node_group%grp_item(j)
        if( inode > hecMESH%nn_internal ) cycle
        cnt(2*i-1) = cnt(2*i-1) + 1
        if( mark(cdof(i), inode) ) cnt(2*i) = cnt(2*i) + 1
      enddo
    enddo
    call hecmw_allreduce_I( hecMESH, cnt, 2*nc, hecmw_sum )

    n_new = 0
    m = 0
    do i = 1, nc
      part(i) = 0
      if( cnt(2*i) == 0 ) cycle
      part(i) = -1
      if( cnt(2*i) == cnt(2*i-1) ) cycle
      n_new = n_new + 1
      part(i) = n_new
      m = m + hecMESH%node_group%grp_index(cgrp(i)) - hecMESH%node_group%grp_index(cgrp(i)-1)
    enddo
    if( n_new == 0 ) return

    allocate( new_name(n_new), new_index(0:n_new), new_list(max(m, 1)) )
    new_index(0) = 0
    m = 0
    do i = 1, nc
      if( part(i) <= 0 ) cycle
      write( new_name(part(i)), '(a,i0,a,i0)' ) prefix, k, '_', i
      do j = hecMESH%node_group%grp_index(cgrp(i)-1) + 1, hecMESH%node_group%grp_index(cgrp(i))
        inode = hecMESH%node_group%grp_item(j)
        if( mark(cdof(i), inode) .neqv. marked ) cycle
        m = m + 1
        new_list(m) = inode
      enddo
      new_index(part(i)) = m
    enddo
    call append_new_groups( hecMESH, 'node_grp', n_new, new_name, new_index, new_list, first_id )
    do i = 1, nc
      if( part(i) > 0 ) part(i) = part(i) + first_id - 1
    enddo
  end subroutine fstr_setup_inp_split

  !> Sets the formulation of the sections by the inp element names, which hecmw1 keeps in sect_opt:
  !> C3D8 is computed with FBAR, C3D8I with IC, C3D20 with FI, and C3D8R, C3D20R, CPS4R, CPE4R, CPS8R and CPE8R
  !> with RI. CAX4R and CAX8R are computed with FI and a warning, since RI has no axisymmetric form. The sect_opt
  !> of the 2D elements with R (10 to 12) is set to that of their plane (0 to 2), since the R is read here.
  !> Called after the defaults by the analysis type are set and before *SECTION is read, which overrides it.
  subroutine fstr_setup_inp_formulation( P )
    implicit none
    type(fstr_param_pack) :: P

    integer(kind=kint) :: i
    logical :: axisym_ri

    axisym_ri = .false.
    do i = 1, P%MESH%section%n_sect
      select case( P%MESH%section%sect_opt(i) )
      case( HECMW_SECT_OPT_SOLID_FI )
        P%SOLID%sections(i)%elemopt361 = kel361FI
        P%SOLID%sections(i)%elemopt362 = kel362FI
      case( HECMW_SECT_OPT_SOLID_IC )
        P%SOLID%sections(i)%elemopt361 = kel361IC
      case( HECMW_SECT_OPT_SOLID_RI )
        P%SOLID%sections(i)%elemopt361 = kel361RI
        P%SOLID%sections(i)%elemopt362 = kel362RI
      case( HECMW_SECT_OPT_SOLID_FBAR )
        P%SOLID%sections(i)%elemopt361 = kel361FBAR
      case( HECMW_SECT_OPT_PSTRESS_RI, HECMW_SECT_OPT_PSTRAIN_RI )
        P%SOLID%sections(i)%elemopt241 = kel241RI
        P%SOLID%sections(i)%elemopt242 = kel242RI
        P%MESH%section%sect_opt(i) = P%MESH%section%sect_opt(i) - HECMW_SECT_OPT_PSTRESS_RI
      case( HECMW_SECT_OPT_ASYMMETRY_RI )
        P%MESH%section%sect_opt(i) = HECMW_SECT_OPT_ASYMMETRY
        axisym_ri = .true.
      end select
    enddo
    if( axisym_ri .and. P%MESH%my_rank == 0 ) write(*,'(a)') ' Warning: CAX4R and CAX8R are solved with full'// &
      ' integration, since the reduced integration is not supported for axisymmetric sections'
  end subroutine fstr_setup_inp_formulation

end module m_fstr_setup_inp
