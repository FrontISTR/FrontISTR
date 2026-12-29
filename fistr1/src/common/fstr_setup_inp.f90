!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> \brief This module provides functions to read in the analysis data of an inp file
!! and do necessary preparation for following calculation, like m_fstr_setup for a cnt file.
!! hecmw1 reads the mesh, the materials and the sections of the same file, and the material cards are read here
!! again to store their tables of temperatures and the constants that hecmw1 does not read in the materials of the mesh.
!! *SOLID SECTION is read here again to give its orientation to the section.
!! The cards of the inp format are read in its syntax, and the cards of FrontISTR's own settings
!! are the cnt cards with '*' as the header character, read by the readers of the cnt cards.
module m_fstr_setup_inp
  use m_fstr
  use hecmw_setup_util, only &
    : hecmw_expand_integer_array &
    , hecmw_expand_real_array &
    , hecmw_streqr &
    , hecmw_str2index &
    , node_grp_name_to_id_ex &
    , elem_grp_name_to_id_ex &
    , append_new_group &
    , get_grp_id
  use mMaterial, only : M_DAMPING_RM, M_DAMPING_RK
  use fstr_setup_util
  use m_fstr_solid_setup, only &
    : fstr_setup_SECTION &
    , fstr_solid_init_contacts &
    , fstr_setup_WRITE_flags &
    , fstr_setup_WRITE_store &
    , fstr_setup_step_links &
    , fstr_solid_append_boundary &
    , fstr_solid_append_velocity &
    , fstr_solid_append_acceleration &
    , fstr_solid_append_cload &
    , fstr_solid_append_dload &
    , fstr_solid_append_temperature &
    , fstr_solid_append_transform &
    , fstr_solid_append_spring &
    , fstr_solid_append_element_activation
  use m_fstr_param_setup, only &
    : fstr_setup_SOLVER &
    , fstr_setup_NONLINEAR_SOLVER &
    , fstr_setup_AUTOINC_PARAM &
    , fstr_setup_CONVERG_PARAM &
    , fstr_setup_CONTACTALGO &
    , fstr_setup_CONTACT_PARAM &
    , fstr_get_ORIENTATION
  use m_fstr_freq_setup, only &
    : fstr_freq_append_fload
  use m_fstr_heat_setup, only &
    : fstr_heat_append_fixtemp &
    , fstr_heat_append_cflux &
    , fstr_heat_append_dflux &
    , fstr_heat_append_sflux &
    , fstr_heat_append_film &
    , fstr_heat_append_sfilm &
    , fstr_heat_append_radiate &
    , fstr_heat_append_sradiate
  use m_fstr_setup_finish
  use fstr_ctrl_util_f
  use fstr_ctrl_material, only : fstr_ctrl_get_MATERIAL, fstr_ctrl_set_ELASTICITY, fstr_ctrl_set_EXPANSION_COEFF, &
    fstr_ctrl_set_HYPERELASTIC, fstr_ctrl_set_PLASTICITY, fstr_ctrl_set_VISCOPLASTICITY, fstr_ctrl_set_VISCOELASTICITY, &
    fstr_ctrl_set_SPRING_D, fstr_ctrl_set_SPRING_A, fstr_ctrl_set_DASHPOT_D, fstr_ctrl_set_DASHPOT_A
  implicit none
  private
  public :: fstr_setup_inp

  !> pressure-overclosure of the *SURFACE BEHAVIOR of a *SURFACE INTERACTION, kpoNONE without the card
  integer(kind=kint), parameter :: kpoNONE = 0, kpoHARD = 1, kpoLINEAR = 2, kpoTIED = 3
  !> the labels NEG and POS of a side of a shell in the conditions of a heat analysis, above the numbers of the faces
  integer(kind=kint), parameter :: kfaceNEG = 7, kfacePOS = 8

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
    logical :: is_hyperelastic, is_static
    character(len=HECMW_MSG_LEN) :: msg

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
    P%STATE%in_step = .false.
    call fstr_setup_inp_find_analysis( ctrl, T, P )
    call fstr_setup_inp_read_cards( ctrl, T, 1, total, P )
    ! *HYPERELASTIC is solved only in a geometrically nonlinear analysis, with or without NLGEOM
    is_static = P%PARAM%solution_type == kstSTATIC .or. P%PARAM%solution_type == kstSTATICEIGEN
    is_hyperelastic = is_static .and. P%STATE%hyperelastic
    if( P%STATE%nlgeom_later > 0 .and. .not. is_hyperelastic ) then
      write( msg, '(a,i0,a)' ) '### Error: *STEP (line:', P%STATE%nlgeom_later, &
        ') : NLGEOM given first in a later step is not supported yet'
      call fstr_setup_util_err_stop( trim(msg) )
    endif
    ! A static analysis without NLGEOM is in the infinitesimal strains, in which *PLASTIC and *CREEP cannot be solved yet
    if( is_static .and. .not. P%PARAM%nlgeom .and. fstr_card_total( T, total, 'PLASTIC' ) &
      + fstr_card_total( T, total, 'CREEP' ) > 0 ) &
      call fstr_setup_util_err_stop( '### Error: *PLASTIC or *CREEP without NLGEOM of *STEP is not supported yet' )
    ! nor does it iterate for the stresses that relax in *VISCO
    if( is_static .and. .not. P%PARAM%nlgeom .and. fstr_card_total( T, total, 'VISCOELASTIC' ) > 0 .and. &
      P%STATE%visco > 0 ) call fstr_setup_util_err_stop( &
      '### Error: *VISCOELASTIC with *VISCO and without NLGEOM of *STEP is not supported yet' )
    if( is_hyperelastic .and. P%STATE%nlgeom_no > 0 .and. P%MESH%my_rank == 0 ) &
      write(*,'(a,i0,a)') ' Warning: *STEP (line:', P%STATE%nlgeom_no, &
      ') : NLGEOM=NO is not used, since *HYPERELASTIC makes the analysis geometrically nonlinear'
    if( is_hyperelastic ) P%PARAM%nlgeom = .true.
    if( P%PARAM%solution_type == kstSTATICEIGEN ) &
      call fstr_setup_inp_check_eigen_step( P, fstr_card_total( T, total, 'CONTACT PAIR' ) )
    if( P%PARAM%solution_type == kstEIGEN .and. .not. P%STATE%freq_response ) &
      call fstr_setup_inp_warn_eigen_conditions( P )
    call fstr_setup_inp_check_transform( P )
    ! The pressures follow the deformation in a geometrically nonlinear analysis, as the default FOLLOW=YES of !DLOAD.
    ! Set here, since the cards after *DLOAD and *DSLOAD may also make the analysis so.
    P%SOLID%DLOAD_follow = 0
    if( P%PARAM%nlgeom ) P%SOLID%DLOAD_follow = 1

    ! ----- the other counts stay 0: the materials are those of the mesh,
    ! and the other cards are not stored in the arrays that fstr_setup_prepare allocates.
    ! The steps are those of a static or a dynamic analysis. An eigen analysis takes the default step, as without *STEP,
    ! or the last step of the static analysis before it. So does a frequency response analysis take the default step.
    if( is_static .or. ( P%PARAM%solution_type == kstDYNAMIC .and. P%DYN%idx_resp == 1 ) ) &
      counts%steps = fstr_card_total( T, total, 'STEP' )
    counts%time_points = fstr_card_total( T, total, 'TIME POINTS' )
    counts%autoinc_params = fstr_card_total( T, total, 'AUTOINC_PARAM' )
    counts%converg_params = fstr_card_total( T, total, 'CONVERG_PARAM' )
    if( P%PARAM%solution_type == kstDYNAMIC .and. P%DYN%idx_resp == 1 ) &
      counts%initial_conditions = P%STATE%initial_velocities
    counts%contact_params = fstr_card_total( T, total, 'CONTACT_PARAM' )
    counts%interaction_properties = fstr_card_total( T, total, 'SURFACE INTERACTION' )
    P%STATE%n_contact_pair = fstr_card_total( T, total, 'CONTACT PAIR' )
    counts%contact_pairs  = P%STATE%n_contact_pair + fstr_card_total( T, total, 'TIE' )
    call fstr_setup_inp_mpc_method( hecMESH, hecMAT, counts%contact_pairs > 0 )
    if( counts%steps > 0 .and. fstr_card_total( T, total, 'analysis' ) /= counts%steps ) &
      call fstr_setup_util_err_stop( '### Error: *STEP : each step needs one *STATIC, *VISCO or *DYNAMIC' )
    if( P%PARAM%solution_type == kstSTATICEIGEN ) counts%steps = counts%steps - 1  ! without the step of *FREQUENCY
    if( P%PARAM%solution_type /= kstDYNAMIC .and. P%SOLID%VELOCITY_ngrp_tot + P%SOLID%ACCELERATION_ngrp_tot > 0 ) &
      call fstr_setup_util_err_stop( '### Error: *BOUNDARY : TYPE=VELOCITY and TYPE=ACCELERATION need *DYNAMIC' )
    ! A dynamic analysis stops at any temperatures given, with or without a thermal expansion (dynamic_mat_ass_load)
    if( P%PARAM%solution_type == kstDYNAMIC .and. P%SOLID%TEMP_ngrp_tot > 0 ) &
      call fstr_setup_util_err_stop( '### Error: *TEMPERATURE : the temperatures are not supported yet with *DYNAMIC' )
    ! A static analysis without NLGEOM does not iterate, so that a difference between the thermal load and the thermal
    ! strains of the stresses stays in the displacements of more than one step. The load is made at the deformed shape,
    ! without the change of the elastic constants (#1080), and it is not that of the strains in the elements in 2D
    ! (#1046, #982), in some formulations of the hexahedra (#1219) and in the beams with solid elements (#1223).
    ! Remove this check when they are fixed.
    if( is_static .and. .not. P%PARAM%nlgeom .and. counts%steps > 1 .and. P%SOLID%TEMP_ngrp_tot > 0 ) &
      call fstr_setup_util_err_stop( '### Error: *TEMPERATURE : in a static analysis of more than one step without '// &
      'NLGEOM is not supported yet' )
    if( P%PARAM%solution_type == kstHEAT ) call fstr_setup_inp_heat( P, fstr_card_total( T, total, 'STEP' ) )
    if( P%DYN%idx_resp == 2 ) call fstr_setup_inp_freq_response( P )
    call fstr_setup_inp_groups( P, counts%steps )
    call fstr_setup_prepare( P, counts )
    call fstr_setup_inp_formulation( P )
    allocate( P%STATE%contact_iprop(counts%contact_pairs), P%STATE%contact_cparam(counts%contact_pairs) )
    P%STATE%contact_iprop(:) = ' '
    P%STATE%contact_cparam(:) = ' '
    allocate( P%STATE%overclosure(counts%interaction_properties) )
    P%STATE%overclosure(:) = kpoNONE
    allocate( P%STATE%output_interval(max( fstr_card_total( T, total, 'STEP' ), 1 )) )
    allocate( P%STATE%output_points(size(P%STATE%output_interval)) )
    P%STATE%output_interval(:) = 0
    P%STATE%output_points(:) = 0

    ! -----
    rcode = fstr_ctrl_rewind( ctrl )
    P%STATE%step = 0
    P%STATE%cid = 0
    P%STATE%initial_velocities = 0
    P%STATE%ipid = 0
    call fstr_setup_inp_read_cards( ctrl, T, 2, total, P )
    call fstr_setup_inp_contacts( P, fstr_card_total( T, total, 'CONTACT_ALGO' ) > 0 )
    call fstr_setup_inp_orthotropic( P )
    call fstr_setup_inp_materials_end( P )
    call fstr_setup_inp_check_viscoelastic( P )
    call fstr_setup_inp_steps( P )
    call fstr_setup_inp_output_end( P, fstr_card_total( T, total, 'WRITE' ) > 0 )
    call fstr_setup_inp_check_displacements( P )
    ! fstr_setup_prepare takes the finite strains for STATICEIGEN, and fstr_setup_finish does not change the materials of
    ! an inp file
    if( P%PARAM%solution_type == kstSTATICEIGEN .and. .not. P%PARAM%nlgeom ) &
      P%SOLID%materials(:)%nlgeom_flag = INFINITESIMAL

    call fstr_setup_finish( P, counts )
    rcode = fstr_ctrl_close( ctrl )

  end subroutine fstr_setup_inp

  !> Sets the default of an inp file for the equations, the elimination, unless MPCMETHOD of *SOLVER is given. Chained
  !> equations, which the elimination does not satisfy, are solved by the penalty method.
  !> The solver of the contact analysis, which an implicit dynamic analysis also uses without contact, eliminates the
  !> equations with a direct method only with CONTACT_ELIM=1. It is not set with contact, where it also changes how the
  !> Lagrange multipliers of the contact are solved, and the penalty method stays.
  subroutine fstr_setup_inp_mpc_method( hecMESH, hecMAT, has_contact )
    implicit none
    type(hecmwST_local_mesh), intent(in) :: hecMESH
    type(hecmwST_matrix), intent(inout) :: hecMAT
    logical, intent(in) :: has_contact

    integer(kind=kint) :: n_equation

    n_equation = hecMESH%mpc%n_mpc
    call hecmw_allreduce_I1( hecMESH, n_equation, hecmw_sum )
    if( n_equation == 0 .or. hecmw_mat_get_mpc_method(hecMAT) /= 0 ) return
    if( fstr_setup_inp_chained_equations( hecMESH ) ) then
      call hecmw_mat_set_mpc_method( hecMAT, 1 )  ! if not set, the elimination is used with an iterative method
      return
    endif
    if( hecmw_mat_get_contact_elim(hecMAT) == 0 .and. .not. has_contact ) call hecmw_mat_set_contact_elim( hecMAT, 1 )
    if( hecmw_mat_get_contact_elim(hecMAT) == 1 ) call hecmw_mat_set_mpc_method( hecMAT, 3 )
  end subroutine fstr_setup_inp_mpc_method

  !> Whether the first term of an equation is also in another equation. The elimination replaces the first term of each
  !> equation by its other terms only once, and does not satisfy such equations.
  logical function fstr_setup_inp_chained_equations( hecMESH )
    implicit none
    type(hecmwST_local_mesh), intent(in) :: hecMESH

    integer(kind=kint) :: ndof, i, j, k, chained
    integer(kind=kint), allocatable :: is_first(:)

    ndof = hecMESH%n_dof
    allocate( is_first(ndof*hecMESH%n_node), source=0 )
    chained = 0
    do i = 1, hecMESH%mpc%n_mpc
      j = hecMESH%mpc%mpc_index(i-1) + 1
      if( any( hecMESH%mpc%mpc_dof(j:hecMESH%mpc%mpc_index(i)) > ndof ) ) cycle  ! not used, as in hecmw_mpc_mark_slave
      k = ndof*(hecMESH%mpc%mpc_item(j) - 1) + hecMESH%mpc%mpc_dof(j)
      if( is_first(k) == 1 ) chained = 1
      is_first(k) = 1
    enddo
    ! the domain of a node has all the equations of the node
    call hecmw_update_I( hecMESH, is_first, hecMESH%n_node, ndof )
    do i = 1, hecMESH%mpc%n_mpc
      j = hecMESH%mpc%mpc_index(i-1) + 1
      if( any( hecMESH%mpc%mpc_dof(j:hecMESH%mpc%mpc_index(i)) > ndof ) ) cycle
      do j = hecMESH%mpc%mpc_index(i-1) + 2, hecMESH%mpc%mpc_index(i)
        k = ndof*(hecMESH%mpc%mpc_item(j) - 1) + hecMESH%mpc%mpc_dof(j)
        if( is_first(k) == 1 ) chained = 1
      enddo
    enddo
    call hecmw_allreduce_I1( hecMESH, chained, hecmw_max )
    fstr_setup_inp_chained_equations = chained == 1
  end function fstr_setup_inp_chained_equations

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
    call fstr_card_add( T, 'DYNAMIC',  first=fstr_setup_inp_DYNAMIC, second=fstr_setup_inp_DYNAMIC_store, seq='analysis' )
    call fstr_card_add( T, 'VISCO',    first=fstr_setup_inp_VISCO, second=fstr_setup_inp_VISCO_store, seq='analysis' )
    call fstr_card_add( T, 'STEADY STATE DYNAMICS', first=fstr_setup_inp_STEADY_STATE, seq='analysis' )
    call fstr_card_add( T, 'MODAL DAMPING', first=fstr_setup_inp_MODAL_DAMPING )
    call fstr_card_add( T, 'HEAT TRANSFER', first=fstr_setup_inp_HEAT_TRANSFER, seq='analysis' )
    call fstr_card_add( T, 'BOUNDARY', first=fstr_setup_inp_BOUNDARY )
    call fstr_card_add( T, 'CLOAD',    first=fstr_setup_inp_CLOAD )
    call fstr_card_add( T, 'DLOAD',    first=fstr_setup_inp_DLOAD )
    call fstr_card_add( T, 'DSLOAD',   first=fstr_setup_inp_DSLOAD )
    call fstr_card_add( T, 'TEMPERATURE', first=fstr_setup_inp_TEMPERATURE )
    call fstr_card_add( T, 'MODEL CHANGE', first=fstr_setup_inp_MODEL_CHANGE, second=fstr_setup_inp_MODEL_CHANGE_store )
    call fstr_card_add( T, 'CFLUX',    first=fstr_setup_inp_CFLUX )
    call fstr_card_add( T, 'DFLUX',    first=fstr_setup_inp_DFLUX )
    call fstr_card_add( T, 'DSFLUX',   first=fstr_setup_inp_DFLUX )
    call fstr_card_add( T, 'FILM',     first=fstr_setup_inp_FILM )
    call fstr_card_add( T, 'SFILM',    first=fstr_setup_inp_FILM )
    call fstr_card_add( T, 'RADIATE',  first=fstr_setup_inp_RADIATE )
    call fstr_card_add( T, 'SRADIATE', first=fstr_setup_inp_RADIATE )
    call fstr_card_add( T, 'PHYSICAL CONSTANTS', first=fstr_setup_inp_PHYSICAL_CONSTANTS )
    call fstr_card_add( T, 'INITIAL CONDITIONS', first=fstr_setup_inp_INITIAL_CONDITIONS, &
      second=fstr_setup_inp_INITIAL_VELOCITY )
    ! The orientations are read first, since *SOLID SECTION may refer to one given after it
    call fstr_card_add( T, 'ORIENTATION', first=fstr_setup_inp_ORIENTATION )
    call fstr_card_add( T, 'TRANSFORM',   first=fstr_setup_inp_TRANSFORM )

    ! The material constants, stored in the material of the last *MATERIAL. hecmw1 also reads *ELASTIC
    ! and *DENSITY into the materials of the mesh, where a material without *ELASTIC has no elastic constants
    ! (fstr_mesh_has_elastic).
    call fstr_card_add( T, 'MATERIAL',  first=fstr_setup_inp_MATERIAL_first, second=fstr_setup_inp_MATERIAL )
    call fstr_card_add( T, 'ELASTIC',   second=fstr_setup_inp_ELASTIC )
    call fstr_card_add( T, 'DENSITY',   second=fstr_setup_inp_DENSITY )
    call fstr_card_add( T, 'EXPANSION', second=fstr_setup_inp_EXPANSION )
    call fstr_card_add( T, 'DAMPING',   second=fstr_setup_inp_DAMPING )
    call fstr_card_add( T, 'HYPERELASTIC', first=fstr_setup_inp_HYPERELASTIC_first, second=fstr_setup_inp_HYPERELASTIC )
    call fstr_card_add( T, 'PLASTIC',   second=fstr_setup_inp_PLASTIC )
    call fstr_card_add( T, 'CYCLIC HARDENING', second=fstr_setup_inp_CYCLIC_HARDENING )
    call fstr_card_add( T, 'CREEP',     second=fstr_setup_inp_CREEP )
    call fstr_card_add( T, 'VISCOELASTIC', second=fstr_setup_inp_VISCOELASTIC )

    ! The springs and the dashpots. hecmw1 made a material and a section, or a node group for the springs to the
    ! ground, for each card, whose name is of the type of the elements and the number of the card.
    call fstr_card_add( T, 'SPRING',    first=fstr_setup_inp_SPRING, second=fstr_setup_inp_SPRING_store )
    call fstr_card_add( T, 'DASHPOT',   second=fstr_setup_inp_DASHPOT )

    ! The contact. Each data line of *CONTACT PAIR and *TIE is a contact pair that hecmw1 made. The pairs are stored
    ! in the second reading and initialized after it (fstr_setup_inp_contacts), since a pair refers by name to a
    ! *SURFACE INTERACTION that can be read after it, and to *CONTACT_PARAM. *SURFACE BEHAVIOR and *FRICTION are
    ! stored in the interaction property of the *SURFACE INTERACTION whose block they are in.
    call fstr_card_add( T, 'CONTACT PAIR', first=fstr_setup_inp_CONTACT_PAIR, second=fstr_setup_inp_CONTACT_PAIR_store, &
      by_line=.true. )
    call fstr_card_add( T, 'TIE',      first=fstr_setup_inp_TIE, second=fstr_setup_inp_TIE_store, by_line=.true. )
    call fstr_card_add( T, 'SURFACE INTERACTION', second=fstr_setup_inp_SURFACE_INTERACTION )
    call fstr_card_add( T, 'SURFACE BEHAVIOR',    second=fstr_setup_inp_SURFACE_BEHAVIOR )
    call fstr_card_add( T, 'FRICTION',            second=fstr_setup_inp_FRICTION )

    ! FrontISTR's own cards, read as the cnt cards
    call fstr_card_add( T, 'SOLVER',   first=fstr_setup_SOLVER )
    call fstr_card_add( T, 'NONLINEAR_SOLVER', first=fstr_setup_NONLINEAR_SOLVER )
    call fstr_card_add( T, 'AUTOINC_PARAM',    second=fstr_setup_AUTOINC_PARAM )
    call fstr_card_add( T, 'CONVERG_PARAM',    second=fstr_setup_CONVERG_PARAM )
    call fstr_card_add( T, 'SECTION',  second=fstr_setup_inp_SECTION )
    call fstr_card_add( T, 'WRITE',    first=fstr_setup_inp_WRITE, second=fstr_setup_WRITE_store )
    call fstr_card_add( T, 'CONTACT_ALGO',  first=fstr_setup_CONTACTALGO )
    call fstr_card_add( T, 'CONTACT_PARAM', second=fstr_setup_CONTACT_PARAM )

    ! Read by hecmw1, and the orientation of *SOLID SECTION here
    call fstr_card_add( T, 'HEADING' )
    call fstr_card_add( T, 'NODE' )
    call fstr_card_add( T, 'ELEMENT',  first=fstr_setup_inp_ELEMENT )
    call fstr_card_add( T, 'NSET' )
    call fstr_card_add( T, 'ELSET' )
    call fstr_card_add( T, 'SURFACE' )
    call fstr_card_add( T, 'CONDUCTIVITY' )
    call fstr_card_add( T, 'SPECIFIC HEAT' )
    call fstr_card_add( T, 'SOLID SECTION', second=fstr_setup_inp_SOLID_SECTION )
    call fstr_card_add( T, 'SHELL SECTION' )
    call fstr_card_add( T, 'BEAM SECTION' )
    call fstr_card_add( T, 'EQUATION' )
    call fstr_card_add( T, 'AMPLITUDE' )

    ! The controls of the iterations, skipped with a warning. They do not change the results at the end of a step.
    call fstr_card_add( T, 'CONTROLS',       first=fstr_setup_inp_skipped )
    call fstr_card_add( T, 'CONTACT CONTROLS',   first=fstr_setup_inp_skipped )
    call fstr_card_add( T, 'SOLUTION TECHNIQUE', first=fstr_setup_inp_skipped )
    call fstr_card_add( T, 'DIAGNOSTICS',        first=fstr_setup_inp_skipped )

    ! Output requests, skipped with a warning. FrontISTR writes its own result file, at the interval of these cards.
    call fstr_card_add( T, 'TIME POINTS',    second=fstr_setup_inp_TIME_POINTS )
    call fstr_card_add( T, 'NODE PRINT',     first=fstr_setup_inp_output_request, second=fstr_setup_inp_output_interval )
    call fstr_card_add( T, 'EL PRINT',       first=fstr_setup_inp_output_request, second=fstr_setup_inp_output_interval )
    call fstr_card_add( T, 'NODE FILE',      first=fstr_setup_inp_output_request, second=fstr_setup_inp_output_interval )
    call fstr_card_add( T, 'EL FILE',        first=fstr_setup_inp_output_request, second=fstr_setup_inp_output_interval )
    call fstr_card_add( T, 'CONTACT PRINT',  first=fstr_setup_inp_output_request, second=fstr_setup_inp_output_interval )
    call fstr_card_add( T, 'CONTACT FILE',   first=fstr_setup_inp_output_request, second=fstr_setup_inp_output_interval )
    call fstr_card_add( T, 'SECTION PRINT',  first=fstr_setup_inp_output_request, second=fstr_setup_inp_output_interval )
    call fstr_card_add( T, 'OUTPUT',         first=fstr_setup_inp_output_request, second=fstr_setup_inp_output_interval )
    call fstr_card_add( T, 'NODE OUTPUT',    first=fstr_setup_inp_output_request, second=fstr_setup_inp_output_interval )
    call fstr_card_add( T, 'ELEMENT OUTPUT', first=fstr_setup_inp_output_request, second=fstr_setup_inp_output_interval )
    call fstr_card_add( T, 'CONTACT OUTPUT', first=fstr_setup_inp_output_request, second=fstr_setup_inp_output_interval )
    call fstr_card_add( T, 'PREPRINT',           first=fstr_setup_inp_output_request )
    call fstr_card_add( T, 'PRINT',              first=fstr_setup_inp_output_request )
    call fstr_card_add( T, 'FILE FORMAT',        first=fstr_setup_inp_output_request )
    call fstr_card_add( T, 'MONITOR',            first=fstr_setup_inp_output_request )
    call fstr_card_add( T, 'ENERGY PRINT',       first=fstr_setup_inp_output_request )
    call fstr_card_add( T, 'ENERGY FILE',        first=fstr_setup_inp_output_request )
    call fstr_card_add( T, 'ENERGY OUTPUT',      first=fstr_setup_inp_output_request )
    call fstr_card_add( T, 'MODAL PRINT',        first=fstr_setup_inp_output_request )
    call fstr_card_add( T, 'MODAL FILE',         first=fstr_setup_inp_output_request )
    call fstr_card_add( T, 'MODAL OUTPUT',       first=fstr_setup_inp_output_request )
    call fstr_card_add( T, 'RADIATION PRINT',    first=fstr_setup_inp_output_request )
    call fstr_card_add( T, 'RADIATION FILE',     first=fstr_setup_inp_output_request )
    call fstr_card_add( T, 'RADIATION OUTPUT',   first=fstr_setup_inp_output_request )
    call fstr_card_add( T, 'VIEW FACTOR OUTPUT', first=fstr_setup_inp_output_request )
    call fstr_card_add( T, 'SECTION FILE',       first=fstr_setup_inp_output_request )
    call fstr_card_add( T, 'INTEGRATED OUTPUT',  first=fstr_setup_inp_output_request )
    call fstr_card_add( T, 'RESTART',            first=fstr_setup_inp_RESTART )
  end subroutine fstr_setup_inp_cards

  !> Finds a heat analysis, a frequency response analysis and the step of *FREQUENCY after the first one before the cards
  !> are read, since a condition and the cards not supported with them can be given before *HEAT TRANSFER,
  !> *STEADY STATE DYNAMICS and *FREQUENCY
  subroutine fstr_setup_inp_find_analysis( ctrl, T, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_card_table), intent(in) :: T
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode, k, step
    character(len=HECMW_NAME_LEN) :: header_name

    step = 0
    do
      rcode = fstr_ctrl_get_c_h_name_inp( ctrl, header_name, HECMW_NAME_LEN )
      k = fstr_setup_inp_card_find( T, header_name(2:), P%STATE%version )
      if( k > 0 ) then
        select case( T%card(k)%name )
        case( 'HEAT TRANSFER' )
          P%PARAM%solution_type = kstHEAT
        case( 'STEADY STATE DYNAMICS' )
          P%STATE%freq_response = .true.
        case( 'STEP' )
          step = step + 1
        case( 'FREQUENCY' )
          if( step > 1 .and. P%STATE%eigen_step == 0 ) P%STATE%eigen_step = step
        end select
      endif
      if( fstr_ctrl_seek_next_header( ctrl ) == 0 ) exit
    enddo
    if( P%PARAM%solution_type == kstHEAT .or. P%STATE%freq_response ) P%STATE%eigen_step = 0
    rcode = fstr_ctrl_rewind( ctrl )
  end subroutine fstr_setup_inp_find_analysis

  !> Stops at a card that is not for the analysis type of the file: those of the structures in a heat analysis, the
  !> conditions of a heat analysis in the others, and those not supported in a frequency response analysis, where the
  !> loads before the step of *STEADY STATE DYNAMICS are skipped with a warning
  subroutine fstr_setup_inp_check_analysis( ctrl, P, header_name )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P
    character(len=*), intent(in) :: header_name

    if( P%STATE%freq_response ) then
      select case( header_name )
      case( '*STATIC', '*VISCO', '*DYNAMIC', '*HEAT TRANSFER', '*TEMPERATURE', '*TIE', '*CONTACT PAIR', '*SPRING', &
          '*DASHPOT', '*MODEL CHANGE' )
        call fstr_setup_inp_err_stop( ctrl, 'not supported yet in a file with *STEADY STATE DYNAMICS' )
      case( '*BOUNDARY', '*DLOAD', '*DSLOAD' )
        if( P%STATE%step > 1 ) &
          call fstr_setup_inp_err_stop( ctrl, 'not supported yet in the step of *STEADY STATE DYNAMICS. Only *CLOAD is' )
      end select
      if( P%STATE%step < 2 .and. ( header_name == '*CLOAD' .or. header_name == '*DLOAD' .or. header_name == '*DSLOAD' ) ) &
        call fstr_setup_inp_warn( ctrl, P, &
        'the load is skipped. Only *CLOAD in the step of *STEADY STATE DYNAMICS is used in the response' )
    endif
    if( P%STATE%step > 0 .and. P%STATE%step == P%STATE%eigen_step ) then
      select case( header_name )
      case( '*BOUNDARY', '*TEMPERATURE', '*MODEL CHANGE' )
        call fstr_setup_inp_err_stop( ctrl, 'in the step of *FREQUENCY after *STATIC is not supported yet' )
      case( '*CLOAD', '*DLOAD', '*DSLOAD' )
        call fstr_setup_inp_warn( ctrl, P, 'the load is skipped, since the step of *FREQUENCY has no load' )
      end select
    endif
    select case( header_name )
    case( '*STATIC', '*VISCO', '*FREQUENCY', '*DYNAMIC', '*CLOAD', '*DLOAD', '*DSLOAD', '*TEMPERATURE', '*EQUATION', &
        '*TIE', '*CONTACT PAIR', '*SPRING', '*DASHPOT', '*MODEL CHANGE' )
      ! *EQUATION stops until FrontISTR is corrected, not to give a wrong result: an equation of a dof other than 1 has
      ! no effect in its heat analysis, with no message
      if( P%PARAM%solution_type == kstHEAT ) &
        call fstr_setup_inp_err_stop( ctrl, 'not supported yet in a file with *HEAT TRANSFER' )
    case( '*CFLUX', '*DFLUX', '*DSFLUX', '*FILM', '*SFILM', '*RADIATE', '*SRADIATE' )
      if( P%PARAM%solution_type /= kstHEAT ) call fstr_setup_inp_err_stop( ctrl, 'needs *HEAT TRANSFER' )
    end select
  end subroutine fstr_setup_inp_check_analysis

  !> Reads the cards of the inp file in order, and calls the reader of each card in the table T for the reading ipass
  !> (1 or 2), as fstr_setup_read_cards does for a cnt file. The first reading stops at a card not in T, since the cards
  !> of the inp format that are not read yet would change the analysis. A parameter of a card of the analysis data that
  !> its reader does not read is skipped with a warning, and stops on the cards whose parameters give the potential,
  !> the axes, or the kind of the springs and the dashpots, and on those of the heat and the frequency response analysis.
  subroutine fstr_setup_inp_read_cards( ctrl, T, ipass, total, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_card_table), intent(in) :: T
    integer(kind=kint), intent(in) :: ipass
    integer(kind=kint), intent(inout) :: total(:)
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode, k, n, j
    integer(kind=kint) :: pos(size(total))
    character(len=HECMW_NAME_LEN) :: header_name
    character(len=256) :: names(20), param
    logical :: supported

    pos(:) = 0
    do
      rcode = fstr_ctrl_get_c_h_name_inp( ctrl, header_name, HECMW_NAME_LEN )
      k = fstr_setup_inp_card_find( T, header_name(2:), P%STATE%version )
      if( k > 0 ) header_name = '*'//trim(T%card(k)%name)
      if( ipass == 1 ) then
        if( header_name == '*STEP' ) P%STATE%in_step = .true.
        if( header_name == '*END STEP' ) P%STATE%in_step = .false.
        call fstr_setup_inp_check_analysis( ctrl, P, header_name )
        select case( trim(header_name) )
        case( '*STEP', '*END STEP', '*STATIC', '*FREQUENCY', '*DYNAMIC', '*BOUNDARY', '*CLOAD', '*DLOAD', '*DSLOAD', &
            '*TEMPERATURE', '*INITIAL CONDITIONS', '*ELASTIC', '*EXPANSION', '*DAMPING', '*CONTACT PAIR', '*TIE', &
            '*SURFACE INTERACTION', '*SURFACE BEHAVIOR', '*FRICTION', '*HYPERELASTIC', '*PLASTIC', &
            '*CYCLIC HARDENING', '*CREEP', '*VISCO', '*ORIENTATION', '*SPRING', '*DASHPOT', '*HEAT TRANSFER', &
            '*CFLUX', '*DFLUX', '*DSFLUX', '*FILM', '*SFILM', '*RADIATE', '*SRADIATE', '*PHYSICAL CONSTANTS', &
            '*STEADY STATE DYNAMICS', '*MODAL DAMPING', '*MODEL CHANGE', '*TRANSFORM', '*VISCOELASTIC', &
            '*TIME POINTS' )
          call fstr_setup_inp_param_names( ctrl, names, n )
          do j = 1, n
            param = names(j)
            supported = .false.
            select case( trim(header_name) )
            case( '*STEP' )
              supported = param == 'NLGEOM' .or. param == 'INC'
              if( P%PARAM%solution_type == kstHEAT ) then
                supported = supported .or. param == 'AMPLITUDE'
              else if( .not. P%STATE%freq_response ) then
                supported = supported .or. param == 'AUTOINCPARAM' .or. param == 'CONVERGPARAM' .or. param == 'PERTURBATION'
              endif
            case( '*STATIC' )
              supported = param == 'DIRECT'
            case( '*FREQUENCY' )
              supported = param == 'SOLVER' .or. param == 'STORAGE'
            case( '*DYNAMIC' )
              supported = param == 'DIRECT' .or. param == 'EXPLICIT' .or. param == 'ALPHA' .or. param == 'SOLVER'
            case( '*BOUNDARY' )
              supported = param == 'AMPLITUDE' .or. param == 'OP' .or. param == 'FIXED' .or. param == 'TYPE'
              ! the values of USER and SUBMODEL are not in the data lines
              if( param == 'USER' .or. param == 'SUBMODEL' .or. &
                ( .not. supported .and. P%PARAM%solution_type == kstHEAT ) ) &
                call fstr_setup_inp_err_stop( ctrl, trim(param)//' is not supported yet' )
            case( '*CLOAD', '*DLOAD' )
              supported = param == 'AMPLITUDE' .or. param == 'OP'
              if( header_name == '*CLOAD' .and. P%STATE%freq_response .and. P%STATE%step > 1 ) then
                supported = supported .or. param == 'LOAD CASE'
                if( .not. supported ) call fstr_setup_inp_err_stop( ctrl, trim(param)//' is not supported yet' )
              endif
            case( '*DSLOAD' )
              supported = param == 'AMPLITUDE' .or. param == 'OP'
            case( '*TEMPERATURE' )
              supported = param == 'AMPLITUDE' .or. param == 'USER' .or. param == 'SUBMODEL' .or. param == 'FILE' &
                .or. param == 'INPUT' .or. param == 'OP'
            case( '*INITIAL CONDITIONS' )
              supported = param == 'TYPE' .or. param == 'INPUT'
            case( '*ELASTIC' )
              supported = param == 'TYPE' .or. param == 'MODULI'
            case( '*EXPANSION' )
              supported = param == 'TYPE' .or. param == 'ZERO'
            case( '*DAMPING' )
              supported = param == 'ALPHA' .or. param == 'BETA' .or. param == 'STRUCTURAL'
            case( '*CONTACT PAIR' )
              supported = param == 'INTERACTION' .or. param == 'TYPE' .or. param == 'SMALL SLIDING' &
                .or. param == 'CONTACTPARAM'
            case( '*TIE' )
              supported = param == 'NAME' .or. param == 'ADJUST' .or. param == 'POSITION TOLERANCE' &
                .or. param == 'CONTACTPARAM'
            case( '*SURFACE INTERACTION' )
              supported = param == 'NAME'
            case( '*SURFACE BEHAVIOR' )
              supported = param == 'PRESSURE-OVERCLOSURE'
            case( '*HYPERELASTIC' )
              supported = param == 'NEO HOOKE' .or. param == 'MOONEY-RIVLIN' .or. param == 'ARRUDA-BOYCE' &
                .or. param == 'POLYNOMIAL' .or. param == 'REDUCED POLYNOMIAL' .or. param == 'N'
              ! not skipped, since a parameter may give the potential or the way of giving the constants
              if( .not. supported ) call fstr_setup_inp_err_stop( ctrl, trim(param)//' is not supported yet' )
            case( '*PLASTIC' )
              supported = param == 'HARDENING'
            case( '*CREEP' )
              supported = param == 'LAW'
            case( '*VISCO' )
              supported = param == 'DIRECT'
            case( '*ORIENTATION' )
              supported = param == 'NAME' .or. param == 'SYSTEM' .or. param == 'DEFINITION'
              if( .not. supported ) call fstr_setup_inp_err_stop( ctrl, trim(param)//' is not supported yet' )
            case( '*SPRING', '*DASHPOT' )
              supported = param == 'ELSET' .or. param == 'ORIENTATION'
              if( .not. supported ) call fstr_setup_inp_err_stop( ctrl, trim(param)//' is not supported yet' )
            case( '*MODEL CHANGE' )
              supported = param == 'TYPE' .or. param == 'REMOVE' .or. param == 'ADD'
              if( .not. supported ) call fstr_setup_inp_err_stop( ctrl, trim(param)//' is not supported yet' )
            case( '*TRANSFORM' )
              supported = param == 'NSET' .or. param == 'TYPE'
              if( .not. supported ) call fstr_setup_inp_err_stop( ctrl, trim(param)//' is not supported yet' )
            case( '*TIME POINTS' )
              supported = param == 'NAME' .or. param == 'TIME' .or. param == 'GENERATE'
            case( '*VISCOELASTIC' )
              supported = param == 'TIME'
              if( .not. supported ) call fstr_setup_inp_err_stop( ctrl, trim(param)//' is not supported yet' )
            case( '*HEAT TRANSFER' )
              supported = param == 'STEADY STATE' .or. param == 'DIRECT' .or. param == 'DELTMX' .or. param == 'SOLVER'
              if( .not. supported .and. param /= 'TIME RESET' .and. param /= 'STORAGE' ) &
                call fstr_setup_inp_err_stop( ctrl, trim(param)//' is not supported yet' )
            case( '*CFLUX', '*DFLUX', '*DSFLUX', '*FILM', '*SFILM', '*RADIATE', '*SRADIATE' )
              supported = param == 'AMPLITUDE' .or. param == 'OP' .or. &
                ( param == 'FILM AMPLITUDE' .and. index( header_name, 'FILM' ) > 0 ) .or. &
                ( param == 'RADIATION AMPLITUDE' .and. index( header_name, 'RADIATE' ) > 0 )
              if( .not. supported ) call fstr_setup_inp_err_stop( ctrl, trim(param)//' is not supported yet' )
            case( '*STEADY STATE DYNAMICS' )
              supported = param == 'HARMONIC' .or. param == 'INTERVAL' .or. param == 'FREQUENCY SCALE' .or. param == 'SOLVER'
              if( .not. supported ) call fstr_setup_inp_err_stop( ctrl, trim(param)//' is not supported yet' )
            case( '*MODAL DAMPING' )
              supported = param == 'MODAL' .or. param == 'RAYLEIGH'
              if( .not. supported ) call fstr_setup_inp_err_stop( ctrl, trim(param)//' is not supported yet' )
            case( '*PHYSICAL CONSTANTS' )
              supported = param == 'ABSOLUTE ZERO' .or. param == 'STEFAN BOLTZMANN'
              if( .not. supported .and. param /= 'NEWTON GRAVITY' ) &
                call fstr_setup_inp_err_stop( ctrl, trim(param)//' is not supported yet' )
            end select
            ! FrontISTR cannot shift the time of an amplitude, and does not read the conditions of another file. The loads
            ! of USER are not in the data lines
            if( ( param == 'TIME DELAY' .or. param == 'INPUT' .or. param == 'USER' ) .and. ( header_name == '*BOUNDARY' &
              .or. header_name == '*CLOAD' .or. header_name == '*DLOAD' .or. header_name == '*DSLOAD' ) ) &
              call fstr_setup_inp_err_stop( ctrl, trim(param)//' is not supported yet' )
            if( ( header_name == '*DLOAD' .and. ( param == 'LOAD CASE' .or. param == 'SECTOR' ) ) .or. &
              ( header_name == '*CLOAD' .and. ( param == 'SUBMODEL' .or. param == 'SECTOR' ) ) .or. &
              ( header_name == '*DSLOAD' .and. param == 'SUBMODEL' ) .or. &
              ( header_name == '*DYNAMIC' .and. param == 'RELATIVE TO ABSOLUTE' ) ) &
              call fstr_setup_inp_err_stop( ctrl, trim(param)//' is not supported yet' )
            ! the field variables are more columns of the data lines
            if( param == 'DEPENDENCIES' .and. ( header_name == '*EXPANSION' .or. header_name == '*PLASTIC' &
                .or. header_name == '*CYCLIC HARDENING' .or. header_name == '*CREEP' ) ) &
              call fstr_setup_inp_err_stop( ctrl, 'DEPENDENCIES is not supported yet' )
            ! ADJUST moves the slave nodes, and the other kinds of a tie are not of the contact
            if( ( header_name == '*CONTACT PAIR' .and. param == 'ADJUST' ) .or. ( header_name == '*TIE' .and. &
              ( param == 'CYCLIC SYMMETRY' .or. param == 'MULTISTAGE' .or. param == 'FLUID PERIODIC' &
              .or. param == 'FLUID CYCLIC' ) ) ) &
              call fstr_setup_inp_err_stop( ctrl, trim(param)//' is not supported yet' )
            if( .not. supported ) call fstr_setup_inp_warn( ctrl, P, &
              'unsupported parameter '//trim(param)//' is skipped' )
          enddo
        end select
      endif
      if( k > 0 ) then
        call fstr_card_read( ctrl, T, k, ipass, header_name, pos, total, P )
      else if( ipass == 1 ) then
        call fstr_setup_inp_err_stop( ctrl, 'not supported in an inp file yet' )
      endif
      ! the block of a *SURFACE INTERACTION ends at a card of another kind
      select case( trim(header_name) )
      case( '*SURFACE INTERACTION', '*SURFACE BEHAVIOR', '*FRICTION' )
      case default
        P%STATE%ipid = 0
      end select
      if( fstr_ctrl_seek_next_header( ctrl ) == 0 ) exit
    end do
    if( ipass == 1 ) total(:) = pos(:)
  end subroutine fstr_setup_inp_read_cards

  !> Index of the row of the card name for !VERSION version in the table T, or 0 if there is none. As in the inp format,
  !> the spaces between the words and the last S of the name in T can be omitted. A name shorter than that may be of
  !> another card, and is not found.
  integer(kind=kint) function fstr_setup_inp_card_find( T, name, version )
    implicit none
    type(fstr_card_table), intent(in) :: T
    character(len=*), intent(in) :: name
    integer(kind=kint), intent(in) :: version

    integer(kind=kint) :: i

    fstr_setup_inp_card_find = fstr_card_find( T, name, version )
    if( fstr_setup_inp_card_find > 0 .or. name(1:1) == ' ' ) return  ! hecmw1 does not read a name with a space after '*'
    do i = 1, T%n_card
      if( .not. fstr_setup_inp_is_card( name, T%card(i)%name ) ) cycle
      fstr_setup_inp_card_find = fstr_card_find( T, T%card(i)%name, version )
      if( fstr_setup_inp_card_find > 0 ) return
    enddo
  end function fstr_setup_inp_card_find

  !> Whether name is card, or card without some of its spaces or its last S. A space in name that card does not have
  !> makes another name, which hecmw1 would not read.
  logical function fstr_setup_inp_is_card( name, card )
    implicit none
    character(len=*), intent(in) :: name, card

    integer(kind=kint) :: i, j

    fstr_setup_inp_is_card = .false.
    j = 1
    do i = 1, len_trim(name)
      if( j > len_trim(card) ) return
      if( card(j:j) == ' ' .and. name(i:i) /= ' ' ) j = j + 1
      if( name(i:i) /= card(j:j) ) return
      j = j + 1
    enddo
    fstr_setup_inp_is_card = card(j:) == ' ' .or. card(j:) == 'S'
  end function fstr_setup_inp_is_card

  !> Gets the names of the parameters of the card at the current header of ctrl into names(1:n), in upper case and
  !> without the values. A name of the inp format may have spaces, with which fstr_ctrl_get_param_ex does not find it.
  subroutine fstr_setup_inp_param_names( ctrl, names, n )
    implicit none
    integer(kind=kint) :: ctrl
    character(len=*), intent(out) :: names(:)
    integer(kind=kint), intent(out) :: n

    integer(kind=kint) :: rcode, comma, next_comma, i, c
    character(len=256) :: header, param

    n = 0
    rcode = fstr_ctrl_get_line( ctrl, fstr_ctrl_get_c_h_pos(ctrl), header, len(header) )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    comma = index( header, ',' )
    do while( comma > 0 .and. n < size(names) )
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
        call fstr_setup_inp_param_spaces( param )
        n = n + 1
        names(n) = param
      endif
      comma = next_comma
    enddo
  end subroutine fstr_setup_inp_param_names

  !> Adds the spaces that the name of a parameter may lack, as the name of a card may (fstr_setup_inp_is_card)
  subroutine fstr_setup_inp_param_spaces( name )
    implicit none
    character(len=*), intent(inout) :: name

    character(len=19), parameter :: spaced(13) = [ character(len=19) :: 'STEADY STATE', 'MODAL DYNAMIC', 'TIME RESET', &
      'TOTAL TIME AT START', 'FILM AMPLITUDE', 'RADIATION AMPLITUDE', 'ABSOLUTE ZERO', 'STEFAN BOLTZMANN', &
      'NEWTON GRAVITY', 'MASS FLOW', 'FREQUENCY SCALE', 'LOAD CASE', 'TIME POINTS' ]
    integer(kind=kint) :: i

    do i = 1, size(spaced)
      if( fstr_setup_inp_is_card( name, spaced(i) ) ) name = spaced(i)
    enddo
  end subroutine fstr_setup_inp_param_spaces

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

  !> After the first reading of a file of *FREQUENCY alone, warns of the conditions that do not change the eigen analysis,
  !> which has no state of the loads. It is known to be alone only after the conditions are read.
  subroutine fstr_setup_inp_warn_eigen_conditions( P )
    implicit none
    type(fstr_param_pack) :: P

    integer(kind=kint) :: n
    character(len=*), parameter :: reason = ', since the analysis has only the step of *FREQUENCY'

    if( P%MESH%my_rank /= 0 ) return
    if( P%SOLID%CLOAD_ngrp_tot + P%SOLID%DLOAD_ngrp_tot > 0 ) &
      write(*,'(a)') ' Warning: *CLOAD, *DLOAD and *DSLOAD : the loads are not used'//reason
    if( P%SOLID%TEMP_ngrp_tot > 0 ) write(*,'(a)') ' Warning: *TEMPERATURE : the temperatures are not used'//reason
    n = P%SOLID%BOUNDARY_ngrp_tot
    if( n == 0 ) return
    if( any( abs( P%SOLID%BOUNDARY_ngrp_val(1:n) ) > 0.0d0 ) ) &
      write(*,'(a)') ' Warning: *BOUNDARY : the displacements other than 0 are fixed to 0'//reason
  end subroutine fstr_setup_inp_warn_eigen_conditions

  !> Stops at what, which is not supported yet in an analysis of more than one step. See fstr_setup_inp_STEP.
  subroutine fstr_setup_inp_steps_err_stop( ctrl, what )
    implicit none
    integer(kind=kint) :: ctrl
    character(len=*), intent(in) :: what

    call fstr_setup_inp_err_stop( ctrl, what//' with more than one step is not supported yet' )
  end subroutine fstr_setup_inp_steps_err_stop

  !> OP=NEW of a *BOUNDARY, a *CLOAD, a *TEMPERATURE, or a *DLOAD or *DSLOAD in a step is used only on the first card
  !> of header_name in the step, as in the inp format, where header_name is '*DLOAD or *DSLOAD' for the last two. The
  !> card is not the first if the groups grpid(1:n) of the conditions read so far have the step.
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
  !> geometrically nonlinear in all the steps or in none, NLGEOM given first in a later step stops after the cards
  !> are read, unless *HYPERELASTIC of a section makes all the steps so (fstr_setup_inp).
  !> *FREQUENCY in the first step stops with more than one step, since an eigen analysis takes the default step, except
  !> before *STEADY STATE DYNAMICS, whose frequency response analysis takes it too. *FREQUENCY after the static steps
  !> must be in the last step, and PERTURBATION of its *STEP is kept for it. *DYNAMIC stops with more than one step,
  !> since *BOUNDARY is not carried over the steps of a dynamic analysis yet.
  subroutine fstr_setup_inp_STEP( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode, is_nlgeom, nlgeom, is_perturbation

    call fstr_setup_inp_replace( P )  ! at the end of the previous step
    P%STATE%step = P%STATE%slot%first
    if( P%PARAM%solution_type == kstHEAT ) then
      call fstr_setup_inp_STEP_heat( ctrl, P )
      return
    endif
    if( P%STATE%step > 1 ) then
      if( P%STATE%eigen_step > 0 .and. P%STATE%step > P%STATE%eigen_step ) &
        call fstr_setup_inp_err_stop( ctrl, 'a step after the one of *FREQUENCY is not supported yet' )
      if( P%STATE%freq_response .and. P%STATE%step > 2 ) call fstr_setup_inp_err_stop( ctrl, &
        'a third step is not supported yet in a file with *STEADY STATE DYNAMICS' )
      if( P%PARAM%solution_type == kstEIGEN .and. .not. P%STATE%freq_response ) &
        call fstr_setup_inp_steps_err_stop( ctrl, '*FREQUENCY' )
      if( P%PARAM%solution_type == kstDYNAMIC ) call fstr_setup_inp_steps_err_stop( ctrl, '*DYNAMIC' )
    endif

    is_perturbation = 0
    rcode = fstr_ctrl_get_param_ex( ctrl, 'PERTURBATION ', '# ', 0, 'E', is_perturbation )
    if( is_perturbation /= 0 ) P%STATE%perturbation = P%STATE%step
    is_nlgeom = 0
    rcode = fstr_ctrl_get_param_ex( ctrl, 'NLGEOM ', '# ', 0, 'E', is_nlgeom )
    if( is_nlgeom == 0 ) return
    nlgeom = 1
    rcode = fstr_ctrl_get_param_ex( ctrl, 'NLGEOM ', 'YES,NO ', 0, 'P', nlgeom )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    if( nlgeom == 1 .and. P%STATE%step > 1 .and. .not. P%PARAM%nlgeom ) then
      if( P%STATE%nlgeom_later == 0 ) P%STATE%nlgeom_later = fstr_ctrl_get_c_h_line_no( ctrl )
    else if( nlgeom == 1 ) then
      P%PARAM%nlgeom = .true.
    else if( P%PARAM%nlgeom ) then
      call fstr_setup_inp_warn( ctrl, P, 'NLGEOM=NO is not used, since NLGEOM of an earlier step stays' )
    else if( P%STATE%nlgeom_no == 0 ) then
      P%STATE%nlgeom_no = fstr_ctrl_get_c_h_line_no( ctrl )  ! warned if *HYPERELASTIC makes NLGEOM (fstr_setup_inp)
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
    if( P%STATE%step == P%STATE%eigen_step ) return   ! or the last step of the static analysis before it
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
    if( P%STATE%slot%first < P%STATE%step ) call fstr_setup_inp_err_stop( ctrl, 'each step needs one *STATIC or *VISCO' )
    call fstr_setup_inp_unused_perturbation( ctrl, P )

    P%PARAM%solution_type = kstSTATIC
  end subroutine fstr_setup_inp_STATIC

  !> PERTURBATION of the *STEP of the analysis card at the current header of ctrl, other than *FREQUENCY after *STATIC:
  !> skipped with a warning in the first step, which has no state before it, and stops in the later ones
  subroutine fstr_setup_inp_unused_perturbation( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    if( P%STATE%perturbation == 0 .or. P%STATE%perturbation /= P%STATE%step ) return
    if( P%STATE%step > 1 ) call fstr_setup_inp_err_stop( ctrl, &
      'PERTURBATION of *STEP is not supported yet except with *FREQUENCY after *STATIC' )
    call fstr_setup_inp_warn( ctrl, P, 'PERTURBATION of the first *STEP is skipped, since no step is before it' )
  end subroutine fstr_setup_inp_unused_perturbation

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
      P%SOLID%step_ctrl(k)%num_substep = fstr_setup_inp_increments( dt, period )
    else
      P%SOLID%step_ctrl(k)%inc_type = stepAutoInc
      P%SOLID%step_ctrl(k)%mindt = min( dtmin, dt )
      P%SOLID%step_ctrl(k)%maxdt = dtmax
    endif
  end subroutine fstr_setup_inp_STATIC_store

  !-----------------------------------------------------------------------------!
  !> Read in *VISCO                                                             !
  !-----------------------------------------------------------------------------!
  !> A step of a static analysis in which the creep strain of *CREEP increases, as TYPE=VISCO of !STEP of a cnt file.
  !> A load of the step is applied at its start. TYPE=VISCO now increases a new concentrated or distributed load and
  !> the temperatures over the step unless they have an amplitude, and decreases the loads removed by OP=NEW. So
  !> *CLOAD, *DLOAD and *DSLOAD without AMPLITUDE= or with OP=NEW, and *TEMPERATURE, in the step stop, here and in
  !> their readers. The loads of the earlier steps stay in the step, and the prescribed displacements are given at
  !> its start (fstr_setup_inp_VISCO_store).
  !> CETOL, the tolerance of the automatic increments, is skipped with a warning (fstr_setup_inp_read_cards).
  subroutine fstr_setup_inp_VISCO( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: n

    if( P%STATE%step == 0 ) call fstr_setup_inp_err_stop( ctrl, 'outside *STEP is not supported' )
    call fstr_setup_inp_STATIC( ctrl, P )
    P%STATE%visco = P%STATE%step
    n = P%SOLID%CLOAD_ngrp_tot
    if( n > 0 ) then
      if( any( P%SOLID%CLOAD_ngrp_GRPID(1:n) == P%STATE%step .and. P%SOLID%CLOAD_ngrp_amp(1:n) == 0 ) ) &
        call fstr_setup_inp_err_stop( ctrl, '*CLOAD without AMPLITUDE= in the step is not supported yet' )
    endif
    n = P%SOLID%DLOAD_ngrp_tot
    if( n > 0 ) then
      if( any( P%SOLID%DLOAD_ngrp_GRPID(1:n) == P%STATE%step .and. P%SOLID%DLOAD_ngrp_amp(1:n) == 0 ) ) &
        call fstr_setup_inp_err_stop( ctrl, '*DLOAD or *DSLOAD without AMPLITUDE= in the step is not supported yet' )
    endif
    if( P%STATE%cload_new == P%STATE%step ) &
      call fstr_setup_inp_err_stop( ctrl, '*CLOAD with OP=NEW in the step is not supported yet' )
    if( P%STATE%dload_new == P%STATE%step ) &
      call fstr_setup_inp_err_stop( ctrl, '*DLOAD or *DSLOAD with OP=NEW in the step is not supported yet' )
    n = P%SOLID%TEMP_ngrp_tot
    if( n > 0 ) then
      if( any( P%SOLID%TEMP_ngrp_GRPID(1:n) == P%STATE%step ) ) &
        call fstr_setup_inp_err_stop( ctrl, '*TEMPERATURE in the step is not supported yet' )
    endif
  end subroutine fstr_setup_inp_VISCO

  !> Read in *VISCO after fstr_setup_prepare and store its time increments in the step as those of *STATIC
  subroutine fstr_setup_inp_VISCO_store( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    call fstr_setup_inp_STATIC_store( ctrl, P )
    P%SOLID%step_ctrl(P%STATE%step)%solution = stepVisco
    P%SOLID%step_ctrl(P%STATE%step)%amp_default_type = stepAmpStep  ! as TYPE=VISCO of !STEP
  end subroutine fstr_setup_inp_VISCO_store

  !-----------------------------------------------------------------------------!
  !> Read in *FREQUENCY                                                         !
  !-----------------------------------------------------------------------------!
  !> The data line is the number of eigenfrequencies, and the lower and the upper value of a frequency range.
  !> The lowest eigenfrequencies are computed whatever the range is, since the range of the inp format only selects
  !> the ones written out. All of them are written to the result file.
  !> In the last step after the steps of *STATIC and *VISCO, it is the eigen analysis of STATICEIGEN of !SOLUTION, in
  !> which the nodes are fixed as in the last of them (fstr_setup_inp_check_eigen_step).
  subroutine fstr_setup_inp_FREQUENCY( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode, storage
    real(kind=kreal) :: fmin, fmax
    character(len=HECMW_NAME_LEN) :: solver

    if( P%STATE%step > 1 .and. P%STATE%eigen_step == 0 ) call fstr_setup_inp_steps_err_stop( ctrl, '*FREQUENCY' )
    if( P%STATE%slot%first > max( P%STATE%step, 1 ) ) &
      call fstr_setup_inp_err_stop( ctrl, 'only one analysis card is allowed in a step' )
    if( P%STATE%slot%first < P%STATE%step ) &
      call fstr_setup_inp_err_stop( ctrl, 'each step before it needs one *STATIC or *VISCO' )
    if( P%STATE%step <= 1 ) then
      if( P%PARAM%nlgeom ) call fstr_setup_inp_err_stop( ctrl, 'NLGEOM is not supported with *FREQUENCY yet' )
      call fstr_setup_inp_unused_perturbation( ctrl, P )
    endif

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
    if( storage == 1 .and. .not. P%STATE%freq_response ) call fstr_setup_inp_warn( ctrl, P, &
      'STORAGE=YES is skipped. The eigenmodes are written to the result file of FrontISTR' )

    fmin = 0.0d0
    fmax = -1.0d0
    rcode = fstr_ctrl_get_data_ex( ctrl, 1, 'Irr ', P%EIGEN%nget, fmin, fmax )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    if( P%EIGEN%nget < 1 ) call fstr_setup_inp_err_stop( ctrl, 'the number of eigenfrequencies must be positive' )
    if( P%STATE%freq_response ) then
      P%FREQ%f_min = fmin
      if( fmax >= 0.0d0 ) P%FREQ%f_max = fmax
    else if( fmin > 0.0d0 .or. fmax >= 0.0d0 ) then
      call fstr_setup_inp_warn( ctrl, P, 'the frequency range is skipped. All the eigenmodes computed are used' )
    endif

    P%PARAM%solution_type = kstEIGEN
    if( P%STATE%step > 1 ) P%PARAM%solution_type = kstSTATICEIGEN
  end subroutine fstr_setup_inp_FREQUENCY

  !> Chooses the stiffness of *FREQUENCY after *STATIC by NLGEOM and PERTURBATION, after the cards are read. PERTURBATION
  !> takes the displacements and the stresses at the end of *STATIC into the stiffness (fstr_set_eigen_preload), and
  !> without it the stiffness is that of the undeformed shape. Without PERTURBATION after NLGEOM, the programs that read the
  !> inp format differ in it, so it stops. The stiffness of the undeformed shape stops with the contact, whose state
  !> comes from the loads, and with the temperatures, which the elastic constants may depend on.
  subroutine fstr_setup_inp_check_eigen_step( P, n_contact_pair )
    implicit none
    type(fstr_param_pack) :: P
    integer(kind=kint), intent(in) :: n_contact_pair

    integer(kind=kint) :: i, etype
    character(len=HECMW_MSG_LEN) :: msg

    P%EIGEN%with_preload = P%STATE%perturbation == P%STATE%eigen_step
    if( P%PARAM%nlgeom ) then
      if( .not. P%EIGEN%with_preload ) call fstr_setup_util_err_stop( &
        '### Error: *FREQUENCY : without PERTURBATION of its *STEP after *STATIC of NLGEOM is not supported yet. '// &
        'Give PERTURBATION to take the deformation and the stresses of *STATIC into the stiffness, or give '// &
        '*FREQUENCY in an inp file without *STATIC not to take them' )
    else if( P%EIGEN%with_preload ) then
      do i = 1, P%MESH%n_elem_type
        etype = P%MESH%elem_type_item(i)
        if( ( etype > 300 .and. etype < 500 ) .or. etype == 511 ) cycle
        if( hecmw_is_etype_link(etype) .or. hecmw_is_etype_patch(etype) ) cycle  ! made of *EQUATION and the contact
        write( msg, '(a,i0,a)' ) '### Error: *FREQUENCY : PERTURBATION of its *STEP after *STATIC without NLGEOM is '// &
          'not supported yet with the element type ', etype, '. Only the solid elements are supported'
        call fstr_setup_util_err_stop( trim(msg) )
      enddo
      if( P%MESH%my_rank == 0 ) write(*,'(a)') ' Warning: *FREQUENCY : the displacements and the stresses of *STATIC '// &
        'are taken into the stiffness, since its *STEP has PERTURBATION. Remove PERTURBATION not to take them'
    else
      if( n_contact_pair > 0 ) call fstr_setup_util_err_stop( &
        '### Error: *FREQUENCY : *CONTACT PAIR is not supported yet without PERTURBATION of its *STEP after *STATIC' )
      if( P%SOLID%TEMP_ngrp_tot > 0 ) call fstr_setup_util_err_stop( &
        '### Error: *FREQUENCY : *TEMPERATURE is not supported yet without PERTURBATION of its *STEP after *STATIC' )
    endif
  end subroutine fstr_setup_inp_check_eigen_step

  !-----------------------------------------------------------------------------!
  !> Read in *STEADY STATE DYNAMICS                                             !
  !-----------------------------------------------------------------------------!
  !> The frequency response analysis by the superposition of all the modes of *FREQUENCY of the first step, which is
  !> solved in the same run. It stops if a mode is outside the range of *FREQUENCY. The data line is the lower and the
  !> upper bound of the frequency range, and the number of the points and the bias in each interval of the bounds and the
  !> natural frequencies between them (20 and 3 by default).
  subroutine fstr_setup_inp_STEADY_STATE( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode, harmonic, dummy
    real(kind=kreal) :: fscale
    character(len=HECMW_NAME_LEN) :: solver, s
    logical :: given

    if( P%STATE%slot%first > max( P%STATE%step, 1 ) ) &
      call fstr_setup_inp_err_stop( ctrl, 'only one analysis card is allowed in a step' )
    if( P%PARAM%solution_type /= kstEIGEN .or. P%STATE%step /= 2 ) &
      call fstr_setup_inp_err_stop( ctrl, 'is not supported yet except in the second step after *FREQUENCY of the first' )
    harmonic = 1
    rcode = fstr_ctrl_get_param_ex( ctrl, 'HARMONIC ', 'YES,NO ', 0, 'P', harmonic )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    if( harmonic == 2 ) call fstr_setup_inp_err_stop( ctrl, 'HARMONIC=NO is not supported yet' )
    ! the only values of them for which the points are as below
    rcode = fstr_ctrl_get_param_ex( ctrl, 'INTERVAL ', 'EIGENFREQUENCY ', 0, 'P', dummy )
    if( rcode /= 0 ) call fstr_setup_inp_err_stop( ctrl, 'INTERVAL other than EIGENFREQUENCY is not supported yet' )
    call fstr_setup_inp_get_param( ctrl, 'FREQUENCY SCALE', s, given )
    if( given .and. s /= 'LINEAR' ) &
      call fstr_setup_inp_err_stop( ctrl, 'FREQUENCY SCALE other than LINEAR is not supported yet' )
    if( .not. given ) call fstr_setup_inp_warn( ctrl, P, 'FREQUENCY SCALE is not given, so the frequency points are '// &
      'placed on the linear scale. LOGARITHMIC is not supported yet' )
    solver = ' '
    rcode = fstr_ctrl_get_param_ex( ctrl, 'SOLVER ', '# ', 0, 'S', solver )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    if( solver /= ' ' ) call fstr_setup_inp_warn( ctrl, P, 'SOLVER='//trim(solver)// &
      ' is skipped. The linear solver is given by *SOLVER, DIRECTmf by default' )

    if( fstr_ctrl_get_data_line_n( ctrl ) /= 1 ) &
      call fstr_setup_inp_err_stop( ctrl, 'one data line is needed. More than one frequency range is not supported yet' )
    P%DYN%n_step = 20
    P%FREQ%bias = 3.0d0
    fscale = 1.0d0
    rcode = fstr_ctrl_get_data_ex( ctrl, 1, 'RRirr ', P%DYN%t_start, P%DYN%t_end, P%DYN%n_step, P%FREQ%bias, fscale )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    if( P%DYN%t_start < 0.0d0 .or. P%DYN%t_end < P%DYN%t_start .or. P%DYN%t_end <= 0.0d0 ) &
      call fstr_setup_inp_err_stop( ctrl, 'the frequency range must be positive, and its upper bound not less than the lower' )
    if( abs( fscale - 1.0d0 ) > 1.0d-12 ) &
      call fstr_setup_inp_err_stop( ctrl, 'the fifth value of the data line is not supported yet' )
    if( P%DYN%n_step < 2 ) P%DYN%n_step = 20
    if( P%FREQ%bias < 1.0d0 ) P%FREQ%bias = 3.0d0

    P%DYN%idx_eqa = 11
    P%DYN%idx_resp = 2
    P%DYN%nout = 0  ! no time history
    P%DYN%ngrp_monit = 1
    P%DYN%iout_list(1:3) = 1
    P%FREQ%solves_modes = .true.
    P%PARAM%solution_type = kstDYNAMIC
  end subroutine fstr_setup_inp_STEADY_STATE

  !> Read in *MODAL DAMPING. A data line is the first and the last mode (the first one by default) and their damping
  !> ratio, the last one given to a mode being used. That of RAYLEIGH is the first and the last mode, and the factors of
  !> the mass and of the stiffness, used for all the modes. It stops at a range without some of the modes.
  subroutine fstr_setup_inp_MODAL_DAMPING( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode, n, i, is_rayleigh, dummy
    real(kind=kreal) :: modes(2)

    if( P%DYN%idx_resp /= 2 ) call fstr_setup_inp_err_stop( ctrl, 'must be given after *STEADY STATE DYNAMICS' )
    if( P%FREQ%MDAMP_tot > 0 .or. P%DYN%ray_m > 0.0d0 .or. P%DYN%ray_k > 0.0d0 ) &
      call fstr_setup_inp_err_stop( ctrl, 'a second one in a step is not supported yet' )
    rcode = fstr_ctrl_get_param_ex( ctrl, 'MODAL ', 'DIRECT ', 0, 'P', dummy )
    if( rcode /= 0 ) call fstr_setup_inp_err_stop( ctrl, 'MODAL other than DIRECT is not supported yet' )
    is_rayleigh = 0
    rcode = fstr_ctrl_get_param_ex( ctrl, 'RAYLEIGH ', '# ', 0, 'E', is_rayleigh )
    n = fstr_ctrl_get_data_line_n( ctrl )
    if( n == 0 .or. ( n > 1 .and. is_rayleigh /= 0 ) ) call fstr_setup_inp_err_stop( ctrl, 'wrong number of data lines' )
    if( is_rayleigh /= 0 ) then
      modes(:) = 0.0d0
      rcode = fstr_ctrl_get_data_ex( ctrl, 1, 'rrrr ', modes(1), modes(2), P%DYN%ray_m, P%DYN%ray_k )
      if( rcode /= 0 ) call fstr_ctrl_err_stop
      if( maxval( modes ) > 0.0d0 .and. ( modes(1) > 1.0d0 .or. maxval( modes ) < P%EIGEN%nget ) ) &
        call fstr_setup_inp_err_stop( ctrl, 'RAYLEIGH of a part of the modes is not supported yet. '// &
        'The first two values must be blank or the range of all the modes' )
      if( min( P%DYN%ray_m, P%DYN%ray_k ) < 0.0d0 ) call fstr_setup_inp_err_stop( ctrl, 'the factors must not be negative' )
      return
    endif
    P%FREQ%MDAMP_tot = n
    allocate( P%FREQ%MDAMP_start(n), P%FREQ%MDAMP_end(n), P%FREQ%MDAMP_ratio(n) )
    do i = 1, n
      P%FREQ%MDAMP_end(i) = 0
      rcode = fstr_ctrl_get_data_ex( ctrl, i, 'IiR ', P%FREQ%MDAMP_start(i), P%FREQ%MDAMP_end(i), P%FREQ%MDAMP_ratio(i) )
      if( rcode /= 0 ) call fstr_ctrl_err_stop
      if( P%FREQ%MDAMP_end(i) == 0 ) P%FREQ%MDAMP_end(i) = P%FREQ%MDAMP_start(i)
      if( P%FREQ%MDAMP_start(i) < 1 .or. P%FREQ%MDAMP_end(i) < P%FREQ%MDAMP_start(i) .or. P%FREQ%MDAMP_ratio(i) < 0.0d0 ) &
        call fstr_setup_inp_err_stop( ctrl, 'needs 1 <= first mode <= last mode and a damping ratio of 0 or more' )
    enddo
    if( any( P%FREQ%MDAMP_end(1:n) > P%EIGEN%nget ) ) call fstr_setup_inp_warn( ctrl, P, &
      'the mode numbers above the number of the modes of *FREQUENCY are skipped' )
  end subroutine fstr_setup_inp_MODAL_DAMPING

  !> Read in *CLOAD of the step of *STEADY STATE DYNAMICS: the amplitude of the harmonic load, whose real part is given
  !> without LOAD CASE and the imaginary part with LOAD CASE=2, as !FLOAD. The loads of the first step are not used.
  subroutine fstr_setup_inp_CLOAD_freq( ctrl, P, n, grp_names, dofs, vals )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P
    integer(kind=kint), intent(in) :: n
    character(len=HECMW_NAME_LEN), intent(in) :: grp_names(:)
    integer(kind=kint), intent(in) :: dofs(:)
    real(kind=kreal), intent(in) :: vals(:)

    integer(kind=kint) :: load_case
    character(len=HECMW_NAME_LEN) :: s
    logical :: given

    load_case = kFLOADCASE_RE
    call fstr_setup_inp_get_param( ctrl, 'LOAD CASE', s, given )
    if( given .and. s /= '1' .and. s /= '2' ) call fstr_setup_inp_err_stop( ctrl, 'LOAD CASE must be 1 or 2' )
    if( s == '2' ) load_case = kFLOADCASE_IM
    if( any( dofs(:) < 1 .or. dofs(:) > 3 ) ) call fstr_setup_inp_err_stop( ctrl, 'the degree of freedom must be from 1 to 3' )
    call fstr_setup_inp_check_names( ctrl, P, 'node_grp', grp_names )
    call fstr_freq_append_fload( P%MESH, P%FREQ, '*CLOAD', 1, load_case, n, grp_names, dofs, vals )
  end subroutine fstr_setup_inp_CLOAD_freq

  !> Checks a frequency response analysis after all its cards are read, and sets the node whose response is displayed
  !> to a node of the first load
  subroutine fstr_setup_inp_freq_response( P )
    implicit none
    type(fstr_param_pack) :: P

    integer(kind=kint) :: i
    character(len=HECMW_MSG_LEN) :: msg

    do i = 1, P%MESH%n_elem_type
      if( hecmw_is_etype_link( P%MESH%elem_type_item(i) ) ) cycle  ! made of *EQUATION
      select case( P%MESH%elem_type_item(i) )
      case( 341, 342, 351, 352, 361, 362 )
      case default
        write( msg, '(a,i0,a)' ) '### Error: *STEADY STATE DYNAMICS : the element type ', P%MESH%elem_type_item(i), &
          ' is not supported yet'
        call fstr_setup_util_err_stop( trim(msg) )
      end select
    enddo
    if( P%FREQ%FLOAD_ngrp_tot == 0 ) &
      call fstr_setup_util_err_stop( '### Error: *STEADY STATE DYNAMICS : *CLOAD must be given in the step' )
    i = P%FREQ%FLOAD_ngrp_ID(1)
    P%DYN%nout_monit = minval( P%MESH%global_node_id( &
      P%MESH%node_group%grp_item(P%MESH%node_group%grp_index(i-1)+1:P%MESH%node_group%grp_index(i)) ) )
    call hecmw_allreduce_I1( P%MESH, P%DYN%nout_monit, hecmw_min )
  end subroutine fstr_setup_inp_freq_response

  !-----------------------------------------------------------------------------!
  !> Read in *DYNAMIC                                                           !
  !-----------------------------------------------------------------------------!
  !> A time history analysis set as by !DYNAMIC: the implicit integration is the HHT method of ALPHA (-0.05 by
  !> default), which is the Newmark-beta method for ALPHA=0, and EXPLICIT is the explicit integration. The mass is lumped.
  !> The data line is the initial increment, the time period of the step, and the minimum and the maximum increments.
  !> The increments are fixed to the initial one, with or without DIRECT, since FrontISTR changes the increments by
  !> the iterations of the Newton method only, not by the accuracy of the time integration.
  !> EXPLICIT extends a time period that is not a multiple of the increment with a warning (fstr_setup_inp_explicit_period).
  !> *DYNAMIC stops outside *STEP and *END STEP, since the default step would extend the time period to whole
  !> increments even in the implicit integration.
  subroutine fstr_setup_inp_DYNAMIC( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode, is_direct, is_explicit, is_alpha
    real(kind=kreal) :: dt, period, alpha
    character(len=HECMW_NAME_LEN) :: solver
    character(len=HECMW_MSG_LEN) :: msg

    if( .not. P%STATE%in_step ) call fstr_setup_inp_err_stop( ctrl, 'must be given between *STEP and *END STEP' )
    if( P%STATE%step > 1 ) call fstr_setup_inp_steps_err_stop( ctrl, '*DYNAMIC' )
    if( P%STATE%slot%first > 1 ) call fstr_setup_inp_err_stop( ctrl, 'only one analysis card is allowed in a step' )
    call fstr_setup_inp_unused_perturbation( ctrl, P )

    is_direct = 0
    rcode = fstr_ctrl_get_param_ex( ctrl, 'DIRECT ', '# ', 0, 'E', is_direct )
    is_explicit = 0
    rcode = fstr_ctrl_get_param_ex( ctrl, 'EXPLICIT ', '# ', 0, 'E', is_explicit )
    is_alpha = 0
    rcode = fstr_ctrl_get_param_ex( ctrl, 'ALPHA ', '# ', 0, 'E', is_alpha )
    alpha = -0.05d0
    rcode = fstr_ctrl_get_param_ex( ctrl, 'ALPHA ', '# ', 0, 'R', alpha )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    solver = ' '
    rcode = fstr_ctrl_get_param_ex( ctrl, 'SOLVER ', '# ', 0, 'S', solver )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    if( solver /= ' ' ) call fstr_setup_inp_warn( ctrl, P, 'SOLVER='//trim(solver)// &
      ' is skipped. The linear solver is given by *SOLVER, DIRECTmf by default' )
    call fstr_setup_inp_dynamic_time( ctrl, dt, period )
    if( is_direct == 0 ) call fstr_setup_inp_warn( ctrl, P, &
      'the increments are fixed to the initial increment, as with DIRECT' )

    if( is_explicit == 1 ) then
      if( is_alpha == 1 ) call fstr_setup_inp_warn( ctrl, P, 'ALPHA is not used with EXPLICIT' )
      if( fstr_setup_inp_explicit_period( dt, period ) > period ) then
        write( msg, '(a,i0,a)' ) 'the time period is extended to ', fstr_setup_inp_increments( dt, period ), &
          ' increments, since EXPLICIT does not shorten the last increment'
        call fstr_setup_inp_warn( ctrl, P, trim(msg) )
      endif
      P%DYN%idx_eqa = 11
      P%DYN%alpha = 0.0d0
    else
      if( alpha < -1.0d0/3.0d0 .or. alpha > 0.0d0 ) &
        call fstr_setup_inp_err_stop( ctrl, 'ALPHA must be from -1/3 to 0' )
      P%DYN%idx_eqa = 2
      if( alpha >= 0.0d0 ) P%DYN%idx_eqa = 1
      P%DYN%alpha = alpha
      P%DYN%beta  = 0.25d0*(1.0d0-alpha)**2
      P%DYN%gamma = 0.5d0-alpha
    endif
    P%DYN%idx_resp = 1
    P%DYN%t_delta = dt
    P%DYN%n_step = fstr_setup_inp_increments( dt, period )
    P%PARAM%solution_type = kstDYNAMIC
  end subroutine fstr_setup_inp_DYNAMIC

  !> Read in *DYNAMIC after fstr_setup_prepare and store its fixed increments in the step
  subroutine fstr_setup_inp_DYNAMIC_store( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: k
    real(kind=kreal) :: dt, period

    k = P%STATE%step
    call fstr_setup_inp_dynamic_time( ctrl, dt, period )
    if( P%DYN%idx_eqa == 11 ) period = fstr_setup_inp_explicit_period( dt, period )
    P%SOLID%step_ctrl(k)%inc_type = stepFixedInc
    P%SOLID%step_ctrl(k)%initdt = dt
    P%SOLID%step_ctrl(k)%mindt = dt
    P%SOLID%step_ctrl(k)%maxdt = dt
    P%SOLID%step_ctrl(k)%elapsetime = period
    P%SOLID%step_ctrl(k)%num_substep = fstr_setup_inp_increments( dt, period )
  end subroutine fstr_setup_inp_DYNAMIC_store

  !> The initial increment dt and the time period of the data line of *DYNAMIC, 1 if not given
  subroutine fstr_setup_inp_dynamic_time( ctrl, dt, period )
    implicit none
    integer(kind=kint) :: ctrl
    real(kind=kreal), intent(out) :: dt, period

    integer(kind=kint) :: rcode
    real(kind=kreal) :: dtmin, dtmax

    dt = 1.0d0
    period = 1.0d0
    if( fstr_ctrl_get_data_line_n( ctrl ) > 0 ) then
      rcode = fstr_ctrl_get_data_ex( ctrl, 1, 'rrrr ', dt, period, dtmin, dtmax )
      if( rcode /= 0 ) call fstr_ctrl_err_stop
    endif
    if( dt <= 0.0d0 .or. period <= 0.0d0 ) &
      call fstr_setup_inp_err_stop( ctrl, 'the time increment and the time period must be positive' )
  end subroutine fstr_setup_inp_dynamic_time

  !> The number of the fixed increments dt over the time period, the last of which may be shorter
  integer(kind=kint) function fstr_setup_inp_increments( dt, period )
    implicit none
    real(kind=kreal), intent(in) :: dt, period

    fstr_setup_inp_increments = max( int( (period + 0.999999999d0*dt)/dt ), 1 )
  end function fstr_setup_inp_increments

  !> The time period of a step of EXPLICIT: a period that is not a multiple of dt is extended to the whole increments,
  !> since the explicit integration keeps dt to the end of the step, and does not shorten the last increment.
  real(kind=kreal) function fstr_setup_inp_explicit_period( dt, period )
    implicit none
    real(kind=kreal), intent(in) :: dt, period

    integer(kind=kint) :: n

    n = fstr_setup_inp_increments( dt, period )
    fstr_setup_inp_explicit_period = period
    if( abs( dble(n)*dt - period ) > 1.0d-6*dt ) fstr_setup_inp_explicit_period = dble(n)*dt
  end function fstr_setup_inp_explicit_period

  !-----------------------------------------------------------------------------!
  !> Read in *HEAT TRANSFER                                                     !
  !-----------------------------------------------------------------------------!
  !> A step of a heat analysis, stored as a data line of !HEAT. STEADY STATE is the steady one. The data line of a
  !> transient step is the initial increment, the time period of the step, and the minimum and the maximum increments:
  !> DIRECT fixes the increment to the initial one, and the increments are automatic without it, with DELTMX, the largest
  !> change of the temperature in an increment. A maximum increment shorter than the period stops, since FrontISTR has
  !> none. The time integration is the backward Euler method of the inp format, not the default of !HEAT.
  !> FrontISTR applies the conditions from the start of the step. In a transient step this is the default of the inp format,
  !> and a steady step has the same result.
  subroutine fstr_setup_inp_HEAT_TRANSFER( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode, k
    real(kind=kreal) :: dt, period, dtmin, dtmax, deltmx
    character(len=HECMW_NAME_LEN) :: s
    logical :: is_steady, is_direct, has_deltmx, given

    if( P%STATE%step == 0 ) call fstr_setup_inp_err_stop( ctrl, 'outside *STEP is not supported' )
    if( P%STATE%slot%first > P%STATE%step ) &
      call fstr_setup_inp_err_stop( ctrl, 'only one analysis card is allowed in a step' )
    if( P%STATE%slot%first < P%STATE%step ) call fstr_setup_inp_err_stop( ctrl, 'each step needs one *HEAT TRANSFER' )
    call fstr_setup_inp_get_param( ctrl, 'SOLVER', s, given )
    if( s == 'MATRIXSTORAGE' ) call fstr_setup_inp_err_stop( ctrl, 'SOLVER=MATRIXSTORAGE is not supported yet' )
    if( given ) call fstr_setup_inp_warn( ctrl, P, 'SOLVER='//trim(s)// &
      ' is skipped. The linear solver is given by *SOLVER, DIRECTmf by default' )
    call fstr_setup_inp_get_param( ctrl, 'STEADY STATE', s, is_steady )
    call fstr_setup_inp_get_param( ctrl, 'DIRECT', s, is_direct )
    call fstr_setup_inp_get_param( ctrl, 'DELTMX', s, has_deltmx )

    dt = 1.0d0
    period = 1.0d0
    dtmin = 0.0d0
    dtmax = 1.0d+30
    if( fstr_ctrl_get_data_line_n( ctrl ) > 0 ) then
      rcode = fstr_ctrl_get_data_ex( ctrl, 1, 'rrrr ', dt, period, dtmin, dtmax )
      if( rcode /= 0 ) call fstr_ctrl_err_stop
    endif
    if( dt <= 0.0d0 .or. period <= 0.0d0 ) &
      call fstr_setup_inp_err_stop( ctrl, 'the time increment and the time period must be positive' )
    deltmx = 0.0d0
    if( is_steady ) then
      if( P%STATE%heat_amplitude ) &
        call fstr_setup_inp_err_stop( ctrl, 'AMPLITUDE= of a condition with STEADY STATE is not supported yet' )
      dt = 0.0d0     ! makes the step steady. The period is of the start time of the next step
      dtmin = 0.0d0
    else
      if( P%STATE%step_ramp ) call fstr_setup_inp_err_stop( ctrl, &
        'AMPLITUDE=RAMP of *STEP is not supported yet. Give the change of a condition by *AMPLITUDE' )
      if( is_direct ) then
        dtmin = 0.0d0  ! fixes the increment
      else
        if( dtmax > 0.0d0 .and. dtmax < period ) call fstr_setup_inp_err_stop( ctrl, &
          'a maximum time increment shorter than the time period is not supported yet. Use DELTMX or DIRECT' )
        if( dtmin <= 0.0d0 ) dtmin = 1.0d-5*period
        dtmin = min( dtmin, dt )
        deltmx = 1.0d+30
        if( has_deltmx ) then
          rcode = fstr_ctrl_get_param_ex( ctrl, 'DELTMX ', '# ', 0, 'R', deltmx )
          if( rcode /= 0 ) call fstr_ctrl_err_stop
          if( deltmx <= 0.0d0 ) call fstr_setup_inp_err_stop( ctrl, 'DELTMX must be positive' )
        else
          call fstr_setup_inp_warn( ctrl, P, 'the change of the temperature does not limit the increment without DELTMX' )
        endif
      endif
    endif

    k = P%HEAT%STEPtot
    P%HEAT%STEPtot = k + 1
    call hecmw_expand_real_array( P%HEAT%STEP_DLTIME, k, k+1 )
    call hecmw_expand_real_array( P%HEAT%STEP_EETIME, k, k+1 )
    call hecmw_expand_real_array( P%HEAT%STEP_DELMIN, k, k+1 )
    call hecmw_expand_real_array( P%HEAT%STEP_DELMAX, k, k+1 )
    call hecmw_expand_integer_array( P%HEAT%itmax, k, k+1 )
    call hecmw_expand_real_array( P%HEAT%eps, k, k+1 )
    P%HEAT%STEP_DLTIME(k+1) = dt
    P%HEAT%STEP_EETIME(k+1) = period
    P%HEAT%STEP_DELMIN(k+1) = dtmin
    P%HEAT%STEP_DELMAX(k+1) = deltmx
    P%HEAT%itmax(k+1) = 100     ! above the default 20 of !HEAT, which a radiation may exceed, since no card changes it
    P%HEAT%eps(k+1) = 1.0d-6
    P%HEAT%beta = 1.0d0
  end subroutine fstr_setup_inp_HEAT_TRANSFER

  !> The part of *STEP of a heat analysis. The conditions are active in all the steps, as in a cnt file, so AMPLITUDE= of
  !> a condition stops with more than one step, as in the other analyses (fstr_setup_inp_STEP).
  subroutine fstr_setup_inp_STEP_heat( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    character(len=HECMW_NAME_LEN) :: s
    logical :: given

    if( P%STATE%step > 1 .and. P%STATE%heat_amplitude ) &
      call fstr_setup_inp_steps_err_stop( ctrl, 'AMPLITUDE= of a condition' )
    call fstr_setup_inp_get_param( ctrl, 'AMPLITUDE', s, given )
    P%STATE%step_ramp = s == 'RAMP'
    call fstr_setup_inp_get_param( ctrl, 'INC', s, given )
    if( given ) call fstr_setup_inp_warn( ctrl, P, 'INC is skipped. The number of the increments is not limited' )
  end subroutine fstr_setup_inp_STEP_heat

  !> Gets the amplitude amp of the parameter name of a condition of the heat analysis, blank if not given. A condition of
  !> the second or a later step stops, since FrontISTR makes the conditions active in all the steps, and so does an
  !> amplitude with STEADY STATE, since FrontISTR takes its value at the time 0, not at the end of the step.
  subroutine fstr_setup_inp_heat_amplitude( ctrl, P, name, amp )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P
    character(len=*), intent(in) :: name
    character(len=HECMW_NAME_LEN), intent(out) :: amp

    logical :: given

    if( P%STATE%step > 1 ) call fstr_setup_inp_err_stop( ctrl, 'in the second or a later step of *HEAT TRANSFER is '// &
      'not supported yet. Give all the conditions in the first step, where they are active in all the steps' )
    call fstr_setup_inp_get_param( ctrl, name, amp, given )
    if( .not. given ) return
    P%STATE%heat_amplitude = .true.
    if( P%HEAT%STEPtot == 0 ) return
    if( P%HEAT%STEP_DLTIME(1) <= 0.0d0 ) &
      call fstr_setup_inp_err_stop( ctrl, trim(name)//'= with STEADY STATE is not supported yet' )
  end subroutine fstr_setup_inp_heat_amplitude

  !> OP=NEW of a condition of the heat analysis in the step is used only on the first card of header_name, the cards of
  !> the same kind, as fstr_setup_inp_first_op. has_data is whether the card gives the condition.
  subroutine fstr_setup_inp_heat_op( ctrl, P, kind, header_name, has_data )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P
    integer(kind=kint), intent(in) :: kind
    character(len=*), intent(in) :: header_name
    logical, intent(in) :: has_data

    integer(kind=kint) :: rcode, op

    op = 1
    rcode = fstr_ctrl_get_param_ex( ctrl, 'OP ', 'MOD,NEW ', 0, 'P', op )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    if( op == 2 .and. P%STATE%step > 0 .and. P%STATE%heat_given(kind) ) call fstr_setup_inp_warn( ctrl, P, &
      'OP=NEW is not used, since OP of the first '//header_name//' of a step is used' )
    if( has_data ) P%STATE%heat_given(kind) = .true.
  end subroutine fstr_setup_inp_heat_op

  !> Stops at one of the names of the condition at the current header of ctrl that is not a group of grp_type of the mesh,
  !> nor the number of a node or an element, since the routines appending the conditions skip it
  subroutine fstr_setup_inp_check_names( ctrl, P, grp_type, names )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P
    character(len=*), intent(in) :: grp_type
    character(len=HECMW_NAME_LEN), intent(in) :: names(:)

    integer(kind=kint) :: i, no, found
    logical :: is_number

    do i = 1, size(names)
      is_number = .false.
      if( grp_type /= 'surf_grp' ) is_number = hecmw_str2index( names(i), no )
      if( .not. is_number ) then
        found = get_grp_id( P%MESH, grp_type, names(i) )
      else if( grp_type == 'node_grp' ) then
        found = count( P%MESH%global_node_ID(1:P%MESH%n_node) == no )
      else
        found = count( P%MESH%global_elem_ID(1:P%MESH%n_elem) == no )
      endif
      if( is_number ) call hecmw_allreduce_I1( P%MESH, found, hecmw_max )
      if( found == 0 ) call fstr_setup_inp_err_stop( ctrl, trim(names(i))//' is not in the mesh' )
    enddo
  end subroutine fstr_setup_inp_check_names

  !> Read in *BOUNDARY of a heat analysis. The dof 11 and 0 are the temperature, stored as !FIXTEMP, and those of the
  !> displacements and the rotations are skipped with a warning.
  subroutine fstr_setup_inp_BOUNDARY_heat( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode, n, op
    character(len=HECMW_NAME_LEN) :: amp, data_fmt, s
    character(len=HECMW_NAME_LEN), allocatable :: grp_names(:)
    integer(kind=kint), allocatable :: dof_ids(:), dof_ide(:)
    real(kind=kreal), allocatable :: vals(:)
    logical, allocatable :: is_temp(:)
    logical :: given

    call fstr_setup_inp_heat_amplitude( ctrl, P, 'AMPLITUDE', amp )
    op = 1
    rcode = fstr_ctrl_get_param_ex( ctrl, 'OP ', 'MOD,NEW ', 0, 'P', op )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    if( op == 2 .and. P%STATE%step > 0 .and. P%STATE%model_temperature ) call fstr_setup_inp_err_stop( ctrl, &
      'OP=NEW with the temperatures given before *STEP is not supported yet' )
    call fstr_setup_inp_get_param( ctrl, 'FIXED', s, given )
    if( given ) call fstr_setup_inp_err_stop( ctrl, 'FIXED is not supported yet with *HEAT TRANSFER' )
    call fstr_setup_inp_get_param( ctrl, 'TYPE', s, given )
    if( given .and. s /= 'DISPLACEMENT' ) call fstr_setup_inp_err_stop( ctrl, 'TYPE='//trim(s)//' is not supported yet' )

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
    is_temp = dof_ids == dof_ide .and. ( dof_ids == 0 .or. dof_ids == 11 )
    if( any( .not. is_temp .and. ( dof_ids < 1 .or. dof_ide > 11 ) ) ) &
      call fstr_setup_inp_err_stop( ctrl, 'the dof must be from 1 to 11' )
    if( any( .not. is_temp .and. dof_ide == 11 ) ) &
      call fstr_setup_inp_err_stop( ctrl, 'a range of the dof 11 and the other dof is not supported yet' )
    if( .not. all( is_temp ) ) call fstr_setup_inp_warn( ctrl, P, &
      'the dof other than the temperature are skipped with *HEAT TRANSFER' )

    call fstr_setup_inp_heat_op( ctrl, P, 1, '*BOUNDARY', any( is_temp ) )
    if( P%STATE%step == 0 .and. any( is_temp ) ) P%STATE%model_temperature = .true.
    call fstr_setup_inp_check_names( ctrl, P, 'node_grp', pack( grp_names, is_temp ) )
    call fstr_heat_append_fixtemp( P%MESH, P%PARAM, P%HEAT, '*BOUNDARY', amp, count(is_temp), &
      pack( grp_names, is_temp ), pack( vals, is_temp ) )
  end subroutine fstr_setup_inp_BOUNDARY_heat

  !-----------------------------------------------------------------------------!
  !> Read in *CFLUX                                                             !
  !-----------------------------------------------------------------------------!
  !> A data line is a node or a node set, the dof 11 or 0 and the heat flux into the body, stored as !CFLUX. The fluxes
  !> at the same node are summed.
  subroutine fstr_setup_inp_CFLUX( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode, n
    character(len=HECMW_NAME_LEN) :: amp, data_fmt
    character(len=HECMW_NAME_LEN), allocatable :: grp_names(:)
    integer(kind=kint), allocatable :: dofs(:)
    real(kind=kreal), allocatable :: vals(:)

    call fstr_setup_inp_heat_amplitude( ctrl, P, 'AMPLITUDE', amp )
    n = fstr_ctrl_get_data_line_n( ctrl )
    call fstr_setup_inp_heat_op( ctrl, P, 2, '*CFLUX', n > 0 )
    if( n == 0 ) return
    allocate( grp_names(n), dofs(n), vals(n) )
    write( data_fmt, '(a,i0,a)' ) 'S', HECMW_NAME_LEN, 'IR '
    rcode = fstr_ctrl_get_data_array_ex( ctrl, data_fmt, grp_names, dofs, vals )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    if( any( dofs /= 0 .and. dofs /= 11 ) ) call fstr_setup_inp_err_stop( ctrl, 'the dof must be 11' )
    call fstr_setup_inp_check_names( ctrl, P, 'node_grp', grp_names )
    call fstr_heat_append_cflux( P%MESH, P%HEAT, '*CFLUX', amp, n, grp_names, vals )
  end subroutine fstr_setup_inp_CFLUX

  !> Reads the data lines of a condition of the heat analysis on the faces: an element, an element set or a surface, the
  !> label and size(vals,1) values. The label is letter and the number of the face, NEG or POS of a shell, or nothing for
  !> a surface, and BF is the heat generated in the element. faces is the number of the face, 0 for BF, kfaceNEG or
  !> kfacePOS.
  subroutine fstr_setup_inp_heat_faces( ctrl, P, letter, grp_names, faces, is_surface, vals )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P
    character(len=1), intent(in) :: letter
    character(len=HECMW_NAME_LEN), allocatable, intent(out) :: grp_names(:)
    integer(kind=kint), allocatable, intent(out) :: faces(:)
    logical, allocatable, intent(out) :: is_surface(:)
    real(kind=kreal), intent(inout), allocatable :: vals(:,:)

    integer(kind=kint) :: rcode, n, i
    character(len=HECMW_NAME_LEN) :: data_fmt, label

    n = fstr_ctrl_get_data_line_n( ctrl )
    allocate( grp_names(n), faces(n), is_surface(n) )
    write( data_fmt, '(a,i0,a,i0,a)' ) 'S', HECMW_NAME_LEN, 'S', HECMW_NAME_LEN, ' '
    do i = 1, n
      rcode = fstr_ctrl_get_data_ex( ctrl, i, data_fmt, grp_names(i), label )
      if( rcode /= 0 ) call fstr_ctrl_err_stop
      is_surface(i) = label == letter
      faces(i) = -1
      if( label == 'BF' .and. letter == 'S' ) faces(i) = 0
      if( label == letter//'NEG' ) faces(i) = kfaceNEG
      if( label == letter//'POS' ) faces(i) = kfacePOS
      if( label(1:1) == letter .and. label(3:) == ' ' ) then
        if( index( '123456', label(2:2) ) > 0 ) faces(i) = iachar( label(2:2) ) - iachar( '0' )
      endif
      if( .not. is_surface(i) .and. faces(i) < 0 ) &
        call fstr_setup_inp_err_stop( ctrl, 'the label '//trim(label)//' is not supported yet' )
      if( size(vals,1) == 1 ) then
        rcode = fstr_ctrl_get_data_ex( ctrl, i, trim(data_fmt)//'R ', grp_names(i), label, vals(1,i) )
      else
        rcode = fstr_ctrl_get_data_ex( ctrl, i, trim(data_fmt)//'RR ', grp_names(i), label, vals(1,i), vals(2,i) )
      endif
      if( rcode /= 0 ) call fstr_ctrl_err_stop
    enddo
    call fstr_setup_inp_check_names( ctrl, P, 'elem_grp', pack( grp_names, .not. is_surface ) )
    call fstr_setup_inp_check_names( ctrl, P, 'surf_grp', pack( grp_names, is_surface ) )
  end subroutine fstr_setup_inp_heat_faces

  !-----------------------------------------------------------------------------!
  !> Read in *DFLUX and *DSFLUX                                                 !
  !-----------------------------------------------------------------------------!
  !> The value is the heat flux into the body or, for BF, the heat generated in a unit volume, stored as !DFLUX and
  !> !SFLUX. The fluxes on the same face are summed.
  subroutine fstr_setup_inp_DFLUX( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    character(len=HECMW_NAME_LEN) :: amp
    character(len=HECMW_NAME_LEN), allocatable :: names(:)
    integer(kind=kint), allocatable :: faces(:)
    logical, allocatable :: s(:)
    real(kind=kreal), allocatable :: vals(:,:)

    call fstr_setup_inp_heat_amplitude( ctrl, P, 'AMPLITUDE', amp )
    allocate( vals(1,fstr_ctrl_get_data_line_n( ctrl )) )
    call fstr_setup_inp_heat_op( ctrl, P, 3, '*DFLUX or *DSFLUX', size(vals) > 0 )
    call fstr_setup_inp_heat_faces( ctrl, P, 'S', names, faces, s, vals )
    call fstr_heat_append_dflux( P%MESH, P%HEAT, '*DFLUX', amp, count(.not. s), pack( names, .not. s ), &
      pack( faces, .not. s ), pack( vals(1,:), .not. s ) )
    call fstr_heat_append_sflux( P%MESH, P%HEAT, '*DFLUX', amp, count(s), pack( names, s ), pack( vals(1,:), s ) )
  end subroutine fstr_setup_inp_DFLUX

  !-----------------------------------------------------------------------------!
  !> Read in *FILM and *SFILM                                                   !
  !-----------------------------------------------------------------------------!
  !> The values are the sink temperature and the film coefficient, stored as !FILM and !SFILM, which take them in the
  !> reverse order. AMPLITUDE is of the sink temperature and FILM AMPLITUDE of the film coefficient.
  subroutine fstr_setup_inp_FILM( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    character(len=HECMW_NAME_LEN) :: amp_sink, amp_coef
    character(len=HECMW_NAME_LEN), allocatable :: names(:)
    integer(kind=kint), allocatable :: faces(:)
    logical, allocatable :: s(:)
    real(kind=kreal), allocatable :: vals(:,:)

    call fstr_setup_inp_heat_amplitude( ctrl, P, 'AMPLITUDE', amp_sink )
    call fstr_setup_inp_heat_amplitude( ctrl, P, 'FILM AMPLITUDE', amp_coef )
    allocate( vals(2,fstr_ctrl_get_data_line_n( ctrl )) )
    call fstr_setup_inp_heat_op( ctrl, P, 4, '*FILM or *SFILM', size(vals) > 0 )
    call fstr_setup_inp_heat_faces( ctrl, P, 'F', names, faces, s, vals )
    call fstr_heat_append_film( P%MESH, P%HEAT, '*FILM', amp_coef, amp_sink, count(.not. s), &
      pack( names, .not. s ), pack( faces, .not. s ), pack( vals(2,:), .not. s ), pack( vals(1,:), .not. s ) )
    call fstr_heat_append_sfilm( P%MESH, P%HEAT, '*FILM', amp_coef, amp_sink, count(s), &
      pack( names, s ), pack( vals(2,:), s ), pack( vals(1,:), s ) )
  end subroutine fstr_setup_inp_FILM

  !-----------------------------------------------------------------------------!
  !> Read in *RADIATE and *SRADIATE                                             !
  !-----------------------------------------------------------------------------!
  !> The values are the sink temperature and the emissivity, stored as !RADIATE and !SRADIATE, whose coefficient is the
  !> emissivity multiplied by STEFAN BOLTZMANN of *PHYSICAL CONSTANTS. AMPLITUDE is of the sink temperature and
  !> RADIATION AMPLITUDE of the emissivity.
  subroutine fstr_setup_inp_RADIATE( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: i
    character(len=HECMW_NAME_LEN) :: amp_sink, amp_coef
    character(len=HECMW_NAME_LEN), allocatable :: names(:)
    integer(kind=kint), allocatable :: faces(:)
    logical, allocatable :: s(:)
    real(kind=kreal), allocatable :: vals(:,:)

    if( .not. P%STATE%absolute_zero ) call fstr_setup_inp_err_stop( ctrl, 'needs ABSOLUTE ZERO of *PHYSICAL CONSTANTS '// &
      'before it. It is 0 for the absolute temperature, and -273.15 for the temperature in Celsius' )
    if( P%STATE%stefan_boltzmann <= 0.0d0 ) &
      call fstr_setup_inp_err_stop( ctrl, 'needs STEFAN BOLTZMANN of *PHYSICAL CONSTANTS before it' )
    call fstr_setup_inp_heat_amplitude( ctrl, P, 'AMPLITUDE', amp_sink )
    call fstr_setup_inp_heat_amplitude( ctrl, P, 'RADIATION AMPLITUDE', amp_coef )
    do i = 1, P%MESH%amp%n_amp
      if( hecmw_streqr( P%MESH%amp%amp_name(i), amp_coef ) .and. &
          P%MESH%amp%amp_type_value(i) == HECMW_AMP_TYPEVAL_ABSOLUTE ) &
        call fstr_setup_inp_err_stop( ctrl, 'RADIATION AMPLITUDE of VALUE=ABSOLUTE is not supported yet' )
    enddo
    allocate( vals(2,fstr_ctrl_get_data_line_n( ctrl )) )
    call fstr_setup_inp_heat_op( ctrl, P, 5, '*RADIATE or *SRADIATE', size(vals) > 0 )
    call fstr_setup_inp_heat_faces( ctrl, P, 'R', names, faces, s, vals )
    vals(2,:) = vals(2,:)*P%STATE%stefan_boltzmann
    call fstr_heat_append_radiate( P%MESH, P%HEAT, '*RADIATE', amp_coef, amp_sink, count(.not. s), &
      pack( names, .not. s ), pack( faces, .not. s ), pack( vals(2,:), .not. s ), pack( vals(1,:), .not. s ) )
    call fstr_heat_append_sradiate( P%MESH, P%HEAT, '*RADIATE', amp_coef, amp_sink, count(s), &
      pack( names, s ), pack( vals(2,:), s ), pack( vals(1,:), s ) )
  end subroutine fstr_setup_inp_RADIATE

  !-----------------------------------------------------------------------------!
  !> Read in *PHYSICAL CONSTANTS                                                !
  !-----------------------------------------------------------------------------!
  !> ABSOLUTE ZERO and STEFAN BOLTZMANN are of the radiation, *RADIATE and *SRADIATE, which need both
  subroutine fstr_setup_inp_PHYSICAL_CONSTANTS( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    character(len=HECMW_NAME_LEN) :: s
    logical :: given

    call fstr_setup_inp_get_param( ctrl, 'ABSOLUTE ZERO', s, given )
    if( given ) P%STATE%absolute_zero = .true.
    P%MESH%zero_temp = fstr_setup_inp_real_param( ctrl, 'ABSOLUTE ZERO', P%MESH%zero_temp )
    P%STATE%stefan_boltzmann = fstr_setup_inp_real_param( ctrl, 'STEFAN BOLTZMANN', P%STATE%stefan_boltzmann )
  end subroutine fstr_setup_inp_PHYSICAL_CONSTANTS

  !> The real value of the parameter name of the card at the current header of ctrl, or default without it. The name can
  !> have more than one word, unlike that of fstr_ctrl_get_param_ex.
  real(kind=kreal) function fstr_setup_inp_real_param( ctrl, name, default )
    implicit none
    integer(kind=kint) :: ctrl
    character(len=*), intent(in) :: name
    real(kind=kreal), intent(in) :: default

    integer(kind=kint) :: ierr
    character(len=HECMW_NAME_LEN) :: value
    logical :: given

    fstr_setup_inp_real_param = default
    call fstr_setup_inp_get_param( ctrl, name, value, given )
    if( .not. given ) return
    read( value, *, iostat=ierr ) fstr_setup_inp_real_param
    if( ierr /= 0 ) call fstr_setup_inp_err_stop( ctrl, trim(name)//'='//trim(value)//' is not a number' )
  end function fstr_setup_inp_real_param

  !> Read in *ELEMENT, to stop at the elements that hecmw1 takes and the analysis cannot solve. The axisymmetric elements
  !> stop in a heat analysis until FrontISTR is corrected, not to give a wrong result, since it solves the heat conduction
  !> in them as in the plane elements. The elements of the heat conduction stop in the other analyses, which would solve
  !> them as the elements of the stresses of the same shape. A truss has no element of FrontISTR to be solved as yet. The
  !> type of its element, 111, stops in the checks of a heat and a frequency response analysis.
  subroutine fstr_setup_inp_ELEMENT( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    character(len=HECMW_NAME_LEN) :: s
    logical :: given

    call fstr_setup_inp_get_param( ctrl, 'TYPE', s, given )
    if( P%PARAM%solution_type == kstHEAT ) then
      if( s(1:3) == 'CAX' .or. s(1:4) == 'DCAX' ) &
        call fstr_setup_inp_err_stop( ctrl, 'TYPE='//trim(s)//' is not supported yet with *HEAT TRANSFER' )
      return
    endif
    if( s(1:2) == 'DC' .or. s(1:2) == 'DS' .or. s(1:6) == 'DINTER' ) &
      call fstr_setup_inp_err_stop( ctrl, 'TYPE='//trim(s)//' is not supported yet without *HEAT TRANSFER' )
    if( s(1:3) == 'T3D' .and. .not. P%STATE%freq_response ) &
      call fstr_setup_inp_err_stop( ctrl, 'TYPE='//trim(s)//' is not supported yet' )
  end subroutine fstr_setup_inp_ELEMENT

  !> After the first reading of the nstep steps of a heat analysis, checks the elements, the materials, and the nodes and
  !> the faces of the conditions, and sets the temperature of the nodes given more than one
  subroutine fstr_setup_inp_heat( P, nstep )
    implicit none
    type(fstr_param_pack) :: P
    integer(kind=kint), intent(in) :: nstep

    integer(kind=kint) :: i
    character(len=HECMW_MSG_LEN) :: msg

    if( P%HEAT%STEPtot /= nstep ) call fstr_setup_util_err_stop( '### Error: *STEP : each step needs one *HEAT TRANSFER' )
    ! The line element 111 is one of the types that stop. It stops until FrontISTR is corrected, not to give a wrong
    ! result, since its conductivity matrix is wrong.
    do i = 1, P%MESH%n_elem_type
      if( fstr_setup_inp_face_count( P%MESH%elem_type_item(i) ) >= 0 ) cycle
      write( msg, '(a,i0,a)' ) '### Error: *HEAT TRANSFER : the element type ', P%MESH%elem_type_item(i), &
        ' is not supported yet'
      call fstr_setup_util_err_stop( trim(msg) )
    enddo
    call fstr_setup_inp_heat_materials( P )

    call fstr_setup_inp_last_temperatures( P )
    call fstr_setup_inp_check_cflux( P )
    if( P%HEAT%Q_SUF_tot > 0 ) call fstr_setup_inp_check_heat_faces( P, '*DFLUX', .true., P%HEAT%Q_SUF_tot, &
      P%HEAT%Q_SUF_elem, P%HEAT%Q_SUF_surf, P%HEAT%Q_SUF_ampl )
    if( P%HEAT%H_SUF_tot > 0 ) call fstr_setup_inp_check_heat_faces( P, '*FILM', .false., P%HEAT%H_SUF_tot, &
      P%HEAT%H_SUF_elem, P%HEAT%H_SUF_surf, P%HEAT%H_SUF_ampl(:,1) )
    if( P%HEAT%R_SUF_tot > 0 ) call fstr_setup_inp_check_heat_faces( P, '*RADIATE', .false., P%HEAT%R_SUF_tot, &
      P%HEAT%R_SUF_elem, P%HEAT%R_SUF_surf, P%HEAT%R_SUF_ampl(:,1) )
  end subroutine fstr_setup_inp_heat

  !> Replaces the temperatures given to a node by the last one, as in the inp format. An external node takes that of its
  !> domain, since a temperature given by the number of a node is not stored in the other domains.
  subroutine fstr_setup_inp_last_temperatures( P )
    implicit none
    type(fstr_param_pack) :: P

    integer(kind=kint) :: i, k
    integer(kind=kint), allocatable :: amps(:)
    real(kind=kreal), allocatable :: vals(:)

    allocate( amps(P%MESH%n_node), source=0 )
    allocate( vals(P%MESH%n_node), source=0.0d0 )
    do i = 1, P%HEAT%T_FIX_tot
      k = P%HEAT%T_FIX_node(i)
      amps(k) = P%HEAT%T_FIX_ampl(i)
      vals(k) = P%HEAT%T_FIX_val(i)
    enddo
    call hecmw_update_I( P%MESH, amps, P%MESH%n_node, 1 )
    call hecmw_update_R( P%MESH, vals, P%MESH%n_node, 1 )
    do i = 1, P%HEAT%T_FIX_tot
      k = P%HEAT%T_FIX_node(i)
      P%HEAT%T_FIX_ampl(i) = amps(k)
      P%HEAT%T_FIX_val(i) = vals(k)
    enddo
  end subroutine fstr_setup_inp_last_temperatures

  !> Stops at a node with two *CFLUX of different amplitudes. FrontISTR sums the fluxes, each with its own amplitude, and
  !> the inp format with the amplitude of the last one.
  subroutine fstr_setup_inp_check_cflux( P )
    implicit none
    type(fstr_param_pack) :: P

    integer(kind=kint) :: i, k
    integer(kind=kint), allocatable :: amps(:)
    character(len=HECMW_MSG_LEN) :: msg

    allocate( amps(P%MESH%n_node), source=-1 )
    do i = 1, P%HEAT%Q_NOD_tot
      k = P%HEAT%Q_NOD_node(i)
      if( amps(k) >= 0 .and. amps(k) /= P%HEAT%Q_NOD_ampl(i) ) then
        write( msg, '(a,i0,a)' ) '### Error: *CFLUX : node ', P%MESH%global_node_ID(k), &
          ' : two conditions of different amplitudes on a node are not supported yet'
        call fstr_setup_util_err_stop( trim(msg) )
      endif
      amps(k) = P%HEAT%Q_NOD_ampl(i)
    enddo
  end subroutine fstr_setup_inp_check_cflux

  !> Stops at a material of a section without the isotropic conductivity, which hecmw1 leaves empty, or without the density
  !> or the specific heat in a transient analysis, which hecmw1 sets to 0
  subroutine fstr_setup_inp_heat_materials( P )
    implicit none
    type(fstr_param_pack) :: P

    integer(kind=kint) :: i, cid, ihead, n, js, je
    character(len=HECMW_MSG_LEN) :: reason

    do i = 1, P%MESH%section%n_sect
      cid = P%MESH%section%sect_mat_ID_item(i)
      ihead = P%MESH%material%mat_ITEM_index(cid-1)
      reason = ' '
      n = P%MESH%material%mat_subITEM_index(ihead+3) - P%MESH%material%mat_subITEM_index(ihead+2)
      if( n == 0 ) reason = '*HEAT TRANSFER needs *CONDUCTIVITY'
      if( n > 1 ) reason = '*CONDUCTIVITY other than TYPE=ISO is not supported yet'
      if( reason == ' ' .and. any( P%HEAT%STEP_DLTIME(1:P%HEAT%STEPtot) > 0.0d0 ) ) then
        js = P%MESH%material%mat_TABLE_index( P%MESH%material%mat_subITEM_index(ihead) ) + 1
        je = P%MESH%material%mat_TABLE_index( P%MESH%material%mat_subITEM_index(ihead+2) )
        if( any( P%MESH%material%mat_VAL(js:je) <= 0.0d0 ) ) &
          reason = 'a transient step of *HEAT TRANSFER needs *DENSITY and *SPECIFIC HEAT, which must be positive'
      endif
      if( reason /= ' ' ) call fstr_setup_util_err_stop( '### Error: material '// &
        trim(P%MESH%material%mat_name(cid))//' : '//trim(reason) )
    enddo
  end subroutine fstr_setup_inp_heat_materials

  !> Checks the conditions of the card header_name on the faces faces(1:n) of the elements elems(1:n), of the amplitudes
  !> amps(1:n), and stops at a face that the element does not have and at two conditions on a face, which FrontISTR sums.
  !> The inp format also sums them if is_summed, but with the amplitude of the last one, and replaces the condition by the
  !> last one otherwise. The two sides of a shell, its only faces, then become the face 1, the whole surface of the shell.
  !> BF and the flux on a triangular face of the element 352 stop until FrontISTR is corrected, not to give a wrong result,
  !> since heat_DFLUX_352 distributes them to the nodes by the shape functions of another element.
  subroutine fstr_setup_inp_check_heat_faces( P, header_name, is_summed, n, elems, faces, amps )
    implicit none
    type(fstr_param_pack) :: P
    character(len=*), intent(in) :: header_name
    logical, intent(in) :: is_summed
    integer(kind=kint), intent(in) :: n, elems(:), amps(:)
    integer(kind=kint), intent(inout) :: faces(:)

    integer(kind=kint) :: i, icel, nface
    integer(kind=kint), allocatable :: given(:,:)
    character(len=HECMW_MSG_LEN) :: msg, reason

    allocate( given(0:6,P%MESH%n_elem), source=-1 )
    do i = 1, n
      icel = elems(i)
      nface = fstr_setup_inp_face_count( P%MESH%elem_type(icel) )
      if( nface == 0 ) then
        nface = 2
        if( faces(i) == kfaceNEG ) faces(i) = 1
        if( faces(i) == kfacePOS ) faces(i) = 2
      endif
      reason = ' '
      if( faces(i) > nface ) then
        reason = 'the element has no face of the label, or the face is not supported yet'
      else if( given(faces(i),icel) >= 0 .and. .not. is_summed ) then
        reason = 'two conditions on a face are not supported yet'
      else if( given(faces(i),icel) >= 0 .and. given(faces(i),icel) /= amps(i) ) then
        reason = 'two conditions of different amplitudes on a face are not supported yet'
      else if( is_summed .and. P%MESH%elem_type(icel) == 352 .and. faces(i) <= 2 ) then
        reason = 'BF and the flux on a triangular face of this element are not supported yet'
      endif
      if( reason /= ' ' ) then
        write( msg, '(3a,i0,a,i0,2a)' ) '### Error: ', header_name, ' : element ', P%MESH%global_elem_ID(icel), &
          ' (type ', P%MESH%elem_type(icel), ') : ', trim(reason)
        call fstr_setup_util_err_stop( trim(msg) )
      endif
      given(faces(i),icel) = amps(i)
    enddo
    do i = 1, n
      if( fstr_setup_inp_face_count( P%MESH%elem_type(elems(i)) ) == 0 ) faces(i) = min( faces(i), 1 )
    enddo
  end subroutine fstr_setup_inp_check_heat_faces

  !> The number of the faces of an element of the type etype that take a load or a heat flux, 0 for a shell, whose two sides
  !> are not told apart, and -1 for the types not supported
  integer(kind=kint) function fstr_setup_inp_face_count( etype )
    implicit none
    integer(kind=kint), intent(in) :: etype

    select case( etype )
    case( 341, 342 )
      fstr_setup_inp_face_count = 4
    case( 351, 352 )
      fstr_setup_inp_face_count = 5
    case( 361, 362 )
      fstr_setup_inp_face_count = 6
    case( 231, 232 )
      fstr_setup_inp_face_count = 3
    case( 241, 242 )
      fstr_setup_inp_face_count = 4
    case( 731, 741 )
      fstr_setup_inp_face_count = 0
    case default
      fstr_setup_inp_face_count = -1
    end select
  end function fstr_setup_inp_face_count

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
  !> TYPE=VELOCITY and TYPE=ACCELERATION give the values of !VELOCITY and !ACCELERATION of TYPE=TRANSIT, whose entries
  !> are grouped as those of the displacements. They need *DYNAMIC, which has one step (fstr_setup_inp_STEP).
  !> A frequency response analysis stops at them and at a value other than 0, since the nodes are fixed in it.
  subroutine fstr_setup_inp_BOUNDARY( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode, n, m, i, d, op, is_fixed, istot, step, old_size, f
    character(len=HECMW_NAME_LEN) :: amp, rotc_name, data_fmt, type_name
    character(len=HECMW_NAME_LEN), allocatable :: grp_names(:), names(:)
    integer(kind=kint), allocatable :: dof_ids(:), dof_ide(:), dofs(:)
    real(kind=kreal), allocatable :: vals(:), dof_vals(:)

    if( P%PARAM%solution_type == kstHEAT ) then
      call fstr_setup_inp_BOUNDARY_heat( ctrl, P )
      return
    endif
    amp = ' '
    rcode = fstr_ctrl_get_param_ex( ctrl, 'AMPLITUDE ', '# ', 0, 'S', amp )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    ! fstr_AddBC adds the increments of the amplitude, which do not start from the displacement of the earlier steps
    if( amp /= ' ' .and. P%STATE%step > 1 ) &
      call fstr_setup_inp_err_stop( ctrl, 'AMPLITUDE= in a step after the first one is not supported yet' )
    op = 1
    rcode = fstr_ctrl_get_param_ex( ctrl, 'OP ', 'MOD,NEW ', 0, 'P', op )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    is_fixed = 0
    rcode = fstr_ctrl_get_param_ex( ctrl, 'FIXED ', '# ', 0, 'E', is_fixed )
    rotc_name = ' '
    type_name = 'DISPLACEMENT'
    rcode = fstr_ctrl_get_param_ex( ctrl, 'TYPE ', '# ', 0, 'S', type_name )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    select case( type_name )
    case( 'DISPLACEMENT' )
    case( 'VELOCITY', 'ACCELERATION' )
      if( P%STATE%freq_response ) call fstr_setup_inp_err_stop( ctrl, 'TYPE='//trim(type_name)// &
        ' is not supported yet in a file with *STEADY STATE DYNAMICS' )
      if( op == 2 .or. is_fixed == 1 ) &
        call fstr_setup_inp_err_stop( ctrl, 'OP=NEW and FIXED are not supported yet with TYPE='//trim(type_name) )
    case default
      call fstr_setup_inp_err_stop( ctrl, 'TYPE='//trim(type_name)//' is not supported yet' )
    end select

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
    if( P%STATE%freq_response .and. any( vals /= 0.0d0 ) ) &
      call fstr_setup_inp_err_stop( ctrl, 'a value other than 0 is not supported yet in a file with *STEADY STATE DYNAMICS' )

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
    if( type_name == 'VELOCITY' ) then
      call fstr_solid_append_velocity( P%MESH, P%SOLID, P%DYN, '*BOUNDARY', step, kbcTransit, rotc_name, &
        amp, m, names, dofs, dofs, dof_vals )
      return
    else if( type_name == 'ACCELERATION' ) then
      call fstr_solid_append_acceleration( P%MESH, P%SOLID, P%DYN, '*BOUNDARY', step, kbcTransit, &
        amp, m, names, dofs, dofs, dof_vals )
      return
    endif
    old_size = P%SOLID%BOUNDARY_ngrp_tot
    if( op == 2 ) &
      call fstr_setup_inp_first_op( ctrl, P, '*BOUNDARY', P%SOLID%BOUNDARY_ngrp_GRPID, old_size, step, op )
    if( op == 2 .and. step > 0 .and. P%SOLID%VELOCITY_ngrp_tot + P%SOLID%ACCELERATION_ngrp_tot > 0 ) &
      call fstr_setup_inp_err_stop( ctrl, 'OP=NEW is not supported yet after TYPE=VELOCITY or TYPE=ACCELERATION' )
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
  !> until fstr_setup_inp_groups, and a load is active to the end, so that FrontISTR keeps its value in the later
  !> steps. The loads of a step replace those of the earlier steps at their nodes and dof, and OP=NEW of the first
  !> *CLOAD in the step replaces all of them, at the end of the step (fstr_setup_inp_replace_cload): they decrease
  !> linearly to zero in the step, which P%STATE%cload_end keeps. The loads given at the same nodes and dof in a step
  !> are summed. An amplitude is that of the step the load is given in (fstr_setup_inp_total_amplitudes).
  subroutine fstr_setup_inp_CLOAD( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode, n, op, step, old_size
    character(len=HECMW_NAME_LEN) :: amp, rotc_name, data_fmt
    character(len=HECMW_NAME_LEN), allocatable :: grp_names(:)
    integer(kind=kint), allocatable :: dofs(:)
    real(kind=kreal), allocatable :: vals(:)

    amp = ' '
    rcode = fstr_ctrl_get_param_ex( ctrl, 'AMPLITUDE ', '# ', 0, 'S', amp )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    op = 1
    rcode = fstr_ctrl_get_param_ex( ctrl, 'OP ', 'MOD,NEW ', 0, 'P', op )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    call fstr_setup_inp_check_visco_load( ctrl, P, amp, op )
    rotc_name = ' '

    n = fstr_ctrl_get_data_line_n( ctrl )
    allocate( grp_names(n), dofs(n), vals(n) )
    if( n > 0 ) then
      write( data_fmt, '(a,i0,a)' ) 'S', HECMW_NAME_LEN, 'IR '
      rcode = fstr_ctrl_get_data_array_ex( ctrl, data_fmt, grp_names, dofs, vals )
      if( rcode /= 0 ) call fstr_ctrl_err_stop
    endif
    if( P%STATE%step > 0 .and. P%STATE%step == P%STATE%eigen_step ) return  ! warned in fstr_setup_inp_check_analysis

    if( P%DYN%idx_resp == 2 ) then
      if( op == 2 .and. P%FREQ%FLOAD_ngrp_tot > 0 ) &
        call fstr_setup_inp_warn( ctrl, P, 'OP=NEW is not used, since OP of the first *CLOAD of a step is used' )
      call fstr_setup_inp_CLOAD_freq( ctrl, P, n, grp_names, dofs, vals )
      return
    endif
    step = max( P%STATE%step, 1 )
    if( op == 2 ) &
      call fstr_setup_inp_first_op( ctrl, P, '*CLOAD', P%SOLID%CLOAD_ngrp_GRPID, P%SOLID%CLOAD_ngrp_tot, step, op )
    if( op == 2 .and. P%STATE%step > 1 ) P%STATE%cload_new = step
    old_size = P%SOLID%CLOAD_ngrp_tot
    call fstr_solid_append_cload( P%MESH, P%SOLID, '*CLOAD', step, rotc_name, &
      amp, n, grp_names, dofs, vals )
    call hecmw_expand_integer_array( P%STATE%cload_end, old_size, P%SOLID%CLOAD_ngrp_tot )
  end subroutine fstr_setup_inp_CLOAD

  !> Stops at the load at the current header of ctrl in a step of *VISCO if it has no amplitude or removes the earlier
  !> loads, since TYPE=VISCO of !STEP would change them linearly over the step, not at its start (fstr_setup_inp_VISCO)
  subroutine fstr_setup_inp_check_visco_load( ctrl, P, amp, op )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P
    character(len=HECMW_NAME_LEN), intent(in) :: amp
    integer(kind=kint), intent(in) :: op

    if( P%STATE%step == 0 .or. P%STATE%visco /= P%STATE%step ) return
    if( amp == ' ' ) call fstr_setup_inp_err_stop( ctrl, 'without AMPLITUDE= in a step of *VISCO is not supported yet' )
    if( op == 2 .and. P%STATE%step > 1 ) &
      call fstr_setup_inp_err_stop( ctrl, 'OP=NEW in a step of *VISCO after the first step is not supported yet' )
  end subroutine fstr_setup_inp_check_visco_load

  !-----------------------------------------------------------------------------!
  !> Read in *DLOAD                                                             !
  !-----------------------------------------------------------------------------!
  !> A data line is an element or an element set, the load label and its values: Pn and the pressure on the face n
  !> (P on a shell), GRAV and the size and the direction of the acceleration, or CENTRIF, the square of the rotational
  !> speed, a point on the axis and the direction of the axis. They are the loads 10*n, 4 and 5 of !DLOAD, which
  !> takes the rotational speed and normalizes the direction of GRAV only for the solids.
  subroutine fstr_setup_inp_DLOAD( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode, n, i, op
    character(len=HECMW_NAME_LEN) :: amp, fmt_label
    character(len=HECMW_NAME_LEN), allocatable :: grp_names(:), labels(:)
    integer(kind=kint), allocatable :: lids(:)
    real(kind=kreal), allocatable :: params(:,:)
    real(kind=kreal) :: norm

    amp = ' '
    rcode = fstr_ctrl_get_param_ex( ctrl, 'AMPLITUDE ', '# ', 0, 'S', amp )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    op = 1
    rcode = fstr_ctrl_get_param_ex( ctrl, 'OP ', 'MOD,NEW ', 0, 'P', op )
    if( rcode /= 0 ) call fstr_ctrl_err_stop

    n = fstr_ctrl_get_data_line_n( ctrl )
    allocate( grp_names(n), labels(n), lids(n), params(0:6,n) )
    params = 0.0d0
    write( fmt_label, '(a,i0,a,i0,a)' ) 'S', HECMW_NAME_LEN, 'S', HECMW_NAME_LEN, ' '
    do i = 1, n
      rcode = fstr_ctrl_get_data_ex( ctrl, i, fmt_label, grp_names(i), labels(i) )
      if( rcode /= 0 ) call fstr_ctrl_err_stop
      select case( labels(i) )
      case( 'P', 'P1', 'P2', 'P3', 'P4', 'P5', 'P6' )
        lids(i) = 10
        if( labels(i) /= 'P' ) lids(i) = 10*( iachar(labels(i)(2:2)) - iachar('0') )
        rcode = fstr_ctrl_get_data_ex( ctrl, i, trim(fmt_label)//'R ', grp_names(i), labels(i), params(0,i) )
      case( 'GRAV' )
        lids(i) = 4
        rcode = fstr_ctrl_get_data_ex( ctrl, i, trim(fmt_label)//'RRRR ', grp_names(i), labels(i), &
          params(0,i), params(1,i), params(2,i), params(3,i) )
      case( 'CENTRIF' )
        lids(i) = 5
        rcode = fstr_ctrl_get_data_ex( ctrl, i, trim(fmt_label)//'RRRRRRR ', grp_names(i), labels(i), &
          params(0,i), params(1,i), params(2,i), params(3,i), params(4,i), params(5,i), params(6,i) )
      case default
        call fstr_setup_inp_err_stop( ctrl, 'the load label '//trim(labels(i))//' is not supported yet' )
      end select
      if( rcode /= 0 ) call fstr_ctrl_err_stop
      if( lids(i) == 4 ) then
        norm = sqrt( sum( params(1:3,i)**2 ) )
        if( norm <= 0.0d0 ) call fstr_setup_inp_err_stop( ctrl, 'the direction of GRAV must not be zero' )
        params(1:3,i) = params(1:3,i) / norm
      else if( lids(i) == 5 ) then
        if( params(0,i) < 0.0d0 ) call fstr_setup_inp_err_stop( ctrl, &
          'the square of the rotational speed of CENTRIF must not be negative' )
        if( sum( params(4:6,i)**2 ) <= 0.0d0 ) call fstr_setup_inp_err_stop( ctrl, &
          'the direction of the axis of CENTRIF must not be zero' )
        params(0,i) = sqrt( params(0,i) )
      endif
    enddo

    call fstr_setup_inp_dload_append( ctrl, P, '*DLOAD', op, amp, n, grp_names, labels, lids, params )
  end subroutine fstr_setup_inp_DLOAD

  !-----------------------------------------------------------------------------!
  !> Read in *DSLOAD                                                            !
  !-----------------------------------------------------------------------------!
  !> A data line is a surface, the load label P and the pressure, the load S of !DLOAD on the surface group.
  !> OP is that of *DLOAD, as the inp format applies the rules of *DLOAD to *DSLOAD.
  subroutine fstr_setup_inp_DSLOAD( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode, n, i, op
    character(len=HECMW_NAME_LEN) :: amp, data_fmt
    character(len=HECMW_NAME_LEN), allocatable :: grp_names(:), labels(:)
    integer(kind=kint), allocatable :: lids(:)
    real(kind=kreal), allocatable :: params(:,:)

    amp = ' '
    rcode = fstr_ctrl_get_param_ex( ctrl, 'AMPLITUDE ', '# ', 0, 'S', amp )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    op = 1
    rcode = fstr_ctrl_get_param_ex( ctrl, 'OP ', 'MOD,NEW ', 0, 'P', op )
    if( rcode /= 0 ) call fstr_ctrl_err_stop

    n = fstr_ctrl_get_data_line_n( ctrl )
    allocate( grp_names(n), labels(n), lids(n), params(0:6,n) )
    params = 0.0d0
    lids = 100
    write( data_fmt, '(a,i0,a,i0,a)' ) 'S', HECMW_NAME_LEN, 'S', HECMW_NAME_LEN, 'R '
    do i = 1, n
      rcode = fstr_ctrl_get_data_ex( ctrl, i, data_fmt, grp_names(i), labels(i), params(0,i) )
      if( rcode /= 0 ) call fstr_ctrl_err_stop
      if( labels(i) /= 'P' ) call fstr_setup_inp_err_stop( ctrl, &
        'the load label '//trim(labels(i))//' is not supported yet' )
    enddo

    call fstr_setup_inp_dload_append( ctrl, P, '*DSLOAD', op, amp, n, grp_names, labels, lids, params )
  end subroutine fstr_setup_inp_DSLOAD

  !> Appends the n loads of the *DLOAD or the *DSLOAD at the current header of ctrl to the loads of !DLOAD. The group
  !> (GRPID) of a load is the step it starts in, and a load is active to the end, as in fstr_setup_inp_CLOAD. The loads
  !> of a step replace those of the earlier steps, and OP=NEW of the first *DLOAD or *DSLOAD in the step replaces all
  !> of them, at the end of the step (fstr_setup_inp_replace_dload): they decrease linearly to zero in the step, which
  !> P%STATE%dload_end keeps. The pressures follow the deformation in a geometrically nonlinear analysis, as the default
  !> FOLLOW=YES of !DLOAD.
  subroutine fstr_setup_inp_dload_append( ctrl, P, header_name, op_given, amp, n, grp_names, labels, lids, params )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P
    character(len=*), intent(in) :: header_name
    integer(kind=kint), intent(in) :: op_given, n
    character(len=HECMW_NAME_LEN), intent(in) :: amp, grp_names(:), labels(:)
    integer(kind=kint), intent(in) :: lids(:)
    real(kind=kreal), intent(in) :: params(0:,:)

    integer(kind=kint) :: op, step, follow, old_size

    if( P%STATE%step > 0 .and. P%STATE%step == P%STATE%eigen_step ) return  ! warned in fstr_setup_inp_check_analysis
    call fstr_setup_inp_check_visco_load( ctrl, P, amp, op_given )
    op = op_given
    step = max( P%STATE%step, 1 )
    follow = P%SOLID%DLOAD_follow  ! set after the cards are read (fstr_setup_inp)
    old_size = P%SOLID%DLOAD_ngrp_tot
    if( op == 2 ) &
      call fstr_setup_inp_first_op( ctrl, P, '*DLOAD or *DSLOAD', P%SOLID%DLOAD_ngrp_GRPID, old_size, step, op )
    if( op == 2 .and. P%STATE%step > 1 ) P%STATE%dload_new = step
    call fstr_solid_append_dload( P%MESH, P%SOLID, header_name, step, follow, amp, n, grp_names, lids, params )
    call hecmw_expand_integer_array( P%STATE%dload_end, old_size, P%SOLID%DLOAD_ngrp_tot )
    call fstr_setup_inp_check_dload( ctrl, P, old_size, labels )
  end subroutine fstr_setup_inp_dload_append

  !> Stops at a load of the card at the current header of ctrl, the loads old_size+1 to the last of !DLOAD given by
  !> labels, on an element that FrontISTR cannot load so: process_distributed_loads skips the elements other than
  !> those below, DL_Shell takes any load of a face of a shell as P, and DL_C2 integrates over the thickness 1 and
  !> takes only the plane stress, the plane strain and the axisymmetric options, in the x-y plane.
  !> An amplitude of VALUE=ABSOLUTE would replace the rotational speed of CENTRIF, not its square.
  subroutine fstr_setup_inp_check_dload( ctrl, P, old_size, labels )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P
    integer(kind=kint), intent(in) :: old_size
    character(len=HECMW_NAME_LEN), intent(in) :: labels(:)

    integer(kind=kint) :: i, j, is, ie, ig, lid, icel, face, nface, isect, amp
    real(kind=kreal) :: params(0:6), thick
    character(len=HECMW_MSG_LEN) :: msg, reason
    character(len=HECMW_NAME_LEN) :: label

    do i = old_size + 1, P%SOLID%DLOAD_ngrp_tot
      label = labels(i - old_size)
      lid = P%SOLID%DLOAD_ngrp_LID(i)
      ig = P%SOLID%DLOAD_ngrp_ID(i)
      params(:) = P%SOLID%DLOAD_ngrp_params(:,i)
      amp = P%SOLID%DLOAD_ngrp_amp(i)
      if( lid == 5 .and. amp > 0 ) then
        if( P%MESH%amp%amp_type_value(amp) == HECMW_AMP_TYPEVAL_ABSOLUTE ) &
          call fstr_setup_inp_err_stop( ctrl, 'an amplitude of VALUE=ABSOLUTE with CENTRIF is not supported yet' )
      endif
      if( lid == 100 ) then
        is = P%MESH%surf_group%grp_index(ig-1) + 1
        ie = P%MESH%surf_group%grp_index(ig)
      else
        is = P%MESH%elem_group%grp_index(ig-1) + 1
        ie = P%MESH%elem_group%grp_index(ig)
      endif
      do j = is, ie
        if( lid == 100 ) then
          icel = P%MESH%surf_group%grp_item(2*j-1)
          face = P%MESH%surf_group%grp_item(2*j)
        else
          icel = P%MESH%elem_group%grp_item(j)
          face = lid / 10
        endif
        nface = fstr_setup_inp_face_count( P%MESH%elem_type(icel) )
        reason = ' '
        if( P%MESH%elem_type(icel) == 511 ) then
          reason = 'a spring or a dashpot takes no load yet; give an element set without it'
        else if( nface < 0 ) then
          reason = 'the element type is not supported yet'
        else if( nface == 0 ) then
          if( lid == 100 .or. ( lid >= 10 .and. label /= 'P' ) ) reason = 'the pressure on a shell is given only by P'
        else if( lid /= 100 .and. label == 'P' ) then
          reason = 'P is the pressure on a shell; give the face of the element by Pn'
        else if( face > nface ) then
          reason = 'the element has no such face'
        else if( P%MESH%elem_type(icel) < 300 ) then
          isect = P%MESH%section_ID(icel)
          thick = P%MESH%section%sect_R_item( P%MESH%section%sect_R_index(isect-1) + 1 )
          select case( P%MESH%section%sect_opt(isect) )
          case( HECMW_SECT_OPT_PSTRESS, HECMW_SECT_OPT_PSTRAIN, HECMW_SECT_OPT_PSTRESS_RI, HECMW_SECT_OPT_PSTRAIN_RI )
            if( abs( thick - 1.0d0 ) > 0.0d0 ) &
              reason = 'a two-dimensional element of a thickness other than 1 is not supported yet'
          case( HECMW_SECT_OPT_ASYMMETRY, HECMW_SECT_OPT_ASYMMETRY_RI )
          end select
          if( lid == 4 .and. abs( params(3) ) > 0.0d0 ) &
            reason = 'the direction of GRAV on a two-dimensional element must be in the x-y plane'
          if( lid == 5 .and. abs( params(6) ) > 0.0d0 ) &
            reason = 'the axis of CENTRIF on a two-dimensional element must be in the x-y plane'
        endif
        if( reason /= ' ' ) then
          write( msg, '(a,i0,a,i0,a,a)' ) 'the load '//trim(label)//' on element ', P%MESH%global_elem_ID(icel), &
            ' (type ', P%MESH%elem_type(icel), ') : ', trim(reason)
          call fstr_setup_inp_err_stop( ctrl, trim(msg) )
        endif
      enddo
    enddo
  end subroutine fstr_setup_inp_check_dload

  !> Applies op to the faces of the load i of !DLOAD, the bits of mark at the elements set at the face numbers (0 for
  !> GRAV and CENTRIF): op 1 sets them, op 2 returns the number of the faces on the elements internal to this rank
  !> (internal), and op 3 returns the number of those whose bits are set.
  integer(kind=kint) function fstr_setup_inp_dload_faces( P, i, op, mark, internal )
    implicit none
    type(fstr_param_pack) :: P
    integer(kind=kint), intent(in) :: i, op
    integer(kind=kint) :: mark(:)
    logical, intent(in) :: internal(:)

    integer(kind=kint) :: ig, lid, j, is, ie, icel, face

    ig = P%SOLID%DLOAD_ngrp_ID(i)
    lid = P%SOLID%DLOAD_ngrp_LID(i)
    if( lid == 100 ) then
      is = P%MESH%surf_group%grp_index(ig-1) + 1
      ie = P%MESH%surf_group%grp_index(ig)
    else
      is = P%MESH%elem_group%grp_index(ig-1) + 1
      ie = P%MESH%elem_group%grp_index(ig)
    endif
    fstr_setup_inp_dload_faces = 0
    do j = is, ie
      if( lid == 100 ) then
        icel = P%MESH%surf_group%grp_item(2*j-1)
        face = P%MESH%surf_group%grp_item(2*j)
      else
        icel = P%MESH%elem_group%grp_item(j)
        face = lid / 10
      endif
      select case( op )
      case( 1 )
        mark(icel) = ibset( mark(icel), face )
      case( 2 )
        if( internal(icel) ) fstr_setup_inp_dload_faces = fstr_setup_inp_dload_faces + 1
      case( 3 )
        if( internal(icel) .and. btest( mark(icel), face ) ) &
          fstr_setup_inp_dload_faces = fstr_setup_inp_dload_faces + 1
      end select
    enddo
  end function fstr_setup_inp_dload_faces

  !> Whether a load j of !DLOAD of a later step replaces the load i on the faces or the elements given to both, as in
  !> the inp format: both are pressures, GRAV in the same direction, or CENTRIF, which an element takes only once
  !> whatever its axis.
  logical function fstr_setup_inp_same_dload( P, i, j )
    implicit none
    type(fstr_param_pack) :: P
    integer(kind=kint), intent(in) :: i, j

    integer(kind=kint) :: li, lj

    li = P%SOLID%DLOAD_ngrp_LID(i)
    lj = P%SOLID%DLOAD_ngrp_LID(j)
    fstr_setup_inp_same_dload = min( li, 10 ) == min( lj, 10 )
    if( fstr_setup_inp_same_dload .and. li == 4 ) fstr_setup_inp_same_dload = &
      all( abs( P%SOLID%DLOAD_ngrp_params(1:3,i) - P%SOLID%DLOAD_ngrp_params(1:3,j) ) <= 1.0d-12 )
  end function fstr_setup_inp_same_dload

  !> The value of the load i of !DLOAD that the loads replacing each other sum: the pressure, the size of GRAV, or the
  !> square of the rotational speed of CENTRIF
  real(kind=kreal) function fstr_setup_inp_dload_value( P, i )
    implicit none
    type(fstr_param_pack) :: P
    integer(kind=kint), intent(in) :: i

    fstr_setup_inp_dload_value = P%SOLID%DLOAD_ngrp_params(0,i)
    if( P%SOLID%DLOAD_ngrp_LID(i) == 5 ) fstr_setup_inp_dload_value = fstr_setup_inp_dload_value*abs( fstr_setup_inp_dload_value )
  end function fstr_setup_inp_dload_value

  !-----------------------------------------------------------------------------!
  !> Read in *TEMPERATURE                                                       !
  !-----------------------------------------------------------------------------!
  !> A data line is a node or a node set and its temperature at the end of the step. The temperature gradients of
  !> shells and beams after it are not read. The nodes not given in a step keep the temperature at the end of the step
  !> before, or their initial temperature. OP=NEW, which takes the temperatures of the earlier steps back to the initial
  !> ones, stops, since process_thermal_loads keeps the temperature of a node without an active !TEMPERATURE.
  !> A static analysis of more than one step stops without NLGEOM (fstr_setup_inp).
  subroutine fstr_setup_inp_TEMPERATURE( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode, n, i, is_given, step, op
    character(len=HECMW_NAME_LEN) :: data_fmt
    character(len=HECMW_NAME_LEN), allocatable :: grp_names(:)
    real(kind=kreal), allocatable :: vals(:)
    character(len=9), parameter :: params(5) = [ 'AMPLITUDE', 'USER     ', 'SUBMODEL ', 'FILE     ', 'INPUT    ' ]

    if( P%STATE%step > 0 .and. P%STATE%visco == P%STATE%step ) &
      call fstr_setup_inp_err_stop( ctrl, 'in a step of *VISCO is not supported yet' )
    do i = 1, size(params)
      is_given = 0
      rcode = fstr_ctrl_get_param_ex( ctrl, params(i)//' ', '# ', 0, 'E', is_given )
      if( is_given /= 0 ) call fstr_setup_inp_err_stop( ctrl, trim(params(i))//' is not supported yet' )
    end do
    op = 1
    rcode = fstr_ctrl_get_param_ex( ctrl, 'OP ', 'MOD,NEW ', 0, 'P', op )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    step = max( P%STATE%step, 1 )
    if( op == 2 .and. P%SOLID%TEMP_ngrp_tot > 0 ) then
      call fstr_setup_inp_first_op( ctrl, P, '*TEMPERATURE', P%SOLID%TEMP_ngrp_GRPID, P%SOLID%TEMP_ngrp_tot, step, op )
      if( op == 2 ) call fstr_setup_inp_err_stop( ctrl, 'OP=NEW in a step after the first step is not supported yet' )
    endif

    n = fstr_ctrl_get_data_line_n( ctrl )
    allocate( grp_names(n), vals(n) )
    if( n > 0 ) then
      write( data_fmt, '(a,i0,a)' ) 'S', HECMW_NAME_LEN, 'R '
      rcode = fstr_ctrl_get_data_array_ex( ctrl, data_fmt, grp_names, vals )
      if( rcode /= 0 ) call fstr_ctrl_err_stop
    endif

    call fstr_solid_append_temperature( P%MESH, P%SOLID, '*TEMPERATURE', step, n, grp_names, vals )
  end subroutine fstr_setup_inp_TEMPERATURE

  !-----------------------------------------------------------------------------!
  !> Read in *MODEL CHANGE                                                      !
  !-----------------------------------------------------------------------------!
  !> TYPE, and either REMOVE or ADD. The data lines are read after fstr_setup_prepare.
  subroutine fstr_setup_inp_MODEL_CHANGE( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    character(len=HECMW_NAME_LEN) :: s
    logical :: given, is_remove, is_add

    if( .not. P%STATE%in_step ) call fstr_setup_inp_err_stop( ctrl, 'must be given between *STEP and *END STEP' )
    call fstr_setup_inp_get_param( ctrl, 'TYPE', s, given )
    if( s /= 'ELEMENT' .and. s /= 'CONTACT PAIR' ) &
      call fstr_setup_inp_err_stop( ctrl, 'TYPE must be ELEMENT or CONTACT PAIR' )
    call fstr_setup_inp_get_param( ctrl, 'REMOVE', s, is_remove )
    call fstr_setup_inp_get_param( ctrl, 'ADD', s, is_add )
    if( is_remove .eqv. is_add ) call fstr_setup_inp_err_stop( ctrl, 'either REMOVE or ADD is required' )
    if( s /= ' ' .and. s /= 'STRAIN FREE' .and. s /= 'WITH STRAIN' ) &
      call fstr_setup_inp_err_stop( ctrl, 'ADD='//trim(s)//' is not supported yet' )
  end subroutine fstr_setup_inp_MODEL_CHANGE

  !> Read in *MODEL CHANGE after fstr_setup_prepare. A data line has up to 16 elements and element sets, or the slave
  !> and the master surfaces of a contact pair, removed by REMOVE from the step until ADD of a later step.
  subroutine fstr_setup_inp_MODEL_CHANGE_store( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: n_line, i, n, m
    character(len=HECMW_NAME_LEN) :: ctype, add, s
    character(len=HECMW_NAME_LEN), allocatable :: names(:)
    logical :: given, is_remove

    if( P%PARAM%solution_type /= kstSTATIC .and. P%PARAM%solution_type /= kstSTATICEIGEN ) &
      call fstr_setup_inp_err_stop( ctrl, 'is supported only in the steps of *STATIC and *VISCO yet' )
    call fstr_setup_inp_get_param( ctrl, 'TYPE', ctype, given )
    call fstr_setup_inp_get_param( ctrl, 'REMOVE', s, is_remove )
    call fstr_setup_inp_get_param( ctrl, 'ADD', add, given )

    n_line = fstr_ctrl_get_data_line_n( ctrl )
    allocate( names(16*n_line) )
    n = 0
    do i = 1, n_line
      call fstr_setup_inp_line_names( ctrl, i, names(n+1:n+16), m )
      if( ctype == 'CONTACT PAIR' .and. m /= 2 ) &
        call fstr_setup_inp_err_stop( ctrl, 'a data line must have the slave and the master surfaces of a contact pair' )
      n = n + m
    enddo
    if( n == 0 ) call fstr_setup_inp_err_stop( ctrl, 'a data line is required' )
    if( ctype == 'ELEMENT' ) then
      call fstr_setup_inp_change_elements( ctrl, P, n, names, is_remove, add == 'WITH STRAIN' )
    else
      call fstr_setup_inp_change_pairs( ctrl, P, n, names, is_remove )
    endif
  end subroutine fstr_setup_inp_MODEL_CHANGE_store

  !> Removes or adds the elements of the sets names(1:n) from the step on. An element added has the stress of all its
  !> strain from the initial shape (WITH STRAIN), or, of a material whose stress is integrated over the increments, no
  !> stress where it is added (STRAIN FREE), and the other one of ADD stops. Since an !ELEMENT_ACTIVATION entry not
  !> active in a step makes its elements active whatever the other entries give, the entries must have no element in
  !> common: an entry given in part is split. The elements are counted on the ranks they are internal in, so that all
  !> the ranks make the same entries and element groups.
  subroutine fstr_setup_inp_change_elements( ctrl, P, n, names, is_remove, with_strain )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P
    integer(kind=kint), intent(in) :: n
    character(len=HECMW_NAME_LEN), intent(in) :: names(:)
    logical, intent(in) :: is_remove, with_strain

    integer(kind=kint) :: i, j, e, ig, ic, isect, k, nstep, n_entry, flag(3)
    integer(kind=kint), allocatable :: ids(:), items(:), cnt(:)
    logical, allocatable :: internal(:), mark(:), rest(:), removed(:)
    character(len=HECMW_NAME_LEN) :: name

    allocate( ids(n), internal(P%MESH%n_elem), mark(P%MESH%n_elem), rest(P%MESH%n_elem) )
    call elem_grp_name_to_id_ex( P%MESH, '*MODEL CHANGE', n, names, ids )
    mark(:) = .false.
    do i = 1, n
      do j = P%MESH%elem_group%grp_index(ids(i)-1) + 1, P%MESH%elem_group%grp_index(ids(i))
        mark( P%MESH%elem_group%grp_item(j) ) = .true.
      enddo
    enddo
    internal(:) = .false.
    do i = 1, P%MESH%ne_internal
      internal( P%MESH%elem_internal_list(i) ) = .true.
    enddo

    ! the elements given, those of them that are not solid, and those that ADD does not give the strain asked for
    flag(:) = 0
    do ic = 1, P%MESH%n_elem
      if( .not. mark(ic) .or. .not. internal(ic) ) cycle
      isect = P%MESH%section_ID(ic)
      flag(1) = flag(1) + 1
      if( P%MESH%section%sect_type(isect) /= HECMW_SECT_TYPE_SOLID ) flag(2) = flag(2) + 1
      if( ( P%SOLID%materials(P%MESH%section%sect_mat_ID_item(isect))%nlgeom_flag == UPDATELAG ) .eqv. with_strain ) &
        flag(3) = flag(3) + 1
    enddo
    call hecmw_allreduce_I( P%MESH, flag, 3, hecmw_sum )
    if( flag(1) == 0 ) call fstr_setup_inp_err_stop( ctrl, 'the elements given are not in the mesh' )
    if( flag(2) > 0 ) call fstr_setup_inp_err_stop( ctrl, 'supports only the solid elements yet' )
    if( .not. is_remove .and. flag(3) > 0 ) then
      if( with_strain ) call fstr_setup_inp_err_stop( ctrl, &
        'ADD=WITH STRAIN is not supported yet for the elements of *PLASTIC and *CREEP, which are added strain free' )
      call fstr_setup_inp_err_stop( ctrl, 'ADD without WITH STRAIN, strain free, is supported only for the elements of '// &
        '*PLASTIC and *CREEP yet. The others are added by ADD=WITH STRAIN' )
    endif

    ! the elements of each entry, those of them given (cnt(2*e-1:2*e)), and those given that are in no entry
    k = P%STATE%step
    nstep = size(P%SOLID%step_ctrl)
    n_entry = P%SOLID%elemact%ELEMACT_egrp_tot
    allocate( cnt(2*n_entry+1), removed(nstep) )
    cnt(:) = 0
    rest(:) = mark(:)
    do e = 1, n_entry
      ig = P%SOLID%elemact%ELEMACT_egrp_ID(e)
      do j = P%MESH%elem_group%grp_index(ig-1) + 1, P%MESH%elem_group%grp_index(ig)
        ic = P%MESH%elem_group%grp_item(j)
        rest(ic) = .false.
        if( .not. internal(ic) ) cycle
        cnt(2*e-1) = cnt(2*e-1) + 1
        if( mark(ic) ) cnt(2*e) = cnt(2*e) + 1
      enddo
    enddo
    cnt(2*n_entry+1) = count( rest .and. internal )
    call hecmw_allreduce_I( P%MESH, cnt, 2*n_entry+1, hecmw_sum )

    do e = 1, n_entry
      if( cnt(2*e) == 0 ) cycle
      if( cnt(2*e) == cnt(2*e-1) ) then
        P%STATE%elemact_removed(k:nstep,e) = is_remove
        cycle
      endif
      ig = P%SOLID%elemact%ELEMACT_egrp_ID(e)
      allocate( items(P%MESH%elem_group%grp_index(ig) - P%MESH%elem_group%grp_index(ig-1)) )
      items(:) = P%MESH%elem_group%grp_item(P%MESH%elem_group%grp_index(ig-1)+1:P%MESH%elem_group%grp_index(ig))
      removed(:) = P%STATE%elemact_removed(:,e)
      removed(k:nstep) = is_remove
      call fstr_setup_inp_append_elemact( P, pack( items, mark(items) ), removed )
      call fstr_setup_inp_append_elements( P, pack( items, .not. mark(items) ), name, ig )
      P%SOLID%elemact%ELEMACT_egrp_ID(e) = ig
      deallocate( items )
    enddo
    if( is_remove .and. cnt(2*n_entry+1) > 0 ) then
      removed(:) = .false.
      removed(k:nstep) = .true.
      call fstr_setup_inp_append_elemact( P, pack( [(ic, ic = 1, P%MESH%n_elem)], rest ), removed )
    endif
  end subroutine fstr_setup_inp_change_elements

  !> Appends an !ELEMENT_ACTIVATION entry of the elements list(:), whose group (GRPID) is its index, removed in the
  !> steps of removed(:), with the same EPSILON as the default of the card
  subroutine fstr_setup_inp_append_elemact( P, list, removed )
    implicit none
    type(fstr_param_pack) :: P
    integer(kind=kint), intent(in) :: list(:)
    logical, intent(in) :: removed(:)

    integer(kind=kint) :: e, ig
    character(len=HECMW_NAME_LEN) :: name(1), amp
    logical, pointer :: old(:,:)

    e = P%SOLID%elemact%ELEMACT_egrp_tot + 1
    amp = ' '
    call fstr_setup_inp_append_elements( P, list, name(1), ig )
    call fstr_solid_append_element_activation( P%MESH, P%SOLID, '*MODEL CHANGE', e, amp, 1.0d-6, &
      kELACTD_NONE, kELACT_INACTIVE, 1, name, [ 0.0d0 ], [ 0.0d0 ] )
    old => P%STATE%elemact_removed
    allocate( P%STATE%elemact_removed(size(removed), e) )
    if( e > 1 ) then
      P%STATE%elemact_removed(:,1:e-1) = old(:,:)
      deallocate( old )
    endif
    P%STATE%elemact_removed(:,e) = removed(:)
  end subroutine fstr_setup_inp_append_elemact

  !> Makes the element group ig of the elements list(:), and gives its name
  subroutine fstr_setup_inp_append_elements( P, list, name, ig )
    implicit none
    type(fstr_param_pack) :: P
    integer(kind=kint), intent(in) :: list(:)
    character(len=HECMW_NAME_LEN), intent(out) :: name
    integer(kind=kint), intent(out) :: ig

    write( name, '(a,i0)' ) 'FSTR_INP_ELEMACT_', P%MESH%elem_group%n_grp + 1
    call append_new_group( P%MESH, 'elem_grp', name, size(list), list, ig )
  end subroutine fstr_setup_inp_append_elements

  !> Removes or adds from the step on the contact pairs of the slave and the master surfaces names(2*i-1:2*i)
  subroutine fstr_setup_inp_change_pairs( ctrl, P, n, names, is_remove )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P
    integer(kind=kint), intent(in) :: n
    character(len=HECMW_NAME_LEN), intent(in) :: names(:)
    logical, intent(in) :: is_remove

    integer(kind=kint) :: i, j, c
    character(len=HECMW_NAME_LEN) :: slave
    logical :: found

    if( .not. associated(P%STATE%contact_removed) ) then
      allocate( P%STATE%contact_removed(size(P%SOLID%step_ctrl), P%SOLID%n_contacts) )
      P%STATE%contact_removed(:,:) = .false.
    endif
    do i = 1, n, 2
      found = .false.
      do j = 1, P%MESH%contact_pair%n_pair
        if( P%MESH%contact_pair%slave_orisgrp_id(j) > 0 ) then
          slave = P%MESH%surf_group%grp_name( P%MESH%contact_pair%slave_orisgrp_id(j) )
        else
          slave = P%MESH%node_group%grp_name( P%MESH%contact_pair%slave_grp_id(j) )
        endif
        if( .not. hecmw_streqr( slave, names(i) ) ) cycle
        if( .not. hecmw_streqr( P%MESH%surf_group%grp_name( P%MESH%contact_pair%master_grp_id(j) ), names(i+1) ) ) cycle
        do c = 1, P%STATE%n_contact_pair
          if( P%SOLID%contacts(c)%pair_name /= P%MESH%contact_pair%name(j) ) cycle
          P%STATE%contact_removed(P%STATE%step:,c) = is_remove
          found = .true.
        enddo
      enddo
      if( .not. found ) call fstr_setup_inp_err_stop( ctrl, 'the contact pair of '//trim(names(i))//' and '// &
        trim(names(i+1))//' is not defined by *CONTACT PAIR' )
    enddo
  end subroutine fstr_setup_inp_change_pairs

  !-----------------------------------------------------------------------------!
  !> Read in *TRANSFORM                                                         !
  !-----------------------------------------------------------------------------!
  !> The dofs of *BOUNDARY and *CLOAD at the nodes of NSET are those of the local system, as !TRANSFORM of a cnt file.
  !> The data line is the coordinates of the points a and b of !TRANSFORM, 0 if omitted.
  !> A heat analysis has no vectors, and does not use the card.
  subroutine fstr_setup_inp_TRANSFORM( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode, itype
    character(len=HECMW_NAME_LEN) :: grp_name(1), type_name
    real(kind=kreal) :: a(3), b(3)
    logical :: given

    if( P%PARAM%solution_type == kstHEAT ) then
      call fstr_setup_inp_warn( ctrl, P, 'the local systems are not used in a heat analysis' )
      return
    endif
    if( P%STATE%step > 0 ) call fstr_setup_inp_err_stop( ctrl, 'in a step is not supported yet' )
    rcode = fstr_ctrl_get_param_ex( ctrl, 'NSET ', '# ', 1, 'S', grp_name(1) )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    call fstr_setup_inp_get_param( ctrl, 'TYPE', type_name, given )
    if( .not. given ) type_name = 'R'
    select case( type_name )
    case( 'R' )
      itype = 1
    case( 'C' )
      itype = 2
    case default
      call fstr_setup_inp_err_stop( ctrl, 'TYPE='//trim(type_name)//' is not supported yet' )
    end select
    if( fstr_ctrl_get_data_line_n( ctrl ) /= 1 ) call fstr_setup_inp_err_stop( ctrl, 'one data line is needed' )
    a(:) = 0.0d0
    b(:) = 0.0d0
    rcode = fstr_ctrl_get_data_ex( ctrl, 1, 'rrrrrr ', a(1), a(2), a(3), b(1), b(2), b(3) )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    call fstr_solid_append_transform( P%MESH, P%SOLID, '*TRANSFORM', 'NSET', grp_name, itype, a, b )
  end subroutine fstr_setup_inp_TRANSFORM

  !> Stops at a node of *TRANSFORM in *EQUATION. The equation has the dofs of the local system in the inp format, but
  !> FrontISTR takes them in the global system.
  subroutine fstr_setup_inp_check_transform( P )
    implicit none
    type(fstr_param_pack) :: P

    integer(kind=kint) :: i, j, ig
    logical, allocatable :: is_local(:)
    character(len=HECMW_MSG_LEN) :: msg

    if( P%SOLID%TRANSFORM_ngrp_tot == 0 .or. P%MESH%mpc%n_mpc == 0 ) return
    allocate( is_local(P%MESH%n_node) )
    is_local(:) = .false.
    do i = 1, P%SOLID%TRANSFORM_ngrp_tot
      ig = P%SOLID%TRANSFORM_ngrp_ID(i)
      do j = P%MESH%node_group%grp_index(ig-1) + 1, P%MESH%node_group%grp_index(ig)
        is_local( P%MESH%node_group%grp_item(j) ) = .true.
      enddo
    enddo
    do j = 1, P%MESH%mpc%mpc_index( P%MESH%mpc%n_mpc )
      i = P%MESH%mpc%mpc_item(j)
      if( .not. is_local(i) ) cycle
      write( msg, '(a,i0,a)' ) '### Error: *EQUATION : node ', P%MESH%global_node_ID(i), &
        ' has a local system of *TRANSFORM, which is not supported yet'
      call fstr_setup_util_err_stop( trim(msg) )
    enddo
  end subroutine fstr_setup_inp_check_transform

  !-----------------------------------------------------------------------------!
  !> Read in *INITIAL CONDITIONS                                                !
  !-----------------------------------------------------------------------------!
  !> hecmw1 reads the initial temperatures of TYPE=TEMPERATURE into the mesh, and FrontISTR uses them as given to every node.
  !> The initial conditions of TYPE=VELOCITY are counted here, one for each dof, and stored by fstr_setup_inp_INITIAL_VELOCITY.
  subroutine fstr_setup_inp_INITIAL_CONDITIONS( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode, n, is_input
    character(len=HECMW_NAME_LEN) :: type_name

    type_name = ' '
    rcode = fstr_ctrl_get_param_ex( ctrl, 'TYPE ', '# ', 0, 'S', type_name )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    if( type_name == 'VELOCITY' ) then
      is_input = 0
      rcode = fstr_ctrl_get_param_ex( ctrl, 'INPUT ', '# ', 0, 'E', is_input )
      if( is_input /= 0 ) call fstr_setup_inp_err_stop( ctrl, 'INPUT is not supported yet with TYPE=VELOCITY' )
      if( fstr_ctrl_get_data_line_n( ctrl ) > 0 ) P%STATE%initial_velocities = P%STATE%initial_velocities + P%MESH%n_dof
      return
    endif
    if( type_name /= 'TEMPERATURE' ) &
      call fstr_setup_inp_err_stop( ctrl, 'TYPE='//trim(type_name)//' is not supported yet' )

    n = 0
    if( P%MESH%hecmw_flag_initcon == 1 ) n = P%MESH%node_init_val_index(P%MESH%n_node)
    if( n /= P%MESH%n_node ) call fstr_setup_inp_err_stop( ctrl, 'the initial temperature must be given to all the nodes' )
  end subroutine fstr_setup_inp_INITIAL_CONDITIONS

  !> Read in *INITIAL CONDITIONS, TYPE=VELOCITY after fstr_setup_prepare. A data line is a node or a node set, the dof
  !> and the velocity. Each dof of the card is stored as an initial condition of !INITIAL_CONDITION, TYPE=VELOCITY of
  !> its own, since an initial condition has one dof at a node. The velocities are skipped with a warning without *DYNAMIC.
  subroutine fstr_setup_inp_INITIAL_VELOCITY( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode, n, i, j, k, d, inode
    character(len=HECMW_NAME_LEN) :: type_name, data_fmt
    character(len=HECMW_NAME_LEN), allocatable :: grp_names(:)
    integer(kind=kint), allocatable :: dofs(:), grp_ids(:)
    real(kind=kreal), allocatable :: vals(:)
    character(len=HECMW_MSG_LEN) :: msg

    type_name = ' '
    rcode = fstr_ctrl_get_param_ex( ctrl, 'TYPE ', '# ', 0, 'S', type_name )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    if( type_name /= 'VELOCITY' ) return
    if( P%PARAM%solution_type /= kstDYNAMIC .or. P%DYN%idx_resp == 2 ) then
      call fstr_setup_inp_warn( ctrl, P, 'TYPE=VELOCITY is skipped without *DYNAMIC' )
      return
    endif

    n = fstr_ctrl_get_data_line_n( ctrl )
    if( n == 0 ) return
    allocate( grp_names(n), dofs(n), vals(n), grp_ids(n) )
    write( data_fmt, '(a,i0,a)' ) 'S', HECMW_NAME_LEN, 'IR '
    rcode = fstr_ctrl_get_data_array_ex( ctrl, data_fmt, grp_names, dofs, vals )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    if( any( dofs < 1 .or. dofs > P%MESH%n_dof ) ) then
      write( msg, '(a,i0)' ) 'the dof must be from 1 to ', P%MESH%n_dof
      call fstr_setup_inp_err_stop( ctrl, trim(msg) )
    endif
    call node_grp_name_to_id_ex( P%MESH, '*INITIAL CONDITIONS', n, grp_names, grp_ids )

    k = P%STATE%initial_velocities
    P%STATE%initial_velocities = k + P%MESH%n_dof
    do d = 1, P%MESH%n_dof
      g_InitialCnd(k+d)%cond_name = 'velocity'
      allocate( g_InitialCnd(k+d)%intval(P%MESH%n_node), g_InitialCnd(k+d)%realval(P%MESH%n_node) )
      g_InitialCnd(k+d)%intval(:) = -1
      g_InitialCnd(k+d)%realval(:) = 0.0d0
    enddo
    do i = 1, n
      d = dofs(i)
      do j = P%MESH%node_group%grp_index(grp_ids(i)-1) + 1, P%MESH%node_group%grp_index(grp_ids(i))
        inode = P%MESH%node_group%grp_item(j)
        g_InitialCnd(k+d)%intval(inode) = d
        g_InitialCnd(k+d)%realval(inode) = vals(i)
      enddo
    enddo
  end subroutine fstr_setup_inp_INITIAL_VELOCITY

  !-----------------------------------------------------------------------------!
  !> Read in *ORIENTATION                                                       !
  !-----------------------------------------------------------------------------!
  !> A rectangular system made from the first data line as by !ORIENTATION of a cnt file: the point a on the local
  !> x axis, the point b in the local xy plane and the origin c, the global origin if omitted. The second data line
  !> rotates the system by the angle in degrees about its local axis, right-handed. Appended to g_LocalCoordSys
  !> in the first reading, so that *SOLID SECTION finds the orientations given after it.
  subroutine fstr_setup_inp_ORIENTATION( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode, n, axis, j, k
    character(len=HECMW_NAME_LEN) :: system, definition
    real(kind=kreal) :: angle, ej(3), ek(3)
    type(tLocalCoordSys) :: coordsys
    logical :: given

    call fstr_setup_inp_get_param( ctrl, 'SYSTEM', system, given )
    if( .not. given ) system = 'RECTANGULAR'
    if( system /= 'RECTANGULAR' ) call fstr_setup_inp_err_stop( ctrl, 'SYSTEM='//trim(system)//' is not supported yet' )
    call fstr_setup_inp_get_param( ctrl, 'DEFINITION', definition, given )
    if( .not. given ) definition = 'COORDINATES'
    if( definition /= 'COORDINATES' ) &
      call fstr_setup_inp_err_stop( ctrl, 'DEFINITION='//trim(definition)//' is not supported yet' )
    n = fstr_ctrl_get_data_line_n( ctrl )
    if( n > 2 ) call fstr_setup_inp_err_stop( ctrl, 'more than two data lines are not supported' )
    coordsys%node_ID(:) = 0
    if( fstr_get_ORIENTATION( ctrl, P%MESH, coordsys ) /= 0 ) call fstr_ctrl_err_stop

    if( n == 2 ) then
      angle = 0.0d0
      rcode = fstr_ctrl_get_data_ex( ctrl, 2, 'Ir ', axis, angle )
      if( rcode /= 0 ) call fstr_ctrl_err_stop
      if( axis < 1 .or. axis > 3 ) call fstr_setup_inp_err_stop( ctrl, 'the axis of the rotation must be 1, 2 or 3' )
      angle = angle / 180.0d0 * (4.0d0*datan(1.0d0))
      ! the axes j and k after the axis in the cyclic order
      j = mod( axis, 3 ) + 1
      k = mod( axis+1, 3 ) + 1
      ej(:) = coordsys%CoordSys(j,:)
      ek(:) = coordsys%CoordSys(k,:)
      coordsys%CoordSys(j,:) = cos(angle)*ej(:) + sin(angle)*ek(:)
      coordsys%CoordSys(k,:) = -sin(angle)*ej(:) + cos(angle)*ek(:)
    endif

    if( associated(g_LocalCoordSys) ) then
      if( any( g_LocalCoordSys(:)%sys_name == coordsys%sys_name ) ) &
        call fstr_setup_inp_err_stop( ctrl, 'NAME='//trim(coordsys%sys_name)//' is given twice' )
    endif
    n = fstr_setup_inp_append_system( coordsys )
  end subroutine fstr_setup_inp_ORIENTATION

  !> The number in g_LocalCoordSys of ORIENTATION= of the card at the current header of ctrl, or 0 without it
  integer(kind=kint) function fstr_setup_inp_orientation_id( ctrl )
    implicit none
    integer(kind=kint) :: ctrl

    integer(kind=kint) :: rcode, i
    character(len=HECMW_NAME_LEN) :: orien

    fstr_setup_inp_orientation_id = 0
    orien = ' '
    rcode = fstr_ctrl_get_param_ex( ctrl, 'ORIENTATION ', '# ', 0, 'S', orien )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    if( orien == ' ' ) return
    if( associated(g_LocalCoordSys) ) then
      do i = 1, size(g_LocalCoordSys)
        if( g_LocalCoordSys(i)%sys_name == orien ) fstr_setup_inp_orientation_id = i
      enddo
    endif
    if( fstr_setup_inp_orientation_id == 0 ) &
      call fstr_setup_inp_err_stop( ctrl, 'ORIENTATION='//trim(orien)//' is not given by *ORIENTATION' )
  end function fstr_setup_inp_orientation_id

  !> Read in *SOLID SECTION, whose section hecmw1 reads. The orientation of ORIENTATION= is given to the sections of
  !> the elements of ELSET, which are the section and those that hecmw1 split from it by the element types.
  subroutine fstr_setup_inp_SOLID_SECTION( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode, orien_id, egrp, i, j
    character(len=HECMW_NAME_LEN) :: elset

    orien_id = fstr_setup_inp_orientation_id( ctrl )
    if( orien_id == 0 ) return

    rcode = fstr_ctrl_get_param_ex( ctrl, 'ELSET ', '# ', 1, 'S', elset )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    egrp = get_grp_id( P%MESH, 'elem_grp', elset )
    if( egrp == 0 ) call fstr_setup_inp_err_stop( ctrl, 'ELSET='//trim(elset)//' is not found' )
    do j = P%MESH%elem_group%grp_index(egrp-1) + 1, P%MESH%elem_group%grp_index(egrp)
      i = P%MESH%elem_group%grp_item(j)
      P%MESH%section%sect_orien_ID( P%MESH%section_ID(i) ) = orien_id
    enddo
  end subroutine fstr_setup_inp_SOLID_SECTION

  !> Read in *SECTION as !SECTION of a cnt file, keeping the orientations of the sections, which !SECTION resets
  !> without ORIENTATION=. ORIENTATION= stops, since the orientation of a section is given by *SOLID SECTION.
  subroutine fstr_setup_inp_SECTION( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode, is_given
    integer(kind=kint), allocatable :: orien_id(:)

    is_given = 0
    rcode = fstr_ctrl_get_param_ex( ctrl, 'ORIENTATION ', '# ', 0, 'E', is_given )
    if( is_given /= 0 ) &
      call fstr_setup_inp_err_stop( ctrl, 'ORIENTATION is not supported in an inp file. Give it by *SOLID SECTION' )
    orien_id = P%MESH%section%sect_orien_ID
    call fstr_setup_SECTION( ctrl, P )
    P%MESH%section%sect_orien_ID(:) = orien_id(:)
  end subroutine fstr_setup_inp_SECTION

  !> P%STATE%cid is set to the material of the mesh with the name of this card, or to -1 for a material
  !> that hecmw1 skipped with a warning, or of a heat analysis, whose material cards are not read here
  subroutine fstr_setup_inp_MATERIAL( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: i
    character(len=HECMW_FILENAME_LEN) :: mName

    call fstr_setup_inp_combined_end( P )
    if( fstr_ctrl_get_MATERIAL( ctrl, mName ) /= 0 ) call fstr_ctrl_err_stop
    P%STATE%cid = -1
    if( P%PARAM%solution_type == kstHEAT ) return
    do i = 1, P%MESH%material%n_mat
      if( hecmw_streqr( P%MESH%material%mat_name(i), mName ) ) then
        P%STATE%cid = i
        exit
      endif
    end do
  end subroutine fstr_setup_inp_MATERIAL

  !> In the first reading, P%STATE%first_cid is set to the material of the first *MATERIAL, which may not be the first
  !> material of the mesh, since hecmw1 registers a material without *ELASTIC and the thermal cards after the others
  subroutine fstr_setup_inp_MATERIAL_first( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    call fstr_setup_inp_MATERIAL( ctrl, P )
    if( P%STATE%first_cid == 0 ) P%STATE%first_cid = P%STATE%cid
  end subroutine fstr_setup_inp_MATERIAL_first

  !-----------------------------------------------------------------------------!
  !> Read in *ELASTIC                                                           !
  !-----------------------------------------------------------------------------!
  !> Stored as !ELASTIC of a cnt file in the material of the last *MATERIAL: an isotropic material, and an
  !> orthotropic one of TYPE=ENGINEERING CONSTANTS. The stiffness of TYPE=ORTHOTROPIC is stored as it is, so that
  !> a table of it is interpolated in the stiffness. A table of temperatures is looked up at the
  !> temperatures of *TEMPERATURE in a static analysis, and at 0 otherwise, so that it stops with the temperatures
  !> that would not be used: *INITIAL CONDITIONS alone, and the temperatures in an eigen or a dynamic analysis.
  subroutine fstr_setup_inp_ELASTIC( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode, depends, cid, ipt, ncol
    character(len=HECMW_NAME_LEN) :: type_name
    real(kind=kreal), allocatable :: fval(:,:)
    logical :: given

    cid = P%STATE%cid
    if( cid <= 0 ) return
    if( isHyperelastic( P%SOLID%materials(cid)%mtype ) ) &
      call fstr_setup_inp_err_stop( ctrl, 'with *HYPERELASTIC in the material is not supported yet' )
    if( isElastoplastic( P%SOLID%materials(cid)%mtype ) ) &
      call fstr_setup_inp_err_stop( ctrl, 'must be before *PLASTIC in the material' )
    if( isCreep( P%SOLID%materials(cid)%mtype ) ) &
      call fstr_setup_inp_err_stop( ctrl, 'must be before *CREEP in the material' )
    if( isViscoelastic( P%SOLID%materials(cid)%mtype ) ) &
      call fstr_setup_inp_err_stop( ctrl, 'must be before *VISCOELASTIC in the material' )
    call fstr_setup_inp_get_param( ctrl, 'MODULI', type_name, given )  ! hecmw1 stops at the other values
    P%STATE%instantaneous = type_name == 'INSTANTANEOUS'
    call fstr_setup_inp_get_param( ctrl, 'TYPE', type_name, given )
    if( .not. given ) type_name = 'ISOTROPIC'
    select case( type_name )
    case( 'ISOTROPIC', 'ISO' )
      ipt = 1
      ncol = 2
    case( 'ENGINEERING CONSTANTS' )
      ipt = 2
      ncol = 9
    case( 'ORTHOTROPIC' )
      ipt = 4
      ncol = 9
    case default
      call fstr_setup_inp_err_stop( ctrl, 'TYPE='//trim(type_name)//' is not supported yet' )
    end select

    call fstr_setup_inp_material_table( ctrl, ncol, fval, depends )
    if( depends == 1 .and. P%MESH%hecmw_flag_initcon == 1 .and. P%SOLID%TEMP_ngrp_tot == 0 ) &
      call fstr_setup_inp_err_stop( ctrl, &
        'a table of temperatures with *INITIAL CONDITIONS and without *TEMPERATURE is not supported yet' )
    if( depends == 1 .and. P%PARAM%solution_type /= kstSTATIC .and. P%PARAM%solution_type /= kstSTATICEIGEN .and. &
        ( P%MESH%hecmw_flag_initcon == 1 .or. P%SOLID%TEMP_ngrp_tot > 0 ) ) &
      call fstr_setup_inp_err_stop( ctrl, 'a table of temperatures with the temperatures given is not supported yet' &
        //' in an eigen or a dynamic analysis' )

    rcode = fstr_ctrl_set_ELASTICITY( P%SOLID%materials(cid)%mtype, P%SOLID%materials(cid)%variables, &
      P%SOLID%materials(cid)%dict, ipt, depends, fval )
    if( rcode /= 0 ) call fstr_setup_inp_err_stop( ctrl, 'the data lines are not stored' )
  end subroutine fstr_setup_inp_ELASTIC

  !> Read in *DENSITY, whose first line hecmw1 reads into the material of the mesh. A table of temperatures of different
  !> densities stops with the temperatures given, since the density of the first line is used at any temperature.
  subroutine fstr_setup_inp_DENSITY( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode, n
    real(kind=kreal), allocatable :: rho(:), t(:)

    if( P%STATE%cid <= 0 ) return
    n = fstr_ctrl_get_data_line_n( ctrl )
    if( n < 2 .or. ( P%MESH%hecmw_flag_initcon /= 1 .and. P%SOLID%TEMP_ngrp_tot == 0 ) ) return
    allocate( rho(n), t(n) )
    t(:) = 0.d0
    rcode = fstr_ctrl_get_data_array_ex( ctrl, 'Rr ', rho, t )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    if( any( abs( rho(:) - rho(1) ) > 0.0d0 ) ) &
      call fstr_setup_inp_err_stop( ctrl, 'a table of temperatures with the temperatures given is not supported yet' )
  end subroutine fstr_setup_inp_DENSITY

  !> Reads the data lines of a material card of ncol constants, followed by the temperature, into fval as the
  !> stores of the cnt cards take them. A set of the constants and the temperature is on a line, or on two lines
  !> of 8 values and the rest for 9 constants, as hecmw1 reads them. One set is a constant independent of the
  !> temperature (depends = 0), and more sets are a table of temperatures (depends = 1), which must be in ascending
  !> order to be looked up.
  subroutine fstr_setup_inp_material_table( ctrl, ncol, fval, depends )
    implicit none
    integer(kind=kint) :: ctrl
    integer(kind=kint), intent(in) :: ncol
    real(kind=kreal), allocatable, intent(out) :: fval(:,:)
    integer(kind=kint), intent(out) :: depends

    integer(kind=kint) :: rcode, n, m, nl, k, i
    character(len=8) :: data_fmt
    character(len=256) :: extra
    real(kind=kreal) :: v(12)

    nl = 1
    if( ncol > 7 ) nl = 2
    n = fstr_ctrl_get_data_line_n( ctrl )
    if( mod( n, nl ) /= 0 ) &
      call fstr_setup_inp_err_stop( ctrl, 'a set of the constants must be on 2 lines, the first of 8 values' )
    n = n / nl
    depends = 0
    if( n > 1 ) depends = 1
    m = ncol + depends
    ! the last line of a set, with the temperature after the values from i+1
    i = 8*(nl-1)
    data_fmt = repeat( 'R', ncol-i )//'r '
    if( depends == 1 ) data_fmt = repeat( 'R', ncol-i+1 )//' '
    allocate( fval(m,n) )
    do k = 1, n
      v(:) = 0.d0
      if( nl == 2 ) then
        ! hecmw1 reads the values after the 8th of the first line into the set, and the second line as the next set
        extra = ' '
        rcode = fstr_ctrl_get_data_ex( ctrl, 2*k-1, 'RRRRRRRRs256 ', v(1), v(2), v(3), v(4), v(5), v(6), v(7), v(8), &
          extra )
        if( rcode /= 0 ) call fstr_ctrl_err_stop
        if( extra /= ' ' ) &
          call fstr_setup_inp_err_stop( ctrl, 'a set of the constants must be on 2 lines, the first of 8 values' )
      endif
      rcode = fstr_ctrl_get_data_ex( ctrl, nl*k, data_fmt, v(i+1), v(i+2), v(i+3), v(i+4) )
      if( rcode /= 0 ) call fstr_ctrl_err_stop
      fval(:,k) = v(1:m)
    enddo
    if( any( fval(m,2:n) <= fval(m,1:n-1) ) ) &
      call fstr_setup_inp_err_stop( ctrl, 'the temperatures of a table must be in ascending order' )
  end subroutine fstr_setup_inp_material_table

  !-----------------------------------------------------------------------------!
  !> Read in *EXPANSION                                                         !
  !-----------------------------------------------------------------------------!
  !> Stored as !EXPANSION_COEF of a cnt file in the material of the last *MATERIAL: an isotropic coefficient, and
  !> the coefficients of the material axes of TYPE=ORTHO. The thermal strain alpha(T) (T - Tref) - alpha(T0) (T0 - Tref)
  !> takes Tref of !REFTEMP, 0 in an inp file, for all the materials, and ZERO is Tref of the material. ZERO does not
  !> change the strain of a constant coefficient, and stops with a table of temperatures unless it is 0.
  subroutine fstr_setup_inp_EXPANSION( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode, depends, cid, ipt, ncol
    character(len=HECMW_NAME_LEN) :: type_name
    real(kind=kreal) :: zero
    real(kind=kreal), allocatable :: fval(:,:)

    cid = P%STATE%cid
    if( cid == 0 ) call fstr_setup_inp_err_stop( ctrl, 'given before *MATERIAL' )
    if( cid < 0 ) return
    type_name = 'ISO'
    rcode = fstr_ctrl_get_param_ex( ctrl, 'TYPE ', '# ', 0, 'S', type_name )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    select case( type_name )
    case( 'ISO' )
      ipt = 1
      ncol = 1
    case( 'ORTHO' )
      ipt = 2
      ncol = 3
    case default
      call fstr_setup_inp_err_stop( ctrl, 'TYPE='//trim(type_name)//' is not supported yet' )
    end select
    zero = 0.d0
    rcode = fstr_ctrl_get_param_ex( ctrl, 'ZERO ', '# ', 0, 'R', zero )
    if( rcode /= 0 ) call fstr_ctrl_err_stop

    call fstr_setup_inp_material_table( ctrl, ncol, fval, depends )
    if( depends == 1 .and. abs( zero ) > 0.d0 ) &
      call fstr_setup_inp_err_stop( ctrl, 'ZERO other than 0 with a table of temperatures is not supported yet' )
    rcode = fstr_ctrl_set_EXPANSION_COEFF( P%SOLID%materials(cid)%variables, P%SOLID%materials(cid)%dict, &
      ipt, depends, fval )
    if( rcode /= 0 ) call fstr_setup_inp_err_stop( ctrl, 'the data lines are not stored' )
  end subroutine fstr_setup_inp_EXPANSION

  !> Gives cid the material of the last *MATERIAL for a card of a nonlinear material, solved in a geometrically nonlinear
  !> static analysis (fstr_setup_inp), or 0 or less if the card is not stored. The card stops in an eigen analysis and
  !> with *DYNAMIC, since the results of these materials there are not checked. It also stops if the material is
  !> orthotropic, since it looks for *ELASTIC only in the isotropic constants.
  subroutine fstr_setup_inp_nonlinear_material( ctrl, P, cid )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P
    integer(kind=kint), intent(out) :: cid

    cid = P%STATE%cid
    if( P%PARAM%solution_type == kstHEAT ) return
    if( P%STATE%freq_response ) &
      call fstr_setup_inp_err_stop( ctrl, 'not supported yet in a file with *STEADY STATE DYNAMICS' )
    if( P%PARAM%solution_type == kstDYNAMIC ) &
      call fstr_setup_inp_err_stop( ctrl, 'not supported with *DYNAMIC yet' )
    if( P%PARAM%solution_type /= kstSTATIC .and. P%PARAM%solution_type /= kstSTATICEIGEN ) &
      call fstr_setup_inp_err_stop( ctrl, 'not supported in an eigen analysis yet' )
    if( cid <= 0 ) return
    if( P%SOLID%materials(cid)%mtype == MN_ORTHOELASTIC ) &
      call fstr_setup_inp_err_stop( ctrl, 'with an orthotropic *ELASTIC in the material is not supported yet' )
    if( isViscoelastic( P%SOLID%materials(cid)%mtype ) ) &
      call fstr_setup_inp_err_stop( ctrl, 'after *VISCOELASTIC in the material is not supported yet' )
  end subroutine fstr_setup_inp_nonlinear_material

  !-----------------------------------------------------------------------------!
  !> Read in *HYPERELASTIC                                                      !
  !-----------------------------------------------------------------------------!
  !> Stored as !HYPERELASTIC of a cnt file in the material of the last *MATERIAL, of the same potential: NEO HOOKE
  !> and REDUCED POLYNOMIAL of N=1 as NEOHOOKE, MOONEY-RIVLIN and POLYNOMIAL of N=1, the default, as MOONEY-RIVLIN,
  !> and ARRUDA-BOYCE. The other potentials stop in fstr_setup_inp_read_cards. N other than 1, a table of
  !> temperatures and D=0 of an incompressible material stop, as MOONEY-RIVLIN would drop the volumetric term.
  !> *ELASTIC in the same material stops, here or in fstr_setup_inp_ELASTIC, since either would replace the type.
  subroutine fstr_setup_inp_HYPERELASTIC( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode, cid, ipt, ncol, norder, depends, n, i
    character(len=256) :: names(20)
    real(kind=kreal), allocatable :: fval(:,:)
    type(tTable), pointer :: elastic
    logical :: ierr

    call fstr_setup_inp_nonlinear_material( ctrl, P, cid )
    if( cid <= 0 ) return
    call fetch_Table( MC_ISOELASTIC, P%SOLID%materials(cid)%dict, elastic, ierr )
    if( .not. ierr ) call fstr_setup_inp_err_stop( ctrl, 'with *ELASTIC in the material is not supported yet' )
    ipt = 2
    call fstr_setup_inp_param_names( ctrl, names, n )
    do i = 1, n
      select case( names(i) )
      case( 'NEO HOOKE', 'REDUCED POLYNOMIAL' )
        ipt = 1
      case( 'MOONEY-RIVLIN', 'POLYNOMIAL' )
        ipt = 2
      case( 'ARRUDA-BOYCE' )
        ipt = 3
      end select
    enddo
    norder = 1
    rcode = fstr_ctrl_get_param_ex( ctrl, 'N ', '# ', 0, 'I', norder )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    if( norder /= 1 ) call fstr_setup_inp_err_stop( ctrl, 'N other than 1 is not supported yet' )
    if( fstr_ctrl_get_data_line_n( ctrl ) > 1 ) &
      call fstr_setup_inp_err_stop( ctrl, 'a table of temperatures is not supported yet' )

    ncol = 3
    if( ipt == 1 ) ncol = 2
    call fstr_setup_inp_material_table( ctrl, ncol, fval, depends )
    if( size(fval,2) == 1 ) then
      if( .not. abs( fval(ncol,1) ) > 0.d0 ) &
        call fstr_setup_inp_err_stop( ctrl, 'D=0 of an incompressible material is not supported yet' )
    endif
    rcode = fstr_ctrl_set_HYPERELASTIC( P%SOLID%materials(cid)%mtype, P%SOLID%materials(cid)%dict, ipt, fval )
    if( rcode /= 0 ) call fstr_setup_inp_err_stop( ctrl, 'the data lines are not stored' )
  end subroutine fstr_setup_inp_HYPERELASTIC

  !> In the first reading, P%STATE%hyperelastic is set if a section refers to the material of the card. A material that
  !> no section refers to can also be in the mesh. The sections of the mesh are the same on all the ranks.
  subroutine fstr_setup_inp_HYPERELASTIC_first( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: i

    do i = 1, P%MESH%section%n_sect
      if( P%MESH%section%sect_mat_ID_item(i) == P%STATE%cid ) P%STATE%hyperelastic = .true.
    enddo
  end subroutine fstr_setup_inp_HYPERELASTIC_first

  !-----------------------------------------------------------------------------!
  !> Read in *PLASTIC                                                           !
  !-----------------------------------------------------------------------------!
  !> Stored as !PLASTIC of a cnt file of YIELD=MISES in the material of the last *MATERIAL, which must have *ELASTIC
  !> before it. HARDENING=ISOTROPIC, the default, is BILINEAR of one point and MULTILINEAR of
  !> more points, after whose last point the stress stays, or of the curves of a table of
  !> temperatures (fstr_setup_inp_hardening_curve). A curve of zero stresses is BILINEAR, the zero yield stress
  !> without hardening. HARDENING=KINEMATIC is KINEMATIC, the linear kinematic hardening C of the slope of a curve of
  !> one or two points from the yield stress, so that the uniaxial stress is the yield stress + C times the plastic
  !> strain. HARDENING=COMBINED is stored as KINEMATIC until *CYCLIC HARDENING, which must follow it.
  subroutine fstr_setup_inp_PLASTIC( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode, cid, hardening, n, nb, hipt, depends
    real(kind=kreal), allocatable :: curve(:,:), fval(:,:)
    type(tTable), pointer :: elastic
    logical :: ierr
    character(len=9), parameter :: hardening_names(4) = [ 'ISOTROPIC', 'KINEMATIC', 'COMBINED ', 'USER     ' ]

    call fstr_setup_inp_nonlinear_material( ctrl, P, cid )
    ! the eigen analysis takes the plastic tangent, and not the elastic stiffness of unloading
    if( P%PARAM%solution_type == kstSTATICEIGEN ) &
      call fstr_setup_inp_err_stop( ctrl, 'not supported yet with *FREQUENCY after *STATIC' )
    if( cid <= 0 ) return
    call fetch_Table( MC_ISOELASTIC, P%SOLID%materials(cid)%dict, elastic, ierr )
    if( ierr ) call fstr_setup_inp_err_stop( ctrl, 'needs *ELASTIC before it in the material' )
    if( isCreep( P%SOLID%materials(cid)%mtype ) ) &
      call fstr_setup_inp_err_stop( ctrl, 'must be before *CREEP in the material' )
    hardening = 1
    rcode = fstr_ctrl_get_param_ex( ctrl, 'HARDENING ', 'ISOTROPIC,KINEMATIC,COMBINED,USER ', 0, 'P', hardening )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    if( hardening == 4 ) call fstr_setup_inp_err_stop( ctrl, 'HARDENING=USER is not supported yet' )

    call fstr_setup_inp_hardening_curve( ctrl, curve, nb )
    n = size(curve,2)
    depends = 0
    if( nb > 1 ) depends = 1
    if( hardening == 1 ) then
      if( depends == 1 .and. P%MESH%hecmw_flag_initcon == 1 .and. P%SOLID%TEMP_ngrp_tot == 0 ) &
        call fstr_setup_inp_err_stop( ctrl, &
          'a table of temperatures with *INITIAL CONDITIONS and without *TEMPERATURE is not supported yet' )
      if( n == nb .and. depends == 0 .or. .not. any( abs( curve(1,:) ) > 0.d0 ) ) then
        hipt = 1
        allocate( fval(2,min(n,1)) )
        fval(:,:) = 0.d0
        fval(1,:) = curve(1,1:min(n,1))
      else
        hipt = 2
        allocate( fval(2+depends,n) )
        fval(:,:) = curve(1:2+depends,:)
      endif
    else
      if( depends == 1 ) call fstr_setup_inp_err_stop( ctrl, 'a table of temperatures with HARDENING='// &
        trim(hardening_names(hardening))//' is not supported yet' )
      if( n > 2 ) call fstr_setup_inp_err_stop( ctrl, 'more than two points with HARDENING='// &
        trim(hardening_names(hardening))//' are not supported yet' )
      hipt = 5
      allocate( fval(2,min(n,1)) )
      fval(:,:) = 0.d0
      fval(1,:) = curve(1,1:min(n,1))
      if( n == 2 ) fval(2,1) = ( curve(1,2) - curve(1,1) )/curve(2,2)
      if( hardening == 3 ) P%STATE%combined = fstr_ctrl_get_c_h_line_no( ctrl )
    endif
    rcode = fstr_ctrl_set_PLASTICITY( P%SOLID%materials(cid)%mtype, P%SOLID%materials(cid)%variables, &
      P%SOLID%materials(cid)%dict, 1, hipt, depends, fval )
    if( rcode /= 0 ) call fstr_setup_inp_err_stop( ctrl, 'the data lines are not stored' )
    P%SOLID%materials(cid)%nlgeom_flag = UPDATELAG
  end subroutine fstr_setup_inp_PLASTIC

  !-----------------------------------------------------------------------------!
  !> Read in *CYCLIC HARDENING                                                  !
  !-----------------------------------------------------------------------------!
  !> The isotropic hardening of *PLASTIC, HARDENING=COMBINED, which it must follow in the material. Stored with it as
  !> COMBINED of !PLASTIC of a cnt file, of the yield stress and the kinematic hardening C of *PLASTIC and the isotropic
  !> hardening H of the slope of this curve of one or two points, whose first stress must be the yield stress.
  subroutine fstr_setup_inp_CYCLIC_HARDENING( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode, cid, n, nb
    real(kind=kreal), allocatable :: curve(:,:)
    real(kind=kreal) :: fval(3,1)

    call fstr_setup_inp_nonlinear_material( ctrl, P, cid )
    if( cid <= 0 ) return
    if( P%STATE%combined == 0 ) &
      call fstr_setup_inp_err_stop( ctrl, 'needs *PLASTIC, HARDENING=COMBINED before it in the material' )
    call fstr_setup_inp_hardening_curve( ctrl, curve, nb )
    n = size(curve,2)
    if( nb > 1 ) call fstr_setup_inp_err_stop( ctrl, 'a table of temperatures is not supported yet' )
    if( n > 2 ) call fstr_setup_inp_err_stop( ctrl, 'more than two points are not supported yet' )
    if( n == 0 ) call fstr_setup_inp_err_stop( ctrl, 'a data line is required' )
    fval(1,1) = P%SOLID%materials(cid)%variables(M_PLCONST1)
    if( abs( curve(1,1) - fval(1,1) ) > 0.d0 ) &
      call fstr_setup_inp_err_stop( ctrl, 'the first stress must be the first stress of *PLASTIC' )
    fval(2,1) = 0.d0
    if( n == 2 ) fval(2,1) = ( curve(1,2) - curve(1,1) )/curve(2,2)
    fval(3,1) = P%SOLID%materials(cid)%variables(M_PLCONST3)
    rcode = fstr_ctrl_set_PLASTICITY( P%SOLID%materials(cid)%mtype, P%SOLID%materials(cid)%variables, &
      P%SOLID%materials(cid)%dict, 1, 6, 0, fval )
    if( rcode /= 0 ) call fstr_setup_inp_err_stop( ctrl, 'the data lines are not stored' )
    P%STATE%combined = 0
  end subroutine fstr_setup_inp_CYCLIC_HARDENING

  !-----------------------------------------------------------------------------!
  !> Read in *CREEP                                                             !
  !-----------------------------------------------------------------------------!
  !> Stored as !CREEP of a cnt file of TYPE=NORTON in the material of the last *MATERIAL, which must have *ELASTIC
  !> before it. The data lines are A, n and m of the creep strain rate A sigma^n t^m of the total
  !> time t, followed by the temperature of a table. LAW=NORTON and LAW=TIME are this law, and so is LAW=STRAIN of
  !> m = 0. LAW can be omitted only with m = 0, since the laws differ with the other m. The creep strain increases in
  !> the steps of *VISCO. Without *PLASTIC, the material is of the zero yield stress without hardening, and so is
  !> *PLASTIC of zero stresses before *CREEP. The other *PLASTIC stops, since a material is either plastic or of creep.
  subroutine fstr_setup_inp_CREEP( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode, cid, law, is_law, depends, mtype
    real(kind=kreal), allocatable :: fval(:,:)
    type(tTable), pointer :: elastic
    logical :: ierr

    call fstr_setup_inp_nonlinear_material( ctrl, P, cid )
    ! the stiffness of the material without a time increment has not been checked
    if( P%PARAM%solution_type == kstSTATICEIGEN ) &
      call fstr_setup_inp_err_stop( ctrl, 'not supported yet with *FREQUENCY after *STATIC' )
    if( cid <= 0 ) return
    call fetch_Table( MC_ISOELASTIC, P%SOLID%materials(cid)%dict, elastic, ierr )
    if( ierr ) call fstr_setup_inp_err_stop( ctrl, 'needs *ELASTIC before it in the material' )
    mtype = P%SOLID%materials(cid)%mtype
    if( isElastoplastic( mtype ) ) then
      if( getHardenType( mtype ) /= 0 .or. abs( P%SOLID%materials(cid)%variables(M_PLCONST1) ) > 0.d0 .or. &
          abs( P%SOLID%materials(cid)%variables(M_PLCONST2) ) > 0.d0 ) &
        call fstr_setup_inp_err_stop( ctrl, 'with *PLASTIC other than of zero stresses is not supported yet' )
    endif
    is_law = 0
    rcode = fstr_ctrl_get_param_ex( ctrl, 'LAW ', '# ', 0, 'E', is_law )
    law = 1
    rcode = fstr_ctrl_get_param_ex( ctrl, 'LAW ', 'NORTON,TIME,STRAIN,USER ', 0, 'P', law )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    if( law == 4 ) call fstr_setup_inp_err_stop( ctrl, 'LAW=USER is not supported yet' )

    call fstr_setup_inp_material_table( ctrl, 3, fval, depends )
    if( depends == 1 .and. P%MESH%hecmw_flag_initcon == 1 .and. P%SOLID%TEMP_ngrp_tot == 0 ) &
      call fstr_setup_inp_err_stop( ctrl, &
        'a table of temperatures with *INITIAL CONDITIONS and without *TEMPERATURE is not supported yet' )
    if( is_law == 0 .and. any( abs( fval(3,:) ) > 0.d0 ) ) &
      call fstr_setup_inp_err_stop( ctrl, 'm other than 0 needs LAW=NORTON or LAW=TIME' )
    if( law == 3 .and. any( abs( fval(3,:) ) > 0.d0 ) ) &
      call fstr_setup_inp_err_stop( ctrl, 'LAW=STRAIN with m other than 0 is not supported yet' )
    rcode = fstr_ctrl_set_VISCOPLASTICITY( P%SOLID%materials(cid)%mtype, P%SOLID%materials(cid)%dict, depends, fval )
    if( rcode /= 0 ) call fstr_setup_inp_err_stop( ctrl, 'the data lines are not stored' )
    P%SOLID%materials(cid)%nlgeom_flag = UPDATELAG
  end subroutine fstr_setup_inp_CREEP

  !-----------------------------------------------------------------------------!
  !> Read in *VISCOELASTIC                                                      !
  !-----------------------------------------------------------------------------!
  !> Stored as !VISCOELASTIC of a cnt file in the material of the last *MATERIAL, which must have an isotropic *ELASTIC
  !> before it. A data line of TIME=PRONY is the ratios g and k of the shear and the bulk moduli that relax to the
  !> instantaneous ones, and the relaxation time. k other than 0 stops, since FrontISTR relaxes only the shear modulus.
  !> *ELASTIC gives the moduli after a long time (MODULI=LONG TERM, the default) or the instantaneous ones, which
  !> FrontISTR takes. The instantaneous shear modulus is that after a long time divided by 1 - the sum of g, and the
  !> bulk modulus is the same. The stresses relax in the steps of *VISCO.
  subroutine fstr_setup_inp_VISCOELASTIC( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode, cid, n, i
    character(len=HECMW_NAME_LEN) :: time
    real(kind=kreal), allocatable :: g(:), k(:), tau(:), fval(:,:)
    real(kind=kreal) :: bulk, shear
    type(tTable), pointer :: moduli
    logical :: ierr, given

    call fstr_setup_inp_nonlinear_material( ctrl, P, cid )
    ! the stiffness of the material without a time increment has not been checked
    if( P%PARAM%solution_type == kstSTATICEIGEN ) &
      call fstr_setup_inp_err_stop( ctrl, 'not supported yet with *FREQUENCY after *STATIC' )
    if( cid <= 0 ) return
    call fetch_Table( MC_ISOELASTIC, P%SOLID%materials(cid)%dict, moduli, ierr )
    if( ierr ) call fstr_setup_inp_err_stop( ctrl, 'needs *ELASTIC before it in the material' )
    if( P%SOLID%materials(cid)%mtype /= ELASTIC ) &
      call fstr_setup_inp_err_stop( ctrl, 'with *PLASTIC or *CREEP in the material is not supported yet' )
    call fstr_setup_inp_get_param( ctrl, 'TIME', time, given )
    if( time /= 'PRONY' ) call fstr_setup_inp_err_stop( ctrl, 'only TIME=PRONY is supported yet' )

    n = fstr_ctrl_get_data_line_n( ctrl )
    if( n == 0 ) call fstr_setup_inp_err_stop( ctrl, 'a data line is required' )
    allocate( g(n), k(n), tau(n) )
    k(:) = 0.0d0
    rcode = fstr_ctrl_get_data_array_ex( ctrl, 'RrR ', g, k, tau )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    if( any( abs( k(:) ) > 0.0d0 ) ) &
      call fstr_setup_inp_err_stop( ctrl, 'the relaxation of the bulk modulus is not supported yet' )
    if( any( g(:) < 0.0d0 ) .or. sum( g ) >= 1.0d0 ) &
      call fstr_setup_inp_err_stop( ctrl, 'the ratios of the shear modulus must be 0 or more, and their sum less than 1' )
    if( any( tau(:) <= 0.0d0 ) ) call fstr_setup_inp_err_stop( ctrl, 'the relaxation times must be more than 0' )
    do i = 2, n
      if( any( abs( tau(1:i-1) - tau(i) ) <= 0.0d0 ) ) &  ! init_table needs a line for each of them
        call fstr_setup_inp_err_stop( ctrl, 'two data lines of the same relaxation time are not supported yet' )
    enddo

    if( .not. P%STATE%instantaneous ) then
      fval = moduli%tbval
      do i = 1, size(fval, 2)
        bulk = fval(1,i)/(3.0d0*(1.0d0 - 2.0d0*fval(2,i)))
        shear = fval(1,i)/(2.0d0*(1.0d0 + fval(2,i)))/(1.0d0 - sum( g ))
        fval(1,i) = 9.0d0*bulk*shear/(3.0d0*bulk + shear)
        fval(2,i) = (3.0d0*bulk - 2.0d0*shear)/(2.0d0*(3.0d0*bulk + shear))
      enddo
      rcode = fstr_ctrl_set_ELASTICITY( P%SOLID%materials(cid)%mtype, P%SOLID%materials(cid)%variables, &
        P%SOLID%materials(cid)%dict, 1, moduli%ndepends, fval )
      if( rcode /= 0 ) call fstr_setup_inp_err_stop( ctrl, 'the elastic constants are not stored' )
      deallocate( fval )
    endif
    allocate( fval(2,n) )
    fval(1,:) = g
    fval(2,:) = tau
    rcode = fstr_ctrl_set_VISCOELASTICITY( P%SOLID%materials(cid)%mtype, P%SOLID%materials(cid)%dict, 0, fval )
    if( rcode /= 0 ) call fstr_setup_inp_err_stop( ctrl, 'the data lines are not stored' )
  end subroutine fstr_setup_inp_VISCOELASTIC

  !> After the cards are read, checks the elements and the steps of the viscoelastic materials of the sections. Only the
  !> solid elements in 3D have the material. A step of *STATIC takes the instantaneous moduli for the total strains, not
  !> for their increments (Update_Stress3D), so that it would lose the relaxation of the steps of *VISCO before it.
  subroutine fstr_setup_inp_check_viscoelastic( P )
    implicit none
    type(fstr_param_pack) :: P

    integer(kind=kint) :: i, k
    logical :: found

    found = .false.
    do i = 1, P%MESH%section%n_sect
      found = found .or. isViscoelastic( P%SOLID%materials(P%MESH%section%sect_mat_ID_item(i))%mtype )
    enddo
    if( .not. found ) return
    do i = 1, P%MESH%n_elem
      if( hecmw_is_etype_link(P%MESH%elem_type(i)) .or. hecmw_is_etype_patch(P%MESH%elem_type(i)) ) cycle
      if( .not. isViscoelastic( P%SOLID%materials(P%MESH%section%sect_mat_ID_item(P%MESH%section_ID(i)))%mtype ) ) cycle
      if( .not. hecmw_is_etype_solid(P%MESH%elem_type(i)) .or. getSpaceDimension(P%MESH%elem_type(i)) /= 3 ) &
        call fstr_setup_util_err_stop( &
        '### Error: *VISCOELASTIC : the material is supported only in the solid elements in 3D yet' )
    enddo
    ! the relaxation of an element while it is removed has not been checked
    if( associated(P%STATE%elemact_removed) ) call fstr_setup_util_err_stop( &
      '### Error: *VISCOELASTIC : *MODEL CHANGE of elements in a file with the material is not supported yet' )
    if( .not. associated(P%SOLID%step_ctrl) ) return
    if( .not. any( P%SOLID%step_ctrl(:)%solution == stepVisco ) ) then
      if( P%MESH%my_rank == 0 ) write(*,'(a)') ' Warning: *VISCOELASTIC : the stresses do not relax, since they relax'// &
        ' only in a step of *VISCO'
      return
    endif
    do k = 2, size(P%SOLID%step_ctrl)
      if( P%SOLID%step_ctrl(k)%solution /= stepStatic ) cycle
      if( any( P%SOLID%step_ctrl(1:k-1)%solution == stepVisco ) ) call fstr_setup_util_err_stop( &
        '### Error: *VISCOELASTIC : a step of *STATIC after a step of *VISCO is not supported yet' )
    enddo
  end subroutine fstr_setup_inp_check_viscoelastic

  !> Stops if *PLASTIC, HARDENING=COMBINED of the material read last has no *CYCLIC HARDENING after it,
  !> at the next *MATERIAL and after the material cards are read
  subroutine fstr_setup_inp_combined_end( P )
    implicit none
    type(fstr_param_pack) :: P

    character(len=HECMW_MSG_LEN) :: s

    if( P%STATE%combined == 0 ) return
    write( s, '(a,i0,a)' ) '### Error: *PLASTIC (line:', P%STATE%combined, &
      ') : HARDENING=COMBINED needs *CYCLIC HARDENING after it in the material'
    call fstr_setup_util_err_stop( trim(s) )
  end subroutine fstr_setup_inp_combined_end

  !> Reads the data lines of *PLASTIC or *CYCLIC HARDENING into curve(1:3,:), the von Mises stress, the equivalent
  !> plastic strain and the temperature (0 if omitted), and gives nb the number of the curves, the blocks of the lines
  !> of a temperature. The plastic strains of each curve must be ascending from 0, and the temperatures of the curves
  !> ascending. More curves must have the same plastic strains, since the table needs a value at each
  !> plastic strain and temperature (init_table).
  subroutine fstr_setup_inp_hardening_curve( ctrl, curve, nb )
    implicit none
    integer(kind=kint) :: ctrl
    real(kind=kreal), allocatable, intent(out) :: curve(:,:)
    integer(kind=kint), intent(out) :: nb

    integer(kind=kint) :: rcode, n, np, i, first
    real(kind=kreal), allocatable :: s(:), e(:), t(:)

    n = fstr_ctrl_get_data_line_n( ctrl )
    allocate( s(n), e(n), t(n), curve(3,n) )
    t(:) = 0.d0
    if( n > 0 ) then
      rcode = fstr_ctrl_get_data_array_ex( ctrl, 'RRr ', s, e, t )
      if( rcode /= 0 ) call fstr_ctrl_err_stop
    endif
    curve(1,:) = s
    curve(2,:) = e
    curve(3,:) = t
    nb = 0
    if( n == 0 ) return
    nb = 1 + count( abs( t(2:n) - t(1:n-1) ) > 0.d0 )
    np = n / nb
    if( n /= np*nb ) &
      call fstr_setup_inp_err_stop( ctrl, 'the curves of a table of temperatures must have the same plastic strains' )
    do i = 1, nb
      first = (i-1)*np + 1
      if( any( abs( t(first:first+np-1) - t(first) ) > 0.d0 ) .or. any( abs( e(first:first+np-1) - e(1:np) ) > 0.d0 ) ) &
        call fstr_setup_inp_err_stop( ctrl, 'the curves of a table of temperatures must have the same plastic strains' )
      if( i == 1 ) cycle
      if( t(first) <= t(first-np) ) &
        call fstr_setup_inp_err_stop( ctrl, 'the temperatures of a table must be in ascending order' )
    enddo
    if( abs( e(1) ) > 0.d0 ) call fstr_setup_inp_err_stop( ctrl, 'the first plastic strain of a curve must be 0' )
    if( any( e(2:np) <= e(1:np-1) ) ) &
      call fstr_setup_inp_err_stop( ctrl, 'the plastic strains of a curve must be in ascending order' )
  end subroutine fstr_setup_inp_hardening_curve

  !> After the material cards are read, stops *PLASTIC, HARDENING=COMBINED of the last material without *CYCLIC HARDENING,
  !> and a shell or a beam section of a material other than an elastic one, which has not been checked with them
  subroutine fstr_setup_inp_materials_end( P )
    implicit none
    type(fstr_param_pack) :: P

    integer(kind=kint) :: i, cid

    call fstr_setup_inp_combined_end( P )
    do i = 1, P%MESH%section%n_sect
      if( P%MESH%section%sect_type(i) /= HECMW_SECT_TYPE_SHELL .and. &
          P%MESH%section%sect_type(i) /= HECMW_SECT_TYPE_BEAM ) cycle
      cid = P%MESH%section%sect_mat_ID_item(i)
      if( P%SOLID%materials(cid)%mtype /= ELASTIC ) call fstr_setup_util_err_stop( '### Error: material '// &
        trim(P%MESH%material%mat_name(cid))//' : a shell or a beam supports only *ELASTIC yet' )
    enddo
  end subroutine fstr_setup_inp_materials_end

  !-----------------------------------------------------------------------------!
  !> Read in *DAMPING                                                           !
  !-----------------------------------------------------------------------------!
  !> ALPHA and BETA (0 if omitted) are the mass and the stiffness proportional factors of the Rayleigh damping, stored
  !> as by !DAMPING in the material of the last *MATERIAL, as *ELASTIC and *EXPANSION are. The explicit integration
  !> stops at a damping other than 0, since it takes the mass proportional damping of !DYNAMIC only, not that of the
  !> materials. The card is skipped with a warning without *DYNAMIC.
  subroutine fstr_setup_inp_DAMPING( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode, is_structural, cid
    real(kind=kreal) :: alpha, beta

    is_structural = 0
    rcode = fstr_ctrl_get_param_ex( ctrl, 'STRUCTURAL ', '# ', 0, 'E', is_structural )
    if( is_structural /= 0 .and. P%PARAM%solution_type == kstDYNAMIC ) &
      call fstr_setup_inp_err_stop( ctrl, 'STRUCTURAL is not supported yet' )
    if( P%PARAM%solution_type /= kstDYNAMIC .or. P%DYN%idx_resp == 2 ) then
      call fstr_setup_inp_warn( ctrl, P, 'the damping is skipped without *DYNAMIC' )
      return
    endif
    alpha = 0.0d0
    rcode = fstr_ctrl_get_param_ex( ctrl, 'ALPHA ', '# ', 0, 'R', alpha )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    beta = 0.0d0
    rcode = fstr_ctrl_get_param_ex( ctrl, 'BETA ', '# ', 0, 'R', beta )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    if( P%DYN%idx_eqa == 11 .and. abs(alpha) + abs(beta) > 0.0d0 ) &
      call fstr_setup_inp_err_stop( ctrl, 'a damping other than 0 is not supported yet with EXPLICIT' )

    cid = P%STATE%cid
    if( cid == 0 ) call fstr_setup_inp_err_stop( ctrl, 'given before *MATERIAL' )
    if( cid < 0 ) return
    if( P%SOLID%materials(cid)%is_elem_Rayleigh_damping ) &
      call fstr_setup_inp_err_stop( ctrl, 'given twice in a material' )
    P%SOLID%materials(cid)%variables(M_DAMPING_RM) = alpha
    P%SOLID%materials(cid)%variables(M_DAMPING_RK) = beta
    P%SOLID%materials(cid)%is_elem_Rayleigh_damping = .true.
  end subroutine fstr_setup_inp_DAMPING

  !-----------------------------------------------------------------------------!
  !> Read in *SPRING                                                            !
  !-----------------------------------------------------------------------------!
  !> The springs of TYPE=SPRING1 between the nodes and the ground, whose nodes are the node group HECMW-SPRING1-<k>
  !> of the k-th *SPRING. They are stored as !SPRING of a cnt file, which resists the total displacement in the
  !> global axes, and are active in all the steps. The other types are read by fstr_setup_inp_SPRING_store.
  subroutine fstr_setup_inp_SPRING( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: dof(2)
    real(kind=kreal) :: coeff(1)
    character(len=HECMW_NAME_LEN) :: grp_name(1), amp, s
    logical :: given

    if( P%STATE%step > 0 ) call fstr_setup_inp_err_stop( ctrl, 'must be given before the first *STEP' )
    write( grp_name(1), '(a,i0)' ) 'HECMW-SPRING1-', P%STATE%slot%first
    if( get_grp_id( P%MESH, 'node_grp', grp_name(1) ) == 0 ) return

    call fstr_setup_inp_get_param( ctrl, 'ORIENTATION', s, given )
    if( given ) call fstr_setup_inp_err_stop( ctrl, 'ORIENTATION is not supported yet with TYPE=SPRING1' )
    call fstr_setup_inp_spring_data( ctrl, 1, P%MESH%n_dof, dof, coeff(1) )
    if( coeff(1) < 0.0d0 ) &
      call fstr_setup_inp_err_stop( ctrl, 'a negative constant is not supported yet with TYPE=SPRING1' )
    amp = ' '
    call fstr_solid_append_spring( P%MESH, P%SOLID, '*SPRING', 1, 0, amp, 1, grp_name, dof, coeff )
  end subroutine fstr_setup_inp_SPRING

  !> Read in *SPRING after fstr_setup_prepare, and store the constant in the material of the elements of two nodes,
  !> as !SPRING_A of a cnt file for TYPE=SPRINGA and as !SPRING_D for TYPE=SPRING2. The explicit integration does not
  !> take the springs between the nodes and the ground, and stops.
  subroutine fstr_setup_inp_SPRING_store( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode, cid, dof(2,1)
    real(kind=kreal) :: coeff(1)
    character(len=HECMW_NAME_LEN) :: grp_name

    write( grp_name, '(a,i0)' ) 'HECMW-SPRING1-', P%STATE%slot%first
    if( get_grp_id( P%MESH, 'node_grp', grp_name ) > 0 ) then
      if( P%PARAM%solution_type == kstDYNAMIC .and. P%DYN%idx_eqa == 11 ) &
        call fstr_setup_inp_err_stop( ctrl, 'TYPE=SPRING1 is not supported yet with EXPLICIT' )
      return
    endif
    call fstr_setup_inp_connector( ctrl, P, 'SPRING', cid, dof(:,1), coeff(1) )
    if( dof(1,1) == 0 ) then
      rcode = fstr_ctrl_set_SPRING_A( P%SOLID%materials(cid)%mtype, P%SOLID%materials(cid)%variables_i, &
        P%SOLID%materials(cid)%dict, coeff )
    else
      rcode = fstr_ctrl_set_SPRING_D( P%SOLID%materials(cid)%mtype, P%SOLID%materials(cid)%variables_i, &
        P%SOLID%materials(cid)%dict, dof, coeff )
    endif
    if( rcode /= 0 ) call fstr_setup_inp_err_stop( ctrl, 'the data lines are not stored' )
  end subroutine fstr_setup_inp_SPRING_store

  !-----------------------------------------------------------------------------!
  !> Read in *DASHPOT                                                           !
  !-----------------------------------------------------------------------------!
  !> Read after fstr_setup_prepare, and stored in the material of the elements of two nodes, as !DASHPOT_A of a cnt
  !> file for TYPE=DASHPOTA and as !DASHPOT_D for TYPE=DASHPOT2. The dashpots have no effect without *DYNAMIC, which
  !> is told with a warning, and the explicit integration, which does not take them, stops.
  subroutine fstr_setup_inp_DASHPOT( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode, cid, dof(2,1)
    real(kind=kreal) :: coeff(1)

    if( P%STATE%step > 0 ) call fstr_setup_inp_err_stop( ctrl, 'must be given before the first *STEP' )
    call fstr_setup_inp_connector( ctrl, P, 'DASHPOT', cid, dof(:,1), coeff(1) )
    if( P%PARAM%solution_type /= kstDYNAMIC ) then
      call fstr_setup_inp_warn( ctrl, P, 'the dashpots have no effect without *DYNAMIC' )
    else if( P%DYN%idx_eqa == 11 ) then
      call fstr_setup_inp_err_stop( ctrl, 'not supported yet with EXPLICIT' )
    endif
    if( dof(1,1) == 0 ) then
      rcode = fstr_ctrl_set_DASHPOT_A( P%SOLID%materials(cid)%mtype, P%SOLID%materials(cid)%variables_i, &
        P%SOLID%materials(cid)%dict, coeff )
    else
      rcode = fstr_ctrl_set_DASHPOT_D( P%SOLID%materials(cid)%mtype, P%SOLID%materials(cid)%variables_i, &
        P%SOLID%materials(cid)%dict, dof, coeff )
    endif
    if( rcode /= 0 ) call fstr_setup_inp_err_stop( ctrl, 'the data lines are not stored' )
  end subroutine fstr_setup_inp_DASHPOT

  !> Reads *SPRING or *DASHPOT, whose name is card, of the elements of two nodes. cid is the material that hecmw1 made
  !> for the k-th card, HECMW-<card>A-<k> of the elements along the line of the nodes or HECMW-<card>2-<k> of those
  !> between the dofs dof(1:2) of the nodes, which are 0 for the former. The axes of the dofs are those of
  !> ORIENTATION=, given to the section of the material.
  subroutine fstr_setup_inp_connector( ctrl, P, card, cid, dof, coeff )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P
    character(len=*), intent(in) :: card
    integer(kind=kint), intent(out) :: cid, dof(2)
    real(kind=kreal), intent(out) :: coeff

    integer(kind=kint) :: i, orien_id
    logical :: axial
    character(len=HECMW_NAME_LEN) :: axial_name, dof_name

    write( axial_name, '(a,a,a,i0)' ) 'HECMW-', card, 'A-', P%STATE%slot%first
    write( dof_name, '(a,a,a,i0)' ) 'HECMW-', card, '2-', P%STATE%slot%first
    cid = 0
    axial = .false.
    do i = 1, P%MESH%material%n_mat
      if( hecmw_streqr( P%MESH%material%mat_name(i), axial_name ) ) axial = .true.
      if( hecmw_streqr( P%MESH%material%mat_name(i), axial_name ) .or. &
          hecmw_streqr( P%MESH%material%mat_name(i), dof_name ) ) cid = i
    enddo
    if( cid == 0 ) &
      call fstr_setup_inp_err_stop( ctrl, 'the mesh does not have its elements. Partition the inp file again' )

    orien_id = fstr_setup_inp_orientation_id( ctrl )
    if( axial ) then
      if( orien_id > 0 ) &
        call fstr_setup_inp_err_stop( ctrl, 'ORIENTATION is not supported yet with TYPE='//card//'A' )
      dof(:) = 0
      call fstr_setup_inp_spring_data( ctrl, 0, 3, dof, coeff )
    else
      call fstr_setup_inp_spring_data( ctrl, 2, 3, dof, coeff )
      do i = 1, P%MESH%section%n_sect
        if( P%MESH%section%sect_mat_ID_item(i) == cid ) P%MESH%section%sect_orien_ID(i) = orien_id
      enddo
    endif
  end subroutine fstr_setup_inp_connector

  !> Reads the data lines of *SPRING or *DASHPOT: the line of the dofs dof(1:ndof), from 1 to max_dof, unless ndof is
  !> 0, and the line of the constant coeff
  subroutine fstr_setup_inp_spring_data( ctrl, ndof, max_dof, dof, coeff )
    implicit none
    integer(kind=kint) :: ctrl
    integer(kind=kint), intent(in) :: ndof, max_dof
    integer(kind=kint), intent(inout) :: dof(2)
    real(kind=kreal), intent(out) :: coeff

    integer(kind=kint) :: rcode, n, line, kind_of_line
    character(len=HECMW_MSG_LEN) :: msg

    n = min( ndof, 1 ) + 1
    if( fstr_ctrl_get_data_line_n( ctrl ) /= n ) then
      if( ndof == 0 ) call fstr_setup_inp_err_stop( ctrl, 'needs one data line, which is the constant' )
      call fstr_setup_inp_err_stop( ctrl, 'needs two data lines, which are the dof and the constant' )
    endif
    rcode = 0
    if( ndof == 1 ) rcode = fstr_ctrl_get_data_ex( ctrl, 1, 'I ', dof(1) )
    if( ndof == 2 ) rcode = fstr_ctrl_get_data_ex( ctrl, 1, 'II ', dof(1), dof(2) )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    if( any( dof(1:ndof) < 1 .or. dof(1:ndof) > max_dof ) ) then
      write( msg, '(a,i0)' ) 'the dof must be from 1 to ', max_dof
      call fstr_setup_inp_err_stop( ctrl, trim(msg) )
    endif
    rcode = fstr_ctrl_get_data_ex( ctrl, n, 'R ', coeff )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    if( fstr_ctrl_get_unread_data_line( ctrl, line, kind_of_line ) == 0 ) then
      write( msg, '(a,i0,a)' ) 'more values in the line ', line, ' are not supported yet'
      call fstr_setup_inp_err_stop( ctrl, trim(msg) )
    endif
  end subroutine fstr_setup_inp_spring_data

  !-----------------------------------------------------------------------------!
  !> Read in *CONTACT PAIR                                                      !
  !-----------------------------------------------------------------------------!
  !> INTERACTION and TYPE are required. NODE TO SURFACE and SURFACE TO SURFACE are solved as node-to-surface contact,
  !> and MORTAR, LINMORTAR and PGLINMORTAR by the mortar method of FrontISTR. MASSLESS of the explicit dynamics stops.
  subroutine fstr_setup_inp_CONTACT_PAIR( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    character(len=HECMW_NAME_LEN) :: s, small
    logical :: given

    if( P%STATE%step > 0 ) call fstr_setup_inp_err_stop( ctrl, 'must be given before the first *STEP' )
    call fstr_setup_inp_get_param( ctrl, 'INTERACTION', s, given )
    if( s == ' ' ) call fstr_setup_inp_err_stop( ctrl, 'INTERACTION is required' )
    call fstr_setup_inp_get_param( ctrl, 'TYPE', s, given )
    select case( s )
    case( 'NODE TO SURFACE', 'SURFACE TO SURFACE', 'MORTAR' )
    case( 'LINMORTAR', 'PGLINMORTAR' )
      call fstr_setup_inp_warn( ctrl, P, 'TYPE='//trim(s)//' is solved as TYPE=MORTAR' )
    case( ' ' )
      call fstr_setup_inp_err_stop( ctrl, 'TYPE is required' )
    case default
      call fstr_setup_inp_err_stop( ctrl, 'TYPE='//trim(s)//' is not supported yet' )
    end select
    call fstr_setup_inp_get_param( ctrl, 'SMALL SLIDING', small, given )
    if( given .and. s /= 'NODE TO SURFACE' ) call fstr_setup_inp_warn( ctrl, P, &
      'SMALL SLIDING is not used with TYPE='//trim(s)//', which is solved with the finite sliding' )
  end subroutine fstr_setup_inp_CONTACT_PAIR

  !> Read in *CONTACT PAIR after fstr_setup_prepare. The data line k of the cards in the file is the contact pair
  !> CONTACT<k> that hecmw1 made. The sliding is finite, and small with SMALL SLIDING of TYPE=NODE TO SURFACE, the only
  !> type it applies to in the inp format. FrontISTR's own CONTACTPARAM refers to *CONTACT_PARAM.
  subroutine fstr_setup_inp_CONTACT_PAIR_store( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: i, algtype, method
    character(len=HECMW_NAME_LEN) :: iprop, ctype, cparam, s
    logical :: given, small

    call fstr_setup_inp_get_param( ctrl, 'INTERACTION', iprop, given )
    call fstr_setup_inp_get_param( ctrl, 'TYPE', ctype, given )
    call fstr_setup_inp_get_param( ctrl, 'SMALL SLIDING', s, small )
    call fstr_setup_inp_get_param( ctrl, 'CONTACTPARAM', cparam, given )
    method = CONTACTN2S
    if( ctype /= 'NODE TO SURFACE' .and. ctype /= 'SURFACE TO SURFACE' ) method = CONTACTS2S
    algtype = CONTACTFSLID
    if( small .and. ctype == 'NODE TO SURFACE' ) algtype = CONTACTSSLID
    do i = P%STATE%slot%first, P%STATE%slot%last
      write( P%SOLID%contacts(i)%pair_name, '(a,i0)' ) 'CONTACT', i
      call fstr_setup_inp_pair( P%SOLID%contacts(i), algtype, method )
      P%STATE%contact_iprop(i) = iprop
      P%STATE%contact_cparam(i) = cparam
    enddo
  end subroutine fstr_setup_inp_CONTACT_PAIR_store

  !-----------------------------------------------------------------------------!
  !> Read in *TIE                                                               !
  !-----------------------------------------------------------------------------!
  !> The tie of two surfaces. The slave nodes are tied where they are, as with ADJUST=NO, while the inp format moves
  !> them onto the master surface by default. The nodes tied are found by DISTCLR_INIT of *CONTACT_PARAM.
  subroutine fstr_setup_inp_TIE( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    character(len=HECMW_NAME_LEN) :: s
    logical :: given

    if( P%STATE%step > 0 ) call fstr_setup_inp_err_stop( ctrl, 'must be given before the first *STEP' )
    call fstr_setup_inp_get_param( ctrl, 'ADJUST', s, given )
    if( s /= 'NO' ) call fstr_setup_inp_warn( ctrl, P, &
      'the slave nodes are not moved onto the master surface, and are tied where they are as with ADJUST=NO' )
    call fstr_setup_inp_get_param( ctrl, 'POSITION TOLERANCE', s, given )
    if( given ) call fstr_setup_inp_warn( ctrl, P, &
      'POSITION TOLERANCE is skipped. The nodes tied are found by DISTCLR_INIT of *CONTACT_PARAM' )
  end subroutine fstr_setup_inp_TIE

  !> Read in *TIE after fstr_setup_prepare. The data line is the contact pair of the name NAME that hecmw1 made,
  !> stored after those of *CONTACT PAIR. FrontISTR's own CONTACTPARAM refers to *CONTACT_PARAM.
  subroutine fstr_setup_inp_TIE_store( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode, i
    logical :: given

    i = P%STATE%n_contact_pair + P%STATE%slot%first
    rcode = fstr_ctrl_get_param_ex( ctrl, 'NAME ', '# ', 1, 'S', P%SOLID%contacts(i)%pair_name )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    call fstr_setup_inp_pair( P%SOLID%contacts(i), CONTACTTIED, CONTACTN2S )
    call fstr_setup_inp_get_param( ctrl, 'CONTACTPARAM', P%STATE%contact_cparam(i), given )
  end subroutine fstr_setup_inp_TIE_store

  !> Sets a contact pair of an inp file as !CONTACT without NPENALTY, TPENALTY and the values of the data lines does:
  !> a contact of group 1, which all the steps make active (fstr_setup_inp_contacts)
  subroutine fstr_setup_inp_pair( contact, algtype, method )
    implicit none
    type(tContact), intent(inout) :: contact
    integer(kind=kint), intent(in) :: algtype, method

    contact%ctype = 1
    contact%group = 1
    contact%algtype = algtype
    contact%method = method
    contact%fcoeff = 0.d0
    contact%nPenalty = 5.d0
    contact%tPenalty = 0.5d0
    if( algtype == CONTACTTIED ) contact%tPenalty = 1.d0
    contact%refStiff = 1.d0
    contact%damp_alpha = 0.d0
    contact%damp_gact = 0.d0
  end subroutine fstr_setup_inp_pair

  !-----------------------------------------------------------------------------!
  !> Read in *SURFACE INTERACTION                                               !
  !-----------------------------------------------------------------------------!
  !> Read after fstr_setup_prepare: the interaction property of the name NAME, whose block of the cards after it gives
  !> the pressure-overclosure and the friction. Its stiffnesses are per unit area, by default 50 times and a half of
  !> the first elastic constant of the first material for the normal and the tangential ones, as in the inp format.
  subroutine fstr_setup_inp_SURFACE_INTERACTION( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode, i, k

    if( P%STATE%step > 0 ) call fstr_setup_inp_err_stop( ctrl, 'must be given before the first *STEP' )
    k = P%STATE%slot%first
    rcode = fstr_ctrl_get_param_ex( ctrl, 'NAME ', '# ', 1, 'S', P%PARAM%intprop(k)%name )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    do i = 1, k-1
      if( P%PARAM%intprop(i)%name == P%PARAM%intprop(k)%name ) &
        call fstr_setup_inp_err_stop( ctrl, 'NAME='//trim(P%PARAM%intprop(k)%name)//' is defined twice' )
    enddo
    P%PARAM%intprop(k)%penalty_type = kcpABSOLUTE
    P%PARAM%intprop(k)%nPenalty = 50.d0*fstr_setup_inp_first_elastic( ctrl, P )
    P%PARAM%intprop(k)%tPenalty = 0.5d0*fstr_setup_inp_first_elastic( ctrl, P )
    P%STATE%ipid = k
  end subroutine fstr_setup_inp_SURFACE_INTERACTION

  !> The first elastic constant of the material of the first *MATERIAL, from which the default stiffnesses of the
  !> contact are taken. Stops if the material has none.
  real(kind=kreal) function fstr_setup_inp_first_elastic( ctrl, P )
    use mMaterial, only : M_YOUNGS
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    fstr_setup_inp_first_elastic = 0.d0
    if( P%STATE%first_cid > 0 ) fstr_setup_inp_first_elastic = P%SOLID%materials(P%STATE%first_cid)%variables(M_YOUNGS)
    if( .not. fstr_setup_inp_first_elastic > 0.d0 ) call fstr_setup_inp_err_stop( ctrl, &
      'the default stiffnesses of the contact need the elastic constant of the first *MATERIAL' )
  end function fstr_setup_inp_first_elastic

  !-----------------------------------------------------------------------------!
  !> Read in *SURFACE BEHAVIOR                                                  !
  !-----------------------------------------------------------------------------!
  !> FrontISTR has HARD, and no contact whose pressure is a function of the overclosure. LINEAR and TIED are solved by
  !> what is the nearest to them, with a warning after the second reading (fstr_setup_inp_contacts): LINEAR by the
  !> augmented Lagrangian with the penalty K, and TIED as *TIE. EXPONENTIAL and TABULAR stop.
  !> Read after fstr_setup_prepare, in the block of a *SURFACE INTERACTION, where the last one is used, as in the inp
  !> format. The data line of LINEAR is the slope K per unit area, 50 times the first elastic constant by default, the
  !> tension at large clearances and c0, which are skipped with a warning, since FrontISTR has no force out of contact.
  subroutine fstr_setup_inp_SURFACE_BEHAVIOR( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode, k
    real(kind=kreal) :: slope, tension, c0
    character(len=HECMW_NAME_LEN) :: s
    logical :: given

    k = fstr_setup_inp_current_intprop( ctrl, P )
    P%PARAM%intprop(k)%nPenalty = 50.d0*fstr_setup_inp_first_elastic( ctrl, P )
    call fstr_setup_inp_get_param( ctrl, 'PRESSURE-OVERCLOSURE', s, given )
    select case( s )
    case( 'HARD' )
      P%STATE%overclosure(k) = kpoHARD
    case( 'LINEAR' )
      P%STATE%overclosure(k) = kpoLINEAR
      slope = 0.d0
      tension = 0.d0
      c0 = 0.d0
      if( fstr_ctrl_get_data_line_n( ctrl ) > 0 ) then
        rcode = fstr_ctrl_get_data_ex( ctrl, 1, 'rrr ', slope, tension, c0 )
        if( rcode /= 0 ) call fstr_ctrl_err_stop
      endif
      if( slope < 0.d0 ) call fstr_setup_inp_err_stop( ctrl, 'the slope K must be positive' )
      if( slope > 0.d0 ) P%PARAM%intprop(k)%nPenalty = slope
      if( abs(tension) > 0.d0 .or. abs(c0) > 0.d0 ) call fstr_setup_inp_warn( ctrl, P, &
        'the tension at large clearances and c0 are skipped' )
    case( 'TIED' )
      P%STATE%overclosure(k) = kpoTIED
    case( ' ' )
      call fstr_setup_inp_err_stop( ctrl, 'PRESSURE-OVERCLOSURE is required' )
    case default
      call fstr_setup_inp_err_stop( ctrl, 'PRESSURE-OVERCLOSURE='//trim(s)//' is not supported yet' )
    end select
  end subroutine fstr_setup_inp_SURFACE_BEHAVIOR

  !-----------------------------------------------------------------------------!
  !> Read in *FRICTION                                                          !
  !-----------------------------------------------------------------------------!
  !> Read after fstr_setup_prepare, in the block of a *SURFACE INTERACTION, where the last one is used. The data line
  !> is the friction coefficient, 0 for no friction, and the stick slope per unit area, a half of the first elastic
  !> constant by default.
  subroutine fstr_setup_inp_FRICTION( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode, k
    real(kind=kreal) :: mu, lambda

    k = fstr_setup_inp_current_intprop( ctrl, P )
    if( fstr_ctrl_get_data_line_n( ctrl ) == 0 ) &
      call fstr_setup_inp_err_stop( ctrl, 'a data line of the friction coefficient is required' )
    mu = 0.d0
    lambda = 0.d0
    rcode = fstr_ctrl_get_data_ex( ctrl, 1, 'Rr ', mu, lambda )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    if( mu < 0.d0 ) call fstr_setup_inp_err_stop( ctrl, 'the friction coefficient must not be negative' )
    if( lambda < 0.d0 ) call fstr_setup_inp_err_stop( ctrl, 'the stick slope must be positive' )
    P%PARAM%intprop(k)%fcoeff = mu
    P%PARAM%intprop(k)%tPenalty = 0.5d0*fstr_setup_inp_first_elastic( ctrl, P )
    if( lambda > 0.d0 ) P%PARAM%intprop(k)%tPenalty = lambda
  end subroutine fstr_setup_inp_FRICTION

  !> Interaction property of the *SURFACE INTERACTION whose block the card at the current header of ctrl is in
  integer(kind=kint) function fstr_setup_inp_current_intprop( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    if( P%STATE%ipid == 0 ) call fstr_setup_inp_err_stop( ctrl, &
      'given outside the block of a *SURFACE INTERACTION; put it right after *SURFACE INTERACTION' )
    fstr_setup_inp_current_intprop = P%STATE%ipid
  end function fstr_setup_inp_current_intprop

  !> Value of the parameter name of the card at the current header of ctrl, blank if it has none, and if the parameter
  !> is given. The names and the values of the parameters of the inp format can have more than one word, as
  !> SMALL SLIDING and TYPE=SURFACE TO SURFACE, so both are compared in fstr_setup_inp_words.
  subroutine fstr_setup_inp_get_param( ctrl, name, value, given )
    implicit none
    integer(kind=kint) :: ctrl
    character(len=*), intent(in) :: name
    character(len=*), intent(out) :: value
    logical, intent(out) :: given

    integer(kind=kint) :: rcode, comma, i
    character(len=256) :: header, param, param_name

    value = ' '
    given = .false.
    rcode = fstr_ctrl_get_line( ctrl, fstr_ctrl_get_c_h_pos(ctrl), header, len(header) )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    comma = index( header, ',' )
    do while( comma > 0 )
      header = header(comma+1:)
      comma = index( header, ',' )
      param = header
      if( comma > 0 ) param = header(:comma-1)
      call fstr_setup_inp_words( param )
      i = index( param, '=' )
      if( i == 0 ) i = len_trim(param) + 1
      param_name = param(:i-1)
      call fstr_setup_inp_param_spaces( param_name )
      if( param_name /= name ) cycle
      given = .true.
      if( i < len_trim(param) ) value = param(i+1:)
      return
    enddo
  end subroutine fstr_setup_inp_get_param

  !> s in upper case without the blanks at the ends and around '=', and with one space between the words
  subroutine fstr_setup_inp_words( s )
    implicit none
    character(len=*), intent(inout) :: s

    character(len=len(s)) :: t
    integer(kind=kint) :: i, n, c
    logical :: blank

    t = ' '
    n = 0
    blank = .false.
    do i = 1, len_trim(s)
      if( s(i:i) == ' ' .or. s(i:i) == achar(9) ) then
        blank = .true.
        cycle
      endif
      if( blank .and. n > 0 .and. s(i:i) /= '=' ) then
        if( t(n:n) /= '=' ) then
          n = n + 1
          t(n:n) = ' '
        endif
      endif
      blank = .false.
      c = iachar( s(i:i) )
      if( c >= iachar('a') .and. c <= iachar('z') ) c = c - iachar('a') + iachar('A')
      n = n + 1
      t(n:n) = achar( c )
    enddo
    s = t
  end subroutine fstr_setup_inp_words

  !> The entries names(1:n) of the data line i of the card at the current header of ctrl, in upper case. Stops if the
  !> line has more entries than names.
  subroutine fstr_setup_inp_line_names( ctrl, i, names, n )
    implicit none
    integer(kind=kint) :: ctrl
    integer(kind=kint), intent(in) :: i
    character(len=HECMW_NAME_LEN), intent(out) :: names(:)
    integer(kind=kint), intent(out) :: n

    integer(kind=kint) :: rcode, comma
    character(len=256) :: line, entry

    names(:) = ' '
    n = 0
    rcode = fstr_ctrl_get_line( ctrl, fstr_ctrl_get_c_h_pos(ctrl) + i, line, len(line) )
    if( rcode /= 0 ) call fstr_ctrl_err_stop
    do while( len_trim(line) > 0 )
      comma = index( line, ',' )
      if( comma == 0 ) comma = len_trim(line) + 1
      entry = line(:comma-1)
      line = line(comma+1:)
      call fstr_setup_inp_words( entry )
      if( entry == ' ' ) cycle
      if( n == size(names) ) call fstr_setup_inp_err_stop( ctrl, 'a data line has too many entries' )
      n = n + 1
      names(n) = entry
    enddo
  end subroutine fstr_setup_inp_line_names

  !-----------------------------------------------------------------------------!
  !> Read in *WRITE                                                             !
  !-----------------------------------------------------------------------------!
  !> The same as !WRITE of a cnt file without VISUAL, since the visualization is set by !VISUAL of a cnt file.
  subroutine fstr_setup_inp_WRITE( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    character(len=HECMW_NAME_LEN) :: s
    logical :: given

    call fstr_setup_WRITE_flags( ctrl, P )
    if( P%PARAM%fg_visual == kON ) call fstr_setup_inp_err_stop( ctrl, 'VISUAL is not supported in an inp file yet' )
    call fstr_setup_inp_get_param( ctrl, 'FREQUENCY', s, given )
    if( given .and. s /= '1' .and. P%STATE%freq_response ) call fstr_setup_inp_warn( ctrl, P, &
      'FREQUENCY is skipped. The results of all the points of the frequency response are written' )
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

  !> Read in *TIME POINTS as !TIME_POINTS of a cnt file. The data lines are the times, up to 8 on a line, or the start,
  !> the end and the interval of the times of GENERATE.
  subroutine fstr_setup_inp_TIME_POINTS( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    real(kind=kreal), parameter :: blank = -huge(1.0d0)
    type(time_points), pointer :: tp
    integer(kind=kint) :: rcode, n, i, j, first
    character(len=HECMW_NAME_LEN) :: s
    character(len=256) :: extra
    real(kind=kreal) :: v(8)
    real(kind=kreal), allocatable :: t(:)
    logical :: given, is_generate

    tp => P%PARAM%timepoints(P%STATE%slot%first)
    call fstr_setup_inp_get_param( ctrl, 'NAME', s, given )
    if( s == ' ' ) call fstr_setup_inp_err_stop( ctrl, 'NAME is required' )
    tp%name = s
    call fstr_setup_inp_get_param( ctrl, 'TIME', s, given )
    select case( s )
    case( ' ', 'STEP TIME' )
      tp%range_type = tprSTEP
    case( 'TOTAL TIME', 'TOTALTIME' )
      tp%range_type = tprTOTAL
    case default
      call fstr_setup_inp_err_stop( ctrl, 'TIME='//trim(s)//' is not supported yet' )
    end select
    call fstr_setup_inp_get_param( ctrl, 'GENERATE', s, is_generate )

    allocate( t(0) )
    do i = 1, fstr_ctrl_get_data_line_n( ctrl )
      v(:) = blank
      extra = ' '
      rcode = fstr_ctrl_get_data_ex( ctrl, i, 'rrrrrrrrs256 ', v(1), v(2), v(3), v(4), v(5), v(6), v(7), v(8), extra )
      if( rcode /= 0 ) call fstr_ctrl_err_stop
      if( extra /= ' ' ) call fstr_setup_inp_err_stop( ctrl, 'more than 8 times on a line are not supported yet' )
      if( is_generate ) then
        if( any( v(1:3) <= blank ) .or. v(3) <= 0.0d0 .or. v(2) < v(1) ) call fstr_setup_inp_err_stop( ctrl, &
          'a line of GENERATE must be the start, the end not before it, and an interval more than 0' )
        first = 0
        if( size(t) > 0 ) then  ! the start of a line may be the end of the line before it
          if( abs( t(size(t)) - v(1) ) <= 1.0d-6*v(3) ) first = 1
        endif
        t = [ t, ( v(1) + dble(j)*v(3), j = first, int( (v(2) - v(1))/v(3) + 1.0d-6 ) ) ]
      else
        t = [ t, pack( v, v > blank ) ]
      endif
    enddo
    n = size(t)
    if( n == 0 ) call fstr_setup_inp_err_stop( ctrl, 'a data line is required' )
    if( any( t(2:n) <= t(1:n-1) ) ) call fstr_setup_inp_err_stop( ctrl, 'the times must be in ascending order' )
    tp%n_points = n
    allocate( tp%points(n) )
    tp%points(:) = t
  end subroutine fstr_setup_inp_TIME_POINTS

  !> FREQUENCY and TIME POINTS of an output request. FrontISTR has one result file, which is written every FREQUENCY
  !> increments, at the time points, and at the end of each step. It takes the shortest interval of the requests of the
  !> step, 1 of a request without the two parameters, so that no result asked for is missing. *NODE OUTPUT, *ELEMENT
  !> OUTPUT and *CONTACT OUTPUT without them have those of *OUTPUT before them. A request of FREQUENCY=0 writes nothing.
  subroutine fstr_setup_inp_output_interval( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: rcode, k, i, n, id
    character(len=HECMW_NAME_LEN) :: name, header_name
    logical :: has_interval, has_points

    call fstr_setup_inp_get_param( ctrl, 'FREQUENCY', name, has_interval )
    call fstr_setup_inp_get_param( ctrl, 'TIME POINTS', name, has_points )
    rcode = fstr_ctrl_get_c_h_name_inp( ctrl, header_name, HECMW_NAME_LEN )
    if( .not. has_interval .and. .not. has_points .and. index( header_name, 'OUTPUT' ) > 2 ) return
    n = 1
    if( has_points ) n = huge(n)
    if( has_interval ) then
      rcode = fstr_ctrl_get_param_ex( ctrl, 'FREQUENCY ', '# ', 0, 'I', n )
      if( rcode /= 0 ) call fstr_ctrl_err_stop
      if( n < 1 ) return
    endif
    id = 0
    if( has_points .and. associated(P%PARAM%timepoints) ) then
      do i = 1, size(P%PARAM%timepoints)
        if( hecmw_streqr( P%PARAM%timepoints(i)%name, name ) ) id = i
      enddo
    endif
    if( has_points .and. id == 0 ) &
      call fstr_setup_inp_err_stop( ctrl, 'TIME POINTS='//trim(name)//' needs *TIME POINTS of the name before it' )

    k = max( P%STATE%step, 1 )
    if( P%STATE%output_interval(k) == 0 ) then
      P%STATE%output_interval(k) = n
      P%STATE%output_points(k) = id
      return
    endif
    if( P%STATE%output_interval(k) /= n ) call fstr_setup_inp_warn( ctrl, P, &
      'the interval of the output differs from the one before it in the step. The shortest one is used' )
    P%STATE%output_interval(k) = min( P%STATE%output_interval(k), n )
    if( P%STATE%output_points(k) == 0 ) P%STATE%output_points(k) = id
    if( id > 0 .and. P%STATE%output_points(k) /= id ) call fstr_setup_inp_warn( ctrl, P, &
      'TIME POINTS='//trim(name)//' is not used, since a step has only the first *TIME POINTS given in it' )
  end subroutine fstr_setup_inp_output_interval

  !> After the cards are read, gives the time points to the steps, and the interval to the result file unless *WRITE of
  !> FrontISTR gives it. A step without an output request has those of the step before it. FrontISTR has one interval of
  !> the analysis, counted over the steps, and one *TIME POINTS of a heat analysis. The time points need automatic
  !> increments, which are cut at them.
  subroutine fstr_setup_inp_output_end( P, has_write )
    implicit none
    type(fstr_param_pack) :: P
    logical, intent(in) :: has_write

    integer(kind=kint) :: n, k
    logical :: is_heat, is_fixed

    is_heat = P%PARAM%solution_type == kstHEAT
    n = 0
    if( is_heat ) then
      n = P%HEAT%STEPtot
    else if( associated(P%SOLID%step_ctrl) ) then
      n = size(P%SOLID%step_ctrl)
    endif
    if( P%STATE%output_interval(1) == 0 ) P%STATE%output_interval(1) = 1
    do k = 2, n
      if( P%STATE%output_interval(k) > 0 ) cycle
      P%STATE%output_interval(k) = P%STATE%output_interval(k-1)
      P%STATE%output_points(k) = P%STATE%output_points(k-1)
    enddo
    do k = 1, n
      if( P%STATE%output_points(k) == 0 ) cycle
      if( is_heat ) then
        is_fixed = P%HEAT%STEP_DELMIN(k) <= 0.0d0
      else
        is_fixed = P%SOLID%step_ctrl(k)%inc_type == stepFixedInc
      endif
      if( is_fixed ) then
        P%STATE%output_points(k) = 0
        P%STATE%output_interval(k) = 1
        if( P%MESH%my_rank == 0 ) write(*,'(a,i0,a)') ' Warning: *TIME POINTS is not used in step ', k, &
          ', whose increments are fixed. The results of all the increments are written'
      else if( is_heat ) then
        if( P%HEAT%timepoint_id == 0 ) P%HEAT%timepoint_id = P%STATE%output_points(k)
      else
        P%SOLID%step_ctrl(k)%timepoint_id = P%STATE%output_points(k)
      endif
    enddo
    if( n > 0 .and. P%MESH%my_rank == 0 ) then
      if( is_heat ) then
        if( P%HEAT%timepoint_id > 0 .and. &
            any( P%HEAT%STEP_DELMIN(1:n) > 0.0d0 .and. P%STATE%output_points(1:n) /= P%HEAT%timepoint_id ) ) &
          write(*,'(a)') ' Warning: *TIME POINTS '//trim(P%PARAM%timepoints(P%HEAT%timepoint_id)%name)// &
          ' is used in all the steps of automatic increments, since a heat analysis has only one'
      endif
      if( .not. has_write .and. any( P%STATE%output_interval(1:n) /= P%STATE%output_interval(1) ) ) write(*,'(a)') &
        ' Warning: the intervals of the output differ between the steps. The shortest one is used in all the steps'
    endif
    if( n > 0 .and. .not. has_write ) P%SOLID%output_ctrl(3)%frequency = minval( P%STATE%output_interval(1:n) )
    deallocate( P%STATE%output_interval, P%STATE%output_points )
  end subroutine fstr_setup_inp_output_end

  !-----------------------------------------------------------------------------!
  !> Read in *RESTART                                                           !
  !-----------------------------------------------------------------------------!
  !> The writing is skipped with a warning. READ stops, since it gives the state at the start of the analysis.
  subroutine fstr_setup_inp_RESTART( ctrl, P )
    implicit none
    integer(kind=kint) :: ctrl
    type(fstr_param_pack) :: P

    integer(kind=kint) :: n, j
    character(len=256) :: names(20)

    call fstr_setup_inp_param_names( ctrl, names, n )
    do j = 1, n
      if( names(j) == 'READ' ) call fstr_setup_inp_err_stop( ctrl, 'READ is not supported yet' )
    enddo
    call fstr_setup_inp_skipped( ctrl, P )
  end subroutine fstr_setup_inp_RESTART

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
  !> the step it starts in and the step it stops in, and that of each !CLOAD and !DLOAD entry to the pair of the step
  !> it starts in and the step it is removed in, which fstr_setup_inp_steps takes back. The entries of the model data
  !> start in the first step, and are in the group 1 without *STEP. The !VELOCITY and !ACCELERATION entries
  !> are active from the step they start in to the end.
  subroutine fstr_setup_inp_groups( P, nstep )
    implicit none
    type(fstr_param_pack) :: P
    integer(kind=kint), intent(in) :: nstep

    integer(kind=kint) :: e, s, last

    do e = 1, P%SOLID%VELOCITY_ngrp_tot
      P%SOLID%VELOCITY_ngrp_GRPID(e) = fstr_setup_inp_group_id( max( P%SOLID%VELOCITY_ngrp_GRPID(e), 1 ), &
        nstep + 1, max( nstep, 1 ) )
    enddo
    do e = 1, P%SOLID%ACCELERATION_ngrp_tot
      P%SOLID%ACCELERATION_ngrp_GRPID(e) = fstr_setup_inp_group_id( max( P%SOLID%ACCELERATION_ngrp_GRPID(e), 1 ), &
        nstep + 1, max( nstep, 1 ) )
    enddo
    if( nstep == 0 ) then
      do e = 1, P%SOLID%BOUNDARY_ngrp_tot
        P%SOLID%BOUNDARY_ngrp_GRPID(e) = max( P%SOLID%BOUNDARY_ngrp_GRPID(e), 1 )
      enddo
      if( associated(P%STATE%boundary_end) ) deallocate( P%STATE%boundary_end )
      if( associated(P%STATE%cload_end) ) deallocate( P%STATE%cload_end )
      if( associated(P%STATE%dload_end) ) deallocate( P%STATE%dload_end )
      return
    endif
    call fstr_setup_inp_replace( P )

    do e = 1, P%SOLID%BOUNDARY_ngrp_tot
      s = max( P%SOLID%BOUNDARY_ngrp_GRPID(e), 1 )
      last = P%STATE%boundary_end(e)
      if( last == 0 ) last = nstep + 1
      P%SOLID%BOUNDARY_ngrp_GRPID(e) = fstr_setup_inp_group_id( s, last, nstep )
    enddo
    do e = 1, P%SOLID%CLOAD_ngrp_tot
      P%SOLID%CLOAD_ngrp_GRPID(e) = fstr_setup_inp_load_group_id( P%SOLID%CLOAD_ngrp_GRPID(e), P%STATE%cload_end(e), nstep )
    enddo
    do e = 1, P%SOLID%DLOAD_ngrp_tot
      P%SOLID%DLOAD_ngrp_GRPID(e) = fstr_setup_inp_load_group_id( P%SOLID%DLOAD_ngrp_GRPID(e), P%STATE%dload_end(e), nstep )
    enddo
    if( associated(P%STATE%boundary_end) ) deallocate( P%STATE%boundary_end )
    if( associated(P%STATE%cload_end) ) deallocate( P%STATE%cload_end )
    if( associated(P%STATE%dload_end) ) deallocate( P%STATE%dload_end )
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

  !> The group (GRPID) of a load starting in the step first and removed in the step last, or active to the end if last
  !> is 0, of nstep steps. The group of a load not removed is the step first. The last of a load replaced at the start
  !> of a step is minus the step, which is put after the nstep steps.
  integer(kind=kint) function fstr_setup_inp_load_group_id( first, last, nstep )
    implicit none
    integer(kind=kint), intent(in) :: first, last, nstep

    fstr_setup_inp_load_group_id = last*nstep + first
    if( last < 0 ) fstr_setup_inp_load_group_id = (nstep - last)*nstep + first
  end function fstr_setup_inp_load_group_id

  !> Replaces the amplitudes of the conditions of an inp file of more than one step by those of the total time: an
  !> amplitude is taken in the step the condition is given in, its value at the end of the step is kept in the later
  !> steps, and it decreases linearly to zero in the step the load is removed in, as in the inp format. FrontISTR would
  !> take an amplitude of the step time from its start again in every step in which the condition is active, without
  !> the decrease of LoadRemoved. An amplitude of *BOUNDARY is of the first step (fstr_setup_inp_BOUNDARY), also if
  !> fstr_setup_inp_replace_boundary makes the entry start in a later step.
  subroutine fstr_setup_inp_total_amplitudes( P )
    implicit none
    type(fstr_param_pack) :: P

    integer(kind=kint) :: nstep, k, e, last, n_made
    integer(kind=kint), allocatable :: made(:,:)
    real(kind=kreal), allocatable :: start(:)

    nstep = size(P%SOLID%step_ctrl)
    if( nstep < 2 ) return
    allocate( start(nstep+1) )
    start(1) = 0.0d0
    do k = 1, nstep
      start(k+1) = start(k) + P%SOLID%step_ctrl(k)%elapsetime
    enddo
    allocate( made(4, P%SOLID%BOUNDARY_ngrp_tot + P%SOLID%CLOAD_ngrp_tot + P%SOLID%DLOAD_ngrp_tot) )
    n_made = 0
    do e = 1, P%SOLID%BOUNDARY_ngrp_tot
      call fstr_setup_inp_total_amplitude( P%MESH%amp, start, 1, 0, made, n_made, P%SOLID%BOUNDARY_ngrp_amp(e) )
    enddo
    do e = 1, P%SOLID%CLOAD_ngrp_tot
      k = P%SOLID%CLOAD_ngrp_GRPID(e)
      last = (k-1)/nstep
      if( last > nstep ) last = 0  ! not active from the step that replaces it
      call fstr_setup_inp_total_amplitude( P%MESH%amp, start, mod(k-1, nstep) + 1, last, made, n_made, &
        P%SOLID%CLOAD_ngrp_amp(e) )
    enddo
    do e = 1, P%SOLID%DLOAD_ngrp_tot
      k = P%SOLID%DLOAD_ngrp_GRPID(e)
      last = (k-1)/nstep
      if( last > nstep ) last = 0
      call fstr_setup_inp_total_amplitude( P%MESH%amp, start, mod(k-1, nstep) + 1, last, made, n_made, &
        P%SOLID%DLOAD_ngrp_amp(e) )
    enddo
  end subroutine fstr_setup_inp_total_amplitudes

  !> Sets iamp, an amplitude of the step time in the step first, to that of the total time removed in the step last (0
  !> if it is not removed). start(k) is the start of the step k. The amplitudes made so far are made(:,1:n_made), of
  !> the amplitude of the step time, first, last and the amplitude of the total time.
  subroutine fstr_setup_inp_total_amplitude( amp, start, first, last, made, n_made, iamp )
    implicit none
    type(hecmwST_amplitude), intent(inout) :: amp
    real(kind=kreal), intent(in) :: start(:)
    integer(kind=kint), intent(in) :: first, last
    integer(kind=kint), intent(inout) :: made(:,:), n_made, iamp

    integer(kind=kint) :: i, i0, n, type_val
    real(kind=kreal) :: etime, val_end
    real(kind=kreal), allocatable :: table(:), val(:)
    character(len=HECMW_NAME_LEN) :: name

    if( iamp <= 0 ) return
    do i = n_made, 1, -1
      if( made(1,i) /= iamp .or. made(2,i) /= first .or. made(3,i) /= last ) cycle
      iamp = made(4,i)
      return
    enddo

    etime = start(first+1) - start(first)
    i0 = amp%amp_index(iamp-1)
    allocate( table(amp%amp_index(iamp)-i0+3), val(amp%amp_index(iamp)-i0+3) )
    n = 0
    do i = i0 + 1, amp%amp_index(iamp)
      if( amp%amp_table(i) >= etime ) exit
      n = n + 1
      table(n) = start(first) + amp%amp_table(i)
      val(n) = amp%amp_val(i)
    enddo
    val_end = 1.0d0
    call hecmw_get_amplitude_value( amp, iamp, etime, val_end )
    n = n + 1
    table(n) = start(first+1)
    val(n) = val_end
    if( last > 0 ) then
      table(n+1:n+2) = start(last:last+1)
      val(n+1) = val_end
      val(n+2) = 0.0d0
      n = n + 2
    endif

    write( name, '(3(a,i0))' ) 'FSTR_INP_AMP_', iamp, '_', first, '_', last
    type_val = amp%amp_type_value(iamp)  ! the array is allocated again in append_new_amplitude
    call append_new_amplitude( amp, name, HECMW_AMP_TYPEDEF_TABULAR, HECMW_AMP_TYPETIME_TOTAL, type_val, n, val, table )
    n_made = n_made + 1
    made(:,n_made) = [ iamp, first, last, amp%n_amp ]
    iamp = amp%n_amp
  end subroutine fstr_setup_inp_total_amplitude

  !> Makes each step of the inp file take the conditions active in it: the !BOUNDARY, !VELOCITY and !ACCELERATION
  !> entries by the steps in their groups (fstr_setup_inp_groups), the loads not removed of the step and the earlier
  !> steps, and the loads removed in the step or a later step of the step and the earlier steps. The loads removed in
  !> the step are also its LoadRemoved, which decrease linearly to zero in it. The loads replaced at the start of a
  !> step are not of the step.
  subroutine fstr_setup_inp_steps( P )
    implicit none
    type(fstr_param_pack) :: P

    integer(kind=kint) :: nstep, k, e, g, n, i, nb, nv, na, nr, m, last
    integer(kind=kint), allocatable :: groups(:), grpid(:), removed(:), active(:)

    if( .not. associated(P%SOLID%step_ctrl) ) return
    call fstr_setup_inp_total_amplitudes( P )
    nstep = size(P%SOLID%step_ctrl)
    nb = P%SOLID%BOUNDARY_ngrp_tot
    nv = P%SOLID%VELOCITY_ngrp_tot
    na = P%SOLID%ACCELERATION_ngrp_tot
    allocate( grpid(nb + nv + na) )
    if( nb > 0 ) grpid(1:nb) = P%SOLID%BOUNDARY_ngrp_GRPID(1:nb)
    if( nv > 0 ) grpid(nb+1:nb+nv) = P%SOLID%VELOCITY_ngrp_GRPID(1:nv)
    if( na > 0 ) grpid(nb+nv+1:nb+nv+na) = P%SOLID%ACCELERATION_ngrp_GRPID(1:na)
    allocate( groups(max(size(grpid), 1)) )

    ! the groups of the loads removed in a step, which are above nstep (fstr_setup_inp_load_group_id)
    allocate( removed(P%SOLID%CLOAD_ngrp_tot + P%SOLID%DLOAD_ngrp_tot + 1) )
    nr = 0
    do e = 1, P%SOLID%CLOAD_ngrp_tot + P%SOLID%DLOAD_ngrp_tot
      if( e <= P%SOLID%CLOAD_ngrp_tot ) then
        g = P%SOLID%CLOAD_ngrp_GRPID(e)
      else
        g = P%SOLID%DLOAD_ngrp_GRPID(e - P%SOLID%CLOAD_ngrp_tot)
      endif
      if( g <= nstep ) cycle
      if( any( removed(1:nr) == g ) ) cycle
      nr = nr + 1
      removed(nr) = g
    enddo
    allocate( active(max(nr, 1)) )

    do k = 1, nstep
      n = 0
      do e = 1, size(grpid)
        g = grpid(e)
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
        n = 0
        m = 0
        do i = 1, nr
          g = removed(i)
          last = (g-1)/nstep
          if( mod(g-1, nstep) + 1 > k .or. last < k .or. ( last > nstep .and. last - nstep <= k ) ) cycle
          n = n + 1
          active(n) = g
          if( last == k ) m = m + 1
        enddo
        allocate( P%SOLID%step_ctrl(k)%Load(k + n) )
        do i = 1, k
          P%SOLID%step_ctrl(k)%Load(i) = i
        enddo
        P%SOLID%step_ctrl(k)%Load(k+1:k+n) = active(1:n)
        if( m > 0 ) then
          allocate( P%SOLID%step_ctrl(k)%LoadRemoved(m) )
          P%SOLID%step_ctrl(k)%LoadRemoved(:) = pack( active(1:n), (active(1:n)-1)/nstep == k )
        endif
      endif
    enddo

    if( .not. associated(P%STATE%elemact_removed) ) return
    do k = 1, nstep
      n = count( P%STATE%elemact_removed(k,:) )
      if( n == 0 ) cycle
      allocate( P%SOLID%step_ctrl(k)%ElemActivation(n) )
      P%SOLID%step_ctrl(k)%ElemActivation(:) = &
        pack( [(e, e = 1, size(P%STATE%elemact_removed, 2))], P%STATE%elemact_removed(k,:) )
    enddo
    call fstr_setup_inp_check_change_loads( P )
    deallocate( P%STATE%elemact_removed )
  end subroutine fstr_setup_inp_steps

  !> Stops at a distributed load of a step on an element that *MODEL CHANGE removes or adds in the step, without NLGEOM.
  !> fstr_ass_load makes the loads before it updates the elements removed, so the first increment has the loads of the
  !> elements before the change. Only a geometrically nonlinear analysis makes the loads again in the iterations.
  subroutine fstr_setup_inp_check_change_loads( P )
    implicit none
    type(fstr_param_pack) :: P

    integer(kind=kint) :: e, i, ig, k, found
    logical :: before(size(P%STATE%elemact_removed, 2)), changed(P%MESH%n_elem)

    if( P%SOLID%DLOAD_follow /= 0 ) return
    found = 0
    before(:) = .false.
    do k = 1, size(P%SOLID%step_ctrl)
      changed(:) = .false.
      do e = 1, size(before)
        if( P%STATE%elemact_removed(k,e) .eqv. before(e) ) cycle
        ig = P%SOLID%elemact%ELEMACT_egrp_ID(e)
        changed( P%MESH%elem_group%grp_item(P%MESH%elem_group%grp_index(ig-1)+1:P%MESH%elem_group%grp_index(ig)) ) = .true.
      enddo
      before(:) = P%STATE%elemact_removed(k,:)
      do i = 1, P%SOLID%DLOAD_ngrp_tot
        if( .not. isLoadActive( P%SOLID%DLOAD_ngrp_GRPID(i), P%SOLID%step_ctrl(k) ) ) cycle
        ig = P%SOLID%DLOAD_ngrp_ID(i)
        if( P%SOLID%DLOAD_ngrp_LID(i) == 100 ) then
          if( any( changed( P%MESH%surf_group%grp_item(2*P%MESH%surf_group%grp_index(ig-1)+1: &
            2*P%MESH%surf_group%grp_index(ig):2) ) ) ) found = 1
        else
          if( any( changed( P%MESH%elem_group%grp_item(P%MESH%elem_group%grp_index(ig-1)+1: &
            P%MESH%elem_group%grp_index(ig)) ) ) ) found = 1
        endif
      enddo
    enddo
    call hecmw_allreduce_I1( P%MESH, found, hecmw_max )
    if( found > 0 ) call fstr_setup_util_err_stop( '### Error: *MODEL CHANGE : the elements removed or added in a step '// &
      'that have a load of *DLOAD or *DSLOAD in it are not supported yet without NLGEOM of *STEP' )
  end subroutine fstr_setup_inp_check_change_loads

  !> Stops at a displacement of the step that is not 0 at the start of an implicit *DYNAMIC. The implicit integration
  !> adds the increments of the displacements from the start (DYNAMIC_MAT_ASS_BC), which lack the value at the start.
  !> So does a static analysis for a displacement with an amplitude: fstr_AddBC multiplies the displacement by the
  !> increments of the amplitude, which also takes the values of VALUE=ABSOLUTE as factors.
  !> The last of the active entries at a node and a dof is the one that the solver takes.
  subroutine fstr_setup_inp_check_displacements( P )
    implicit none
    type(fstr_param_pack) :: P

    integer(kind=kint) :: e, i, j, dof, amp
    real(kind=kreal) :: val
    logical :: is_static, absolute
    logical, allocatable :: given(:,:)

    is_static = P%PARAM%solution_type == kstSTATIC .or. P%PARAM%solution_type == kstSTATICEIGEN
    if( .not. is_static .and. ( P%PARAM%solution_type /= kstDYNAMIC .or. P%DYN%idx_eqa == 11 ) ) return
    if( .not. associated(P%SOLID%step_ctrl) ) return
    allocate( given(P%MESH%n_dof, P%MESH%n_node) )
    given(:,:) = .false.
    do e = P%SOLID%BOUNDARY_ngrp_tot, 1, -1
      if( .not. isBoundaryActive( P%SOLID%BOUNDARY_ngrp_GRPID(e), P%SOLID%step_ctrl(1) ) ) cycle
      dof = mod( P%SOLID%BOUNDARY_ngrp_type(e), 10 )
      if( dof < 1 .or. dof > P%MESH%n_dof ) cycle
      amp = P%SOLID%BOUNDARY_ngrp_amp(e)
      val = P%SOLID%BOUNDARY_ngrp_val(e)
      call hecmw_get_amplitude_value( P%MESH%amp, amp, 0.0d0, val )
      absolute = .false.
      if( is_static ) then
        if( amp == 0 ) val = 0.0d0
        if( amp > 0 ) absolute = P%MESH%amp%amp_type_value(amp) == HECMW_AMP_TYPEVAL_ABSOLUTE
      endif
      i = P%SOLID%BOUNDARY_ngrp_ID(e)
      do j = P%MESH%node_group%grp_index(i-1) + 1, P%MESH%node_group%grp_index(i)
        if( given( dof, P%MESH%node_group%grp_item(j) ) ) cycle
        if( absolute ) call fstr_setup_util_err_stop( '### Error: *BOUNDARY : an amplitude of VALUE=ABSOLUTE is '// &
          'not supported yet in *STATIC and *VISCO' )
        if( is_static .and. val /= 0.0d0 ) call fstr_setup_util_err_stop( '### Error: *BOUNDARY : an amplitude that '// &
          'does not start from 0 is not supported yet in *STATIC and *VISCO for a displacement other than 0' )
        if( val /= 0.0d0 ) call fstr_setup_util_err_stop( '### Error: *BOUNDARY : the implicit *DYNAMIC needs '// &
          'AMPLITUDE= that starts from 0 for a displacement other than 0' )
        given( dof, P%MESH%node_group%grp_item(j) ) = .true.
      enddo
    enddo
  end subroutine fstr_setup_inp_check_displacements

  !> Initializes the contact pairs of the inp file after the second reading, when the interaction properties they
  !> refer to are read. Without a *SURFACE BEHAVIOR, the mortar method is HARD. A pair of PRESSURE-OVERCLOSURE=TIED is
  !> solved as *TIE. FrontISTR solves all the contact by one method, chosen by the pairs unless *CONTACT_ALGO is given:
  !> the Lagrange multipliers (SLAGRANGE) for HARD of the node-to-surface contact and for the ties, or the augmented
  !> Lagrangian (ALAGRANGE) for all of them if any pair is LINEAR or of the mortar method.
  !> The augmented Lagrangian adds K times the overclosure to the multipliers at each augmentation, contact iteration
  !> and increment, so LINEAR gets harder than the slope K. LINEAR alone is solved without the augmentation (AUGITER=1),
  !> which is the nearest to K, but HARD and the ties need it. The implicit dynamic analysis does not update the
  !> multipliers of the augmented Lagrangian: LINEAR alone keeps the slope K in it, but the friction of the increments
  !> before is lost. So HARD, the ties and the friction of LINEAR stop, whether LINEAR or *CONTACT_ALGO chooses it.
  !> The Lagrange multipliers use the stiffnesses of the property only for the friction, and HARD without a friction
  !> can do without them in the augmented Lagrangian too, so its slave surface can be of nodes. The pairs are
  !> active in all the steps but those *MODEL CHANGE removes them in.
  !> A dynamic analysis has no mortar method. The explicit integration solves the contact by itself: it pushes the
  !> surfaces apart by the normal multipliers alone (fstr_dynamic_nlexplicit), so it lets the ties separate and solves
  !> LINEAR as HARD without the slope K, and both stop.
  subroutine fstr_setup_inp_contacts( P, algo_given )
    implicit none
    type(fstr_param_pack) :: P
    logical, intent(in) :: algo_given

    integer(kind=kint) :: n, i, k, m
    integer(kind=kint), allocatable :: iprop(:), slave_sgrp(:)
    logical :: hard, mortar, linear, linear_friction, tie, slag, explicit
    character(len=HECMW_NAME_LEN) :: ipname
    character(len=HECMW_NAME_LEN), allocatable :: header(:)
    character(len=HECMW_MSG_LEN) :: msg

    n = P%SOLID%n_contacts
    if( n > 0 ) then
      if( P%PARAM%solution_type == kstEIGEN ) call fstr_setup_util_err_stop( &
        '### Error: *FREQUENCY : the contact of *CONTACT PAIR and *TIE is not solved in a frequency analysis' )
      if( .not. associated(P%SOLID%step_ctrl) ) &
        call fstr_setup_util_err_stop( '### Error: *CONTACT PAIR, *TIE : the contact needs *STEP' )
    endif
    allocate( iprop(n), slave_sgrp(n), header(n) )
    header(:) = '*TIE'
    header(1:P%STATE%n_contact_pair) = '*CONTACT PAIR'
    hard = .false.
    mortar = .false.
    linear = .false.
    linear_friction = .false.
    tie = n > P%STATE%n_contact_pair
    do i = 1, n
      iprop(i) = 0
      if( P%STATE%contact_iprop(i) /= ' ' ) then
        do k = 1, size(P%PARAM%intprop)
          if( P%PARAM%intprop(k)%name == P%STATE%contact_iprop(i) ) iprop(i) = k
        enddo
        if( iprop(i) == 0 ) call fstr_setup_util_err_stop( '### Error: *CONTACT PAIR : INTERACTION='// &
          trim(P%STATE%contact_iprop(i))//' is not defined by *SURFACE INTERACTION' )
        select case( P%STATE%overclosure(iprop(i)) )
        case( kpoTIED )
          call fstr_setup_inp_pair( P%SOLID%contacts(i), CONTACTTIED, CONTACTN2S )
          tie = .true.
        case( kpoLINEAR )
          linear = .true.
          if( P%PARAM%intprop(iprop(i))%fcoeff > 0.d0 ) linear_friction = .true.
        case default
          if( P%SOLID%contacts(i)%method == CONTACTS2S ) then
            mortar = .true.
          else if( P%STATE%overclosure(iprop(i)) == kpoHARD ) then
            hard = .true.
          else
            call fstr_setup_util_err_stop( '### Error: *SURFACE INTERACTION, NAME='// &
              trim(P%STATE%contact_iprop(i))//' : *SURFACE BEHAVIOR is required unless TYPE=MORTAR' )
          endif
        end select
      endif
      slave_sgrp(i) = fstr_setup_inp_check_faces( P, i, header(i) )
    enddo
    explicit = .false.
    if( P%PARAM%solution_type == kstDYNAMIC ) explicit = P%DYN%idx_eqa == 11
    if( n > 0 .and. P%PARAM%solution_type == kstDYNAMIC ) then
      if( any( P%SOLID%contacts(1:n)%method == CONTACTS2S ) ) call fstr_setup_util_err_stop( &
        '### Error: *DYNAMIC : the contact of *CONTACT PAIR, TYPE=MORTAR is not solved in a dynamic analysis' )
      if( explicit .and. tie ) call fstr_setup_util_err_stop( '### Error: *DYNAMIC : the ties of *TIE and of '// &
        'PRESSURE-OVERCLOSURE=TIED are not supported yet with EXPLICIT, which lets the tied surfaces separate' )
      if( explicit .and. linear ) call fstr_setup_util_err_stop( '### Error: *DYNAMIC : PRESSURE-OVERCLOSURE=LINEAR '// &
        'is not supported yet with EXPLICIT, which solves the contact as HARD without the slope K' )
      if( .not. explicit .and. ( hard .or. tie ) ) then
        if( algo_given .and. P%PARAM%contact_algo == kcaALagrange ) call fstr_setup_util_err_stop( &
          '### Error: *CONTACT_ALGO : TYPE=ALAGRANGE solves only PRESSURE-OVERCLOSURE=LINEAR without *FRICTION in the '// &
          'implicit integration of *DYNAMIC. HARD and the ties need TYPE=SLAGRANGE, which solves LINEAR as HARD' )
        if( .not. algo_given .and. linear ) call fstr_setup_util_err_stop( &
          '### Error: *DYNAMIC : PRESSURE-OVERCLOSURE=LINEAR is not solved together with HARD or the ties in the '// &
          'implicit integration. *CONTACT_ALGO, TYPE=SLAGRANGE solves them together, with LINEAR as HARD' )
      endif
      if( .not. explicit .and. linear_friction .and. .not. ( algo_given .and. P%PARAM%contact_algo == kcaSLagrange ) ) &
        call fstr_setup_util_err_stop( '### Error: *FRICTION : the friction of PRESSURE-OVERCLOSURE=LINEAR is not kept '// &
        'over the increments of the implicit *DYNAMIC. *CONTACT_ALGO, TYPE=SLAGRANGE solves it, with LINEAR as HARD' )
    endif
    if( .not. algo_given .and. n > 0 ) then
      P%PARAM%contact_algo = kcaSLagrange
      if( linear .or. mortar ) P%PARAM%contact_algo = kcaALagrange
      if( linear .and. .not. ( hard .or. mortar .or. tie ) ) P%PARAM%augiter = 1
      if( ( linear .or. mortar ) .and. ( hard .or. tie ) .and. P%MESH%my_rank == 0 ) &
        write(*,'(a)') ' Warning: *CONTACT PAIR, *TIE : all the contact is solved by the augmented Lagrangian, as '// &
        'TYPE=MORTAR and LINEAR need, so a small penetration remains in HARD and a small gap in the ties'
      if( linear .and. ( hard .or. mortar .or. tie ) .and. P%MESH%my_rank == 0 ) write(*,'(a)') &
        ' Warning: *CONTACT PAIR : PRESSURE-OVERCLOSURE=LINEAR is harder than in a model of LINEAR alone, since HARD '// &
        'and the ties need the augmentation'
    endif
    slag = P%PARAM%contact_algo == kcaSLagrange

    do k = 1, size(P%STATE%overclosure)
      if( .not. any( iprop == k ) .or. P%MESH%my_rank /= 0 ) cycle
      if( P%STATE%overclosure(k) == kpoLINEAR .and. slag ) write(*,'(a)') &
        ' Warning: *SURFACE INTERACTION, NAME='//trim(P%PARAM%intprop(k)%name)// &
        ' : PRESSURE-OVERCLOSURE=LINEAR is solved as HARD by *CONTACT_ALGO, TYPE=SLAGRANGE, and the slope K is not used'
      if( P%STATE%overclosure(k) == kpoLINEAR .and. .not. slag .and. P%PARAM%solution_type /= kstDYNAMIC ) &
        write(*,'(a)') &
        ' Warning: *SURFACE INTERACTION, NAME='//trim(P%PARAM%intprop(k)%name)// &
        ' : PRESSURE-OVERCLOSURE=LINEAR is solved by the augmented Lagrangian with the penalty K, so the contact can '// &
        'be harder than the slope K, and gets nearer to HARD with the increments'
      if( P%STATE%overclosure(k) == kpoTIED ) write(*,'(a)') &
        ' Warning: *SURFACE INTERACTION, NAME='//trim(P%PARAM%intprop(k)%name)// &
        ' : PRESSURE-OVERCLOSURE=TIED is solved as *TIE, and the slope K and *FRICTION are not used'
    enddo

    do i = 1, n
      if( P%STATE%contact_cparam(i) /= ' ' ) then
        if( .not. any( P%PARAM%contactparam(1:)%name == P%STATE%contact_cparam(i) ) ) &
          call fstr_setup_util_err_stop( '### Error: '//trim(header(i))//' : CONTACTPARAM='// &
          trim(P%STATE%contact_cparam(i))//' is not defined by *CONTACT_PARAM' )
      endif
      ipname = P%STATE%contact_iprop(i)
      if( iprop(i) > 0 ) then
        if( P%STATE%overclosure(iprop(i)) == kpoTIED ) then
          ipname = ' '
        else if( .not. P%PARAM%intprop(iprop(i))%fcoeff > 0.d0 ) then
          if( slag .or. ( P%STATE%overclosure(iprop(i)) == kpoHARD .and. slave_sgrp(i) <= 0 ) ) ipname = ' '
        endif
      endif
      if( ipname /= ' ' .and. P%SOLID%contacts(i)%method == CONTACTN2S .and. slave_sgrp(i) <= 0 ) then
        write( msg, '(a,a,a,a,a)' ) '### Error: *CONTACT PAIR : the pair ', trim(P%SOLID%contacts(i)%pair_name), &
          ' needs a slave surface of element faces, since the stiffnesses of *SURFACE INTERACTION, NAME=', &
          trim(ipname), ' are per unit area'
        call fstr_setup_util_err_stop( trim(msg) )
      endif
      call fstr_solid_init_contacts( P%MESH, P%SOLID, P%PARAM, i-1, 1, P%STATE%contact_cparam(i), kcsNONE, ipname )
    enddo
    if( n > 0 ) then
      ! the pairs of *MODEL CHANGE have a group of their own, active in the steps they are not removed in
      do i = 1, n
        if( .not. associated(P%STATE%contact_removed) ) exit
        if( .not. any( P%STATE%contact_removed(:,i) ) ) cycle
        P%SOLID%contacts(i)%group = i + 1
        k = size(P%SOLID%step_ctrl)
        if( P%SOLID%contacts(i)%algtype == CONTACTTIED .and. &
            any( P%STATE%contact_removed(1:k-1,i) .and. .not. P%STATE%contact_removed(2:k,i) ) ) &
          call fstr_setup_util_err_stop( '### Error: *MODEL CHANGE : ADD of a contact pair of '// &
          'PRESSURE-OVERCLOSURE=TIED after REMOVE is not supported yet' )
      enddo
      do k = 1, size(P%SOLID%step_ctrl)
        m = 1
        if( associated(P%STATE%contact_removed) ) m = 1 + count( P%SOLID%contacts(1:n)%group > 1 .and. &
          .not. P%STATE%contact_removed(k,1:n) )
        allocate( P%SOLID%step_ctrl(k)%Contact(m) )
        P%SOLID%step_ctrl(k)%Contact(1) = 1
        if( m > 1 ) P%SOLID%step_ctrl(k)%Contact(2:m) = pack( P%SOLID%contacts(1:n)%group, &
          P%SOLID%contacts(1:n)%group > 1 .and. .not. P%STATE%contact_removed(k,1:n) )
      enddo
    endif
    if( associated(P%STATE%contact_removed) ) deallocate( P%STATE%contact_removed )
    deallocate( P%STATE%contact_iprop, P%STATE%contact_cparam, P%STATE%overclosure )
  end subroutine fstr_setup_inp_contacts

  !> The surface group of the slave surface of the contact pair i of the inp file, 0 for a slave surface of nodes.
  !> Stops at a face of the master surface, or of the slave surface of the mortar method, that is not of a solid
  !> element the contact is solved on: the first-order ones, and with the mortar method the second-order ones too.
  integer(kind=kint) function fstr_setup_inp_check_faces( P, i, header ) result( slave_sgrp )
    use elementInfo, only : fe_tet4n, fe_prism6n, fe_hex8n, fe_tet10n, fe_prism15n, fe_hex20n
    implicit none
    type(fstr_param_pack) :: P
    integer(kind=kint), intent(in) :: i
    character(len=*), intent(in) :: header

    integer(kind=kint) :: j, k, m, g, e, etype
    logical :: mortar
    character(len=2*HECMW_MSG_LEN) :: msg

    mortar = P%SOLID%contacts(i)%method == CONTACTS2S
    slave_sgrp = 0
    do j = 1, P%MESH%contact_pair%n_pair
      if( P%MESH%contact_pair%name(j) /= P%SOLID%contacts(i)%pair_name ) cycle
      slave_sgrp = max( P%MESH%contact_pair%slave_orisgrp_id(j), 0 )
      do m = 1, 2
        g = P%MESH%contact_pair%master_grp_id(j)
        if( m == 2 ) then
          if( .not. mortar .or. slave_sgrp == 0 ) cycle
          g = slave_sgrp
        endif
        do k = P%MESH%surf_group%grp_index(g-1)+1, P%MESH%surf_group%grp_index(g)
          e = P%MESH%surf_group%grp_item(2*k-1)
          etype = P%MESH%elem_type(e)
          if( etype == fe_tet4n .or. etype == fe_prism6n .or. etype == fe_hex8n ) cycle
          if( mortar .and. ( etype == fe_tet10n .or. etype == fe_prism15n .or. etype == fe_hex20n ) ) cycle
          write( msg, '(a,a,a,a,a,a,i0,a,i0,a)' ) '### Error: ', trim(header), ' : the ', &
            trim( merge( 'master', 'slave ', m == 1 ) ), ' surface of ', trim(P%SOLID%contacts(i)%pair_name)// &
            ' has a face of element ', P%MESH%global_elem_ID(e), ' (type ', etype, &
            '), but the contact is solved on the faces of the first-order solid elements only,'// &
            ' and with TYPE=MORTAR on those of the second-order solid elements too'
          call fstr_setup_util_err_stop( trim(msg) )
        enddo
      enddo
      return
    enddo
  end function fstr_setup_inp_check_faces

  !> At the end of the step P%STATE%step of an inp file, makes the conditions of the step replace those of the
  !> earlier steps at each of their nodes and dofs, as in the inp format: the !BOUNDARY entries stop there
  !> (fstr_setup_inp_replace_boundary), the loads are removed there (fstr_setup_inp_replace_cload), and the
  !> distributed loads are removed on the faces and the elements of the step (fstr_setup_inp_replace_dload).
  !> A node set given in part gets a new node group, made on all the ranks by the counts of fstr_setup_inp_split,
  !> so that all the ranks have the same conditions and node groups, as in a serial analysis.
  subroutine fstr_setup_inp_replace( P )
    implicit none
    type(fstr_param_pack) :: P

    if( P%STATE%step < 2 ) return
    call fstr_setup_inp_replace_boundary( P, P%STATE%step )
    call fstr_setup_inp_replace_cload( P, P%STATE%step )
    call fstr_setup_inp_replace_dload( P, P%STATE%step )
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
    call fstr_setup_inp_split( P%MESH, nc, cgrp, cdof, mark, 'FSTR_INP_BOUNDARY_', k, part )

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

  !> Removes in the step k the loads of the earlier steps active in it, at the nodes and dofs of the loads of the step k,
  !> or all of them with OP=NEW of the step (P%STATE%cload_new), by setting their step P%STATE%cload_end to k. The
  !> earlier loads of a node group and a dof of which the step k gives some of the nodes are followed by a load of their
  !> sum from the step k, of a new node group of the rest of the nodes.
  !> The loads of the step k with an amplitude take its value from the start of the step, not from the earlier loads,
  !> which are then removed at once (-k). Since a load is removed in one way at all of its nodes, and the sum of the
  !> loads has one amplitude, the analysis stops if the step k replaces some of the nodes with an amplitude of either.
  subroutine fstr_setup_inp_replace_cload( P, k )
    implicit none
    type(fstr_param_pack) :: P
    integer(kind=kint), intent(in) :: k

    integer(kind=kint) :: n, m, e, f, i, j, nc
    integer(kind=kint), allocatable :: cand(:), cgrp(:), cdof(:), part(:), first(:), map(:), cnt(:)
    real(kind=kreal), allocatable :: val(:), scale(:)
    logical, allocatable :: use(:), mark(:,:), with_amp(:)
    character(len=HECMW_MSG_LEN) :: msg

    n = P%SOLID%CLOAD_ngrp_tot
    if( n == 0 ) return
    if( P%STATE%cload_new /= k .and. count( P%SOLID%CLOAD_ngrp_GRPID(1:n) == k ) == 0 ) return
    allocate( use(n), cand(n) )
    do e = 1, n
      use(e) = P%SOLID%CLOAD_ngrp_GRPID(e) < k .and. P%SOLID%CLOAD_ngrp_DOF(e) > 0 .and. P%STATE%cload_end(e) == 0
    enddo
    call fstr_setup_inp_pairs( P%MESH, n, P%SOLID%CLOAD_ngrp_ID, P%SOLID%CLOAD_ngrp_DOF, use, cand, nc, cgrp, cdof )
    if( nc == 0 ) return

    ! the sum of the earlier loads of each pair; the loads cancelling each other stay, since they give no load
    allocate( val(nc), scale(nc), first(nc), map(nc), with_amp(nc) )
    val(:) = 0.0d0
    scale(:) = 0.0d0
    first(:) = 0
    with_amp(:) = .false.
    do e = 1, n
      i = cand(e)
      if( i == 0 ) cycle
      val(i) = val(i) + P%SOLID%CLOAD_ngrp_val(e)
      scale(i) = scale(i) + abs( P%SOLID%CLOAD_ngrp_val(e) )
      if( first(i) == 0 ) first(i) = e
      if( P%SOLID%CLOAD_ngrp_amp(e) > 0 ) with_amp(i) = .true.
    enddo
    m = 0
    do i = 1, nc
      map(i) = 0
      if( .not. with_amp(i) .and. fstr_setup_inp_cancelled( val(i), scale(i) ) ) cycle
      m = m + 1
      map(i) = m
      cgrp(m) = cgrp(i)
      cdof(m) = cdof(i)
      val(m) = val(i)
      first(m) = first(i)
      with_amp(m) = with_amp(i)
    enddo
    nc = m
    if( nc == 0 ) return
    do e = 1, n
      if( cand(e) > 0 ) cand(e) = map(cand(e))
    enddo

    ! the internal nodes of each pair (cnt(2*i-1)), and those of them given only loads with an amplitude in the step k
    ! (cnt(2*i))
    allocate( part(nc), cnt(2*nc), mark(maxval(cdof(1:nc)), P%MESH%n_node) )
    mark(:,:) = .false.
    call fstr_setup_inp_mark_cload( P, k, .true., .true., mark )
    call fstr_setup_inp_mark_cload( P, k, .false., .false., mark )
    cnt(:) = 0
    do i = 1, nc
      do j = P%MESH%node_group%grp_index(cgrp(i)-1) + 1, P%MESH%node_group%grp_index(cgrp(i))
        if( P%MESH%node_group%grp_item(j) > P%MESH%nn_internal ) cycle
        cnt(2*i-1) = cnt(2*i-1) + 1
        if( mark( cdof(i), P%MESH%node_group%grp_item(j) ) ) cnt(2*i) = cnt(2*i) + 1
      enddo
    enddo
    call hecmw_allreduce_I( P%MESH, cnt, 2*nc, hecmw_sum )

    if( P%STATE%cload_new == k ) then
      part(:) = -1
    else
      call fstr_setup_inp_mark_cload( P, k, .false., .true., mark )
      call fstr_setup_inp_split( P%MESH, nc, cgrp, cdof, mark, 'FSTR_INP_CLOAD_', k, part )
    endif
    do i = 1, nc
      if( .not. ( part(i) > 0 .and. ( with_amp(i) .or. cnt(2*i) > 0 ) ) .and. &
        .not. ( part(i) < 0 .and. cnt(2*i) > 0 .and. cnt(2*i) < cnt(2*i-1) ) ) cycle
      write( msg, '(a,i0,a)' ) '### Error: *CLOAD : step ', k, ' changes a load of an earlier step at some of its'// &
        ' nodes, with AMPLITUDE= of either load, which is not supported yet'
      call fstr_setup_util_err_stop( trim(msg) )
    enddo

    do e = 1, n
      if( cand(e) == 0 ) cycle
      if( part(cand(e)) /= 0 ) P%STATE%cload_end(e) = merge( -k, k, cnt(2*cand(e)) > 0 )
    enddo
    m = count( part(1:nc) > 0 )
    if( m == 0 ) return
    call hecmw_expand_integer_array( P%SOLID%CLOAD_ngrp_GRPID, n, n + m )
    call hecmw_expand_integer_array( P%SOLID%CLOAD_ngrp_ID, n, n + m )
    call hecmw_expand_integer_array( P%SOLID%CLOAD_ngrp_DOF, n, n + m )
    call hecmw_expand_real_array( P%SOLID%CLOAD_ngrp_val, n, n + m )
    call hecmw_expand_integer_array( P%SOLID%CLOAD_ngrp_amp, n, n + m )
    call hecmw_expand_integer_array( P%SOLID%CLOAD_ngrp_rotID, n, n + m )
    call hecmw_expand_integer_array( P%SOLID%CLOAD_ngrp_centerID, n, n + m )
    call hecmw_expand_integer_array( P%STATE%cload_end, n, n + m )
    f = n
    do i = 1, nc
      if( part(i) <= 0 ) cycle
      f = f + 1
      P%SOLID%CLOAD_ngrp_GRPID(f) = k
      P%SOLID%CLOAD_ngrp_ID(f) = part(i)
      P%SOLID%CLOAD_ngrp_DOF(f) = cdof(i)
      P%SOLID%CLOAD_ngrp_val(f) = val(i)
      P%SOLID%CLOAD_ngrp_amp(f) = P%SOLID%CLOAD_ngrp_amp(first(i))
      P%SOLID%CLOAD_ngrp_rotID(f) = P%SOLID%CLOAD_ngrp_rotID(first(i))
      P%SOLID%CLOAD_ngrp_centerID(f) = P%SOLID%CLOAD_ngrp_centerID(first(i))
    enddo
    P%SOLID%CLOAD_ngrp_tot = n + m
  end subroutine fstr_setup_inp_replace_cload

  !> Sets mark(dof, node) to given at the nodes and dofs of the loads of the step k with an amplitude (with_amp) or
  !> without one
  subroutine fstr_setup_inp_mark_cload( P, k, with_amp, given, mark )
    implicit none
    type(fstr_param_pack) :: P
    integer(kind=kint), intent(in) :: k
    logical, intent(in) :: with_amp, given
    logical, intent(inout) :: mark(:,:)

    integer(kind=kint) :: e, dof, i, j

    do e = 1, P%SOLID%CLOAD_ngrp_tot
      if( P%SOLID%CLOAD_ngrp_GRPID(e) /= k .or. ( P%SOLID%CLOAD_ngrp_amp(e) > 0 .neqv. with_amp ) ) cycle
      dof = P%SOLID%CLOAD_ngrp_DOF(e)
      if( dof < 1 .or. dof > size(mark, 1) ) cycle
      i = P%SOLID%CLOAD_ngrp_ID(e)
      do j = P%MESH%node_group%grp_index(i-1) + 1, P%MESH%node_group%grp_index(i)
        mark( dof, P%MESH%node_group%grp_item(j) ) = given
      enddo
    enddo
  end subroutine fstr_setup_inp_mark_cload

  !> Removes in the step k the distributed loads of the earlier steps active in it that the loads of the step k replace
  !> (fstr_setup_inp_same_dload), or all of them with OP=NEW of the step (P%STATE%dload_new), by setting their step
  !> P%STATE%dload_end to k. The earlier loads of a group, a label and the same direction or axis make a sum
  !> (fstr_setup_inp_dload_value), whose loads are removed if the step k gives all the faces or elements of the group.
  !> Since a load of !DLOAD has one value on all of its group, the analysis stops if the step k gives some of them.
  !> The loads replaced by those with an amplitude are removed at once (-k), as in fstr_setup_inp_replace_cload.
  !> The faces are counted on the ranks their elements are internal in, and summed over all the ranks in one allreduce,
  !> as in fstr_setup_inp_split, so that all the ranks remove the same loads or stop, as in a serial analysis.
  subroutine fstr_setup_inp_replace_dload( P, k )
    implicit none
    type(fstr_param_pack) :: P
    integer(kind=kint), intent(in) :: k

    integer(kind=kint) :: n, m, e, f, i, j, c, nc, nr, ig
    integer(kind=kint), allocatable :: first(:), next(:), head_e(:), head_s(:), rep(:), mark(:), cnt(:), owner(:)
    integer(kind=kint), allocatable :: removed(:)
    real(kind=kreal), allocatable :: val(:), scale(:)
    logical, allocatable :: internal(:), with_amp(:)
    character(len=HECMW_MSG_LEN) :: msg
    character(len=HECMW_NAME_LEN) :: what, items, header

    n = P%SOLID%DLOAD_ngrp_tot
    if( n == 0 ) return
    if( P%STATE%dload_new /= k .and. count( P%SOLID%DLOAD_ngrp_GRPID(1:n) == k ) == 0 ) return

    ! the sums of the earlier loads of a group and the same label and parameters other than the value, from the load
    ! first(c) of each sum c, found by the lists of the sums of each group (head_e, head_s and next); owner(e) is the
    ! load first(c) of the sum of the load e
    allocate( first(n), next(n), val(n), scale(n), owner(n), with_amp(n) )
    allocate( head_e(P%MESH%elem_group%n_grp), head_s(P%MESH%surf_group%n_grp) )
    head_e(:) = 0
    head_s(:) = 0
    owner(:) = 0
    nc = 0
    do e = 1, n
      if( P%SOLID%DLOAD_ngrp_GRPID(e) >= k .or. P%STATE%dload_end(e) /= 0 ) cycle
      ig = P%SOLID%DLOAD_ngrp_ID(e)
      if( P%SOLID%DLOAD_ngrp_LID(e) == 100 ) then
        c = head_s(ig)
      else
        c = head_e(ig)
      endif
      do while( c > 0 )
        f = first(c)
        if( P%SOLID%DLOAD_ngrp_LID(f) == P%SOLID%DLOAD_ngrp_LID(e) .and. &
          all( abs( P%SOLID%DLOAD_ngrp_params(1:6,f) - P%SOLID%DLOAD_ngrp_params(1:6,e) ) <= 0.0d0 ) ) exit
        c = next(c)
      enddo
      if( c == 0 ) then
        nc = nc + 1
        c = nc
        first(c) = e
        val(c) = 0.0d0
        scale(c) = 0.0d0
        with_amp(c) = .false.
        if( P%SOLID%DLOAD_ngrp_LID(e) == 100 ) then
          next(c) = head_s(ig)
          head_s(ig) = c
        else
          next(c) = head_e(ig)
          head_e(ig) = c
        endif
      endif
      owner(e) = first(c)
      val(c) = val(c) + fstr_setup_inp_dload_value( P, e )
      scale(c) = scale(c) + abs( fstr_setup_inp_dload_value( P, e ) )
      if( P%SOLID%DLOAD_ngrp_amp(e) > 0 ) with_amp(c) = .true.
    enddo
    ! the sums of the loads not cancelling each other; the others stay, since they give no load
    m = 0
    do c = 1, nc
      if( .not. with_amp(c) .and. fstr_setup_inp_cancelled( val(c), scale(c) ) ) cycle
      m = m + 1
      first(m) = first(c)
    enddo
    nc = m
    if( nc == 0 ) return

    ! the faces of each sum on the internal elements (cnt(3*c-2)), those of them given by the loads of the step k
    ! replacing it (cnt(3*c-1)), and those given by the loads without an amplitude (cnt(3*c)), marked by the kinds of
    ! the loads of the step k: the pressures, CENTRIF and GRAV of each direction, of which the loads rep(1:nr) are the
    ! first
    allocate( internal(P%MESH%n_elem), mark(P%MESH%n_elem), cnt(3*nc), rep(n) )
    internal(:) = .false.
    do i = 1, P%MESH%ne_internal
      internal( P%MESH%elem_internal_list(i) ) = .true.
    enddo
    cnt(:) = 0
    do c = 1, nc
      cnt(3*c-2) = fstr_setup_inp_dload_faces( P, first(c), 2, mark, internal )
    enddo
    nr = 0
    do e = 1, n
      if( P%SOLID%DLOAD_ngrp_GRPID(e) /= k ) cycle
      do i = 1, nr
        if( fstr_setup_inp_same_dload( P, rep(i), e ) ) exit
      enddo
      if( i <= nr ) cycle
      nr = nr + 1
      rep(nr) = e
    enddo
    do i = 1, nr
      do m = 1, 2
        mark(:) = 0
        do e = 1, n
          if( P%SOLID%DLOAD_ngrp_GRPID(e) /= k .or. ( m == 2 .and. P%SOLID%DLOAD_ngrp_amp(e) > 0 ) ) cycle
          if( fstr_setup_inp_same_dload( P, rep(i), e ) ) j = fstr_setup_inp_dload_faces( P, e, 1, mark, internal )
        enddo
        do c = 1, nc
          if( fstr_setup_inp_same_dload( P, first(c), rep(i) ) ) &
            cnt(3*c-2+m) = fstr_setup_inp_dload_faces( P, first(c), 3, mark, internal )
        enddo
      enddo
    enddo
    call hecmw_allreduce_I( P%MESH, cnt, 3*nc, hecmw_sum )

    allocate( removed(n) )
    removed(:) = 0
    do c = 1, nc
      header = '*DLOAD'
      select case( P%SOLID%DLOAD_ngrp_LID(first(c)) )
      case( 4 )
        what = 'GRAV'
      case( 5 )
        what = 'CENTRIF'
      case default
        what = 'a pressure'
        header = '*DLOAD or *DSLOAD'
      end select
      items = 'elements'
      if( P%SOLID%DLOAD_ngrp_LID(first(c)) >= 10 ) items = 'faces'
      if( P%STATE%dload_new /= k ) then
        if( cnt(3*c-1) == 0 ) cycle
        if( cnt(3*c-1) /= cnt(3*c-2) ) then
          write( msg, '(a,i0,a)' ) '### Error: '//trim(header)//' : '//trim(what)//' of step ', k, &
            ' is given to some '//trim(items)//' of '//trim(what)//' of an earlier step given to other '// &
            trim(items)//', which is not supported yet'
          call fstr_setup_util_err_stop( trim(msg) )
        endif
      endif
      m = cnt(3*c-1) - cnt(3*c)  ! the faces given only loads with an amplitude
      if( m > 0 .and. m < cnt(3*c-2) ) then
        write( msg, '(a,i0,a)' ) '### Error: '//trim(header)//' : step ', k, ' gives '//trim(what)// &
          ' with AMPLITUDE= to some '//trim(items)//' of '//trim(what)//' of an earlier step, and changes it without'// &
          ' AMPLITUDE= on other '//trim(items)//', which is not supported yet'
        call fstr_setup_util_err_stop( trim(msg) )
      endif
      removed( first(c) ) = merge( -k, k, m > 0 )
    enddo
    do e = 1, n
      if( owner(e) == 0 ) cycle
      if( removed( owner(e) ) /= 0 ) P%STATE%dload_end(e) = removed( owner(e) )
    enddo
  end subroutine fstr_setup_inp_replace_dload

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
  !> a new node group of the nodes not marked, named by the prefix, the step k and i. The nodes are counted on the
  !> ranks they are internal in, and summed over all the ranks in one allreduce, so that all the ranks make the same
  !> groups, as the node groups are the same on all the ranks.
  subroutine fstr_setup_inp_split( hecMESH, nc, cgrp, cdof, mark, prefix, k, part )
    use hecmw_setup_util, only : append_new_groups
    implicit none
    type(hecmwST_local_mesh), pointer :: hecMESH
    integer(kind=kint), intent(in) :: nc, cgrp(:), cdof(:), k
    logical, intent(in) :: mark(:,:)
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
        if( mark(cdof(i), inode) ) cycle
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

  !> Checks the elements of the orthotropic materials, of an orthotropic *ELASTIC or *EXPANSION, which the elements
  !> rotate by the orientation of their section: they must be the solid elements in 3D, other than those of
  !> FORM361=UP, whose bulk modulus is taken from E and nu. A section of them without an orientation is given the
  !> global system, appended to g_LocalCoordSys, since an element does not rotate the material without a system.
  subroutine fstr_setup_inp_orthotropic( P )
    implicit none
    type(fstr_param_pack) :: P

    integer(kind=kint) :: i, isect, cid, etype, global_id
    type(tLocalCoordSys) :: global

    global_id = 0
    do i = 1, P%MESH%n_elem
      etype = P%MESH%elem_type(i)
      if( hecmw_is_etype_link(etype) .or. hecmw_is_etype_patch(etype) ) cycle
      isect = P%MESH%section_ID(i)
      if( P%MESH%section%sect_type(isect) == HECMW_SECT_TYPE_INTERFACE ) cycle
      cid = P%MESH%section%sect_mat_ID_item(isect)
      if( P%SOLID%materials(cid)%mtype /= MN_ORTHOELASTIC .and. &
          .not. dict_has_key( P%SOLID%materials(cid)%dict, MC_ORTHOEXP ) ) cycle
      if( .not. hecmw_is_etype_solid(etype) .or. getSpaceDimension(etype) /= 3 ) &
        call fstr_setup_util_err_stop( '### Error: material '//trim(P%MESH%material%mat_name(cid))// &
        ' : an orthotropic material is supported only in the solid elements in 3D yet' )
      if( etype == 361 .and. P%SOLID%sections(isect)%elemopt361 == kel361UP ) &
        call fstr_setup_util_err_stop( '### Error: material '//trim(P%MESH%material%mat_name(cid))// &
        ' : an orthotropic material is not supported with FORM361=UP yet' )
      if( P%MESH%section%sect_orien_ID(isect) > 0 ) cycle

      if( global_id == 0 ) then
        global%sys_name = 'FSTR_INP_GLOBAL'
        global%sys_type = 10
        global%node_ID(:) = 0
        global%CoordSys(:,:) = 0.0d0
        global%CoordSys(1,1) = 1.0d0
        global%CoordSys(2,2) = 1.0d0
        global%CoordSys(3,3) = 1.0d0
        global_id = fstr_setup_inp_append_system( global )
      endif
      P%MESH%section%sect_orien_ID(isect) = global_id
    enddo
  end subroutine fstr_setup_inp_orthotropic

  !> Appends coordsys to g_LocalCoordSys, and returns its index
  integer(kind=kint) function fstr_setup_inp_append_system( coordsys )
    implicit none
    type(tLocalCoordSys), intent(in) :: coordsys

    integer(kind=kint) :: n
    type(tLocalCoordSys), pointer :: old(:)

    n = 0
    if( associated(g_LocalCoordSys) ) n = size(g_LocalCoordSys)
    old => g_LocalCoordSys
    allocate( g_LocalCoordSys(n+1) )
    if( n > 0 ) then
      g_LocalCoordSys(1:n) = old(:)
      deallocate( old )
    endif
    g_LocalCoordSys(n+1) = coordsys
    fstr_setup_inp_append_system = n + 1
  end function fstr_setup_inp_append_system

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
