!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> \brief This module provides subroutines to process the data read from the cards,
!! independently of the input file format: the allocation and the preparation after the cards are counted
!! (fstr_setup_prepare) and the processing after all the cards are read (fstr_setup_finish).
module m_fstr_setup_finish
  use m_fstr
  use fstr_setup_util, only &
    : fstr_param_pack &
    , fstr_setup_util_err_stop &
    , append_node_grp_from_surf_grp
  use hecmw_setup_util, only &
    : reallocate_integer &
    , reallocate_real
  use m_fstr_solid_setup, only &
    : fstr_solid_alloc &
    , fstr_element_init &
    , fstr_solid_init_section &
    , fstr_solid_init_output
  use m_fstr_heat_setup, only &
    : heat_init_material
  use mContactParam
  use m_static_get_prop
  implicit none

  !> Counts of the input for fstr_setup_prepare and fstr_setup_finish, independent of the input file format.
  !> A reader of an input file format sets them from what it counts in the file.
  type fstr_setup_counts
    integer(kind=kint) :: contact_pairs = 0
    integer(kind=kint) :: embed_pairs = 0
    integer(kind=kint) :: contact_interferences = 0
    integer(kind=kint) :: contact_params = 0
    integer(kind=kint) :: interaction_properties = 0
    integer(kind=kint) :: weld_lines = 0
    integer(kind=kint) :: initial_conditions = 0
    integer(kind=kint) :: steps = 0
    integer(kind=kint) :: local_coords = 0
    integer(kind=kint) :: autoinc_params = 0
    integer(kind=kint) :: converg_params = 0
    integer(kind=kint) :: time_points = 0
    integer(kind=kint) :: materials = 0       !< materials defined in the input; the mesh can define more
  end type fstr_setup_counts

contains

  !> Allocation and preparation after the cards are counted: the arrays sized by counts,
  !> the materials and sections from the mesh, and the output controls.
  !> The section defaults depend on the analysis type, and fstr_convert_rotation_dof rewrites the boundary conditions,
  !> so this is called after the analysis type and all the boundary conditions are read.
  subroutine fstr_setup_prepare( P, counts )
    use mMaterial
    implicit none
    type(fstr_param_pack) :: P
    type(fstr_setup_counts), intent(in) :: counts

    type(hecmwST_local_mesh), pointer :: hecMESH
    type(fstr_param), pointer :: fstrPARAM
    type(fstr_solid), pointer :: fstrSOLID
    type(fstr_heat), pointer :: fstrHEAT
    type(fstr_dynamic), pointer :: fstrDYNAMIC
    integer(kind=kint) :: n, i, cid, n_totlyr
    real(kind=kreal) :: ee, pp, rho, alpha, thick, alpha_over_mu
    real(kind=kreal) :: beam_radius,                          &
      beam_angle1, beam_angle2, beam_angle3,&
      beam_angle4, beam_angle5, beam_angle6
    type(tshellmat),pointer :: shmat(:)
    logical :: uses_elastic, is_anisotropic

    hecMESH => P%MESH
    fstrPARAM => P%PARAM
    fstrSOLID => P%SOLID
    fstrHEAT => P%HEAT
    fstrDYNAMIC => P%DYN

    fstrSOLID%n_contacts = counts%contact_pairs
    if( counts%contact_pairs>0 ) then
      allocate( fstrSOLID%contacts( counts%contact_pairs ) )
      ! convert SURF_SURF contact to NODE_SURF contact
      call fstr_convert_contact_type( P%MESH )
    endif
    ! before the rotational DOFs of the input are moved to the dummy nodes, to check the DOFs as they are given
    call fstr_setup_TRANSFORM_post( hecMESH, fstrSOLID )
    call fstr_convert_rotation_dof( P )
    call fstr_convert_beam_section( P%MESH )
    call fstr_check_beam_reference( hecMESH, fstrPARAM%solution_type )
    fstrSOLID%n_embeds = counts%embed_pairs
    if( counts%embed_pairs>0 )  allocate( fstrSOLID%embeds( counts%embed_pairs ) )
    if( counts%weld_lines>0 ) allocate( fstrHEAT%weldline( counts%weld_lines ) )
    if( fstrPARAM%solution_type == kstHEAT ) then
      call heat_init_material ( hecMESH, fstrHEAT )
    endif
    if( counts%initial_conditions>0 ) allocate( g_InitialCnd( counts%initial_conditions ) )
    if( counts%steps>0 ) then
      allocate( fstrSOLID%step_ctrl( counts%steps ) )
      do i=1, counts%steps
        call init_stepInfo( fstrSOLID%step_ctrl(i) )
        if( p%PARAM%solution_type==kstDYNAMIC ) then
          fstrSOLID%step_ctrl(i)%num_substep = fstrDYNAMIC%n_step
          fstrSOLID%step_ctrl(i)%initdt      = fstrDYNAMIC%t_delta
          fstrSOLID%step_ctrl(i)%elapsetime  = dble(fstrDYNAMIC%n_step) * fstrDYNAMIC%t_delta
          fstrSOLID%step_ctrl(i)%mindt       = fstrDYNAMIC%t_delta
          fstrSOLID%step_ctrl(i)%maxdt       = fstrDYNAMIC%t_delta
        endif
      end do
    endif
    if( counts%local_coords>0 ) allocate( g_LocalCoordSys(counts%local_coords) )
    allocate( fstrPARAM%ainc(0:counts%autoinc_params) )
    do i=0,counts%autoinc_params
      call init_AincParam( fstrPARAM%ainc(i) )
    end do
    allocate( fstrPARAM%cnvparam(0:counts%converg_params) )
    do i=0,counts%converg_params
      call init_ConvergParam( fstrPARAM%cnvparam(i) )
    end do
    if( counts%time_points>0 ) allocate( fstrPARAM%timepoints(counts%time_points) )
    allocate( fstrPARAM%contactparam(0:counts%contact_params) )
    do i=0,counts%contact_params
      call init_ContactParam( fstrPARAM%contactparam(i) )
    end do
    allocate( fstrPARAM%intprop(counts%interaction_properties) )
    do i=1,counts%interaction_properties
      call init_InteractionProperty( fstrPARAM%intprop(i) )
    end do
    if( counts%contact_interferences>0 )then
      allocate( fstrPARAM%contact_if( counts%contact_interferences ) )
      do i=1,counts%contact_interferences
        call init_Contact_IF( fstrPARAM%contact_if(i) )
      end do
    end if

    P%SOLID%is_33shell = 0
    P%SOLID%is_33beam  = 0

    do i=1,hecMESH%n_elem_type
      n =  hecMESH%elem_type_item(i)
      if (n == 781 .or. n == 761)then
        P%SOLID%is_33shell = 1
      elseif (n == 641)then
        P%SOLID%is_33beam  = 1
      endif
    enddo

    n = counts%materials
    if( hecMESH%material%n_mat>n ) n= hecMESH%material%n_mat
    if( n==0 ) stop "material property not defined!"
    allocate( fstrSOLID%materials( n ) )
    do i = 1, n
      call initMaterial(fstrSOLID%materials(i))
    enddo

    call fstr_solid_init_section( hecMESH, fstrSOLID, fstrPARAM )

    uses_elastic = fstrPARAM%solution_type == kstSTATIC .or. fstrPARAM%solution_type == kstDYNAMIC .or. &
      fstrPARAM%solution_type == kstEIGEN .or. fstrPARAM%solution_type == kstSTATICEIGEN
    if( hecMESH%section%n_sect >0 ) then
      do i=1,hecMESH%section%n_sect
        if( hecMESH%section%sect_type(i) == HECMW_SECT_TYPE_INTERFACE ) cycle
        cid = hecMESH%section%sect_mat_ID_item(i)
        if( cid>n ) stop "Error in material property definition!"
        if( fstrPARAM%nlgeom .or. fstrPARAM%solution_type==kstSTATICEIGEN ) &
          fstrSOLID%materials(cid)%nlgeom_flag = 1
        ! A material without the elastic constants in the mesh stays undefined until its material cards are read
        ! (checked in fstr_setup_finish), as a solid only: a shell or a beam takes its constants from the mesh.
        ! The other analyses, such as the heat one, do not use the elastic constants.
        if( .not. fstr_mesh_has_elastic( hecMESH, cid, rho ) ) then
          fstrSOLID%sections(i)%thickness = hecMESH%section%sect_R_item( hecMESH%section%sect_R_index(i-1) + 1 )
          fstrSOLID%materials(cid)%name = hecMESH%material%mat_name(cid)
          fstrSOLID%materials(cid)%variables(M_DENSITY) = rho
          if( uses_elastic ) then
            if( hecMESH%section%sect_type(i) /= HECMW_SECT_TYPE_SOLID ) call fstr_setup_util_err_stop( '### Error: material '// &
              trim(hecMESH%material%mat_name(cid))//' : a shell or a beam needs the elastic constants in the mesh' )
          else
            fstrSOLID%materials(cid)%mtype = ELASTIC
          endif
          cycle
        endif
        is_anisotropic = fstr_mesh_is_anisotropic( hecMESH, cid )
        if( is_anisotropic .and. hecMESH%section%sect_type(i) == HECMW_SECT_TYPE_SHELL ) &
          call fstr_setup_util_err_stop( '### Error: material '//trim(hecMESH%material%mat_name(cid))// &
          ' : a shell supports only TYPE=ISOTROPIC of *ELASTIC' )
        nullify(shmat)
        call fstr_get_prop(hecMESH,shmat,i,ee,pp,rho,alpha,thick,&
          n_totlyr,alpha_over_mu, &
          beam_radius,beam_angle1,beam_angle2,beam_angle3, &
          beam_angle4,beam_angle5,beam_angle6)
        fstrSOLID%sections(i)%thickness = thick
        fstrSOLID%materials(cid)%name = hecMESH%material%mat_name(cid)
        fstrSOLID%materials(cid)%variables(M_YOUNGS)=ee
        fstrSOLID%materials(cid)%variables(M_POISSON)=pp
        fstrSOLID%materials(cid)%variables(M_DENSITY)=rho
        fstrSOLID%materials(cid)%variables(M_EXPANSION)=alpha
        fstrSOLID%materials(cid)%variables(M_ALPHA_OVER_MU)= alpha_over_mu
        fstrSOLID%materials(cid)%variables(M_BEAM_RADIUS)=beam_radius
        fstrSOLID%materials(cid)%variables(M_BEAM_ANGLE1)=beam_angle1
        fstrSOLID%materials(cid)%variables(M_BEAM_ANGLE2)=beam_angle2
        fstrSOLID%materials(cid)%variables(M_BEAM_ANGLE3)=beam_angle3
        fstrSOLID%materials(cid)%variables(M_BEAM_ANGLE4)=beam_angle4
        fstrSOLID%materials(cid)%variables(M_BEAM_ANGLE5)=beam_angle5
        fstrSOLID%materials(cid)%variables(M_BEAM_ANGLE6)=beam_angle6
        ! an anisotropic material also stays undefined until its material cards are read
        if( .not. ( is_anisotropic .and. uses_elastic ) ) fstrSOLID%materials(cid)%mtype = ELASTIC
        if( hecMESH%section%sect_type(i) == HECMW_SECT_TYPE_SHELL ) then
          fstrSOLID%materials(cid)%totallyr = n_totlyr
          fstrSOLID%materials(cid)%shell_var => shmat
        endif
      enddo
    endif

    call fstr_solid_init_output( fstrSOLID )
  end subroutine fstr_setup_prepare

  !> Processing after all the cards are read: the default step,
  !> the element initialization and the checks, and the result arrays (fstr_setup_post).
  subroutine fstr_setup_finish( P, counts )
    implicit none
    type(fstr_param_pack) :: P
    type(fstr_setup_counts), intent(in) :: counts

    type(hecmwST_local_mesh), pointer :: hecMESH
    type(fstr_param), pointer :: fstrPARAM
    type(fstr_solid), pointer :: fstrSOLID
    type(fstr_dynamic), pointer :: fstrDYNAMIC
    integer(kind=kint) :: n, i

    hecMESH => P%MESH
    fstrPARAM => P%PARAM
    fstrSOLID => P%SOLID
    fstrDYNAMIC => P%DYN

    ! ----- material type judgement. in case of infinitive analysis, nlgeom_flag=0
    if( .not. P%PARAM%nlgeom ) then
      do i=1, counts%materials
        fstrSOLID%materials(i)%nlgeom_flag = 0
      enddo
    endif

    if( associated(fstrSOLID%step_ctrl) )  then
      fstrSOLID%nstep_tot = size(fstrSOLID%step_ctrl)
      call setup_stepInfo_starttime( fstrSOLID%step_ctrl )
    else
      if( p%PARAM%solution_type==kstSTATIC .and. P%PARAM%nlgeom ) then
        write( *,* ) " ERROR: STEP not defined!"
        write( idbg,* ) "ERROR: STEP not defined!"
        call flush(idbg)
        call fstr_abort( HECMW_EXIT_MODEL )
      endif

      if( myrank==0 ) write(*,*)"Step control not defined! Using default step=1"
      fstrSOLID%nstep_tot = 1
      allocate( fstrSOLID%step_ctrl(1) )
      call init_stepInfo( fstrSOLID%step_ctrl(1) )
      if( p%PARAM%solution_type==kstDYNAMIC ) then
        fstrSOLID%step_ctrl(1)%num_substep = fstrDYNAMIC%n_step
        fstrSOLID%step_ctrl(1)%initdt      = fstrDYNAMIC%t_delta
        fstrSOLID%step_ctrl(1)%elapsetime  = dble(fstrDYNAMIC%n_step) * fstrDYNAMIC%t_delta
        fstrSOLID%step_ctrl(1)%mindt       = fstrDYNAMIC%t_delta
        fstrSOLID%step_ctrl(1)%maxdt       = fstrDYNAMIC%t_delta
      endif
      n = fstrSOLID%BOUNDARY_ngrp_tot + fstrSOLID%VELOCITY_ngrp_tot + fstrSOLID%ACCELERATION_ngrp_tot
      if( n>0 ) allocate( fstrSOLID%step_ctrl(1)%Boundary(n) )
      n = 0
      do i = 1, fstrSOLID%BOUNDARY_ngrp_tot
        n = n + 1
        fstrSOLID%step_ctrl(1)%Boundary(n) = fstrSOLID%BOUNDARY_ngrp_GRPID(i)
      enddo
      do i = 1, fstrSOLID%VELOCITY_ngrp_tot
        n = n + 1
        fstrSOLID%step_ctrl(1)%Boundary(n) = fstrSOLID%VELOCITY_ngrp_GRPID(i)
      enddo
      do i = 1, fstrSOLID%ACCELERATION_ngrp_tot
        n = n + 1
        fstrSOLID%step_ctrl(1)%Boundary(n) = fstrSOLID%ACCELERATION_ngrp_GRPID(i)
      enddo
      n = fstrSOLID%CLOAD_ngrp_tot + fstrSOLID%DLOAD_ngrp_tot + fstrSOLID%TEMP_ngrp_tot + fstrSOLID%SPRING_ngrp_tot
      if( n>0 ) allocate( fstrSOLID%step_ctrl(1)%Load(n) )
      n = 0
      do i = 1, fstrSOLID%CLOAD_ngrp_tot
        n = n + 1
        fstrSOLID%step_ctrl(1)%Load(n) = fstrSOLID%CLOAD_ngrp_GRPID(i)
      enddo
      do i = 1, fstrSOLID%DLOAD_ngrp_tot
        n = n + 1
        fstrSOLID%step_ctrl(1)%Load(n) = fstrSOLID%DLOAD_ngrp_GRPID(i)
      enddo
      do i = 1, fstrSOLID%TEMP_ngrp_tot
        n = n + 1
        fstrSOLID%step_ctrl(1)%Load(n) = fstrSOLID%TEMP_ngrp_GRPID(i)
      enddo
      do i = 1, fstrSOLID%SPRING_ngrp_tot
        n = n + 1
        fstrSOLID%step_ctrl(1)%Load(n) = fstrSOLID%SPRING_ngrp_GRPID(i)
      enddo
      n = fstrSOLID%elemact%ELEMACT_egrp_tot
      if( n>0 ) allocate( fstrSOLID%step_ctrl(1)%ElemActivation(n) )
      do i = 1, n
        fstrSOLID%step_ctrl(1)%ElemActivation(i) = fstrSOLID%elemact%ELEMACT_egrp_GRPID(i)
      enddo
    endif

    call fstr_check_material_inputs(hecMESH, fstrSOLID)
    call fstr_check_explicit_step_inputs(fstrSOLID, fstrDYNAMIC, p%PARAM%solution_type)
    call fstr_check_dynamic_displacements(hecMESH, fstrSOLID, fstrDYNAMIC, p%PARAM%solution_type)
    call fstr_check_freq_damping_inputs(fstrSOLID, P%FREQ, fstrDYNAMIC, p%PARAM%solution_type)
    call fstr_check_curing_inputs(hecMESH, fstrSOLID, fstrPARAM)
    call fstr_check_zero_temp(hecMESH, fstrPARAM, fstrSOLID, P%HEAT)
    call fstr_check_TRANSFORM( hecMESH, fstrSOLID, fstrPARAM, P%FREQ )
    call fstr_element_init( hecMESH, fstrSOLID, p%PARAM%solution_type )
    call fstr_check_connector_orientation( hecMESH, fstrSOLID )
    call fstr_init_cure_degree( hecMESH, fstrSOLID )
    call fstr_check_shell_j2_inputs(hecMESH, fstrSOLID, fstrPARAM)
    call fstr_check_up_inputs(hecMESH, fstrSOLID)
    call fstr_check_reduced_inputs(hecMESH, fstrSOLID)
    call fstr_check_ndof4_inputs(hecMESH, p%PARAM%solution_type)
    call fstr_check_shell_gauss_output(hecMESH, fstrSOLID)
    call fstr_check_secopt_inputs(hecMESH, p%PARAM%solution_type)
    call fstr_mat_resolve_recyclepre( hecMESH, P%MAT, fstrPARAM, fstrDYNAMIC )
    if( p%PARAM%solution_type==kstSTATIC .or. p%PARAM%solution_type==kstDYNAMIC .or.   &
      p%PARAM%solution_type==kstEIGEN  .or. p%PARAM%solution_type==kstSTATICEIGEN )  &
      call fstr_solid_alloc( hecMESH, fstrSOLID )

    if( p%PARAM%solution_type == kstHEAT) then
      p%PARAM%fg_irres = fstrSOLID%output_ctrl(3)%frequency
      p%PARAM%fg_iwres = fstrSOLID%output_ctrl(4)%frequency
      p%HEAT%elemact = p%SOLID%elemact
    endif

    call fstr_setup_post( P )
  end subroutine fstr_setup_finish

  !> Frames of the nodes given by !TRANSFORM, and the checks that need them
  subroutine fstr_setup_TRANSFORM_post( hecMESH, fstrSOLID )
    implicit none
    type(hecmwST_local_mesh) :: hecMESH
    type(fstr_solid) :: fstrSOLID

    integer(kind=kint) :: it, ig, ig0, ik, in, iframe, nframe, idofS, idofE, i
    real(kind=kreal) :: frame(3,3), xmin(3), xmax(3), tol
    logical :: on_axis
    character(len=HECMW_MSG_LEN) :: msg

    if( fstrSOLID%TRANSFORM_ngrp_tot == 0 ) return
    if( hecMESH%n_dof /= 3 ) &
      call fstr_setup_util_err_stop( '### Error: !TRANSFORM : only models with three DOFs per node are supported' )

    ! on the axis of TYPE=C: within 1e-8 times the diagonal of the box around all the nodes
    tol = 0.d0
    if( any(fstrSOLID%TRANSFORM_type(1:fstrSOLID%TRANSFORM_ngrp_tot) == 2) ) then
      do i = 1, 3
        xmin(i) = minval(hecMESH%node(i:3*hecMESH%n_node:3))
        xmax(i) = maxval(hecMESH%node(i:3*hecMESH%n_node:3))
      enddo
      call hecmw_allreduce_R( hecMESH, xmin, 3, hecmw_min )
      call hecmw_allreduce_R( hecMESH, xmax, 3, hecmw_max )
      tol = 1.d-8 * dsqrt(dot_product(xmax - xmin, xmax - xmin))
    endif

    allocate( fstrSOLID%node_frame(hecMESH%n_node) )
    fstrSOLID%node_frame(:) = 0
    nframe = 0
    do it = 1, fstrSOLID%TRANSFORM_ngrp_tot
      ig = fstrSOLID%TRANSFORM_ngrp_ID(it)
      do ik = hecMESH%node_group%grp_index(ig-1) + 1, hecMESH%node_group%grp_index(ig)
        in = hecMESH%node_group%grp_item(ik)
        if( fstrSOLID%node_frame(in) /= 0 ) cycle
        nframe = nframe + 1
        fstrSOLID%node_frame(in) = nframe
      enddo
    enddo

    allocate( fstrSOLID%frame_rot(3,3,nframe) )
    allocate( fstrSOLID%frame_on_axis(nframe) )
    allocate( fstrSOLID%frame_src(nframe) )
    fstrSOLID%frame_on_axis(:) = .false.
    fstrSOLID%frame_src(:) = 0
    do it = 1, fstrSOLID%TRANSFORM_ngrp_tot
      ig = fstrSOLID%TRANSFORM_ngrp_ID(it)
      do ik = hecMESH%node_group%grp_index(ig-1) + 1, hecMESH%node_group%grp_index(ig)
        in = hecMESH%node_group%grp_item(ik)
        call fstr_transform_frame( fstrSOLID%TRANSFORM_type(it), fstrSOLID%TRANSFORM_ab(6*it-5:6*it), &
          hecMESH%node(3*in-2:3*in), tol, frame, on_axis )
        iframe = fstrSOLID%node_frame(in)
        if( fstrSOLID%frame_src(iframe) == 0 ) then
          fstrSOLID%frame_rot(:,:,iframe) = frame
          fstrSOLID%frame_on_axis(iframe) = on_axis
          fstrSOLID%frame_src(iframe) = it
        else if( maxval(abs(fstrSOLID%frame_rot(:,:,iframe) - frame)) > 1.d-12 ) then
          write(msg,'(a,i0,4a)') '### Error: !TRANSFORM : node ', hecMESH%global_node_ID(in), &
            ' is given two different coordinate systems, by NGRP=', &
            trim(hecMESH%node_group%grp_name(fstrSOLID%TRANSFORM_ngrp_ID(fstrSOLID%frame_src(iframe)))), &
            ' and NGRP=', trim(hecMESH%node_group%grp_name(ig))
          call fstr_setup_util_err_stop( trim(msg) )
        endif
      enddo
    enddo

    do ig0 = 1, fstrSOLID%BOUNDARY_ngrp_tot
      idofS = fstrSOLID%BOUNDARY_ngrp_type(ig0) / 10
      idofE = fstrSOLID%BOUNDARY_ngrp_type(ig0) - 10*idofS
      if( idofE <= 3 ) cycle
      ig = fstrSOLID%BOUNDARY_ngrp_ID(ig0)
      do ik = hecMESH%node_group%grp_index(ig-1) + 1, hecMESH%node_group%grp_index(ig)
        in = hecMESH%node_group%grp_item(ik)
        if( fstrSOLID%node_frame(in) == 0 ) cycle
        write(msg,'(a,i0,a,i0,a)') '### Error: !TRANSFORM : DOF ', max(idofS, 4), &
          ' of !BOUNDARY is given to node ', hecMESH%global_node_ID(in), &
          ', which has a local coordinate system; only DOFs 1-3 can be given'
        call fstr_setup_util_err_stop( trim(msg) )
      enddo
    enddo
    do ig0 = 1, fstrSOLID%CLOAD_ngrp_tot
      if( fstrSOLID%CLOAD_ngrp_DOF(ig0) <= 3 ) cycle
      ig = fstrSOLID%CLOAD_ngrp_ID(ig0)
      do ik = hecMESH%node_group%grp_index(ig-1) + 1, hecMESH%node_group%grp_index(ig)
        in = hecMESH%node_group%grp_item(ik)
        if( fstrSOLID%node_frame(in) == 0 ) cycle
        write(msg,'(a,i0,a,i0,a)') '### Error: !TRANSFORM : DOF ', fstrSOLID%CLOAD_ngrp_DOF(ig0), &
          ' of !CLOAD is given to node ', hecMESH%global_node_ID(in), &
          ', which has a local coordinate system; only DOFs 1-3 can be given'
        call fstr_setup_util_err_stop( trim(msg) )
      enddo
    enddo

    if( fstrSOLID%BOUNDARY_ngrp_tot > 0 ) call fstr_transform_warn_mixed( hecMESH, fstrSOLID, &
      '!BOUNDARY', fstrSOLID%BOUNDARY_ngrp_ID(1:fstrSOLID%BOUNDARY_ngrp_tot), &
      fstrSOLID%BOUNDARY_ngrp_type(1:fstrSOLID%BOUNDARY_ngrp_tot)/10, &
      mod(fstrSOLID%BOUNDARY_ngrp_type(1:fstrSOLID%BOUNDARY_ngrp_tot), 10), &
      fstrSOLID%BOUNDARY_ngrp_val(1:fstrSOLID%BOUNDARY_ngrp_tot) == 0.d0 )
    if( fstrSOLID%CLOAD_ngrp_tot > 0 ) call fstr_transform_warn_mixed( hecMESH, fstrSOLID, &
      '!CLOAD', fstrSOLID%CLOAD_ngrp_ID(1:fstrSOLID%CLOAD_ngrp_tot), &
      fstrSOLID%CLOAD_ngrp_DOF(1:fstrSOLID%CLOAD_ngrp_tot), &
      fstrSOLID%CLOAD_ngrp_DOF(1:fstrSOLID%CLOAD_ngrp_tot), &
      spread( .false., 1, fstrSOLID%CLOAD_ngrp_tot ) )
  end subroutine fstr_setup_TRANSFORM_post

  !> Warn about each node group of a card (!BOUNDARY or !CLOAD) that has both nodes with a
  !> local coordinate system and nodes without: the card is then taken in the local axes on
  !> the former and in the global axes on the latter. The nodes are counted over all ranks.
  !> A node with a local coordinate system is counted only if a local axis of a DOF given to
  !> the node group (dofS to dofE of each row) differs from the global axis of that DOF:
  !> where they are the same the result does not depend on the coordinate system. A local
  !> axis opposite to the global one counts as the same if every row that gives the DOF to
  !> the node group holds it at zero (zero(:) of the row): zero is the same in both.
  subroutine fstr_transform_warn_mixed( hecMESH, fstrSOLID, card, grp_ID, dofS, dofE, zero )
    implicit none
    type(hecmwST_local_mesh) :: hecMESH
    type(fstr_solid) :: fstrSOLID
    character(len=*), intent(in) :: card
    integer(kind=kint), intent(in) :: grp_ID(:), dofS(:), dofE(:)
    logical, intent(in) :: zero(:)

    integer(kind=kint) :: ig0, ig, ik, in, it, ngrp, idof
    integer(kind=kint), allocatable :: nn(:), src(:)
    logical, allocatable :: given(:,:), signed(:,:)
    logical, allocatable :: done(:)
    character(len=1024) :: msg
    character(len=32) :: num(2)

    ! nn(2*ig-1), nn(2*ig): nodes of node group ig with and without a local coordinate system
    ngrp = hecMESH%node_group%n_grp
    allocate( nn(2*ngrp), done(ngrp), src(fstrSOLID%TRANSFORM_ngrp_tot), given(3,ngrp), signed(3,ngrp) )
    nn(:) = 0
    ! given(idof,ig): DOF idof is given to node group ig
    ! signed(idof,ig): by a row whose result depends on the sign of the axis
    given(:,:) = .false.
    signed(:,:) = .false.
    do ig0 = 1, size(grp_ID)
      do idof = max(dofS(ig0), 1), min(dofE(ig0), 3)
        given(idof,grp_ID(ig0)) = .true.
        if( .not. zero(ig0) ) signed(idof,grp_ID(ig0)) = .true.
      enddo
    enddo
    done(:) = .false.
    do ig0 = 1, size(grp_ID)
      ig = grp_ID(ig0)
      if( done(ig) ) cycle
      done(ig) = .true.
      do ik = hecMESH%node_group%grp_index(ig-1) + 1, hecMESH%node_group%grp_index(ig)
        in = hecMESH%node_group%grp_item(ik)
        if( in > hecMESH%nn_internal ) cycle
        if( fstrSOLID%node_frame(in) == 0 ) then
          nn(2*ig) = nn(2*ig) + 1
        else if( axes_differ( fstrSOLID%node_frame(in), ig ) ) then
          nn(2*ig-1) = nn(2*ig-1) + 1
        endif
      enddo
    enddo
    call hecmw_allreduce_I( hecMESH, nn, 2*ngrp, hecmw_sum )

    done(:) = .false.
    do ig0 = 1, size(grp_ID)
      ig = grp_ID(ig0)
      if( done(ig) ) cycle
      done(ig) = .true.
      if( nn(2*ig-1) == 0 .or. nn(2*ig) == 0 ) cycle
      ! the !TRANSFORM cards that gave the local coordinate systems of this node group
      src(:) = 0
      do ik = hecMESH%node_group%grp_index(ig-1) + 1, hecMESH%node_group%grp_index(ig)
        in = hecMESH%node_group%grp_item(ik)
        if( in > hecMESH%nn_internal ) cycle
        if( fstrSOLID%node_frame(in) == 0 ) cycle
        if( .not. axes_differ( fstrSOLID%node_frame(in), ig ) ) cycle
        src(fstrSOLID%frame_src(fstrSOLID%node_frame(in))) = 1
      enddo
      call hecmw_allreduce_I( hecMESH, src, size(src), hecmw_max )
      if( myrank /= 0 ) cycle
      write(num(1),'(i0)') nn(2*ig-1)
      write(num(2),'(i0)') nn(2*ig)
      msg = '### Warning: !TRANSFORM : node group '//trim(hecMESH%node_group%grp_name(ig))// &
        ' of '//card//' has '//trim(num(1))//' node(s) with a local coordinate system (NGRP='
      do it = 1, size(src)
        if( src(it) == 0 ) cycle
        if( msg(len_trim(msg):len_trim(msg)) /= '=' ) msg = trim(msg)//','
        if( len_trim(msg) > 800 ) then   ! keep room for the rest of the line
          msg = trim(msg)//'...'
          exit
        endif
        msg = trim(msg)//trim(hecMESH%node_group%grp_name(fstrSOLID%TRANSFORM_ngrp_ID(it)))
      enddo
      msg = trim(msg)//') and '//trim(num(2))//' without; each node is taken in its own axes'
      write(*,'(a)') trim(msg)
      write(ILOG,'(a)') trim(msg)
    enddo
    deallocate( nn, done, src, given, signed )

  contains

    !> a local axis of frame iframe, among the DOFs given to node group ig, is not the
    !> global axis of the same DOF (off by more than 1e-10, or opposite where the sign counts)
    logical function axes_differ( iframe, ig )
      integer(kind=kint), intent(in) :: iframe, ig
      integer(kind=kint) :: idof, j
      axes_differ = .false.
      do idof = 1, 3
        if( .not. given(idof,ig) ) cycle
        if( fstrSOLID%frame_rot(idof,idof,iframe) < 0.d0 .and. signed(idof,ig) ) axes_differ = .true.
        do j = 1, 3
          if( j /= idof .and. abs(fstrSOLID%frame_rot(idof,j,iframe)) > 1.d-10 ) axes_differ = .true.
        enddo
      enddo
    end function axes_differ
  end subroutine fstr_transform_warn_mixed

  !> frame(k,:) = local axis k of a !TRANSFORM, in global components, at the node of the
  !> initial coordinates x0. TYPE=R: point a on local axis 1 and point b in the plane of local
  !> axes 1 and 2, the origin at the global origin, as !ORIENTATION, DEFINITION=COORDINATES
  !> without point c. TYPE=C: points a and b on the axis, local axes 1, 2, 3 = r, theta, z,
  !> z from a to b. On the axis (r <= tol) local axes 1 and 2 are a pair normal to the axis.
  subroutine fstr_transform_frame( itype, ab, x0, tol, frame, on_axis )
    implicit none
    integer(kind=kint), intent(in) :: itype
    real(kind=kreal), intent(in) :: ab(6), x0(3), tol
    real(kind=kreal), intent(out) :: frame(3,3)
    logical, intent(out) :: on_axis
    real(kind=kreal) :: t(3), r(3)

    on_axis = .false.
    if( itype == 1 ) then
      frame(1,:) = ab(1:3) / dsqrt(dot_product(ab(1:3), ab(1:3)))
      call cross_product( frame(1,:), ab(4:6), t )
      frame(3,:) = t / dsqrt(dot_product(t, t))
    else
      t = ab(4:6) - ab(1:3)
      frame(3,:) = t / dsqrt(dot_product(t, t))
      r = x0 - ab(1:3)
      r = r - dot_product(r, frame(3,:)) * frame(3,:)
      if( dsqrt(dot_product(r, r)) <= tol ) then
        on_axis = .true.
        r = 0.d0
        r(minloc(abs(frame(3,:)), 1)) = 1.d0
        r = r - dot_product(r, frame(3,:)) * frame(3,:)
      endif
      frame(1,:) = r / dsqrt(dot_product(r, r))
    endif
    call cross_product( frame(3,:), frame(1,:), t )
    frame(2,:) = t
  end subroutine fstr_transform_frame

  !> Checks of the !TRANSFORM against the other conditions of the model
  subroutine fstr_check_TRANSFORM( hecMESH, fstrSOLID, fstrPARAM, fstrFREQ )
    implicit none
    type(hecmwST_local_mesh) :: hecMESH
    type(fstr_solid) :: fstrSOLID
    type(fstr_param) :: fstrPARAM
    type(fstr_freqanalysis) :: fstrFREQ

    integer(kind=kint), allocatable :: dofset(:,:)
    logical, allocatable :: nonzero(:), lbc(:)
    integer(kind=kint) :: ig0, ig, ik, in, iframe, idof, idofS, idofE, istep, grpid, i, j, k, nd, grp(2)
    integer(kind=kint) :: itype, icel
    character(len=512) :: msg

    if( fstrSOLID%TRANSFORM_ngrp_tot == 0 ) return

    ! the last nodes of an element 641, 761 or 781 hold the rotations of the first ones
    do itype = 1, hecMESH%n_elem_type
      select case( hecMESH%elem_type_item(itype) )
      case( 641 )
        k = 2
      case( 761 )
        k = 3
      case( 781 )
        k = 4
      case default
        cycle
      end select
      do icel = hecMESH%elem_type_index(itype-1) + 1, hecMESH%elem_type_index(itype)
        do j = hecMESH%elem_node_index(icel-1) + k + 1, hecMESH%elem_node_index(icel)
          in = hecMESH%elem_node_item(j)
          if( fstrSOLID%node_frame(in) == 0 ) cycle
          write(msg,'(a,i0,a)') '### Error: !TRANSFORM : node ', hecMESH%global_node_ID(in), &
            ' holds the rotation of an element 641, 761 or 781 and cannot have a local coordinate system'
          call fstr_setup_util_err_stop( trim(msg) )
        enddo
      enddo
    enddo

    ! ROT_CENTER moves the nodes of the group and its center in global axes
    do ig0 = 1, fstrSOLID%BOUNDARY_ngrp_tot + fstrSOLID%CLOAD_ngrp_tot
      if( ig0 <= fstrSOLID%BOUNDARY_ngrp_tot ) then
        if( fstrSOLID%BOUNDARY_ngrp_rotID(ig0) <= 0 ) cycle
        grp = (/ fstrSOLID%BOUNDARY_ngrp_ID(ig0), fstrSOLID%BOUNDARY_ngrp_centerID(ig0) /)
      else
        i = ig0 - fstrSOLID%BOUNDARY_ngrp_tot
        if( fstrSOLID%CLOAD_ngrp_rotID(i) <= 0 ) cycle
        grp = (/ fstrSOLID%CLOAD_ngrp_ID(i), fstrSOLID%CLOAD_ngrp_centerID(i) /)
      endif
      do j = 1, 2
        ig = grp(j)
        do ik = hecMESH%node_group%grp_index(ig-1) + 1, hecMESH%node_group%grp_index(ig)
          in = hecMESH%node_group%grp_item(ik)
          if( fstrSOLID%node_frame(in) == 0 ) cycle
          write(msg,'(a,i0,a)') '### Error: !TRANSFORM : ROT_CENTER cannot be used for node ', hecMESH%global_node_ID(in), &
            ', which has a local coordinate system'
          call fstr_setup_util_err_stop( trim(msg) )
        enddo
      enddo
    enddo

    ! nodes with a boundary condition in local axes
    allocate( lbc(hecMESH%n_node) )
    lbc(:) = .false.
    do ig0 = 1, fstrSOLID%BOUNDARY_ngrp_tot
      if( fstrSOLID%BOUNDARY_ngrp_rotID(ig0) > 0 ) cycle
      ig = fstrSOLID%BOUNDARY_ngrp_ID(ig0)
      do ik = hecMESH%node_group%grp_index(ig-1) + 1, hecMESH%node_group%grp_index(ig)
        in = hecMESH%node_group%grp_item(ik)
        if( fstrSOLID%node_frame(in) > 0 ) lbc(in) = .true.
      enddo
    enddo

    ! the slave of an !EQUATION is eliminated with its global DOFs
    do i = 1, hecMESH%mpc%n_mpc
      in = hecMESH%mpc%mpc_item(hecMESH%mpc%mpc_index(i-1)+1)
      if( .not. lbc(in) ) cycle
      write(msg,'(a,i0,a)') '### Error: !TRANSFORM : node ', hecMESH%global_node_ID(in), &
        ', the slave of an !EQUATION, cannot have a boundary condition in local axes'
      call fstr_setup_util_err_stop( trim(msg) )
    enddo

    ! the Lagrange multipliers of contact pairs and !EMBED with SLAGRANGE act on the global DOFs
    nd = 0
    if( fstrPARAM%contact_algo == kcaSLagrange .and. &
      & ( fstrPARAM%solution_type == kstSTATIC .or. fstrPARAM%solution_type == kstSTATICEIGEN &
      & .or. fstrPARAM%solution_type == kstDYNAMIC ) ) then
      do i = 1, fstrSOLID%n_contacts
        do j = 1, size(fstrSOLID%contacts(i)%slave)
          if( lbc(fstrSOLID%contacts(i)%slave(j)) ) nd = fstrSOLID%contacts(i)%slave(j)
        enddo
        do j = 1, size(fstrSOLID%contacts(i)%master)
          do ik = 1, size(fstrSOLID%contacts(i)%master(j)%nodes)
            if( lbc(fstrSOLID%contacts(i)%master(j)%nodes(ik)) ) nd = fstrSOLID%contacts(i)%master(j)%nodes(ik)
          enddo
        enddo
      enddo
      do i = 1, fstrSOLID%n_embeds
        do j = 1, size(fstrSOLID%embeds(i)%slave)
          if( lbc(fstrSOLID%embeds(i)%slave(j)) ) nd = fstrSOLID%embeds(i)%slave(j)
        enddo
        do j = 1, size(fstrSOLID%embeds(i)%master)
          do ik = 1, size(fstrSOLID%embeds(i)%master(j)%nodes)
            if( lbc(fstrSOLID%embeds(i)%master(j)%nodes(ik)) ) nd = fstrSOLID%embeds(i)%master(j)%nodes(ik)
          enddo
        enddo
      enddo
    endif
    if( nd > 0 ) then
      write(msg,'(a,i0,a)') '### Error: !TRANSFORM : node ', hecMESH%global_node_ID(nd), &
        ' belongs to a contact pair or an !EMBED with !CONTACT_ALGO, TYPE=SLAGRANGE' // &
        ' and cannot have a boundary condition in local axes'
      call fstr_setup_util_err_stop( trim(msg) )
    endif
    deallocate( lbc )

    ! !VELOCITY and !ACCELERATION constrain the global DOFs; TYPE=INITIAL only gives initial values
    do ig0 = 1, fstrSOLID%VELOCITY_ngrp_tot
      if( fstrSOLID%VELOCITY_type == kbcInitial ) cycle
      ig = fstrSOLID%VELOCITY_ngrp_ID(ig0)
      do ik = hecMESH%node_group%grp_index(ig-1) + 1, hecMESH%node_group%grp_index(ig)
        in = hecMESH%node_group%grp_item(ik)
        if( fstrSOLID%node_frame(in) == 0 ) cycle
        write(msg,'(a,i0,a)') '### Error: !TRANSFORM : !VELOCITY cannot be given to node ', hecMESH%global_node_ID(in), &
          ', which has a local coordinate system'
        call fstr_setup_util_err_stop( trim(msg) )
      enddo
    enddo
    do ig0 = 1, fstrSOLID%ACCELERATION_ngrp_tot
      if( fstrSOLID%ACCELERATION_type == kbcInitial ) cycle
      ig = fstrSOLID%ACCELERATION_ngrp_ID(ig0)
      do ik = hecMESH%node_group%grp_index(ig-1) + 1, hecMESH%node_group%grp_index(ig)
        in = hecMESH%node_group%grp_item(ik)
        if( fstrSOLID%node_frame(in) == 0 ) cycle
        write(msg,'(a,i0,a)') '### Error: !TRANSFORM : !ACCELERATION cannot be given to node ', hecMESH%global_node_ID(in), &
          ', which has a local coordinate system'
        call fstr_setup_util_err_stop( trim(msg) )
      enddo
    enddo
    do ig0 = 1, fstrFREQ%FACC_ngrp_tot
      ig = fstrFREQ%FACC_ngrp_ID(ig0)
      do ik = hecMESH%node_group%grp_index(ig-1) + 1, hecMESH%node_group%grp_index(ig)
        in = hecMESH%node_group%grp_item(ik)
        if( fstrSOLID%node_frame(in) == 0 ) cycle
        write(msg,'(a,i0,a)') '### Error: !TRANSFORM : !FACCELERATION cannot be given to node ', hecMESH%global_node_ID(in), &
          ', which has a local coordinate system'
        call fstr_setup_util_err_stop( trim(msg) )
      enddo
    enddo
    ! !SPRING and !FLOAD on nodes act along the global axes; stopped, so that giving them the local axes
    ! later does not change the results of inputs accepted now
    do ig0 = 1, fstrSOLID%SPRING_ngrp_tot
      ig = fstrSOLID%SPRING_ngrp_ID(ig0)
      do ik = hecMESH%node_group%grp_index(ig-1) + 1, hecMESH%node_group%grp_index(ig)
        in = hecMESH%node_group%grp_item(ik)
        if( fstrSOLID%node_frame(in) == 0 ) cycle
        write(msg,'(a,i0,a)') '### Error: !TRANSFORM : !SPRING cannot be given to node ', hecMESH%global_node_ID(in), &
          ', which has a local coordinate system'
        call fstr_setup_util_err_stop( trim(msg) )
      enddo
    enddo
    do ig0 = 1, fstrFREQ%FLOAD_ngrp_tot
      if( fstrFREQ%FLOAD_ngrp_TYPE(ig0) /= kFLOADTYPE_NODE ) cycle
      ig = fstrFREQ%FLOAD_ngrp_ID(ig0)
      do ik = hecMESH%node_group%grp_index(ig-1) + 1, hecMESH%node_group%grp_index(ig)
        in = hecMESH%node_group%grp_item(ik)
        if( fstrSOLID%node_frame(in) == 0 ) cycle
        write(msg,'(a,i0,a)') '### Error: !TRANSFORM : !FLOAD cannot be given to node ', hecMESH%global_node_ID(in), &
          ', which has a local coordinate system'
        call fstr_setup_util_err_stop( trim(msg) )
      enddo
    enddo

    if( .not. any(fstrSOLID%frame_on_axis) ) return

    ! On the axis of TYPE=C local axes 1 and 2 are arbitrary. Accepted are the sets of local DOFs
    ! that a rotation about the axis keeps, {3}, {1,2} and {1,2,3}, with the value 0 on local DOFs
    ! 1 and 2, in every step and over all the groups (step 0, as in explicit dynamic analysis,
    ! which does not look at the steps). The bits 0, 1, 2 of dofset stand for local DOFs 1, 2, 3.
    allocate( dofset(0:fstrSOLID%nstep_tot, size(fstrSOLID%frame_on_axis)) )
    allocate( nonzero(size(fstrSOLID%frame_on_axis)) )
    dofset(:,:) = 0
    nonzero(:) = .false.
    do ig0 = 1, fstrSOLID%BOUNDARY_ngrp_tot
      if( fstrSOLID%BOUNDARY_ngrp_rotID(ig0) > 0 ) cycle
      grpid = fstrSOLID%BOUNDARY_ngrp_GRPID(ig0)
      idofS = fstrSOLID%BOUNDARY_ngrp_type(ig0) / 10
      idofE = fstrSOLID%BOUNDARY_ngrp_type(ig0) - 10*idofS
      ig = fstrSOLID%BOUNDARY_ngrp_ID(ig0)
      do ik = hecMESH%node_group%grp_index(ig-1) + 1, hecMESH%node_group%grp_index(ig)
        in = hecMESH%node_group%grp_item(ik)
        iframe = fstrSOLID%node_frame(in)
        if( iframe == 0 ) cycle
        if( .not. fstrSOLID%frame_on_axis(iframe) ) cycle
        do idof = idofS, idofE
          if( idof <= 2 .and. fstrSOLID%BOUNDARY_ngrp_istot(ig0) /= 0 ) then
            write(msg,'(3a,i0,a)') '### Error: !TRANSFORM, NGRP=', &
              trim(hecMESH%node_group%grp_name(fstrSOLID%TRANSFORM_ngrp_ID(fstrSOLID%frame_src(iframe)))), &
              ', TYPE=C : node ', hecMESH%global_node_ID(in), ' lies on the axis; TOTAL is not allowed for local DOF 1 or 2 there'
            call fstr_setup_util_err_stop( trim(msg) )
          endif
          if( idof <= 2 .and. fstrSOLID%BOUNDARY_ngrp_val(ig0) /= 0.d0 ) nonzero(iframe) = .true.
          dofset(0,iframe) = ibset( dofset(0,iframe), idof-1 )
          do istep = 1, fstrSOLID%nstep_tot
            if( fstr_isBoundaryActive( fstrSOLID, grpid, istep ) ) &
              & dofset(istep,iframe) = ibset( dofset(istep,iframe), idof-1 )
          enddo
        enddo
      enddo
    enddo
    do in = 1, hecMESH%n_node
      iframe = fstrSOLID%node_frame(in)
      if( iframe == 0 ) cycle
      if( .not. fstrSOLID%frame_on_axis(iframe) ) cycle
      if( .not. nonzero(iframe) .and. all( dofset(:,iframe) == 0 .or. dofset(:,iframe) == 3 .or. &
        & dofset(:,iframe) == 4 .or. dofset(:,iframe) == 7 ) ) cycle
      write(msg,'(3a,i0,2a)') '### Error: !TRANSFORM, NGRP=', &
        trim(hecMESH%node_group%grp_name(fstrSOLID%TRANSFORM_ngrp_ID(fstrSOLID%frame_src(iframe)))), &
        ', TYPE=C : node ', hecMESH%global_node_ID(in), ' lies on the axis; there, constrain local DOF 3 only,', &
        ' or local DOFs 1 and 2 (and 3) with the value 0. Remove the node from the node group of the !TRANSFORM'
      call fstr_setup_util_err_stop( trim(msg) )
    enddo
    do ig0 = 1, fstrSOLID%CLOAD_ngrp_tot
      if( fstrSOLID%CLOAD_ngrp_rotID(ig0) > 0 ) cycle
      if( fstrSOLID%CLOAD_ngrp_DOF(ig0) > 2 .or. fstrSOLID%CLOAD_ngrp_val(ig0) == 0.d0 ) cycle
      ig = fstrSOLID%CLOAD_ngrp_ID(ig0)
      do ik = hecMESH%node_group%grp_index(ig-1) + 1, hecMESH%node_group%grp_index(ig)
        in = hecMESH%node_group%grp_item(ik)
        iframe = fstrSOLID%node_frame(in)
        if( iframe == 0 ) cycle
        if( .not. fstrSOLID%frame_on_axis(iframe) ) cycle
        write(msg,'(3a,i0,a)') '### Error: !TRANSFORM, NGRP=', &
          trim(hecMESH%node_group%grp_name(fstrSOLID%TRANSFORM_ngrp_ID(fstrSOLID%frame_src(iframe)))), &
          ', TYPE=C : node ', hecMESH%global_node_ID(in), ' lies on the axis; !CLOAD cannot be given in local DOF 1 or 2 there'
        call fstr_setup_util_err_stop( trim(msg) )
      enddo
    enddo
    deallocate( dofset )
    deallocate( nonzero )
  end subroutine fstr_check_TRANSFORM

  subroutine fstr_check_up_inputs(hecMESH, fstrSOLID)
    type(hecmwST_local_mesh), intent(in) :: hecMESH
    type(fstr_solid), intent(in) :: fstrSOLID
    integer(kind=kint) :: i, isect, mtype

    do i = 1, hecMESH%n_elem
      if( hecMESH%elem_type(i) /= 361 ) cycle
      isect = hecMESH%section_ID(i)
      if( fstrSOLID%sections(isect)%elemopt361 /= kel361UP ) cycle
      if( .not.associated(fstrSOLID%elements(i)%gausses) ) cycle
      mtype = fstrSOLID%elements(i)%gausses(1)%pMaterial%mtype
      if( .not.isElastoplastic(mtype) .and. .not.isCreep(mtype) ) cycle
      write(*,*) '###ERROR### : Elastoplastic and creep materials are not supported by FORM361=UP'
      write(ILOG,*) '###ERROR### : Elastoplastic and creep materials are not supported by FORM361=UP'
      call hecmw_abort(hecmw_comm_get_comm())
    enddo
  end subroutine fstr_check_up_inputs

  !> !MODAL_DAMPING damps the modes, which only the frequency response analysis superposes.
  !> The frequency response analysis has no damping matrix, so the damping of the materials is not used.
  subroutine fstr_check_freq_damping_inputs(fstrSOLID, fstrFREQ, fstrDYNAMIC, solution_type)
    type(fstr_solid), intent(in) :: fstrSOLID
    type(fstr_freqanalysis), intent(in) :: fstrFREQ
    type(fstr_dynamic), intent(in) :: fstrDYNAMIC
    integer(kind=kint), intent(in) :: solution_type
    integer(kind=kint) :: i
    logical :: is_freq

    is_freq = ( solution_type == kstDYNAMIC .and. fstrDYNAMIC%idx_resp == 2 )
    if( .not.is_freq .and. fstrFREQ%MDAMP_tot > 0 ) then
      write(*,*) '### WARNING: !MODAL_DAMPING is ignored except in the frequency response analysis'
      write(ILOG,*) '### WARNING: !MODAL_DAMPING is ignored except in the frequency response analysis'
    endif
    if( .not.is_freq ) return
    do i = 1, size(fstrSOLID%materials)
      if( .not.fstrSOLID%materials(i)%is_elem_Rayleigh_damping ) cycle
      write(*,*) '### WARNING: !DAMPING is ignored in the frequency response analysis: ', &
        trim(fstrSOLID%materials(i)%name)
      write(ILOG,*) '### WARNING: !DAMPING is ignored in the frequency response analysis: ', &
        trim(fstrSOLID%materials(i)%name)
    enddo
  end subroutine fstr_check_freq_damping_inputs

  !> The explicit dynamic analysis builds the effective mass once from the time increment, and its
  !> central difference assumes the same time increment throughout the analysis. The increments are
  !> neither changed by INC_TYPE=AUTO nor shortened at the end of a step, so ETIME must be a multiple
  !> of the time increment. TIMEPOINTS is not allowed, since it shortens the increments.
  subroutine fstr_check_explicit_step_inputs(fstrSOLID, fstrDYNAMIC, solution_type)
    type(fstr_solid), intent(in) :: fstrSOLID
    type(fstr_dynamic), intent(in) :: fstrDYNAMIC
    integer(kind=kint), intent(in) :: solution_type
    integer(kind=kint) :: i, n
    real(kind=kreal) :: dt1

    if( solution_type /= kstDYNAMIC ) return
    if( fstrDYNAMIC%idx_eqa /= 11 .or. fstrDYNAMIC%idx_resp /= 1 ) return
    dt1 = fstrSOLID%step_ctrl(1)%initdt
    do i = 2, fstrSOLID%nstep_tot
      if( dabs(fstrSOLID%step_ctrl(i)%initdt - dt1) <= 1.d-12*dabs(dt1) ) cycle
      write(*,*) '###ERROR### : Explicit dynamic analysis requires the same time increment in all steps'
      write(ILOG,*) '###ERROR### : Explicit dynamic analysis requires the same time increment in all steps'
      call fstr_abort( HECMW_EXIT_MODEL )
    enddo
    do i = 1, fstrSOLID%nstep_tot
      if( fstrSOLID%step_ctrl(i)%inc_type == stepAutoInc ) then
        write(*,'(a,i0)') '###ERROR### : Explicit dynamic analysis does not support INC_TYPE=AUTO in !STEP ', i
        write(ILOG,'(a,i0)') '###ERROR### : Explicit dynamic analysis does not support INC_TYPE=AUTO in !STEP ', i
        call fstr_abort( HECMW_EXIT_MODEL )
      endif
      if( fstrSOLID%step_ctrl(i)%timepoint_id > 0 ) then
        write(*,'(a,i0)') '###ERROR### : Explicit dynamic analysis does not support TIMEPOINTS in !STEP ', i
        write(ILOG,'(a,i0)') '###ERROR### : Explicit dynamic analysis does not support TIMEPOINTS in !STEP ', i
        call fstr_abort( HECMW_EXIT_MODEL )
      endif
      n = nint( fstrSOLID%step_ctrl(i)%elapsetime / fstrSOLID%step_ctrl(i)%initdt )
      if( dabs(dble(n)*fstrSOLID%step_ctrl(i)%initdt - fstrSOLID%step_ctrl(i)%elapsetime) &
        & <= 1.d-6*fstrSOLID%step_ctrl(i)%initdt ) cycle
      write(*,'(a,i0)') '###ERROR### : Explicit dynamic analysis requires ETIME to be a multiple of the time increment'// &
        & ' in !STEP ', i
      write(ILOG,'(a,i0)') '###ERROR### : Explicit dynamic analysis requires ETIME to be a multiple of the time increment'// &
        & ' in !STEP ', i
      call fstr_abort( HECMW_EXIT_MODEL )
    enddo
  end subroutine fstr_check_explicit_step_inputs

  !> The implicit dynamic analysis imposes the change of !BOUNDARY in each increment, so a value given at the start of
  !> a step must be 0, the value at the end of the last step, or the displacement by the changes in the steps before.
  !> The restarted analysis is not checked, since its input does not have the conditions before the restart, nor are
  !> the fluid elements, whose unknowns are not displacements.
  subroutine fstr_check_dynamic_displacements(hecMESH, fstrSOLID, fstrDYNAMIC, solution_type)
    type(hecmwST_local_mesh), intent(in) :: hecMESH
    type(fstr_solid), intent(in) :: fstrSOLID
    type(fstr_dynamic), intent(in) :: fstrDYNAMIC
    integer(kind=kint), intent(in) :: solution_type
    integer(kind=kint) :: istep, in, idof, ndof
    real(kind=kreal), allocatable :: val(:,:), last(:,:), disp(:,:)
    logical, allocatable :: given(:,:)
    character(len=16) :: rot, cval, cstart
    character(len=512) :: msg

    if( solution_type /= kstDYNAMIC ) return
    if( fstrDYNAMIC%idx_eqa == 11 .or. fstrDYNAMIC%idx_resp /= 1 ) return
    if( fstrDYNAMIC%restart_nout < 0 .or. hecMESH%n_dof == 4 ) return

    ndof = hecMESH%n_dof
    allocate( val(ndof+3,hecMESH%n_node), last(ndof+3,hecMESH%n_node), disp(ndof+3,hecMESH%n_node) )
    allocate( given(ndof+3,hecMESH%n_node) )
    last(:,:) = 0.d0
    disp(:,:) = 0.d0
    do istep = 1, fstrSOLID%nstep_tot
      call fstr_boundary_values( hecMESH, fstrSOLID, istep, fstrSOLID%step_ctrl(istep)%starttime, val, given )
      do in = 1, hecMESH%n_node
        do idof = 1, ndof+3
          if( val(idof,in) == 0.d0 ) cycle
          if( dabs(val(idof,in) - last(idof,in)) <= 1.d-4*dabs(val(idof,in)) ) cycle
          if( dabs(val(idof,in) - disp(idof,in)) <= 1.d-4*dabs(val(idof,in)) ) cycle
          rot = ''
          if( idof > ndof ) rot = ', ROT_CENTER'
          write(cval,'(1pe12.4)') val(idof,in)
          cstart = '0'
          if( dabs(disp(idof,in)) > 1.d-6*dabs(val(idof,in)) ) write(cstart,'(1pe12.4)') disp(idof,in)
          write(msg,'(3a,i0,a,i0,3a,i0,3a)') '### Error: !BOUNDARY', trim(rot), ' : node ', hecMESH%global_node_ID(in), &
            ', dof ', merge(idof-ndof, idof, idof>ndof), ' has the value ', trim(adjustl(cval)), &
            ' at the start of step ', istep, '. The implicit dynamic analysis imposes only the change from that time;'// &
            ' specify by AMP an amplitude with which the value starts from ', trim(adjustl(cstart)), ' at that time'
          call fstr_setup_util_err_stop( trim(msg) )
        enddo
      enddo
      if( istep == fstrSOLID%nstep_tot ) exit
      call fstr_boundary_values( hecMESH, fstrSOLID, istep, fstrSOLID%step_ctrl(istep+1)%starttime, last, given )
      disp(:,:) = merge( disp(:,:) + last(:,:) - val(:,:), 0.d0, given(:,:) )
    enddo
    deallocate( val, last, disp, given )
  end subroutine fstr_check_dynamic_displacements

  !> Values of !BOUNDARY acting in a step at the given time: the dofs of each node, and then the rotation vector of
  !> ROT_CENTER. The last card given to a dof is used, as in the analysis. The dofs without a card are 0.
  subroutine fstr_boundary_values(hecMESH, fstrSOLID, istep, time, val, given)
    type(hecmwST_local_mesh), intent(in) :: hecMESH
    type(fstr_solid), intent(in) :: fstrSOLID
    integer(kind=kint), intent(in) :: istep
    real(kind=kreal), intent(in) :: time
    real(kind=kreal), intent(out) :: val(:,:) !< (hecMESH%n_dof+3, hecMESH%n_node)
    logical, intent(out) :: given(:,:)        !< whether a card is given to the dof
    integer(kind=kint) :: ig0, ig, ik, iamp, idof, idofS, idofE, ndof
    real(kind=kreal) :: v, vmax

    ndof = hecMESH%n_dof
    val(:,:) = 0.d0
    given(:,:) = .false.
    do ig0 = 1, fstrSOLID%BOUNDARY_ngrp_tot
      if( .not. fstr_isBoundaryActive( fstrSOLID, fstrSOLID%BOUNDARY_ngrp_GRPID(ig0), istep ) ) cycle
      v = fstrSOLID%BOUNDARY_ngrp_val(ig0)
      iamp = fstrSOLID%BOUNDARY_ngrp_amp(ig0)
      if( iamp > 0 ) then
        vmax = maxval( dabs(hecMESH%amp%amp_val(hecMESH%amp%amp_index(iamp-1)+1:hecMESH%amp%amp_index(iamp))) )
        if( hecMESH%amp%amp_type_value(iamp) == HECMW_AMP_TYPEVAL_RELATIVE ) vmax = vmax*dabs(v)
        call hecmw_get_amplitude_value( hecMESH%amp, iamp, time, v )
        ! the start time is the sum of the step times, so 0 of the amplitude may come with a rounding error
        if( dabs(v) <= 1.d-6*vmax ) v = 0.d0
      endif
      idofS = fstrSOLID%BOUNDARY_ngrp_type(ig0)/10
      idofE = fstrSOLID%BOUNDARY_ngrp_type(ig0) - 10*idofS
      ig = fstrSOLID%BOUNDARY_ngrp_ID(ig0)
      do ik = hecMESH%node_group%grp_index(ig-1) + 1, hecMESH%node_group%grp_index(ig)
        do idof = idofS, idofE
          if( fstrSOLID%BOUNDARY_ngrp_rotID(ig0) > 0 ) then
            val(ndof+mod(idof-1,3)+1, hecMESH%node_group%grp_item(ik)) = v
            given(ndof+mod(idof-1,3)+1, hecMESH%node_group%grp_item(ik)) = .true.
          else if( idof <= ndof ) then
            val(idof, hecMESH%node_group%grp_item(ik)) = v
            given(idof, hecMESH%node_group%grp_item(ik)) = .true.
          endif
        enddo
      enddo
    enddo
  end subroutine fstr_boundary_values

  subroutine fstr_check_material_inputs(hecMESH, fstrSOLID)
    implicit none
    type(hecmwST_local_mesh), intent(in) :: hecMESH
    type(fstr_solid), intent(in) :: fstrSOLID
    integer(kind=kint) :: i, cid
    ! ----- a material of a section without the elastic constants in the mesh, left undefined by fstr_setup_prepare
    do i = 1, hecMESH%section%n_sect
      if( hecMESH%section%sect_type(i) == HECMW_SECT_TYPE_INTERFACE ) cycle
      cid = hecMESH%section%sect_mat_ID_item(i)
      if( fstrSOLID%materials(cid)%mtype /= -1 ) cycle
      if( fstr_mesh_is_anisotropic( hecMESH, cid ) ) call fstr_setup_util_err_stop( '### Error: material '// &
        trim(hecMESH%material%mat_name(cid))//' : *ELASTIC of the mesh is read with a cnt file only if TYPE=ISOTROPIC.'// &
        ' Define the material by !MATERIAL' )
      call fstr_setup_util_err_stop( '### Error: material '//trim(hecMESH%material%mat_name(cid))// &
        ' : no material card defines it' )
    enddo
  end subroutine fstr_check_material_inputs

  !> Curing materials are supported by 3D solid elements in the nonlinear static analysis whose steps are
  !> all TYPE=VISCO, since the cure advances with the time increment, which is 0 in TYPE=STATIC
  subroutine fstr_check_curing_inputs(hecMESH, fstrSOLID, fstrPARAM)
    use mMaterial
    type(hecmwST_local_mesh), intent(in) :: hecMESH
    type(fstr_solid), intent(in) :: fstrSOLID
    type(fstr_param), intent(in) :: fstrPARAM
    integer(kind=kint) :: i, j, ig, icel, isect, imat
    real(kind=kreal) :: kinetics(7)
    logical :: ierr, used, used_any
    logical :: no_start_at_0(size(fstrSOLID%materials))
    type(tTable), pointer :: table

    used = .false.
    no_start_at_0(:) = .false.
    do i = 1, size(fstrSOLID%materials)
      if( .not.fstrSOLID%materials(i)%is_curing ) then
        ! the second dependency is the degree of cure, which only curing materials pass
        call fetch_Table( MC_ISOELASTIC, fstrSOLID%materials(i)%dict, table, ierr )
        if( .not.ierr ) then
          if( table%ndepends > 1 ) &
            call curing_input_error( '!ELASTIC with DEPENDENCIES=2 requires !CURE_KINETICS' )
        endif
        call fetch_Table( MC_CURE_GEL_POINT, fstrSOLID%materials(i)%dict, table, ierr )
        if( .not.ierr ) call curing_ignored_card_warning( '!CURE_GEL_POINT', fstrSOLID%materials(i)%name )
        call fetch_Table( MC_CURE_SHRINKAGE, fstrSOLID%materials(i)%dict, table, ierr )
        if( .not.ierr ) call curing_ignored_card_warning( '!CURE_SHRINKAGE', fstrSOLID%materials(i)%name )
        cycle
      endif
      if( fstrSOLID%materials(i)%mtype /= ELASTIC ) &
        call curing_input_error( '!CURE_KINETICS is supported only with isotropic !ELASTIC' )
      if( fstrSOLID%materials(i)%nlgeom_flag /= INFINITESIMAL ) &
        call curing_input_error( 'curing materials require !ELASTIC, INFINITESIMAL' )
      call fetch_TableData( MC_CURE_KINETICS, fstrSOLID%materials(i)%dict, kinetics, ierr )
      ! the rate is 0 at any temperature with A1=0, unless A2>0 and alpha0^m>0
      if( kinetics(1) >= tiny(1.d0) ) cycle
      if( kinetics(3) < tiny(1.d0) ) then
        call curing_no_start_warning( fstrSOLID%materials(i)%name )
      else if( kinetics(5) > 0.d0 ) then
        no_start_at_0(i) = .true.
      endif
    enddo

    do i = 1, hecMESH%n_elem
      if( hecmw_is_etype_link(hecMESH%elem_type(i)) ) cycle
      if( hecmw_is_etype_patch(hecMESH%elem_type(i)) ) cycle
      isect = hecMESH%section_ID(i)
      imat = hecMESH%section%sect_mat_ID_item(isect)
      if( .not.fstrSOLID%materials(imat)%is_curing ) cycle
      used = .true.
      if( no_start_at_0(imat) .and. initial_cure_degree(i) < tiny(1.d0) ) then
        call curing_no_start_warning( fstrSOLID%materials(imat)%name )
        no_start_at_0(imat) = .false.
      endif
      select case( hecMESH%elem_type(i) )
      case( 342, 351, 352, 362 )
      case( 341 )
        if( fstrSOLID%sections(isect)%elemopt341 == kel341SESNS ) &
          call curing_input_error( 'curing materials are not supported by FORM341=SELECTIVE_ESNS' )
      case( 361 )
        if( fstrSOLID%sections(isect)%elemopt361 == kel361UP ) &
          call curing_input_error( 'curing materials are not supported by FORM361=UP' )
      case default
        call curing_input_error( 'curing materials are supported only by elements 341, 342, 351, 352, 361 and 362' )
      end select
    enddo
    if( associated(fstrSOLID%step_ctrl) ) then
      ! a rank without an element of the curing materials takes the same value as the others
      used_any = used
      call hecmw_allreduce_L1( hecMESH, used_any, HECMW_LOR )
      if( .not.used_any .and. any(fstrSOLID%step_ctrl(:)%dalpha_max >= epsilon(1.d0)) ) then
        if( hecMESH%my_rank == 0 ) &
          write(*,*) '### WARNING: DALPHA_MAX of !STEP is ignored without curing materials'
        write(ILOG,*) '### WARNING: DALPHA_MAX of !STEP is ignored without curing materials'
      endif
    endif
    if( .not.used ) return

    do i = 1, fstrSOLID%elemact%ELEMACT_egrp_tot
      ig = fstrSOLID%elemact%ELEMACT_egrp_ID(i)
      do j = hecMESH%elem_group%grp_index(ig-1)+1, hecMESH%elem_group%grp_index(ig)
        icel = hecMESH%elem_group%grp_item(j)
        if( hecmw_is_etype_link(hecMESH%elem_type(icel)) ) cycle
        if( hecmw_is_etype_patch(hecMESH%elem_type(icel)) ) cycle
        imat = hecMESH%section%sect_mat_ID_item( hecMESH%section_ID(icel) )
        if( fstrSOLID%materials(imat)%is_curing ) &
          call curing_input_error( 'curing materials are not supported by !ELEMENT_ACTIVATION' )
      enddo
    enddo
    if( fstrPARAM%solution_type /= kstSTATIC .or. .not.fstrPARAM%nlgeom ) &
      call curing_input_error( 'curing materials require the nonlinear static analysis' )
    if( fstrSOLID%TEMP_ngrp_tot == 0 .and. fstrSOLID%TEMP_irres == 0 ) &
      call curing_input_error( 'curing materials require !TEMPERATURE' )
    if( associated(fstrSOLID%step_ctrl) ) then
      if( any(fstrSOLID%step_ctrl(:)%solution /= stepVisco) ) &
        call curing_input_error( 'curing materials require !STEP, TYPE=VISCO in all steps' )
    endif
  end subroutine fstr_check_curing_inputs

  !> Warns the absolute zero of -273.15 taken since neither the mesh nor the control file gives !ZERO, where it is
  !> used: the radiation and the element 541 of a heat analysis, and !CURE_KINETICS
  subroutine fstr_check_zero_temp(hecMESH, fstrPARAM, fstrSOLID, fstrHEAT)
    type(hecmwST_local_mesh) :: hecMESH
    type(fstr_param), intent(in) :: fstrPARAM
    type(fstr_solid), intent(in) :: fstrSOLID
    type(fstr_heat), intent(in) :: fstrHEAT
    integer(kind=kint) :: n
    character(len=64) :: uses
    character(len=512) :: msg

    if( .not. fstrPARAM%zero_temp_default ) return
    uses = ''
    if( fstrPARAM%solution_type == kstHEAT ) then
      ! the surfaces and the elements are of the rank
      n = fstrHEAT%R_SUF_tot
      call hecmw_allreduce_I1( hecMESH, n, hecmw_sum )
      if( n > 0 ) uses = trim(uses)//', the radiation'
      n = count( hecMESH%elem_type(1:hecMESH%n_elem) == 541 )
      call hecmw_allreduce_I1( hecMESH, n, hecmw_sum )
      if( n > 0 ) uses = trim(uses)//', the element 541'
    endif
    if( any( fstrSOLID%materials(:)%is_curing ) ) uses = trim(uses)//', !CURE_KINETICS'
    if( len_trim(uses) == 0 .or. myrank /= 0 ) return

    write( msg, '(a,1pe12.5,3a)' ) '### Warning: !ZERO is not defined; using ', fstrPARAM%zero_temp, &
      ' as absolute zero for ', trim(uses(3:)), ', assuming input temperatures are in Celsius. ' // &
      'Define !ZERO as 0.0 in the mesh or the control file if they are in Kelvin'
    write(*,'(a)') trim(msg)
    write(ILOG,'(a)') trim(msg)
  end subroutine fstr_check_zero_temp

  subroutine curing_no_start_warning(name)
    character(len=*), intent(in) :: name
    write(*,*) '### WARNING: the cure does not start, as the rate is 0 at the initial degree of cure: ', trim(name)
    write(ILOG,*) '### WARNING: the cure does not start, as the rate is 0 at the initial degree of cure: ', trim(name)
  end subroutine curing_no_start_warning

  subroutine curing_ignored_card_warning(card, name)
    character(len=*), intent(in) :: card, name
    write(*,*) '### WARNING: '//card//' is ignored without !CURE_KINETICS: ', trim(name)
    write(ILOG,*) '### WARNING: '//card//' is ignored without !CURE_KINETICS: ', trim(name)
  end subroutine curing_ignored_card_warning

  !> Initial degree of cure of an element given by !INITIAL_CONDITION, TYPE=CURE, which is 0 if not given.
  !> A later card overrides an earlier one.
  real(kind=kreal) function initial_cure_degree(icel)
    integer(kind=kint), intent(in) :: icel
    integer(kind=kint) :: i

    initial_cure_degree = 0.d0
    if( .not.associated(g_InitialCnd) ) return
    do i = 1, size(g_InitialCnd)
      if( g_InitialCnd(i)%cond_name /= "cure" ) cycle
      if( g_InitialCnd(i)%intval(icel) >= 0 ) initial_cure_degree = g_InitialCnd(i)%realval(icel)
    enddo
  end function initial_cure_degree

  subroutine fstr_init_cure_degree(hecMESH, fstrSOLID)
    type(hecmwST_local_mesh), intent(in) :: hecMESH
    type(fstr_solid), intent(inout) :: fstrSOLID
    integer(kind=kint) :: icel, i

    do icel = 1, hecMESH%n_elem
      if( .not.associated(fstrSOLID%elements(icel)%gausses) ) cycle
      if( .not.fstrSOLID%elements(icel)%gausses(1)%pMaterial%is_curing ) cycle
      do i = 1, size(fstrSOLID%elements(icel)%gausses)
        fstrSOLID%elements(icel)%gausses(i)%fstatus(1:2) = initial_cure_degree(icel)
      enddo
    enddo
  end subroutine fstr_init_cure_degree

  subroutine curing_input_error(message)
    character(len=*), intent(in) :: message
    write(*,*) '###ERROR### : '//message
    write(ILOG,*) '###ERROR### : '//message
    call hecmw_abort(hecmw_comm_get_comm())
  end subroutine curing_input_error

  !> The reduced integration of the plane elements has no axisymmetric form.
  subroutine fstr_check_reduced_inputs(hecMESH, fstrSOLID)
    type(hecmwST_local_mesh), intent(in) :: hecMESH
    type(fstr_solid), intent(in) :: fstrSOLID
    integer(kind=kint) :: i, sect_opt

    do i = 1, hecMESH%n_elem
      if( hecMESH%elem_type(i) /= 241 .and. hecMESH%elem_type(i) /= 242 ) cycle
      sect_opt = hecMESH%section%sect_opt(hecMESH%section_ID(i))
      if( sect_opt /= HECMW_SECT_OPT_ASYMMETRY .and. sect_opt /= HECMW_SECT_OPT_ASYMMETRY_RI ) cycle
      if( .not. fstr_element_is_reduced(fstrSOLID%elements(i)) ) cycle
      write(*,*) '###ERROR### : FORM241=RI and FORM242=RI are not supported for axisymmetric sections'
      write(ILOG,*) '###ERROR### : FORM241=RI and FORM242=RI are not supported for axisymmetric sections'
      call hecmw_abort(hecmw_comm_get_comm())
    enddo
  end subroutine fstr_check_reduced_inputs

  !> Element 511 reads !SPRING_D and !DASHPOT_D in fixed axes of its section orientation:
  !> DEFINITION=NODES follows the current positions of the nodes, LOCAL_NODES needs a third
  !> node of the element, and !SPRING_A and !DASHPOT_A act along the line of the 2 nodes.
  subroutine fstr_check_connector_orientation( hecMESH, fstrSOLID )
    type(hecmwST_local_mesh), intent(in) :: hecMESH
    type(fstr_solid), intent(in)         :: fstrSOLID

    integer(kind=kint) :: icel, isect, cdsys_ID, cid
    character(len=512) :: msg

    do icel = 1, hecMESH%n_elem
      if( hecMESH%elem_type(icel) /= 511 ) cycle
      isect = hecMESH%section_ID(icel)
      cdsys_ID = hecMESH%section%sect_orien_ID(isect)
      if( cdsys_ID <= 0 ) cycle
      if( mod(g_LocalCoordSys(cdsys_ID)%sys_type, 10) /= 0 ) then
        write(msg,'(a,a,a,i0,a)') '### Error: !SECTION : ORIENTATION=', trim(g_LocalCoordSys(cdsys_ID)%sys_name), &
          ' of SECNUM=', isect, ' with element 511 must be DEFINITION=COORDINATES'
        call fstr_setup_util_err_stop( trim(msg) )
      endif
      cid = hecMESH%section%sect_mat_ID_item(isect)
      if( getNumOfSpring_aParam(fstrSOLID%materials(cid)) > 0 .or. &
          getNumOfDashpot_aParam(fstrSOLID%materials(cid)) > 0 ) then
        write(msg,'(a,a,a,i0,a)') '### Error: !SECTION : material ', trim(hecMESH%material%mat_name(cid)), &
          ' of SECNUM=', isect, ' with element 511 and ORIENTATION cannot have !SPRING_A or !DASHPOT_A'
        call fstr_setup_util_err_stop( trim(msg) )
      endif
    enddo
  end subroutine fstr_check_connector_orientation

  subroutine fstr_check_ndof4_inputs(hecMESH, solution_type)
    type(hecmwST_local_mesh), intent(in) :: hecMESH
    integer(kind=kint), intent(in) :: solution_type

    if( hecMESH%n_dof /= 4 ) return
    if( solution_type /= kstSTATIC .and. solution_type /= kstSTATICEIGEN ) return
    write(*,*) '###ERROR### : Elements with 4 DOF per node (3414, 3614) are not supported by static analysis'
    write(ILOG,*) '###ERROR### : Elements with 4 DOF per node (3414, 3614) are not supported by static analysis'
    call hecmw_abort(hecmw_comm_get_comm())
  end subroutine fstr_check_ndof4_inputs

  subroutine fstr_check_shell_gauss_output(hecMESH, fstrSOLID)
    use mMechGauss, only: ShellOutputPointCount
    type(hecmwST_local_mesh), intent(in) :: hecMESH
    type(fstr_solid), intent(in) :: fstrSOLID
    integer(kind=kint) :: i

    if( hecMESH%n_dof /= 6 ) return
    if( .not.any(fstrSOLID%output_ctrl(3)%outinfo%on(9:10)) ) return
    do i=1,hecMESH%n_elem
      if( ShellOutputPointCount(fstrSOLID%elements(i))>0 ) cycle
      write(*,*) '###ERROR### : ISTRAIN/ISTRESS require shell thickness-point output support; element type = ', &
        hecMESH%elem_type(i)
      call hecmw_abort(hecmw_comm_get_comm())
    enddo
  end subroutine fstr_check_shell_gauss_output

  subroutine fstr_check_secopt_inputs(hecMESH, solution_type)
    type(hecmwST_local_mesh), intent(in) :: hecMESH
    integer(kind=kint), intent(in) :: solution_type
    integer(kind=kint) :: i, id
    character(len=160) :: msg(2)

    if( hecMESH%my_rank /= 0 ) return
    if( solution_type /= kstSTATIC .and. solution_type /= kstDYNAMIC .and.  &
      solution_type /= kstEIGEN .and. solution_type /= kstSTATICEIGEN ) return
    do i = 1, hecMESH%section%n_sect
      id = hecMESH%section%sect_opt(i)
      if( id /= HECMW_SECT_OPT_PSTRESS_RI .and. id /= HECMW_SECT_OPT_PSTRAIN_RI .and.  &
        id /= HECMW_SECT_OPT_ASYMMETRY_RI ) cycle
      write(msg(1),'(a,i0,a,i0)') ' ### Warning: !SECTION ', i, ' : SECOPT=', id
      write(msg(2),'(a,i0)') '   SECOPT does not select the reduced integration of 2D elements; solved as SECOPT=', &
        id - HECMW_SECT_OPT_PSTRESS_RI
      write(*,'(/a/a/)') trim(msg(1)), trim(msg(2))
      write(ILOG,'(/a/a/)') trim(msg(1)), trim(msg(2))
    enddo
  end subroutine fstr_check_secopt_inputs

  !> Default of RECYCLEPRE when !SOLVER does not give it: 0 for a nonlinear static or dynamic analysis of
  !> a model with shell elements, where a preconditioner reused after the shells have turned no longer fits
  !> the matrix (issue #1057), and 3 otherwise
  subroutine fstr_mat_resolve_recyclepre( hecMESH, hecMAT, fstrPARAM, fstrDYNAMIC )
    implicit none
    type(hecmwST_local_mesh), intent(in) :: hecMESH
    type(hecmwST_matrix), intent(inout)  :: hecMAT
    type(fstr_param), intent(in)         :: fstrPARAM
    type(fstr_dynamic), intent(in)       :: fstrDYNAMIC
    integer(kind=kint) :: itype
    logical :: has_shell

    if( hecMAT%Iarray(35) >= 0 ) return
    hecMAT%Iarray(35) = 3
    if( .not. fstrPARAM%nlgeom ) return
    if( fstrPARAM%solution_type /= kstSTATIC .and. fstrPARAM%solution_type /= kstDYNAMIC .and. &
        fstrPARAM%solution_type /= kstSTATICEIGEN ) return
    has_shell = .false.
    do itype = 1, hecMESH%n_elem_type
      if( hecmw_is_etype_shell( hecMESH%elem_type_item(itype) ) ) has_shell = .true.
    end do
    ! the ranks without a shell element take the same value
    call hecmw_allreduce_L1( hecMESH, has_shell, HECMW_LOR )
    if( .not. has_shell ) return
    hecMAT%Iarray(35) = 0
    ! said only where an iterative solver uses it: not for a direct solver nor for an explicit dynamic analysis
    if( hecMAT%Iarray(99) /= 1 ) return
    if( fstrPARAM%solution_type == kstDYNAMIC .and. fstrDYNAMIC%idx_eqa == 11 ) return
    if( hecMESH%my_rank == 0 ) then
      write(*,'(a)') ' RECYCLEPRE is 0 by default for a nonlinear analysis with shell elements'
      write(ILOG,'(a)') ' RECYCLEPRE is 0 by default for a nonlinear analysis with shell elements'
    endif
  end subroutine fstr_mat_resolve_recyclepre

  subroutine fstr_check_shell_j2_inputs(hecMESH, fstrSOLID, fstrPARAM)
    use m_ElastoPlastic, only: checkPlaneStressJ2Material, PlaneStressJ2ErrorMessage
    use m_static_LIB_shell, only: ShellUsesPlaneStressJ2
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    type(hecmwST_local_mesh), intent(in) :: hecMESH
    type(fstr_solid), intent(in) :: fstrSOLID
    type(fstr_param), intent(in) :: fstrPARAM
    type(tMaterial), pointer :: material
    integer(kind=kint) :: i, nn, ierr, ilayer
    real(kind=kreal) :: elastic(2)
    logical :: missing
    character(len=160) :: message

    do i = 1, hecMESH%n_elem
      if( hecMESH%elem_type(i) /= 741 ) cycle
      if( .not.associated(fstrSOLID%elements(i)%gausses) ) cycle
      material => fstrSOLID%elements(i)%gausses(1)%pMaterial
      if( .not.isElastoplastic(material%mtype) ) cycle
      nn = hecMESH%elem_node_index(i)-hecMESH%elem_node_index(i-1)
      message = ''
      call checkPlaneStressJ2Material(material, ierr)
      if( ierr /= 0 ) then
        message = PlaneStressJ2ErrorMessage(ierr)
      else if( .not.ShellUsesPlaneStressJ2(741, nn, material) ) then
        message = 'Elastoplastic MITC4 shells require INFINITESIMAL material kinematics'
      else if( fstrPARAM%solution_type /= kstSTATIC .or. .not.fstrPARAM%nlgeom ) then
        message = 'Elastoplastic MITC4 shells require !SOLUTION, TYPE=STATIC, NONLINEAR'
      else if( fstrSOLID%TEMP_ngrp_tot > 0 .or. fstrSOLID%TEMP_irres > 0 ) then
        message = 'Temperature loading is not supported in models with elastoplastic MITC4 shells'
      endif
      if( len_trim(message) == 0 .and. associated(material%shell_var) ) then
        ! The J2 return mapping uses the common elastic table, not layer-specific constants.
        call fetch_TableData(MC_ISOELASTIC, material%dict, elastic, missing)
        do ilayer = 1, material%totallyr
          if( .not.ieee_is_finite(material%shell_var(ilayer)%ee) .or. &
              .not.ieee_is_finite(material%shell_var(ilayer)%pp) ) then
            message = 'Invalid elastic properties in J2 shell layer'
            exit
          endif
          if( abs(material%shell_var(ilayer)%ee-elastic(1)) > 1.0d-12*elastic(1) .or. &
              abs(material%shell_var(ilayer)%pp-elastic(2)) > 1.0d-12 ) then
            message = 'J2 shell layers must share the !ELASTIC Young modulus and Poisson ratio'
            exit
          endif
        enddo
      endif
      if( len_trim(message) == 0 ) cycle
      write(*,*) '###ERROR### : ', trim(message)
      write(ILOG,*) '###ERROR### : ', trim(message)
      call hecmw_abort(hecmw_comm_get_comm())
    enddo
  end subroutine fstr_check_shell_j2_inputs

  !-----------------------------------------------------------------------------!
  !> Initial setting of postprecessor

  subroutine fstr_setup_post_phys_alloc(phys, NDOF, n_node, n_elem)
    implicit none
    type(fstr_solid_physic_val), pointer :: phys
    integer(kind=kint) :: NDOF, n_node, n_elem, mdof, istat
    mdof = (NDOF*NDOF+NDOF)/2;
    allocate ( phys%STRAIN  (mdof*n_node), stat=istat)
    if( istat /= 0 ) stop "Allocation error: phys%STRAIN"
    allocate ( phys%STRESS  (mdof*n_node), stat=istat)
    if( istat /= 0 ) stop "Allocation error: phys%STRESS"
    allocate ( phys%MISES   (     n_node), stat=istat)
    if( istat /= 0 ) stop "Allocation error: phys%MISES"
    allocate ( phys%ESTRAIN (mdof*n_elem), stat=istat)
    if( istat /= 0 ) stop "Allocation error: phys%ESTRAIN"
    allocate ( phys%ESTRESS (mdof*n_elem), stat=istat)
    if( istat /= 0 ) stop "Allocation error: phys%ESTRESS"
    allocate ( phys%EMISES  (     n_elem), stat=istat)
    if( istat /= 0 ) stop "Allocation error: phys%EMISES"
    allocate ( phys%EPLSTRAIN (   n_elem), stat=istat)
    if( istat /= 0 ) stop "Allocation error: phys%EPLSTRAIN"
    allocate ( phys%ENQM    (12*n_elem), stat=istat)
    if( istat /= 0 ) stop "Allocation error: phys%ENQM"
  end subroutine fstr_setup_post_phys_alloc

  subroutine fstr_setup_post( P )
    implicit none
    integer(kind=kint) :: i
    type(fstr_param_pack) :: P
    type(fstr_solid_physic_val), pointer :: phys => null()

    if( P%PARAM%solution_type == kstSTATIC &
        .or. P%PARAM%solution_type == kstEIGEN  &
        .or. P%PARAM%solution_type == kstDYNAMIC &
        .or. P%PARAM%solution_type == kstSTATICEIGEN ) then
      ! Memory Allocation for Result Vectors ------------
      if( P%MESH%n_dof == 6 .or. P%SOLID%is_33shell == 1 ) then
        allocate ( P%SOLID%SHELL )
        call fstr_setup_post_phys_alloc(P%SOLID%SHELL,3, P%MESH%n_node,P%MESH%n_elem)
        allocate ( P%SOLID%SHELL%LAYER(P%SOLID%max_lyr) )
        do i=1,P%SOLID%max_lyr
          allocate ( P%SOLID%SHELL%LAYER(i)%PLUS )
          allocate ( P%SOLID%SHELL%LAYER(i)%MINUS )
          call fstr_setup_post_phys_alloc(P%SOLID%SHELL%LAYER(i)%PLUS , 3, P%MESH%n_node, P%MESH%n_elem)
          call fstr_setup_post_phys_alloc(P%SOLID%SHELL%LAYER(i)%MINUS, 3, P%MESH%n_node, P%MESH%n_elem)
        enddo
        phys => P%SOLID%SHELL
      else
        allocate ( P%SOLID%SOLID )
        phys => P%SOLID%SOLID
        call fstr_setup_post_phys_alloc(phys, P%MESH%n_dof, P%MESH%n_node,  P%MESH%n_elem)
      end if
      P%SOLID%STRAIN => phys%STRAIN
      P%SOLID%STRESS => phys%STRESS
      P%SOLID%MISES  => phys%MISES
      P%SOLID%ESTRAIN => phys%ESTRAIN
      P%SOLID%ESTRESS => phys%ESTRESS
      P%SOLID%EMISES  => phys%EMISES
      P%SOLID%EPLSTRAIN  => phys%EPLSTRAIN
      P%SOLID%ENQM    => phys%ENQM
    end if

    call hecmw_barrier( P%MESH ) ! JP-7

    if( P%HEAT%STEPtot == 0 ) then ! No !HEAT Input
      P%HEAT%STEPtot = 1
      call reallocate_real( P%HEAT%STEP_DLTIME, 1)
      call reallocate_real( P%HEAT%STEP_EETIME, 1)
      call reallocate_real( P%HEAT%STEP_DELMIN, 1)
      call reallocate_real( P%HEAT%STEP_DELMAX, 1)
      call reallocate_integer( P%HEAT%itmax, 1)
      call reallocate_real( P%HEAT%eps, 1)
      P%HEAT%STEP_DLTIME = 0
      P%HEAT%STEP_EETIME = 0
      P%HEAT%STEP_DELMIN = 0
      P%HEAT%STEP_DELMAX = 0
      P%HEAT%itmax = 20
      P%HEAT%eps = 1.0e-6
    end if
  end subroutine fstr_setup_post

  !-----------------------------------------------------------------------------!
  !> Convert SURF-SURF contact to NODE-SURF contact                             !
  !-----------------------------------------------------------------------------!

  subroutine fstr_convert_contact_type( hecMESH )
    implicit none
    type(hecmwST_local_mesh), pointer :: hecMESH  !< mesh definition
    integer(kind=kint) :: n, i, sgrp_id, ngrp_id
    ! convert SURF_SURF to NODE_SURF
    n = hecMESH%contact_pair%n_pair
    do i = 1,n
      if( hecMESH%contact_pair%type(i) /= HECMW_CONTACT_TYPE_SURF_SURF ) cycle
      sgrp_id = hecMESH%contact_pair%slave_grp_id(i)
      call append_node_grp_from_surf_grp( hecMESH, sgrp_id, ngrp_id )
      ! change type of contact and slave group ID
      hecMESH%contact_pair%type(i) = HECMW_CONTACT_TYPE_NODE_SURF
      hecMESH%contact_pair%slave_grp_id(i) = ngrp_id
    enddo
  end subroutine fstr_convert_contact_type

  !-----------------------------------------------------------------------------!
  !> Move dof 4-6 of 641/761/781 nodes to their rotational dummy nodes          !
  !-----------------------------------------------------------------------------!

  !> A translational node of 641/761/781 has dof 1-3 only, and its rotation is dof 1-3
  !> of the paired dummy node. Dof 4-6 of !BOUNDARY and !CLOAD given to the translational
  !> nodes are moved to the dummy nodes generated from 611/731/741; the other conditions
  !> cannot give dof 4-6 to them. With explicit dummy nodes in the mesh, the rotation is
  !> given only as dof 1-3 of the dummy nodes.
  subroutine fstr_convert_rotation_dof( P )
    use hecmw_setup_util, only : append_new_groups, get_grp_id
    implicit none
    type(fstr_param_pack) :: P
    type(hecmwST_local_mesh), pointer :: hecMESH
    integer(kind=kint), allocatable :: rot_node(:), n_rot(:), n_rot_all(:), n_explicit(:), rot_grp(:), src(:)
    integer(kind=kint), allocatable :: new_index(:), new_list(:)
    character(len=HECMW_NAME_LEN), allocatable :: new_name(:)
    logical, allocatable :: is_rot(:), in_all(:), is_explicit(:)
    integer(kind=kint) :: icel, is, ie, nn, i, j, k, m, n, ig, n_new, first_id, ids, ide

    hecMESH => P%MESH
    if( hecMESH%n_dof /= 3 ) return

    ! explicit dummy nodes are in ALL, and the generated ones are not
    allocate( in_all(hecMESH%n_node) )
    in_all = .false.
    ig = get_grp_id( hecMESH, 'node_grp', 'ALL' )
    if( ig > 0 ) then
      is = hecMESH%node_group%grp_index(ig-1)
      in_all(hecMESH%node_group%grp_item(is+1:hecMESH%node_group%grp_index(ig))) = .true.
    endif

    allocate( rot_node(hecMESH%n_node), is_explicit(hecMESH%n_node) )
    rot_node = 0
    is_explicit = .false.
    do icel = 1, hecMESH%n_elem
      if( .not. hecmw_is_etype_33struct(hecMESH%elem_type(icel)) ) cycle
      nn = hecmw_get_max_node(hecMESH%elem_type(icel))/2
      is = hecMESH%elem_node_index(icel-1)
      do j = 1, nn
        rot_node(hecMESH%elem_node_item(is+j)) = hecMESH%elem_node_item(is+nn+j)
        if( in_all(hecMESH%elem_node_item(is+nn+j)) ) is_explicit(hecMESH%elem_node_item(is+j)) = .true.
      enddo
    enddo
    ! a rank may hold an external translational node without its 641/761/781 element,
    ! so the conditions are converted on every rank by the counts over all the ranks
    n = count( rot_node > 0 )
    call hecmw_allreduce_I1( hecMESH, n, hecmw_max )
    if( n == 0 ) return

    allocate( n_rot(hecMESH%node_group%n_grp), n_rot_all(hecMESH%node_group%n_grp) )
    allocate( n_explicit(hecMESH%node_group%n_grp) )
    do ig = 1, hecMESH%node_group%n_grp
      is = hecMESH%node_group%grp_index(ig-1)
      n_rot(ig) = count( rot_node(hecMESH%node_group%grp_item(is+1:hecMESH%node_group%grp_index(ig))) > 0 )
      n_explicit(ig) = count( is_explicit(hecMESH%node_group%grp_item(is+1:hecMESH%node_group%grp_index(ig))) )
    enddo
    n_rot_all = n_rot
    call hecmw_allreduce_I( hecMESH, n_rot_all, hecMESH%node_group%n_grp, hecmw_max )

    do i = 1, P%SOLID%SPRING_ngrp_tot
      if( P%SOLID%SPRING_ngrp_DOF(i) > 3 .and. n_rot_all(P%SOLID%SPRING_ngrp_ID(i)) > 0 ) &
        call rotation_dof_err_stop( '!SPRING' )
    enddo
    do i = 1, P%SOLID%VELOCITY_ngrp_tot
      if( P%SOLID%VELOCITY_ngrp_rotID(i) > 0 ) cycle
      if( mod(P%SOLID%VELOCITY_ngrp_type(i), 10) > 3 .and. n_rot_all(P%SOLID%VELOCITY_ngrp_ID(i)) > 0 ) &
        call rotation_dof_err_stop( '!VELOCITY' )
    enddo
    do i = 1, P%SOLID%ACCELERATION_ngrp_tot
      if( mod(P%SOLID%ACCELERATION_ngrp_type(i), 10) > 3 .and. n_rot_all(P%SOLID%ACCELERATION_ngrp_ID(i)) > 0 ) &
        call rotation_dof_err_stop( '!ACCELERATION' )
    enddo
    do i = 1, P%FREQ%FLOAD_ngrp_tot
      if( P%FREQ%FLOAD_ngrp_TYPE(i) /= kFLOADTYPE_NODE ) cycle
      if( P%FREQ%FLOAD_ngrp_DOF(i) > 3 .and. n_rot_all(P%FREQ%FLOAD_ngrp_ID(i)) > 0 ) &
        call rotation_dof_err_stop( '!FLOAD' )
    enddo
    !the rotational DOFs of !FACCELERATION are also not allowed (the end DOF is mod(type,10))
    do i = 1, P%FREQ%FACC_ngrp_tot
      if( mod(P%FREQ%FACC_ngrp_type(i), 10) > 3 .and. n_rot_all(P%FREQ%FACC_ngrp_ID(i)) > 0 ) &
        call rotation_dof_err_stop( '!FACCELERATION' )
    enddo
    do i = 1, hecMESH%mpc%n_mpc
      do j = hecMESH%mpc%mpc_index(i-1)+1, hecMESH%mpc%mpc_index(i)
        if( hecMESH%mpc%mpc_dof(j) > 3 .and. rot_node(hecMESH%mpc%mpc_item(j)) > 0 ) &
          call rotation_dof_err_stop( '!EQUATION' )
      enddo
    enddo

    ! node groups whose rotation is moved: rot_grp(ig) = -1, then the id of the dummy node group
    allocate( rot_grp(hecMESH%node_group%n_grp) )
    rot_grp = 0
    do i = 1, P%SOLID%BOUNDARY_ngrp_tot
      if( P%SOLID%BOUNDARY_ngrp_rotID(i) > 0 ) cycle
      ig = P%SOLID%BOUNDARY_ngrp_ID(i)
      if( mod(P%SOLID%BOUNDARY_ngrp_type(i), 10) <= 3 .or. n_rot_all(ig) == 0 ) cycle
      if( n_explicit(ig) > 0 ) call explicit_dummy_node_err_stop( '!BOUNDARY' )
      rot_grp(ig) = -1
    enddo
    do i = 1, P%SOLID%CLOAD_ngrp_tot
      if( P%SOLID%CLOAD_ngrp_rotID(i) > 0 .or. P%SOLID%CLOAD_ngrp_DOF(i) <= 3 ) cycle
      ig = P%SOLID%CLOAD_ngrp_ID(i)
      is = hecMESH%node_group%grp_index(ig-1)
      ie = hecMESH%node_group%grp_index(ig)
      if( any( rot_node(hecMESH%node_group%grp_item(is+1:ie)) == 0 .and. &
        hecMESH%node_group%grp_item(is+1:ie) <= hecMESH%nn_internal ) ) call fstr_setup_util_err_stop( &
        '### Error: !CLOAD : dof 4-6 is given to nodes without rotational dof' )
      if( n_explicit(ig) > 0 ) call explicit_dummy_node_err_stop( '!CLOAD' )
      rot_grp(ig) = -1
    enddo

    n_new = count( rot_grp == -1 )
    if( n_new == 0 ) return
    allocate( new_name(n_new), new_index(0:n_new), new_list(sum(n_rot, mask=rot_grp == -1)) )
    new_index(0) = 0
    k = 0
    m = 0
    do ig = 1, hecMESH%node_group%n_grp
      if( rot_grp(ig) /= -1 ) cycle
      k = k + 1
      write( new_name(k), '(a,i0)' ) 'FSTR_ROT_', ig
      do j = hecMESH%node_group%grp_index(ig-1)+1, hecMESH%node_group%grp_index(ig)
        if( rot_node(hecMESH%node_group%grp_item(j)) == 0 ) cycle
        m = m + 1
        new_list(m) = rot_node(hecMESH%node_group%grp_item(j))
      enddo
      new_index(k) = m
      rot_grp(ig) = k
    enddo
    call append_new_groups( hecMESH, 'node_grp', n_new, new_name, new_index, new_list, first_id )
    where( rot_grp > 0 ) rot_grp = rot_grp + first_id - 1

    ! split each !BOUNDARY entry into dof 1-3 of its nodes and dof 1-3 of their dummy nodes
    n = P%SOLID%BOUNDARY_ngrp_tot
    if( n > 0 ) then
      allocate( src(2*n), is_rot(2*n) )
      m = 0
      do i = 1, n
        ide = mod(P%SOLID%BOUNDARY_ngrp_type(i), 10)
        if( P%SOLID%BOUNDARY_ngrp_rotID(i) <= 0 .and. ide > 3 .and. rot_grp(P%SOLID%BOUNDARY_ngrp_ID(i)) > 0 ) then
          if( P%SOLID%BOUNDARY_ngrp_type(i)/10 <= 3 ) then
            m = m + 1
            src(m) = i
            is_rot(m) = .false.
          endif
          m = m + 1
          src(m) = i
          is_rot(m) = .true.
        else
          m = m + 1
          src(m) = i
          is_rot(m) = .false.
        endif
      enddo
      call remap_integer_array( P%SOLID%BOUNDARY_ngrp_GRPID, src, m )
      call remap_integer_array( P%SOLID%BOUNDARY_ngrp_ID, src, m )
      call remap_integer_array( P%SOLID%BOUNDARY_ngrp_type, src, m )
      call remap_integer_array( P%SOLID%BOUNDARY_ngrp_amp, src, m )
      call remap_real_array( P%SOLID%BOUNDARY_ngrp_val, src, m )
      call remap_integer_array( P%SOLID%BOUNDARY_ngrp_istot, src, m )
      call remap_integer_array( P%SOLID%BOUNDARY_ngrp_rotID, src, m )
      call remap_integer_array( P%SOLID%BOUNDARY_ngrp_centerID, src, m )
      P%SOLID%BOUNDARY_ngrp_tot = m
      do k = 1, m
        if( P%SOLID%BOUNDARY_ngrp_rotID(k) > 0 ) cycle
        ig = P%SOLID%BOUNDARY_ngrp_ID(k)
        ids = P%SOLID%BOUNDARY_ngrp_type(k)/10
        ide = mod(P%SOLID%BOUNDARY_ngrp_type(k), 10)
        if( ide <= 3 .or. rot_grp(ig) <= 0 ) cycle
        if( is_rot(k) ) then
          P%SOLID%BOUNDARY_ngrp_ID(k) = rot_grp(ig)
          P%SOLID%BOUNDARY_ngrp_type(k) = 10 * (max(ids, 4) - 3) + (ide - 3)
        else
          P%SOLID%BOUNDARY_ngrp_type(k) = 10 * ids + 3
        endif
      enddo
    endif

    do i = 1, P%SOLID%CLOAD_ngrp_tot
      if( P%SOLID%CLOAD_ngrp_rotID(i) > 0 .or. P%SOLID%CLOAD_ngrp_DOF(i) <= 3 ) cycle
      P%SOLID%CLOAD_ngrp_ID(i) = rot_grp(P%SOLID%CLOAD_ngrp_ID(i))
      P%SOLID%CLOAD_ngrp_DOF(i) = P%SOLID%CLOAD_ngrp_DOF(i) - 3
    enddo
  end subroutine fstr_convert_rotation_dof

  subroutine rotation_dof_err_stop( header_name )
    implicit none
    character(len=*) :: header_name

    call fstr_setup_util_err_stop( '### Error: '//header_name// &
      ' : dof 4-6 of beam/shell nodes in a mesh with solid elements is not supported' )
  end subroutine rotation_dof_err_stop

  subroutine explicit_dummy_node_err_stop( header_name )
    implicit none
    character(len=*) :: header_name

    call fstr_setup_util_err_stop( '### Error: '//header_name// &
      ' : dof 4-6 is given to beam/shell nodes with explicit dummy nodes; give it as dof 1-3 of the dummy nodes' )
  end subroutine explicit_dummy_node_err_stop

  subroutine remap_integer_array( array, src, n )
    implicit none
    integer(kind=kint), pointer :: array(:)
    integer(kind=kint), intent(in) :: src(:), n
    integer(kind=kint), pointer :: new_array(:)

    allocate( new_array(n) )
    new_array(1:n) = array(src(1:n))
    deallocate( array )
    array => new_array
  end subroutine remap_integer_array

  subroutine remap_real_array( array, src, n )
    implicit none
    real(kind=kreal), pointer :: array(:)
    integer(kind=kint), intent(in) :: src(:), n
    real(kind=kreal), pointer :: new_array(:)

    allocate( new_array(n) )
    new_array(1:n) = array(src(1:n))
    deallocate( array )
    array => new_array
  end subroutine remap_real_array

  !-----------------------------------------------------------------------------!
  !> Convert the dimensions of beam sections to their constants                 !
  !-----------------------------------------------------------------------------!

  !> A BEAM section of an inp file gives the shape of its cross-section as its integer item, and the
  !> dimensions of the shape after the reference vector. They are replaced by the area, the moments of
  !> inertia Iyy and Izz and the torsion constant Jx, which the beam elements read, so that the section
  !> is the same as a BEAM section of a mesh file, without an integer item.
  subroutine fstr_convert_beam_section( hecMESH )
    use m_static_LIB_beam, only: get_beam_section_constants
    implicit none
    type(hecmwST_local_mesh), pointer :: hecMESH  !< mesh definition
    type(hecmwST_section), pointer :: sect
    integer(kind=kint), pointer :: I_index(:), I_item(:), R_index(:)
    real(kind=kreal), pointer :: R_item(:)
    integer(kind=kint), allocatable :: beam_shape(:)
    integer(kind=kint) :: i, is, ie, ir, ire

    sect => hecMESH%section
    allocate( beam_shape(sect%n_sect) )
    beam_shape = 0
    do i = 1, sect%n_sect
      if( sect%sect_type(i) /= HECMW_SECT_TYPE_BEAM ) cycle
      if( sect%sect_I_index(i) > sect%sect_I_index(i-1) ) beam_shape(i) = sect%sect_I_item(sect%sect_I_index(i))
    enddo
    if( all( beam_shape == 0 ) ) return

    allocate( I_index(0:sect%n_sect), R_index(0:sect%n_sect) )
    I_index(0) = 0
    R_index(0) = 0
    do i = 1, sect%n_sect
      if( beam_shape(i) > 0 ) then
        I_index(i) = I_index(i-1)
        R_index(i) = R_index(i-1) + 7
      else
        I_index(i) = I_index(i-1) + sect%sect_I_index(i) - sect%sect_I_index(i-1)
        R_index(i) = R_index(i-1) + sect%sect_R_index(i) - sect%sect_R_index(i-1)
      endif
    enddo
    nullify( I_item )
    if( I_index(sect%n_sect) > 0 ) allocate( I_item(I_index(sect%n_sect)) )
    allocate( R_item(R_index(sect%n_sect)) )

    do i = 1, sect%n_sect
      is = sect%sect_I_index(i-1)
      ie = sect%sect_I_index(i)
      ir = sect%sect_R_index(i-1)
      ire = sect%sect_R_index(i)
      if( beam_shape(i) > 0 ) then
        R_item(R_index(i-1)+1:R_index(i-1)+3) = sect%sect_R_item(ir+1:ir+3)
        call get_beam_section_constants( beam_shape(i), sect%sect_R_item(ir+4:ire), R_item(R_index(i-1)+4:R_index(i)) )
      else
        if( ie > is ) I_item(I_index(i-1)+1:I_index(i)) = sect%sect_I_item(is+1:ie)
        R_item(R_index(i-1)+1:R_index(i)) = sect%sect_R_item(ir+1:ire)
      endif
    enddo

    deallocate( sect%sect_I_index, sect%sect_R_index, sect%sect_R_item )
    if( associated( sect%sect_I_item ) ) deallocate( sect%sect_I_item )
    sect%sect_I_index => I_index
    sect%sect_I_item => I_item
    sect%sect_R_index => R_index
    sect%sect_R_item => R_item
  end subroutine fstr_convert_beam_section

  !> Stop at a beam element whose reference axis is parallel to its axis, in the analyses that use the reference axis
  subroutine fstr_check_beam_reference( hecMESH, solution_type )
    use m_static_LIB_beam, only: is_beam_reference_parallel
    implicit none
    type(hecmwST_local_mesh), intent(in) :: hecMESH  !< mesh definition
    integer(kind=kint), intent(in) :: solution_type
    integer(kind=kint) :: itype, ic_type, icel, is, ir, j, nod(2)
    real(kind=kreal) :: ecoord(3,2)
    character(len=256) :: msg

    if( solution_type /= kstSTATIC .and. solution_type /= kstDYNAMIC .and. &
      solution_type /= kstEIGEN .and. solution_type /= kstSTATICEIGEN ) return

    do itype = 1, hecMESH%n_elem_type
      ic_type = hecMESH%elem_type_item(itype)
      if( ic_type /= 611 .and. ic_type /= 641 ) cycle
      do icel = hecMESH%elem_type_index(itype-1)+1, hecMESH%elem_type_index(itype)
        is = hecMESH%elem_node_index(icel-1)
        nod(1:2) = hecMESH%elem_node_item(is+1:is+2)
        do j = 1, 2
          ecoord(1:3,j) = hecMESH%node(3*nod(j)-2:3*nod(j))
        enddo
        ir = hecMESH%section%sect_R_index(hecMESH%section_ID(icel)-1)
        if( .not. is_beam_reference_parallel( hecMESH%section%sect_R_item(ir+1:ir+3), ecoord ) ) cycle
        write( msg, '(a,i0,a)' ) '### Error: element ', hecMESH%global_elem_ID(icel), &
          ' : the reference axis of the beam section (the 1-direction of *BEAM SECTION in an inp file)' // &
          ' is parallel to the axis of the beam'
        call fstr_setup_util_err_stop( trim(msg) )
      enddo
    enddo
  end subroutine fstr_check_beam_reference

end module m_fstr_setup_finish
