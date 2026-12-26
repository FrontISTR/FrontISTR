!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> \brief This module provides subroutines to initialize, allocate and finalize
!! fstr_solid, and to read the cards of solid analysis into it. Boundary
!! conditions are appended, and the contact pairs already read are checked and
!! initialized, independently of the input file format.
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

  private :: fstr_has_finite_rotation_kinematics
  private :: fstr_mark_finite_rotation_nodes

contains

  !> Initializer of structure fstr_solid
  subroutine fstr_solid_init( fstrSOLID )
    use m_fstr
    type(fstr_solid)                :: fstrSOLID

    fstrSOLID%file_type  = kbcfFSTR

    fstrSOLID%BOUNDARY_ngrp_tot = 0
    fstrSOLID%BOUNDARY_ngrp_rot = 0
    fstrSOLID%CLOAD_ngrp_tot    = 0
    fstrSOLID%CLOAD_ngrp_rot    = 0
    fstrSOLID%TRANSFORM_ngrp_tot = 0
    fstrSOLID%DLOAD_ngrp_tot    = 0
    fstrSOLID%DLOAD_follow      = 1
    fstrSOLID%TEMP_ngrp_tot     = 0
    fstrSOLID%SPRING_ngrp_tot   = 0
    fstrSOLID%ref_temp          = 0.d0
    fstrSOLID%TEMP_irres        = 0
    fstrSOLID%TEMP_tstep        = 1
    fstrSOLID%TEMP_interval     = 1
    fstrSOLID%TEMP_rtype        = 1
    fstrSOLID%TEMP_factor       = 1.d0
    fstrSOLID%VELOCITY_ngrp_tot = 0
    fstrSOLID%VELOCITY_ngrp_rot = 0
    fstrSOLID%ACCELERATION_ngrp_tot = 0
    fstrSOLID%COUPLE_ngrp_tot   = 0

    fstrSOLID%restart_nout= 0
    fstrSOLID%is_smoothing_active = .false.
    fstrSOLID%has_finite_rotation_kinematics = .false.
    fstrSOLID%finite_rotation_state_ready = .false.

    fstrSOLID%elemopt361 = 0
    fstrSOLID%AutoINC_stat = 0
    fstrSOLID%CutBack_stat = 0
    fstrSOLID%NRstat_i(:) = 0
    fstrSOLID%NRstat_r(:) = 0.d0

    fstrSOLID%elemact%ELEMACT_egrp_tot = 0
    fstrSOLID%step_ctrl_restart%solution = stepStatic
    fstrSOLID%step_ctrl_restart%inc_type = stepFixedInc

  end subroutine fstr_solid_init

  !> Initializer of structure fstr_solid
  subroutine fstr_solid_alloc( hecMESH, fstrSOLID )
    use m_fstr
    implicit none
    type(hecmwST_local_mesh),target :: hecMESH
    type(fstr_solid)                :: fstrSOLID

    integer :: ndof, ntotal, ierror

    ndof=hecMESH%n_dof
    ntotal=ndof*hecMESH%n_node
    fstrSOLID%has_finite_rotation_kinematics = &
      fstr_has_finite_rotation_kinematics( hecMESH, fstrSOLID )
    fstrSOLID%finite_rotation_state_ready = .false.

    allocate ( fstrSOLID%GL( ntotal )          ,stat=ierror )
    if( ierror /= 0 ) then
      write(idbg,*) 'stop due to allocation error <FSTR_SOLID, GL>'
      write(idbg,*) '  rank = ', hecMESH%my_rank,'  ierror = ',ierror
      call flush(idbg)
      call hecmw_abort( hecmw_comm_get_comm())
    end if
    allocate ( fstrSOLID%GL0( ntotal )          ,stat=ierror )
    if( ierror /= 0 ) then
      write(idbg,*) 'stop due to allocation error <FSTR_SOLID, GL0>'
      write(idbg,*) '  rank = ', hecMESH%my_rank,'  ierror = ',ierror
      call flush(idbg)
      call hecmw_abort( hecmw_comm_get_comm())
    end if
    allocate ( fstrSOLID%EFORCE( ntotal )      ,stat=ierror )
    if( ierror /= 0 ) then
      write(idbg,*) 'stop due to allocation error <FSTR_SOLID, EFORCE>'
      write(idbg,*) '  rank = ', hecMESH%my_rank,'  ierror = ',ierror
      call flush(idbg)
      call hecmw_abort( hecmw_comm_get_comm())
    end if
    !        allocate ( fstrSOLID%TOTAL_DISP( ntotal )  ,STAT=ierror )
    !            if( ierror /= 0 ) then
    !              write(idbg,*) 'stop due to allocation error <FSTR_SOLID, TOTAL_DISP>'
    !              write(idbg,*) '  rank = ', hecMESH%my_rank,'  ierror = ',ierror
    !              call flush(idbg)
    !              call hecmw_abort( hecmw_comm_get_comm())
    !            end if
    allocate ( fstrSOLID%unode( ntotal )  ,stat=ierror )
    if( ierror /= 0 ) then
      write(idbg,*) 'stop due to allocation error <FSTR_SOLID, unode>'
      write(idbg,*) '  rank = ', hecMESH%my_rank,'  ierror = ',ierror
      call flush(idbg)
      call hecmw_abort( hecmw_comm_get_comm())
    end if
    allocate ( fstrSOLID%unode_bak( ntotal )  ,stat=ierror )
    if( ierror /= 0 ) then
      write(idbg,*) 'stop due to allocation error <FSTR_SOLID, unode_bak>'
      write(idbg,*) '  rank = ', hecMESH%my_rank,'  ierror = ',ierror
      call flush(idbg)
      call hecmw_abort( hecmw_comm_get_comm())
    end if
    allocate ( fstrSOLID%dunode( ntotal )  ,stat=ierror )
    if( ierror /= 0 ) then
      write(idbg,*) 'stop due to allocation error <FSTR_SOLID, dunode>'
      write(idbg,*) '  rank = ', hecMESH%my_rank,'  ierror = ',ierror
      call flush(idbg)
      call hecmw_abort( hecmw_comm_get_comm())
    end if
    allocate ( fstrSOLID%ddunode( ntotal )  ,stat=ierror )
    if( ierror /= 0 ) then
      write(idbg,*) 'stop due to allocation error <FSTR_SOLID, ddunode>'
      write(idbg,*) '  rank = ', hecMESH%my_rank,'  ierror = ',ierror
      call flush(idbg)
      call hecmw_abort( hecmw_comm_get_comm())
    end if
    if( fstrSOLID%has_finite_rotation_kinematics ) then
      allocate ( fstrSOLID%shell_node_mode( hecMESH%n_node )  ,stat=ierror )
      if( ierror /= 0 ) then
        write(idbg,*) 'stop due to allocation error <FSTR_SOLID, shell_node_mode>'
        write(idbg,*) '  rank = ', hecMESH%my_rank,'  ierror = ',ierror
        call flush(idbg)
        call hecmw_abort( hecmw_comm_get_comm())
      end if
      call fstr_mark_finite_rotation_nodes( hecMESH, fstrSOLID, ndof, fstrSOLID%shell_node_mode )
      allocate ( fstrSOLID%shell_rot_state( hecMESH%n_node )  ,stat=ierror )
      if( ierror /= 0 ) then
        write(idbg,*) 'stop due to allocation error <FSTR_SOLID, shell_rot_state>'
        write(idbg,*) '  rank = ', hecMESH%my_rank,'  ierror = ',ierror
        call flush(idbg)
        call hecmw_abort( hecmw_comm_get_comm())
      end if
      allocate ( fstrSOLID%shell_ref_triad( 9*hecMESH%n_node )  ,stat=ierror )
      if( ierror /= 0 ) then
        write(idbg,*) 'stop due to allocation error <FSTR_SOLID, shell_ref_triad>'
        write(idbg,*) '  rank = ', hecMESH%my_rank,'  ierror = ',ierror
        call flush(idbg)
        call hecmw_abort( hecmw_comm_get_comm())
      end if
      allocate ( fstrSOLID%shell_triad( 9*hecMESH%n_node )  ,stat=ierror )
      if( ierror /= 0 ) then
        write(idbg,*) 'stop due to allocation error <FSTR_SOLID, shell_triad>'
        write(idbg,*) '  rank = ', hecMESH%my_rank,'  ierror = ',ierror
        call flush(idbg)
        call hecmw_abort( hecmw_comm_get_comm())
      end if
      allocate ( fstrSOLID%shell_triad_bak( 9*hecMESH%n_node )  ,stat=ierror )
      if( ierror /= 0 ) then
        write(idbg,*) 'stop due to allocation error <FSTR_SOLID, shell_triad_bak>'
        write(idbg,*) '  rank = ', hecMESH%my_rank,'  ierror = ',ierror
        call flush(idbg)
        call hecmw_abort( hecmw_comm_get_comm())
      end if
      allocate ( fstrSOLID%shell_dtriad( 9*hecMESH%n_node )  ,stat=ierror )
      if( ierror /= 0 ) then
        write(idbg,*) 'stop due to allocation error <FSTR_SOLID, shell_dtriad>'
        write(idbg,*) '  rank = ', hecMESH%my_rank,'  ierror = ',ierror
        call flush(idbg)
        call hecmw_abort( hecmw_comm_get_comm())
      end if
      allocate ( fstrSOLID%shell_drill( hecMESH%n_node )  ,stat=ierror )
      if( ierror /= 0 ) then
        write(idbg,*) 'stop due to allocation error <FSTR_SOLID, shell_drill>'
        write(idbg,*) '  rank = ', hecMESH%my_rank,'  ierror = ',ierror
        call flush(idbg)
        call hecmw_abort( hecmw_comm_get_comm())
      end if
      allocate ( fstrSOLID%shell_drill_bak( hecMESH%n_node )  ,stat=ierror )
      if( ierror /= 0 ) then
        write(idbg,*) 'stop due to allocation error <FSTR_SOLID, shell_drill_bak>'
        write(idbg,*) '  rank = ', hecMESH%my_rank,'  ierror = ',ierror
        call flush(idbg)
        call hecmw_abort( hecmw_comm_get_comm())
      end if
      allocate ( fstrSOLID%shell_ddrill( hecMESH%n_node )  ,stat=ierror )
      if( ierror /= 0 ) then
        write(idbg,*) 'stop due to allocation error <FSTR_SOLID, shell_ddrill>'
        write(idbg,*) '  rank = ', hecMESH%my_rank,'  ierror = ',ierror
        call flush(idbg)
        call hecmw_abort( hecmw_comm_get_comm())
      end if
    end if

    if( fstrSOLID%TEMP_ngrp_tot > 0 .or. fstrSOLID%TEMP_irres > 0 ) then
      allocate ( fstrSOLID%temperature( hecMESH%n_node )      ,stat=ierror )
      if( ierror /= 0 ) then
        write(idbg,*) 'stop due to allocation error <FSTR_SOLID, TEMPERATURE>'
        write(idbg,*) '  rank = ', hecMESH%my_rank,'  ierror = ',ierror
        call flush(idbg)
        call hecmw_abort( hecmw_comm_get_comm())
      end if
      fstrSOLID%temperature = fstrSOLID%ref_temp
      allocate ( fstrSOLID%last_temp( hecMESH%n_node )      ,stat=ierror )
      if( ierror /= 0 ) then
        write(idbg,*) 'stop due to allocation error <FSTR_SOLID, LAST_TEMP>'
        write(idbg,*) '  rank = ', hecMESH%my_rank,'  ierror = ',ierror
        call flush(idbg)
        call hecmw_abort( hecmw_comm_get_comm())
      end if
      fstrSOLID%last_temp = 0.d0
      allocate ( fstrSOLID%temp_bak( hecMESH%n_node )      ,stat=ierror )
      if( ierror /= 0 ) then
        write(idbg,*) 'stop due to allocation error <FSTR_SOLID, TEMP_BAK>'
        write(idbg,*) '  rank = ', hecMESH%my_rank,'  ierror = ',ierror
        call flush(idbg)
        call hecmw_abort( hecmw_comm_get_comm())
      end if
      fstrSOLID%temp_bak = 0.d0
    endif

    allocate ( fstrSOLID%QFORCE( ntotal )      ,stat=ierror )
    if( ierror /= 0 ) then
      write(idbg,*) 'stop due to allocation error <FSTR_SOLID, QFORCE>'
      write(idbg,*) '  rank = ', hecMESH%my_rank,'  ierror = ',ierror
      call flush(idbg)
      call hecmw_abort( hecmw_comm_get_comm())
    end if
    allocate ( fstrSOLID%DFORCE( ntotal )      ,stat=ierror )
    if( ierror /= 0 ) then
      write(idbg,*) 'stop due to allocation error <FSTR_SOLID, DFORCE>'
      write(idbg,*) '  rank = ', hecMESH%my_rank,'  ierror = ',ierror
      call flush(idbg)
      call hecmw_abort( hecmw_comm_get_comm())
    end if
    allocate ( fstrSOLID%QFORCE_bak( ntotal )      ,stat=ierror )
    if( ierror /= 0 ) then
      write(idbg,*) 'stop due to allocation error <FSTR_SOLID, QFORCE_bak>'
      write(idbg,*) '  rank = ', hecMESH%my_rank,'  ierror = ',ierror
      call flush(idbg)
      call hecmw_abort( hecmw_comm_get_comm())
    end if
    allocate( fstrSOLID%REACTION( ntotal ), stat=ierror )
    if( ierror /= 0 ) then
      write(idbg,*) 'stop due to allocation error <FSTR_SOLID, REACTION>'
      write(idbg,*) '  rank = ', hecMESH%my_rank,'  ierror = ',ierror
      call flush(idbg)
      call hecmw_abort( hecmw_comm_get_comm())
    end if
    fstrSOLID%REACTION(:) = 0.d0

    fstrSOLID%GL(:)=0.d0
    fstrSOLID%GL0(:)=0.d0
    !        fstrSOLID%TOTAL_DISP(:)=0.d0
    fstrSOLID%unode(:)      = 0.d0
    fstrSOLID%unode_bak(:)  = 0.d0
    fstrSOLID%dunode(:)     = 0.d0
    fstrSOLID%ddunode(:)    = 0.d0
    if( associated(fstrSOLID%shell_rot_state) ) fstrSOLID%shell_rot_state(:) = 0
    if( associated(fstrSOLID%shell_ref_triad) ) fstrSOLID%shell_ref_triad(:) = 0.d0
    if( associated(fstrSOLID%shell_triad) )     fstrSOLID%shell_triad(:)     = 0.d0
    if( associated(fstrSOLID%shell_triad_bak) ) fstrSOLID%shell_triad_bak(:) = 0.d0
    if( associated(fstrSOLID%shell_dtriad) )    fstrSOLID%shell_dtriad(:)    = 0.d0
    if( associated(fstrSOLID%shell_drill) )     fstrSOLID%shell_drill(:)     = 0.d0
    if( associated(fstrSOLID%shell_drill_bak) ) fstrSOLID%shell_drill_bak(:) = 0.d0
    if( associated(fstrSOLID%shell_ddrill) )    fstrSOLID%shell_ddrill(:)    = 0.d0
    fstrSOLID%QFORCE(:)     = 0.d0
    fstrSOLID%QFORCE_bak(:) = 0.d0
    ! DFORCE is assembled only by implicit dynamic analysis, but the convergence
    ! check reads it in every analysis type.
    fstrSOLID%DFORCE(:)     = 0.d0
    fstrSOLID%FACTOR( 1:2 ) = 0.d0

    ! for MPC
    fstrSOLID%n_fix_mpc = hecMESH%mpc%n_mpc
    if( fstrSOLID%n_fix_mpc>0 ) then
      allocate( fstrSOLID%mpc_const( fstrSOLID%n_fix_mpc ) )
      fstrSOLID%mpc_const(:) = hecMESH%mpc%mpc_const(:)
    endif

    ! initialize for linear static problems
    fstrSOLID%FACTOR(2)=1.d0
    fstrSOLID%FACTOR(1)=0.d0
  end subroutine fstr_solid_alloc

  !> Return whether any rank has an element computed by the finite-rotation formulation.
  logical function fstr_has_finite_rotation_kinematics( hecMESH, fstrSOLID )
    use m_hecmw_comm_f, only: hecmw_allreduce_L1
    use m_static_LIB_shell, only: ShellSupportsFiniteRotation, ShellUsesFiniteRotation
    type (hecmwST_local_mesh), intent(in) :: hecMESH
    type (fstr_solid), intent(in)         :: fstrSOLID

    integer(kind=kint) :: itype, is, iE, ic_type, icel, iiS, nn
    logical :: local_has_finite_rotation_kinematics

    local_has_finite_rotation_kinematics = .false.
    if( hecMESH%n_dof >= 3 .and. associated( fstrSOLID%elements ) ) then
      element_type_loop: do itype = 1, hecMESH%n_elem_type
        is = hecMESH%elem_type_index(itype-1) + 1
        iE = hecMESH%elem_type_index(itype)
        ic_type = hecMESH%elem_type_item(itype)
        do icel = is, iE
          iiS = hecMESH%elem_node_index(icel-1)
          nn = hecMESH%elem_node_index(icel) - iiS
          if( .not. ShellSupportsFiniteRotation(ic_type, nn) ) cycle
          if( .not. associated( fstrSOLID%elements(icel)%gausses ) ) cycle
          if( ShellUsesFiniteRotation( ic_type, nn, &
              fstrSOLID%elements(icel)%gausses(1)%pMaterial ) ) then
            local_has_finite_rotation_kinematics = .true.
            exit element_type_loop
          endif
        end do
      end do element_type_loop
    endif

    ! Keep allocation and communication paths rank-uniform. Ranks without a
    ! local finite-rotation shell element must still participate in shell state
    ! communication when another rank contains one.
    call hecmw_allreduce_L1( hecMESH, local_has_finite_rotation_kinematics, HECMW_LOR )
    fstr_has_finite_rotation_kinematics = local_has_finite_rotation_kinematics
  end function fstr_has_finite_rotation_kinematics

  !> Mark the nodes that have the rotations of the finite-rotation elements: 1 for the nodes with 6 DOF, 2 for the
  !> nodes that have only the rotations.
  subroutine fstr_mark_finite_rotation_nodes( hecMESH, fstrSOLID, ndof, shell_node_mode )
    use elementInfo, only: fe_mitc3_shell, fe_mitc3_shell361, fe_mitc4_shell, fe_mitc4_shell361, fe_mitc9_shell
    use m_static_LIB_shell, only: ShellSupportsFiniteRotation, ShellUsesFiniteRotation
    type (hecmwST_local_mesh), intent(in) :: hecMESH
    type (fstr_solid), intent(in)         :: fstrSOLID
    integer(kind=kint), intent(in)        :: ndof
    integer(kind=kint), intent(out)       :: shell_node_mode(:)

    integer(kind=kint) :: itype, is, iE, ic_type, icel, iiS, nn, j, node_id
    integer(kind=kint) :: node_offset, node_mode, shell_nnode

    shell_node_mode(:) = 0
    if( ndof < 3 ) return
    if( .not. associated( fstrSOLID%elements ) ) return

    do itype = 1, hecMESH%n_elem_type
      is = hecMESH%elem_type_index(itype-1) + 1
      iE = hecMESH%elem_type_index(itype)
      ic_type = hecMESH%elem_type_item(itype)
      if( ic_type == fe_mitc3_shell ) then
        shell_nnode = 3
        node_offset = 0
        node_mode = 1
      else if( ic_type == fe_mitc3_shell361 ) then
        shell_nnode = 3
        node_offset = 3
        node_mode = 2
      else if( ic_type == fe_mitc4_shell ) then
        shell_nnode = 4
        node_offset = 0
        node_mode = 1
      else if( ic_type == fe_mitc4_shell361 ) then
        shell_nnode = 4
        node_offset = 4
        node_mode = 2
      else if( ic_type == fe_mitc9_shell ) then
        shell_nnode = 9
        node_offset = 0
        node_mode = 1
      else
        cycle
      endif
      if( node_mode == 1 .and. ndof < 6 ) cycle
      do icel = is, iE
        iiS = hecMESH%elem_node_index(icel-1)
        nn = hecMESH%elem_node_index(icel) - iiS
        if( .not. ShellSupportsFiniteRotation(ic_type, nn) ) cycle
        if( .not. associated( fstrSOLID%elements(icel)%gausses ) ) cycle
        if( .not. ShellUsesFiniteRotation( ic_type, nn, &
            fstrSOLID%elements(icel)%gausses(1)%pMaterial ) ) cycle

        do j = 1, shell_nnode
          node_id = hecMESH%elem_node_item(iiS+node_offset+j)
          if( node_id > 0 .and. node_id <= size(shell_node_mode) ) shell_node_mode(node_id) = node_mode
        end do
      end do
    end do
  end subroutine fstr_mark_finite_rotation_nodes

  subroutine fstr_smoothed_element_init( hecMESH, fstrSOLID )
    type(hecmwST_local_mesh),target :: hecMESH
    type(fstr_solid)                :: fstrSOLID

    logical, allocatable :: is_selem_list(:)
    integer :: i, isect

    do isect=1,hecMESH%section%n_sect
      if( fstrSOLID%sections(isect)%elemopt341 == kel341SESNS ) fstrSOLID%is_smoothing_active = .true.
    end do
    if( .not. fstrSOLID%is_smoothing_active ) return

    allocate(is_selem_list(hecMESH%n_elem), stat=i)
    if( i /= 0 ) then
      write(*,*) 'Allocation error: is_selem_list'
      return
    endif
    is_selem_list(:) = .false.

    do i=1,hecMESH%n_elem
      isect= hecMESH%section_ID(i)
      if( hecMESH%elem_type(i) /= fe_tet4n ) cycle
      if( fstrSOLID%sections(isect)%elemopt341 == kel341SESNS ) is_selem_list(i) = .true.
    enddo

    call hecmw_create_smoothing_element_connectivity(hecMESH,is_selem_list)

    deallocate(is_selem_list)

  end subroutine

  subroutine fstr_smoothed_element_calcmaxcon( hecMESH, fstrSOLID )
    use m_static_LIB_C3D4SESNS
    type(hecmwST_local_mesh),target :: hecMESH
    type(fstr_solid)                :: fstrSOLID

    integer :: i, nodlocal(fstrSOLID%max_ncon), iiS, nn, con_stf

    if( fstrSOLID%max_ncon_stf > 20 ) fstrSOLID%max_ncon_stf = 20   

    do i=1,hecMESH%elem_type_index(hecMESH%n_elem_type)
      if( hecMESH%elem_type(i) /= fe_nodesmooth_tet4n .and. hecMESH%elem_type(i) /= fe_edgesmooth_tet4n ) cycle
      iiS = hecMESH%elem_node_index(i-1)
      nn = hecMESH%elem_node_index(i) - iiS
      nodlocal(1:nn) = hecMESH%elem_node_item(iiS+1:iiS+nn)
      con_stf = Return_nn_comp_C3D4_SESNS(nn, nodlocal)
      if( con_stf > fstrSOLID%max_ncon_stf ) fstrSOLID%max_ncon_stf = con_stf
    enddo
  end subroutine

  !> Mean initial temperature of the nodes of an element, in the order of fstr_UpdateNewton.
  !> It does not change during the analysis, so that a restart finds the same value.
  real(kind=kreal) function fstr_initial_element_temperature( hecMESH, icel )
    use m_fstr
    type(hecmwST_local_mesh), intent(in) :: hecMESH
    integer(kind=kint), intent(in)       :: icel
    integer(kind=kint) :: j, k, n, nod, initt

    initt = 0
    if( associated(g_InitialCnd) ) then
      do j = 1, size(g_InitialCnd)
        if( g_InitialCnd(j)%cond_name == "temperature" ) then
          initt = j
          exit
        endif
      enddo
    endif

    fstr_initial_element_temperature = 0.d0
    n = hecMESH%elem_node_index(icel) - hecMESH%elem_node_index(icel-1)
    do k = 1, n
      nod = hecMESH%elem_node_item(hecMESH%elem_node_index(icel-1)+k)
      if( initt > 0 ) then
        fstr_initial_element_temperature = fstr_initial_element_temperature + g_InitialCnd(initt)%realval(nod)
      else if( hecMESH%hecmw_flag_initcon == 1 ) then
        fstr_initial_element_temperature = fstr_initial_element_temperature + hecMESH%node_init_val_item(nod)
      endif
    enddo
    fstr_initial_element_temperature = fstr_initial_element_temperature/n
  end function fstr_initial_element_temperature

  !> Initialize elements info in static calculation
  subroutine fstr_element_init( hecMESH, fstrSOLID, solution_type )
    use elementInfo
    use mMechGauss
    use m_static_LIB_shell, only: ShellUsesFiniteRotation, ShellUsesPlaneStressJ2
    use m_static_LIB_hourglass, only: hourglass_shear_modulus
    use m_fstr
    type(hecmwST_local_mesh),target :: hecMESH
    type(fstr_solid)                :: fstrSOLID
    integer(kind=kint), intent(in)  :: solution_type

    integer :: i, j, ng, isect, ndof, id, nn, n_elem, nthick, ihead, n_totlyr, cid
    character(*), parameter :: j2_points_error = &
      'Elastoplastic MITC4 shells require 2 to 15 thickness integration points in !SECTION'

    if( hecMESH%n_elem <=0 ) then
      stop "no element defined!"
    endif

    fstrSOLID%maxn_gauss = 0
    fstrSOLID%max_ncon   = 0

    ! elemopt341 = kel341ES
    call fstr_smoothed_element_init( hecMESH, fstrSOLID )

    ! number of elements
    n_elem = hecMESH%elem_type_index(hecMESH%n_elem_type)
    allocate( fstrSOLID%elements(n_elem) )
    
    do i=1,n_elem
      fstrSOLID%elements(i)%elemact_flag = kELACT_UNDEFINED
      if( solution_type == kstHEAT) cycle !fstrSOLID is used only for elemact element in heat transfer analysis

      fstrSOLID%elements(i)%etype = hecMESH%elem_type(i)
      if( hecMESH%elem_type(i)==301 ) fstrSOLID%elements(i)%etype=111
      if (hecmw_is_etype_link(fstrSOLID%elements(i)%etype)) cycle
      if (hecmw_is_etype_patch(fstrSOLID%elements(i)%etype)) cycle
      ! the interface elements for heat conduction have no quadrature points
      if( solution_type == kstPRECHECK .and. hecmw_is_etype_interface(fstrSOLID%elements(i)%etype) &
        .and. fstrSOLID%elements(i)%etype /= fe_if_line2n ) cycle

      isect= hecMESH%section_ID(i)
      if( isect<0 .or. isect>hecMESH%section%n_sect )   &
        stop "Error in element's section definition"
      ng = fstr_material_point_count( fstrSOLID%elements(i)%etype, &
        fstr_section_is_reduced( fstrSOLID%elements(i)%etype, fstrSOLID%sections(isect) ) )
      if( ng > fstrSOLID%maxn_gauss ) fstrSOLID%maxn_gauss = ng
      if(ng>0) allocate( fstrSOLID%elements(i)%gausses( ng ) )

      ndof = getSpaceDimension( fstrSOLID%elements(i)%etype )
      if (ndof == 2) then              ! why do this???
        id=hecMESH%section%sect_opt(isect)
        fstrSOLID%elements(i)%iset=getSectType(id)
      endif

      id = hecMESH%section%sect_mat_ID_item(isect)
      fstrSOLID%materials(id)%cdsys_ID = hecMESH%section%sect_orien_ID(isect)
      nn = hecMESH%elem_node_index(i)-hecMESH%elem_node_index(i-1)
      do j=1,ng
        fstrSOLID%elements(i)%gausses(j)%pMaterial => fstrSOLID%materials(id)
        call fstr_init_gauss( fstrSOLID%elements(i)%gausses( j )  )
      enddo
      nthick = 0
      if( ShellUsesPlaneStressJ2(fstrSOLID%elements(i)%etype, nn, fstrSOLID%materials(id)) ) then
        ihead = hecMESH%section%sect_I_index(isect-1)
        if( hecMESH%section%sect_I_index(isect)-ihead == 1 ) nthick = hecMESH%section%sect_I_item(ihead+1)
        if( nthick < 2 .or. nthick > max_shell_thickness_points ) then
          write(*,'(a,i0,a,i0,a)') ' ###ERROR### : '//j2_points_error//' ', isect, ' (INTEGPOINTS=', nthick, ')'
          write(ILOG,'(a,i0,a,i0,a)') ' ###ERROR### : '//j2_points_error//' ', isect, ' (INTEGPOINTS=', nthick, ')'
          call fstr_abort(HECMW_EXIT_MODEL)
        endif
      else if( ShellUsesFiniteRotation(fstrSOLID%elements(i)%etype, nn, fstrSOLID%materials(id)) ) then
        nthick = fstr_shell_num_thickness_points( fstrSOLID%elements(i)%etype )
      endif
      if( nthick > 0 ) call fstr_init_shell_layer_gausses( fstrSOLID%elements(i), ng, &
        fstrSOLID%materials(id)%totallyr, nthick )

      allocate(fstrSOLID%elements(i)%equiForces(nn*ndof))
      fstrSOLID%elements(i)%equiForces = 0.0d0
      if( nn > fstrSOLID%max_ncon ) fstrSOLID%max_ncon = nn

      if( hecMESH%elem_type(i)==361 ) then
        if( fstrSOLID%sections(isect)%elemopt361==kel361IC ) then
          if( fstrSOLID%materials(id)%nlgeom_flag == UPDATELAG ) then
            allocate( fstrSOLID%elements(i)%aux(3,6) )
          else
            allocate( fstrSOLID%elements(i)%aux(3,3) )
          endif
          fstrSOLID%elements(i)%aux = 0.0d0
        endif
        fstrSOLID%elements(i)%p(1) = 0.0d0
      endif

      if( ( fstrSOLID%elements(i)%etype == fe_quad4n .or. fstrSOLID%elements(i)%etype == fe_hex8n ) .and. &
          fstr_element_is_reduced( fstrSOLID%elements(i) ) ) then
        fstrSOLID%elements(i)%hg_shear = hourglass_shear_modulus( fstrSOLID%elements(i)%gausses(1)%pMaterial, &
          fstr_initial_element_temperature( hecMESH, i ) )
      endif

    enddo

    n_totlyr = 1
    do i=1,hecMESH%section%n_sect
      cid = hecMESH%section%sect_mat_ID_item(i)
      nn  = fstrSOLID%materials(cid)%totallyr
      if (nn > n_totlyr)then
        n_totlyr = nn
      endif
    enddo
    fstrSOLID%max_lyr = n_totlyr

    fstrSOLID%max_ncon_stf = fstrSOLID%max_ncon
    if( fstrSOLID%is_smoothing_active ) call fstr_smoothed_element_calcmaxcon( hecMESH, fstrSOLID )

    call hecmw_allreduce_I1(hecMESH,fstrSOLID%maxn_gauss,HECMW_MAX)
  end subroutine

  recursive subroutine fstr_solid_physic_val_finalize( phys )
    use m_fstr
    implicit none
    type(fstr_solid_physic_val) :: phys
    integer :: i

    if(associated(phys%STRESS)) deallocate(phys%STRESS)
    if(associated(phys%STRAIN)) deallocate(phys%STRAIN)
    if(associated(phys%MISES)) deallocate(phys%MISES)

    if(associated(phys%PSTRESS)) deallocate(phys%PSTRESS)
    if(associated(phys%PSTRAIN)) deallocate(phys%PSTRAIN)
    if(associated(phys%PSTRESS_VECT)) deallocate(phys%PSTRESS_VECT)
    if(associated(phys%PSTRAIN_VECT)) deallocate(phys%PSTRAIN_VECT)

    if(associated(phys%ESTRESS)) deallocate(phys%ESTRESS)
    if(associated(phys%ESTRAIN)) deallocate(phys%ESTRAIN)
    if(associated(phys%EMISES)) deallocate(phys%EMISES)
    if(associated(phys%EPLSTRAIN)) deallocate(phys%EPLSTRAIN)

    if(associated(phys%EPSTRESS)) deallocate(phys%EPSTRESS)
    if(associated(phys%EPSTRAIN)) deallocate(phys%EPSTRAIN)
    if(associated(phys%EPSTRESS_VECT)) deallocate(phys%EPSTRESS_VECT)
    if(associated(phys%EPSTRAIN_VECT)) deallocate(phys%EPSTRAIN_VECT)
    if(associated(phys%ENQM)) deallocate(phys%ENQM)

    if(associated(phys%LAYER)) then
      do i=1, size(phys%LAYER)
        call fstr_solid_physic_val_finalize(phys%LAYER(i))
      end do
      deallocate(phys%LAYER)
    end if
    if(associated(phys%PLUS)) then
      call fstr_solid_physic_val_finalize(phys%PLUS)
      deallocate(phys%PLUS)
    end if
    if(associated(phys%MINUS)) then
      call fstr_solid_physic_val_finalize(phys%MINUS)
      deallocate(phys%MINUS)
    end if
  end subroutine

  !> Finalizer of fstr_solid
  subroutine fstr_solid_finalize( fstrSOLID )
    use mMechGauss, only: fstr_finalize_shell_layer_gausses
    implicit none
    type(fstr_solid) :: fstrSOLID
    integer :: i, j, ierror
    if( associated(fstrSOLID%materials) ) then
      do j=1,size(fstrSOLID%materials)
        call finalizeMaterial(fstrSOLID%materials(j))
      enddo
      deallocate( fstrSOLID%materials )
    endif
    if( associated(fstrSOLID%elements ) ) then
      do i=1,size(fstrSOLID%elements)
        if( associated(fstrSOLID%elements(i)%gausses) ) then
          do j=1,size(fstrSOLID%elements(i)%gausses)
            call fstr_finalize_gauss(fstrSOLID%elements(i)%gausses(j))
          enddo
          deallocate( fstrSOLID%elements(i)%gausses )
        endif
        call fstr_finalize_shell_layer_gausses( fstrSOLID%elements(i) )
        if(associated(fstrSOLID%elements(i)%equiForces) ) then
          deallocate(fstrSOLID%elements(i)%equiForces)
        endif
        if( associated(fstrSOLID%elements(i)%aux) ) then
          deallocate(fstrSOLID%elements(i)%aux)
        endif
      enddo
      deallocate( fstrSOLID%elements )
    endif

    if( associated( fstrSOLID%mpc_const ) ) then
      deallocate( fstrSOLID%mpc_const )
    endif
    call free_stepInfo( fstrSOLID%step_ctrl_restart )
    if( associated(fstrSOLID%step_ctrl) ) then
      do i=1,size(fstrSOLID%step_ctrl)
        call free_stepInfo( fstrSOLID%step_ctrl(i) )
      enddo
      deallocate( fstrSOLID%step_ctrl )
    endif
    if(associated(fstrSOLID%output_ctrl) ) then
      do i=1,size(fstrSOLID%output_ctrl)
        if( fstrSOLID%output_ctrl(i)%filenum==IUTB )  &
          close(fstrSOLID%output_ctrl(i)%filenum)
      enddo
      deallocate(fstrSOLID%output_ctrl)
    endif
    if( associated( fstrSOLID%sections ) ) then
      deallocate( fstrSOLID%sections )
    endif

    if( associated(fstrSOLID%GL) ) then
      deallocate(fstrSOLID%GL               ,stat=ierror)
      if( ierror /= 0 ) then
        write(idbg,*) 'stop due to deallocation error <FSTR_SOLID, GL>'
        call flush(idbg)
        call hecmw_abort( hecmw_comm_get_comm())
      end if
    endif
    if( associated(fstrSOLID%EFORCE) ) then
      deallocate(fstrSOLID%EFORCE           ,stat=ierror)
      if( ierror /= 0 ) then
        write(idbg,*) 'stop due to deallocation error <FSTR_SOLID, EFORCE>'
        call flush(idbg)
        call hecmw_abort( hecmw_comm_get_comm())
      end if
    endif
    if( associated(fstrSOLID%unode) ) then
      deallocate(fstrSOLID%unode       ,stat=ierror)
      if( ierror /= 0 ) then
        write(idbg,*) 'stop due to deallocation error <FSTR_SOLID, unode>'
        call flush(idbg)
        call hecmw_abort( hecmw_comm_get_comm())
      end if
    endif
    if( associated(fstrSOLID%unode_bak) ) then
      deallocate(fstrSOLID%unode_bak   ,stat=ierror)
      if( ierror /= 0 ) then
        write(idbg,*) 'stop due to deallocation error <FSTR_SOLID, unode_bak>'
        call flush(idbg)
        call hecmw_abort( hecmw_comm_get_comm())
      end if
    endif
    if( associated(fstrSOLID%dunode) ) then
      deallocate(fstrSOLID%dunode       ,stat=ierror)
      if( ierror /= 0 ) then
        write(idbg,*) 'stop due to deallocation error <FSTR_SOLID, dunode>'
        call flush(idbg)
        call hecmw_abort( hecmw_comm_get_comm())
      end if
    endif
    if( associated(fstrSOLID%ddunode) ) then
      deallocate(fstrSOLID%ddunode       ,stat=ierror)
      if( ierror /= 0 ) then
        write(idbg,*) 'stop due to deallocation error <FSTR_SOLID, ddunode>'
        call flush(idbg)
        call hecmw_abort( hecmw_comm_get_comm())
      end if
    endif
    if( associated(fstrSOLID%shell_node_mode) ) then
      deallocate(fstrSOLID%shell_node_mode       ,stat=ierror)
      if( ierror /= 0 ) then
        write(idbg,*) 'stop due to deallocation error <FSTR_SOLID, shell_node_mode>'
        call flush(idbg)
        call hecmw_abort( hecmw_comm_get_comm())
      end if
    endif
    if( associated(fstrSOLID%shell_rot_state) ) then
      deallocate(fstrSOLID%shell_rot_state       ,stat=ierror)
      if( ierror /= 0 ) then
        write(idbg,*) 'stop due to deallocation error <FSTR_SOLID, shell_rot_state>'
        call flush(idbg)
        call hecmw_abort( hecmw_comm_get_comm())
      end if
    endif
    if( associated(fstrSOLID%shell_ref_triad) ) then
      deallocate(fstrSOLID%shell_ref_triad       ,stat=ierror)
      if( ierror /= 0 ) then
        write(idbg,*) 'stop due to deallocation error <FSTR_SOLID, shell_ref_triad>'
        call flush(idbg)
        call hecmw_abort( hecmw_comm_get_comm())
      end if
    endif
    if( associated(fstrSOLID%shell_triad) ) then
      deallocate(fstrSOLID%shell_triad       ,stat=ierror)
      if( ierror /= 0 ) then
        write(idbg,*) 'stop due to deallocation error <FSTR_SOLID, shell_triad>'
        call flush(idbg)
        call hecmw_abort( hecmw_comm_get_comm())
      end if
    endif
    if( associated(fstrSOLID%shell_triad_bak) ) then
      deallocate(fstrSOLID%shell_triad_bak       ,stat=ierror)
      if( ierror /= 0 ) then
        write(idbg,*) 'stop due to deallocation error <FSTR_SOLID, shell_triad_bak>'
        call flush(idbg)
        call hecmw_abort( hecmw_comm_get_comm())
      end if
    endif
    if( associated(fstrSOLID%shell_dtriad) ) then
      deallocate(fstrSOLID%shell_dtriad       ,stat=ierror)
      if( ierror /= 0 ) then
        write(idbg,*) 'stop due to deallocation error <FSTR_SOLID, shell_dtriad>'
        call flush(idbg)
        call hecmw_abort( hecmw_comm_get_comm())
      end if
    endif
    if( associated(fstrSOLID%shell_drill) ) then
      deallocate(fstrSOLID%shell_drill       ,stat=ierror)
      if( ierror /= 0 ) then
        write(idbg,*) 'stop due to deallocation error <FSTR_SOLID, shell_drill>'
        call flush(idbg)
        call hecmw_abort( hecmw_comm_get_comm())
      end if
    endif
    if( associated(fstrSOLID%shell_drill_bak) ) then
      deallocate(fstrSOLID%shell_drill_bak       ,stat=ierror)
      if( ierror /= 0 ) then
        write(idbg,*) 'stop due to deallocation error <FSTR_SOLID, shell_drill_bak>'
        call flush(idbg)
        call hecmw_abort( hecmw_comm_get_comm())
      end if
    endif
    if( associated(fstrSOLID%shell_ddrill) ) then
      deallocate(fstrSOLID%shell_ddrill       ,stat=ierror)
      if( ierror /= 0 ) then
        write(idbg,*) 'stop due to deallocation error <FSTR_SOLID, shell_ddrill>'
        call flush(idbg)
        call hecmw_abort( hecmw_comm_get_comm())
      end if
    endif
    if( associated(fstrSOLID%QFORCE) ) then
      deallocate(fstrSOLID%QFORCE           ,stat=ierror)
      if( ierror /= 0 ) then
        write(idbg,*) 'stop due to deallocation error <FSTR_SOLID, QFORCE>'
        call flush(idbg)
        call hecmw_abort( hecmw_comm_get_comm())
      end if
    endif
    if( associated(fstrSOLID%DFORCE) ) then
      deallocate(fstrSOLID%DFORCE           ,stat=ierror)
      if( ierror /= 0 ) then
        write(idbg,*) 'stop due to deallocation error <FSTR_SOLID, DFORCE>'
        call flush(idbg)
        call hecmw_abort( hecmw_comm_get_comm())
      end if
    endif
    if( associated(fstrSOLID%temperature) ) then
      deallocate(fstrSOLID%temperature       ,stat=ierror)
      if( ierror /= 0 ) then
        write(idbg,*) 'stop due to deallocation error <FSTR_SOLID, temperature>'
        call flush(idbg)
        call hecmw_abort( hecmw_comm_get_comm())
      end if
    endif
    if( associated(fstrSOLID%last_temp) ) then
      deallocate(fstrSOLID%last_temp       ,stat=ierror)
      if( ierror /= 0 ) then
        write(idbg,*) 'stop due to deallocation error <FSTR_SOLID, last_temp>'
        call flush(idbg)
        call hecmw_abort( hecmw_comm_get_comm())
      end if
    endif
    if( associated(fstrSOLID%temp_bak) ) then
      deallocate(fstrSOLID%temp_bak       ,stat=ierror)
      if( ierror /= 0 ) then
        write(idbg,*) 'stop due to deallocation error <FSTR_SOLID, temp_bak>'
        call flush(idbg)
        call hecmw_abort( hecmw_comm_get_comm())
      end if
    endif

    ! Allocated in fstr_solid_append_boundary
    if( associated(fstrSOLID%BOUNDARY_ngrp_GRPID) ) then
       deallocate(fstrSOLID%BOUNDARY_ngrp_GRPID, stat=ierror)
       if( ierror /= 0 ) then
          write(idbg,*) 'stop due to deallocation error <FSTR_SOLID, BOUNDARY_ngrp_GRPID>'
          call flush(idbg)
          call hecmw_abort( hecmw_comm_get_comm())
       end if
    endif
    if( associated(fstrSOLID%BOUNDARY_ngrp_ID) ) then
       deallocate(fstrSOLID%BOUNDARY_ngrp_ID, stat=ierror)
       if( ierror /= 0 ) then
          write(idbg,*) 'stop due to deallocation error <FSTR_SOLID, BOUNDARY_ngrp_ID>'
          call flush(idbg)
          call hecmw_abort( hecmw_comm_get_comm())
       end if
    endif
    if( associated(fstrSOLID%BOUNDARY_ngrp_type) ) then
       deallocate(fstrSOLID%BOUNDARY_ngrp_type, stat=ierror)
       if( ierror /= 0 ) then
          write(idbg,*) 'stop due to deallocation error <FSTR_SOLID, BOUNDARY_ngrp_type>'
          call flush(idbg)
          call hecmw_abort( hecmw_comm_get_comm())
       end if
    endif
    if( associated(fstrSOLID%BOUNDARY_ngrp_val) ) then
       deallocate(fstrSOLID%BOUNDARY_ngrp_val, stat=ierror)
       if( ierror /= 0 ) then
          write(idbg,*) 'stop due to deallocation error <FSTR_SOLID, BOUNDARY_ngrp_val>'
          call flush(idbg)
          call hecmw_abort( hecmw_comm_get_comm())
       end if
    endif
    if( associated(fstrSOLID%BOUNDARY_ngrp_amp) ) then
       deallocate(fstrSOLID%BOUNDARY_ngrp_amp, stat=ierror)
       if( ierror /= 0 ) then
          write(idbg,*) 'stop due to deallocation error <FSTR_SOLID, BOUNDARY_ngrp_amp>'
          call flush(idbg)
          call hecmw_abort( hecmw_comm_get_comm())
       end if
    endif
    if( associated(fstrSOLID%BOUNDARY_ngrp_istot) ) then
       deallocate(fstrSOLID%BOUNDARY_ngrp_istot, stat=ierror)
       if( ierror /= 0 ) then
          write(idbg,*) 'stop due to deallocation error <FSTR_SOLID, BOUNDARY_ngrp_istot>'
          call flush(idbg)
          call hecmw_abort( hecmw_comm_get_comm())
       end if
    endif
    if( associated(fstrSOLID%BOUNDARY_ngrp_rotID) ) then
       deallocate(fstrSOLID%BOUNDARY_ngrp_rotID, stat=ierror)
       if( ierror /= 0 ) then
          write(idbg,*) 'stop due to deallocation error <FSTR_SOLID, BOUNDARY_ngrp_rotID>'
          call flush(idbg)
          call hecmw_abort( hecmw_comm_get_comm())
       end if
    endif
    if( associated(fstrSOLID%BOUNDARY_ngrp_centerID) ) then
       deallocate(fstrSOLID%BOUNDARY_ngrp_centerID, stat=ierror)
       if( ierror /= 0 ) then
          write(idbg,*) 'stop due to deallocation error <FSTR_SOLID, BOUNDARY_ngrp_centerID>'
          call flush(idbg)
          call hecmw_abort( hecmw_comm_get_comm())
       end if
    endif

    if(associated(fstrSOLID%VELOCITY_ngrp_GRPID)) deallocate(fstrSOLID%VELOCITY_ngrp_GRPID)
    if(associated(fstrSOLID%VELOCITY_ngrp_ID)) deallocate(fstrSOLID%VELOCITY_ngrp_ID)
    if(associated(fstrSOLID%VELOCITY_ngrp_type)) deallocate(fstrSOLID%VELOCITY_ngrp_type)
    if(associated(fstrSOLID%VELOCITY_ngrp_amp)) deallocate(fstrSOLID%VELOCITY_ngrp_amp)
    if(associated(fstrSOLID%VELOCITY_ngrp_val)) deallocate(fstrSOLID%VELOCITY_ngrp_val)
    if(associated(fstrSOLID%VELOCITY_ngrp_rotID)) deallocate(fstrSOLID%VELOCITY_ngrp_rotID)
    if(associated(fstrSOLID%VELOCITY_ngrp_centerID)) deallocate(fstrSOLID%VELOCITY_ngrp_centerID)

    if(associated(fstrSOLID%ACCELERATION_ngrp_GRPID)) deallocate(fstrSOLID%ACCELERATION_ngrp_GRPID)
    if(associated(fstrSOLID%ACCELERATION_ngrp_ID)) deallocate(fstrSOLID%ACCELERATION_ngrp_ID)
    if(associated(fstrSOLID%ACCELERATION_ngrp_type)) deallocate(fstrSOLID%ACCELERATION_ngrp_type)
    if(associated(fstrSOLID%ACCELERATION_ngrp_amp)) deallocate(fstrSOLID%ACCELERATION_ngrp_amp)
    if(associated(fstrSOLID%ACCELERATION_ngrp_val)) deallocate(fstrSOLID%ACCELERATION_ngrp_val)

    ! Allocated in fstr_solid_append_cload
    if( associated(fstrSOLID%CLOAD_ngrp_GRPID) ) then
       deallocate(fstrSOLID%CLOAD_ngrp_GRPID, stat=ierror)
       if( ierror /= 0 ) then
          write(idbg,*) 'stop due to deallocation error <FSTR_SOLID, CLOAD_ngrp_GRPID>'
          call flush(idbg)
          call hecmw_abort( hecmw_comm_get_comm())
       end if
    endif
    if( associated(fstrSOLID%CLOAD_ngrp_ID) ) then
       deallocate(fstrSOLID%CLOAD_ngrp_ID, stat=ierror)
       if( ierror /= 0 ) then
          write(idbg,*) 'stop due to deallocation error <FSTR_SOLID, CLOAD_ngrp_ID>'
          call flush(idbg)
          call hecmw_abort( hecmw_comm_get_comm())
       end if
    endif
    if( associated(fstrSOLID%CLOAD_ngrp_DOF) ) then
       deallocate(fstrSOLID%CLOAD_ngrp_DOF, stat=ierror)
       if( ierror /= 0 ) then
          write(idbg,*) 'stop due to deallocation error <FSTR_SOLID, CLOAD_ngrp_DOF>'
          call flush(idbg)
          call hecmw_abort( hecmw_comm_get_comm())
       end if
    endif
    if( associated(fstrSOLID%CLOAD_ngrp_val) ) then
       deallocate(fstrSOLID%CLOAD_ngrp_val, stat=ierror)
       if( ierror /= 0 ) then
          write(idbg,*) 'stop due to deallocation error <FSTR_SOLID, CLOAD_ngrp_val>'
          call flush(idbg)
          call hecmw_abort( hecmw_comm_get_comm())
       end if
    endif
    if( associated(fstrSOLID%CLOAD_ngrp_amp) ) then
       deallocate(fstrSOLID%CLOAD_ngrp_amp, stat=ierror)
       if( ierror /= 0 ) then
          write(idbg,*) 'stop due to deallocation error <FSTR_SOLID, CLOAD_ngrp_amp>'
          call flush(idbg)
          call hecmw_abort( hecmw_comm_get_comm())
       end if
    endif
    if( associated(fstrSOLID%CLOAD_ngrp_rotID) ) then
       deallocate(fstrSOLID%CLOAD_ngrp_rotID, stat=ierror)
       if( ierror /= 0 ) then
          write(idbg,*) 'stop due to deallocation error <FSTR_SOLID, CLOAD_ngrp_rotID>'
          call flush(idbg)
          call hecmw_abort( hecmw_comm_get_comm())
       end if
    endif
    if( associated(fstrSOLID%CLOAD_ngrp_centerID) ) then
       deallocate(fstrSOLID%CLOAD_ngrp_centerID, stat=ierror)
       if( ierror /= 0 ) then
          write(idbg,*) 'stop due to deallocation error <FSTR_SOLID, CLOAD_ngrp_centerID>'
          call flush(idbg)
          call hecmw_abort( hecmw_comm_get_comm())
       end if
    endif

    if(associated(fstrSOLID%DLOAD_ngrp_GRPID)) deallocate(fstrSOLID%DLOAD_ngrp_GRPID)
    if(associated(fstrSOLID%DLOAD_ngrp_ID)) deallocate(fstrSOLID%DLOAD_ngrp_ID)
    if(associated(fstrSOLID%DLOAD_ngrp_LID)) deallocate(fstrSOLID%DLOAD_ngrp_LID)
    if(associated(fstrSOLID%DLOAD_ngrp_amp)) deallocate(fstrSOLID%DLOAD_ngrp_amp)
    if(associated(fstrSOLID%DLOAD_ngrp_params)) deallocate(fstrSOLID%DLOAD_ngrp_params)

    if(associated(fstrSOLID%TEMP_ngrp_GRPID)) deallocate(fstrSOLID%TEMP_ngrp_GRPID)
    if(associated(fstrSOLID%TEMP_ngrp_ID)) deallocate(fstrSOLID%TEMP_ngrp_ID)
    if(associated(fstrSOLID%TEMP_ngrp_val)) deallocate(fstrSOLID%TEMP_ngrp_val)

    if(associated(fstrSOLID%SPRING_ngrp_GRPID)) deallocate(fstrSOLID%SPRING_ngrp_GRPID)
    if(associated(fstrSOLID%SPRING_ngrp_ID)) deallocate(fstrSOLID%SPRING_ngrp_ID)
    if(associated(fstrSOLID%SPRING_ngrp_DOF)) deallocate(fstrSOLID%SPRING_ngrp_DOF)
    if(associated(fstrSOLID%SPRING_ngrp_amp)) deallocate(fstrSOLID%SPRING_ngrp_amp)
    if(associated(fstrSOLID%SPRING_ngrp_val)) deallocate(fstrSOLID%SPRING_ngrp_val)
    if(associated(fstrSOLID%SPRING_incremental)) deallocate(fstrSOLID%SPRING_incremental)

    if(associated(fstrSOLID%COUPLE_ngrp_ID)) deallocate(fstrSOLID%COUPLE_ngrp_ID)

!    if(associated(fstrSOLID%STRESS)) deallocate(fstrSOLID%STRESS)
!    if(associated(fstrSOLID%STRAIN)) deallocate(fstrSOLID%STRAIN)
!    if(associated(fstrSOLID%MISES)) deallocate(fstrSOLID%MISES)
!    if(associated(fstrSOLID%PSTRESS)) deallocate(fstrSOLID%PSTRESS)
!    if(associated(fstrSOLID%PSTRAIN)) deallocate(fstrSOLID%PSTRAIN)
!    if(associated(fstrSOLID%PSTRESS_VECT)) deallocate(fstrSOLID%PSTRESS_VECT)
!    if(associated(fstrSOLID%PSTRAIN_VECT)) deallocate(fstrSOLID%PSTRAIN_VECT)

!    if(associated(fstrSOLID%ESTRESS)) deallocate(fstrSOLID%ESTRESS)
!    if(associated(fstrSOLID%ESTRAIN)) deallocate(fstrSOLID%ESTRAIN)
!    if(associated(fstrSOLID%EMISES)) deallocate(fstrSOLID%EMISES)
!    if(associated(fstrSOLID%EPLSTRAIN)) deallocate(fstrSOLID%EPLSTRAIN)

!    if(associated(fstrSOLID%EPSTRESS)) deallocate(fstrSOLID%EPLSTRAIN)
!    if(associated(fstrSOLID%EPSTRAIN)) deallocate(fstrSOLID%EPLSTRAIN)
!    if(associated(fstrSOLID%EPSTRESS_VECT)) deallocate(fstrSOLID%EPLSTRAIN)
!    if(associated(fstrSOLID%EPSTRAIN_VECT)) deallocate(fstrSOLID%EPLSTRAIN)

    if(associated(fstrSOLID%TNSTRAIN)) deallocate(fstrSOLID%TNSTRAIN)
    if(associated(fstrSOLID%TESTRAIN)) deallocate(fstrSOLID%TESTRAIN)

    if(associated(fstrSOLID%YIELD_RATIO)) deallocate(fstrSOLID%YIELD_RATIO)

!    if(associated(fstrSOLID%ENQM)) deallocate(fstrSOLID%ENQM)
    if(associated(fstrSOLID%REACTION)) deallocate(fstrSOLID%REACTION)

    if(associated(fstrSOLID%CONT_NFORCE)) deallocate(fstrSOLID%CONT_NFORCE)
    if(associated(fstrSOLID%CONT_FRIC)) deallocate(fstrSOLID%CONT_FRIC)
    if(associated(fstrSOLID%CONT_RELVEL)) deallocate(fstrSOLID%CONT_RELVEL)
    if(associated(fstrSOLID%CONT_STATE)) deallocate(fstrSOLID%CONT_STATE)
    if(associated(fstrSOLID%CONT_SGRP_ID)) deallocate(fstrSOLID%CONT_SGRP_ID)
    if(associated(fstrSOLID%CONT_AREA)) deallocate(fstrSOLID%CONT_AREA)
    if(associated(fstrSOLID%CONT_NTRAC)) deallocate(fstrSOLID%CONT_NTRAC)
    if(associated(fstrSOLID%CONT_FTRAC)) deallocate(fstrSOLID%CONT_FTRAC)
    if(associated(fstrSOLID%EMBED_NFORCE)) deallocate(fstrSOLID%EMBED_NFORCE)

    if(associated(fstrSOLID%SOLID)) call fstr_solid_physic_val_finalize(fstrSOLID%SOLID)
    if(associated(fstrSOLID%SHELL)) call fstr_solid_physic_val_finalize(fstrSOLID%SHELL)
    if(associated(fstrSOLID%BEAM)) call fstr_solid_physic_val_finalize(fstrSOLID%BEAM)

    if(associated(fstrSOLID%is_rot)) deallocate(fstrSOLID%is_rot)
    if(associated(fstrSOLID%GL0)) deallocate(fstrSOLID%GL0)
    if(associated(fstrSOLID%QFORCE_bak)) deallocate(fstrSOLID%QFORCE_bak)

    if(associated(fstrSOLID%contacts)) then
      do i=1, size(fstrSOLID%contacts)
        call fstr_contact_finalize(fstrSOLID%contacts(i))
      end do
      deallocate(fstrSOLID%contacts)
    end if
    if(associated(fstrSOLID%embeds)) then
      do i=1, size(fstrSOLID%embeds)
        call fstr_contact_finalize(fstrSOLID%embeds(i))
      end do
      deallocate(fstrSOLID%embeds)
    end if
    if(associated(fstrSOLID%unode_bkup)) deallocate(fstrSOLID%unode_bkup)
    if(associated(fstrSOLID%QFORCE_bkup)) deallocate(fstrSOLID%QFORCE_bkup)
    if(associated(fstrSOLID%DFORCE_bkup)) deallocate(fstrSOLID%DFORCE_bkup)
    if(associated(fstrSOLID%last_temp_bkup)) deallocate(fstrSOLID%last_temp_bkup)
    if(associated(fstrSOLID%shell_triad_bkup)) deallocate(fstrSOLID%shell_triad_bkup)
    if(associated(fstrSOLID%shell_drill_bkup)) deallocate(fstrSOLID%shell_drill_bkup)
    if(associated(fstrSOLID%elements_bkup)) then
      do i=1,size(fstrSOLID%elements_bkup)
        if( associated(fstrSOLID%elements_bkup(i)%gausses) ) then
          do j=1,size(fstrSOLID%elements_bkup(i)%gausses)
            call fstr_finalize_gauss(fstrSOLID%elements_bkup(i)%gausses(j))
          enddo
          deallocate( fstrSOLID%elements_bkup(i)%gausses )
        endif
        call fstr_finalize_shell_layer_gausses( fstrSOLID%elements_bkup(i) )
        if(associated(fstrSOLID%elements_bkup(i)%equiForces) ) then
          deallocate(fstrSOLID%elements_bkup(i)%equiForces)
        endif
        if( associated(fstrSOLID%elements_bkup(i)%aux) ) then
          deallocate(fstrSOLID%elements_bkup(i)%aux)
        endif
      enddo
      deallocate(fstrSOLID%elements_bkup)
    end if
    if(associated(fstrSOLID%contacts_bkup)) then
      do i=1, size(fstrSOLID%contacts_bkup)
        call fstr_contact_finalize(fstrSOLID%contacts_bkup(i))
      end do
      deallocate(fstrSOLID%contacts_bkup)
    end if
    if(associated(fstrSOLID%embeds_bkup)) then
      do i=1, size(fstrSOLID%embeds_bkup)
        call fstr_contact_finalize(fstrSOLID%embeds_bkup(i))
      end do
      deallocate(fstrSOLID%embeds_bkup)
    end if

  end subroutine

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

    deallocate( grp_id_name )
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

  subroutine fstr_solid_init_section( hecMESH, fstrSOLID, fstrPARAM )
    implicit none
    type(hecmwST_local_mesh) :: hecMESH
    type(fstr_solid) :: fstrSOLID
    type(fstr_param) :: fstrPARAM
    integer :: i
    ! for section control
    allocate( fstrSOLID%sections(hecMESH%section%n_sect) )
    do i=1,hecMESH%section%n_sect
      ! set default 361 element formulation
      if( fstrPARAM%solution_type==kstSTATIC .or. fstrPARAM%solution_type==kstDYNAMIC ) then
        if( fstrPARAM%nlgeom ) then
          fstrSOLID%sections(i)%elemopt361 = kel361FBAR
        else
          fstrSOLID%sections(i)%elemopt361 = kel361IC
        end if
      else if( fstrPARAM%solution_type==kstEIGEN ) then
        fstrSOLID%sections(i)%elemopt361 = kel361IC
      else if( fstrPARAM%solution_type==kstSTATICEIGEN ) then
        fstrSOLID%sections(i)%elemopt361 = kel361FBAR
      else
        fstrSOLID%sections(i)%elemopt361 = kel361FI
      end if
      fstrSOLID%sections(i)%elemopt241 = kel241FI
      fstrSOLID%sections(i)%elemopt242 = kel242FI
      fstrSOLID%sections(i)%elemopt341 = kel341FI
      fstrSOLID%sections(i)%elemopt362 = kel362FI
      fstrSOLID%sections(i)%elemopt611 = kel611EULER
      ! INTERFACE sections are skipped in the loop below and keep this thickness
      fstrSOLID%sections(i)%thickness = 1.0d0
    enddo
  end subroutine

  subroutine fstr_solid_init_output( fstrSOLID )
    use m_fstr
    implicit none
    type(fstr_solid) :: fstrSOLID
    character(len=HECMW_FILENAME_LEN) :: logfileNAME

    write( logfileNAME, '(i5,''.log'')' ) myrank
    allocate( fstrSOLID%output_ctrl( 4 ) )
    call fstr_init_outctrl(fstrSOLID%output_ctrl(1))
    fstrSOLID%output_ctrl( 1 )%filename = trim(logfileNAME)
    fstrSOLID%output_ctrl( 1 )%filenum = ILOG
    call fstr_init_outctrl(fstrSOLID%output_ctrl(2))
    call fstr_init_outctrl(fstrSOLID%output_ctrl(3))
    call fstr_init_outctrl(fstrSOLID%output_ctrl(4))
  end subroutine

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
