!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> \brief This module provides subroutines to initialize, allocate and finalize
!! fstr_solid. The arrays of fstr_solid and their default values belong here,
!! not the data read from the cards.
module m_fstr_solid_init
  use m_fstr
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

    integer :: ndof, ntotal, ierror, i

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
      do i = 1, fstrSOLID%n_fix_mpc
        fstrSOLID%mpc_const(i) = hecMESH%mpc%mpc_const(i) / hecMESH%mpc%mpc_val(hecMESH%mpc%mpc_index(i-1)+1)
      enddo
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
    use m_static_LIB_shell, only: ShellRotationNodes, ShellSupportsFiniteRotation, ShellUsesFiniteRotation
    type (hecmwST_local_mesh), intent(in) :: hecMESH
    type (fstr_solid), intent(in)         :: fstrSOLID
    integer(kind=kint), intent(in)        :: ndof
    integer(kind=kint), intent(out)       :: shell_node_mode(:)

    integer(kind=kint) :: itype, is, iE, ic_type, icel, iiS, nn, j, node_id
    integer(kind=kint) :: node_offset, node_mode, shell_nnode, surface_etype

    shell_node_mode(:) = 0
    if( ndof < 3 ) return
    if( .not. associated( fstrSOLID%elements ) ) return

    do itype = 1, hecMESH%n_elem_type
      is = hecMESH%elem_type_index(itype-1) + 1
      iE = hecMESH%elem_type_index(itype)
      ic_type = hecMESH%elem_type_item(itype)
      call ShellRotationNodes( ic_type, surface_etype, shell_nnode, node_offset )
      if( shell_nnode == 0 ) cycle
      node_mode = 1
      if( node_offset > 0 ) node_mode = 2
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

    ! elemopt341 = kel341ES; heat transfer analysis does not use the smoothed elements
    if( solution_type /= kstHEAT ) call fstr_smoothed_element_init( hecMESH, fstrSOLID )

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
        call initGauss( fstrSOLID%elements(i)%gausses( j )  )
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
        nthick = ShellNumThicknessPoints( fstrSOLID%elements(i)%etype )
      endif
      if( nthick > 0 ) call initShellLayerGausses( fstrSOLID%elements(i), ng, &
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

  !> Finalizer of an element
  subroutine finalizeElement( element )
    use mMechGauss, only: finalizeShellLayerGausses
    implicit none
    type(tElement), intent(inout) :: element
    integer :: i

    if(associated(element%gausses)) then
      do i=1, size(element%gausses)
        call finalizeGauss(element%gausses(i))
      end do
      deallocate(element%gausses)
    end if
    call finalizeShellLayerGausses(element)
    if(associated(element%equiForces)) deallocate(element%equiForces)
    if(associated(element%aux)) deallocate(element%aux)
  end subroutine

  !> Finalizer of fstr_solid
  subroutine fstr_solid_finalize( fstrSOLID )
    implicit none
    type(fstr_solid) :: fstrSOLID
    integer :: i

    if(associated(fstrSOLID%step_ctrl)) then
      do i=1, size(fstrSOLID%step_ctrl)
        call free_stepInfo(fstrSOLID%step_ctrl(i))
      end do
      deallocate(fstrSOLID%step_ctrl)
    end if
    call free_stepInfo(fstrSOLID%step_ctrl_restart)
    if(associated(fstrSOLID%output_ctrl)) then
      do i=1, size(fstrSOLID%output_ctrl)
        if(fstrSOLID%output_ctrl(i)%filenum == IUTB) close(fstrSOLID%output_ctrl(i)%filenum)
      end do
      deallocate(fstrSOLID%output_ctrl)
    end if

    if(associated(fstrSOLID%BOUNDARY_ngrp_GRPID)) deallocate(fstrSOLID%BOUNDARY_ngrp_GRPID)
    if(associated(fstrSOLID%BOUNDARY_ngrp_ID)) deallocate(fstrSOLID%BOUNDARY_ngrp_ID)
    if(associated(fstrSOLID%BOUNDARY_ngrp_type)) deallocate(fstrSOLID%BOUNDARY_ngrp_type)
    if(associated(fstrSOLID%BOUNDARY_ngrp_amp)) deallocate(fstrSOLID%BOUNDARY_ngrp_amp)
    if(associated(fstrSOLID%BOUNDARY_ngrp_val)) deallocate(fstrSOLID%BOUNDARY_ngrp_val)
    if(associated(fstrSOLID%BOUNDARY_ngrp_istot)) deallocate(fstrSOLID%BOUNDARY_ngrp_istot)
    if(associated(fstrSOLID%BOUNDARY_ngrp_rotID)) deallocate(fstrSOLID%BOUNDARY_ngrp_rotID)
    if(associated(fstrSOLID%BOUNDARY_ngrp_centerID)) deallocate(fstrSOLID%BOUNDARY_ngrp_centerID)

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

    if(associated(fstrSOLID%CLOAD_ngrp_GRPID)) deallocate(fstrSOLID%CLOAD_ngrp_GRPID)
    if(associated(fstrSOLID%CLOAD_ngrp_ID)) deallocate(fstrSOLID%CLOAD_ngrp_ID)
    if(associated(fstrSOLID%CLOAD_ngrp_DOF)) deallocate(fstrSOLID%CLOAD_ngrp_DOF)
    if(associated(fstrSOLID%CLOAD_ngrp_amp)) deallocate(fstrSOLID%CLOAD_ngrp_amp)
    if(associated(fstrSOLID%CLOAD_ngrp_val)) deallocate(fstrSOLID%CLOAD_ngrp_val)
    if(associated(fstrSOLID%CLOAD_ngrp_rotID)) deallocate(fstrSOLID%CLOAD_ngrp_rotID)
    if(associated(fstrSOLID%CLOAD_ngrp_centerID)) deallocate(fstrSOLID%CLOAD_ngrp_centerID)

    if(associated(fstrSOLID%TRANSFORM_ngrp_ID)) deallocate(fstrSOLID%TRANSFORM_ngrp_ID)
    if(associated(fstrSOLID%TRANSFORM_type)) deallocate(fstrSOLID%TRANSFORM_type)
    if(associated(fstrSOLID%TRANSFORM_ab)) deallocate(fstrSOLID%TRANSFORM_ab)
    if(associated(fstrSOLID%node_frame)) deallocate(fstrSOLID%node_frame)
    if(associated(fstrSOLID%frame_rot)) deallocate(fstrSOLID%frame_rot)
    if(associated(fstrSOLID%frame_on_axis)) deallocate(fstrSOLID%frame_on_axis)
    if(associated(fstrSOLID%frame_src)) deallocate(fstrSOLID%frame_src)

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

    if(associated(fstrSOLID%elemact%ELEMACT_egrp_GRPID)) deallocate(fstrSOLID%elemact%ELEMACT_egrp_GRPID)
    if(associated(fstrSOLID%elemact%ELEMACT_egrp_ID)) deallocate(fstrSOLID%elemact%ELEMACT_egrp_ID)
    if(associated(fstrSOLID%elemact%ELEMACT_egrp_amp)) deallocate(fstrSOLID%elemact%ELEMACT_egrp_amp)
    if(associated(fstrSOLID%elemact%ELEMACT_egrp_eps)) deallocate(fstrSOLID%elemact%ELEMACT_egrp_eps)
    if(associated(fstrSOLID%elemact%ELEMACT_egrp_depends)) deallocate(fstrSOLID%elemact%ELEMACT_egrp_depends)
    if(associated(fstrSOLID%elemact%ELEMACT_egrp_ts_lower)) deallocate(fstrSOLID%elemact%ELEMACT_egrp_ts_lower)
    if(associated(fstrSOLID%elemact%ELEMACT_egrp_ts_upper)) deallocate(fstrSOLID%elemact%ELEMACT_egrp_ts_upper)
    if(associated(fstrSOLID%elemact%ELEMACT_egrp_state)) deallocate(fstrSOLID%elemact%ELEMACT_egrp_state)

    if(associated(fstrSOLID%COUPLE_ngrp_ID)) deallocate(fstrSOLID%COUPLE_ngrp_ID)

    ! The stress and strain pointers of fstrSOLID and ENQM share the arrays of SOLID or SHELL
    if(associated(fstrSOLID%TNSTRAIN)) deallocate(fstrSOLID%TNSTRAIN)
    if(associated(fstrSOLID%TESTRAIN)) deallocate(fstrSOLID%TESTRAIN)
    if(associated(fstrSOLID%YIELD_RATIO)) deallocate(fstrSOLID%YIELD_RATIO)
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

    if(associated(fstrSOLID%SOLID)) then
      call fstr_solid_physic_val_finalize(fstrSOLID%SOLID)
      deallocate(fstrSOLID%SOLID)
    end if
    if(associated(fstrSOLID%SHELL)) then
      call fstr_solid_physic_val_finalize(fstrSOLID%SHELL)
      deallocate(fstrSOLID%SHELL)
    end if
    if(associated(fstrSOLID%BEAM)) then
      call fstr_solid_physic_val_finalize(fstrSOLID%BEAM)
      deallocate(fstrSOLID%BEAM)
    end if

    if(associated(fstrSOLID%is_rot)) deallocate(fstrSOLID%is_rot)

    if(associated(fstrSOLID%GL)) deallocate(fstrSOLID%GL)
    if(associated(fstrSOLID%GL0)) deallocate(fstrSOLID%GL0)
    if(associated(fstrSOLID%EFORCE)) deallocate(fstrSOLID%EFORCE)
    if(associated(fstrSOLID%QFORCE)) deallocate(fstrSOLID%QFORCE)
    if(associated(fstrSOLID%QFORCE_bak)) deallocate(fstrSOLID%QFORCE_bak)
    if(associated(fstrSOLID%DFORCE)) deallocate(fstrSOLID%DFORCE)
    if(associated(fstrSOLID%unode)) deallocate(fstrSOLID%unode)
    if(associated(fstrSOLID%unode_bak)) deallocate(fstrSOLID%unode_bak)
    if(associated(fstrSOLID%dunode)) deallocate(fstrSOLID%dunode)
    if(associated(fstrSOLID%ddunode)) deallocate(fstrSOLID%ddunode)
    if(associated(fstrSOLID%shell_node_mode)) deallocate(fstrSOLID%shell_node_mode)
    if(associated(fstrSOLID%shell_rot_state)) deallocate(fstrSOLID%shell_rot_state)
    if(associated(fstrSOLID%shell_ref_triad)) deallocate(fstrSOLID%shell_ref_triad)
    if(associated(fstrSOLID%shell_triad)) deallocate(fstrSOLID%shell_triad)
    if(associated(fstrSOLID%shell_triad_bak)) deallocate(fstrSOLID%shell_triad_bak)
    if(associated(fstrSOLID%shell_dtriad)) deallocate(fstrSOLID%shell_dtriad)
    if(associated(fstrSOLID%shell_drill)) deallocate(fstrSOLID%shell_drill)
    if(associated(fstrSOLID%shell_drill_bak)) deallocate(fstrSOLID%shell_drill_bak)
    if(associated(fstrSOLID%shell_ddrill)) deallocate(fstrSOLID%shell_ddrill)
    if(associated(fstrSOLID%temperature)) deallocate(fstrSOLID%temperature)
    if(associated(fstrSOLID%temp_bak)) deallocate(fstrSOLID%temp_bak)
    if(associated(fstrSOLID%last_temp)) deallocate(fstrSOLID%last_temp)

    if(associated(fstrSOLID%elements)) then
      do i=1, size(fstrSOLID%elements)
        call finalizeElement(fstrSOLID%elements(i))
      end do
      deallocate(fstrSOLID%elements)
    end if
    if(associated(fstrSOLID%materials)) then
      do i=1, size(fstrSOLID%materials)
        call finalizeMaterial(fstrSOLID%materials(i))
      end do
      deallocate(fstrSOLID%materials)
    end if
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
    if(associated(fstrSOLID%mpc_const)) deallocate(fstrSOLID%mpc_const)
    if(associated(fstrSOLID%sections)) deallocate(fstrSOLID%sections)

    if(associated(fstrSOLID%unode_bkup)) deallocate(fstrSOLID%unode_bkup)
    if(associated(fstrSOLID%QFORCE_bkup)) deallocate(fstrSOLID%QFORCE_bkup)
    if(associated(fstrSOLID%DFORCE_bkup)) deallocate(fstrSOLID%DFORCE_bkup)
    if(associated(fstrSOLID%last_temp_bkup)) deallocate(fstrSOLID%last_temp_bkup)
    if(associated(fstrSOLID%shell_triad_bkup)) deallocate(fstrSOLID%shell_triad_bkup)
    if(associated(fstrSOLID%shell_drill_bkup)) deallocate(fstrSOLID%shell_drill_bkup)
    if(associated(fstrSOLID%elements_bkup)) then
      do i=1, size(fstrSOLID%elements_bkup)
        call finalizeElement(fstrSOLID%elements_bkup(i))
      end do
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

end module m_fstr_solid_init
