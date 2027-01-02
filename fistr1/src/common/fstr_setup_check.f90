!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> \brief This module provides the checks of the input that fstr_setup_prepare and fstr_setup_finish call,
!! independently of the input file format. A subroutine that only looks at the data read from the cards and the mesh,
!! and stops or warns if they cannot be used together, belongs here, with the functions it uses.
!! The allocations, the conversions and the defaults, and the checks made in the middle of them, are in
!! m_fstr_setup_finish. fstr_setup_finish calls its checks by fstr_check_before_element_init and
!! fstr_check_after_element_init. A check that looks at fstrSOLID%elements belongs to the latter.
module m_fstr_setup_check
  use m_fstr
  use fstr_setup_util, only &
    : fstr_setup_util_err_stop
  use m_static_get_prop, only &
    : fstr_mesh_is_anisotropic
  implicit none

contains

  !> The checks made before fstr_element_init, after the materials, the sections, the conditions and the steps are set,
  !> after setup_stepInfo_starttime, and after fstr_setup_TRANSFORM_post if there is a !TRANSFORM.
  !> Without fstrDYNAMIC, fstr_check_explicit_step_inputs, fstr_check_dynamic_displacements and
  !> fstr_check_freq_damping_inputs are skipped.
  !> Without fstrFREQ, fstr_check_freq_damping_inputs is skipped, and fstr_check_TRANSFORM is made as if there were
  !> no !FLOAD and no !FACCELERATION.
  subroutine fstr_check_before_element_init( hecMESH, fstrSOLID, fstrPARAM, fstrDYNAMIC, fstrFREQ )
    type(hecmwST_local_mesh), intent(in) :: hecMESH
    type(fstr_solid), intent(in) :: fstrSOLID
    type(fstr_param), intent(in) :: fstrPARAM
    type(fstr_dynamic), intent(in), optional :: fstrDYNAMIC   !< needed in the dynamic analysis
    type(fstr_freqanalysis), intent(in), optional :: fstrFREQ !< needed in the frequency response analysis
    type(fstr_freqanalysis) :: no_freq

    call fstr_check_beam_reference( hecMESH, fstrPARAM%solution_type )
    call fstr_check_equation_dof( hecMESH, fstrPARAM%solution_type )
    call fstr_check_material_inputs( hecMESH, fstrSOLID )
    if( present(fstrDYNAMIC) ) then
      call fstr_check_explicit_step_inputs( fstrSOLID, fstrDYNAMIC, fstrPARAM%solution_type )
      call fstr_check_dynamic_displacements( hecMESH, fstrSOLID, fstrDYNAMIC, fstrPARAM%solution_type )
      if( present(fstrFREQ) ) &
        call fstr_check_freq_damping_inputs( fstrSOLID, fstrFREQ, fstrDYNAMIC, fstrPARAM%solution_type )
    endif
    call fstr_check_curing_inputs( hecMESH, fstrSOLID, fstrPARAM )
    if( present(fstrFREQ) ) then
      call fstr_check_TRANSFORM( hecMESH, fstrSOLID, fstrPARAM, fstrFREQ )
    else
      call fstr_check_TRANSFORM( hecMESH, fstrSOLID, fstrPARAM, no_freq )
    endif
  end subroutine fstr_check_before_element_init

  !> The checks made after fstr_element_init
  subroutine fstr_check_after_element_init( hecMESH, fstrSOLID, fstrPARAM )
    type(hecmwST_local_mesh), intent(in) :: hecMESH
    type(fstr_solid), intent(in) :: fstrSOLID
    type(fstr_param), intent(in) :: fstrPARAM

    call fstr_check_connector_orientation( hecMESH, fstrSOLID )
    call fstr_check_shell_j2_inputs( hecMESH, fstrSOLID, fstrPARAM )
    call fstr_check_up_inputs( hecMESH, fstrSOLID )
    call fstr_check_reduced_inputs( hecMESH, fstrSOLID )
    call fstr_check_ndof4_inputs( hecMESH, fstrPARAM%solution_type )
    call fstr_check_shell_gauss_output( hecMESH, fstrSOLID )
    call fstr_check_secopt_inputs( hecMESH, fstrPARAM%solution_type )
  end subroutine fstr_check_after_element_init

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
  !> of the time increment. TIMEPOINTS is not allowed, since it is only for INC_TYPE=AUTO.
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
      if( fstrSOLID%materials(i)%nlgeom_flag == UPDATELAG ) &
        call curing_input_error( 'curing materials are not supported by !ELASTIC, CAUCHY' )
      ! TOTALLAG puts the thermal expansion and the cure shrinkage together into an isotropic stretch
      call fetch_Table( MC_ORTHOEXP, fstrSOLID%materials(i)%dict, table, ierr )
      if( .not.ierr .and. fstrSOLID%materials(i)%nlgeom_flag == TOTALLAG ) call curing_input_error( &
        'curing materials without !ELASTIC, INFINITESIMAL are not supported by !EXPANSION_COEFF, TYPE=ORTHOTROPIC' )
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
      solution_type /= kstEIGEN .and. solution_type /= kstSTATICEIGEN .and. solution_type /= kstHEAT ) return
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

  !> Warn of the equations ignored because of a DOF which the nodes do not have in the analysis.
  !> An equation is counted by the rank which owns its first node.
  subroutine fstr_check_equation_dof(hecMESH, solution_type)
    type(hecmwST_local_mesh), intent(in) :: hecMESH
    integer(kind=kint), intent(in)       :: solution_type
    integer(kind=kint) :: ndof, n_ignored, n_total, first_rank, i, j, j1, over
    character(len=512) :: msg
    character(len=16) :: num

    ndof = hecMESH%n_dof
    if( solution_type == kstHEAT ) ndof = 1

    n_ignored = 0
    do i = 1, hecMESH%mpc%n_mpc
      j1 = hecMESH%mpc%mpc_index(i-1) + 1
      if( hecMESH%node_ID(2*hecMESH%mpc%mpc_item(j1)) /= hecMESH%my_rank ) cycle
      over = 0
      do j = hecMESH%mpc%mpc_index(i), j1, -1
        if( hecMESH%mpc%mpc_dof(j) > ndof ) over = j
      enddo
      if( over == 0 ) cycle
      n_ignored = n_ignored + 1
      if( n_ignored > 1 ) cycle
      write(msg,'(6(a,i0),a)') 'the equation of node ', hecMESH%global_node_ID(hecMESH%mpc%mpc_item(j1)), ', dof ', &
        hecMESH%mpc%mpc_dof(j1), ' is ignored, since it has dof ', hecMESH%mpc%mpc_dof(over), ' of node ', &
        hecMESH%global_node_ID(hecMESH%mpc%mpc_item(over)), ', while a node has ', ndof, ' dof in this analysis'
    enddo

    n_total = n_ignored
    call hecmw_allreduce_I1( hecMESH, n_total, hecmw_sum )
    if( n_total == 0 ) return
    first_rank = merge( hecMESH%my_rank, hecMESH%PETOT, n_ignored > 0 )
    call hecmw_allreduce_I1( hecMESH, first_rank, hecmw_min )
    if( hecMESH%my_rank /= first_rank ) return
    if( n_total > 1 ) then
      write(num,'(i0)') n_total
      msg = trim(msg)//'; '//trim(num)//' equations are ignored in all for the same reason'
    endif
    write(*,'(2a)') '### Warning: !EQUATION : ', trim(msg)
    write(ILOG,'(2a)') '### Warning: !EQUATION : ', trim(msg)
  end subroutine fstr_check_equation_dof

end module m_fstr_setup_check
