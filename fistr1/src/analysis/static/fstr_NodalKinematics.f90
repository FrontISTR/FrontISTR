!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> \brief  Finite-rotation nodal kinematics for NLGEOM.
!>
!> This module manages the per-node geometric state (nodal frame / triad plus a
!> drilling scalar) needed when the Newton solution increment cannot be applied as
!> a simple vector addition to the nodal degrees of freedom.
!>
!> This path is used by elastic MITC3/MITC4/MITC9 shells (731/741/743 and split-layout 761/781)
!> under Total/Updated Lagrangian kinematics. Finite-rotation algebra lives in
!> m_static_LIB_shell_rotation; this module stores and advances the nodal frame state.
module m_fstr_NodalKinematics
  use m_fstr
  use m_static_LIB_shell, only: ShellRotationNodes, ShellSupportsFiniteRotation, ShellUsesFiniteRotation, &
    ShellReferenceTriad
  use m_static_LIB_shell_rotation, only: ShellIdentityTriad, ShellOrthonormalizeTriad, &
    ShellUpdateTriadWithIncrement, ShellComposeRotationVector
  implicit none

  private

  public :: fstr_ensure_finite_rotation_state
  public :: fstr_get_shell_nodal_state
  public :: fstr_begin_nodal_kinematics_step
  public :: fstr_apply_solution_increment
  public :: fstr_commit_solution_increment

contains

  !> Build the per-node reference frames once, by averaging the triads contributed
  !> by adjacent local shell elements. Already-initialized nodes are left untouched,
  !> so repeated calls are idempotent.
  subroutine fstr_ensure_finite_rotation_state( hecMESH, fstrSOLID, ndof )
    implicit none

    type (hecmwST_local_mesh), intent(in) :: hecMESH
    type (fstr_solid), intent(inout)      :: fstrSOLID
    integer(kind=kint), intent(in)        :: ndof

    integer(kind=kint) :: itype, is, iE, ic_type, icel, iiS, nn, j, node_id
    integer(kind=kint) :: node_offset, rotation_mode, shell_nnode, triad_etype
    integer(kind=kint), allocatable :: node_mode(:), node_count(:)
    real(kind=kreal), allocatable :: director_sum(:,:), tangent_sum(:,:)
    real(kind=kreal) :: ecoord(3, 9), triad(3, 3), trial(3, 3)
    real(kind=kreal) :: director(3), tangent(3), ref_axis(3), normv, proj

    if( .not. fstrSOLID%has_finite_rotation_kinematics ) return
    if( fstrSOLID%finite_rotation_state_ready ) return
    if( .not. associated(fstrSOLID%shell_rot_state) ) return

    allocate( director_sum(3, hecMESH%n_node) )
    allocate( tangent_sum(3, hecMESH%n_node) )
    allocate( node_mode(hecMESH%n_node) )
    allocate( node_count(hecMESH%n_node) )
    director_sum(:, :) = 0.0D0
    tangent_sum(:, :) = 0.0D0
    node_mode(:) = 0
    node_count(:) = 0

    do itype = 1, hecMESH%n_elem_type
      is = hecMESH%elem_type_index(itype-1) + 1
      iE = hecMESH%elem_type_index(itype)
      ic_type = hecMESH%elem_type_item(itype)
      call ShellRotationNodes( ic_type, triad_etype, shell_nnode, node_offset )
      if( shell_nnode == 0 ) cycle
      rotation_mode = 1
      if( node_offset > 0 ) rotation_mode = 2
      do icel = is, iE
        iiS = hecMESH%elem_node_index(icel-1)
        nn = hecMESH%elem_node_index(icel) - iiS
        if( .not. ShellSupportsFiniteRotation(ic_type, nn) ) cycle
        if( .not. associated( fstrSOLID%elements(icel)%gausses ) ) cycle
        if( .not. ShellUsesFiniteRotation( ic_type, nn, &
            fstrSOLID%elements(icel)%gausses(1)%pMaterial ) ) cycle

        do j = 1, shell_nnode
          node_id = hecMESH%elem_node_item(iiS+j)
          ecoord(1:3, j) = hecMESH%node(3*node_id-2:3*node_id)
        end do

        if( (rotation_mode == 1 .and. ndof >= 6) .or. rotation_mode == 2 ) then
          do j = 1, shell_nnode
            call ShellReferenceTriad( triad_etype, shell_nnode, ecoord(1:3, 1:shell_nnode), j, triad )
            node_id = hecMESH%elem_node_item(iiS+node_offset+j)
            if( node_id <= 0 .or. node_id > hecMESH%n_node ) cycle
            if( fstrSOLID%shell_rot_state(node_id) /= 0 ) cycle
            ! Accumulate contributions from adjacent local shell elements.
            director_sum(1:3, node_id) = director_sum(1:3, node_id) + triad(1:3, 3)
            tangent_sum(1:3, node_id) = tangent_sum(1:3, node_id) + triad(1:3, 1)
            node_count(node_id) = node_count(node_id) + 1
            node_mode(node_id) = rotation_mode
          end do
        endif
      end do
    end do

    do node_id = 1, hecMESH%n_node
      if( node_count(node_id) <= 0 ) cycle
      if( fstrSOLID%shell_rot_state(node_id) /= 0 ) cycle

      director(1:3) = director_sum(1:3, node_id)
      normv = dsqrt( dot_product( director(1:3), director(1:3) ) )
      if( normv <= 1.0D-14 ) then
        call ShellIdentityTriad( triad )
        call fstr_store_shell_triad_node( fstrSOLID, node_id, triad, node_mode(node_id) )
        cycle
      endif
      director(1:3) = director(1:3)/normv

      tangent(1:3) = tangent_sum(1:3, node_id)
      proj = dot_product( tangent(1:3), director(1:3) )
      tangent(1:3) = tangent(1:3) - proj*director(1:3)
      normv = dsqrt( dot_product( tangent(1:3), tangent(1:3) ) )
      if( normv <= 1.0D-14 ) then
        ref_axis(1:3) = (/ 1.0D0, 0.0D0, 0.0D0 /)
        if( dabs(director(1)) > 0.9D0 ) ref_axis(1:3) = (/ 0.0D0, 1.0D0, 0.0D0 /)
        proj = dot_product( ref_axis(1:3), director(1:3) )
        tangent(1:3) = ref_axis(1:3) - proj*director(1:3)
        normv = dsqrt( dot_product( tangent(1:3), tangent(1:3) ) )
      endif
      tangent(1:3) = tangent(1:3)/normv

      call ShellIdentityTriad( trial )
      trial(1:3, 1) = tangent(1:3)
      trial(1:3, 3) = director(1:3)
      call ShellOrthonormalizeTriad( trial, triad )
      call fstr_store_shell_triad_node( fstrSOLID, node_id, triad, node_mode(node_id) )
    end do

    deallocate( director_sum )
    deallocate( tangent_sum )
    deallocate( node_mode )
    deallocate( node_count )

    call fstr_update_initialized_finite_rotation_state( hecMESH, fstrSOLID )
    fstrSOLID%finite_rotation_state_ready = .true.

  end subroutine fstr_ensure_finite_rotation_state

  !> Gather the nodal frames of a shell element at its nodes with the rotations: those of the reference configuration,
  !> of the converged state and of the current Newton trial, and the trial drilling scalar. They are zero in a model
  !> without the finite-rotation formulation.
  subroutine fstr_get_shell_nodal_state( fstrSOLID, nodes, triad_ref, triad_cur, triad_tri, drill )
    type (fstr_solid), intent(in)            :: fstrSOLID
    integer(kind=kint), intent(in)           :: nodes(:)
    real(kind=kreal), intent(out)            :: triad_ref(:,:), triad_cur(:,:)
    real(kind=kreal), intent(out), optional  :: triad_tri(:,:), drill(:)

    integer(kind=kint) :: j, base

    do j = 1, size(nodes)
      base = 9*(nodes(j)-1)
      triad_ref(1:9,j) = 0.0D0
      triad_cur(1:9,j) = 0.0D0
      if( associated(fstrSOLID%shell_ref_triad) ) triad_ref(1:9,j) = fstrSOLID%shell_ref_triad(base+1:base+9)
      if( associated(fstrSOLID%shell_triad) )     triad_cur(1:9,j) = fstrSOLID%shell_triad(base+1:base+9)
      if( present(triad_tri) ) then
        triad_tri(1:9,j) = 0.0D0
        if( associated(fstrSOLID%shell_dtriad) )  triad_tri(1:9,j) = fstrSOLID%shell_dtriad(base+1:base+9)
      endif
      if( present(drill) ) then
        drill(j) = 0.0D0
        if( associated(fstrSOLID%shell_ddrill) )  drill(j) = fstrSOLID%shell_ddrill(nodes(j))
      endif
    end do

  end subroutine fstr_get_shell_nodal_state

  !> Snapshot the converged rotation state at the start of a load step and reset
  !> the Newton trial state to it.
  subroutine fstr_begin_nodal_kinematics_step( hecMESH, fstrSOLID, ndof )
    implicit none

    type (hecmwST_local_mesh), intent(in) :: hecMESH
    type (fstr_solid), intent(inout)      :: fstrSOLID
    integer(kind=kint), intent(in)        :: ndof

    call fstr_ensure_finite_rotation_state( hecMESH, fstrSOLID, ndof )
    if( .not. associated(fstrSOLID%shell_triad) ) return

    fstrSOLID%shell_triad_bak(:) = fstrSOLID%shell_triad(:)
    fstrSOLID%shell_drill_bak(:) = fstrSOLID%shell_drill(:)
    fstrSOLID%shell_dtriad(:) = fstrSOLID%shell_triad(:)
    fstrSOLID%shell_ddrill(:) = fstrSOLID%shell_drill(:)

  end subroutine fstr_begin_nodal_kinematics_step

  !> Apply the linear-solver solution increment x to the step displacement dunode.
  !>
  !> For ordinary nodes this is the usual dunode += x. For finite-rotation shell
  !> nodes the translational part is added directly while the rotational part is
  !> composed onto the trial nodal frame (dtriad) and drilling scalar.
  subroutine fstr_apply_solution_increment( hecMESH, fstrSOLID, ndof, x )
    implicit none

    type (hecmwST_local_mesh), intent(in)    :: hecMESH
    type (fstr_solid), intent(inout)         :: fstrSOLID
    integer(kind=kint), intent(in)           :: ndof
    real(kind=kreal), intent(in)             :: x(:)

    integer(kind=kint) :: node_id, idx, base
    real(kind=kreal) :: theta_inc(3), theta_compat(3)
    real(kind=kreal) :: triad_old(3, 3), triad_new(3, 3), drill_new

    if( .not. fstrSOLID%has_finite_rotation_kinematics ) then
      do node_id = 1, hecMESH%n_node
        idx = ndof*(node_id-1)
        fstrSOLID%dunode(idx+1:idx+ndof) = fstrSOLID%dunode(idx+1:idx+ndof) + x(idx+1:idx+ndof)
      end do
      return
    endif
    call fstr_ensure_finite_rotation_state( hecMESH, fstrSOLID, ndof )
    if( .not. associated(fstrSOLID%shell_node_mode) ) then
      do node_id = 1, hecMESH%n_node
        idx = ndof*(node_id-1)
        fstrSOLID%dunode(idx+1:idx+ndof) = fstrSOLID%dunode(idx+1:idx+ndof) + x(idx+1:idx+ndof)
      end do
      return
    endif

    do node_id = 1, hecMESH%n_node
      idx = ndof*(node_id-1)
      if( fstrSOLID%shell_node_mode(node_id) == 1 ) then
        fstrSOLID%dunode(idx+1:idx+3) = fstrSOLID%dunode(idx+1:idx+3) + x(idx+1:idx+3)
        theta_inc(1:3) = x(idx+4:idx+6)
        base = 9*(node_id-1)
        triad_old(1:3, 1) = fstrSOLID%shell_dtriad(base+1:base+3)
        triad_old(1:3, 2) = fstrSOLID%shell_dtriad(base+4:base+6)
        triad_old(1:3, 3) = fstrSOLID%shell_dtriad(base+7:base+9)
        call ShellUpdateTriadWithIncrement( triad_old, fstrSOLID%shell_ddrill(node_id), &
          theta_inc, triad_new, drill_new )
        fstrSOLID%shell_dtriad(base+1:base+3) = triad_new(1:3, 1)
        fstrSOLID%shell_dtriad(base+4:base+6) = triad_new(1:3, 2)
        fstrSOLID%shell_dtriad(base+7:base+9) = triad_new(1:3, 3)
        fstrSOLID%shell_ddrill(node_id) = drill_new
        ! update nodal rotation vector for output
        call ShellComposeRotationVector( fstrSOLID%dunode(idx+4:idx+6), x(idx+4:idx+6), theta_compat )
        fstrSOLID%dunode(idx+4:idx+6) = theta_compat(1:3)
        if( ndof > 6 ) then
          fstrSOLID%dunode(idx+7:idx+ndof) = fstrSOLID%dunode(idx+7:idx+ndof) + x(idx+7:idx+ndof)
        endif
      else if( fstrSOLID%shell_node_mode(node_id) == 2 ) then
        theta_inc(1:3) = x(idx+1:idx+3)
        base = 9*(node_id-1)
        triad_old(1:3, 1) = fstrSOLID%shell_dtriad(base+1:base+3)
        triad_old(1:3, 2) = fstrSOLID%shell_dtriad(base+4:base+6)
        triad_old(1:3, 3) = fstrSOLID%shell_dtriad(base+7:base+9)
        call ShellUpdateTriadWithIncrement( triad_old, fstrSOLID%shell_ddrill(node_id), &
          theta_inc, triad_new, drill_new )
        fstrSOLID%shell_dtriad(base+1:base+3) = triad_new(1:3, 1)
        fstrSOLID%shell_dtriad(base+4:base+6) = triad_new(1:3, 2)
        fstrSOLID%shell_dtriad(base+7:base+9) = triad_new(1:3, 3)
        fstrSOLID%shell_ddrill(node_id) = drill_new
        call ShellComposeRotationVector( fstrSOLID%dunode(idx+1:idx+3), x(idx+1:idx+3), theta_compat )
        fstrSOLID%dunode(idx+1:idx+3) = theta_compat(1:3)
      else
        fstrSOLID%dunode(idx+1:idx+ndof) = fstrSOLID%dunode(idx+1:idx+ndof) + x(idx+1:idx+ndof)
      endif
    end do

  end subroutine fstr_apply_solution_increment

  !> Commit the converged step increment dunode into the total displacement unode.
  !>
  !> For finite-rotation shell nodes the converged trial frame (dtriad) and
  !> drilling scalar become the converged state used to start the next load step.
  subroutine fstr_commit_solution_increment( hecMESH, fstrSOLID, ndof )
    implicit none

    type (hecmwST_local_mesh), intent(in)    :: hecMESH
    type (fstr_solid), intent(inout)         :: fstrSOLID
    integer(kind=kint), intent(in)           :: ndof

    integer(kind=kint) :: node_id, idx, base
    real(kind=kreal) :: theta_compat(3)

    if( .not. fstrSOLID%has_finite_rotation_kinematics ) then
      do node_id = 1, hecMESH%n_node
        idx = ndof*(node_id-1)
        fstrSOLID%unode(idx+1:idx+ndof) = fstrSOLID%unode(idx+1:idx+ndof) + fstrSOLID%dunode(idx+1:idx+ndof)
      end do
      return
    endif
    call fstr_ensure_finite_rotation_state( hecMESH, fstrSOLID, ndof )
    if( .not. associated(fstrSOLID%shell_node_mode) ) then
      do node_id = 1, hecMESH%n_node
        idx = ndof*(node_id-1)
        fstrSOLID%unode(idx+1:idx+ndof) = fstrSOLID%unode(idx+1:idx+ndof) + fstrSOLID%dunode(idx+1:idx+ndof)
      end do
      return
    endif

    do node_id = 1, hecMESH%n_node
      idx = ndof*(node_id-1)
      if( fstrSOLID%shell_node_mode(node_id) == 1 ) then
        fstrSOLID%unode(idx+1:idx+3) = fstrSOLID%unode(idx+1:idx+3) + fstrSOLID%dunode(idx+1:idx+3)
        base = 9*(node_id-1)
        fstrSOLID%shell_triad(base+1:base+9) = fstrSOLID%shell_dtriad(base+1:base+9)
        fstrSOLID%shell_drill(node_id) = fstrSOLID%shell_ddrill(node_id)
        ! update nodal rotation vector for output
        call ShellComposeRotationVector( fstrSOLID%unode(idx+4:idx+6), fstrSOLID%dunode(idx+4:idx+6), theta_compat )
        fstrSOLID%unode(idx+4:idx+6) = theta_compat(1:3)
        if( ndof > 6 ) then
          fstrSOLID%unode(idx+7:idx+ndof) = fstrSOLID%unode(idx+7:idx+ndof) + fstrSOLID%dunode(idx+7:idx+ndof)
        endif
      else if( fstrSOLID%shell_node_mode(node_id) == 2 ) then
        base = 9*(node_id-1)
        fstrSOLID%shell_triad(base+1:base+9) = fstrSOLID%shell_dtriad(base+1:base+9)
        fstrSOLID%shell_drill(node_id) = fstrSOLID%shell_ddrill(node_id)
        call ShellComposeRotationVector( fstrSOLID%unode(idx+1:idx+3), fstrSOLID%dunode(idx+1:idx+3), theta_compat )
        fstrSOLID%unode(idx+1:idx+3) = theta_compat(1:3)
      else
        fstrSOLID%unode(idx+1:idx+ndof) = fstrSOLID%unode(idx+1:idx+ndof) + fstrSOLID%dunode(idx+1:idx+ndof)
      endif
    end do

  end subroutine fstr_commit_solution_increment

  !> Store the reference frame into all rotation-state arrays for a fresh node.
  subroutine fstr_store_shell_triad_node( fstrSOLID, node_id, triad, mode )
    implicit none

    type (fstr_solid), intent(inout)  :: fstrSOLID
    integer(kind=kint), intent(in)    :: node_id, mode
    real(kind=kreal), intent(in)      :: triad(3, 3)

    integer(kind=kint) :: base

    if( node_id <= 0 ) return
    if( node_id > size(fstrSOLID%shell_rot_state) ) return
    if( fstrSOLID%shell_rot_state(node_id) /= 0 ) return

    base = 9*(node_id-1)
    fstrSOLID%shell_rot_state(node_id) = mode
    ! initialize reference and current shell triads
    fstrSOLID%shell_ref_triad(base+1:base+3) = triad(1:3, 1)
    fstrSOLID%shell_ref_triad(base+4:base+6) = triad(1:3, 2)
    fstrSOLID%shell_ref_triad(base+7:base+9) = triad(1:3, 3)
    fstrSOLID%shell_triad(base+1:base+3) = triad(1:3, 1)
    fstrSOLID%shell_triad(base+4:base+6) = triad(1:3, 2)
    fstrSOLID%shell_triad(base+7:base+9) = triad(1:3, 3)
    fstrSOLID%shell_triad_bak(base+1:base+9) = fstrSOLID%shell_triad(base+1:base+9)
    fstrSOLID%shell_dtriad(base+1:base+9) = fstrSOLID%shell_triad(base+1:base+9)
    fstrSOLID%shell_drill(node_id) = 0.0D0
    fstrSOLID%shell_drill_bak(node_id) = 0.0D0
    fstrSOLID%shell_ddrill(node_id) = 0.0D0

  end subroutine fstr_store_shell_triad_node

  !> Copy the synchronized reference triad into current and trial shell state.
  subroutine fstr_reset_shell_state_from_reference( fstrSOLID )
    implicit none

    type (fstr_solid), intent(inout) :: fstrSOLID

    integer(kind=kint) :: node_id, base

    if( .not. fstrSOLID%has_finite_rotation_kinematics ) return
    if( .not. associated(fstrSOLID%shell_rot_state) ) return
    if( .not. associated(fstrSOLID%shell_ref_triad) ) return

    do node_id = 1, size(fstrSOLID%shell_rot_state)
      if( fstrSOLID%shell_rot_state(node_id) == 0 ) cycle
      base = 9*(node_id-1)
      if( associated(fstrSOLID%shell_triad) ) &
        fstrSOLID%shell_triad(base+1:base+9) = fstrSOLID%shell_ref_triad(base+1:base+9)
      if( associated(fstrSOLID%shell_triad_bak) ) &
        fstrSOLID%shell_triad_bak(base+1:base+9) = fstrSOLID%shell_ref_triad(base+1:base+9)
      if( associated(fstrSOLID%shell_dtriad) ) &
        fstrSOLID%shell_dtriad(base+1:base+9) = fstrSOLID%shell_ref_triad(base+1:base+9)
      if( associated(fstrSOLID%shell_drill) ) fstrSOLID%shell_drill(node_id) = 0.0D0
      if( associated(fstrSOLID%shell_drill_bak) ) fstrSOLID%shell_drill_bak(node_id) = 0.0D0
      if( associated(fstrSOLID%shell_ddrill) ) fstrSOLID%shell_ddrill(node_id) = 0.0D0
    end do

  end subroutine fstr_reset_shell_state_from_reference

  !> Send each internal node's reference shell triad to the corresponding external nodes.
  !>
  !> The linear solver already updates the solution vector on external nodes.
  !> The additional shell communication is limited to the reference frame;
  !> step-dependent kinematic quantities are recomputed locally from the
  !> synchronized reference frame and the solver-updated nodal unknowns.
  subroutine fstr_update_initialized_finite_rotation_state( hecMESH, fstrSOLID )
    use m_hecmw_comm_f, only: hecmw_update_R
    implicit none

    type (hecmwST_local_mesh), intent(in) :: hecMESH
    type (fstr_solid), intent(inout)      :: fstrSOLID

    if( .not. fstrSOLID%has_finite_rotation_kinematics ) return

    if( associated(fstrSOLID%shell_ref_triad) ) &
      call hecmw_update_R( hecMESH, fstrSOLID%shell_ref_triad, hecMESH%n_node, 9 )

    call fstr_reset_shell_state_from_reference( fstrSOLID )

  end subroutine fstr_update_initialized_finite_rotation_state

end module m_fstr_NodalKinematics
