!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> \brief  This module provides functions to read in and write out
!>         restart files

module m_fstr_Restart
  use m_utilities
  use m_fstr
  use mMechGauss, only: tGaussStatus, tElement
  use hecmw, only: hecmw_abort, hecmw_comm_get_comm
  use elementInfo, only: fe_quad4n, fe_quad8n, fe_hex8n, fe_hex20n
  use mContact, only: fstr_rebuild_contact_state
  implicit none

  !> First restart version whose header holds the version and which stores the integration rules.
  integer(kind=kint), parameter, private :: restart_version_rules = 7
  !> First restart version that stores the states of the ES/NS smoothing regions.
  integer(kind=kint), parameter, private :: restart_version_smoothing = 8
  !> First restart version that stores the active or inactive state of the elements.
  integer(kind=kint), parameter, private :: restart_version_elemact = 9
  !> First restart version that stores the sum of the incompatible dof of FORM361=IC in updated Lagrange.
  integer(kind=kint), parameter, private :: restart_version_aux_sum = 10

contains

  !> Stop restart processing with a rank-zero diagnostic.
  subroutine fstr_restart_abort(message)
    character(len=*), intent(in) :: message

    if( myrank == 0 ) write(*,*) 'ERROR: ', trim(message)
    call hecmw_abort(hecmw_comm_get_comm())
  end subroutine fstr_restart_abort

  !> Validate the allocated nodal arrays required by the version-6 shell block.
  subroutine fstr_validate_shell_nodal_state(fstrSOLID, nnode)
    type(fstr_solid), intent(in) :: fstrSOLID
    integer(kind=kint), intent(in) :: nnode

    if( .not. associated(fstrSOLID%shell_node_mode) ) then
      call fstr_restart_abort('shell_node_mode is not allocated.')
    else if( size(fstrSOLID%shell_node_mode) /= nnode ) then
      call fstr_restart_abort('shell_node_mode size does not match the mesh.')
    endif
    if( .not. associated(fstrSOLID%shell_rot_state) ) then
      call fstr_restart_abort('shell_rot_state is not allocated.')
    else if( size(fstrSOLID%shell_rot_state) /= nnode ) then
      call fstr_restart_abort('shell_rot_state size does not match the mesh.')
    endif
    if( .not. associated(fstrSOLID%shell_ref_triad) ) then
      call fstr_restart_abort('shell_ref_triad is not allocated.')
    else if( size(fstrSOLID%shell_ref_triad) /= 9*nnode ) then
      call fstr_restart_abort('shell_ref_triad size does not match the mesh.')
    endif
    if( .not. associated(fstrSOLID%shell_triad) ) then
      call fstr_restart_abort('shell_triad is not allocated.')
    else if( size(fstrSOLID%shell_triad) /= 9*nnode ) then
      call fstr_restart_abort('shell_triad size does not match the mesh.')
    endif
    if( .not. associated(fstrSOLID%shell_triad_bak) ) then
      call fstr_restart_abort('shell_triad_bak is not allocated.')
    else if( size(fstrSOLID%shell_triad_bak) /= 9*nnode ) then
      call fstr_restart_abort('shell_triad_bak size does not match the mesh.')
    endif
    if( .not. associated(fstrSOLID%shell_dtriad) ) then
      call fstr_restart_abort('shell_dtriad is not allocated.')
    else if( size(fstrSOLID%shell_dtriad) /= 9*nnode ) then
      call fstr_restart_abort('shell_dtriad size does not match the mesh.')
    endif
    if( .not. associated(fstrSOLID%shell_drill) ) then
      call fstr_restart_abort('shell_drill is not allocated.')
    else if( size(fstrSOLID%shell_drill) /= nnode ) then
      call fstr_restart_abort('shell_drill size does not match the mesh.')
    endif
    if( .not. associated(fstrSOLID%shell_drill_bak) ) then
      call fstr_restart_abort('shell_drill_bak is not allocated.')
    else if( size(fstrSOLID%shell_drill_bak) /= nnode ) then
      call fstr_restart_abort('shell_drill_bak size does not match the mesh.')
    endif
    if( .not. associated(fstrSOLID%shell_ddrill) ) then
      call fstr_restart_abort('shell_ddrill is not allocated.')
    else if( size(fstrSOLID%shell_ddrill) /= nnode ) then
      call fstr_restart_abort('shell_ddrill size does not match the mesh.')
    endif
  end subroutine fstr_validate_shell_nodal_state

  !> Return true when the model contains shell state that cannot be represented by restart version 5.
  logical function fstr_requires_shell_restart_v6(fstrSOLID)
    type(fstr_solid), intent(in) :: fstrSOLID
    integer :: i

    fstr_requires_shell_restart_v6 = fstrSOLID%has_finite_rotation_kinematics
    if( fstr_requires_shell_restart_v6 ) return
    if( .not. associated(fstrSOLID%elements) ) return
    do i = 1, size(fstrSOLID%elements)
      if( associated(fstrSOLID%elements(i)%shell_layer_gausses) ) then
        fstr_requires_shell_restart_v6 = .true.
        return
      endif
    end do
  end function fstr_requires_shell_restart_v6

  !> Abort instead of silently discarding finite-rotation or layer shell state.
  subroutine fstr_require_shell_restart_version(fstrSOLID, restart_version)
    type(fstr_solid), intent(in) :: fstrSOLID
    integer(kind=kint), intent(in) :: restart_version

    if( restart_version >= 6 ) return
    if( .not. fstr_requires_shell_restart_v6(fstrSOLID) ) return
    call fstr_restart_abort( &
      'restart VERSION >= 6 is required for finite-rotation or layered shell state.')
  end subroutine fstr_require_shell_restart_version

  !> Store one complete Gauss state.
  subroutine fstr_write_restart_gauss(gauss)
    type(tGaussStatus), intent(in) :: gauss
    integer(kind=kint) :: nif(2)
    real(kind=kreal) :: scalars(4)

    nif = 0
    if( associated(gauss%istatus) ) nif(1) = size(gauss%istatus)
    if( associated(gauss%fstatus) ) nif(2) = size(gauss%fstatus)
    scalars = (/ gauss%plstrain, gauss%strain_energy, gauss%strain_energy_bak, gauss%plpotential /)
    call hecmw_restart_add_int(nif, size(nif))
    call hecmw_restart_add_real(gauss%strain, size(gauss%strain))
    call hecmw_restart_add_real(gauss%strain_bak, size(gauss%strain_bak))
    call hecmw_restart_add_real(gauss%stress, size(gauss%stress))
    call hecmw_restart_add_real(gauss%stress_bak, size(gauss%stress_bak))
    call hecmw_restart_add_real(gauss%nqm, size(gauss%nqm))
    call hecmw_restart_add_real(gauss%strain_out, size(gauss%strain_out))
    call hecmw_restart_add_real(gauss%stress_out, size(gauss%stress_out))
    call hecmw_restart_add_real(scalars, size(scalars))
    if( nif(1) > 0 ) call hecmw_restart_add_int(gauss%istatus, nif(1))
    if( nif(2) > 0 ) call hecmw_restart_add_real(gauss%fstatus, nif(2))
  end subroutine fstr_write_restart_gauss

  !> Restore one complete Gauss state.
  subroutine fstr_read_restart_gauss(gauss)
    type(tGaussStatus), intent(inout) :: gauss
    integer(kind=kint) :: nif(2), current_nif(2)
    real(kind=kreal) :: scalars(4)

    call hecmw_restart_read_int(nif)
    current_nif = 0
    if( associated(gauss%istatus) ) current_nif(1) = size(gauss%istatus)
    if( associated(gauss%fstatus) ) current_nif(2) = size(gauss%fstatus)
    if( any(current_nif /= nif) ) then
      call fstr_restart_abort('Gauss-point material-state dimensions do not match the restart file.')
    endif
    call hecmw_restart_read_real(gauss%strain)
    call hecmw_restart_read_real(gauss%strain_bak)
    call hecmw_restart_read_real(gauss%stress)
    call hecmw_restart_read_real(gauss%stress_bak)
    call hecmw_restart_read_real(gauss%nqm)
    call hecmw_restart_read_real(gauss%strain_out)
    call hecmw_restart_read_real(gauss%stress_out)
    call hecmw_restart_read_real(scalars)
    gauss%plstrain = scalars(1)
    gauss%strain_energy = scalars(2)
    gauss%strain_energy_bak = scalars(3)
    gauss%plpotential = scalars(4)
    if( nif(1) > 0 ) call hecmw_restart_read_int(gauss%istatus)
    if( nif(2) > 0 ) call hecmw_restart_read_real(gauss%fstatus)
  end subroutine fstr_read_restart_gauss

  !> Restore the incompatible dof of an element. nerr is 1, with nothing restored, if the file holds
  !> a different number of them, such as without their sum over the past increments.
  subroutine fstr_read_restart_aux(element, nerr)
    type(tElement), intent(inout) :: element
    integer(kind=kint), intent(out) :: nerr
    integer(kind=kint) :: naux(2), current_naux(2), j

    nerr = 0
    call hecmw_restart_read_int(naux)
    current_naux = 0
    if( associated(element%aux) ) current_naux = shape(element%aux)
    if( any(current_naux /= naux) ) then
      nerr = 1
      return
    endif
    do j = 1, naux(2)
      call hecmw_restart_read_real(element%aux(:,j))
    enddo
  end subroutine fstr_read_restart_aux

  !> Abort if an older version is asked for, which has no sum of the incompatible dof of the past increments.
  subroutine fstr_require_aux_sum_restart_version(hecMESH, fstrSOLID, restart_version)
    type(hecmwST_local_mesh), intent(in) :: hecMESH
    type(fstr_solid), intent(in) :: fstrSOLID
    integer(kind=kint), intent(in) :: restart_version
    integer(kind=kint) :: i, nerr

    if( restart_version >= restart_version_aux_sum ) return
    nerr = 0
    do i = 1, hecMESH%n_elem
      if( .not. associated(fstrSOLID%elements(i)%aux) ) cycle
      if( size(fstrSOLID%elements(i)%aux, 2) > 3 ) nerr = 1
    enddo
    call hecmw_allreduce_I1(hecMESH, nerr, HECMW_MAX)
    if( nerr > 0 ) call fstr_restart_abort( &
      'restart VERSION >= 10 is required for FORM361=IC in updated Lagrange.')
  end subroutine fstr_require_aux_sum_restart_version

  !> Write committed nodal shell kinematics and all layer/thickness material histories.
  subroutine fstr_write_restart_shell_state(hecMESH, fstrSOLID)
    type(hecmwST_local_mesh), intent(in) :: hecMESH
    type(fstr_solid), intent(in) :: fstrSOLID
    integer(kind=kint) :: nodal_meta(2), layer_meta(3)
    integer :: i, j

    nodal_meta = 0
    if( fstrSOLID%has_finite_rotation_kinematics ) then
      call fstr_validate_shell_nodal_state(fstrSOLID, int(hecMESH%n_node, kind=kint))
      nodal_meta = (/ 1_kint, int(hecMESH%n_node, kind=kint) /)
    endif
    call hecmw_restart_add_int(nodal_meta, size(nodal_meta))
    if( nodal_meta(1) == 1 ) then
      call hecmw_restart_add_int(fstrSOLID%shell_node_mode, size(fstrSOLID%shell_node_mode))
      call hecmw_restart_add_int(fstrSOLID%shell_rot_state, size(fstrSOLID%shell_rot_state))
      call hecmw_restart_add_real(fstrSOLID%shell_ref_triad, size(fstrSOLID%shell_ref_triad))
      call hecmw_restart_add_real(fstrSOLID%shell_triad, size(fstrSOLID%shell_triad))
      call hecmw_restart_add_real(fstrSOLID%shell_triad_bak, size(fstrSOLID%shell_triad_bak))
      call hecmw_restart_add_real(fstrSOLID%shell_drill, size(fstrSOLID%shell_drill))
      call hecmw_restart_add_real(fstrSOLID%shell_drill_bak, size(fstrSOLID%shell_drill_bak))
    endif

    do i = 1, hecMESH%n_elem
      layer_meta = 0
      if( associated(fstrSOLID%elements(i)%shell_layer_gausses) ) then
        layer_meta(1) = fstrSOLID%elements(i)%shell_nlayer
        layer_meta(2) = fstrSOLID%elements(i)%shell_nthick
        layer_meta(3) = size(fstrSOLID%elements(i)%shell_layer_gausses)
      endif
      call hecmw_restart_add_int(layer_meta, size(layer_meta))
      do j = 1, layer_meta(3)
        call fstr_write_restart_gauss(fstrSOLID%elements(i)%shell_layer_gausses(j))
      enddo
    enddo
  end subroutine fstr_write_restart_shell_state

  !> Restore committed nodal shell kinematics and all layer/thickness material histories.
  subroutine fstr_read_restart_shell_state(hecMESH, fstrSOLID)
    type(hecmwST_local_mesh), intent(in) :: hecMESH
    type(fstr_solid), intent(inout) :: fstrSOLID
    integer(kind=kint) :: nodal_meta(2), layer_meta(3)
    integer :: i, j

    call hecmw_restart_read_int(nodal_meta)
    if( nodal_meta(1) == 1 ) then
      if( .not. fstrSOLID%has_finite_rotation_kinematics ) then
        call fstr_restart_abort('restart contains finite-rotation shell state for an incompatible model.')
      endif
      if( nodal_meta(2) /= hecMESH%n_node ) then
        call fstr_restart_abort('finite-rotation shell restart node count does not match the mesh.')
      endif
      call fstr_validate_shell_nodal_state(fstrSOLID, int(hecMESH%n_node, kind=kint))
      call hecmw_restart_read_int(fstrSOLID%shell_node_mode)
      call hecmw_restart_read_int(fstrSOLID%shell_rot_state)
      call hecmw_restart_read_real(fstrSOLID%shell_ref_triad)
      call hecmw_restart_read_real(fstrSOLID%shell_triad)
      call hecmw_restart_read_real(fstrSOLID%shell_triad_bak)
      call hecmw_restart_read_real(fstrSOLID%shell_drill)
      call hecmw_restart_read_real(fstrSOLID%shell_drill_bak)
      fstrSOLID%shell_dtriad = fstrSOLID%shell_triad
      fstrSOLID%shell_ddrill = fstrSOLID%shell_drill
      fstrSOLID%finite_rotation_state_ready = .true.
    else if( fstrSOLID%has_finite_rotation_kinematics ) then
      call fstr_restart_abort('restart file has no finite-rotation shell nodal state.')
    endif

    do i = 1, hecMESH%n_elem
      call hecmw_restart_read_int(layer_meta)
      if( layer_meta(3) > 0 ) then
        if( .not. associated(fstrSOLID%elements(i)%shell_layer_gausses) ) then
          call fstr_restart_abort( &
            'restart contains shell layer state for an unallocated element.')
        endif
        if( layer_meta(1) /= fstrSOLID%elements(i)%shell_nlayer .or. &
            layer_meta(2) /= fstrSOLID%elements(i)%shell_nthick .or. &
            layer_meta(3) /= size(fstrSOLID%elements(i)%shell_layer_gausses) ) then
          call fstr_restart_abort( &
            'shell layer restart dimensions do not match the current model.')
        endif
      else if( associated(fstrSOLID%elements(i)%shell_layer_gausses) ) then
        call fstr_restart_abort( &
          'restart file has no shell layer state required by the current model.')
      endif
      do j = 1, layer_meta(3)
        call fstr_read_restart_gauss(fstrSOLID%elements(i)%shell_layer_gausses(j))
      enddo
    enddo
  end subroutine fstr_read_restart_shell_state

  !> Whether a restart file of the version records the integration rule of the element type.
  logical function fstr_restart_records_rule(etype, version)
    integer(kind=kint), intent(in) :: etype, version

    fstr_restart_records_rule = version >= restart_version_rules .and. &
      ( etype == fe_quad4n .or. etype == fe_quad8n .or. etype == fe_hex8n .or. etype == fe_hex20n )
  end function fstr_restart_records_rule

  !> The rule of each element that a file of the version records (1: FI, 2: RI), which
  !> decides how many material states it stores. nmissing counts the elements with a
  !> reduced rule that the version cannot record.
  subroutine fstr_get_restart_rules(hecMESH, fstrSOLID, version, rules, nmissing)
    type(hecmwST_local_mesh), intent(in) :: hecMESH
    type(fstr_solid), intent(in) :: fstrSOLID
    integer(kind=kint), intent(in) :: version
    integer(kind=kint), allocatable, intent(out) :: rules(:)
    integer(kind=kint), intent(out) :: nmissing
    integer :: i, n

    nmissing = 0
    n = 0
    do i = 1, hecMESH%n_elem
      if( fstr_restart_records_rule(fstrSOLID%elements(i)%etype, version) ) then
        n = n + 1
      else if( fstr_element_is_reduced(fstrSOLID%elements(i)) ) then
        nmissing = nmissing + 1
      endif
    enddo
    allocate( rules(n) )
    n = 0
    do i = 1, hecMESH%n_elem
      if( .not. fstr_restart_records_rule(fstrSOLID%elements(i)%etype, version) ) cycle
      n = n + 1
      rules(n) = merge( 2, 1, fstr_element_is_reduced(fstrSOLID%elements(i)) )
    enddo
  end subroutine fstr_get_restart_rules

  !> Store the integration rules ahead of the material states.
  subroutine fstr_write_restart_rules(hecMESH, fstrSOLID, restart_version)
    type(hecmwST_local_mesh), intent(in) :: hecMESH
    type(fstr_solid), intent(in) :: fstrSOLID
    integer(kind=kint), intent(in) :: restart_version
    integer(kind=kint), allocatable :: rules(:)
    integer(kind=kint) :: n(1), nerr

    call fstr_get_restart_rules(hecMESH, fstrSOLID, restart_version, rules, nerr)
    call hecmw_allreduce_I1(hecMESH, nerr, HECMW_MAX)
    if( nerr > 0 ) call fstr_restart_abort( &
      'restart VERSION >= 7 is required for FORM241, FORM242, FORM361 or FORM362=RI.')
    if( restart_version < restart_version_rules ) return
    n(1) = size(rules)
    call hecmw_restart_add_int(n, 1)
    if( n(1) > 0 ) call hecmw_restart_add_int(rules, n(1))
  end subroutine fstr_write_restart_rules

  !> Stop before reading the material states when they were stored by another rule.
  !> A file older than version 7 has no record of the rules and holds the states of FI.
  subroutine fstr_check_restart_rules(hecMESH, fstrSOLID, file_version)
    type(hecmwST_local_mesh), intent(in) :: hecMESH
    type(fstr_solid), intent(in) :: fstrSOLID
    integer(kind=kint), intent(in) :: file_version
    integer(kind=kint), allocatable :: rules(:), saved(:)
    integer(kind=kint) :: n(1), nerr

    call fstr_get_restart_rules(hecMESH, fstrSOLID, file_version, rules, nerr)
    if( file_version >= restart_version_rules ) then
      call hecmw_restart_read_int(n)
      if( n(1) /= size(rules) ) then
        nerr = nerr + 1
      else if( n(1) > 0 ) then
        allocate( saved(n(1)) )
        call hecmw_restart_read_int(saved)
        nerr = nerr + count( saved /= rules )
      endif
    endif
    call hecmw_allreduce_I1(hecMESH, nerr, HECMW_MAX)
    if( nerr > 0 ) call fstr_restart_abort('The integration rule of the restart file does not match the current model.')
  end subroutine fstr_check_restart_rules

  !> Number of ES/NS smoothing regions whose state cannot be rebuilt from the displacement.
  integer(kind=kint) function fstr_count_smoothing_history(hecMESH, fstrSOLID)
    type(hecmwST_local_mesh), intent(in) :: hecMESH
    type(fstr_solid), intent(in) :: fstrSOLID
    integer(kind=kint) :: i, mtype
    type(tMaterial), pointer :: material

    fstr_count_smoothing_history = 0
    do i = hecMESH%n_elem+1, size(fstrSOLID%elements)
      material => fstrSOLID%elements(i)%gausses(1)%pMaterial
      mtype = material%mtype
      if( material%nlgeom_flag == UPDATELAG .or. isElastoplastic(mtype) .or. isCreep(mtype) .or. &
          isViscoelastic(mtype) .or. mtype == USERMATERIAL ) then
        fstr_count_smoothing_history = fstr_count_smoothing_history + 1
      endif
    enddo
  end function fstr_count_smoothing_history

  !> Store the states of the ES/NS smoothing regions after all other states.
  subroutine fstr_write_restart_smoothing_state(hecMESH, fstrSOLID, restart_version)
    type(hecmwST_local_mesh), intent(in) :: hecMESH
    type(fstr_solid), intent(in) :: fstrSOLID
    integer(kind=kint), intent(in) :: restart_version
    integer(kind=kint) :: i, patch_count(1), nerr

    if( restart_version < restart_version_smoothing ) then
      nerr = fstr_count_smoothing_history(hecMESH, fstrSOLID)
      call hecmw_allreduce_I1(hecMESH, nerr, HECMW_MAX)
      if( nerr > 0 ) call fstr_restart_abort( &
        'restart VERSION >= 8 is required for the material history of FORM341=SELECTIVE_ESNS.')
      return
    endif
    patch_count(1) = size(fstrSOLID%elements) - hecMESH%n_elem
    if( patch_count(1) == 0 ) return
    call hecmw_restart_add_int(patch_count, size(patch_count))
    do i = hecMESH%n_elem+1, size(fstrSOLID%elements)
      call fstr_write_restart_gauss(fstrSOLID%elements(i)%gausses(1))
      call hecmw_restart_add_real(fstrSOLID%elements(i)%equiForces, size(fstrSOLID%elements(i)%equiForces))
    enddo
    do i = 1, hecMESH%n_elem
      if( hecMESH%elem_type(i) /= 341 ) cycle
      if( fstrSOLID%sections(hecMESH%section_ID(i))%elemopt341 /= kel341SESNS ) cycle
      call hecmw_restart_add_real([fstrSOLID%elements(i)%gausses(1)%strain_energy], 1)
    enddo
  end subroutine fstr_write_restart_smoothing_state

  !> Restore the states of the ES/NS smoothing regions. A file older than version 8 has none.
  subroutine fstr_read_restart_smoothing_state(hecMESH, fstrSOLID, file_version)
    type(hecmwST_local_mesh), intent(in) :: hecMESH
    type(fstr_solid), intent(inout) :: fstrSOLID
    integer(kind=kint), intent(in) :: file_version
    integer(kind=kint) :: i, patch_count(1), nerr
    real(kind=kreal) :: energy(1)

    if( file_version < restart_version_smoothing ) then
      nerr = fstr_count_smoothing_history(hecMESH, fstrSOLID)
      call hecmw_allreduce_I1(hecMESH, nerr, HECMW_MAX)
      if( nerr > 0 ) call fstr_restart_abort('restart file has no ES/NS material history. Recreate it with this solver.')
      return
    endif
    if( size(fstrSOLID%elements) == hecMESH%n_elem ) return

    call hecmw_restart_read_int(patch_count)
    if( patch_count(1) /= size(fstrSOLID%elements) - hecMESH%n_elem ) then
      call fstr_restart_abort('ES/NS restart region count does not match the mesh.')
    endif
    do i = hecMESH%n_elem+1, size(fstrSOLID%elements)
      call fstr_read_restart_gauss(fstrSOLID%elements(i)%gausses(1))
      call hecmw_restart_read_real(fstrSOLID%elements(i)%equiForces)
    enddo
    do i = 1, hecMESH%n_elem
      if( hecMESH%elem_type(i) /= 341 ) cycle
      if( fstrSOLID%sections(hecMESH%section_ID(i))%elemopt341 /= kel341SESNS ) cycle
      call hecmw_restart_read_real(energy)
      fstrSOLID%elements(i)%gausses(1)%strain_energy = energy(1)
      fstrSOLID%elements(i)%gausses(1)%strain_energy_bak = energy(1)
    enddo
  end subroutine fstr_read_restart_smoothing_state

  !> Whether the control file has !ELEMENT_ACTIVATION, MODE=DAMAGE, whose state depends on the past.
  logical function fstr_has_damage_elemact(fstrSOLID)
    type(fstr_solid), intent(in) :: fstrSOLID
    integer(kind=kint) :: i

    fstr_has_damage_elemact = .false.
    do i = 1, fstrSOLID%elemact%ELEMACT_egrp_tot
      if( fstrSOLID%elemact%ELEMACT_egrp_amp(i) > 0 ) cycle
      if( fstrSOLID%elemact%ELEMACT_egrp_depends(i) /= kELACTD_NONE ) fstr_has_damage_elemact = .true.
    enddo
  end function fstr_has_damage_elemact

  !> Store the active or inactive state of the elements after all other states, with GRPID and the elements
  !> of each group that set it. The index of a group is not stored, as it depends on the control file.
  subroutine fstr_write_restart_elemact(hecMESH, fstrSOLID, restart_version)
    type(hecmwST_local_mesh), intent(in) :: hecMESH
    type(fstr_solid), intent(in) :: fstrSOLID
    integer(kind=kint), intent(in) :: restart_version
    integer(kind=kint), allocatable :: flags(:)
    integer(kind=kint) :: n(1), ngrp(1), head(2), i, ig, is

    if( restart_version < restart_version_elemact ) then
      if( fstr_has_damage_elemact(fstrSOLID) ) call fstr_restart_abort( &
        'restart VERSION >= 9 is required for !ELEMENT_ACTIVATION, MODE=DAMAGE.')
      return
    endif
    n(1) = 0
    if( fstrSOLID%elemact%ELEMACT_egrp_tot > 0 ) n(1) = hecMESH%n_elem
    call hecmw_restart_add_int(n, 1)
    if( n(1) == 0 ) return
    allocate( flags(n(1)) )
    do i = 1, n(1)
      flags(i) = fstrSOLID%elements(i)%elemact_flag
    enddo
    call hecmw_restart_add_int(flags, n(1))
    ngrp(1) = fstrSOLID%elemact%ELEMACT_egrp_tot
    call hecmw_restart_add_int(ngrp, 1)
    do i = 1, ngrp(1)
      ig = fstrSOLID%elemact%ELEMACT_egrp_ID(i)
      is = hecMESH%elem_group%grp_index(ig-1)
      head(1) = fstrSOLID%elemact%ELEMACT_egrp_GRPID(i)
      head(2) = hecMESH%elem_group%grp_index(ig) - is
      call hecmw_restart_add_int(head, 2)
      if( head(2) > 0 ) call hecmw_restart_add_int(hecMESH%elem_group%grp_item(is+1:is+head(2)), head(2))
    enddo
  end subroutine fstr_write_restart_elemact

  !> Restore the active or inactive state of the elements. A file older than version 9 has none.
  !> Only the elements of the present groups take it: the coefficient of the others is never set.
  !> Nor do the elements of a GRPID no longer present, as a step that does not use a GRPID makes them active.
  subroutine fstr_read_restart_elemact(hecMESH, fstrSOLID, file_version)
    type(hecmwST_local_mesh), intent(in) :: hecMESH
    type(fstr_solid), intent(inout) :: fstrSOLID
    integer(kind=kint), intent(in) :: file_version
    integer(kind=kint), allocatable :: flags(:), items(:)
    integer(kind=kint) :: n(1), ngrp(1), head(2), ngrp_now, i, ig, ik, icel
    logical, allocatable :: is_restored(:)

    if( file_version < restart_version_elemact ) then
      if( fstr_has_damage_elemact(fstrSOLID) ) call fstr_restart_abort( &
        'restart file has no state of !ELEMENT_ACTIVATION, MODE=DAMAGE. Recreate it with this solver.')
      return
    endif
    call hecmw_restart_read_int(n)
    if( n(1) == 0 ) return
    if( n(1) /= hecMESH%n_elem ) &
      call fstr_restart_abort('The number of elements of the restart file does not match the mesh.')
    allocate( flags(n(1)), is_restored(n(1)) )
    call hecmw_restart_read_int(flags)

    is_restored(:) = .false.
    ngrp_now = fstrSOLID%elemact%ELEMACT_egrp_tot
    do i = 1, ngrp_now
      ig = fstrSOLID%elemact%ELEMACT_egrp_ID(i)
      do ik = hecMESH%elem_group%grp_index(ig-1)+1, hecMESH%elem_group%grp_index(ig)
        is_restored(hecMESH%elem_group%grp_item(ik)) = .true.
      enddo
    enddo

    call hecmw_restart_read_int(ngrp)
    do i = 1, ngrp(1)
      call hecmw_restart_read_int(head)
      if( head(2) == 0 ) cycle
      allocate( items(head(2)) )
      call hecmw_restart_read_int(items)
      if( ngrp_now > 0 ) then
        if( all( fstrSOLID%elemact%ELEMACT_egrp_GRPID(1:ngrp_now) /= head(1) ) ) is_restored(items(:)) = .false.
      endif
      deallocate( items )
    enddo

    do icel = 1, n(1)
      if( is_restored(icel) ) fstrSOLID%elements(icel)%elemact_flag = flags(icel)
    enddo
  end subroutine fstr_read_restart_elemact

  !> Read in restart file
  !----------------------------------------------------------------------*
  subroutine fstr_read_restart(cstep,substep,step_count,ctime,dtime,hecMESH,fstrSOLID,fstrPARAM,contactNode)
    !----------------------------------------------------------------------*
    integer, intent(out)                  :: cstep       !< current step
    integer, intent(out)                  :: substep     !< current sub step
    integer, intent(out)                  :: step_count  !< current through step
    real(kind=kreal), intent(out)         :: ctime       !< current time
    real(kind=kreal), intent(out)         :: dtime       !< current time increment
    integer, intent(out)                  :: contactNode !< total number of contact nodes
    type (hecmwST_local_mesh), intent(in) :: hecMESH     !< hecmw mesh
    type (fstr_solid),intent(inout)       :: fstrSOLID   !< fstr_solid
    type(fstr_param), intent(in)          :: fstrPARAM

    integer :: i,j,restrt_step(4),nif(2),istat(1),nload_prev(1),nerr
    real(kind=kreal) :: times(3)

    call hecmw_restart_open()

    ! A file older than version 7 has a shorter header and leaves restrt_step(4) at 0.
    restrt_step = 0
    call hecmw_restart_read_int(restrt_step)
    if( fstrPARAM%restart_version >= 5 ) then
      if( myrank == 0 ) write(*,*) 'Reading restart file as new format(>=ver5.0)'
      call hecmw_restart_read_real(times)
      call hecmw_restart_read_int(fstrSOLID%NRstat_i)
      call hecmw_restart_read_real(fstrSOLID%NRstat_r)
      call hecmw_restart_read_int(istat)
    else
      if( myrank == 0 ) write(*,*) 'Reading restart file as old format(<ver5.0)'
    endif
    call hecmw_restart_read_int(nload_prev) !load info at previous step
    if( nload_prev(1)>0 ) then
      allocate(fstrSOLID%step_ctrl_restart%Load(nload_prev(1)))
      call hecmw_restart_read_int(fstrSOLID%step_ctrl_restart%Load)
    endif

    call hecmw_restart_read_real(fstrSOLID%unode)
    call hecmw_restart_read_real(fstrSOLID%unode_bak)
    call hecmw_restart_read_real(fstrSOLID%QFORCE)
    call fstr_require_shell_restart_version(fstrSOLID, fstrPARAM%restart_version)
    if( fstrPARAM%restart_version >= 6 ) call fstr_read_restart_shell_state(hecMESH, fstrSOLID)
    call fstr_check_restart_rules(hecMESH, fstrSOLID, restrt_step(4))

    nerr = 0
    do i= 1, hecMESH%n_elem
      if (hecmw_is_etype_link( fstrSOLID%elements(i)%etype )) cycle
      if (hecmw_is_etype_patch( fstrSOLID%elements(i)%etype )) cycle
      do j= 1, size(fstrSOLID%elements(i)%gausses)
        call hecmw_restart_read_int(nif)
        call hecmw_restart_read_real(fstrSOLID%elements(i)%gausses(j)%strain)
        call hecmw_restart_read_real(fstrSOLID%elements(i)%gausses(j)%strain_bak)
        call hecmw_restart_read_real(fstrSOLID%elements(i)%gausses(j)%stress)
        call hecmw_restart_read_real(fstrSOLID%elements(i)%gausses(j)%stress_bak)
        if( nif(1)>0 ) call hecmw_restart_read_int(fstrSOLID%elements(i)%gausses(j)%istatus)
        if( nif(2)>0 ) call hecmw_restart_read_real(fstrSOLID%elements(i)%gausses(j)%fstatus)
      enddo
      call fstr_read_restart_aux(fstrSOLID%elements(i), nerr)
      if( nerr > 0 ) exit
    enddo
    call hecmw_allreduce_I1(hecMESH, nerr, HECMW_MAX)
    if( nerr > 0 ) call fstr_restart_abort( &
      'The incompatible dof (FORM361=IC) of the restart file do not match the model. Recreate it with this solver.')

    if( associated( fstrSOLID%contacts ) ) then
      call hecmw_restart_read_int(nif)
      contactNode = nif(1)
      do i= 1, fstrSOLID%n_contacts
        do j= 1, size(fstrSOLID%contacts(i)%slave)
          call hecmw_restart_read_int(nif)
          fstrSOLID%contacts(i)%states(j)%surface = nif(1)
          fstrSOLID%contacts(i)%states(j)%state = nif(2)
          call hecmw_restart_read_real(fstrSOLID%contacts(i)%states(j)%lpos)
          call hecmw_restart_read_real(fstrSOLID%contacts(i)%states(j)%direction)
          call hecmw_restart_read_real(fstrSOLID%contacts(i)%states(j)%multiplier)
          call hecmw_restart_read_real(fstrSOLID%contacts(i)%states(j)%tangentForce_trial)
          call hecmw_restart_read_real(fstrSOLID%contacts(i)%states(j)%tangentForce_final)
          fstrSOLID%contacts(i)%states(j)%tangentForce(1:3)  = fstrSOLID%contacts(i)%states(j)%tangentForce_final(1:3)
          fstrSOLID%contacts(i)%states(j)%tangentForce1(1:3) = fstrSOLID%contacts(i)%states(j)%tangentForce_final(1:3)
        enddo
      enddo
    endif

    call fstr_read_restart_smoothing_state(hecMESH, fstrSOLID, restrt_step(4))
    call fstr_read_restart_elemact(hecMESH, fstrSOLID, restrt_step(4))
    call hecmw_restart_close()

    cstep = restrt_step(1)
    substep = restrt_step(2) + 1
    step_count = restrt_step(3)
    if( fstrPARAM%restart_version >= 5 ) then
      ctime = times(1)
      dtime = times(2)
      fstrSOLID%AutoINC_stat = istat(1)
      if( dabs(times(1)-times(3)) < 1.d-10 ) then
        cstep = cstep + 1
        substep = 1
      endif
      do i=1,size(fstrSOLID%step_ctrl)  !shift start time
        fstrSOLID%step_ctrl(i)%starttime = fstrSOLID%step_ctrl(i)%starttime + times(3)
      end do
    else
      ctime = fstrSOLID%step_ctrl(cstep)%starttime
      ctime = ctime + dble(substep-1)*fstrSOLID%step_ctrl(cstep)%initdt
      dtime = fstrSOLID%step_ctrl(cstep)%initdt
      if( dabs(ctime-fstrSOLID%step_ctrl(cstep)%starttime-fstrSOLID%step_ctrl(cstep)%elapsetime) < 1.d-10 ) then
        cstep = cstep + 1
        substep = 1
      endif
    endif

  end subroutine fstr_read_restart

  !> write out restart file
  !----------------------------------------------------------------------*
  subroutine fstr_write_restart(cstep,cstep_ext,substep,step_count,ctime,dtime,hecMESH,  &
      &  fstrSOLID,fstrPARAM,is_StepFinished,contactNode)
    !----------------------------------------------------------------------*
    integer, intent(in)                   :: cstep       !< current step (internal step id)
    integer, intent(in)                   :: cstep_ext   !< current step (external step id)
    integer, intent(in)                   :: substep    !< current sub step
    integer, intent(in)                   :: step_count !< current through step
    real(kind=kreal), intent(in)          :: ctime       !< current time
    real(kind=kreal), intent(in)          :: dtime       !< current time increment
    logical, intent(in)                   :: is_StepFinished
    integer, intent(in)                   :: contactNode!< number of contact nodes
    type (hecmwST_local_mesh), intent(in) :: hecMESH    !< hecmw mesh
    type (fstr_solid), intent(in)         :: fstrSOLID  !< fstr_solid
    type(fstr_param), intent(in)          :: fstrPARAM

    integer :: i,j,restrt_step(4),nif(2),istat(1),nload_prev(1),naux(2)
    real(kind=kreal) :: times(3)

    restrt_step(1) = cstep_ext
    restrt_step(2) = substep
    restrt_step(3) = step_count
    restrt_step(4) = fstrPARAM%restart_version
    times(1) = ctime
    times(2) = dtime
    if( is_StepFinished ) then
      times(3) = ctime
    else
      times(3) = fstrSOLID%step_ctrl(cstep)%starttime
    end if
    istat(1) = fstrSOLID%AutoINC_stat
    if( fstrPARAM%restart_version >= restart_version_rules ) then
      call hecmw_restart_add_int(restrt_step,4)
    else
      call hecmw_restart_add_int(restrt_step,3)
    endif
    if( fstrPARAM%restart_version >= 5 ) then
      call hecmw_restart_add_real(times,size(times))
      call hecmw_restart_add_int(fstrSOLID%NRstat_i,size(fstrSOLID%NRstat_i))
      call hecmw_restart_add_real(fstrSOLID%NRstat_r,size(fstrSOLID%NRstat_r))
      call hecmw_restart_add_int(istat,1)
    endif
    nload_prev(1) = 0
    if( is_StepFinished ) then
      if( associated(fstrSOLID%step_ctrl(cstep)%Load) ) nload_prev(1) = size(fstrSOLID%step_ctrl(cstep)%Load)
      call hecmw_restart_add_int(nload_prev,1)
      if( nload_prev(1)>0 ) call hecmw_restart_add_int(fstrSOLID%step_ctrl(cstep)%Load,nload_prev(1))
    else
      if( cstep>1 ) then
        if( associated(fstrSOLID%step_ctrl(cstep-1)%Load) ) nload_prev(1) = size(fstrSOLID%step_ctrl(cstep-1)%Load)
        call hecmw_restart_add_int(nload_prev,1)
        if( nload_prev(1)>0 ) call hecmw_restart_add_int(fstrSOLID%step_ctrl(cstep-1)%Load,nload_prev(1))
      else
        if( associated(fstrSOLID%step_ctrl_restart%Load) ) nload_prev(1) = size(fstrSOLID%step_ctrl_restart%Load)
        call hecmw_restart_add_int(nload_prev,1)
        if( nload_prev(1)>0 ) call hecmw_restart_add_int(fstrSOLID%step_ctrl_restart%Load,nload_prev(1))
      endif
    end if

    call hecmw_restart_add_real(fstrSOLID%unode,size(fstrSOLID%unode))
    call hecmw_restart_add_real(fstrSOLID%unode_bak,size(fstrSOLID%unode_bak))
    call hecmw_restart_add_real(fstrSOLID%QFORCE,size(fstrSOLID%QFORCE))
    call fstr_require_shell_restart_version(fstrSOLID, fstrPARAM%restart_version)
    if( fstrPARAM%restart_version >= 6 ) call fstr_write_restart_shell_state(hecMESH, fstrSOLID)
    call fstr_write_restart_rules(hecMESH, fstrSOLID, fstrPARAM%restart_version)
    call fstr_require_aux_sum_restart_version(hecMESH, fstrSOLID, fstrPARAM%restart_version)

    do i= 1, hecMESH%n_elem
      if (hecmw_is_etype_link( fstrSOLID%elements(i)%etype )) cycle
      if (hecmw_is_etype_patch( fstrSOLID%elements(i)%etype )) cycle
      do j= 1, size(fstrSOLID%elements(i)%gausses)
        nif = 0
        if( associated(fstrSOLID%elements(i)%gausses(j)%istatus) ) nif(1)=size(fstrSOLID%elements(i)%gausses(j)%istatus)
        if( associated(fstrSOLID%elements(i)%gausses(j)%fstatus) ) nif(2)=size(fstrSOLID%elements(i)%gausses(j)%fstatus)
        call hecmw_restart_add_int(nif,size(nif))
        call hecmw_restart_add_real(fstrSOLID%elements(i)%gausses(j)%strain,size(fstrSOLID%elements(i)%gausses(j)%strain))
        call hecmw_restart_add_real(fstrSOLID%elements(i)%gausses(j)%strain_bak,size(fstrSOLID%elements(i)%gausses(j)%strain_bak))
        call hecmw_restart_add_real(fstrSOLID%elements(i)%gausses(j)%stress,size(fstrSOLID%elements(i)%gausses(j)%stress))
        call hecmw_restart_add_real(fstrSOLID%elements(i)%gausses(j)%stress_bak,size(fstrSOLID%elements(i)%gausses(j)%stress_bak))
        if( nif(1)>0 ) then
          call hecmw_restart_add_int(fstrSOLID%elements(i)%gausses(j)%istatus,size(fstrSOLID%elements(i)%gausses(j)%istatus))
        endif
        if( nif(2)>0 ) then
          call hecmw_restart_add_real(fstrSOLID%elements(i)%gausses(j)%fstatus,size(fstrSOLID%elements(i)%gausses(j)%fstatus))
        endif
      enddo
      naux = 0
      if( associated(fstrSOLID%elements(i)%aux) ) naux=shape(fstrSOLID%elements(i)%aux)
      call hecmw_restart_add_int(naux,size(naux))
      do j= 1, naux(2)
        call hecmw_restart_add_real(fstrSOLID%elements(i)%aux(:,j),naux(1))
      enddo
    enddo

    if( associated( fstrSOLID%contacts ) ) then
      nif(1) = contactNode
      call hecmw_restart_add_int(nif,size(nif))
      do i= 1, fstrSOLID%n_contacts
        do j= 1, size(fstrSOLID%contacts(i)%slave)
          nif(1) = fstrSOLID%contacts(i)%states(j)%surface
          nif(2) = fstrSOLID%contacts(i)%states(j)%state
          call hecmw_restart_add_int(nif,size(nif))
          call hecmw_restart_add_real(fstrSOLID%contacts(i)%states(j)%lpos,size(fstrSOLID%contacts(i)%states(j)%lpos))
          call hecmw_restart_add_real(fstrSOLID%contacts(i)%states(j)%direction,size(fstrSOLID%contacts(i)%states(j)%direction))
          call hecmw_restart_add_real(fstrSOLID%contacts(i)%states(j)%multiplier,size(fstrSOLID%contacts(i)%states(j)%multiplier))
          call hecmw_restart_add_real(fstrSOLID%contacts(i)%states(j)%tangentForce_trial, &
            size(fstrSOLID%contacts(i)%states(j)%tangentForce_trial))
          call hecmw_restart_add_real(fstrSOLID%contacts(i)%states(j)%tangentForce_final, &
            size(fstrSOLID%contacts(i)%states(j)%tangentForce_final))
        enddo
      enddo
    endif

    call fstr_write_restart_smoothing_state(hecMESH, fstrSOLID, fstrPARAM%restart_version)
    call fstr_write_restart_elemact(hecMESH, fstrSOLID, fstrPARAM%restart_version)
    call hecmw_restart_write()

  end subroutine fstr_write_restart

  !> Read in restart file for nonlinear dynamic analysis
  !----------------------------------------------------------------------*
  subroutine fstr_read_restart_dyna_nl(cstep,substep,hecMESH,fstrSOLID,fstrDYNAMIC,fstrPARAM,contactNode,step_count)
    !----------------------------------------------------------------------*
    integer, intent(out)                  :: cstep       !< current step
    integer, intent(out)                  :: substep     !< current substep
    integer, intent(out), optional        :: contactNode !< number of contact nodes
    integer, intent(out), optional        :: step_count  !< total step count for result output
    type (hecmwST_local_mesh), intent(in) :: hecMESH     !< hecmw mesh
    type (fstr_solid),intent(inout)       :: fstrSOLID   !< fstr_solid
    type ( fstr_dynamic), intent(inout)   :: fstrDYNAMIC
    type(fstr_param), intent(in)          :: fstrPARAM

    integer :: i,j,restrt_step(4),nif(2),istat(1),nload_prev(1),nerr,dyna_int(1)
    real(kind=kreal) :: times(3),dyna_data(1)

    call hecmw_restart_open()

    !--- Common header (same format as static restart) ---
    ! A file older than version 7 has a shorter header and leaves restrt_step(4) at 0.
    restrt_step = 0
    call hecmw_restart_read_int(restrt_step)
    if( fstrPARAM%restart_version >= 5 ) then
      if( myrank == 0 ) write(*,*) 'Reading dynamic restart file as new format(>=ver5.0)'
      call hecmw_restart_read_real(times)
      call hecmw_restart_read_int(fstrSOLID%NRstat_i)
      call hecmw_restart_read_real(fstrSOLID%NRstat_r)
      call hecmw_restart_read_int(istat)
    else
      if( myrank == 0 ) write(*,*) 'Reading dynamic restart file as old format(<ver5.0)'
    endif
    call hecmw_restart_read_int(nload_prev)
    if( nload_prev(1)>0 ) then
      allocate(fstrSOLID%step_ctrl_restart%Load(nload_prev(1)))
      call hecmw_restart_read_int(fstrSOLID%step_ctrl_restart%Load)
    endif

    call hecmw_restart_read_real(fstrSOLID%unode)
    call hecmw_restart_read_real(fstrSOLID%unode_bak)
    call hecmw_restart_read_real(fstrSOLID%QFORCE)
    call fstr_require_shell_restart_version(fstrSOLID, fstrPARAM%restart_version)
    if( fstrPARAM%restart_version >= 6 ) call fstr_read_restart_shell_state(hecMESH, fstrSOLID)
    call fstr_check_restart_rules(hecMESH, fstrSOLID, restrt_step(4))

    nerr = 0
    do i= 1, hecMESH%n_elem
      if (hecmw_is_etype_link( fstrSOLID%elements(i)%etype )) cycle
      if (hecmw_is_etype_patch( fstrSOLID%elements(i)%etype )) cycle
      do j= 1, size(fstrSOLID%elements(i)%gausses)
        call hecmw_restart_read_int(nif)
        call hecmw_restart_read_real(fstrSOLID%elements(i)%gausses(j)%strain)
        call hecmw_restart_read_real(fstrSOLID%elements(i)%gausses(j)%strain_bak)
        call hecmw_restart_read_real(fstrSOLID%elements(i)%gausses(j)%stress)
        call hecmw_restart_read_real(fstrSOLID%elements(i)%gausses(j)%stress_bak)
        if( nif(1)>0 ) call hecmw_restart_read_int(fstrSOLID%elements(i)%gausses(j)%istatus)
        if( nif(2)>0 ) call hecmw_restart_read_real(fstrSOLID%elements(i)%gausses(j)%fstatus)
      enddo
      call fstr_read_restart_aux(fstrSOLID%elements(i), nerr)
      if( nerr > 0 ) exit
    enddo
    call hecmw_allreduce_I1(hecMESH, nerr, HECMW_MAX)
    if( nerr > 0 ) call fstr_restart_abort( &
      'The incompatible dof (FORM361=IC) of the restart file do not match the model. Recreate it with this solver.')

    if(present(contactNode)) then
      call hecmw_restart_read_int(nif)
      contactNode = nif(1)
      do i= 1, fstrSOLID%n_contacts
        do j= 1, size(fstrSOLID%contacts(i)%slave)
          call hecmw_restart_read_int(nif)
          fstrSOLID%contacts(i)%states(j)%surface = nif(1)
          fstrSOLID%contacts(i)%states(j)%state = nif(2)
          call hecmw_restart_read_real(fstrSOLID%contacts(i)%states(j)%lpos)
          call hecmw_restart_read_real(fstrSOLID%contacts(i)%states(j)%direction)
          call hecmw_restart_read_real(fstrSOLID%contacts(i)%states(j)%multiplier)
          call hecmw_restart_read_real(fstrSOLID%contacts(i)%states(j)%tangentForce_trial)
          call hecmw_restart_read_real(fstrSOLID%contacts(i)%states(j)%tangentForce_final)
          fstrSOLID%contacts(i)%states(j)%tangentForce(1:3)  = fstrSOLID%contacts(i)%states(j)%tangentForce_final(1:3)
          fstrSOLID%contacts(i)%states(j)%tangentForce1(1:3) = fstrSOLID%contacts(i)%states(j)%tangentForce_final(1:3)
        enddo
      enddo
    endif

    !--- Dynamic-specific data ---
    call hecmw_restart_read_int(dyna_int)
    fstrDYNAMIC%idx_eqa = dyna_int(1)
    call hecmw_restart_read_real(dyna_data)
    fstrDYNAMIC%strainEnergy = dyna_data(1)
    ! the next increment adds its work to the strain energy from this force
    fstrSOLID%QFORCE_bak(:) = fstrSOLID%QFORCE(:)
    if( fstrDYNAMIC%idx_eqa /= 11 ) then
      call hecmw_restart_read_real(fstrDYNAMIC%DISP(:,1))
      call hecmw_restart_read_real(fstrDYNAMIC%VEL(:,1))
      call hecmw_restart_read_real(fstrDYNAMIC%ACC(:,1))
      if( fstrDYNAMIC%idx_eqa == 2 ) call hecmw_restart_read_real(fstrDYNAMIC%HHT_FORCE)
    else
      call hecmw_restart_read_real(fstrDYNAMIC%DISP(:,1))
      call hecmw_restart_read_real(fstrDYNAMIC%DISP(:,3))
    endif
    do i= 1, hecMESH%n_elem
      if (hecmw_is_etype_link( fstrSOLID%elements(i)%etype )) cycle
      if (hecmw_is_etype_patch( fstrSOLID%elements(i)%etype )) cycle
      call hecmw_restart_read_real(fstrSOLID%elements(i)%equiForces)
    enddo

    call fstr_read_restart_smoothing_state(hecMESH, fstrSOLID, restrt_step(4))
    call fstr_read_restart_elemact(hecMESH, fstrSOLID, restrt_step(4))
    call hecmw_restart_close()

    !--- Restore step info (same logic as static restart) ---
    cstep = restrt_step(1)
    substep = restrt_step(2) + 1
    if( present(step_count) ) step_count = restrt_step(3)
    if( fstrPARAM%restart_version >= 5 ) then
      fstrDYNAMIC%t_curr = times(1)
      fstrDYNAMIC%t_delta = times(2)
      fstrSOLID%AutoINC_stat = istat(1)
      if( dabs(times(1)-times(3)) < 1.d-10 ) then
        cstep = cstep + 1
        substep = 1
      endif
      do i=1,size(fstrSOLID%step_ctrl)
        fstrSOLID%step_ctrl(i)%starttime = fstrSOLID%step_ctrl(i)%starttime + times(3)
      end do
    else
      fstrDYNAMIC%t_curr = fstrSOLID%step_ctrl(cstep)%starttime
      fstrDYNAMIC%t_curr = fstrDYNAMIC%t_curr + dble(substep-1)*fstrSOLID%step_ctrl(cstep)%initdt
      fstrDYNAMIC%t_delta = fstrSOLID%step_ctrl(cstep)%initdt
      if( dabs(fstrDYNAMIC%t_curr-fstrSOLID%step_ctrl(cstep)%starttime &
        -fstrSOLID%step_ctrl(cstep)%elapsetime) < 1.d-10 ) then
        cstep = cstep + 1
        substep = 1
      endif
    endif

  end subroutine fstr_read_restart_dyna_nl

  !> Rebuild the state that the restart file does not hold. Call it right after reading the restart file.
  !! Steps of the restarted run are counted from 1, whatever step the restart file was written in.
  subroutine fstr_rebuild_state_after_restart(hecMESH,fstrSOLID,fstrPARAM)
    type (hecmwST_local_mesh), intent(in) :: hecMESH     !< hecmw mesh
    type (fstr_solid),intent(inout)       :: fstrSOLID   !< fstr_solid
    type(fstr_param), intent(in)          :: fstrPARAM

    logical :: rebuild_overlap

    ! static analysis releases the overlap of !CONTACT_INTERFERENCE with time, so the current one is not the initial one
    rebuild_overlap = ( fstrPARAM%solution_type == kstDYNAMIC )
    if( associated( fstrSOLID%contacts ) ) &
      call fstr_rebuild_contact_state( 1, hecMESH, fstrSOLID, rebuild_overlap )

  end subroutine fstr_rebuild_state_after_restart

  !> write out restart file for nonlinear dynamic analysis
  !----------------------------------------------------------------------*
  subroutine fstr_write_restart_dyna_nl(cstep,substep,hecMESH,fstrSOLID, &
    fstrDYNAMIC,fstrPARAM,is_StepFinished,contactNode,step_count)
    !----------------------------------------------------------------------*
    integer, intent(in)                   :: cstep      !< current step
    integer, intent(in)                   :: substep    !< current substep
    logical, intent(in)                   :: is_StepFinished !< whether the step has finished
    integer, intent(in), optional         :: contactNode!< number of contact nodes
    integer, intent(in), optional         :: step_count !< total step count for result output
    type (hecmwST_local_mesh), intent(in) :: hecMESH    !< hecmw mesh
    type (fstr_solid), intent(in)         :: fstrSOLID  !< fstr_solid
    type ( fstr_dynamic), intent(in)      :: fstrDYNAMIC
    type(fstr_param), intent(in)          :: fstrPARAM

    integer :: i,j,restrt_step(4),nif(2),istat(1),nload_prev(1),naux(2),dyna_int(1)
    real(kind=kreal) :: times(3),dyna_data(1)

    !--- Common header (same format as static restart) ---
    restrt_step(1) = cstep
    restrt_step(2) = substep
    if( present(step_count) ) then
      restrt_step(3) = step_count
    else
      restrt_step(3) = 0
    endif
    restrt_step(4) = fstrPARAM%restart_version
    if( fstrPARAM%restart_version >= restart_version_rules ) then
      call hecmw_restart_add_int(restrt_step,4)
    else
      call hecmw_restart_add_int(restrt_step,3)
    endif
    if( fstrPARAM%restart_version >= 5 ) then
      times(1) = fstrDYNAMIC%t_curr
      times(2) = fstrDYNAMIC%t_delta
      if( is_StepFinished ) then
        times(3) = fstrDYNAMIC%t_curr
      else
        times(3) = fstrSOLID%step_ctrl(cstep)%starttime
      end if
      call hecmw_restart_add_real(times,size(times))
      call hecmw_restart_add_int(fstrSOLID%NRstat_i,size(fstrSOLID%NRstat_i))
      call hecmw_restart_add_real(fstrSOLID%NRstat_r,size(fstrSOLID%NRstat_r))
      istat(1) = fstrSOLID%AutoINC_stat
      call hecmw_restart_add_int(istat,1)
    endif
    nload_prev(1) = 0
    call hecmw_restart_add_int(nload_prev,1)

    call hecmw_restart_add_real(fstrSOLID%unode,size(fstrSOLID%unode))
    call hecmw_restart_add_real(fstrSOLID%unode_bak,size(fstrSOLID%unode_bak))
    call hecmw_restart_add_real(fstrSOLID%QFORCE,size(fstrSOLID%QFORCE))
    call fstr_require_shell_restart_version(fstrSOLID, fstrPARAM%restart_version)
    if( fstrPARAM%restart_version >= 6 ) call fstr_write_restart_shell_state(hecMESH, fstrSOLID)
    call fstr_write_restart_rules(hecMESH, fstrSOLID, fstrPARAM%restart_version)
    call fstr_require_aux_sum_restart_version(hecMESH, fstrSOLID, fstrPARAM%restart_version)

    do i= 1, hecMESH%n_elem
      if (hecmw_is_etype_link( fstrSOLID%elements(i)%etype )) cycle
      if (hecmw_is_etype_patch( fstrSOLID%elements(i)%etype )) cycle
      do j= 1, size(fstrSOLID%elements(i)%gausses)
        nif = 0
        if( associated(fstrSOLID%elements(i)%gausses(j)%istatus) ) nif(1)=size(fstrSOLID%elements(i)%gausses(j)%istatus)
        if( associated(fstrSOLID%elements(i)%gausses(j)%fstatus) ) nif(2)=size(fstrSOLID%elements(i)%gausses(j)%fstatus)
        call hecmw_restart_add_int(nif,size(nif))
        call hecmw_restart_add_real(fstrSOLID%elements(i)%gausses(j)%strain,size(fstrSOLID%elements(i)%gausses(j)%strain))
        call hecmw_restart_add_real(fstrSOLID%elements(i)%gausses(j)%strain_bak,size(fstrSOLID%elements(i)%gausses(j)%strain_bak))
        call hecmw_restart_add_real(fstrSOLID%elements(i)%gausses(j)%stress,size(fstrSOLID%elements(i)%gausses(j)%stress))
        call hecmw_restart_add_real(fstrSOLID%elements(i)%gausses(j)%stress_bak,size(fstrSOLID%elements(i)%gausses(j)%stress_bak))
        if( nif(1)>0 ) then
          call hecmw_restart_add_int(fstrSOLID%elements(i)%gausses(j)%istatus,size(fstrSOLID%elements(i)%gausses(j)%istatus))
        endif
        if( nif(2)>0 ) then
          call hecmw_restart_add_real(fstrSOLID%elements(i)%gausses(j)%fstatus,size(fstrSOLID%elements(i)%gausses(j)%fstatus))
        endif
      enddo
      naux = 0
      if( associated(fstrSOLID%elements(i)%aux) ) naux=shape(fstrSOLID%elements(i)%aux)
      call hecmw_restart_add_int(naux,size(naux))
      do j= 1, naux(2)
        call hecmw_restart_add_real(fstrSOLID%elements(i)%aux(:,j),naux(1))
      enddo
    enddo

    if(present(contactNode)) then
      nif(1) = contactNode
      call hecmw_restart_add_int(nif,size(nif))
      do i= 1, fstrSOLID%n_contacts
        do j= 1, size(fstrSOLID%contacts(i)%slave)
          nif(1) = fstrSOLID%contacts(i)%states(j)%surface
          nif(2) = fstrSOLID%contacts(i)%states(j)%state
          call hecmw_restart_add_int(nif,size(nif))
          call hecmw_restart_add_real(fstrSOLID%contacts(i)%states(j)%lpos,size(fstrSOLID%contacts(i)%states(j)%lpos))
          call hecmw_restart_add_real(fstrSOLID%contacts(i)%states(j)%direction,size(fstrSOLID%contacts(i)%states(j)%direction))
          call hecmw_restart_add_real(fstrSOLID%contacts(i)%states(j)%multiplier,size(fstrSOLID%contacts(i)%states(j)%multiplier))
          call hecmw_restart_add_real(fstrSOLID%contacts(i)%states(j)%tangentForce_trial, &
            size(fstrSOLID%contacts(i)%states(j)%tangentForce_trial))
          call hecmw_restart_add_real(fstrSOLID%contacts(i)%states(j)%tangentForce_final, &
            size(fstrSOLID%contacts(i)%states(j)%tangentForce_final))
        enddo
      enddo
    endif

    !--- Dynamic-specific data ---
    dyna_int(1) = fstrDYNAMIC%idx_eqa
    call hecmw_restart_add_int(dyna_int,1)
    dyna_data(1) = fstrDYNAMIC%strainEnergy
    call hecmw_restart_add_real(dyna_data,size(dyna_data))
    if( fstrDYNAMIC%idx_eqa /= 11 ) then
      call hecmw_restart_add_real(fstrDYNAMIC%DISP(:,1),size(fstrDYNAMIC%DISP(:,1)))
      call hecmw_restart_add_real(fstrDYNAMIC%VEL(:,1),size(fstrDYNAMIC%VEL(:,1)))
      call hecmw_restart_add_real(fstrDYNAMIC%ACC(:,1),size(fstrDYNAMIC%ACC(:,1)))
      if( fstrDYNAMIC%idx_eqa == 2 ) &
        call hecmw_restart_add_real(fstrDYNAMIC%HHT_FORCE,size(fstrDYNAMIC%HHT_FORCE))
    else
      call hecmw_restart_add_real(fstrDYNAMIC%DISP(:,1),size(fstrDYNAMIC%DISP(:,1)))
      call hecmw_restart_add_real(fstrDYNAMIC%DISP(:,3),size(fstrDYNAMIC%DISP(:,3)))
    endif
    do i= 1, hecMESH%n_elem
      if (hecmw_is_etype_link( fstrSOLID%elements(i)%etype )) cycle
      if (hecmw_is_etype_patch( fstrSOLID%elements(i)%etype )) cycle
      call hecmw_restart_add_real(fstrSOLID%elements(i)%equiForces,size(fstrSOLID%elements(i)%equiForces))
    enddo

    call fstr_write_restart_smoothing_state(hecMESH, fstrSOLID, fstrPARAM%restart_version)
    call fstr_write_restart_elemact(hecMESH, fstrSOLID, fstrPARAM%restart_version)
    call hecmw_restart_write()

  end subroutine fstr_write_restart_dyna_nl

end module m_fstr_restart
