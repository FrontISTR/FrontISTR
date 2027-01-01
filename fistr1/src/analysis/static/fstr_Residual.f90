!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> \brief  This module provides function to calculate residual of nodal force.

module m_fstr_Residual
  use hecmw
  use m_fstr_elemact
  implicit none

  public :: fstr_Update_NDForce
  public :: fstr_Update_NDForce_MPC
  public :: fstr_Update_NDForce_SPC
  public :: fstr_Update_REACTION_SPC
  public :: fstr_assemble_residual_contact
  public :: fstr_get_potential

contains

  !C---------------------------------------------------------------------*
  subroutine fstr_Update_NDForce(cstep,hecMESH,hecMAT,fstrSOLID)
    !C---------------------------------------------------------------------*
    !> In this subroutine, nodal force arising from prescribed displacement constraints
    !> are cleared and nodal force residual is calculated.
    !> Those constraints considered here includes:
    !!-#  nodal displacement
    !!-#  equation (or mpc)
    use m_fstr
    use mULoad
    use m_fstr_spring
    integer(kind=kint), intent(in)       :: cstep !< current step
    type(hecmwST_local_mesh), intent(in) :: hecMESH !< mesh information
    type(hecmwST_matrix), intent(inout)  :: hecMAT !< linear equation, its right side modified here
    type(fstr_solid), intent(inout)      :: fstrSOLID !< we need boundary conditions of curr step
    !    Local variables
    integer(kind=kint) :: ndof, idof
    real(kind=kreal)   :: factor

    factor = fstrSOLID%factor(2)

    !    Set residual load
    do idof=1, hecMESH%n_node*  hecMESH%n_dof
      hecMAT%B(idof)=fstrSOLID%GL(idof)-fstrSOLID%QFORCE(idof)
    end do
    ndof = hecMAT%NDOF

    call fstr_Update_NDForce_spring( cstep, hecMESH, fstrSOLID, hecMAT%B )

    !    Consider Uload
    call uResidual( cstep, factor, hecMAT%B )

    !    Consider EQUATION condition
    call fstr_Update_NDForce_MPC( hecMESH, hecMAT%B )

    !    Consider SPC condition
    call fstr_Update_NDForce_SPC( cstep, hecMESH, fstrSOLID, hecMAT%B )

    !
    call hecmw_update_R(hecMESH,hecMAT%B,hecMESH%n_node, ndof)
  end subroutine fstr_Update_NDForce

  subroutine fstr_Update_NDForce_MPC( hecMESH, B )
    use m_fstr
    type(hecmwST_local_mesh), intent(in) :: hecMESH !< mesh information
    real(kind=kreal), intent(inout)      :: B(:) !< right hand side
    !    Local variables
    integer(kind=kint) ndof, ig0, iS0, iE0, ik, in, idof
    real(kind=kreal) :: rhs, lambda

    ndof = hecMESH%n_dof
    OUTER: do ig0=1,hecMESH%mpc%n_mpc
      iS0= hecMESH%mpc%mpc_index(ig0-1)+1
      iE0= hecMESH%mpc%mpc_index(ig0)
      do ik= iS0, iE0
        if (hecMESH%mpc%mpc_dof(ik) > ndof) cycle OUTER
      enddo
      ! Suppose the lagrange multiplier= first dof of first node
      in = hecMESH%mpc%mpc_item(iS0)
      idof = hecMESH%mpc%mpc_dof(iS0)
      rhs = hecMESH%mpc%mpc_val(iS0)
      lambda = B(ndof*(in-1)+idof)/rhs
      ! update nodal residual
      do ik= iS0, iE0
        in = hecMESH%mpc%mpc_item(ik)
        idof = hecMESH%mpc%mpc_dof(ik)
        rhs = hecMESH%mpc%mpc_val(ik)
        B(ndof*(in-1)+idof) = B(ndof*(in-1)+idof) - rhs*lambda
      enddo
    enddo OUTER
  end subroutine fstr_Update_NDForce_MPC

  subroutine fstr_Update_NDForce_SPC( cstep, hecMESH, fstrSOLID, B )
    use m_fstr
    integer(kind=kint), intent(in)       :: cstep !< current step
    type(hecmwST_local_mesh), intent(in) :: hecMESH !< mesh information
    type(fstr_solid), intent(in)         :: fstrSOLID !< we need boundary conditions of curr step
    real(kind=kreal), intent(inout)      :: B(:) !< right hand side
    !    Local variables
    integer(kind=kint) ndof, ig0, ig, ityp, iS0, iE0, ik, in, idof1, idof2, idof
    integer(kind=kint) :: grpid, iframe
    real(kind=kreal) :: t(3)

    ndof = hecMESH%n_dof

    !    Clear RHS at constrained DOFs (SPC)
    do ig0= 1, fstrSOLID%BOUNDARY_ngrp_tot
      grpid = fstrSOLID%BOUNDARY_ngrp_GRPID(ig0)
      if( .not. fstr_isBoundaryActive( fstrSOLID, grpid, cstep ) ) cycle
      ig= fstrSOLID%BOUNDARY_ngrp_ID(ig0)
      ityp= fstrSOLID%BOUNDARY_ngrp_type(ig0)
      iS0= hecMESH%node_group%grp_index(ig-1) + 1
      iE0= hecMESH%node_group%grp_index(ig  )
      do ik= iS0, iE0
        in   = hecMESH%node_group%grp_item(ik)
        idof1 = ityp/10
        idof2 = ityp - idof1*10
        if( fstrSOLID%BOUNDARY_ngrp_rotID(ig0) > 0 ) then
          idof1 = 1
          idof2 = min(ndof,3)
        else if( fstrSOLID%TRANSFORM_ngrp_tot > 0 ) then
          if( fstrSOLID%node_frame(in) > 0 ) cycle
        end if
        do idof=idof1,min(idof2,ndof)
          B( ndof*(in-1) + idof ) = 0.d0
        enddo
      enddo
    enddo

    !    Clear RHS along the constrained local axes
    if( fstrSOLID%TRANSFORM_ngrp_tot == 0 ) return
    do ig0= 1, fstrSOLID%BOUNDARY_ngrp_tot
      grpid = fstrSOLID%BOUNDARY_ngrp_GRPID(ig0)
      if( .not. fstr_isBoundaryActive( fstrSOLID, grpid, cstep ) ) cycle
      if( fstrSOLID%BOUNDARY_ngrp_rotID(ig0) > 0 ) cycle
      ig= fstrSOLID%BOUNDARY_ngrp_ID(ig0)
      ityp= fstrSOLID%BOUNDARY_ngrp_type(ig0)
      idof1 = ityp/10
      idof2 = ityp - idof1*10
      do ik= hecMESH%node_group%grp_index(ig-1) + 1, hecMESH%node_group%grp_index(ig)
        in = hecMESH%node_group%grp_item(ik)
        iframe = fstrSOLID%node_frame(in)
        if( iframe == 0 ) cycle
        do idof=idof1,idof2
          t(:) = fstrSOLID%frame_rot(idof,:,iframe)
          B(ndof*(in-1)+1:ndof*in) = B(ndof*(in-1)+1:ndof*in) - t(:)*dot_product(t(:), B(ndof*(in-1)+1:ndof*in))
        enddo
      enddo
    enddo
  end subroutine fstr_Update_NDForce_SPC

  !> Set fstrSOLID%REACTION at constrained DOFs using current fstrSOLID%QFORCE.
  !> Constrained DOFs are enumerated from BOUNDARY_ngrp_*, and (when present)
  !> VELOCITY_ngrp_* / ACCELERATION_ngrp_* with non-initial type. This subroutine
  !> must be called after fstr_UpdateNewton so that REACTION reflects the
  !> converged internal nodal force of the current (sub)step. In static analysis
  !> (fstrDYNAMIC absent), the force an equation carries is added at its constrained terms.
  subroutine fstr_Update_REACTION_SPC( cstep, hecMESH, fstrSOLID, fstrDYNAMIC )
    use m_fstr
    integer(kind=kint), intent(in)       :: cstep !< current step
    type(hecmwST_local_mesh), intent(in) :: hecMESH !< mesh information
    type(fstr_solid), intent(in)         :: fstrSOLID !< constraints and QFORCE
    type(fstr_dynamic), intent(in), optional :: fstrDYNAMIC !< dynamic info (omit for static)
    !    Local variables
    integer(kind=kint) :: ndof, ig0, ig, ityp, iS0, iE0, ik, in, idof1, idof2, idof
    integer(kind=kint) :: grpid, iframe, k
    real(kind=kreal)   :: lambda, t(3), q(3)
    logical, allocatable :: held(:), held_local(:)

    ndof = hecMESH%n_dof
    fstrSOLID%REACTION = 0.d0
    allocate( held(size(fstrSOLID%REACTION)) )
    held = .false.

    ! displacement boundary
    do ig0= 1, fstrSOLID%BOUNDARY_ngrp_tot
      grpid = fstrSOLID%BOUNDARY_ngrp_GRPID(ig0)
      if( .not. fstr_isBoundaryActive( fstrSOLID, grpid, cstep ) ) cycle
      ig= fstrSOLID%BOUNDARY_ngrp_ID(ig0)
      ityp= fstrSOLID%BOUNDARY_ngrp_type(ig0)
      iS0= hecMESH%node_group%grp_index(ig-1) + 1
      iE0= hecMESH%node_group%grp_index(ig  )
      do ik= iS0, iE0
        in   = hecMESH%node_group%grp_item(ik)
        idof1 = ityp/10
        idof2 = ityp - idof1*10
        if( fstrSOLID%BOUNDARY_ngrp_rotID(ig0) > 0 ) then
          idof1 = 1
          idof2 = min(ndof,3)
        else if( fstrSOLID%TRANSFORM_ngrp_tot > 0 ) then
          if( fstrSOLID%node_frame(in) > 0 ) cycle
        end if
        do idof=idof1,min(idof2,ndof)
          held(ndof*(in-1)+idof) = .true.
          fstrSOLID%REACTION(ndof*(in-1)+idof) = fstrSOLID%QFORCE(ndof*(in-1)+idof)
          !count embed force as reaction force
          if( associated(fstrSOLID%EMBED_NFORCE) ) fstrSOLID%REACTION(ndof*(in-1)+idof) = &
                &  fstrSOLID%QFORCE(ndof*(in-1)+idof) - fstrSOLID%EMBED_NFORCE(ndof*(in-1)+idof)
        enddo
      enddo
    enddo

    ! displacement boundary along local axes: the component of the nodal force along each
    ! constrained local axis, in global components
    if( fstrSOLID%TRANSFORM_ngrp_tot > 0 ) then
      allocate( held_local(size(fstrSOLID%REACTION)) )
      held_local = .false.
      do ig0= 1, fstrSOLID%BOUNDARY_ngrp_tot
        grpid = fstrSOLID%BOUNDARY_ngrp_GRPID(ig0)
        if( .not. fstr_isBoundaryActive( fstrSOLID, grpid, cstep ) ) cycle
        if( fstrSOLID%BOUNDARY_ngrp_rotID(ig0) > 0 ) cycle
        ig= fstrSOLID%BOUNDARY_ngrp_ID(ig0)
        ityp= fstrSOLID%BOUNDARY_ngrp_type(ig0)
        idof1 = ityp/10
        idof2 = ityp - idof1*10
        do ik= hecMESH%node_group%grp_index(ig-1) + 1, hecMESH%node_group%grp_index(ig)
          in = hecMESH%node_group%grp_item(ik)
          iframe = fstrSOLID%node_frame(in)
          if( iframe == 0 ) cycle
          q(:) = fstrSOLID%QFORCE(ndof*(in-1)+1:ndof*in)
          if( associated(fstrSOLID%EMBED_NFORCE) ) q(:) = q(:) - fstrSOLID%EMBED_NFORCE(ndof*(in-1)+1:ndof*in)
          do idof=idof1,idof2
            held_local(ndof*(in-1)+idof) = .true.
            t(:) = fstrSOLID%frame_rot(idof,:,iframe)
            fstrSOLID%REACTION(ndof*(in-1)+1:ndof*in) = fstrSOLID%REACTION(ndof*(in-1)+1:ndof*in) &
              & + t(:)*( dot_product(t(:), q(:)) - dot_product(t(:), fstrSOLID%REACTION(ndof*(in-1)+1:ndof*in)) )
          enddo
        enddo
      enddo
    endif

    ! velocity boundary (dynamic only; following type constrains the DOF)
    if( fstrSOLID%VELOCITY_type /= kbcInitial ) then
      do ig0= 1, fstrSOLID%VELOCITY_ngrp_tot
        grpid = fstrSOLID%VELOCITY_ngrp_GRPID(ig0)
        if( .not. fstr_isBoundaryActive( fstrSOLID, grpid, cstep ) ) cycle
        ig= fstrSOLID%VELOCITY_ngrp_ID(ig0)
        ityp= fstrSOLID%VELOCITY_ngrp_type(ig0)
        iS0= hecMESH%node_group%grp_index(ig-1) + 1
        iE0= hecMESH%node_group%grp_index(ig  )
        idof1 = ityp/10
        idof2 = ityp - idof1*10
        if( fstrSOLID%VELOCITY_ngrp_rotID(ig0) > 0 ) then
          idof1 = 1
          idof2 = min(ndof,3)
        end if
        do ik= iS0, iE0
          in   = hecMESH%node_group%grp_item(ik)
          do idof=idof1,min(idof2,ndof)
            held(ndof*(in-1)+idof) = .true.
            fstrSOLID%REACTION(ndof*(in-1)+idof) = fstrSOLID%QFORCE(ndof*(in-1)+idof)
            if( associated(fstrSOLID%EMBED_NFORCE) ) fstrSOLID%REACTION(ndof*(in-1)+idof) = &
                  &  fstrSOLID%QFORCE(ndof*(in-1)+idof) - fstrSOLID%EMBED_NFORCE(ndof*(in-1)+idof)
          enddo
        enddo
      enddo
    endif

    ! acceleration boundary (dynamic only; following type constrains the DOF)
    if( fstrSOLID%ACCELERATION_type /= kbcInitial ) then
      do ig0= 1, fstrSOLID%ACCELERATION_ngrp_tot
        grpid = fstrSOLID%ACCELERATION_ngrp_GRPID(ig0)
        if( .not. fstr_isBoundaryActive( fstrSOLID, grpid, cstep ) ) cycle
        ig= fstrSOLID%ACCELERATION_ngrp_ID(ig0)
        ityp= fstrSOLID%ACCELERATION_ngrp_type(ig0)
        iS0= hecMESH%node_group%grp_index(ig-1) + 1
        iE0= hecMESH%node_group%grp_index(ig  )
        idof1 = ityp/10
        idof2 = ityp - idof1*10
        do ik= iS0, iE0
          in   = hecMESH%node_group%grp_item(ik)
          do idof=idof1,min(idof2,ndof)
            held(ndof*(in-1)+idof) = .true.
            fstrSOLID%REACTION(ndof*(in-1)+idof) = fstrSOLID%QFORCE(ndof*(in-1)+idof)
            if( associated(fstrSOLID%EMBED_NFORCE) ) fstrSOLID%REACTION(ndof*(in-1)+idof) = &
                  &  fstrSOLID%QFORCE(ndof*(in-1)+idof) - fstrSOLID%EMBED_NFORCE(ndof*(in-1)+idof)
          enddo
        enddo
      enddo
    endif

    ! A constrained DOF in an equation (MPC) also takes the force the equation carries: with its
    ! multiplier lambda = (GL - QFORCE)/a at the eliminated first term (as in
    ! fstr_Update_NDForce_MPC), a constrained term k carries a_k*lambda. Without it, a support
    ! reached through an equation (a remote point held in place) reports no reaction.
    ! Dynamic analyses do not assemble the load into GL, so this is limited to static analysis.
    if( .not. present(fstrDYNAMIC) ) then
      OUTER: do ig0= 1, hecMESH%mpc%n_mpc
        iS0= hecMESH%mpc%mpc_index(ig0-1) + 1
        iE0= hecMESH%mpc%mpc_index(ig0)
        do ik= iS0, iE0
          if( hecMESH%mpc%mpc_dof(ik) > ndof ) cycle OUTER
        enddo
        in   = hecMESH%mpc%mpc_item(iS0)
        idof = hecMESH%mpc%mpc_dof(iS0)
        lambda = ( fstrSOLID%GL(ndof*(in-1)+idof) - fstrSOLID%QFORCE(ndof*(in-1)+idof) ) / hecMESH%mpc%mpc_val(iS0)
        do ik= iS0+1, iE0
          in   = hecMESH%mpc%mpc_item(ik)
          idof = hecMESH%mpc%mpc_dof(ik)
          if( held(ndof*(in-1)+idof) ) fstrSOLID%REACTION(ndof*(in-1)+idof) = &
            &  fstrSOLID%REACTION(ndof*(in-1)+idof) + hecMESH%mpc%mpc_val(ik)*lambda
          if( .not. allocated(held_local) ) cycle
          iframe = fstrSOLID%node_frame(in)
          if( iframe == 0 ) cycle
          do k = 1, ndof
            if( .not. held_local(ndof*(in-1)+k) ) cycle
            t(:) = fstrSOLID%frame_rot(k,:,iframe)
            fstrSOLID%REACTION(ndof*(in-1)+1:ndof*in) = fstrSOLID%REACTION(ndof*(in-1)+1:ndof*in) &
              & + t(:)*t(idof)*hecMESH%mpc%mpc_val(ik)*lambda
          enddo
        enddo
      enddo OUTER
    endif
    deallocate( held )
    if( allocated(held_local) ) deallocate( held_local )
    call hecmw_update_R(hecMESH, fstrSOLID%REACTION, hecMESH%n_node, ndof)
  end subroutine fstr_Update_REACTION_SPC


  !> \brief This subroutine calculate residual vector
  subroutine fstr_calc_residual_vector(hecMESH, hecMAT, fstrSOLID, ctime, tincr, iter, cstep, dtime, fstrPARAM)
    use m_fstr_Update
    use m_fstr_ass_load
    implicit none
    integer, intent(in)                   :: cstep     !< current loading step
    type (hecmwST_local_mesh)             :: hecMESH   !< hecmw mesh
    type (hecmwST_matrix)                 :: hecMAT    !< hecmw matrix
    type (fstr_solid)                     :: fstrSOLID !< fstr_solid
    real(kind=kreal), intent(in)          :: ctime     !< current time
    real(kind=kreal), intent(in)          :: dtime     !< time increment
    type (fstr_param)                     :: fstrPARAM !< type fstr_param
    real(kind=kreal), intent(in) :: tincr
    integer(kind=kint) :: iter

    ! ----- update the strain, stress, and internal force
    call fstr_UpdateNewton(hecMESH, hecMAT, fstrSOLID, fstrPARAM, ctime, tincr, iter)

    ! ----- Set residual
    if( fstrSOLID%DLOAD_follow /= 0 .or. fstrSOLID%CLOAD_ngrp_rot /= 0 ) &
      & call fstr_ass_load(cstep, ctime+dtime, hecMESH, hecMAT, fstrSOLID, fstrPARAM )


    if( fstrSOLID%elemact%ELEMACT_egrp_tot > 0 ) then
      call fstr_update_elemact_solid_by_value( hecMESH, fstrSOLID, cstep, ctime+dtime )
    endif
    
    call fstr_Update_NDForce(cstep, hecMESH, hecMAT, fstrSOLID)

  end subroutine fstr_calc_residual_vector

  !> \brief This subroutine calculate residual vector
  subroutine fstr_calc_residual_vector_with_X(hecMESH, hecMAT, fstrSOLID, ctime, tincr, iter, cstep, dtime, fstrPARAM)
    use m_fstr_Update, only: fstr_UpdateNewton
    use m_fstr_NodalKinematics, only: fstr_apply_solution_increment
    implicit none
    integer, intent(in)                   :: cstep     !< current loading step
    type (hecmwST_local_mesh)             :: hecMESH   !< hecmw mesh
    type (hecmwST_matrix)                 :: hecMAT    !< hecmw matrix
    type (fstr_solid)                     :: fstrSOLID !< fstr_solid
    real(kind=kreal), intent(in)          :: ctime     !< current time
    real(kind=kreal), intent(in)          :: dtime     !< time increment
    type (fstr_param)                     :: fstrPARAM !< type fstr_param
    real(kind=kreal), intent(in) :: tincr
    integer(kind=kint) :: iter

    integer :: i
    real(kind=kreal) :: dunode_bak(hecMAT%ndof*hecMESH%n_node)
    real(kind=kreal), allocatable :: shell_dtriad_bak(:), shell_ddrill_bak(:)

    do i=1, hecMAT%ndof*hecMESH%n_node
      dunode_bak(i) = fstrSOLID%dunode(i)
    enddo
    if( associated(fstrSOLID%shell_dtriad) ) then
      allocate(shell_dtriad_bak(size(fstrSOLID%shell_dtriad)))
      shell_dtriad_bak(:) = fstrSOLID%shell_dtriad(:)
    endif
    if( associated(fstrSOLID%shell_ddrill) ) then
      allocate(shell_ddrill_bak(size(fstrSOLID%shell_ddrill)))
      shell_ddrill_bak(:) = fstrSOLID%shell_ddrill(:)
    endif
    call fstr_apply_solution_increment( hecMESH, fstrSOLID, hecMAT%ndof, hecMAT%X )
    call fstr_calc_residual_vector(hecMESH, hecMAT, fstrSOLID, ctime, tincr, iter, cstep, dtime, fstrPARAM)
    do i=1, hecMAT%ndof*hecMESH%n_node
      fstrSOLID%dunode(i) = dunode_bak(i)
    enddo
    if( allocated(shell_dtriad_bak) ) then
      fstrSOLID%shell_dtriad(:) = shell_dtriad_bak(:)
      deallocate(shell_dtriad_bak)
    endif
    if( allocated(shell_ddrill_bak) ) then
      fstrSOLID%shell_ddrill(:) = shell_ddrill_bak(:)
      deallocate(shell_ddrill_bak)
    endif
  end subroutine fstr_calc_residual_vector_with_X

  !> Calculate magnitude of a real vector
  real(kind=kreal) function fstr_get_energy( force, displacement, hecMESH )
    use m_fstr
    real(kind=kreal), intent(in)         :: force(:), displacement(:)
    type(hecmwST_local_mesh), intent(in) :: hecMESH !< mesh information
    integer :: ndof
    ndof = hecMESH%n_dof
    call hecmw_innerProduct_R(hecMESH, ndof, force, displacement, fstr_get_energy)
  end function

  !> \brief Assemble contact residual vector (hecMAT%B + Lagrange) into a single vector.
  !>
  !> The rows of external nodes of hecMAT%B hold the contact contribution of this subdomain,
  !> so they have to be summed onto the owner subdomain.
  subroutine fstr_assemble_residual_contact(hecMAT, hecMESH, resid_vec, nresid)
    use m_fstr
    implicit none
    type(hecmwST_matrix), intent(in)          :: hecMAT
    type(hecmwST_local_mesh), intent(in)      :: hecMESH
    real(kind=kreal), intent(out)             :: resid_vec(:)
    integer(kind=kint), intent(out)           :: nresid

    integer(kind=kint) :: i, ndof, nndof, npndof, num_lagrange

    ndof = hecMAT%ndof
    nndof = hecMAT%N * ndof
    npndof = hecMAT%NP * ndof
    num_lagrange = hecMAT%lagmat%num_lagrange
    nresid = nndof + num_lagrange

    ! Copy hecMAT%B and assemble across MPI
    do i = 1, npndof
      resid_vec(i) = hecMAT%B(i)
    enddo
    call hecmw_assemble_R(hecMESH, resid_vec, hecMAT%NP, hecMAT%NDOF)

    ! Copy Lagrange multiplier residual
    do i = 1, num_lagrange
      resid_vec(nndof + i) = hecMAT%lagmat%B_lagrange(i)
    enddo

  end subroutine fstr_assemble_residual_contact

  !C---------------------------------------------------------------------*
  function fstr_get_potential(cstep,hecMESH,hecMAT,fstrSOLID,ptype) result(potential)
    use m_fstr
    use mULoad
    use m_fstr_spring
    integer(kind=kint), intent(in)       :: cstep !< current step
    type(hecmwST_local_mesh), intent(in) :: hecMESH !< mesh information
    type(hecmwST_matrix), intent(inout)  :: hecMAT !< linear equation, its right side modified here
    type(fstr_solid), intent(inout)      :: fstrSOLID !< we need boundary conditions of curr step
    integer(kind=kint), intent(in)       :: ptype
    real(kind=kreal)   ::  potential
    !    Local variables
    integer(kind=kint) :: ndof, i, icel, icel0, ig
    real(kind=kreal), allocatable :: totload(:)
    real(kind=kreal) :: factor
    real(kind=kreal) :: external_work, internal_work

    ndof = hecMAT%NDOF
    factor = fstrSOLID%factor(2)
    potential = 0.d0

    allocate(totload(ndof*hecMESH%n_node))

    ! Set external load
    do i=1,ndof*hecMESH%n_node
      totload(i) = 0.5d0*(fstrSOLID%GL(i)+fstrSOLID%GL0(i))
    end do
    !    Consider Spring
    call fstr_Update_NDForce_spring( cstep, hecMESH, fstrSOLID, totload )
    !    Consider Uload
    call uResidual( cstep, factor, totload )
    !    Consider EQUATION condition
    call fstr_Update_NDForce_MPC( hecMESH, totload )

    if( ptype == 1 ) then !< assemble strain potential
      ! calc internal work
      internal_work = 0.d0
      do icel0=1,hecMESH%ne_internal
        icel=hecMESH%elem_internal_list(icel0)
        do ig=1,size(fstrSOLID%elements(icel)%gausses)
          internal_work = internal_work + fstrSOLID%elements(icel)%gausses(ig)%strain_energy
        enddo
      enddo
      call hecmw_allreduce_R1(hecMESH, internal_work, hecmw_sum)
      ! calc external work
      call hecmw_innerProduct_R(hecMESH,ndof,totload,fstrSOLID%dunode,external_work)      
      potential = internal_work - external_work
    else if( ptype == 2 ) then ! multiply internal force with displacement
      ! calc internal work
      call hecmw_innerProduct_R(hecMESH,ndof,0.5d0*(fstrSOLID%QFORCE+fstrSOLID%QFORCE_bak),fstrSOLID%dunode,internal_work)
      ! calc external work
      call hecmw_innerProduct_R(hecMESH,ndof,totload,fstrSOLID%dunode,external_work)
      potential = internal_work - external_work
    else if( ptype == 3 ) then ! norm of residual
      ! Consider internal force
      totload(:) = fstrSOLID%QFORCE(:) - totload(:)
      !    Consider SPC condition
      call fstr_Update_NDForce_SPC( cstep, hecMESH, fstrSOLID, totload )
      ! calc norm of residual
      call hecmw_innerProduct_R(hecMESH,ndof,totload,totload,potential)
      potential = dsqrt(potential)
    else
      stop "ptype error in fstr_get_potential"
    endif
    !write(IMSG,*) "internal_work,external_work",internal_work,external_work
  end function fstr_get_potential

  function fstr_get_potential_with_X(cstep,hecMESH,hecMAT,fstrSOLID,ptype) result(potential)
    use m_fstr
    use mULoad
    use m_fstr_spring
    use m_fstr_NodalKinematics, only: fstr_apply_solution_increment
    implicit none
    integer(kind=kint), intent(in)       :: cstep !< current step
    type(hecmwST_local_mesh), intent(in) :: hecMESH !< mesh information
    type(hecmwST_matrix), intent(inout)  :: hecMAT !< linear equation, its right side modified here
    type(fstr_solid), intent(inout)      :: fstrSOLID !< we need boundary conditions of curr step
    integer(kind=kint), intent(in)       :: ptype
    real(kind=kreal)   ::  potential

    integer :: i
    real(kind=kreal) :: dunode_bak(hecMAT%ndof*hecMESH%n_node)
    real(kind=kreal), allocatable :: shell_dtriad_bak(:), shell_ddrill_bak(:)

    do i=1, hecMAT%ndof*hecMESH%n_node
      dunode_bak(i) = fstrSOLID%dunode(i)
    enddo
    if( associated(fstrSOLID%shell_dtriad) ) then
      allocate(shell_dtriad_bak(size(fstrSOLID%shell_dtriad)))
      shell_dtriad_bak(:) = fstrSOLID%shell_dtriad(:)
    endif
    if( associated(fstrSOLID%shell_ddrill) ) then
      allocate(shell_ddrill_bak(size(fstrSOLID%shell_ddrill)))
      shell_ddrill_bak(:) = fstrSOLID%shell_ddrill(:)
    endif
    call fstr_apply_solution_increment( hecMESH, fstrSOLID, hecMAT%ndof, hecMAT%X )
    potential = fstr_get_potential(cstep,hecMESH,hecMAT,fstrSOLID,ptype)
    do i=1, hecMAT%ndof*hecMESH%n_node
      fstrSOLID%dunode(i) = dunode_bak(i)
    enddo
    if( allocated(shell_dtriad_bak) ) then
      fstrSOLID%shell_dtriad(:) = shell_dtriad_bak(:)
      deallocate(shell_dtriad_bak)
    endif
    if( allocated(shell_ddrill_bak) ) then
      fstrSOLID%shell_ddrill(:) = shell_ddrill_bak(:)
      deallocate(shell_ddrill_bak)
    endif
  end function fstr_get_potential_with_X

end module m_fstr_Residual
