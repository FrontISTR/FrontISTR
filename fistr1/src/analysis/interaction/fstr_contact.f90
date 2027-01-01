!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> \brief Top-level contact analysis module (System level)
!>
!> Contact Analysis Module Hierarchy:
!> ===================================
!>
!> Level 1: Element Level (1 slave-master pair)
!>   m_fstr_contact_element:
!>     - Computes stiffness matrix and force vector for a single contact pair
!>     - Mathematical calculations: Tm/Tt matrices, friction state, etc.
!>
!> Level 2: Contact Object Level (all pairs in one tContact)
!>   m_fstr_contact_assembly:
!>     - Processes all slave-master pairs in one tContact object
!>     - Updates contact state (multipliers, tangent forces)
!>     - Assembles element matrices into global system
!>
!>   m_fstr_contact_search:
!>     - Detects contact state for all pairs in one tContact object
!>     - Functions: scan_contact_state, needs_contact_assembly, release_contact_state, track_contact_position,
!>                  rebuild_contact_state
!>
!> Level 3: System Level (all contact objects)
!>   mContact (this module):
!>     - Manages all contact objects in fstrSOLID%contacts(:)
!>     - Core processing and state management
!>
!> Supporting modules:
!>   m_fstr_contact_mpc:    MPC (Multi-Point Constraint) processing
!>   m_fstr_contact_output: Output vector initialization and processing
module mContact

  use mContactDef
  use hecmw
  use m_fstr
  use m_fstr_contact_assembly
  use m_fstr_contact_element
  use m_fstr_contact_geom
  use m_fstr_contact_search
  use m_fstr_contact_mpc
  use m_fstr_contact_output
  implicit none

  logical, private :: active

  ! Re-export functions from sub-modules
  public :: initialize_contact_output_vectors
  public :: initialize_embed_vectors
  public :: setup_contact_elesurf_for_area
  public :: calc_contact_area
  public :: calc_contact_traction
  public :: fstr_setup_parancon_contactvalue
  public :: update_contact_state_vectors
  public :: update_midside_contact_state
  public :: fstr_update_contact_state_vectors
  public :: fstr_gather_contact_state
  public :: fstr_calc_contact_output_force_exp

contains

  subroutine fstr_AddContactStiffness(cstep,ctAlgo, iter,hecMESH,hecMAT,fstrSOLID)

    integer(kind=kint)                   :: cstep !< current loading step
    integer(kind=kint)                   :: ctAlgo !< contact algorithm type
    integer(kind=kint)                   :: iter
    type(hecmwST_local_mesh)             :: hecMESH !< type hecmwST_local_mesh
    type(hecmwST_matrix)                 :: hecMAT !< type hecmwST_matrix
    type(fstr_solid)                     :: fstrSOLID !< type fstr_solid
    integer(kind=kint)                   :: i, grpid

    if( associated(hecMAT%lagmat%AL_lagrange) ) hecMAT%lagmat%AL_lagrange = 0.0d0
    if( associated(hecMAT%lagmat%AU_lagrange) ) hecMAT%lagmat%AU_lagrange = 0.0d0

    do i = 1, fstrSOLID%n_contacts

      grpid = fstrSOLID%contacts(i)%group
      if( .not. fstr_isContactActive( fstrSOLID, grpid, cstep ) ) cycle

      if( fstrSOLID%contacts(i)%method == CONTACTS2S ) then
        call calcu_contact_stiffness_SurfSurf( ctAlgo, fstrSOLID%contacts(i), hecMESH%node(:), fstrSOLID%unode(:), &
          fstrSOLID%dunode(:), hecMAT )
      else
        call calcu_contact_stiffness_NodeSurf( ctAlgo, fstrSOLID%contacts(i), hecMESH%node(:), fstrSOLID%unode(:), &
          fstrSOLID%dunode(:), iter, hecMAT)
      endif
    enddo

    do i = 1, fstrSOLID%n_embeds

      grpid = fstrSOLID%embeds(i)%group
      if( .not. fstr_isEmbedActive( fstrSOLID, grpid, cstep ) ) cycle

      call calcu_contact_stiffness_NodeSurf( ctAlgo, fstrSOLID%embeds(i), hecMESH%node(:), fstrSOLID%unode(:), &
        fstrSOLID%dunode(:), iter, hecMAT)

    enddo

  end subroutine fstr_AddContactStiffness

  !> \brief Compute contact forces for residual vector (hecMAT%B, hecMAT%lagmat%B_lagrange).
  subroutine fstr_Update_NDForce_contact(cstep,ctAlgo,hecMESH,hecMAT,fstrSOLID)
    integer(kind=kint), intent(in)       :: cstep
    integer(kind=kint), intent(in)       :: ctAlgo
    type(hecmwST_local_mesh)             :: hecMESH
    type(fstr_solid)                     :: fstrSOLID
    type(hecmwST_matrix)                 :: hecMAT

    call fstr_contact_ndforce_core(kctForResidual,cstep,ctAlgo,hecMESH,hecMAT,fstrSOLID)

  end subroutine fstr_Update_NDForce_contact

  !> \brief Compute contact forces for output (CONT_NFORCE/CONT_FRIC).
  subroutine fstr_calc_contact_output_force(cstep,ctAlgo,hecMESH,hecMAT,fstrSOLID)
    integer(kind=kint), intent(in)       :: cstep
    integer(kind=kint), intent(in)       :: ctAlgo
    type(hecmwST_local_mesh)             :: hecMESH
    type(fstr_solid)                     :: fstrSOLID
    type(hecmwST_matrix)                 :: hecMAT

    call fstr_contact_ndforce_core(kctForOutput,cstep,ctAlgo,hecMESH,hecMAT,fstrSOLID)

  end subroutine fstr_calc_contact_output_force

  !> \brief Explicit-dynamic counterpart of fstr_calc_contact_output_force.
  !!
  !! The explicit (central-difference) solver enforces contact through the
  !! forward-increment Lagrange corrector, which stores the contact normal force
  !! in states(:)%multiplier(1) but builds no Lagrange matrix. Hence
  !! fstr_calc_contact_output_force (which reads hecMAT%lagmat%Lagrange) cannot be used,
  !! and CONT_NFORCE was left at zero for result/visualization output. This routine
  !! fills CONT_NFORCE from the stored multipliers, reusing the same element force
  !! routine as the implicit path. It needs no hecMAT.
  subroutine fstr_calc_contact_output_force_exp( hecMESH, fstrSOLID )
    type(hecmwST_local_mesh), intent(in) :: hecMESH
    type(fstr_solid), intent(inout)      :: fstrSOLID

    integer(kind=kint) :: i

    if( .not. associated(fstrSOLID%CONT_NFORCE) ) return
    fstrSOLID%CONT_NFORCE(:) = 0.d0
    if( associated(fstrSOLID%CONT_FRIC) ) fstrSOLID%CONT_FRIC(:) = 0.d0

    do i = 1, fstrSOLID%n_contacts
      call calcu_contact_ndforce_exp( fstrSOLID%contacts(i), hecMESH%node(:), &
        fstrSOLID%unode(:), fstrSOLID%dunode(:), fstrSOLID%CONT_NFORCE, fstrSOLID%CONT_FRIC )
    enddo

  end subroutine fstr_calc_contact_output_force_exp

  !> \brief Core routine: compute contact nodal forces for all contact/embed pairs.
  !! purpose == kctForResidual: assemble into hecMAT%B
  !! purpose == kctForOutput:   store into CONT_NFORCE/CONT_FRIC (zero-cleared first)
  subroutine fstr_contact_ndforce_core(purpose,cstep,ctAlgo,hecMESH,hecMAT,fstrSOLID)
    integer(kind=kint), intent(in)       :: purpose
    integer(kind=kint), intent(in)       :: cstep
    integer(kind=kint), intent(in)       :: ctAlgo
    type(hecmwST_local_mesh)             :: hecMESH
    type(fstr_solid)                     :: fstrSOLID
    type(hecmwST_matrix)                 :: hecMAT
    integer(kind=kint) :: i, grpid

    ! Zero-clear output arrays only when computing for output
    if( purpose == kctForOutput ) then
      if( associated(fstrSOLID%CONT_NFORCE) ) fstrSOLID%CONT_NFORCE(:) = 0.d0
      if( associated(fstrSOLID%CONT_FRIC) )   fstrSOLID%CONT_FRIC(:) = 0.d0
      if( associated(fstrSOLID%EMBED_NFORCE) ) fstrSOLID%EMBED_NFORCE(:) = 0.d0
    endif

    do i = 1, fstrSOLID%n_contacts
      grpid = fstrSOLID%contacts(i)%group
      if( .not. fstr_isContactActive( fstrSOLID, grpid, cstep ) ) cycle
      if( fstrSOLID%contacts(i)%method == CONTACTS2S ) then
        call calcu_contact_ndforce_SurfSurf( purpose, ctAlgo, fstrSOLID%contacts(i), hecMESH%node(:), fstrSOLID%unode(:), &
          fstrSOLID%dunode(:), hecMAT, fstrSOLID%CONT_NFORCE, fstrSOLID%CONT_FRIC )
      else
        call calcu_contact_ndforce_NodeSurf( purpose, ctAlgo, fstrSOLID%contacts(i), hecMESH%node(:), fstrSOLID%unode(:), &
          fstrSOLID%dunode(:), hecMAT, &
          fstrSOLID%CONT_NFORCE, fstrSOLID%CONT_FRIC )
      endif
    enddo

    do i = 1, fstrSOLID%n_embeds
      grpid = fstrSOLID%embeds(i)%group
      if( .not. fstr_isEmbedActive( fstrSOLID, grpid, cstep ) ) cycle
      call calcu_contact_ndforce_NodeSurf( purpose, ctAlgo, fstrSOLID%embeds(i), hecMESH%node(:), fstrSOLID%unode(:), &
        fstrSOLID%dunode(:), hecMAT, &
        fstrSOLID%EMBED_NFORCE, fstrSOLID%EMBED_NFORCE )
    enddo

  end subroutine fstr_contact_ndforce_core

  !> Calculate reference stiffness for all contact pairs (System Level)
  subroutine fstr_calc_contact_refStiff(cstep, hecMESH, hecMAT, fstrSOLID)
    use hecmw_matrix_misc
    integer(kind=kint), intent(in)       :: cstep
    type(hecmwST_local_mesh)             :: hecMESH
    type(hecmwST_matrix)                 :: hecMAT
    type(fstr_solid)                     :: fstrSOLID
    
    integer(kind=kint) :: i, grpid, ndof
    real(kind=kreal), pointer :: diag(:)
    
    ndof = hecMAT%NDOF
    
    ! Extract diagonal components once (efficient, called only once)
    diag => hecmw_mat_diag(hecMAT)
    
    ! Loop over contact pairs
    do i = 1, fstrSOLID%n_contacts
      grpid = fstrSOLID%contacts(i)%group
      if(.not. fstr_isContactActive(fstrSOLID, grpid, cstep)) cycle
      
      call calc_contact_pair_refStiff(fstrSOLID%contacts(i), diag, ndof, hecMESH)
    enddo
    
    ! Same for embeds
    do i = 1, fstrSOLID%n_embeds
      grpid = fstrSOLID%embeds(i)%group
      if(.not. fstr_isEmbedActive(fstrSOLID, grpid, cstep)) cycle
      
      call calc_contact_pair_refStiff(fstrSOLID%embeds(i), diag, ndof, hecMESH)
    enddo
    
    deallocate(diag)
  end subroutine fstr_calc_contact_refStiff

  !> Scanning contact state
  subroutine fstr_scan_contact_state( cstep, sub_step, cont_step, ctAlgo, hecMESH, fstrSOLID, infoCTChange )
    integer(kind=kint), intent(in)         :: cstep      !< current step number
    integer(kind=kint), intent(in)         :: sub_step   !< current sub-step number
    integer(kind=kint), intent(in)         :: cont_step  !< current contact step number
    integer(kind=kint), intent(in)         :: ctAlgo     !< contact analysis algorithm
    type( hecmwST_local_mesh ), intent(in) :: hecMESH     !< type mesh
    type(fstr_solid), intent(inout)        :: fstrSOLID   !< type fstr_solid
    type(fstr_info_contactChange), intent(inout):: infoCTChange   !<
    character(len=9)                       :: flag_ctAlgo !< contact analysis algorithm flag
    integer(kind=kint) :: i, j, k, grpid, ndof
    integer(kind=kint) :: s_chg(3,3), s_emov, s_ebey, s_islid, s_act
    integer(kind=kint), allocatable :: in_contact(:)
    logical :: iactive, is_init

    if( associated( fstrSOLID%CONT_RELVEL ) ) fstrSOLID%CONT_RELVEL(:) = 0.d0
    if( associated( fstrSOLID%CONT_STATE ) ) fstrSOLID%CONT_STATE(:) = 0.d0

    if( ctAlgo == kcaSLAGRANGE ) then
      flag_ctAlgo = 'SLagrange'
    elseif( ctAlgo == kcaALAGRANGE ) then
      flag_ctAlgo = 'ALagrange'
    endif

    ! P.A. We redefine fstrSOLID%ddunode as current coordinate of every nodes
    !  fstrSOLID%ddunode(:) = fstrSOLID%unode(:) + fstrSOLID%dunode(:)
    ndof = hecMESH%n_dof
    do i = 1, hecMESH%n_node
      do j = 1, min(ndof,3)
        k = ndof*(i-1)+j
        fstrSOLID%ddunode(k) = hecMESH%node(3*(i-1)+j) + fstrSOLID%unode(k) + fstrSOLID%dunode(k)
      enddo
    enddo
    active = .false.

    infoCTChange%n_statechange = 0
    infoCTChange%contact2neighbor = 0
    infoCTChange%contact2beyond = 0
    infoCTChange%contact2diffLpos = 0
    infoCTChange%free2contact_new = 0
    infoCTChange%contactNode_current = 0

    is_init = ( cstep == 1 .and. sub_step == 1 .and. cont_step == 0 )

    do i=1,fstrSOLID%n_contacts
      grpid = fstrSOLID%contacts(i)%group
      if( .not. fstr_isContactActive( fstrSOLID, grpid, cstep ) ) then
        call clear_contact_state(fstrSOLID%contacts(i));  cycle
      endif
      if( fstrSOLID%contacts(i)%method == CONTACTS2S ) then
        call scan_contact_state_ss( fstrSOLID%contacts(i), fstrSOLID%ddunode(:), infoCTChange, is_init, iactive )
      else
        call scan_contact_state( fstrSOLID%contacts(i), &
        & fstrSOLID%ddunode(:), fstrSOLID%dunode(:), infoCTChange, &
        & hecMESH%global_node_ID(:), hecMESH%global_elem_ID(:), &
        & is_init, iactive, hecMESH=hecMESH, &
        & flag_ctAlgo=flag_ctAlgo, ndforce=fstrSOLID%QFORCE(:) )
      endif
      if( .not. active ) active = iactive
    enddo

    do i=1,fstrSOLID%n_embeds
      grpid = fstrSOLID%embeds(i)%group
      if( .not. fstr_isEmbedActive( fstrSOLID, grpid, cstep ) ) then
        call clear_contact_state(fstrSOLID%embeds(i));  cycle
      endif
      call scan_embed_state( fstrSOLID%embeds(i), fstrSOLID%ddunode(:), &
      & infoCTChange, hecMESH%global_node_ID(:), hecMESH%global_elem_ID(:), is_init, iactive )
      if( .not. active ) active = iactive
    enddo
    ! kept in infoCTChange as well, so that a cutback restores it together with the contact state
    infoCTChange%active = active

    if( is_init .and. ctAlgo == kcaSLAGRANGE .and. fstrSOLID%n_contacts > 0 ) &
    &  call remove_duplication_tiedcontact( cstep, hecMESH, fstrSOLID, infoCTChange )

    infoCTChange%contactNode_current = infoCTChange%contactNode_previous &
      + sum(infoCTChange%n_statechange(:,kcatCONT)) - sum(infoCTChange%n_statechange(kcatCONT,:))
    infoCTChange%contactNode_previous = infoCTChange%contactNode_current

    ! Output summary of contact state changes (always on; per-node detail requires CONTACT_LOG_LEVEL>=1)
    ! allreduce must be called by all ranks regardless of local counts
    s_chg   = infoCTChange%n_statechange
    s_chg(kcatFREE,kcatCONT) = s_chg(kcatFREE,kcatCONT) + infoCTChange%free2contact_new
    s_emov  = infoCTChange%contact2neighbor
    s_ebey  = infoCTChange%contact2beyond
    s_islid = infoCTChange%contact2diffLpos
    s_act   = infoCTChange%contactNode_current
    ! SURF-SURF pairs add the slave nodes of their segments in contact, as update_contact_state_vectors marks them.
    ! A slave segment is kept by one rank only, so the marks are summed onto the owner of each node and counted there.
    allocate( in_contact(hecMESH%n_node) )
    in_contact(:) = 0
    do i = 1, fstrSOLID%n_contacts
      if( fstrSOLID%contacts(i)%method /= CONTACTS2S ) cycle
      do j = 1, size(fstrSOLID%contacts(i)%slave_surf)
        if( fstrSOLID%contacts(i)%slave_surf(j)%state <= 0 ) cycle
        do k = 1, size(fstrSOLID%contacts(i)%slave_surf(j)%nodes)
          in_contact(fstrSOLID%contacts(i)%slave_surf(j)%nodes(k)) = 1
        enddo
      enddo
    enddo
    call hecmw_assemble_I(hecMESH, in_contact, hecMESH%n_node, 1)
    do i = 1, hecMESH%nn_internal
      if( in_contact(i) /= 0 ) s_act = s_act + 1
    enddo
    deallocate( in_contact )
    call hecmw_allreduce_I(hecMESH, s_chg, 9, HECMW_SUM)
    call hecmw_allreduce_I1(hecMESH, s_emov,  HECMW_SUM)
    call hecmw_allreduce_I1(hecMESH, s_ebey,  HECMW_SUM)
    call hecmw_allreduce_I1(hecMESH, s_islid, HECMW_SUM)
    call hecmw_allreduce_I1(hecMESH, s_act,   HECMW_SUM)
    if (hecmw_comm_get_rank() == 0) then
      write(*,'(A,i7,A,i7,A,i7,A,i7,A,i7,A,i7)') ' Contact change: Free2Cont=', s_chg(kcatFREE,kcatCONT), &
        ' Cont2Free=', s_chg(kcatCONT,kcatFREE), &
        ' InnerSlid=', s_islid, ' MoveNeibr=', s_emov, ' MoveBynd=', s_ebey, ' ActiveNodes=', s_act
      if( sum(s_chg(kcatNEAR,:)) + sum(s_chg(:,kcatNEAR)) > 0 ) &
        write(*,'(A,i7,A,i7,A,i7,A,i7)') '   near state change: Free2Near=', s_chg(kcatFREE,kcatNEAR), &
        ' Near2Free=', s_chg(kcatNEAR,kcatFREE), &
        ' Near2Cont=', s_chg(kcatNEAR,kcatCONT), ' Cont2Near=', s_chg(kcatCONT,kcatNEAR)
    end if

    if( .not. active ) then
      if( associated( fstrSOLID%CONT_NFORCE ) ) fstrSOLID%CONT_NFORCE(:) = 0.d0
      if( associated( fstrSOLID%CONT_FRIC ) ) fstrSOLID%CONT_FRIC(:) = 0.d0
      if( associated( fstrSOLID%EMBED_NFORCE ) ) fstrSOLID%EMBED_NFORCE(:) = 0.d0
    end if

  end subroutine

  !> Scanning contact state
  subroutine fstr_scan_contact_state_exp( cstep, is_init, hecMESH, fstrSOLID, infoCTChange )
    integer(kind=kint), intent(in)               :: cstep         !< current step number
    logical, intent(in)                          :: is_init       !< true only for the initial scan
    type( hecmwST_local_mesh ), intent(in)       :: hecMESH       !< type mesh
    type(fstr_solid), intent(inout)              :: fstrSOLID     !< type fstr_solid
    type(fstr_info_contactChange), intent(inout) :: infoCTChange  !<

    integer(kind=kint) :: i, j, k, grpid, ndof
    integer(kind=kint) :: s_chg(3,3), s_emov, s_ebey, s_islid, s_act
    logical :: iactive


    ! P.A. We redefine fstrSOLID%ddunode as current coordinate of every nodes
    !  fstrSOLID%ddunode(:) = fstrSOLID%unode(:) + fstrSOLID%dunode(:)
    ndof = hecMESH%n_dof
    do i = 1, hecMESH%n_node
      do j = 1, min(ndof,3)
        k = ndof*(i-1)+j
        fstrSOLID%ddunode(k) = hecMESH%node(3*(i-1)+j) + fstrSOLID%unode(k) + fstrSOLID%dunode(k)
      enddo
    enddo
    infoCTChange%active = .false.

    infoCTChange%n_statechange = 0
    infoCTChange%contact2neighbor = 0
    infoCTChange%contact2beyond = 0
    infoCTChange%contact2diffLpos = 0
    infoCTChange%free2contact_new = 0
    infoCTChange%contactNode_current = 0

    do i=1,fstrSOLID%n_contacts
      grpid = fstrSOLID%contacts(i)%group
      if( .not. fstr_isContactActive( fstrSOLID, grpid, cstep ) ) then
        call clear_contact_state(fstrSOLID%contacts(i));  cycle
      endif

      call scan_contact_state( fstrSOLID%contacts(i), fstrSOLID%ddunode(:), fstrSOLID%dunode(:), &
      & infoCTChange, hecMESH%global_node_ID(:), hecMESH%global_elem_ID(:), is_init, iactive, hecMESH )

      infoCTChange%active = infoCTChange%active .or. iactive
    enddo
    call hecmw_allreduce_L1(hecMESH, infoCTChange%active, HECMW_LOR)

    infoCTChange%contactNode_current = infoCTChange%contactNode_previous &
      + sum(infoCTChange%n_statechange(:,kcatCONT)) - sum(infoCTChange%n_statechange(kcatCONT,:))
    infoCTChange%contactNode_previous = infoCTChange%contactNode_current

    ! Output summary of contact state changes (always on; per-node detail requires CONTACT_LOG_LEVEL>=1)
    ! allreduce must be called by all ranks regardless of local counts
    s_chg   = infoCTChange%n_statechange
    s_chg(kcatFREE,kcatCONT) = s_chg(kcatFREE,kcatCONT) + infoCTChange%free2contact_new
    s_emov  = infoCTChange%contact2neighbor
    s_ebey  = infoCTChange%contact2beyond
    s_islid = infoCTChange%contact2diffLpos
    s_act   = infoCTChange%contactNode_current
    call hecmw_allreduce_I(hecMESH, s_chg, 9, HECMW_SUM)
    call hecmw_allreduce_I1(hecMESH, s_emov,  HECMW_SUM)
    call hecmw_allreduce_I1(hecMESH, s_ebey,  HECMW_SUM)
    call hecmw_allreduce_I1(hecMESH, s_islid, HECMW_SUM)
    call hecmw_allreduce_I1(hecMESH, s_act,   HECMW_SUM)
    if (hecmw_comm_get_rank() == 0) then
      write(*,'(A,i7,A,i7,A,i7,A,i7,A,i7,A,i7)') ' Contact change: Free2Cont=', s_chg(kcatFREE,kcatCONT), &
        ' Cont2Free=', s_chg(kcatCONT,kcatFREE), &
        ' InnerSlid=', s_islid, ' MoveNeibr=', s_emov, ' MoveBynd=', s_ebey, ' ActiveNodes=', s_act
      if( sum(s_chg(kcatNEAR,:)) + sum(s_chg(:,kcatNEAR)) > 0 ) &
        write(*,'(A,i7,A,i7,A,i7,A,i7)') '   near state change: Free2Near=', s_chg(kcatFREE,kcatNEAR), &
        ' Near2Free=', s_chg(kcatNEAR,kcatFREE), &
        ' Near2Cont=', s_chg(kcatNEAR,kcatCONT), ' Cont2Near=', s_chg(kcatCONT,kcatNEAR)
    end if

    fstrSOLID%ddunode = 0.d0
  end subroutine

  !> Whether contact stiffness and residual have to be assembled. Broader than
  !! is_contact_active(state): a NEAR node with damping requires assembly as well.
  logical function fstr_is_contact_active()
    fstr_is_contact_active = active
  end function

  subroutine fstr_set_contact_active( a )
    logical, intent(in) :: a
    active = a
  end subroutine

  !> Release the contact and embed objects that are not active in the step but keep the state of the previous step.
  !! Called before the first iteration of an increment: the scan comes after the iterations, whose matrix would hold rows
  !! without terms for the multipliers of these objects. When is_released is true, the matrix structure has to be made
  !! again, as after a scan that changed it.
  subroutine fstr_release_inactive_contact( cstep, hecMESH, fstrSOLID, infoCTChange, is_released )
    integer(kind=kint), intent(in)               :: cstep         !< current step number
    type( hecmwST_local_mesh ), intent(in)       :: hecMESH       !< type mesh
    type(fstr_solid), intent(inout)              :: fstrSOLID     !< type fstr_solid
    type(fstr_info_contactChange), intent(inout) :: infoCTChange  !<
    logical, intent(out)                         :: is_released   !< whether any rank released an object
    integer(kind=kint) :: i

    infoCTChange%n_statechange = 0
    is_released = .false.
    do i = 1, fstrSOLID%n_contacts
      if( fstr_isContactActive( fstrSOLID, fstrSOLID%contacts(i)%group, cstep ) ) cycle
      call release_contact_state( fstrSOLID%contacts(i), infoCTChange, is_released )
    enddo
    do i = 1, fstrSOLID%n_embeds
      if( fstr_isEmbedActive( fstrSOLID, fstrSOLID%embeds(i)%group, cstep ) ) cycle
      call release_contact_state( fstrSOLID%embeds(i), infoCTChange, is_released )
    enddo
    infoCTChange%contactNode_current = infoCTChange%contactNode_previous - sum(infoCTChange%n_statechange(kcatCONT,:))
    infoCTChange%contactNode_previous = infoCTChange%contactNode_current
    call hecmw_allreduce_L1( hecMESH, is_released, HECMW_LOR )
    if( .not. is_released ) return

    active = .false.
    do i = 1, fstrSOLID%n_contacts
      if( needs_contact_assembly( fstrSOLID%contacts(i) ) ) active = .true.
    enddo
    do i = 1, fstrSOLID%n_embeds
      if( needs_contact_assembly( fstrSOLID%embeds(i) ) ) active = .true.
    enddo
    infoCTChange%active = active
  end subroutine

  !> Assembly flag on restart. The restart file holds the number of nodes in contact and the slave
  !! states of NODE-SURF pairs, from which a NEAR node with damping is detected as well.
  subroutine fstr_set_contact_active_restart( cstep, fstrSOLID, infoCTChange )
    integer(kind=kint), intent(in)               :: cstep         !< current step number
    type(fstr_solid), intent(in)                 :: fstrSOLID     !< type fstr_solid
    type(fstr_info_contactChange), intent(inout) :: infoCTChange  !<
    integer(kind=kint) :: i, grpid

    active = infoCTChange%contactNode_previous > 0
    do i = 1, fstrSOLID%n_contacts
      if( active ) exit
      grpid = fstrSOLID%contacts(i)%group
      if( .not. fstr_isContactActive( fstrSOLID, grpid, cstep ) ) cycle
      active = needs_contact_assembly( fstrSOLID%contacts(i) )
    enddo
    infoCTChange%active = active
  end subroutine

  !> Rebuild what the restart file does not hold of the contact objects active in the step.
  !! The contact scan, which sets it in a run without restart, is skipped at the first substep after a restart.
  subroutine fstr_rebuild_contact_state( cstep, hecMESH, fstrSOLID, rebuild_overlap )
    integer(kind=kint), intent(in)         :: cstep       !< current step number
    type( hecmwST_local_mesh ), intent(in) :: hecMESH     !< type mesh
    type(fstr_solid), intent(inout)        :: fstrSOLID   !< type fstr_solid
    logical, intent(in)                    :: rebuild_overlap  !< whether the current overlap is the initial one
    integer(kind=kint) :: i, j, k, ndof, grpid

    ndof = hecMESH%n_dof
    do i = 1, hecMESH%n_node
      do j = 1, min(ndof,3)
        k = ndof*(i-1)+j
        fstrSOLID%ddunode(k) = hecMESH%node(3*(i-1)+j) + fstrSOLID%unode(k) + fstrSOLID%dunode(k)
      enddo
    enddo

    do i = 1, fstrSOLID%n_contacts
      if( fstrSOLID%contacts(i)%method == CONTACTS2S ) cycle
      grpid = fstrSOLID%contacts(i)%group
      if( .not. fstr_isContactActive( fstrSOLID, grpid, cstep ) ) cycle
      call rebuild_contact_state( fstrSOLID%contacts(i), fstrSOLID%ddunode(:), hecMESH, rebuild_overlap )
    enddo
  end subroutine

  logical function fstr_is_contact_conv(infoCTChange,hecMESH)
    type (fstr_info_contactChange), intent(in) :: infoCTChange   !< fstr_contactChange
    type (hecmwST_local_mesh), intent(in) :: hecMESH

    fstr_is_contact_conv = .false.
    ! The two SURF-SURF counters are incremented on the mortar path only, so the sum is
    ! unchanged for a NODE-SURF analysis.
    if( sum(infoCTChange%n_statechange) + infoCTChange%contact2neighbor + infoCTChange%contact2beyond + &
        infoCTChange%free2contact_new + infoCTChange%contact2diffLpos == 0 ) &
      fstr_is_contact_conv = .true.

    call hecmw_allreduce_L1(hecMESH, fstr_is_contact_conv, HECMW_LAND)
  end function

  !> Any state category change moves a Lagrange multiplier row or a slave-master coupling
  logical function fstr_is_matrixStructure_changed(infoCTChange)
    type (fstr_info_contactChange)   :: infoCTChange  !< fstr_contactChange
    ! Matrix sparsity changes when a node connection appears or disappears. Each pair reports
    ! through the counters of its sparsity_expansion mode, so a plain sum covers any mix.
    ! contact2difflpos is excluded (no structural change).
    fstr_is_matrixStructure_changed = .false.
    if( sum(infoCTChange%n_statechange) + infoCTChange%contact2neighbor + infoCTChange%contact2beyond + &
        infoCTChange%free2contact_new > 0 ) &
      fstr_is_matrixStructure_changed = .true.
  end function

  !> Augmentation: update the multipliers of all the contact pairs and !EMBED from the current gaps. The norms of the
  !> multiplier corrections and of the updated multipliers are taken over all of them together, and are those of the
  !> whole model. The normal and tangential multipliers of a slave node of a contact pair make up one vector.
  subroutine fstr_update_contact_multiplier( cstep, hecMESH, fstrSOLID, lag_sq, lag_max, ctchanged )
    integer(kind=kint), intent(in)        :: cstep
    type( hecmwST_local_mesh ), intent(in) :: hecMESH
    type(fstr_solid), intent(inout)        :: fstrSOLID
    real(kind=kreal), intent(out)          :: lag_sq(2)   !< sum of squares; 1: corrections, 2: multipliers
    real(kind=kreal), intent(out)          :: lag_max(2)  !< largest length; 1: corrections, 2: multipliers
    logical, intent(out)                   :: ctchanged

    integer(kind=kint) :: i, algtype, grpid

    lag_sq = 0.d0;  lag_max = 0.d0;  ctchanged = .false.
    do i=1, fstrSOLID%n_contacts
      grpid = fstrSOLID%contacts(i)%group
      if( .not. fstr_isContactActive( fstrSOLID, grpid, cstep ) ) cycle

      if( fstrSOLID%contacts(i)%method == CONTACTS2S ) then
        call update_contact_multiplier_SurfSurf( fstrSOLID%contacts(i), hecMESH%node(:), fstrSOLID%unode(:), &
          fstrSOLID%dunode(:), fstrSOLID%contacts(i)%fcoeff, hecMESH, lag_sq, lag_max )
      else
        algtype = fstrSOLID%contacts(i)%algtype
        if( algtype == CONTACTSSLID .or. algtype == CONTACTFSLID ) then
          call update_contact_multiplier( fstrSOLID%contacts(i), fstrSOLID%unode(:), &
            fstrSOLID%dunode(:), &
            hecMESH, lag_sq, lag_max, ctchanged )
        else if( algtype == CONTACTTIED ) then
          call update_tied_multiplier( fstrSOLID%contacts(i), fstrSOLID%unode(:), fstrSOLID%dunode(:), &
          &  lag_sq, lag_max, ctchanged )
        endif
      endif
    enddo

    do i=1, fstrSOLID%n_embeds
      call update_tied_multiplier( fstrSOLID%embeds(i), fstrSOLID%unode(:), fstrSOLID%dunode(:), &
      &  lag_sq, lag_max, ctchanged )
    enddo

    call hecmw_allreduce_L1(hecMESH, ctchanged, HECMW_LOR)
    call hecmw_allreduce_R(hecMESH, lag_sq, 2, HECMW_SUM)
    call hecmw_allreduce_R(hecMESH, lag_max, 2, HECMW_MAX)
  end subroutine

  !> BEGIN lambda transaction (MORTAR=YES only): clear the working buffer. Called at the
  !> start of every substep attempt, before the first residual reads the multipliers.
  subroutine fstr_begin_lambda_txn( fstrSOLID, cstep )
    type(fstr_solid), intent(inout) :: fstrSOLID
    integer(kind=kint), intent(in)  :: cstep
    integer(kind=kint) :: i, s, grpid

    do i = 1, fstrSOLID%n_contacts
      if( fstrSOLID%contacts(i)%method /= CONTACTS2S ) cycle
      grpid = fstrSOLID%contacts(i)%group
      if( .not. fstr_isContactActive( fstrSOLID, grpid, cstep ) ) cycle
      if( .not. associated(fstrSOLID%contacts(i)%slave_surf) ) cycle
      do s = 1, size(fstrSOLID%contacts(i)%slave_surf)
        fstrSOLID%contacts(i)%slave_surf(s)%lam_work_n = 0
        fstrSOLID%contacts(i)%slave_surf(s)%lam_work_id(:)  = 0
        fstrSOLID%contacts(i)%slave_surf(s)%lam_work_val(:,:) = 0.d0
        ! the tangential working accumulator is cleared alongside lam_work_val; the
        ! stick/slip warm-start is read from begin at resolve time, not restored here
        fstrSOLID%contacts(i)%slave_surf(s)%lam_work_t(:,:,:)  = 0.d0
        fstrSOLID%contacts(i)%slave_surf(s)%lam_work_fstate(:,:) = CONTACTSTICK
      enddo
    enddo
  end subroutine

  !> COMMIT lambda transaction (MORTAR=YES only): keep the masters with a positive per-node
  !> lambda and swap them into the begin buffer. Called only on a converged substep exit,
  !> so begin is the warm-start source of the next substep.
  !> The discharge predicate is the complementarity condition (the assembly clamps at 0).
  subroutine fstr_commit_lambda_txn( fstrSOLID, cstep )
    type(fstr_solid), intent(inout) :: fstrSOLID
    integer(kind=kint), intent(in)  :: cstep
    integer(kind=kint) :: i, s, grpid, r, m
    type(tContactSurf), pointer :: surf

    do i = 1, fstrSOLID%n_contacts
      if( fstrSOLID%contacts(i)%method /= CONTACTS2S ) cycle
      grpid = fstrSOLID%contacts(i)%group
      if( .not. fstr_isContactActive( fstrSOLID, grpid, cstep ) ) cycle
      if( .not. associated(fstrSOLID%contacts(i)%slave_surf) ) cycle
      do s = 1, size(fstrSOLID%contacts(i)%slave_surf)
        surf => fstrSOLID%contacts(i)%slave_surf(s)
        m = 0
        ! The master is kept if at least one multiplier node is active against it.
        do r = 1, surf%lam_work_n
          if( maxval(surf%lam_work_val(1:surf%n_lam_node,r)) > 0.d0 ) then
            m = m + 1
            surf%lam_begin_id(m)  = surf%lam_work_id(r)
            surf%lam_begin_val(1:surf%n_lam_node,m) = surf%lam_work_val(1:surf%n_lam_node,r)
            ! the tangential multiplier rides along the master that passed the lambda_n filter
            surf%lam_begin_t(:,1:surf%n_lam_node,m)    = surf%lam_work_t(:,1:surf%n_lam_node,r)
            surf%lam_begin_fstate(1:surf%n_lam_node,m) = surf%lam_work_fstate(1:surf%n_lam_node,r)
          endif
        enddo
        surf%lam_begin_n = m
      enddo
    enddo
  end subroutine

  !> Update tangent force
  subroutine fstr_update_contact_TangentForce( cstep, fstrSOLID )
    integer(kind=kint), intent(in)        :: cstep
    type(fstr_solid), intent(inout)        :: fstrSOLID

    integer(kind=kint) :: i, grpid

    do i=1, fstrSOLID%n_contacts

      grpid = fstrSOLID%contacts(i)%group
      if( .not. fstr_isContactActive( fstrSOLID, grpid, cstep ) ) cycle

      call update_contact_TangentForce( fstrSOLID%contacts(i) )
    enddo
  end subroutine

  !> Update contact state output vectors for all contacts
  subroutine fstr_update_contact_state_vectors( fstrSOLID, dt )
    type(fstr_solid), intent(inout)        :: fstrSOLID
    real(kind=kreal), intent(in)           :: dt  !< time increment

    integer(kind=kint) :: i

    if( associated( fstrSOLID%CONT_RELVEL ) ) fstrSOLID%CONT_RELVEL(:) = 0.d0
    if( associated( fstrSOLID%CONT_STATE ) ) fstrSOLID%CONT_STATE(:) = CONT_STATE_NONE

    do i=1, fstrSOLID%n_contacts
      call update_contact_state_vectors( fstrSOLID%contacts(i), dt, fstrSOLID%CONT_RELVEL, fstrSOLID%CONT_STATE )
    enddo
  end subroutine

  !> Complete CONT_STATE, which fstr_update_contact_state_vectors sets from the contacts of each domain, for output.
  !! CONT_NFORCE must be summed over the ranks beforehand when there is a SURF-SURF pair.
  subroutine fstr_gather_contact_state( hecMESH, fstrSOLID )
    type( hecmwST_local_mesh ), intent(in) :: hecMESH    !< type mesh
    type(fstr_solid), intent(inout)        :: fstrSOLID  !< type fstr_solid

    integer(kind=kint) :: i

    if( associated( fstrSOLID%CONT_NFORCE ) ) then
      do i=1, fstrSOLID%n_contacts
        call update_mortar_contact_state( fstrSOLID%contacts(i), fstrSOLID%CONT_NFORCE, fstrSOLID%CONT_STATE )
      enddo
    endif
    if( paraContactFlag ) call fstr_setup_parancon_contactvalue( hecMESH, 1, fstrSOLID%CONT_STATE, 2 )
    where( fstrSOLID%CONT_STATE(:) == CONT_STATE_NONE ) fstrSOLID%CONT_STATE(:) = 0.d0
    call update_midside_contact_state( hecMESH, fstrSOLID )
  end subroutine

end module mContact
