!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> \brief Contact processing at assembly level (all pairs in one tContact object)
!>
module m_fstr_contact_assembly
  use hecmw
  use m_fstr
  use mContactDef
  use m_fstr_contact_element
  use m_fstr_contact_elem_common, only: computeTm_Tt, add_multiplier_norm
  use m_fstr_contact_interference
  use m_fstr_contact_elem_alag
  use m_fstr_contact_damping
  implicit none

  public :: calc_contact_pair_refStiff

contains

  !> Calculate reference stiffness for one contact pair
  subroutine calc_contact_pair_refStiff(contact, diag, ndof, hecMESH)
    type(tContact), intent(inout)        :: contact   !< contact pair
    real(kind=kreal), intent(in)         :: diag(:)   !< diagonal vector (size = ndof * np)
    integer(kind=kint), intent(in)       :: ndof      !< degrees of freedom
    type(hecmwST_local_mesh), intent(in) :: hecMESH   !< mesh
    
    integer(kind=kint) :: i, j, k, slave_node, master_node, nnode, ctsurf
    integer(kind=kint) :: idx_start, idx_end, n_slave
    integer(kind=kint) :: cgrp, ic, iss, outtype, fnodes(100)
    real(kind=kreal)   :: maxv
    real(kind=kreal)   :: A_rep, slave_reflen_sum
    real(kind=kreal)   :: elem(3, l_max_surface_node), r0(2)

    maxv = 0.0d0

    ! Loop over slave nodes
    do j = 1, size(contact%slave)
      slave_node = contact%slave(j)
      ! The mortar refStiff must be partition-invariant: skip GHOST(external) rows, whose
      ! diagonal is not fully assembled here. Every slave node is internal on exactly one
      ! rank, so the allreduce-MAX below still sees every fully-assembled diagonal.
      if( contact%method == CONTACTS2S .and. slave_node > hecMESH%nn_internal ) cycle
      idx_start = ndof * (slave_node - 1) + 1
      idx_end = ndof * slave_node
      maxv = max(maxv, maxval(diag(idx_start:idx_end)))
    enddo
    
    ! Loop over master surfaces and nodes
    if( contact%method == CONTACTS2S ) then
      ! Enumerate the master faces from the surface group instead of contact%master: with
      ! !PARTITION, CONTACT_OWNER=SLAVE a rank that owns no slave node takes no master surface
      ! at all (fstr_contact_init), so the diagonals of the master nodes it owns would never
      ! enter the max and refStiff would depend on the partition. The surface group items are
      ! present wherever the element is, so taking internal rows only on every rank lets the
      ! allreduce-MAX reproduce the serial value.
      cgrp = contact%surf_id2
      if( cgrp > 0 ) then
        do i = hecMESH%surf_group%grp_index(cgrp-1)+1, hecMESH%surf_group%grp_index(cgrp)
          ic = hecMESH%surf_group%grp_item(2*i-1)
          call getSubFace( hecMESH%elem_type(ic), hecMESH%surf_group%grp_item(2*i), outtype, fnodes )
          nnode = getNumberOfNodes( outtype )
          iss = hecMESH%elem_node_index(ic-1)
          do j = 1, nnode
            master_node = hecMESH%elem_node_item( iss + fnodes(j) )
            if( master_node > hecMESH%nn_internal ) cycle
            idx_start = ndof * (master_node - 1) + 1
            idx_end = ndof * master_node
            maxv = max(maxv, maxval(diag(idx_start:idx_end)))
          enddo
        enddo
      endif
    else
      do ctsurf = 1, size(contact%master)
        nnode = size(contact%master(ctsurf)%nodes)
        do j = 1, nnode
          master_node = contact%master(ctsurf)%nodes(j)
          idx_start = ndof * (master_node - 1) + 1
          idx_end = ndof * master_node
          maxv = max(maxv, maxval(diag(idx_start:idx_end)))
        enddo
      enddo
    endif
    
    ! Parallel reduction
    call hecmw_allREDUCE_R1(hecMESH, maxv, hecmw_max)
    
    ! Set reference stiffness for this contact pair
    contact%refStiff = maxv

    ! Mortar dimensional correction: the mortar penalty multiplies refStiff by the contact
    ! area, so refStiff is divided by a representative tributary area A_rep = (slave reflen)^2
    ! to make mu = nPenalty*refStiff a pressure density. The same nPenalty then gives the same
    ! effective stiffness as the NODE-SURF per-node form. reflen is taken from the slave element
    ! (the constraint is integrated on the slave surface). NODE-SURF pairs are left untouched.
    if( contact%method == CONTACTS2S ) then
      ! Local slave reference-length sum and slave-face count (0 if this rank owns none).
      slave_reflen_sum = 0.0d0
      n_slave = 0
      if( associated(contact%slave_surf) ) n_slave = size(contact%slave_surf)
      do j = 1, n_slave
        nnode = size(contact%slave_surf(j)%nodes)
        do k = 1, nnode
          ctsurf = contact%slave_surf(j)%nodes(k)
          elem(1:3,k) = hecMESH%node(3*ctsurf-2:3*ctsurf)
        enddo
        call getElementCenter( contact%slave_surf(j)%etype, r0 )
        slave_reflen_sum = slave_reflen_sum + &
          getReferenceLength( contact%slave_surf(j)%etype, nnode, r0, elem )
      enddo
      ! Reduced outside the slave_surf>0 gate (ranks owning no slave face must still join the
      ! collective) but inside the method gate. Slave faces are owned by exactly one rank, so the
      ! SUM reproduces the serial value on every rank.
      call hecmw_allREDUCE_R1(hecMESH, slave_reflen_sum, hecmw_sum)
      call hecmw_allreduce_I1(hecMESH, n_slave, hecmw_sum)
      A_rep = 0.0d0
      if( n_slave > 0 ) then
        A_rep = ( slave_reflen_sum / dble(n_slave) ) ** 2
        if( A_rep > 0.0d0 ) contact%refStiff = contact%refStiff / A_rep
      endif
    endif

    ! Report penalty settings
    if (hecmw_comm_get_rank() == 0) then
      if( contact%penalty_type == kcpABSOLUTE ) then
        write(*,'(A,A,A,1pE12.3,A,1pE12.3)') "  Contact [", &
          trim(contact%pair_name), "] set penalty per unit area: normal & tied ", &
          contact%nPenalty, ", tangential ", contact%tPenalty
      else
        write(*,'(A,A,A,1pE12.3,A,1pE12.3,A,1pE12.3)') "  Contact [", &
          trim(contact%pair_name), "] set penalty: normal & tied ", &
          contact%nPenalty * contact%refStiff, ", tangential ", &
          contact%tPenalty * contact%refStiff, ", refStiff ", contact%refStiff
      endif
    endif

  end subroutine calc_contact_pair_refStiff

  !> \brief Assemble contact nodal force into residual vector (hecMAT%B, hecMAT%lagmat%B_lagrange).
  subroutine assemble_contact_force_residual(nnode,ndLocal,id_lagrange,ctNForce,ctTForce,hecMAT)
    integer(kind=kint), intent(in)       :: nnode              !< number of master nodes
    integer(kind=kint), intent(in)       :: ndLocal(nnode + 1) !< global node numbers
    integer(kind=kint), intent(in)       :: id_lagrange        !< Lagrange multiplier index (0 if none)
    real(kind=kreal), intent(in)         :: ctNForce((nnode+1)*3+1) !< normal contact force vector
    real(kind=kreal), intent(in)         :: ctTForce((nnode+1)*3+1) !< tangential contact force vector
    type(hecmwST_matrix), intent(inout)  :: hecMAT             !< type hecmwST_matrix

    integer(kind=kint) :: i, inod, idx

    do i = 1, nnode + 1
      inod = ndLocal(i)
      idx = (inod-1)*3+1
      hecMAT%B(idx:idx+2) = hecMAT%B(idx:idx+2) + ctNForce((i-1)*3+1:(i-1)*3+3) + ctTForce((i-1)*3+1:(i-1)*3+3)
    enddo

    ! Accumulate: several contributions can target the same Lagrange row (the caller
    ! zero-clears hecMAT%lagmat%B_lagrange before the contact assembly).
    if( id_lagrange > 0 ) then
      hecMAT%lagmat%B_lagrange(id_lagrange) = &
      hecMAT%lagmat%B_lagrange(id_lagrange) + ctNForce((nnode+1)*3+1) + ctTForce((nnode+1)*3+1)
    endif

  end subroutine assemble_contact_force_residual

  !> \brief Accumulate contact nodal force into output arrays (CONT_NFORCE/CONT_FRIC).
  subroutine assemble_contact_force_output(nnode,ndLocal,ctNForce,ctTForce,cont_nforce,cont_fric)
    integer(kind=kint), intent(in)          :: nnode              !< number of master nodes
    integer(kind=kint), intent(in)          :: ndLocal(nnode + 1) !< global node numbers
    real(kind=kreal), intent(in)            :: ctNForce((nnode+1)*3+1) !< normal contact force vector
    real(kind=kreal), intent(in)            :: ctTForce((nnode+1)*3+1) !< tangential contact force vector
    real(kind=kreal), pointer, intent(inout) :: cont_nforce(:)    !< output normal force
    real(kind=kreal), pointer, optional, intent(inout) :: cont_fric(:) !< output friction force

    integer(kind=kint) :: i, inod, idx

    do i = 1, nnode + 1
      inod = ndLocal(i)
      idx = (inod-1)*3+1
      cont_nforce(idx:idx+2) = cont_nforce(idx:idx+2) + ctNForce((i-1)*3+1:(i-1)*3+3)
      if( present(cont_fric) ) cont_fric(idx:idx+2) = cont_fric(idx:idx+2) + ctTForce((i-1)*3+1:(i-1)*3+3)
    enddo

  end subroutine assemble_contact_force_output

  !> This subroutine update lagrangian multiplier and the
  !> distance between contacting nodes
  subroutine update_contact_multiplier( contact, disp, ddisp, &
    hecMESH, lag_sq, lag_max, ctchanged )
    type( tContact ), intent(inout)      :: contact        !< contact info
    real(kind=kreal), intent(in)         :: disp(:)        !< disp till current step
    real(kind=kreal), intent(in)         :: ddisp(:)       !< disp till current substep
    type(hecmwST_local_mesh), intent(in) :: hecMESH        !< mesh coordinate and communication
    real(kind=kreal), intent(inout)      :: lag_sq(2)      !< sum of squares of the multiplier corrections and multipliers
    real(kind=kreal), intent(inout)      :: lag_max(2)     !< largest multiplier correction and multiplier
    logical, intent(inout)               :: ctchanged      !< if contact state changes

    integer(kind=kint)  :: slave, etype, master
    integer(kind=kint)  :: nn, i
    integer(kind=kint)  :: ndLocal(l_max_elem_node+1)
    real(kind=kreal)    :: ctNForce(l_max_elem_node*3+3)
    real(kind=kreal)    :: ctTForce(l_max_elem_node*3+3)
    real(kind=kreal)    :: max_jump_ratio, jump_ratio_local
    real(kind=kreal)    :: mut_old, mut_new, threshold

    max_jump_ratio = 0.0d0
    ! ===== NODE-SURF multiplier update (per slave node) =====
    do i = 1, size(contact%slave)
      if(.not. is_contact_active(contact%states(i)%state)) cycle   ! only STICK/SLIP

      slave = contact%slave(i)
      master = contact%states(i)%surface
      nn = size(contact%master(master)%nodes)
      etype = contact%master(master)%etype

      ndLocal(1) = slave
      ndLocal(2:nn+1) = contact%master(master)%nodes(1:nn)

      ! Update multiplier and calculate forces
      call updateContactMultiplier_Alag(contact%states(i), ndLocal(1:nn+1), hecMESH%node, disp, ddisp, &
        contact%nPenalty * contact_penalty_scale(contact, i), contact%tPenalty * contact_penalty_scale(contact, i), &
        contact%fcoeff, contact%master(master), lag_sq, lag_max, ctchanged, ctNForce, ctTForce, jump_ratio_local, &
        contact%smoothing)

      ! Track maximum jump ratio
      max_jump_ratio = max(max_jump_ratio, jump_ratio_local)
    enddo

    call hecmw_allREDUCE_R1(hecMESH, max_jump_ratio, hecmw_max)
    
    ! Adjust tPenalty
    threshold = 100.d0
    if (max_jump_ratio > threshold) then
      mut_old = contact%tPenalty * contact_penalty_scale(contact)
      contact%tPenalty = contact%tPenalty * max(1.d0/dsqrt(threshold), 1.0d0/dsqrt(max_jump_ratio))
      mut_new = contact%tPenalty * contact_penalty_scale(contact)
      if (hecmw_comm_get_rank() == 0) then
        write(*,'(A,A,A,1pE12.3,A,1pE12.3,A)') "  Contact [", trim(contact%pair_name), &
          "] tangential penalty adjusted: ", mut_old, " -> ", mut_new, " (friction jump)"
      endif
    endif
      
  end subroutine update_contact_multiplier

  !> This subroutine updates the lagrangian multiplier of a mortar (MORTAR=YES) contact
  !> pair. The augmented per-node multiplier is clamped at zero, so the normal constraint of
  !> a multiplier node against a master group is dropped by the same complementarity condition the
  !> assembly applies, and the tangent multiplier of every node is return-mapped onto the cone
  !> of its own normal multiplier. Both are written into the working buffer of the segment,
  !> which fstr_commit_lambda_txn promotes to the warm start of the next substep.
  !>
  !> A multiplier is held for each pair of a slave face and a master face, so that it is only a part of the contact
  !> force of the slave node. For the norms, the multipliers of the contact pair are summed at each slave node as
  !> vectors, in the directions of the forces the assembly distributes. The sum corresponds to the multiplier of a
  !> slave node of the node-surface contact, whereas the norm of the parts would depend on the number of the faces that
  !> share a node. Each contact pair is summed on its own, as each has its own multipliers in the node-surface contact.
  subroutine update_contact_multiplier_SurfSurf( contact, coord, disp, ddisp, fcoeff, hecMESH, lag_sq, lag_max )
    type( tContact ), intent(inout)      :: contact        !< contact info
    real(kind=kreal), intent(in)         :: coord(:)       !< mesh coordinate
    real(kind=kreal), intent(in)         :: disp(:)        !< disp till current step
    real(kind=kreal), intent(in)         :: ddisp(:)       !< disp till current substep
    real(kind=kreal), intent(in)         :: fcoeff         !< frictional coeff
    type(hecmwST_local_mesh), intent(in) :: hecMESH        !< communication
    real(kind=kreal), intent(inout)      :: lag_sq(2)      !< sum of squares of the multiplier corrections and multipliers
    real(kind=kreal), intent(inout)      :: lag_max(2)     !< largest multiplier correction and multiplier

    integer(kind=kint)  :: i, g, r, a, k, nd, nnode_s, nnode_m, n_lam, ndof, unique_count
    integer(kind=kint)  :: maplist(MAX_N_INTP), master_idxs(MAX_N_INTP)
    integer(kind=kint), allocatable :: sorted_idx(:)
    ! per-node-within-group quantities; the per-node lambda_n drives the normal path
    real(kind=kreal),   allocatable :: Snode(:,:), Nsnode(:,:,:), gapwnode(:,:), lambda_node(:,:)
    real(kind=kreal)    :: mu, lambda_new
    ! --- friction: per-node slip/normal, per-node basis, return mapping ---
    real(kind=kreal),   allocatable :: Sigma_node(:,:,:), nacc_node(:,:,:)
    real(kind=kreal),   allocatable :: lam_t_cur(:,:,:)
    integer(kind=kint), allocatable :: fric_state_cur(:,:)
    real(kind=kreal)    :: nhat(3), t1(3), t2(3), nrm, Dxi(2)
    real(kind=kreal)    :: rho_t, alpha, that(2), lam_t_new(2), dlam_t(2)
    integer(kind=kint)  :: fstate
    ! --- norms: corrections and multipliers summed at the slave nodes ---
    real(kind=kreal),   allocatable :: dlambda(:), lambda(:)
    real(kind=kreal)    :: Nsum(3), Wsum

    allocate(dlambda(3*hecMESH%n_node), lambda(3*hecMESH%n_node))
    dlambda = 0.d0
    lambda = 0.d0

    ! ===== mortar multiplier update (per slave segment) =====
    mu = contact%nPenalty * contact_penalty_scale(contact)
    rho_t = contact%tPenalty * contact_penalty_scale(contact)   ! tangential penalty, used only if fcoeff/=0
    do i = 1, size(contact%slave_surf)
      if( contact%slave_surf(i)%state == CONTACTFREE ) cycle

      call get_unique_map(contact%slave_surf(i), maplist, master_idxs, unique_count)
      nnode_s = size(contact%slave_surf(i)%nodes)
      n_lam = contact%slave_surf(i)%n_lam_node
      nnode_m = 0
      do g = 1, unique_count
        nnode_m = max(nnode_m, size(contact%master(master_idxs(g))%nodes))
      enddo
      ndof = 3*(nnode_s+nnode_m)
      allocate(Snode(unique_count,n_lam), Nsnode(unique_count,n_lam,ndof), gapwnode(unique_count,n_lam))
      call getIntGap(contact%slave_surf(i), contact%master, coord, disp, ddisp, &
                     unique_count, maplist, master_idxs, &
                     Snode, Nsnode, gapwnode)

      allocate(sorted_idx(unique_count), lambda_node(n_lam,unique_count))
      if( fcoeff /= 0.d0 ) then
        ! Resolve the tangent warm-start (working -> begin -> 0/STICK) before the working
        ! buffer is rebuilt below. lambda_n resolution is identical to the fcoeff=0 path.
        allocate(lam_t_cur(2,n_lam,unique_count), fric_state_cur(n_lam,unique_count))
        call resolve_lambda_cur(contact%slave_surf(i), master_idxs, unique_count, n_lam, sorted_idx, &
                                lambda_node, lam_t_cur, fric_state_cur)
      else
        call resolve_lambda_cur(contact%slave_surf(i), master_idxs, unique_count, n_lam, sorted_idx, &
                                lambda_node)
      endif

      ! Per-node augmented update: lambda_node(a,g) += mu*gapwnode(g,a), clamped at 0.
      do g = 1, unique_count
        do a = 1, n_lam
          lambda_new = lambda_node(a,g) + (mu * gapwnode(g,a))
          if( lambda_new < 0.d0 ) lambda_new = 0.d0
          ! The assembly gives -lambda*Nsnode to the nodes, which is -lambda*Nsum over the slave face.
          nd = contact%slave_surf(i)%nodes(a)
          Nsum(1:3) = (/ ( sum(Nsnode(g,a,k:3*nnode_s:3)), k=1,3 ) /)
          dlambda(3*nd-2:3*nd) = dlambda(3*nd-2:3*nd) + (lambda_new-lambda_node(a,g))*Nsum(1:3)
          lambda(3*nd-2:3*nd)  = lambda(3*nd-2:3*nd)  + lambda_new*Nsum(1:3)
          lambda_node(a,g) = lambda_new
        enddo
      enddo

      ! Rebuild the working buffer from the active master set (ascending); BEGIN left it empty.
      contact%slave_surf(i)%lam_work_n = unique_count
      do r = 1, unique_count
        contact%slave_surf(i)%lam_work_id(r)  = master_idxs(sorted_idx(r))
        contact%slave_surf(i)%lam_work_val(1:n_lam,r) = lambda_node(1:n_lam,sorted_idx(r))
      enddo

      ! --- friction tangent update: per multiplier node, project the mortar slip onto the
      !     per-node tangent frame, return-map with cone radius fcoeff*lambda_node(a,g),
      !     and write lambda_t / fric_state into the working buffer. ---
      if( fcoeff /= 0.d0 ) then
        allocate(Sigma_node(unique_count,n_lam,3), nacc_node(unique_count,n_lam,3))
        call getTangentSlip(contact%slave_surf(i), contact%master, coord, disp, ddisp, &
                            maplist, Sigma_node, nacc_node)
        do g = 1, unique_count
          do a = 1, n_lam
            nrm = sqrt( nacc_node(g,a,1)**2 + nacc_node(g,a,2)**2 + nacc_node(g,a,3)**2 )
            ! Project the per-node slip onto the per-node orthonormal frame, then Coulomb
            ! return-map. rho_t*Dxi matches the per-node mu*gapwnode area weighting (both
            ! node-tributary integrated), so the averaged back-distribution cancels the area.
            if( nrm < 1.d-30 ) then
              Dxi(1:2) = 0.d0
              nhat(1:3) = 0.d0
              t1(1:3) = 0.d0
              t2(1:3) = 0.d0
            else
              nhat(1:3) = nacc_node(g,a,1:3) / nrm
              call build_group_tangent_basis(nhat, t1, t2)
              Dxi(1) = dot_product(t1(1:3), Sigma_node(g,a,1:3))
              Dxi(2) = dot_product(t2(1:3), Sigma_node(g,a,1:3))
            endif
            fstate = fric_state_cur(a,g)
            call group_return_mapping(lam_t_cur(1:2,a,g), rho_t, Dxi, fcoeff, lambda_node(a,g), &
                                      contact%eps_fric_band, lam_t_new, fstate, alpha, that, &
                                      update_state=.true.)
            ! The assembly distributes the tangential force by the normal component of Nsnode.
            nd = contact%slave_surf(i)%nodes(a)
            Nsum(1:3) = (/ ( sum(Nsnode(g,a,k:3*nnode_s:3)), k=1,3 ) /)
            Wsum = dot_product(Nsum, nhat)
            dlam_t(1:2) = lam_t_new(1:2) - lam_t_cur(1:2,a,g)
            dlambda(3*nd-2:3*nd) = dlambda(3*nd-2:3*nd) + Wsum*( dlam_t(1)*t1(1:3) + dlam_t(2)*t2(1:3) )
            lambda(3*nd-2:3*nd)  = lambda(3*nd-2:3*nd)  + Wsum*( lam_t_new(1)*t1(1:3) + lam_t_new(2)*t2(1:3) )
            lam_t_cur(1:2,a,g)  = lam_t_new(1:2)
            fric_state_cur(a,g) = fstate
          enddo
        enddo
        ! Write the tangent working buffer parallel to the rebuilt lambda_n (ascending master order).
        do r = 1, unique_count
          contact%slave_surf(i)%lam_work_t(1:2,1:n_lam,r)  = lam_t_cur(1:2,1:n_lam,sorted_idx(r))
          contact%slave_surf(i)%lam_work_fstate(1:n_lam,r) = fric_state_cur(1:n_lam,sorted_idx(r))
        enddo
        deallocate(Sigma_node, nacc_node, lam_t_cur, fric_state_cur)
      endif

      deallocate(sorted_idx)
      deallocate(Snode, Nsnode, gapwnode, lambda_node)
    enddo

    ! ===== norms over the slave nodes, which may be shared by the faces of several ranks =====
    call hecmw_assemble_R( hecMESH, dlambda, hecMESH%n_node, 3 )
    call hecmw_assemble_R( hecMESH, lambda, hecMESH%n_node, 3 )
    do nd = 1, hecMESH%nn_internal
      call add_multiplier_norm( sum(dlambda(3*nd-2:3*nd)**2), sum(lambda(3*nd-2:3*nd)**2), lag_sq, lag_max )
    enddo
    deallocate(dlambda, lambda)

  end subroutine update_contact_multiplier_SurfSurf

  !> This subroutine update lagrangian multiplier and the
  !> distance between contacting nodes
  subroutine update_tied_multiplier( contact, disp, ddisp, lag_sq, lag_max, ctchanged )
    type( tContact ), intent(inout)   :: contact        !< contact info
    real(kind=kreal), intent(in)      :: disp(:)        !< disp till current step
    real(kind=kreal), intent(in)      :: ddisp(:)       !< disp till current substep
    real(kind=kreal), intent(inout)   :: lag_sq(2)      !< sum of squares of the multiplier corrections and multipliers
    real(kind=kreal), intent(inout)   :: lag_max(2)     !< largest multiplier correction and multiplier
    logical, intent(inout)            :: ctchanged      !< if contact state changes

    integer(kind=kint)  :: slave, etype, master
    integer(kind=kint)  :: nn, i, j, iSS
    real(kind=kreal)    :: dg(3), dgmax
    real(kind=kreal)    :: shapefunc(l_max_surface_node)
    real(kind=kreal)    :: edisp(3*l_max_elem_node+3)
    real(kind=kreal)    :: mu                          !< penalty from contact

    do i= 1, size(contact%slave)
      if( .not. is_contact_active(contact%states(i)%state) ) cycle   ! only STICK/SLIP
      mu = contact%nPenalty * contact_penalty_scale(contact, i)
      slave = contact%slave(i)
      edisp(1:3) = disp(3*slave-2:3*slave)+ddisp(3*slave-2:3*slave)
      master = contact%states(i)%surface

      nn = size( contact%master(master)%nodes )
      etype = contact%master(master)%etype
      do j=1,nn
        iSS = contact%master(master)%nodes(j)
        edisp(3*j+1:3*j+3) = disp(3*iSS-2:3*iSS)+ddisp(3*iSS-2:3*iSS)
      enddo
      call getShapeFunc( etype, contact%states(i)%lpos(1:2), shapefunc )

      ! normal component
      dg(1:3) = edisp(1:3)
      do j=1,nn
        dg(1:3) = dg(1:3)-shapefunc(j)*edisp(3*j+1:3*j+3)
      enddo

      contact%states(i)%multiplier(1:3) = contact%states(i)%multiplier(1:3) + mu*dg(1:3)
      call add_multiplier_norm( sum((mu*dg(1:3))**2), sum(contact%states(i)%multiplier(1:3)**2), lag_sq, lag_max )

      ! check if tied constraint converged
      dgmax = 0.d0
      do j=1,(nn+1)*3
        dgmax = dgmax + dabs(edisp(j))
      enddo
      dgmax = dgmax/dble((nn+1)*3)
      do j=1,3
        if( dabs(dg(j))/dmax1(1.d0,dgmax) > 1.d-3 ) ctchanged = .true.
      enddo

    enddo
  end subroutine

  subroutine update_contact_TangentForce( contact )
    type( tContact ), intent(inout)   :: contact        !< contact info

    integer(kind=kint)  :: i

    do i= 1, size(contact%slave)
      if( .not. is_contact_active(contact%states(i)%state) ) then
        contact%states(i)%tangentForce(1:3) = 0.d0
        contact%states(i)%tangentForce_trial(1:3) = 0.d0
        contact%states(i)%tangentForce_final(1:3) = 0.d0
      else
        contact%states(i)%tangentForce(1:3) = contact%states(i)%tangentForce_final(1:3)
      end if
      contact%states(i)%tangentForce1(1:3) = contact%states(i)%tangentForce(1:3)
    enddo
  end subroutine update_contact_TangentForce

  !>\brief This subroutine calculates contact stiffness for each contact pair
  !! and assembles it into global stiffness matrix
  subroutine calcu_contact_stiffness_NodeSurf( ctAlgo, contact, coord, disp, ddisp, iter, hecMAT )
    integer(kind=kint), intent(in)             :: ctAlgo          !< contact analysis algorithm
    type(tContact), intent(inout)              :: contact         !< contact info
    real(kind=kreal), intent(in)               :: coord(:)        !< mesh coordinate
    real(kind=kreal), intent(in)               :: disp(:)         !< displacement
    real(kind=kreal), intent(in)               :: ddisp(:)        !< displacement increment
    integer(kind=kint), intent(in)             :: iter            !< iteration number
    type(hecmwST_matrix), intent(inout)        :: hecMAT          !< type hecmwST_matrix

    integer(kind=kint) :: ctsurf, nnode, ndLocal(21), etype
    integer(kind=kint) :: j, k, algtype, id_lagrange
    real(kind=kreal)   :: lagrange
    real(kind=kreal)   :: stiffness((l_max_surface_node+1)*3+1, (l_max_surface_node+1)*3+1)
    real(kind=kreal)   :: elecoord(3, l_max_surface_node)  !< master node coordinates
    real(kind=kreal)   :: eledisp(l_max_surface_node*3+3)  !< element displacement increment for friction
    real(kind=kreal)   :: force(l_max_surface_node*3+3)    !< contact force direction
    logical            :: is_contact_active_flag, is_damping_active_flag

    algtype = contact%algtype

    do j = 1, size(contact%slave)

      ! stick or sliding contact is active
      is_contact_active_flag = is_contact_active(contact%states(j)%state)
      ! damping is active
      is_damping_active_flag = contact%states(j)%state == CONTACTNEAR .and. &
        &  is_damping_enabled(contact)

      if( .not. is_contact_active_flag .and. .not. is_damping_active_flag ) cycle

      ctsurf = contact%states(j)%surface
      etype = contact%master(ctsurf)%etype
      nnode = size(contact%master(ctsurf)%nodes)
      ndLocal(1) = contact%slave(j)
      ndLocal(2:nnode+1) = contact%master(ctsurf)%nodes(1:nnode)

      ! Prepare master node coordinates for ALagrange (deformed configuration)
      do k = 1, nnode
        elecoord(1:3, k) = coord(3*ndLocal(k+1)-2:3*ndLocal(k+1)) + disp(3*ndLocal(k+1)-2:3*ndLocal(k+1))
      enddo

      if( is_contact_active_flag ) then

        if( algtype == CONTACTSSLID .or. algtype == CONTACTFSLID ) then

          if( ctAlgo == kcaSLagrange ) then
            id_lagrange = contact%states(j)%id_lagrange
            lagrange = hecMAT%lagmat%Lagrange(id_lagrange)
            call getContactStiffness_Slag(contact%states(j), contact%master(ctsurf), iter, &
              contact%tPenalty * contact_penalty_scale(contact, j), contact%fcoeff, lagrange, stiffness, &
              smoothing_type=contact%smoothing)

            ! Assemble contact stiffness matrix of contact pair into global stiffness matrix
            call hecmw_mat_ass_contactlag(nnode, ndLocal, id_lagrange, contact%fcoeff, stiffness, hecMAT)

          else if( ctAlgo == kcaALagrange ) then
            ! Build element displacement increment for consistent tangent evaluation
            eledisp(1:3) = ddisp(3*ndLocal(1)-2:3*ndLocal(1))
            do k = 1, nnode
              eledisp(k*3+1:k*3+3) = ddisp(3*ndLocal(k+1)-2:3*ndLocal(k+1))
            enddo
            call getContactStiffness_Alag(contact%states(j), contact%master(ctsurf), elecoord(:,1:nnode), &
              contact%nPenalty * contact_penalty_scale(contact, j), contact%tPenalty * contact_penalty_scale(contact, j), &
              contact%fcoeff, contact%symmetric, stiffness, force, &
              smoothing_type=contact%smoothing, edisp=eledisp(1:nnode*3+3), iter=iter, &
              slvpos=coord(3*ndLocal(1)-2:3*ndLocal(1)) + disp(3*ndLocal(1)-2:3*ndLocal(1)))

            ! Assemble contact stiffness matrix into global stiffness matrix
            call hecmw_mat_ass_elem(hecMAT, nnode+1, ndLocal, stiffness)

          end if

        else if( algtype == CONTACTTIED ) then

          if( ctAlgo == kcaSLagrange ) then
            do k = 1, 3
              id_lagrange = contact%states(j)%id_lagrange + k - 1
              lagrange = hecMAT%lagmat%Lagrange(id_lagrange)

              call getTiedStiffness_Slag(contact%states(j), contact%master(ctsurf), k, stiffness, &
                contact%smoothing)
              ! Assemble contact stiffness matrix of contact pair into global stiffness matrix
              call hecmw_mat_ass_contactlag(nnode, ndLocal, id_lagrange, 0.d0, stiffness, hecMAT)
            enddo

          else if( ctAlgo == kcaALagrange ) then
            call getTiedStiffness_Alag(contact%states(j), contact%master(ctsurf), &
              contact%nPenalty * contact_penalty_scale(contact, j), stiffness, force)

            ! Assemble contact stiffness matrix into global stiffness matrix
            call hecmw_mat_ass_elem(hecMAT, nnode+1, ndLocal, stiffness)

          end if

        endif

      else if( is_damping_active_flag ) then
        call getDampingStiffness(contact%states(j), contact%master(ctsurf), &
          contact%damp_alpha * contact%refStiff, contact%damp_gact, &
          stiffness, smoothing_type=contact%smoothing)

        ! Assemble full damping stiffness for slave+master contact element
        call hecmw_mat_ass_elem(hecMAT, nnode+1, ndLocal, stiffness)

      endif

    enddo

  end subroutine calcu_contact_stiffness_NodeSurf

  subroutine calcu_contact_stiffness_SurfSurf( ctAlgo, contact, coord, disp, ddisp, hecMAT )
    integer(kind=kint), intent(in)             :: ctAlgo          !< contact analysis algorithm
    type(tContact), intent(inout)              :: contact         !< contact info
    real(kind=kreal), intent(in)               :: coord(:)        !< mesh coordinate
    real(kind=kreal), intent(in)               :: disp(:)         !< displacement
    real(kind=kreal), intent(in)               :: ddisp(:)        !< displacement increment (NR)
    type(hecmwST_matrix), intent(inout)        :: hecMAT          !< type hecmwST_matrix

    integer(kind=kint) :: i, g, a, nnode_m, nnode_s, n_lam, ndof, unique_count, ctsurf
    integer(kind=kint) :: ndLocal(l_max_surface_node+1)
    integer(kind=kint) :: maplist(MAX_N_INTP), master_idxs(MAX_N_INTP)
    real(kind=kreal),   allocatable :: stiff_n(:,:,:,:), stiff_t(:,:,:,:)
    logical,            allocatable :: active_n(:,:), active_t(:,:)

    do i = 1, size(contact%slave_surf)
      if( contact%slave_surf(i)%state == CONTACTFREE ) cycle
      if( ctAlgo /= kcaALagrange ) cycle

      call get_unique_map( contact%slave_surf(i), maplist, master_idxs, unique_count )
      nnode_s = size(contact%slave_surf(i)%nodes)
      n_lam = contact%slave_surf(i)%n_lam_node
      nnode_m = 0
      do g = 1, unique_count
        nnode_m = max(nnode_m, size(contact%master(master_idxs(g))%nodes))
      enddo
      ndof = 3*(nnode_s+nnode_m)
      allocate(stiff_n(ndof,ndof,n_lam,unique_count), active_n(n_lam,unique_count))

      ! Element level: one stiffness block per (multiplier node a, master group g) constraint.
      if( contact%fcoeff /= 0.d0 ) then
        allocate(stiff_t(ndof,ndof,n_lam,unique_count), active_t(n_lam,unique_count))
        call getContactStiffness_Alag_SurfSurf( contact%slave_surf(i), contact%master, coord, disp, ddisp, &
          contact%nPenalty * contact_penalty_scale(contact), contact%tPenalty * contact_penalty_scale(contact), contact%fcoeff, &
          contact%symmetric, contact%eps_fric_band, unique_count, maplist, master_idxs, &
          stiff_n, active_n, stiff_t, active_t )
      else
        call getContactStiffness_Alag_SurfSurf( contact%slave_surf(i), contact%master, coord, disp, ddisp, &
          contact%nPenalty * contact_penalty_scale(contact), contact%tPenalty * contact_penalty_scale(contact), contact%fcoeff, &
          contact%symmetric, contact%eps_fric_band, unique_count, maplist, master_idxs, &
          stiff_n, active_n )
      endif

      ! ===== Normal stiffness =====
      do g = 1, unique_count
        ctsurf = master_idxs(g)
        nnode_m = size(contact%master(ctsurf)%nodes)
        ndLocal(1:nnode_s) = contact%slave_surf(i)%nodes(1:nnode_s)
        ndLocal(nnode_s+1:nnode_s+nnode_m) = contact%master(ctsurf)%nodes(1:nnode_m)
        do a = 1, n_lam
          if( .not. active_n(a,g) ) cycle
          call hecmw_mat_ass_elem(hecMAT, nnode_s+nnode_m, ndLocal, stiff_n(:,:,a,g))
        enddo
      enddo

      ! ===== Friction consistent tangent, assembled in a second pass =====
      if( contact%fcoeff /= 0.d0 ) then
        do g = 1, unique_count
          ctsurf = master_idxs(g)
          nnode_m = size(contact%master(ctsurf)%nodes)
          ndLocal(1:nnode_s) = contact%slave_surf(i)%nodes(1:nnode_s)
          ndLocal(nnode_s+1:nnode_s+nnode_m) = contact%master(ctsurf)%nodes(1:nnode_m)
          do a = 1, n_lam
            if( .not. active_t(a,g) ) cycle
            call hecmw_mat_ass_elem(hecMAT, nnode_s+nnode_m, ndLocal, stiff_t(:,:,a,g))
          enddo
        enddo
        deallocate(stiff_t, active_t)
      endif

      deallocate(stiff_n, active_n)
    enddo

  end subroutine calcu_contact_stiffness_SurfSurf

  !>\brief This subroutine calculates contact nodal force for each contact pair
  !! and assembles it into contact matrix and/or force arrays.
  !! When purpose == kctForResidual, forces are assembled into hecMAT%B.
  !! When purpose == kctForOutput, forces are stored in CONT_NFORCE/CONT_FRIC using multiplier only (no penalty).
  subroutine calcu_contact_ndforce_NodeSurf( purpose, ctAlgo, contact, coord, disp, ddisp, &
    hecMAT, CONT_NFORCE, CONT_FRIC )
    integer(kind=kint), intent(in)       :: purpose         !< kctForResidual or kctForOutput
    integer(kind=kint), intent(in)       :: ctAlgo          !< contact analysis algorithm
    type( tContact ), intent(inout)      :: contact         !< contact info
    real(kind=kreal), intent(in)         :: coord(:)        !< mesh coordinate
    real(kind=kreal), intent(in)         :: disp(:)         !< disp till current step
    real(kind=kreal), intent(in)         :: ddisp(:)        !< disp till current substep
    type(hecmwST_matrix), intent(inout)  :: hecMAT          !< type hecmwST_matrix
    real(kind=kreal), pointer            :: CONT_NFORCE(:)  !< contact normal force
    real(kind=kreal), pointer            :: CONT_FRIC(:)    !< contact friction force

    integer(kind=kint) :: ctsurf, nnode, ndLocal(21)
    integer(kind=kint) :: j, k, algtype, id_lagrange
    real(kind=kreal)   :: ndCoord(21*3)
    real(kind=kreal)   :: ndu(21*3), ndDu(21*3)
    real(kind=kreal)   :: lagrange
    real(kind=kreal)   :: ctNForce(21*3+1)
    real(kind=kreal)   :: ctTForce(21*3+1)
    real(kind=kreal)   :: mu_n, mu_t
    logical            :: if_flag
    logical            :: is_contact_active_flag, is_damping_active_flag
    real(kind=kreal)   :: ctime, etime
    integer(kind=kint) :: if_type

    algtype = contact%algtype
    if_flag = (contact%if_type /= 0)
    if(if_flag)then
      ctime = contact%ctime
      etime = contact%if_etime
      if_type = contact%if_type
    end if

    do j = 1, size(contact%slave)

      ! stick or sliding contact is active
      is_contact_active_flag = is_contact_active(contact%states(j)%state)
      ! damping is active (residual only)
      is_damping_active_flag = (purpose == kctForResidual) .and. &
        contact%states(j)%state == CONTACTNEAR .and. is_damping_enabled(contact)

      if( .not. is_contact_active_flag .and. .not. is_damping_active_flag ) cycle

      ctsurf = contact%states(j)%surface
      nnode = size(contact%master(ctsurf)%nodes)
      ndLocal(1) = contact%slave(j)
      ndLocal(2:nnode+1) = contact%master(ctsurf)%nodes(1:nnode)
      do k = 1, nnode+1
        ndDu((k-1)*3+1:(k-1)*3+3) = ddisp((ndLocal(k)-1)*3+1:(ndLocal(k)-1)*3+3)
        ndu((k-1)*3+1:(k-1)*3+3) = disp((ndLocal(k)-1)*3+1:(ndLocal(k)-1)*3+3) + ndDu((k-1)*3+1:(k-1)*3+3)
        ndCoord((k-1)*3+1:(k-1)*3+3) = coord((ndLocal(k)-1)*3+1:(ndLocal(k)-1)*3+3) + ndu((k-1)*3+1:(k-1)*3+3)
      enddo

      if( is_contact_active_flag ) then

        if(if_flag) call set_shrink_factor(ctime, contact%states(j), etime, if_type)

        ! --- Determine penalty parameters: zero for output (multiplier-only)
        if( ctAlgo == kcaALagrange .and. purpose == kctForOutput ) then
          mu_n = 0.0d0
          mu_t = 0.0d0
        else
          mu_n = contact%nPenalty * contact_penalty_scale(contact, j)
          mu_t = contact%tPenalty * contact_penalty_scale(contact, j)
        endif

        if( algtype == CONTACTSSLID .or. algtype == CONTACTFSLID ) then
          ! Obtain contact nodal force vector of contact pair
          if(if_flag) call get_shrink_elemact_surf(contact%states(j),ndCoord, nnode)

          if( ctAlgo == kcaSLagrange ) then
            id_lagrange = contact%states(j)%id_lagrange
            lagrange = hecMAT%lagmat%Lagrange(id_lagrange)
            call getContactNodalForce_Slag(contact%states(j),contact%master(ctsurf),ndCoord,ndDu,    &
              contact%tPenalty * contact_penalty_scale(contact, j),contact%fcoeff,lagrange,ctNForce,ctTForce, &
              .true.,contact%smoothing)

          else if( ctAlgo == kcaALagrange ) then
            id_lagrange = 0
            call getContactNodalForce_Alag(contact%states(j),contact%master(ctsurf),ndCoord,ndDu,    &
              mu_n, mu_t, contact%fcoeff,contact%symmetric,ctNForce,ctTForce,contact%smoothing)

          end if

          ! Assemble contact force
          if( purpose == kctForResidual ) then
            call assemble_contact_force_residual(nnode,ndLocal,id_lagrange,ctNForce,ctTForce,hecMAT)
          else
            call assemble_contact_force_output(nnode,ndLocal,ctNForce,ctTForce,CONT_NFORCE,CONT_FRIC)
          endif

        else if( algtype == CONTACTTIED ) then

          if( ctAlgo == kcaSLagrange ) then
            do k=1,3
              id_lagrange = contact%states(j)%id_lagrange + k - 1
              lagrange = hecMAT%lagmat%Lagrange(id_lagrange)
              contact%states(j)%multiplier(k) = lagrange

              call getTiedNodalForce_Slag(contact%states(j),contact%master(ctsurf),k,ndu, &
              &  lagrange,ctNForce,ctTForce,contact%smoothing)
              if( purpose == kctForResidual ) then
                call assemble_contact_force_residual(nnode,ndLocal,id_lagrange,ctNForce,ctTForce,hecMAT)
              else
                call assemble_contact_force_output(nnode,ndLocal,ctNForce,ctTForce,CONT_NFORCE,CONT_FRIC)
              endif
            end do

          else if( ctAlgo == kcaALagrange ) then
            id_lagrange = 0
            call getTiedNodalForce_Alag(contact%states(j),contact%master(ctsurf),ndu,    &
              mu_n, ctNForce,ctTForce)
            if( purpose == kctForResidual ) then
              call assemble_contact_force_residual(nnode,ndLocal,id_lagrange,ctNForce,ctTForce,hecMAT)
            else
              call assemble_contact_force_output(nnode,ndLocal,ctNForce,ctTForce,CONT_NFORCE,CONT_FRIC)
            endif

          end if

        endif

      else if( is_damping_active_flag ) then

        call getDampingNodalForce(contact%states(j), contact%master(ctsurf), ndDu, &
          contact%damp_alpha * contact%refStiff, contact%damp_gact, &
          ctNForce, ctTForce, smoothing_type=contact%smoothing)

        ! Assemble damping force for slave+master contact element
        call assemble_contact_force_residual(nnode,ndLocal,0,ctNForce,ctTForce,hecMAT)

      endif

    enddo

  end subroutine calcu_contact_ndforce_NodeSurf

  !> \brief Compute contact nodal normal force for output from the stored contact
  !! multiplier, for the explicit dynamic method.
  !!
  !! Explicit counterpart of the kctForOutput path of calcu_contact_ndforce_NodeSurf.
  !! The forward-increment Lagrange corrector stores the converged contact normal
  !! force in states(:)%multiplier(1) but has no Lagrange matrix, so the multiplier
  !! is taken directly from the contact state instead of hecMAT%lagmat%Lagrange. The same
  !! element routine (getContactNodalForce_Slag) and assembly (assemble_contact_force_output)
  !! as the implicit/static output path are reused, so CONT_NFORCE is produced identically.
  !! The explicit corrector stores the converged tangential force in
  !! states(:)%tangentForce_final; distribute it with the same relative-displacement
  !! mapping used by the implicit formulation.
  subroutine calcu_contact_ndforce_exp( contact, coord, disp, ddisp, CONT_NFORCE, CONT_FRIC )
    type( tContact ), intent(inout)      :: contact         !< contact info
    real(kind=kreal), intent(in)         :: coord(:)        !< mesh coordinate
    real(kind=kreal), intent(in)         :: disp(:)         !< disp till current step
    real(kind=kreal), intent(in)         :: ddisp(:)        !< disp increment of current substep
    real(kind=kreal), pointer            :: CONT_NFORCE(:)  !< contact normal force (output)
    real(kind=kreal), pointer            :: CONT_FRIC(:)    !< contact friction force (output)

    integer(kind=kint) :: ctsurf, nnode, ndLocal(21), j, k
    real(kind=kreal)   :: ndCoord(21*3), ndu(21*3), ndDu(21*3)
    real(kind=kreal)   :: ctNForce(21*3+1), ctTForce(21*3+1)
    real(kind=kreal)   :: Tm(3,3*(l_max_surface_node+1)), Tt(3,3*(l_max_surface_node+1))

    do j = 1, size(contact%slave)
      if( .not. is_contact_active(contact%states(j)%state) ) cycle

      ctsurf = contact%states(j)%surface
      nnode = size(contact%master(ctsurf)%nodes)
      ndLocal(1) = contact%slave(j)
      ndLocal(2:nnode+1) = contact%master(ctsurf)%nodes(1:nnode)
      do k = 1, nnode+1
        ndDu((k-1)*3+1:(k-1)*3+3) = ddisp((ndLocal(k)-1)*3+1:(ndLocal(k)-1)*3+3)
        ndu((k-1)*3+1:(k-1)*3+3) = disp((ndLocal(k)-1)*3+1:(ndLocal(k)-1)*3+3) + ndDu((k-1)*3+1:(k-1)*3+3)
        ndCoord((k-1)*3+1:(k-1)*3+3) = coord((ndLocal(k)-1)*3+1:(ndLocal(k)-1)*3+3) + ndu((k-1)*3+1:(k-1)*3+3)
      enddo

      call getContactNodalForce_Slag( contact%states(j), contact%master(ctsurf), ndCoord, ndDu, &
        0.d0, 0.d0, contact%states(j)%multiplier(1), ctNForce, ctTForce, .false., contact%smoothing )

      call computeTm_Tt( contact%states(j), contact%master(ctsurf), contact%fcoeff, &
        Tm, Tt, contact%smoothing )
      ctTForce(:) = 0.d0
      ctTForce(1:3*(nnode+1)) = -matmul(transpose(Tm(1:3,1:3*(nnode+1))), &
        contact%states(j)%tangentForce_final)

      call assemble_contact_force_output( nnode, ndLocal, ctNForce, ctTForce, CONT_NFORCE, CONT_FRIC )
    enddo

  end subroutine calcu_contact_ndforce_exp

  subroutine calcu_contact_ndforce_SurfSurf( purpose, ctAlgo, contact, coord, disp, ddisp, &
    hecMAT, CONT_NFORCE, CONT_FRIC )
    integer(kind=kint), intent(in)       :: purpose         !< kctForResidual or kctForOutput
    integer(kind=kint), intent(in)       :: ctAlgo          !< contact analysis algorithm
    type( tContact ), intent(inout)      :: contact         !< contact info
    real(kind=kreal), intent(in)         :: coord(:)        !< mesh coordinate
    real(kind=kreal), intent(in)         :: disp(:)         !< disp till current step
    real(kind=kreal), intent(in)         :: ddisp(:)        !< disp till current substep
    type(hecmwST_matrix), intent(inout)  :: hecMAT          !< type hecmwST_matrix
    real(kind=kreal), pointer            :: CONT_NFORCE(:)  !< contact normal force
    real(kind=kreal), pointer            :: CONT_FRIC(:)    !< contact friction force

    integer(kind=kint) :: i, g, a, j, nd, nnode_m, nnode_s, n_lam, ndof, unique_count, ctsurf
    integer(kind=kint) :: ndLocal(l_max_surface_node+1)
    integer(kind=kint) :: maplist(MAX_N_INTP), master_idxs(MAX_N_INTP)
    real(kind=kreal),   allocatable :: ctNForce(:,:,:), ctTForce(:,:,:)
    logical,            allocatable :: active_n(:,:), active_t(:,:)

    do i = 1, size(contact%slave_surf)
      if( contact%slave_surf(i)%state == CONTACTFREE ) cycle
      if( ctAlgo /= kcaALagrange ) cycle

      call get_unique_map( contact%slave_surf(i), maplist, master_idxs, unique_count )
      nnode_s = size(contact%slave_surf(i)%nodes)
      n_lam = contact%slave_surf(i)%n_lam_node
      nnode_m = 0
      do g = 1, unique_count
        nnode_m = max(nnode_m, size(contact%master(master_idxs(g))%nodes))
      enddo
      ndof = 3*(nnode_s+nnode_m)
      allocate(ctNForce(ndof,n_lam,unique_count), active_n(n_lam,unique_count))

      ! Element level: one force vector per (multiplier node a, master group g) constraint,
      ! already signed as the residual contribution.
      if( contact%fcoeff /= 0.d0 ) then
        allocate(ctTForce(ndof,n_lam,unique_count), active_t(n_lam,unique_count))
        call getContactNodalForce_Alag_SurfSurf( purpose, contact%slave_surf(i), contact%master, coord, disp, ddisp, &
          contact%nPenalty * contact_penalty_scale(contact), contact%tPenalty * contact_penalty_scale(contact), contact%fcoeff, &
          contact%symmetric, contact%eps_fric_band, unique_count, maplist, master_idxs, &
          ctNForce, active_n, ctTForce, active_t )
      else
        call getContactNodalForce_Alag_SurfSurf( purpose, contact%slave_surf(i), contact%master, coord, disp, ddisp, &
          contact%nPenalty * contact_penalty_scale(contact), contact%tPenalty * contact_penalty_scale(contact), contact%fcoeff, &
          contact%symmetric, contact%eps_fric_band, unique_count, maplist, master_idxs, &
          ctNForce, active_n )
      endif

      ! ===== Normal force =====
      do g = 1, unique_count
        ctsurf = master_idxs(g)
        nnode_m = size(contact%master(ctsurf)%nodes)
        ndLocal(1:nnode_s) = contact%slave_surf(i)%nodes(1:nnode_s)
        ndLocal(nnode_s+1:nnode_s+nnode_m) = contact%master(ctsurf)%nodes(1:nnode_m)
        do a = 1, n_lam
          if( .not. active_n(a,g) ) cycle
          do j = 1, nnode_s + nnode_m
            nd = ndLocal(j)
            if( purpose == kctForResidual ) then
              hecMAT%B(3*nd-2:3*nd) = hecMAT%B(3*nd-2:3*nd) + ctNForce(3*j-2:3*j,a,g)
            else if ( purpose == kctForOutput ) then
              CONT_NFORCE(3*nd-2:3*nd) = CONT_NFORCE(3*nd-2:3*nd) + ctNForce(3*j-2:3*j,a,g)
            end if
          enddo
        enddo
      enddo

      ! ===== Friction force, assembled in a second pass =====
      if( contact%fcoeff /= 0.d0 ) then
        do g = 1, unique_count
          ctsurf = master_idxs(g)
          nnode_m = size(contact%master(ctsurf)%nodes)
          ndLocal(1:nnode_s) = contact%slave_surf(i)%nodes(1:nnode_s)
          ndLocal(nnode_s+1:nnode_s+nnode_m) = contact%master(ctsurf)%nodes(1:nnode_m)
          do a = 1, n_lam
            if( .not. active_t(a,g) ) cycle
            do j = 1, nnode_s + nnode_m
              nd = ndLocal(j)
              if( purpose == kctForResidual ) then
                hecMAT%B(3*nd-2:3*nd) = hecMAT%B(3*nd-2:3*nd) + ctTForce(3*j-2:3*j,a,g)
              else if( purpose == kctForOutput ) then
                CONT_FRIC(3*nd-2:3*nd) = CONT_FRIC(3*nd-2:3*nd) + ctTForce(3*j-2:3*j,a,g)
              end if
            enddo
          enddo
        enddo
        deallocate(ctTForce, active_t)
      endif

      deallocate(ctNForce, active_n)
    enddo

  end subroutine calcu_contact_ndforce_SurfSurf

end module m_fstr_contact_assembly
