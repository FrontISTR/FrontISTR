!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> \brief Contact output vector processing (initialization, area calculation, parallel)
!>
!> This module provides:
!>   - Initialization of contact output vectors (CONT_NFORCE, CONT_FRIC, CONT_AREA, etc.)
!>   - Contact area and contact traction calculation
!>   - Parallel processing setup for contact values
module m_fstr_contact_output
  use hecmw
  use m_fstr
  use mContactDef
  use m_fstr_contact_geom
  implicit none

  !> CONT_STATE of the nodes that belong to no contact pair, until it is set to 0. It is smaller than any contact state,
  !! and differs from CONTACTNEAR (0).
  real(kind=kreal), parameter :: CONT_STATE_NONE = -1000.d0

  public :: initialize_contact_output_vectors
  public :: initialize_embed_vectors
  public :: setup_contact_elesurf_for_area
  public :: calc_contact_area
  public :: calc_contact_traction
  public :: fstr_setup_parancon_contactvalue
  public :: update_contact_state_vectors
  public :: update_mortar_contact_state
  public :: update_midside_contact_state

contains

  subroutine initialize_contact_output_vectors(fstrSOLID,hecMAT)
    type(fstr_solid)       :: fstrSOLID      !< type fstr_solid
    type(hecmwST_matrix)   :: hecMAT         !< type hecmwST_matrix

    if( .not. associated(fstrSOLID%CONT_NFORCE) ) then
      allocate( fstrSOLID%CONT_NFORCE(hecMAT%NP*3) )
      fstrSOLID%CONT_NFORCE(:) = 0.d0
    end if

    if( .not. associated(fstrSOLID%CONT_FRIC) ) then
      allocate( fstrSOLID%CONT_FRIC(hecMAT%NP*3) )
      fstrSOLID%CONT_FRIC(:) = 0.d0
    end if

    if( .not. associated(fstrSOLID%CONT_RELVEL) ) then
      allocate( fstrSOLID%CONT_RELVEL(hecMAT%NP*3) )
      fstrSOLID%CONT_RELVEL(:) = 0.d0
    end if

    if( .not. associated(fstrSOLID%CONT_STATE) ) then
      allocate( fstrSOLID%CONT_STATE(hecMAT%NP*1) )
      fstrSOLID%CONT_STATE(:) = 0.d0
    end if

    if( .not. associated(fstrSOLID%CONT_AREA) ) then
      allocate( fstrSOLID%CONT_AREA(hecMAT%NP) )
      fstrSOLID%CONT_AREA(:) = 0.d0
    end if

    if( .not. associated(fstrSOLID%CONT_NTRAC) ) then
      allocate( fstrSOLID%CONT_NTRAC(hecMAT%NP*3) )
      fstrSOLID%CONT_NTRAC(:) = 0.d0
    end if

    if( .not. associated(fstrSOLID%CONT_FTRAC) ) then
      allocate( fstrSOLID%CONT_FTRAC(hecMAT%NP*3) )
      fstrSOLID%CONT_FTRAC(:) = 0.d0
    end if

  end subroutine

  subroutine initialize_embed_vectors(fstrSOLID,hecMAT)
    type(fstr_solid)       :: fstrSOLID      !< type fstr_solid
    type(hecmwST_matrix)   :: hecMAT         !< type hecmwST_matrix

    if( .not. associated(fstrSOLID%EMBED_NFORCE) ) then
      allocate( fstrSOLID%EMBED_NFORCE(hecMAT%NP*3) )
      fstrSOLID%EMBED_NFORCE(:) = 0.d0
    end if
  end subroutine

  subroutine setup_contact_elesurf_for_area( hecMESH, fstrSOLID )
    type( hecmwST_local_mesh ), intent(in)       :: hecMESH       !< type mesh
    type(fstr_solid), intent(inout)              :: fstrSOLID     !< type fstr_solid

    integer(kind=kint) :: i, j, k, sgrp_id, iS, iE, eid, sid, n_cdsurfs
    logical, pointer :: cdef_surf(:,:)

    if( associated(fstrSOLID%CONT_SGRP_ID) ) deallocate(fstrSOLID%CONT_SGRP_ID)

    allocate(cdef_surf(l_max_elem_surf,hecMESH%n_elem))
    cdef_surf(:,:) = .false.

    ! label contact defined surfaces
    n_cdsurfs = 0
    do i=1, fstrSOLID%n_contacts
      !grpid = fstrSOLID%contacts(i)%group
      !if( .not. fstr_isContactActive( fstrSOLID, grpid, cstep ) ) then
      !  call clear_contact_state(fstrSOLID%contacts(i));  cycle
      !endif

      do k=1,2 !slave,master
        if( k==1 ) then !slave
          sgrp_id = fstrSOLID%contacts(i)%surf_id1_sgrp
        else if( k==2 ) then !master
          sgrp_id = fstrSOLID%contacts(i)%surf_id2
        end if

        if( sgrp_id <= 0 ) cycle

        iS = hecMESH%surf_group%grp_index(sgrp_id-1) + 1
        iE = hecMESH%surf_group%grp_index(sgrp_id  )
        do j=iS,iE
          eid = hecMESH%surf_group%grp_item(2*j-1)
          sid = hecMESH%surf_group%grp_item(2*j)
          ! only internal and boundary element should be added
          if( .not. cdef_surf(sid,eid) ) n_cdsurfs = n_cdsurfs + 1
          cdef_surf(sid,eid) = .true.
        enddo
      end do
    enddo

    !gather info of contact defined surfaces
    allocate(fstrSOLID%CONT_SGRP_ID(2*n_cdsurfs))
    n_cdsurfs = 0
    do i=1,hecMESH%n_elem
      do j=1,l_max_elem_surf
        if( cdef_surf(j,i) ) then
          n_cdsurfs = n_cdsurfs + 1
          fstrSOLID%CONT_SGRP_ID(2*n_cdsurfs-1) = i
          fstrSOLID%CONT_SGRP_ID(2*n_cdsurfs  ) = j
        endif
      end do
    end do
    deallocate(cdef_surf)

  end subroutine

  !> Contact area of each node (CONT_AREA). A first-order face is divided equally among its nodes. A second-order
  !> face is shared among its corner nodes, and a node that is a midside node of all its faces has no area.
  subroutine calc_contact_area( hecMESH, fstrSOLID, flag )
    type( hecmwST_local_mesh ), intent(in)       :: hecMESH       !< type mesh
    type(fstr_solid), intent(inout)              :: fstrSOLID     !< type fstr_solid
    integer(kind=kint), intent(in)               :: flag          !< set 1 if called in NR iteration

    integer(kind=kint), parameter :: NDOF=3
    integer(kind=kint) :: i, isuf, icel, sid, etype, stype, nn, iS, idx
    integer(kind=kint) :: ndlocal(l_max_elem_node), nod(l_max_surface_node)
    real(kind=kreal), allocatable :: coord(:)
    real(kind=kreal)   :: ecoord(NDOF,l_max_elem_node), vect(l_max_elem_node)

    fstrSOLID%CONT_AREA(:) = 0.d0

    if( .not. associated(fstrSOLID%CONT_SGRP_ID) ) return

    allocate(coord(NDOF*hecMESH%n_node))
    do i=1,NDOF*hecMESH%n_node
      coord(i) = hecMESH%node(i)+fstrSOLID%unode(i)
    end do
    if( flag == 1 ) then
      do i=1,NDOF*hecMESH%n_node
        coord(i) = coord(i)+fstrSOLID%dunode(i)
      end do
    end if

    do isuf=1,size(fstrSOLID%CONT_SGRP_ID)/2
      icel = fstrSOLID%CONT_SGRP_ID(2*isuf-1)
      sid  = fstrSOLID%CONT_SGRP_ID(2*isuf  )

      etype = hecMESH%elem_type(icel)
      nn = hecmw_get_max_node(etype)
      iS = hecMESH%elem_node_index(icel-1)
      ndlocal(1:nn) = hecMESH%elem_node_item (iS+1:iS+nn)

      do i=1,nn
        idx = NDOF*(ndlocal(i)-1)
        ecoord(1:NDOF,i) = coord(idx+1:idx+NDOF)
      end do

      call getSubFace( etype, sid, stype, nod )
      if( is_second_order_surface( stype ) ) then
        call calc_cornerarea_surfelement( etype, ecoord, sid, vect )
      else
        call calc_nodalarea_surfelement( etype, ecoord, sid, vect )
      endif

      do i=1,nn
        idx = ndlocal(i)
        fstrSOLID%CONT_AREA(idx) = fstrSOLID%CONT_AREA(idx) + vect(i)
      end do

    end do

    deallocate(coord)
  end subroutine

  !> Contact traction of each node from the contact force, which must be summed over the ranks beforehand, and
  !> CONT_AREA. On a second-order face the nodal forces of a uniform pressure are not proportional to an area
  !> (zero at the corner nodes of a 6-node triangle), so the traction is the first-order distribution over the
  !> corner nodes: a corner node takes half of the force of the midside nodes next to it, and a midside node
  !> has the mean of its two corner nodes. trac is set on the internal nodes and is 0 on the others.
  subroutine calc_contact_traction( hecMESH, fstrSOLID, force, trac )
    type( hecmwST_local_mesh ), intent(in)       :: hecMESH       !< type mesh
    type(fstr_solid), intent(in)                 :: fstrSOLID     !< type fstr_solid
    real(kind=kreal), intent(in)                 :: force(:)      !< contact force of the nodes
    real(kind=kreal), intent(inout)              :: trac(:)       !< contact traction of the nodes

    integer(kind=kint) :: i, n_mid, nd, n1, n2
    integer(kind=kint), allocatable :: midside(:,:)
    real(kind=kreal), allocatable :: cforce(:)
    real(kind=kreal)   :: area

    trac(:) = 0.d0
    if( .not. associated(fstrSOLID%CONT_SGRP_ID) ) return

    call get_midside_nodes( hecMESH, fstrSOLID%CONT_SGRP_ID, n_mid, midside )

    allocate( cforce(size(force)) )
    cforce(:) = force(:)
    do i=1,n_mid
      nd = midside(1,i); n1 = midside(2,i); n2 = midside(3,i)
      cforce(3*n1-2:3*n1) = cforce(3*n1-2:3*n1) + 0.5d0*force(3*nd-2:3*nd)
      cforce(3*n2-2:3*n2) = cforce(3*n2-2:3*n2) + 0.5d0*force(3*nd-2:3*nd)
    end do

    do i=1,hecMESH%nn_internal
      area = fstrSOLID%CONT_AREA(i)
      if( area < 1.d-16 ) cycle
      trac(3*i-2:3*i) = cforce(3*i-2:3*i)/area
    end do
    deallocate( cforce )

    ! the corner nodes of an internal midside node can be external
    call hecmw_update_R( hecMESH, trac, hecMESH%n_node, 3 )
    do i=1,n_mid
      nd = midside(1,i); n1 = midside(2,i); n2 = midside(3,i)
      trac(3*nd-2:3*nd) = 0.5d0*( trac(3*n1-2:3*n1) + trac(3*n2-2:3*n2) )
    end do
    trac(3*hecMESH%nn_internal+1:) = 0.d0
  end subroutine

  !> Midside nodes of the second-order faces among the given ones, each listed once
  subroutine get_midside_nodes( hecMESH, surf, n_mid, midside )
    type( hecmwST_local_mesh ), intent(in)       :: hecMESH       !< type mesh
    integer(kind=kint), intent(in)               :: surf(:)       !< element and face numbers of the faces
    integer(kind=kint), intent(out)              :: n_mid         !< number of midside nodes
    integer(kind=kint), allocatable, intent(out) :: midside(:,:)  !< (1,:):midside node, (2:3,:):its two corner nodes

    integer(kind=kint) :: isuf, icel, stype, ltype, iS, i
    integer(kind=kint) :: nod(l_max_surface_node), edge(l_max_surface_node)
    logical, allocatable :: found(:)

    allocate( midside(3,4*(size(surf)/2)), found(hecMESH%n_node) )
    found(:) = .false.
    n_mid = 0
    do isuf=1,size(surf)/2
      icel = surf(2*isuf-1)
      call getSubFace( hecMESH%elem_type(icel), surf(2*isuf), stype, nod )
      if( .not. is_second_order_surface( stype ) ) cycle
      iS = hecMESH%elem_node_index(icel-1)
      do i=1,getNumberOfSubface( stype )
        call getSubFace( stype, i, ltype, edge ) ! edge(1:2): corner nodes, edge(3): midside node
        if( found(hecMESH%elem_node_item(iS+nod(edge(3)))) ) cycle
        found(hecMESH%elem_node_item(iS+nod(edge(3)))) = .true.
        n_mid = n_mid + 1
        midside(1,n_mid) = hecMESH%elem_node_item(iS+nod(edge(3)))
        midside(2,n_mid) = hecMESH%elem_node_item(iS+nod(edge(1)))
        midside(3,n_mid) = hecMESH%elem_node_item(iS+nod(edge(2)))
      end do
    end do
    deallocate( found )
  end subroutine

  subroutine fstr_setup_parancon_contactvalue(hecMESH,ndof,vec,vtype)
    use m_fstr
    implicit none
    type(hecmwST_local_mesh), intent(in)      :: hecMESH
    integer(kind=kint), intent(in)            :: ndof
    real(kind=kreal), pointer, intent(inout)  :: vec(:)
    integer(kind=kint), intent(in)            :: vtype !1:value, 2:state
    !
    integer(kind=kint) ::  i,N,i0,N_loc
    integer(kind=kint) :: offset, pid, lid
    integer(kind=kint), allocatable :: displs(:)
    real(kind=kreal), allocatable   :: vec_all(:)

    !
    N_loc = hecMESH%nn_internal
    allocate(displs(0:nprocs))
    displs(:) = 0
    displs(myrank+1) = N_loc
    call hecmw_allreduce_I(hecMESH, displs, nprocs+1, hecmw_sum)
    do i=1,nprocs
      displs(i) = displs(i-1) + displs(i)
    end do
    offset = displs(myrank)
    N = displs(nprocs)

    allocate(vec_all(ndof*N))

    if( vtype == 1 ) then
      vec_all(:) = 0.d0
      do i= 1, hecMESH%n_node
        pid = hecMESH%node_ID(i*2)
        lid = hecMESH%node_ID(i*2-1)
        i0 = (displs(pid) + (lid-1))*ndof
        vec_all(i0+1:i0+ndof) = vec((i-1)*ndof+1:i*ndof)
        vec((i-1)*ndof+1:i*ndof) = 0.d0
      enddo

      call hecmw_allreduce_R(hecMESH, vec_all, N*ndof, hecmw_sum)
      do i= 1, hecMESH%n_node
        pid = hecMESH%node_ID(i*2)
        lid = hecMESH%node_ID(i*2-1)
        i0 = (displs(pid) + (lid-1))*ndof
        if (dot_product(vec_all(i0+1:i0+ndof),vec_all(i0+1:i0+ndof)) == 0.d0) cycle
        vec((i-1)*ndof+1:i*ndof) = vec_all(i0+1:i0+ndof)
      enddo
      do i=1,ndof*N_loc
        vec(i) = vec_all(offset*ndof+i)
      end do
    else if( vtype == 2 ) then
      vec_all(:) = CONT_STATE_NONE
      do i= 1, hecMESH%n_node
        pid = hecMESH%node_ID(i*2)
        lid = hecMESH%node_ID(i*2-1)
        i0 = displs(pid) + lid
        vec_all(i0) = vec(i)
      enddo

      call hecmw_allreduce_R(hecMESH, vec_all, N, hecmw_max)
      do i= 1, hecMESH%n_node
        pid = hecMESH%node_ID(i*2)
        lid = hecMESH%node_ID(i*2-1)
        i0 = displs(pid) + lid
        vec(i) = vec_all(i0)
      enddo
    end if

    deallocate(displs,vec_all)
  end subroutine

  !> Update contact state output vectors (CONT_RELVEL, CONT_STATE)
  !! A node of several pairs or slave segments has the largest of their states (SLIP > STICK > NEAR > FREE), which
  !! depends neither on their order nor on the partition.
  subroutine update_contact_state_vectors( contact, dt, relvel_vec, state_vec )
    type( tContact ), intent(in)      :: contact        !< contact info
    real(kind=kreal), intent(in)      :: dt             !< time increment
    real(kind=kreal), intent(inout)   :: relvel_vec(:) !< relative velocity vector
    real(kind=kreal), intent(inout)   :: state_vec(:)  !< contact state vector

    integer(kind=kint)  :: i, j, slave

    if( contact%method == CONTACTS2S ) then
      ! MORTAR=YES: the contact state lives per integration point in slave_surf
      ! (contact%slave is unused). Aggregate each segment's state onto its slave nodes
      ! for nodal output, using the same convention as the NODE-SURF path (free nodes
      ! show CONTACTFREE, active nodes show CONTACTSTICK/SLIP).
      do i = 1, size(contact%slave_surf)
        do j = 1, size(contact%slave_surf(i)%nodes)
          slave = contact%slave_surf(i)%nodes(j)
          state_vec(slave) = max( state_vec(slave), dble(contact%slave_surf(i)%state) )
        enddo
      enddo
      return
    endif

    do i= 1, size(contact%slave)
      slave = contact%slave(i)
      state_vec(slave) = max( state_vec(slave), dble(contact%states(i)%state) )

      if( is_contact_free(contact%states(i)%state) ) cycle   ! not in contact or near
      if( dt < 1.d-16 ) cycle ! too small delta t
      relvel_vec(3*slave-2:3*slave) = contact%states(i)%reldisp(1:3)/dt
    enddo

  end subroutine update_contact_state_vectors

  !> Make the contact state of a SURF-SURF (MORTAR=YES) pair consistent with the contact force of the output.
  !! update_contact_state_vectors aggregates each segment's state onto its slave nodes, so a node whose multiplier has
  !! already relaxed can still be shown as in contact, and the segment state cannot distinguish stick from slip. For
  !! every slave node that carries a nonzero force, take the state from that node's converged friction state (slip if
  !! any master rank of any segment slipped, else stick); nodes with round-off-zero force keep the scanned state (FREE
  !! right after separation). Limited to the slave nodes that hold a multiplier (the corner nodes): the midside nodes of
  !! a second-order face have no friction state, and nforce_vec is also written on master nodes and by the NODE-SURF
  !! path. nforce_vec must be summed over the ranks beforehand; state_vec is of the segments of this rank.
  subroutine update_mortar_contact_state( contact, nforce_vec, state_vec )
    type( tContact ), intent(in)      :: contact        !< contact info
    real(kind=kreal), intent(in)      :: nforce_vec(:)  !< contact normal force vector
    real(kind=kreal), intent(inout)   :: state_vec(:)   !< contact state vector

    ! Force threshold (|F|^2) below which an output contact force counts as zero.
    real(kind=kreal), parameter :: cont_force_eps2 = 1.d-40
    integer(kind=kint)  :: i, j, slave, state

    if( contact%method /= CONTACTS2S ) return
    do i = 1, size(contact%slave_surf)
      do j = 1, contact%slave_surf(i)%n_lam_node
        slave = contact%slave_surf(i)%nodes(j)
        if( sum( nforce_vec(3*slave-2:3*slave)**2 ) <= cont_force_eps2 ) cycle
        state = CONTACTSTICK
        if( any( contact%slave_surf(i)%lam_work_fstate(j,1:contact%slave_surf(i)%lam_work_n) == CONTACTSLIP ) ) &
        &  state = CONTACTSLIP
        state_vec(slave) = max( state_vec(slave), dble(state) )
      enddo
    enddo

  end subroutine update_mortar_contact_state

  !> Contact state of the midside nodes of the second-order slave faces of the SURF-SURF pairs, which carry no
  !> multiplier: the larger of the states of the two corner nodes. A midside node is then in contact when one of
  !> them is, as its contact traction is their mean. CONT_STATE must be gathered over the ranks beforehand.
  subroutine update_midside_contact_state( hecMESH, fstrSOLID )
    type( hecmwST_local_mesh ), intent(in) :: hecMESH    !< type mesh
    type(fstr_solid), intent(inout)        :: fstrSOLID  !< type fstr_solid

    integer(kind=kint) :: i, j, sgrp_id, iS, iE, n_mid
    integer(kind=kint), allocatable :: midside(:,:)

    do i = 1, fstrSOLID%n_contacts
      if( fstrSOLID%contacts(i)%method /= CONTACTS2S ) cycle
      sgrp_id = fstrSOLID%contacts(i)%surf_id1_sgrp
      iS = hecMESH%surf_group%grp_index(sgrp_id-1) + 1
      iE = hecMESH%surf_group%grp_index(sgrp_id  )
      call get_midside_nodes( hecMESH, hecMESH%surf_group%grp_item(2*iS-1:2*iE), n_mid, midside )
      do j = 1, n_mid
        fstrSOLID%CONT_STATE(midside(1,j)) = maxval( fstrSOLID%CONT_STATE(midside(2:3,j)) )
      enddo
    enddo

  end subroutine update_midside_contact_state

end module m_fstr_contact_output
