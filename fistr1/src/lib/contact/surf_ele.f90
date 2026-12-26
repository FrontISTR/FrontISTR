!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> \brief  This module manages surface elements in 3D
!>  It provides basic definition of surface elements (triangular and quadrilateral)
!!  and functions for fetching its neighborhood information
module mSurfElement
  use hecmw_util
  use elementInfo
  use m_utilities
  use bucket_search

  implicit none

  integer(kind=kint), parameter       :: l_max_surface_node =20
  integer(kind=kint), parameter       :: l_max_elem_node = 100
  integer(kind=kint), parameter       :: l_max_elem_surf = 6

  integer(kind=kint), parameter       :: N_NEIGHBOR_MAX_INIT = 8

  !> Structure to define surface group
  type tSurfElement
    integer(kind=kint)              :: eid                  !< elemental index(global)
    integer(kind=kint)              :: etype                !< type of surface element
    integer(kind=kint), pointer     :: nodes(:)=>null()     !< nodes index(global)
    integer(kind=kint)              :: n_neighbor           !< number of neighborhood tSurfElement
    integer(kind=kint)              :: n_neighbor_max       !< maximum size of neighbor(:)
    integer(kind=kint), pointer     :: neighbor(:)=>null()  !< index(global) of neighborhood tSurfElement
    real(kind=kreal)                :: reflen               !< reference length
    real(kind=kreal)                :: xavg(3)              !< current coordinate of element center
    real(kind=kreal)                :: dmax                 !< half length of edge of cube that include surf
    integer(kind=kint)              :: bktID                !< bucket ID
    real(kind=kreal), pointer       :: vertex_normals(:,:)=>null()  !< (3,nnode) unit normals for Nagata patch
    real(kind=kreal), pointer       :: intermediate_points(:,:)=>null()  !< (3,nnode) intermediate points for Nagata patch
  end type tSurfElement

  integer(kind=kint), parameter, private :: SURF_DEBUG = 0

contains

  !> Initializer
  subroutine initialize_surf( eid, etype, nsurf, surf )
    integer(kind=kint), intent(in)    :: eid    !< element ID
    integer(kind=kint), intent(in)    :: etype  !< element type
    integer(kind=kint), intent(in)    :: nsurf  !< surface ID
    type(tSurfElement), intent(inout) :: surf   !< surface element
    integer(kind=kint) :: i, n, outtype, nodes(100)
    surf%eid = eid

    if( nsurf > 0 ) then
      call getSubFace( etype, nsurf, outtype, nodes )
      surf%etype = outtype
      n=getNumberOfNodes( outtype )
    else !treat 3d master element as it is
      surf%etype = etype
      n=getNumberOfNodes( etype )
      do i=1,n
        nodes(i) = i
      enddo
    endif
    allocate( surf%nodes(n) )
    surf%nodes(1:n)=nodes(1:n)
    surf%n_neighbor = 0
    surf%n_neighbor_max = 0
    surf%reflen  = -1.d0
    surf%xavg(:) =  0.d0
    surf%dmax    = -1.d0
    surf%bktID   = -1
    allocate( surf%vertex_normals(3,n) )
    surf%vertex_normals(:,:) = 0.d0
  end subroutine

  !> Memory management subroutine
  subroutine finalize_surf( surf )
    type(tSurfElement), intent(inout) :: surf   !< surface element
    if( associated(surf%nodes) ) deallocate( surf%nodes )
    if( associated(surf%neighbor) ) deallocate( surf%neighbor )
    if( associated(surf%vertex_normals) ) deallocate( surf%vertex_normals )
    if( associated(surf%intermediate_points) ) deallocate( surf%intermediate_points )
  end subroutine

  !> Find neighboring surface elements
  subroutine find_surface_neighbor( surf, bktDB )
    type(tSurfElement), intent(inout) :: surf(:)   !< surface elements
    type(bucketDB), intent(in) :: bktDB            !< bucket info
    integer(kind=kint) :: i, j, ii,jj, nd1, nd2, nsurf
    integer(kind=kint) :: k, oldsize, newsize
    integer(kind=kint), pointer :: dumarray(:) => null()
    integer(kind=kint) :: bktID, ncand, js
    integer(kind=kint), allocatable :: indexSurf(:)
    if (SURF_DEBUG >= 1) write(0,*) 'DEBUG: find_surface_neighbor: start'

    nsurf = size(surf)

    !$omp parallel do default(none), &
      !$omp&private(i,ii,nd1,j,jj,nd2,oldsize,newsize,dumarray,k,bktID,ncand,indexSurf,js), &
      !$omp&shared(nsurf,surf,bktDB)
    do i=1,nsurf
      bktID = bucketDB_getBucketID(bktDB, surf(i)%xavg)
      ncand = bucketDB_getNumCand(bktDB, bktID)
      if (ncand == 0) cycle
      allocate(indexSurf(ncand))
      call bucketDB_getCand(bktDB, bktID, ncand, indexSurf)
      JLOOP: do js=1,ncand
        j = indexSurf(js)
        if( i==j ) cycle
        if( associated(surf(i)%neighbor) ) then
          if ( any( surf(i)%neighbor(1:surf(i)%n_neighbor)==j ) ) cycle
        endif
        do ii=1, size(surf(i)%nodes)
          nd1 = surf(i)%nodes(ii)
          do jj=1, size(surf(j)%nodes)
            nd2 = surf(j)%nodes(jj)
            if( nd1==nd2 ) then
              surf(i)%n_neighbor = surf(i)%n_neighbor+1

              if( .not. associated(surf(i)%neighbor) ) then
                allocate( surf(i)%neighbor(N_NEIGHBOR_MAX_INIT) )
                surf(i)%n_neighbor_max = N_NEIGHBOR_MAX_INIT
                surf(i)%neighbor(1) = j
              else if( surf(i)%n_neighbor > surf(i)%n_neighbor_max ) then
                oldsize = surf(i)%n_neighbor_max
                newsize = oldsize * 2
                dumarray => surf(i)%neighbor
                allocate( surf(i)%neighbor(newsize) )
                surf(i)%n_neighbor_max = newsize
                do k=1,oldsize
                  surf(i)%neighbor(k) = dumarray(k)
                enddo
                surf(i)%neighbor(oldsize+1) = j
                deallocate( dumarray )
              else
                surf(i)%neighbor(surf(i)%n_neighbor) = j
              endif

              cycle JLOOP
            endif
          enddo
        enddo
      enddo JLOOP
      deallocate(indexSurf)
    enddo
    !$omp end parallel do

    if (SURF_DEBUG >= 1) write(0,*) 'DEBUG: find_surface_neighbor: end'
  end subroutine

  !> Compute reference length of surface elements
  subroutine update_surface_reflen( surf, coord )
    type(tSurfElement), intent(inout) :: surf(:)   !< surface elements
    real(kind=kreal), intent(in)      :: coord(:)  !< current coordinate of all nodes
    real(kind=kreal) :: elem(3, l_max_surface_node), r0(2)
    integer(kind=kint) :: nn, i, j, iss
    !$omp parallel do default(none) private(j,nn,i,iss,elem,r0) shared(surf,coord)
    do j=1,size(surf)
      nn = size(surf(j)%nodes)
      do i=1,nn
        iss = surf(j)%nodes(i)
        elem(1:3,i) = coord(3*iss-2:3*iss)
      enddo
      call getElementCenter( surf(j)%etype, r0 )
      surf(j)%reflen = getReferenceLength( surf(j)%etype, nn, r0, elem )
    enddo
    !$omp end parallel do
  end subroutine update_surface_reflen

  !>  Update info of cubic box including surface elements
  subroutine update_surface_box_info( surf, currpos )
    type(tSurfElement), intent(inout) :: surf(:)    !< surface elements
    real(kind=kreal), intent(in) :: currpos(:)      !< current coordinate of all nodes
    integer(kind=kint) :: nn, i, j, iss
    real(kind=kreal) :: elem(3,l_max_surface_node),xmin(3), xmax(3), xsum(3), lx(3)
    !$omp parallel do default(none) private(i,nn,iss,elem,xmin,xmax,xsum,lx) shared(surf,currpos)
    do j=1, size(surf)
      nn = size(surf(j)%nodes)
      do i=1,nn
        iss = surf(j)%nodes(i)
        elem(1:3,i) = currpos(3*iss-2:3*iss)
      enddo
      do i=1,3
        xmin(i) = minval(elem(i,1:nn))
        xmax(i) = maxval(elem(i,1:nn))
        xsum(i) = sum(elem(i,1:nn))
      enddo
      surf(j)%xavg(:) = xsum(:) / nn
      lx(:) = xmax(:) - xmin(:)
      surf(j)%dmax = maxval(lx) * 0.5d0
    enddo
    !$omp end parallel do
  end subroutine update_surface_box_info

  !> Update bucket info for searching surface elements
  subroutine update_surface_bucket_info(surf, bktDB)
    type(tSurfElement), intent(inout) :: surf(:)   !< surface elements
    type(bucketDB), intent(inout) :: bktDB         !< bucket info
    real(kind=kreal) :: x_min(3), x_max(3), d_max
    integer(kind=kint) :: nsurf, i, j
    if (SURF_DEBUG >= 1) write(0,*) 'DEBUG: update_surface_bucket_info: start'
    nsurf = size(surf)
    if (nsurf == 0) return
    x_min(:) = surf(1)%xavg(:)
    x_max(:) = surf(1)%xavg(:)
    d_max = surf(1)%dmax*2.d0
    do i = 2, nsurf
      do j = 1, 3
        if (surf(i)%xavg(j) < x_min(j)) x_min(j) = surf(i)%xavg(j)
        if (surf(i)%xavg(j) > x_max(j)) x_max(j) = surf(i)%xavg(j)
        if (surf(i)%dmax > d_max) d_max = surf(i)%dmax
      enddo
    enddo
    do j = 1, 3
      x_min(j) = x_min(j) - d_max
      x_max(j) = x_max(j) + d_max
    enddo
    call bucketDB_setup(bktDB, x_min, x_max, d_max, nsurf)
    !$omp parallel do default(none) private(i) shared(nsurf,surf,bktDB)
    do i = 1, nsurf
      surf(i)%bktID = bucketDB_getBucketID(bktDB, surf(i)%xavg)
      call bucketDB_registerPre(bktDB, surf(i)%bktID)
    enddo
    !$omp end parallel do
    call bucketDB_allocate(bktDB)
    do i = 1, nsurf
      call bucketDB_register(bktDB, surf(i)%bktID, i)
    enddo
    if (SURF_DEBUG >= 1) write(0,*) 'DEBUG: update_surface_bucket_info: end'
  end subroutine update_surface_bucket_info

  !> Compute vertex normals for a single surface element (geometric calculation only)
  subroutine calc_surf_vertex_normals( surf, elem )
    use elementInfo, only: getVertexCoord, SurfaceNormal
    type(tSurfElement), intent(inout) :: surf       !< surface element
    real(kind=kreal), intent(in)      :: elem(3,*)  !< element coordinates
    
    integer(kind=kint) :: j, nn, etype
    real(kind=kreal) :: cnpos(2), normal(3)
    
    etype = surf%etype
    nn = size(surf%nodes)
    
    do j = 1, nn
      call getVertexCoord(etype, j, cnpos)
      normal = SurfaceNormal(etype, nn, cnpos, elem)
      normal = normal / dsqrt(dot_product(normal, normal))
      surf%vertex_normals(:, j) = normal
    enddo
    
  end subroutine calc_surf_vertex_normals

  !> Calculate vertex normals for all surface elements (geometric calculation only)
  subroutine calc_all_surf_vertex_normals( surf, currpos )
    type(tSurfElement), intent(inout) :: surf(:)    !< surface elements
    real(kind=kreal), intent(in)      :: currpos(:) !< current coordinate of all nodes
    
    integer(kind=kint) :: i, j, nn, iSS
    real(kind=kreal) :: elem(3, l_max_elem_node)
    
    !$omp parallel do default(none) private(i,j,nn,iSS,elem) shared(surf,currpos)
    do i = 1, size(surf)
      nn = size(surf(i)%nodes)
      do j = 1, nn
        iSS = surf(i)%nodes(j)
        elem(1:3, j) = currpos(3*iSS-2:3*iSS)
      enddo
      call calc_surf_vertex_normals(surf(i), elem(1:3,1:nn))
    enddo
    !$omp end parallel do

  end subroutine calc_all_surf_vertex_normals

  !> Area of the face sid of an element of type etype, divided equally among the nodes of the face.
  !> vect(i) is the share of the i-th node of the element, and 0 for the nodes not on the face.
  subroutine calc_nodalarea_surfelement( etype, ecoord, sid, vect )
    integer(kind=kint), intent(in)   :: etype
    real(kind=kreal), intent(in)     :: ecoord(:,:)
    integer(kind=kint), intent(in)   :: sid
    real(kind=kreal), intent(out)    :: vect(:)

    integer(kind=kint), parameter :: NDOF=3
    integer(kind=kint) :: nod(l_max_surface_node)
    integer(kind=kint) :: nsur, stype, ig0, i
    real(kind=kreal)   :: localcoord(2), normal(3), area, wg
    real(kind=kreal)   :: scoord(NDOF,l_max_surface_node), H(l_max_surface_node)

    vect(:) = 0.d0

    call getSubFace( etype, sid, stype, nod )
    nsur = getNumberOfNodes( stype )
    do i=1,nsur
      scoord(1:NDOF,i) = ecoord(1:NDOF,nod(i))
    end do

    area = 0.d0
    do ig0=1,NumOfQuadPoints( stype )
      call getQuadPoint( stype, ig0, localcoord(1:2) )
      call getShapeFunc( stype, localcoord(1:2), H(1:nsur) )

      wg=getWeight( stype, ig0 )
      ! normal = dx/dr_1 \times dx/dr_2
      normal(1:3) = SurfaceNormal( stype, nsur, localcoord(1:2), scoord(1:NDOF,1:nsur) )
      area = area + dsqrt(dot_product(normal,normal))*wg
    enddo
    area = area/dble(nsur)
    do i=1,nsur
      vect(nod(i)) = area
    end do

  end subroutine calc_nodalarea_surfelement

  !> Area of the second-order face sid of an element of type etype, shared among the corner nodes of the face:
  !> the integral of the first-order shape function of the corner, which is the sum of the shape function of the
  !> corner and half of those of the midside nodes next to it.
  !> vect(i) is the share of the i-th node of the element, and 0 for the midside nodes and the nodes not on the face.
  subroutine calc_cornerarea_surfelement( etype, ecoord, sid, vect )
    integer(kind=kint), intent(in)   :: etype
    real(kind=kreal), intent(in)     :: ecoord(:,:)
    integer(kind=kint), intent(in)   :: sid
    real(kind=kreal), intent(out)    :: vect(:)

    integer(kind=kint), parameter :: NDOF=3
    integer(kind=kint) :: nod(l_max_surface_node), edge(l_max_surface_node)
    integer(kind=kint) :: nsur, stype, ltype, ig0, i
    real(kind=kreal)   :: localcoord(2), normal(3), wg
    real(kind=kreal)   :: scoord(NDOF,l_max_surface_node), H(l_max_surface_node), area(l_max_surface_node)

    vect(:) = 0.d0

    call getSubFace( etype, sid, stype, nod )
    nsur = getNumberOfNodes( stype )
    do i=1,nsur
      scoord(1:NDOF,i) = ecoord(1:NDOF,nod(i))
    end do

    area(:) = 0.d0
    do ig0=1,NumOfQuadPoints( stype )
      call getQuadPoint( stype, ig0, localcoord(1:2) )
      call getShapeFunc( stype, localcoord(1:2), H(1:nsur) )

      wg=getWeight( stype, ig0 )
      ! normal = dx/dr_1 \times dx/dr_2
      normal(1:3) = SurfaceNormal( stype, nsur, localcoord(1:2), scoord(1:NDOF,1:nsur) )
      area(1:nsur) = area(1:nsur) + H(1:nsur)*dsqrt(dot_product(normal,normal))*wg
    enddo

    do i=1,getNumberOfSubface( stype )
      call getSubFace( stype, i, ltype, edge ) ! edge(1:2): corner nodes, edge(3): midside node
      vect(nod(edge(1))) = vect(nod(edge(1))) + area(edge(1)) + 0.5d0*area(edge(3))
      vect(nod(edge(2))) = vect(nod(edge(2))) + 0.5d0*area(edge(3))
    end do

  end subroutine calc_cornerarea_surfelement

  !> Whether a surface has midside nodes
  logical function is_second_order_surface( stype )
    integer(kind=kint), intent(in)   :: stype  !< type of surface element

    is_second_order_surface = ( stype == fe_tri6n .or. stype == fe_tri6nc .or. stype == fe_quad8n )
  end function is_second_order_surface

end module mSurfElement
