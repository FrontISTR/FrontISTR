!-------------------------------------------------------------------------------
! Copyright (c) 2026 FrontISTR Commons
! This software is released under the MIT License, see License.txt
!-------------------------------------------------------------------------------
module m_fstr_fe2_micro
  use, intrinsic :: ieee_arithmetic
  use hecmw_util, only: kint, kreal
  use mEvpPower
  use m_fstr_fe2_linear
  implicit none
  private
  public :: fe2_micro_model, fe2_micro_state, fe2_micro_init, fe2_micro_finalize
  public :: fe2_micro_state_init, fe2_micro_evaluate
  public :: fe2_micro_discard_fields, fe2_micro_recover_fields
  public :: fe2_micro_pack_history, fe2_micro_history_summary
  public :: fe2_orthotropic_elastic

  type fe2_micro_model
    real(kind=kreal), allocatable :: coord(:,:)
    integer(kind=kint), allocatable :: conn(:,:), phase(:), pairs(:,:), element_id(:)
    type(tEvpPower), allocatable :: material(:)
    ! Engineering constants E1,E2,E3,nu12,nu13,nu23,G12,G13,G23 in cell axes.
    ! An unallocated array or an all-zero column selects the isotropic material.
    real(kind=kreal), allocatable :: orthotropic(:,:)
    real(kind=kreal), allocatable :: elastic_matrix(:,:,:)
    integer(kind=kint) :: anchor = 1, max_iter = 40, ndof = 0
    real(kind=kreal) :: tolerance = 1.0e-10_kreal, volume = 0.0_kreal
    real(kind=kreal), allocatable :: weight(:)
    ! Prepared geometry and independent node numbers; zero denotes the fixed class.
    real(kind=kreal), allocatable :: bmat(:,:,:)
    integer(kind=kint), allocatable :: reduced(:,:), node_map(:)
    ! Exact algorithmic-tangent reuse, shared only by this serial model context.
    real(kind=kreal), allocatable :: cached_c(:,:,:), cached_h(:,:)
    real(kind=kreal), allocatable :: cached_sensitivity(:,:)
    real(kind=kreal) :: cached_tangent(6,6) = 0.0_kreal
    logical :: tangent_ready = .false.
    type(fe2_linear_context) :: solver
    logical :: ready = .false.
  end type

  type fe2_micro_state
    real(kind=kreal), allocatable :: ep(:,:), p(:), z(:)
    real(kind=kreal), allocatable :: strain(:,:), stress(:,:), dissipation(:)
    integer(kind=kint) :: iterations = 0
    logical :: compact_history = .false.
  end type
contains
  subroutine fe2_orthotropic_elastic(parameters, stiffness, ok)
    real(kind=kreal), intent(in) :: parameters(9)
    real(kind=kreal), intent(out) :: stiffness(6,6)
    logical, intent(out) :: ok
    real(kind=kreal) :: root_e(3), correlation(3,3), factor(3,3), rhs(3), sol(3), pivot
    integer :: i, j, k
    ok = .false.
    stiffness = 0.0_kreal
    if (.not. all(ieee_is_finite(parameters))) return
    if (any(parameters(1:3) <= 0.0_kreal) .or. any(parameters(7:9) <= 0.0_kreal)) return
    root_e = sqrt(parameters(1:3))
    ! Scale the normal compliance by sqrt(Ei*Ej) before Cholesky. This tests
    ! positive definiteness without imposing a dimensional stiffness threshold.
    correlation = 0.0_kreal
    do i = 1, 3
      correlation(i,i) = 1.0_kreal
    enddo
    ! Every off-diagonal entry has magnitude below one. Compute in log space
    ! so an invalid extreme modulus ratio is rejected even with FPE trapping.
    do i = 2, 3
      do j = 1, i-1
        k = i+j+1
        if (parameters(k) == 0.0_kreal) cycle
        pivot = log(abs(parameters(k)))+log(root_e(i))-log(root_e(j))
        if (pivot >= 0.0_kreal) return
        correlation(i,j) = -sign(exp(pivot),parameters(k))
      enddo
    enddo
    factor = 0.0_kreal
    do i = 1, 3
      do j = 1, i
        pivot = correlation(i,j)-dot_product(factor(i,1:j-1),factor(j,1:j-1))
        if (i == j) then
          if (pivot <= 64.0_kreal*epsilon(1.0_kreal)) return
          factor(i,j) = sqrt(pivot)
        else
          factor(i,j) = pivot/factor(j,j)
        endif
      enddo
    enddo
    do k = 1, 3
      rhs = 0.0_kreal
      rhs(k) = 1.0_kreal
      do i = 1, 3
        rhs(i) = (rhs(i)-dot_product(factor(i,1:i-1),rhs(1:i-1)))/factor(i,i)
      enddo
      do i = 3, 1, -1
        sol(i) = (rhs(i)-dot_product(factor(i+1:3,i),sol(i+1:3)))/factor(i,i)
      enddo
      do i = 1, 3
        pivot = sol(i)*root_e(k)
        if (abs(pivot) > 1.0_kreal) then
          if (root_e(i) > huge(1.0_kreal)/abs(pivot)) return
        endif
        stiffness(i,k) = root_e(i)*pivot
      enddo
    enddo
    ! FrontISTR engineering Voigt order is 11,22,33,12,23,31.
    stiffness(4,4) = parameters(7)
    stiffness(5,5) = parameters(9)
    stiffness(6,6) = parameters(8)
    stiffness = 0.5_kreal*stiffness+0.5_kreal*transpose(stiffness)
    ok = all(ieee_is_finite(stiffness))
  end subroutine

  logical function orthotropic_phase(model, phase) result(enabled)
    type(fe2_micro_model), intent(in) :: model
    integer, intent(in) :: phase
    enabled = .false.
    if (allocated(model%orthotropic)) enabled = any(model%orthotropic(:,phase) /= 0.0_kreal)
  end function

  subroutine fe2_micro_init(model, ierr, message)
    type(fe2_micro_model), intent(inout) :: model
    integer(kind=kint), intent(out) :: ierr
    character(len=*), intent(out) :: message
    integer(kind=kint), allocatable :: parent(:), ids(:), expected_parent(:), boundary_edges(:,:)
    logical, allocatable :: used(:), on_boundary(:)
    integer(kind=8), allocatable :: edges(:)
    integer(kind=8) :: edge_key
    integer :: n, ne, i, j, e, g, a, r, root, anchor_root, nf, match, k, nb
    integer :: edge_count, edge_end, direction_sum, first, last
    real(kind=kreal) :: lower(2), upper(2), length(2), tol, delta(2), x(2,4), det
    real(kind=kreal) :: edge_vector(2), position(2), edge_length, cell_area
    real(kind=kreal) :: side_midpoint(2), projection, projection_min, projection_max
    logical :: ok
    call fe2_micro_finalize(model)
    ierr = 1
    message = 'FE2 micro: missing mesh or phase material arrays'
    if (.not. allocated(model%coord) .or. .not. allocated(model%conn)) return
    if (.not. allocated(model%phase) .or. .not. allocated(model%material)) return
    if (.not. allocated(model%pairs)) return
    message = 'FE2 micro: invalid mesh array dimensions'
    if (size(model%coord,1) /= 2 .or. size(model%conn,1) /= 4 .or. size(model%pairs,1) /= 2) return
    n = size(model%coord,2)
    ne = size(model%conn,2)
    if (n < 4 .or. ne < 1 .or. size(model%phase) /= ne .or. size(model%material) < 1) return
    if (allocated(model%element_id)) then
      if (size(model%element_id) /= ne) return
      if (any(model%element_id < 1)) return
    endif
    message = 'FE2 micro: invalid connectivity, phase index or anchor'
    if (any(model%conn < 1) .or. any(model%conn > n)) return
    if (any(model%phase < 1) .or. any(model%phase > size(model%material))) return
    if (any(model%pairs < 1) .or. any(model%pairs > n)) return
    if (model%anchor < 1 .or. model%anchor > n) return
    message = 'FE2 micro: invalid constitutive parameters'
    if (allocated(model%orthotropic)) then
      if (size(model%orthotropic,1) /= 9 .or. size(model%orthotropic,2) /= size(model%material)) return
      allocate(model%elastic_matrix(6,6,size(model%material)))
      model%elastic_matrix = 0.0_kreal
    endif
    do i = 1, size(model%material)
      if (orthotropic_phase(model,i)) then
        if (model%material(i)%rate /= 0.0_kreal) return
        call fe2_orthotropic_elastic(model%orthotropic(:,i),model%elastic_matrix(:,:,i),ok)
      else
        call evp_validate(model%material(i), ok)
      endif
      if (.not. ok) return
    enddo
    message = 'FE2 micro: invalid tolerances or nonfinite coordinates'
    if (.not. all(ieee_is_finite(model%coord))) return
    if (.not. ieee_is_finite(model%tolerance)) return
    if (model%tolerance <= 0.0_kreal .or. model%tolerance >= 1.0_kreal .or. model%max_iter < 1) return
    lower = minval(model%coord,dim=2)
    upper = maxval(model%coord,dim=2)
    length = upper-lower
    message = 'FE2 micro: zero cell dimension'
    if (any(length <= 0.0_kreal)) return
    tol = max(1.0e-10_kreal*maxval(length), 64.0_kreal*epsilon(1.0_kreal)*maxval(abs(model%coord)))
    message = 'FE2 micro: cell dimensions cannot be resolved at the supplied coordinate precision'
    if (minval(length) <= 100.0_kreal*tol) return
    allocate(parent(n), ids(n),expected_parent(n))
    parent = [(i,i=1,n)]
    message = 'FE2 micro: pairs must connect distinct nodes on periodic cell edges'
    do i = 1, size(model%pairs,2)
      a = model%pairs(1,i)
      j = model%pairs(2,i)
      delta = model%coord(:,a)-model%coord(:,j)
      if (maxval(abs(delta)) <= tol) return
      root = representative(parent,a)
      r = representative(parent,j)
      parent(root) = r
    enddo
    do i = 1, n
      parent(i) = representative(parent,i)
    enddo
    ! Validate a connected, conforming, nonoverlapping full-cell topology. Interior
    ! edges must occur twice with opposite orientations. Exterior edges must lie
    ! on the convex cell boundary, permitting rectangular, skew, and hexagonal
    ! lattice cells while still rejecting holes and disconnected duplicate nodes.
    allocate(used(n),edges(4*ne),boundary_edges(2,4*ne),on_boundary(n))
    used = .false.
    on_boundary = .false.
    nb = 0
    cell_area = 0.0_kreal
    ids = [(i,i=1,n)]
    message = 'FE2 micro: repeated node, unused node, hole, or nonconforming mesh topology'
    do e = 1, ne
      do i = 1, 4
        a = model%conn(i,e)
        j = model%conn(mod(i,4)+1,e)
        if (a == j) return
        used(a) = .true.
        first = min(a,j)
        last = max(a,j)
        edge_key = int(first-1,8)*int(n,8)+last
        edges(4*(e-1)+i) = 2_8*edge_key
        if (a < j) edges(4*(e-1)+i) = edges(4*(e-1)+i)+1_8
        root = representative(ids,a)
        r = representative(ids,j)
        ids(root) = r
      enddo
    enddo
    if (.not. all(used)) return
    do i = 1, size(model%pairs,2)
      root = representative(ids,model%pairs(1,i))
      r = representative(ids,model%pairs(2,i))
      ids(root) = r
    enddo
    root = representative(ids,1)
    do i = 2, n
      if (representative(ids,i) /= root) return
    enddo
    call sort_edge_keys(edges)
    i = 1
    do while (i <= size(edges))
      edge_key = edges(i)/2_8
      edge_end = i
      direction_sum = 0
      do while (edge_end <= size(edges))
        if (edges(edge_end)/2_8 /= edge_key) exit
        direction_sum = direction_sum+2*int(mod(edges(edge_end),2_8))-1
        edge_end = edge_end+1
      enddo
      edge_count = edge_end-i
      if (edge_count > 2) return
      if (edge_count == 2 .and. direction_sum /= 0) return
      if (edge_count == 1) then
        a = int((edge_key-1)/int(n,8))+1
        j = int(mod(edge_key-1,int(n,8)))+1
        if (direction_sum < 0) then
          k = a
          a = j
          j = k
        endif
        edge_vector = model%coord(:,j)-model%coord(:,a)
        edge_length = sqrt(sum(edge_vector**2))
        if (edge_length <= tol) return
        ! For a counterclockwise convex boundary every mesh node is on the
        ! left of this oriented edge. Normalize by edge length for a geometric
        ! tolerance that is independent of coordinate units.
        edge_vector = edge_vector/edge_length
        do k = 1, n
          position = model%coord(:,k)-model%coord(:,a)
          if (edge_vector(1)*position(2)-edge_vector(2)*position(1) < -tol) return
        enddo
        nb = nb+1
        boundary_edges(:,nb) = [a,j]
        on_boundary(a) = .true.
        on_boundary(j) = .true.
        position = model%coord(:,a)-lower
        delta = model%coord(:,j)-lower
        cell_area = cell_area+0.5_kreal*(position(1)*delta(2)-position(2)*delta(1))
      endif
      i = edge_end
    enddo
    ! Infer the geometric periodic classes independently of the supplied pairs.
    ! The translation is between opposite complete straight sides, determined
    ! from their midpoints; matching individual equal-length segments alone
    ! would accept shifted or overconstrained boundary maps. Convex translational
    ! lattice cells (parallelograms and centrally symmetric hexagons) have a
    ! common center, here obtained from the bounding-box midpoint.
    message = 'FE2 micro: periodic map is incomplete or opposite edges do not match'
    if (nb < 4 .or. cell_area <= 0.0_kreal) return
    do i = 1, size(model%pairs,2)
      if (.not. all(on_boundary(model%pairs(:,i)))) return
    enddo
    expected_parent = [(i,i=1,n)]
    do i = 1, nb
      a = boundary_edges(1,i)
      j = boundary_edges(2,i)
      edge_vector = model%coord(:,j)-model%coord(:,a)
      edge_vector = edge_vector/sqrt(sum(edge_vector**2))
      projection_min = 0.0_kreal
      projection_max = 0.0_kreal
      do k = 1, n
        if (.not. on_boundary(k)) cycle
        position = model%coord(:,k)-model%coord(:,a)
        if (abs(edge_vector(1)*position(2)-edge_vector(2)*position(1)) > tol) cycle
        projection = dot_product(edge_vector,position)
        projection_min = min(projection_min,projection)
        projection_max = max(projection_max,projection)
      enddo
      side_midpoint = model%coord(:,a)+0.5_kreal*(projection_min+projection_max)*edge_vector
      delta = 2.0_kreal*(0.5_kreal*length-(side_midpoint-lower))
      match = 0
      do k = 1, nb
        if (k == i) cycle
        e = boundary_edges(1,k)
        g = boundary_edges(2,k)
        if (maxval(abs(model%coord(:,g)-model%coord(:,a)-delta)) > tol) cycle
        if (maxval(abs(model%coord(:,e)-model%coord(:,j)-delta)) > tol) cycle
        match = match+1
        root = representative(expected_parent,a)
        r = representative(expected_parent,g)
        expected_parent(root) = r
        root = representative(expected_parent,j)
        r = representative(expected_parent,e)
        expected_parent(root) = r
      enddo
      if (match /= 1) return
    enddo
    do i = 1, n
      expected_parent(i) = representative(expected_parent,i)
    enddo
    do i = 1, size(model%pairs,2)
      if (expected_parent(model%pairs(1,i)) /= expected_parent(model%pairs(2,i))) return
    enddo
    ids = 0
    do i = 1, n
      if (.not. on_boundary(i)) cycle
      r = expected_parent(i)
      if (ids(r) == 0) ids(r) = parent(i)
      if (ids(r) /= parent(i)) return
    enddo
    allocate(model%node_map(n),model%reduced(4,ne),model%bmat(6,12,4*ne),model%weight(4*ne))
    ids = 0
    nf = 0
    anchor_root = parent(model%anchor)
    do i = 1, n
      r = parent(i)
      if (r == anchor_root) cycle
      if (ids(r) == 0) then
        nf = nf+1
        ids(r) = nf
      endif
    enddo
    model%node_map = ids(parent)
    model%ndof = 3*nf
    message = 'FE2 micro: nonpositive Q4 Jacobian or repeated element node'
    do e = 1, ne
      do i = 1, 4
        do j = i+1, 4
          if (model%conn(i,e) == model%conn(j,e)) return
        enddo
      enddo
      model%reduced(:,e) = model%node_map(model%conn(:,e))
      x = model%coord(:,model%conn(:,e))
      do g = 1, 4
        call gps_geometry(x,g,model%bmat(:,:,4*(e-1)+g),det,.true.)
        if (.not. ieee_is_finite(det) .or. det <= 0.0_kreal) return
      enddo
      do g = 1, 4
        i = 4*(e-1)+g
        call gps_geometry(x, g, model%bmat(:,:,i), det)
        if (.not. ieee_is_finite(det) .or. det <= 0.0_kreal) return
        model%weight(i) = det
      enddo
    enddo
    model%volume = sum(model%weight)
    message = 'FE2 micro: mesh must fill its convex periodic cell without holes'
    if (abs(model%volume-cell_area) > 1.0e-8_kreal*cell_area) return
    call fe2_linear_init(model%solver, model%reduced, nf, ierr)
    if (ierr /= 0) then
      message = 'FE2 micro: linear solver initialization failed'
      return
    endif
    model%ready = .true.
    message = ''
    ierr = 0
  end subroutine

  subroutine fe2_micro_state_init(model, state, fields, compact)
    type(fe2_micro_model), intent(in) :: model
    type(fe2_micro_state), intent(out) :: state
    logical, optional, intent(in) :: fields
    logical, optional, intent(in) :: compact
    integer :: ng,nh
    integer, allocatable :: points(:)
    logical :: with_fields
    ng = size(model%weight)
    nh = ng
    if (present(compact)) state%compact_history=compact
    if (state%compact_history) then
      call history_points(model,points)
      nh=size(points)
    endif
    with_fields = .true.
    if (present(fields)) with_fields = fields
    allocate(state%ep(6,nh),state%p(nh),state%z(model%ndof))
    allocate(state%dissipation(nh))
    if (with_fields) then
      allocate(state%strain(6,ng),state%stress(6,ng))
      state%strain = 0.0_kreal
      state%stress = 0.0_kreal
    endif
    state%ep = 0.0_kreal
    state%p = 0.0_kreal
    state%z = 0.0_kreal
    state%dissipation = 0.0_kreal
    state%iterations = 0
  end subroutine

  !> Linear elastic phases have identically zero plastic history. The order is
  !> determined solely by the immutable phase assignment and material rate.
  subroutine history_points(model,points)
    type(fe2_micro_model), intent(in) :: model
    integer, allocatable, intent(out) :: points(:)
    integer :: e,g,n
    n=0
    do e=1,size(model%phase)
      if (model%material(model%phase(e))%rate>0.0_kreal) n=n+4
    enddo
    allocate(points(n))
    n=0
    do e=1,size(model%phase)
      if (model%material(model%phase(e))%rate<=0.0_kreal) cycle
      do g=1,4
        n=n+1
        points(n)=4*(e-1)+g
      enddo
    enddo
  end subroutine

  subroutine fe2_micro_pack_history(model,state,ierr)
    type(fe2_micro_model), intent(in) :: model
    type(fe2_micro_state), intent(inout) :: state
    integer(kind=kint), intent(out) :: ierr
    integer, allocatable :: points(:)
    real(kind=kreal), allocatable :: ep(:,:),p(:),dissipation(:)
    ierr=0
    if (state%compact_history) return
    ierr=1
    if (.not.allocated(state%ep) .or. .not.allocated(state%p) .or. .not.allocated(state%dissipation)) return
    if (size(state%ep,1)/=6 .or. size(state%ep,2)/=size(model%weight)) return
    if (size(state%p)/=size(model%weight) .or. size(state%dissipation)/=size(model%weight)) return
    call history_points(model,points)
    ep=state%ep(:,points); p=state%p(points); dissipation=state%dissipation(points)
    call move_alloc(ep,state%ep)
    call move_alloc(p,state%p)
    call move_alloc(dissipation,state%dissipation)
    state%compact_history=.true.
    ierr=0
  end subroutine

  subroutine expand_history(model,state,expanded,ierr)
    type(fe2_micro_model), intent(in) :: model
    type(fe2_micro_state), intent(in) :: state
    type(fe2_micro_state), intent(out) :: expanded
    integer(kind=kint), intent(out) :: ierr
    integer, allocatable :: points(:)
    ierr=1
    if (.not.allocated(state%ep) .or. .not.allocated(state%p) .or. .not.allocated(state%dissipation)) return
    if (.not.allocated(state%z)) return
    call history_points(model,points)
    if (size(state%ep,1)/=6 .or. size(state%ep,2)/=size(points)) return
    if (size(state%p)/=size(points) .or. size(state%dissipation)/=size(points) .or. size(state%z)/=model%ndof) return
    call fe2_micro_state_init(model,expanded,fields=.false.)
    expanded%ep(:,points)=state%ep
    expanded%p(points)=state%p
    expanded%dissipation(points)=state%dissipation
    expanded%z=state%z
    expanded%iterations=state%iterations
    ierr=0
  end subroutine

  subroutine fe2_micro_history_summary(model,state,mean_p,max_p,work)
    type(fe2_micro_model), intent(in) :: model
    type(fe2_micro_state), intent(in) :: state
    real(kind=kreal), intent(out) :: mean_p,max_p,work
    integer, allocatable :: points(:)
    mean_p=0.0_kreal; max_p=0.0_kreal; work=0.0_kreal
    if (size(state%p)==0) return
    max_p=maxval(state%p)
    if (state%compact_history) then
      call history_points(model,points)
      mean_p=dot_product(model%weight(points),state%p)/model%volume
      work=dot_product(model%weight(points),state%dissipation)/model%volume
    else
      mean_p=dot_product(model%weight,state%p)/model%volume
      work=dot_product(model%weight,state%dissipation)/model%volume
    endif
  end subroutine

  !> These fields are recoverable from E, z and ep; only evaluation needs them.
  subroutine fe2_micro_discard_fields(state)
    type(fe2_micro_state), intent(inout) :: state
    if (allocated(state%strain)) deallocate(state%strain)
    if (allocated(state%stress)) deallocate(state%stress)
  end subroutine

  !> Reconstruct accepted fields for output without advancing physical history.
  subroutine fe2_micro_recover_fields(model,state,macro_strain,strain,stress,ierr,plastic_strain,plastic_work)
    type(fe2_micro_model), intent(in) :: model
    type(fe2_micro_state), intent(in) :: state
    real(kind=kreal), intent(in) :: macro_strain(6)
    real(kind=kreal), intent(out) :: strain(:,:),stress(:,:)
    integer(kind=kint), intent(out) :: ierr
    real(kind=kreal), optional, intent(out) :: plastic_strain(:),plastic_work(:)
    real(kind=kreal) :: uloc(12),elastic(6,6)
    integer :: e,g,p,a,node,phase,ng,h
    integer, allocatable :: points(:),history_index(:)
    ierr=1
    if (.not.model%ready) return
    ng=size(model%weight)
    if (size(strain,1)/=6 .or. size(strain,2)/=ng) return
    if (size(stress,1)/=6 .or. size(stress,2)/=ng) return
    if (.not.allocated(state%ep) .or. .not.allocated(state%z)) return
    if (size(state%ep,1)/=6 .or. size(state%z)/=model%ndof) return
    allocate(history_index(ng))
    if (state%compact_history) then
      call history_points(model,points)
      if (size(state%ep,2)/=size(points)) return
      history_index=0
      do h=1,size(points)
        history_index(points(h))=h
      enddo
    else
      if (size(state%ep,2)/=ng) return
      history_index=[(p,p=1,ng)]
    endif
    if (present(plastic_strain)) then
      if (size(plastic_strain)/=ng .or. .not.allocated(state%p)) return
      if (size(state%p)/=size(state%ep,2)) return
      plastic_strain=0.0_kreal
      do p=1,ng
        h=history_index(p)
        if (h>0) plastic_strain(p)=state%p(h)
      enddo
    endif
    if (present(plastic_work)) then
      if (size(plastic_work)/=ng .or. .not.allocated(state%dissipation)) return
      if (size(state%dissipation)/=size(state%ep,2)) return
      plastic_work=0.0_kreal
      do p=1,ng
        h=history_index(p)
        if (h>0) plastic_work(p)=state%dissipation(h)
      enddo
    endif
    if (.not.all(ieee_is_finite(macro_strain))) return
    do e=1,size(model%conn,2)
      uloc=0.0_kreal
      do a=1,4
        node=model%reduced(a,e)
        if (node/=0) uloc(3*a-2:3*a)=state%z(3*node-2:3*node)
      enddo
      phase=model%phase(e)
      if (orthotropic_phase(model,phase)) then
        elastic=model%elastic_matrix(:,:,phase)
      else
        call evp_elastic(model%material(phase),elastic)
      endif
      do g=1,4
        p=4*(e-1)+g
        strain(:,p)=macro_strain+matmul(model%bmat(:,:,p),uloc)
        if (orthotropic_phase(model,phase)) then
          stress(:,p)=matmul(elastic,strain(:,p))
        else
          h=history_index(p)
          if (h>0) then
            stress(:,p)=matmul(elastic,strain(:,p)-state%ep(:,h))
          else
            stress(:,p)=matmul(elastic,strain(:,p))
          endif
        endif
      enddo
    enddo
    if (.not.all(ieee_is_finite(strain)) .or. .not.all(ieee_is_finite(stress))) return
    ierr=0
  end subroutine

  recursive subroutine fe2_micro_evaluate(model, committed, macro_strain, dt, trial, sigma, tangent, ierr)
    type(fe2_micro_model), intent(inout) :: model
    type(fe2_micro_state), intent(in) :: committed
    real(kind=kreal), intent(in) :: macro_strain(6), dt
    type(fe2_micro_state), intent(out) :: trial
    real(kind=kreal), intent(out) :: sigma(6), tangent(6,6)
    integer(kind=kint), intent(out) :: ierr
    type(fe2_micro_state) :: candidate,expanded
    real(kind=kreal), allocatable :: z(:), next_z(:), residual(:), residual_try(:), dz(:)
    real(kind=kreal), allocatable :: h(:,:), sensitivity(:,:), calg(:,:,:)
    real(kind=kreal) :: norm, next_norm, scale, alpha, unit_strain(6,6), xloc(12,6), average(6)
    integer :: iteration, line, e, g, point, a, j, node, ng
    logical :: accepted, converged
    ierr = 1
    sigma = 0.0_kreal
    tangent = 0.0_kreal
    if (.not. model%ready) return
    if (.not. all(ieee_is_finite(macro_strain)) .or. .not. ieee_is_finite(dt)) return
    if (dt < 0.0_kreal) return
    if (committed%compact_history) then
      ! Expansion is bounded by one microproblem, never the macro point count.
      call expand_history(model,committed,expanded,ierr)
      if (ierr/=0) return
      call fe2_micro_evaluate(model,expanded,macro_strain,dt,trial,sigma,tangent,ierr)
      return
    endif
    ng = size(model%weight)
    if (.not. allocated(committed%ep) .or. .not. allocated(committed%p) .or. .not. allocated(committed%z)) return
    if (size(committed%ep,1) /= 6 .or. size(committed%ep,2) /= ng .or. size(committed%p) /= ng) return
    if (size(committed%z) /= model%ndof) return
    if (.not. allocated(committed%dissipation)) return
    if (size(committed%dissipation) /= ng) return
    if (.not. all(ieee_is_finite(committed%ep)) .or. .not. all(ieee_is_finite(committed%p))) return
    if (.not. all(ieee_is_finite(committed%z)) .or. .not. all(ieee_is_finite(committed%dissipation))) return
    if (any(committed%p < 0.0_kreal) .or. any(committed%dissipation < 0.0_kreal)) return
    allocate(z(model%ndof),next_z(model%ndof),residual(model%ndof),residual_try(model%ndof),dz(model%ndof))
    allocate(h(model%ndof,6),sensitivity(model%ndof,6),calg(6,6,ng))
    z = committed%z
    ! A predictor changes only the initial guess; all residual and material
    ! checks still run. Committed nonzero histories always use their own z.
    if (model%tangent_ready .and. allocated(model%cached_sensitivity)) then
      if (all(committed%ep == 0.0_kreal) .and. all(committed%p == 0.0_kreal) .and. &
          all(committed%z == 0.0_kreal)) then
        z = matmul(model%cached_sensitivity,macro_strain)
      endif
    endif
    call fe2_micro_state_init(model, trial)
    call fe2_micro_state_init(model, candidate)
    converged = .false.
    scale = 0.0_kreal
    do iteration = 0, model%max_iter
      if (iteration == 0) then
        call assemble(model,committed,macro_strain,dt,z,trial,residual,h,calg,ierr)
        if (ierr /= 0) return
      else
        ! Accepted line-search fields, K, H and C already refer to exactly z.
        trial = candidate
        residual = residual_try
      endif
      norm = vector_norm(residual)
      if (iteration == 0) scale = max(norm, force_scale(model,trial))
      if (norm <= model%tolerance*max(scale,tiny(1.0_kreal))) then
        converged = .true.
        exit
      endif
      if (iteration == model%max_iter) exit
      call fe2_linear_factor(model%solver, ierr)
      if (ierr /= 0) then
        ierr = 3
        return
      endif
      call fe2_linear_solve(model%solver,-residual,dz,ierr)
      if (ierr /= 0) then
        ierr = 3
        return
      endif
      alpha = 1.0_kreal
      accepted = .false.
      do line = 1, 16
        next_z = z+alpha*dz
        call assemble(model,committed,macro_strain,dt,next_z,candidate,residual_try,h,calg,ierr)
        if (ierr == 0) then
          next_norm = vector_norm(residual_try)
          if (next_norm <= (1.0_kreal-1.0e-4_kreal*alpha)*norm .or. &
              next_norm <= model%tolerance*max(scale,tiny(1.0_kreal))) then
            accepted = .true.
            exit
          endif
        endif
        alpha = 0.5_kreal*alpha
      enddo
      if (.not. accepted) then
        ierr = 2
        return
      endif
      z = next_z
    enddo
    if (.not. converged) then
      ierr = 2
      return
    endif
    trial%z = z
    trial%iterations = iteration
    ! A complete tangent match permits reuse of the homogenized tangent,
    ! skipping its six sensitivity solves and cell integration.
    if (.not. model%tangent_ready) then
      ! The last assemble contains the converged trial's tangent.
      call fe2_linear_factor(model%solver,ierr)
      if (ierr /= 0) then
        ierr = 3
        return
      endif
      do j = 1, 6
        call fe2_linear_solve(model%solver,-h(:,j),sensitivity(:,j),ierr)
        if (ierr /= 0) then
          ierr = 3
          return
        endif
      enddo
    endif
    unit_strain = 0.0_kreal
    do j = 1, 6
      unit_strain(j,j) = 1.0_kreal
    enddo
    average = 0.0_kreal
    do e = 1, size(model%conn,2)
      if (.not. model%tangent_ready) then
        xloc = 0.0_kreal
        do a = 1, 4
          node = model%reduced(a,e)
          if (node /= 0) xloc(3*a-2:3*a,:) = sensitivity(3*node-2:3*node,:)
        enddo
      endif
      do g = 1, 4
        point = 4*(e-1)+g
        sigma = sigma+model%weight(point)*trial%stress(:,point)
        average = average+model%weight(point)*trial%strain(:,point)
        if (.not. model%tangent_ready) tangent = tangent+model%weight(point)* &
          matmul(calg(:,:,point),unit_strain+matmul(model%bmat(:,:,point),xloc))
      enddo
    enddo
    sigma = sigma/model%volume
    if (model%tangent_ready) then
      tangent = model%cached_tangent
    else
      tangent = tangent/model%volume
    endif
    average = average/model%volume
    if (.not. all(ieee_is_finite(sigma)) .or. .not. all(ieee_is_finite(tangent))) then
      ierr = 2
      return
    endif
    ! Consistency check for the prepared periodic map (including engineering shear).
    ! On unloading E can be exactly zero while phase strains are finite. Scale by
    ! the local field too, otherwise cancellation roundoff would reject that state.
    scale = max(maxval(abs(macro_strain)),maxval(abs(trial%strain)),tiny(1.0_kreal))
    if (maxval(abs(average-macro_strain)) > 1.0e-8_kreal*scale) then
      ierr = 1
      return
    endif
    if (.not. model%tangent_ready) model%cached_sensitivity = sensitivity
    model%cached_tangent = tangent
    model%tangent_ready = .true.
    ierr = 0
  end subroutine

  subroutine assemble(model,old,macro_strain,dt,z,state,residual,h,calg,ierr)
    type(fe2_micro_model), intent(inout) :: model
    type(fe2_micro_state), intent(in) :: old
    real(kind=kreal), intent(in) :: macro_strain(6), dt, z(:)
    type(fe2_micro_state), intent(inout) :: state
    real(kind=kreal), intent(out) :: residual(:),h(:,:),calg(:,:,:)
    integer(kind=kint), intent(out) :: ierr
    real(kind=kreal) :: uloc(12),ke(12,12),rloc(12),hloc(12,6),eps(6),c(6,6),stress(6),work
    integer :: e, g, p, a, node
    residual = 0.0_kreal
    ierr = 0
    do e = 1, size(model%conn,2)
      uloc = 0.0_kreal
      do a = 1, 4
        node = model%reduced(a,e)
        if (node /= 0) uloc(3*a-2:3*a) = z(3*node-2:3*node)
      enddo
      rloc = 0.0_kreal
      do g = 1, 4
        p = 4*(e-1)+g
        eps = macro_strain+matmul(model%bmat(:,:,p),uloc)
        if (orthotropic_phase(model,model%phase(e))) then
          c = model%elastic_matrix(:,:,model%phase(e))
          stress = matmul(c,eps)
          state%ep(:,p) = old%ep(:,p)
          state%p(p) = old%p(p)
        else
          call evp_update(model%material(model%phase(e)),eps,dt,old%ep(:,p),old%p(p),stress,c, &
            state%ep(:,p),state%p(p),ierr)
        endif
        if (ierr /= 0) then
          ierr = 2
          return
        endif
        state%strain(:,p) = eps
        state%stress(:,p) = stress
        work = dot_product(stress,state%ep(:,p)-old%ep(:,p))
        state%dissipation(p) = old%dissipation(p)+max(0.0_kreal,work)
        calg(:,:,p) = c
        rloc = rloc+model%weight(p)*matmul(transpose(model%bmat(:,:,p)),stress)
      enddo
      do a = 1, 4
        node = model%reduced(a,e)
        if (node == 0) cycle
        residual(3*node-2:3*node) = residual(3*node-2:3*node)+rloc(3*a-2:3*a)
      enddo
    enddo
    ! Reuse is conditional on exact equality of every current Gauss tangent.
    ! Stress, residual and all material histories above are always reevaluated.
    if (allocated(model%cached_c)) then
      if (all(calg == model%cached_c)) then
        h = model%cached_h
        return
      endif
    endif
    call fe2_linear_clear(model%solver)
    model%tangent_ready = .false.
    h = 0.0_kreal
    do e = 1, size(model%conn,2)
      ke = 0.0_kreal
      hloc = 0.0_kreal
      do g = 1, 4
        p = 4*(e-1)+g
        c = calg(:,:,p)
        ke = ke+model%weight(p)*matmul(transpose(model%bmat(:,:,p)),matmul(c,model%bmat(:,:,p)))
        hloc = hloc+model%weight(p)*matmul(transpose(model%bmat(:,:,p)),c)
      enddo
      call fe2_linear_add(model%solver,model%reduced(:,e),ke)
      do a = 1, 4
        node = model%reduced(a,e)
        if (node == 0) cycle
        h(3*node-2:3*node,:) = h(3*node-2:3*node,:)+hloc(3*a-2:3*a,:)
      enddo
    enddo
    model%cached_c = calg
    model%cached_h = h
  end subroutine

  real(kind=kreal) function force_scale(model,state) result(scale)
    type(fe2_micro_model), intent(in) :: model
    type(fe2_micro_state), intent(in) :: state
    integer :: p
    scale = 0.0_kreal
    do p = 1, size(model%weight)
      scale = scale+model%weight(p)*maxval(abs(model%bmat(:,:,p)))*maxval(abs(state%stress(:,p)))
    enddo
  end function

  real(kind=kreal) function vector_norm(v) result(norm)
    real(kind=kreal), intent(in) :: v(:)
    real(kind=kreal) :: scale
    norm = 0.0_kreal
    if (size(v) == 0) return
    scale = maxval(abs(v))
    if (scale == 0.0_kreal) return
    norm = scale*sqrt(sum((v/scale)**2))
  end function

  subroutine gps_geometry(x,g,b,det,corners)
    real(kind=kreal), intent(in) :: x(2,4)
    integer, intent(in) :: g
    logical,optional,intent(in) :: corners
    real(kind=kreal), intent(out) :: b(6,12),det
    real(kind=kreal), parameter :: sx(4)=[-1.0_kreal,1.0_kreal,1.0_kreal,-1.0_kreal]
    real(kind=kreal), parameter :: sy(4)=[-1.0_kreal,-1.0_kreal,1.0_kreal,1.0_kreal]
    real(kind=kreal) :: r,s,dn(2,4),jac(2,2),inv(2,2),dx(2,4),centered(2,4)
    integer :: i,a
    r = sx(g)/sqrt(3.0_kreal)
    s = sy(g)/sqrt(3.0_kreal)
    if (present(corners)) then
      if (corners) then
        r = sx(g)
        s = sy(g)
      endif
    endif
    dn(1,:) = 0.25_kreal*sx*(1.0_kreal+sy*s)
    dn(2,:) = 0.25_kreal*sy*(1.0_kreal+sx*r)
    do i = 1, 4
      centered(:,i) = x(:,i)-x(:,1)
    enddo
    jac = matmul(dn,transpose(centered))
    det = jac(1,1)*jac(2,2)-jac(1,2)*jac(2,1)
    b = 0.0_kreal
    if (det <= 0.0_kreal .or. .not. ieee_is_finite(det)) return
    inv(1,:) = [jac(2,2),-jac(1,2)]/det
    inv(2,:) = [-jac(2,1),jac(1,1)]/det
    dx = matmul(inv,dn)
    do i = 1, 4
      a = 3*i-2
      b(1,a) = dx(1,i)
      b(2,a+1) = dx(2,i)
      b(4,a) = dx(2,i)
      b(4,a+1) = dx(1,i)
      b(5,a+2) = dx(2,i)
      b(6,a+2) = dx(1,i)
    enddo
  end subroutine

  integer function representative(parent,i) result(root)
    integer(kind=kint), intent(inout) :: parent(:)
    integer, intent(in) :: i
    integer :: j,next
    root = i
    do while (parent(root) /= root)
      root = parent(root)
    enddo
    j = i
    do while (parent(j) /= root)
      next = parent(j)
      parent(j) = root
      j = next
    enddo
  end function

  subroutine sort_edge_keys(keys)
    integer(kind=8), intent(inout) :: keys(:)
    integer :: start,last,root,child
    integer(kind=8) :: temp
    do start = size(keys)/2, 1, -1
      call sift(start,size(keys))
    enddo
    do last = size(keys), 2, -1
      temp = keys(last)
      keys(last) = keys(1)
      keys(1) = temp
      call sift(1,last-1)
    enddo
  contains
    subroutine sift(first,finish)
      integer,intent(in) :: first,finish
      root = first
      do while (2*root <= finish)
        child = 2*root
        if (child < finish) then
          if (keys(child) < keys(child+1)) child = child+1
        endif
        if (keys(root) >= keys(child)) exit
        temp = keys(root)
        keys(root) = keys(child)
        keys(child) = temp
        root = child
      enddo
    end subroutine
  end subroutine

  subroutine fe2_micro_finalize(model)
    type(fe2_micro_model), intent(inout) :: model
    call fe2_linear_finalize(model%solver)
    if (allocated(model%weight)) deallocate(model%weight)
    if (allocated(model%bmat)) deallocate(model%bmat)
    if (allocated(model%reduced)) deallocate(model%reduced)
    if (allocated(model%node_map)) deallocate(model%node_map)
    if (allocated(model%elastic_matrix)) deallocate(model%elastic_matrix)
    if (allocated(model%cached_c)) deallocate(model%cached_c)
    if (allocated(model%cached_h)) deallocate(model%cached_h)
    if (allocated(model%cached_sensitivity)) deallocate(model%cached_sensitivity)
    model%tangent_ready = .false.
    model%ndof = 0
    model%volume = 0.0_kreal
    model%ready = .false.
  end subroutine
end module m_fstr_fe2_micro
