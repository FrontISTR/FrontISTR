!-------------------------------------------------------------------------------
! Copyright (c) 2026 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> @brief MPI distribution layer of the multifrontal solver: the supernode-to-rank mapping
!>        and the broadcast of the symbolic structure. Every rank computes the mapping from
!>        the (identical) symbolic structure alone, without communication.
module hecmw_mf_dist
  use hecmw_util
  use m_hecmw_comm_f
  use hecmw_mf_symbolic
  implicit none

  private
  public :: hecmwST_mf_map
  public :: hecmw_mf_dist_map_build
  public :: hecmw_mf_dist_map_single
  public :: hecmw_mf_dist_map_finalize
  public :: hecmw_mf_dist_rowtiles
  public :: hecmw_mf_dist_fsgrid
  public :: hecmw_mf_dist_fsrank
  public :: hecmw_mf_dist_symbolic_bcast
  public :: hecmwST_mf_gmat
  public :: hecmw_mf_dist_gmat_build
  public :: hecmw_mf_dist_gmat_part
  public :: hecmw_mf_dist_gmat_vals
  public :: hecmw_mf_dist_gmat_extract
  public :: hecmw_mf_dist_gmat_words
  public :: hecmw_mf_dist_gmat_origin
  public :: hecmw_mf_dist_resid
  public :: hecmw_mf_dist_gmat_finalize
  public :: hecmw_mf_dist_gather_vec
  public :: hecmw_mf_dist_local_vec

  !> Subtree-to-subcube mapping over the supernodal tree: every supernode carries the rank
  !> set rbeg/rcnt that processes it; a supernode whose rank set spans more than one rank
  !> is an upper front, whose fully summed tiles are block cyclic on the 2D process grid of
  !> the front (hecmw_mf_dist_fsgrid, the master coordinating and holding the metadata)
  !> while the contribution row tiles are distributed over the rank set (1D row
  !> distribution). Below a single-rank supernode the whole subtree belongs to that rank.
  type hecmwST_mf_map
    integer(kind=kint) :: nprocs = 1
    integer(kind=kint) :: myrank = 0
    integer(kind=kint) :: comm = 0
    integer(kind=kint) :: nupper = 0
    integer(kind=kint), allocatable :: owner(:)   !< owner(s): rank that factors the fully summed part of s
    logical, allocatable :: upper(:)              !< the rank set of s spans more than one rank
    integer(kind=kint), allocatable :: uplist(:)  !< upper supernodes, ascending (children first)
    integer(kind=kint), allocatable :: rbeg(:)    !< first rank of the rank set of s
    integer(kind=kint), allocatable :: rcnt(:)    !< ranks in the rank set of s
  end type hecmwST_mf_map

  !> The part of the global matrix this rank holds, assembled from the internal rows of
  !> the distributed matrix (complete in the overlapped HEC-MW assembly) and, when the caller
  !> says so, the external rows with the shares other ranks have in them. The global rows
  !> are numbered by their ids (gid, g2s; see mf_gmat_order). The structure is gathered once
  !> (hecmw_mf_dist_gmat_build), the full profile living on rank 0 only until the ordering
  !> has read it; the partial profile and the value routing are then derived from the
  !> mapping (hecmw_mf_dist_gmat_part), and the values move to their holding ranks before
  !> every factorization (hecmw_mf_dist_gmat_vals). The block stream of a rank lists, row
  !> by row, the diagonal block followed by the lower then upper neighbor blocks in the
  !> local item order, and both the send and the receive lists enumerate it in that order.
  type hecmwST_mf_gmat
    type(hecmwST_matrix) :: mat                   !< the partial matrix (full index arrays, retained blocks)
    integer(kind=kint) :: nblk = 0                !< global structure stream length in nd*nd blocks
    integer(kind=kint), allocatable :: nn(:)      !< internal rows of rank r at nn(r+1)
    integer(kind=kint), allocatable :: ndisp(:)   !< global row offset of rank r at ndisp(r+1)
    integer(kind=kint), allocatable :: nrow(:)    !< rows rank r has in the stream at nrow(r+1)
    integer(kind=kint), allocatable :: vblk(:)    !< structure stream blocks per rank
    integer(kind=kint), allocatable :: stream(:)  !< gathered structure stream, freed by gmat_part
    integer(kind=kint), allocatable :: srow(:)    !< global row of every row of the stream, freed by gmat_part
    integer(kind=kint), allocatable :: rptr(:)    !< the columns of global row i at rptr(i-1)+1..rptr(i), freed by gmat_part
    integer(kind=kint), allocatable :: rcol(:)    !< their numbers, ascending, without the diagonal
    integer(kind=kint), allocatable :: gid(:)     !< row id of every global row, for messages
    integer(kind=kint), allocatable :: g2s(:)     !< gathered (rank, local) index to the number of the global row
    integer(kind=kint), allocatable :: scnt(:)    !< blocks sent to rank r at scnt(r+1)
    integer(kind=kint), allocatable :: ssel(:)    !< sent blocks as local stream indices, grouped by destination
    integer(kind=kint), allocatable :: rcnt(:)    !< blocks received from rank r at rcnt(r+1)
    integer(kind=kint), allocatable :: rdst(:)    !< received block slot: 1..NPL in AL, then NPU in AU, then row in D;
                                                  !< negative when the block is added to one received before
  end type hecmwST_mf_gmat

  !> A subtree heavier than this multiple of the mean rank load of its front's range is
  !> promoted to an upper front instead of packed onto a single rank. Lowering it refines
  !> the packing granularity at the cost of more upper fronts (protocol overhead).
  real(kind=kreal), parameter :: MF_MAP_PROMOTE = 1.2d0

  !> the promotion threshold of a subtree at least MF_MAP_PROMOTE_ABS heavy (in the weight
  !> units of wt, flops plus MF_MAP_WPF per factor word): the parallelism gained by
  !> refining such a subtree outweighs the per-front protocol cost, so the packing is
  !> refined more aggressively there, while light subtrees keep the conservative threshold
  real(kind=kreal), parameter :: MF_MAP_PROMOTE_HEAVY = 0.5d0
  integer(kind=8), parameter :: MF_MAP_PROMOTE_ABS = 500000000000_8

  !> flops charged per factor panel word in the subtree weights (the memory-bound cost of
  !> assembling and storing a word, relative to one flop of elimination)
  integer(kind=8), parameter :: MF_MAP_WPF = 2500_8

  !> fully summed tiles per rank of the 2D process grid of a front: the grid takes one rank
  !> per this many tiles, so a small fully summed part stays on few ranks (a 1 x 1 grid
  !> keeps it on the master) and the protocol overhead of spreading it is gated by size
  integer(kind=kint), parameter :: MF_2D_FSTPR = 8

contains

  !> Build the mapping from the symbolic structure. The roots share all ranks (several
  !> roots split them proportionally to the subtree weights, factorization flops
  !> estimates); an upper front assigns the subtrees below it by promotion and packing: a
  !> subtree heavier than the promotion threshold becomes an upper front on the same rank
  !> range and hands its children down to the pool, and the remaining subtrees are packed
  !> greedily onto the least loaded rank of the range (LPT). The result is deterministic
  !> and identical on every rank. The owner of an upper front is the owner of its heaviest
  !> child subtree, keeping the fan-in communication local to the subcube.
  subroutine hecmw_mf_dist_map_build(sym, map)
    implicit none
    type(hecmwST_mf_symbolic), intent(in) :: sym
    type(hecmwST_mf_map), intent(out) :: map
    integer(kind=8), allocatable :: wt(:)
    integer(kind=kint), allocatable :: cptr(:), clist(:), wptr(:)
    integer(kind=kint) :: ns, s, p, c, i, nroot, nup, cbest
    integer(kind=8) :: w, wbest, b

    ns = sym%nsuper
    map%nprocs = hecmw_comm_get_size()
    map%myrank = hecmw_comm_get_rank()
    map%comm = hecmw_comm_get_comm()
    allocate(map%owner(ns), map%upper(ns))

    ! subtree weights: the factorization flops estimate of the supernode (the formula of
    ! mf_estimate) plus the factor panel words scaled by MF_MAP_WPF, accumulated bottom-up
    ! (the ascending numbering places children before parents); the words term charges the
    ! memory-bound assembly and store work of the many small fronts, which the flops alone
    ! underrate
    allocate(wt(ns))
    do s = 1, ns
      w = 0
      do i = sym%rptr(s), sym%rptr(s+1) - 1
        w = w + sym%ndof(sym%rlist(i))
      enddo
      b = w - sym_cdofcount(s)
      wt(s) = (w*(w+1)*(2*w+1) - b*(b+1)*(2*b+1))/6 + MF_MAP_WPF*w*sym_cdofcount(s)
    enddo
    do s = 1, ns
      p = sym%sparent(s)
      if (p /= 0) wt(p) = wt(p) + wt(s)
    enddo

    ! children in ascending order
    allocate(cptr(ns+1), clist(max(ns, 1)), wptr(ns))
    cptr(1:ns+1) = 0
    do s = 1, ns
      p = sym%sparent(s)
      if (p /= 0) cptr(p+1) = cptr(p+1) + 1
    enddo
    cptr(1) = 1
    do s = 1, ns
      cptr(s+1) = cptr(s) + cptr(s+1)
    enddo
    wptr(1:ns) = cptr(1:ns)
    do s = 1, ns
      p = sym%sparent(s)
      if (p /= 0) then
        clist(wptr(p)) = s
        wptr(p) = wptr(p) + 1
      endif
    enddo

    ! rank ranges: the roots share all ranks, an upper front promotes and packs the
    ! subtrees below it within its range; parents carry larger indices, so a descending
    ! sweep sets every range before it is read, and a front promoted higher up finds its
    ! children already assigned
    allocate(map%rbeg(ns), map%rcnt(ns))
    map%rcnt(1:ns) = -1
    nroot = 0
    do s = 1, ns
      if (sym%sparent(s) == 0) nroot = nroot + 1
    enddo
    i = 0
    do s = 1, ns
      if (sym%sparent(s) == 0) then
        i = i + 1
        wptr(i) = s
      endif
    enddo
    call mf_map_split(wt, wptr(1:nroot), 0, map%nprocs, map%rbeg, map%rcnt)
    do s = ns, 1, -1
      if (map%rcnt(s) < 0) then
        p = sym%sparent(s)
        map%rbeg(s) = map%rbeg(p)
        map%rcnt(s) = 1
      endif
      if (map%rcnt(s) > 1) call mf_map_pack(s)
    enddo

    ! owners bottom-up: a single-rank supernode is owned by its rank, an upper front by the
    ! owner of its heaviest child subtree (smallest child index on ties)
    nup = 0
    do s = 1, ns
      if (map%rcnt(s) <= 1) then
        map%owner(s) = map%rbeg(s)
        map%upper(s) = .false.
      else
        cbest = 0
        wbest = -1
        do i = cptr(s), cptr(s+1) - 1
          c = clist(i)
          if (wt(c) > wbest) then
            wbest = wt(c)
            cbest = c
          endif
        enddo
        if (cbest > 0) then
          map%owner(s) = map%owner(cbest)
        else
          map%owner(s) = map%rbeg(s)
        endif
        map%upper(s) = .true.
        nup = nup + 1
      endif
    enddo
    map%nupper = nup
    allocate(map%uplist(max(nup, 1)))
    nup = 0
    do s = 1, ns
      if (map%upper(s)) then
        nup = nup + 1
        map%uplist(nup) = s
      endif
    enddo
    deallocate(wt, cptr, clist, wptr)

  contains

    !> DOFs of the own columns of supernode s
    function sym_cdofcount(s0) result(nc)
      integer(kind=kint), intent(in) :: s0
      integer(kind=kint) :: nc, k
      nc = 0
      do k = sym%sptr(s0), sym%sptr(s0+1) - 1
        nc = nc + sym%ndof(k)
      enddo
    end function sym_cdofcount

    !> Assign the yet unassigned subtrees under upper front s0 to the ranks of its range.
    !> A pooled subtree heavier than the promotion threshold times the mean rank load of
    !> the pool (MF_MAP_PROMOTE, or MF_MAP_PROMOTE_HEAVY for a subtree at least
    !> MF_MAP_PROMOTE_ABS heavy) is promoted to an upper front on the same range and
    !> replaced by its children; its own front work leaves the pool as the distribution
    !> spreads it over the whole range, so the threshold shrinks and the sweep repeats
    !> until stable. The remaining subtrees go heaviest first onto the least loaded rank
    !> (LPT).
    subroutine mf_map_pack(s0)
      integer(kind=kint), intent(in) :: s0
      integer(kind=kint), allocatable :: pool(:)
      integer(kind=8), allocatable :: load(:)
      integer(kind=kint) :: npool, i0, j0, c0, r0, nr0, rmin
      integer(kind=8) :: tot
      real(kind=kreal) :: th
      logical :: grew

      r0 = map%rbeg(s0)
      nr0 = map%rcnt(s0)
      allocate(pool(ns), load(0:nr0-1))
      npool = 0
      tot = 0
      do i0 = cptr(s0), cptr(s0+1) - 1
        c0 = clist(i0)
        if (map%rcnt(c0) < 0) then
          npool = npool + 1
          pool(npool) = c0
          tot = tot + wt(c0)
        endif
      enddo
      grew = .true.
      do while (grew)
        grew = .false.
        i0 = 1
        do while (i0 <= npool)
          c0 = pool(i0)
          th = MF_MAP_PROMOTE
          if (wt(c0) >= MF_MAP_PROMOTE_ABS) th = MF_MAP_PROMOTE_HEAVY
          if (real(wt(c0), kind=kreal)*nr0 > th*real(tot, kind=kreal)) then
            map%rbeg(c0) = r0
            map%rcnt(c0) = nr0
            tot = tot - wt(c0)
            pool(i0) = pool(npool)
            npool = npool - 1
            do j0 = cptr(c0), cptr(c0+1) - 1
              npool = npool + 1
              pool(npool) = clist(j0)
              tot = tot + wt(clist(j0))
            enddo
            grew = .true.
          else
            i0 = i0 + 1
          endif
        enddo
      enddo
      call mf_sort_lpt(pool, npool)
      load(0:nr0-1) = 0
      do i0 = 1, npool
        rmin = 0
        do j0 = 1, nr0 - 1
          if (load(j0) < load(rmin)) rmin = j0
        enddo
        c0 = pool(i0)
        map%rbeg(c0) = r0 + rmin
        map%rcnt(c0) = 1
        ! a zero weight still loads its rank one unit, so tiny subtrees spread out
        load(rmin) = load(rmin) + max(wt(c0), 1_8)
      enddo
      deallocate(pool, load)
    end subroutine mf_map_pack

    !> heapsort of list(1:n0) into the LPT order: descending subtree weight, ties by
    !> ascending supernode index
    subroutine mf_sort_lpt(list, n0)
      integer(kind=kint), intent(inout) :: list(:)
      integer(kind=kint), intent(in) :: n0
      integer(kind=kint) :: i0, j0, k0, t0

      do i0 = n0/2, 1, -1
        j0 = i0
        do
          k0 = 2*j0
          if (k0 > n0) exit
          if (k0 < n0) then
            if (lpt_after(list(k0+1), list(k0))) k0 = k0 + 1
          endif
          if (.not. lpt_after(list(k0), list(j0))) exit
          t0 = list(j0)
          list(j0) = list(k0)
          list(k0) = t0
          j0 = k0
        enddo
      enddo
      do i0 = n0, 2, -1
        t0 = list(1)
        list(1) = list(i0)
        list(i0) = t0
        j0 = 1
        do
          k0 = 2*j0
          if (k0 > i0 - 1) exit
          if (k0 < i0 - 1) then
            if (lpt_after(list(k0+1), list(k0))) k0 = k0 + 1
          endif
          if (.not. lpt_after(list(k0), list(j0))) exit
          t0 = list(j0)
          list(j0) = list(k0)
          list(k0) = t0
          j0 = k0
        enddo
      enddo
    end subroutine mf_sort_lpt

    !> supernode a0 follows b0 in the LPT order (lighter subtree, larger index on ties)
    logical function lpt_after(a0, b0)
      integer(kind=kint), intent(in) :: a0, b0
      lpt_after = (wt(a0) < wt(b0)) .or. (wt(a0) == wt(b0) .and. a0 > b0)
    end function lpt_after

  end subroutine hecmw_mf_dist_map_build

  !> Split the rank range [r0, r0+np) among the given supernodes proportionally to their
  !> subtree weights, by cumulative integer arithmetic (deterministic). A zero or tiny
  !> weight still gets one rank, which may be shared with a neighbor.
  subroutine mf_map_split(wt, list, r0, np, rbeg, rcnt)
    implicit none
    integer(kind=8), intent(in) :: wt(:)
    integer(kind=kint), intent(in) :: list(:)
    integer(kind=kint), intent(in) :: r0, np
    integer(kind=kint), intent(inout) :: rbeg(:), rcnt(:)
    integer(kind=8) :: ctot, c
    integer(kind=kint) :: i, s, b0, b1

    ctot = 0
    do i = 1, size(list)
      ctot = ctot + wt(list(i))
    enddo
    c = 0
    do i = 1, size(list)
      s = list(i)
      if (ctot > 0) then
        ! rounded boundaries: a floor would push both halves of an even split onto the
        ! first rank whenever the cut misses an integer
        b0 = int((2_8*np*c + ctot)/(2_8*ctot), kind=kint)
        c = c + wt(s)
        b1 = int((2_8*np*c + ctot)/(2_8*ctot), kind=kint)
      else
        b0 = 0
        b1 = 0
      endif
      if (b0 > np - 1) b0 = np - 1
      if (b1 <= b0) b1 = b0 + 1
      rbeg(s) = r0 + b0
      rcnt(s) = min(b1, np) - b0
    enddo
  end subroutine mf_map_split

  !> The map of a factorization by the calling process alone, whatever the number of processes
  !> of the run: it owns every supernode, and no front is an upper front.
  subroutine hecmw_mf_dist_map_single(sym, map)
    implicit none
    type(hecmwST_mf_symbolic), intent(in) :: sym
    type(hecmwST_mf_map), intent(out) :: map
    integer(kind=kint) :: ns

    ns = sym%nsuper
    allocate(map%owner(ns), map%upper(ns), map%uplist(1), map%rbeg(ns), map%rcnt(ns))
    map%owner(1:ns) = 0
    map%upper(1:ns) = .false.
    map%rbeg(1:ns) = 0
    map%rcnt(1:ns) = 1
  end subroutine hecmw_mf_dist_map_single

  subroutine hecmw_mf_dist_map_finalize(map)
    implicit none
    type(hecmwST_mf_map), intent(inout) :: map

    map%nprocs = 1
    map%nupper = 0
    if (allocated(map%owner)) deallocate(map%owner)
    if (allocated(map%upper)) deallocate(map%upper)
    if (allocated(map%uplist)) deallocate(map%uplist)
    if (allocated(map%rbeg)) deallocate(map%rbeg)
    if (allocated(map%rcnt)) deallocate(map%rcnt)
  end subroutine hecmw_mf_dist_map_finalize

  !> Contribution row tiles of upper front s and their owning ranks. The boundaries ctb
  !> (0:ncbt) are offsets from the end of the fully summed part; they reproduce the front
  !> partition of the numeric stage, whose cuts beyond the fully summed part shift with the
  !> delayed growth ndel without changing, so senders and receivers of a contribution slice
  !> derive the same tiles before the front exists. Contiguous tile blocks go to the ranks
  !> of s proportionally to the trailing update weight rows x band width of a tile:
  !> contiguous, unlike a cyclic assignment, keeps the owner changes along an ascending
  !> tile walk (the backward solve token chain) at one per rank.
  subroutine hecmw_mf_dist_rowtiles(sym, map, tile, s, ndel, ncbt, ctb, towner)
    implicit none
    type(hecmwST_mf_symbolic), intent(in) :: sym
    type(hecmwST_mf_map), intent(in) :: map
    integer(kind=kint), intent(in) :: tile, s, ndel
    integer(kind=kint), intent(out) :: ncbt
    integer(kind=kint), allocatable, intent(inout) :: ctb(:)
    integer(kind=kint), allocatable, intent(inout) :: towner(:)
    integer(kind=kint) :: nown, nrow_nodes, ncol, i, k, nd, rel, cur, nr, t, b
    integer(kind=8) :: ctot, c, w

    nown = sym%sptr(s+1) - sym%sptr(s)
    nrow_nodes = sym%rptr(s+1) - sym%rptr(s)
    ncol = ndel
    do k = sym%sptr(s), sym%sptr(s+1) - 1
      ncol = ncol + sym%ndof(k)
    enddo
    if (allocated(ctb)) then
      if (size(ctb) < nrow_nodes - nown + 1) deallocate(ctb, towner)
    endif
    if (.not. allocated(ctb)) allocate(ctb(0:max(nrow_nodes - nown, 1)), towner(max(nrow_nodes - nown, 1)))
    ncbt = 0
    ctb(0) = 0
    rel = 0
    cur = 0
    do i = nown + 1, nrow_nodes
      nd = sym%ndof(sym%rlist(sym%rptr(s)+i-1))
      if (rel > cur .and. rel + nd - cur > tile) then
        ncbt = ncbt + 1
        ctb(ncbt) = rel
        cur = rel
      endif
      rel = rel + nd
    enddo
    if (rel > cur .or. ncbt == 0) then
      if (rel > 0) then
        ncbt = ncbt + 1
        ctb(ncbt) = rel
      endif
    endif
    if (ncbt == 0) return

    nr = map%rcnt(s)
    ctot = 0
    do t = 1, ncbt
      ctot = ctot + int(ctb(t) - ctb(t-1), 8)*(ncol + ctb(t))
    enddo
    c = 0
    do t = 1, ncbt
      w = int(ctb(t) - ctb(t-1), 8)*(ncol + ctb(t))
      b = int(((2_8*c + w)*nr)/(2_8*ctot), kind=kint)
      if (b > nr - 1) b = nr - 1
      towner(t) = map%rbeg(s) + b
      c = c + w
    enddo
  end subroutine hecmw_mf_dist_rowtiles

  !> 2D process grid pr x pc of the fully summed part of upper front s, from its fully
  !> summed tile count ntc (known to every rank of s after the child headers). The grid
  !> grows with the tile count at MF_2D_FSTPR tiles per rank up to the rank set of s and
  !> stays near square with pr >= pc; a 1 x 1 grid keeps the fully summed part on the
  !> master, reproducing the undistributed layout.
  subroutine hecmw_mf_dist_fsgrid(map, s, ntc, pr, pc)
    implicit none
    type(hecmwST_mf_map), intent(in) :: map
    integer(kind=kint), intent(in) :: s, ntc
    integer(kind=kint), intent(out) :: pr, pc
    integer(kind=kint) :: ng

    ng = (ntc*(ntc+1)/2) / MF_2D_FSTPR
    if (ng > map%rcnt(s)) ng = map%rcnt(s)
    if (ng < 1) ng = 1
    pc = 1
    do while ((pc+1)*(pc+1) <= ng)
      pc = pc + 1
    enddo
    pr = ng / pc
  end subroutine hecmw_mf_dist_fsgrid

  !> Owning rank of fully summed tile (i, j), j <= i, of upper front s on its pr x pc
  !> grid: block cyclic over the tile coordinates, the grid ranks being the ranks of s in
  !> ascending order with the master moved to the front (so grid position 0 is the master).
  function hecmw_mf_dist_fsrank(map, s, pr, pc, i, j) result(r)
    implicit none
    type(hecmwST_mf_map), intent(in) :: map
    integer(kind=kint), intent(in) :: s, pr, pc, i, j
    integer(kind=kint) :: r, gp

    gp = mod(i-1, pr)*pc + mod(j-1, pc)
    if (gp == 0) then
      r = map%owner(s)
    else
      r = map%rbeg(s) + gp - 1
      if (r >= map%owner(s)) r = r + 1
    endif
  end function hecmw_mf_dist_fsrank

  !> Broadcast the symbolic structure built on the root rank to all ranks. The int8
  !> estimates (factor_nnz, flops) are not transferred: nothing reads them off the root.
  subroutine hecmw_mf_dist_symbolic_bcast(sym, root)
    implicit none
    type(hecmwST_mf_symbolic), intent(inout) :: sym
    integer(kind=kint), intent(in) :: root
    integer(kind=kint) :: hdr(6)
    integer(kind=kint) :: n, ns, nrl, ncm, comm

    if (hecmw_comm_get_size() == 1) return
    comm = hecmw_comm_get_comm()
    if (hecmw_comm_get_rank() == root) then
      hdr(1) = sym%nnode
      hdr(2) = sym%nsuper
      hdr(3) = sym%nmerge
      hdr(4) = sym%max_front
      hdr(5) = sym%rptr(sym%nsuper+1) - 1
      hdr(6) = sym%cmap_ptr(sym%nsuper+1) - 1
    endif
    call hecmw_bcast_I_comm(hdr, 6, root, comm)
    n = hdr(1)
    ns = hdr(2)
    nrl = hdr(5)
    ncm = hdr(6)
    if (hecmw_comm_get_rank() /= root) then
      call hecmw_mf_symbolic_finalize(sym)
      sym%nnode = n
      sym%nsuper = ns
      sym%nmerge = hdr(3)
      sym%max_front = hdr(4)
      allocate(sym%perm(n), sym%invp(n), sym%ndof(n), sym%parent(n), sym%colcnt(n))
      allocate(sym%sptr(ns+1), sym%sparent(ns), sym%rptr(ns+1), sym%rlist(nrl))
      allocate(sym%cmap_ptr(ns+1), sym%cmap(max(ncm, 1)))
    endif
    call hecmw_bcast_I_comm(sym%perm, n, root, comm)
    call hecmw_bcast_I_comm(sym%invp, n, root, comm)
    call hecmw_bcast_I_comm(sym%ndof, n, root, comm)
    call hecmw_bcast_I_comm(sym%parent, n, root, comm)
    call hecmw_bcast_I_comm(sym%colcnt, n, root, comm)
    call hecmw_bcast_I_comm(sym%sptr, ns + 1, root, comm)
    call hecmw_bcast_I_comm(sym%sparent, ns, root, comm)
    call hecmw_bcast_I_comm(sym%rptr, ns + 1, root, comm)
    call hecmw_bcast_I_comm(sym%rlist, nrl, root, comm)
    call hecmw_bcast_I_comm(sym%cmap_ptr, ns + 1, root, comm)
    if (ncm > 0) call hecmw_bcast_I_comm(sym%cmap, ncm, root, comm)
  end subroutine hecmw_mf_dist_symbolic_bcast

  !> Gather the nonzero structure of the distributed matrix. The stream carries, per row, the
  !> neighbor count and the global column ids, and is kept in gmat until
  !> hecmw_mf_dist_gmat_part derives the partial profile and the value routing from it;
  !> only rank 0 builds the full matrix profile (structure only), which the ordering and the
  !> symbolic stage read. A row is a block row of hecMAT, and nothing but row_id and row_owner
  !> tells which row of the whole matrix it is, so the rows need not be the nodes of a mesh.
  !> The external rows of hecMAT are read only with shared: they then hold the share this rank
  !> adds to the row of the owner, as the contact terms do. Otherwise their values are
  !> incomplete copies of the owner's row and must not be added.
  subroutine hecmw_mf_dist_gmat_build(hecMAT, row_id, row_owner, shared, gmat)
    implicit none
    type(hecmwST_matrix), intent(in) :: hecMAT
    integer(kind=kint), intent(in) :: row_id(:)    !< id of every internal row, for the numbering (mf_gmat_order);
                                                   !< 0 for a row without one, which only its owner may have
    integer(kind=kint), intent(in) :: row_owner(:) !< local index of row j on its owner and the owner rank,
                                                   !< at (2j-1,2j) like node_ID of the mesh
    logical, intent(in) :: shared                  !< the external rows are shares of the owner's rows
    type(hecmwST_mf_gmat), intent(inout) :: gmat
    integer(kind=kint), allocatable :: ibuf(:), ilen(:), idisp(:)
    integer(kind=kint) :: np, me, comm, nr, ng, i, j, k, m, r, ptr, ncols, nl

    np = hecmw_comm_get_size()
    me = hecmw_comm_get_rank()
    comm = hecmw_comm_get_comm()
    nr = hecMAT%N
    if (shared) nr = hecMAT%NP
    call hecmw_mf_dist_gmat_finalize(gmat)
    allocate(gmat%nn(np), gmat%ndisp(np+1), gmat%nrow(np), gmat%vblk(np), ilen(np), idisp(np))
    call hecmw_allgather_int_1(hecMAT%N, gmat%nn, comm)
    gmat%ndisp(1) = 0
    do r = 1, np
      gmat%ndisp(r+1) = gmat%ndisp(r) + gmat%nn(r)
    enddo
    ng = gmat%ndisp(np+1)
    allocate(gmat%gid(ng))
    call hecmw_allgatherv_int(row_id, hecMAT%N, gmat%gid, gmat%nn, gmat%ndisp, comm)

    ! the global row of every row of the stream, still in the rank-concatenated numbering
    call hecmw_allgather_int_1(nr, gmat%nrow, comm)
    idisp(1) = 0
    do r = 2, np
      idisp(r) = idisp(r-1) + gmat%nrow(r-1)
    enddo
    allocate(gmat%srow(idisp(np) + gmat%nrow(np)), ibuf(max(nr, 1)))
    do i = 1, nr
      ibuf(i) = global_row(i)
    enddo
    call hecmw_allgatherv_int(ibuf, nr, gmat%srow, gmat%nrow, idisp, comm)
    deallocate(ibuf)

    ! the int stream: per row its column count and the global column ids
    m = nr + (hecMAT%indexL(nr) - hecMAT%indexL(0)) + (hecMAT%indexU(nr) - hecMAT%indexU(0))
    allocate(ibuf(max(m, 1)))
    ptr = 0
    do i = 1, nr
      ptr = ptr + 1
      ibuf(ptr) = (hecMAT%indexL(i) - hecMAT%indexL(i-1)) + (hecMAT%indexU(i) - hecMAT%indexU(i-1))
      do k = hecMAT%indexL(i-1)+1, hecMAT%indexL(i)
        ptr = ptr + 1
        ibuf(ptr) = global_row(hecMAT%itemL(k))
      enddo
      do k = hecMAT%indexU(i-1)+1, hecMAT%indexU(i)
        ptr = ptr + 1
        ibuf(ptr) = global_row(hecMAT%itemU(k))
      enddo
    enddo
    call hecmw_allgather_int_1(m, ilen, comm)
    idisp(1) = 0
    do r = 2, np
      idisp(r) = idisp(r-1) + ilen(r-1)
    enddo
    allocate(gmat%stream(idisp(np) + ilen(np)))
    call hecmw_allgatherv_int(ibuf, m, gmat%stream, ilen, idisp, comm)
    deallocate(ibuf)
    ! per row one diagonal block plus the neighbor blocks, so the block count of a rank
    ! equals its int stream length
    gmat%vblk(1:np) = ilen(1:np)
    gmat%nblk = idisp(np) + ilen(np)
    deallocate(ilen, idisp)

    ! number the rows and translate the stream into the numbering
    call mf_gmat_order(gmat, ng)
    ptr = 0
    do i = 1, size(gmat%srow)
      gmat%srow(i) = gmat%g2s(gmat%srow(i))
      ncols = gmat%stream(ptr+1)
      do j = 1, ncols
        gmat%stream(ptr+1+j) = gmat%g2s(gmat%stream(ptr+1+j))
      enddo
      ptr = ptr + 1 + ncols
    enddo
    call mf_gmat_merge(gmat, ng)

    gmat%mat%N = ng
    gmat%mat%NP = ng
    gmat%mat%NDOF = hecMAT%NDOF
    nullify(gmat%mat%indexL, gmat%mat%indexU, gmat%mat%itemL, gmat%mat%itemU)
    nullify(gmat%mat%D, gmat%mat%AL, gmat%mat%AU)
    nullify(gmat%mat%B, gmat%mat%X, gmat%mat%A, gmat%mat%indexA, gmat%mat%itemA)
    if (me /= 0) return

    ! the full profile of rank 0
    allocate(gmat%mat%indexL(0:ng), gmat%mat%indexU(0:ng))
    gmat%mat%indexL(0) = 0
    gmat%mat%indexU(0) = 0
    do i = 1, ng
      nl = count(gmat%rcol(gmat%rptr(i-1)+1:gmat%rptr(i)) < i)
      gmat%mat%indexL(i) = gmat%mat%indexL(i-1) + nl
      gmat%mat%indexU(i) = gmat%mat%indexU(i-1) + gmat%rptr(i) - gmat%rptr(i-1) - nl
    enddo
    gmat%mat%NPL = gmat%mat%indexL(ng)
    gmat%mat%NPU = gmat%mat%indexU(ng)
    allocate(gmat%mat%itemL(max(gmat%mat%NPL, 1)), gmat%mat%itemU(max(gmat%mat%NPU, 1)))
    do i = 1, ng
      ptr = gmat%rptr(i-1)
      nl = gmat%mat%indexL(i) - gmat%mat%indexL(i-1)
      gmat%mat%itemL(gmat%mat%indexL(i-1)+1:gmat%mat%indexL(i)) = gmat%rcol(ptr+1:ptr+nl)
      gmat%mat%itemU(gmat%mat%indexU(i-1)+1:gmat%mat%indexU(i)) = gmat%rcol(ptr+nl+1:gmat%rptr(i))
    enddo

  contains

    !> row of the rank-concatenated numbering for local row j0: an internal row by the rank
    !> offset, an external row through its owner
    function global_row(j0) result(g0)
      integer(kind=kint), intent(in) :: j0
      integer(kind=kint) :: g0

      if (j0 <= hecMAT%N) then
        g0 = gmat%ndisp(me+1) + j0
      else
        g0 = gmat%ndisp(row_owner(2*j0) + 1) + row_owner(2*j0-1)
      endif
    end function global_row

  end subroutine hecmw_mf_dist_gmat_build

  !> Number the global rows (g2s) and sort gid by the numbers. The numbers come from the ids,
  !> not from the rank concatenation, so the ordering input does not depend on the process count
  !> or the partitioning: the rows with an id come first, by ascending id, the rows of one id in
  !> the order of their rank; the rows without an id (0), as the Lagrange multipliers, follow by
  !> the ids of the rows they are coupled to, compared from the smallest id on. Two rows without
  !> an id that are coupled to the same rows keep their order in the rank concatenation.
  subroutine mf_gmat_order(gmat, ng)
    implicit none
    type(hecmwST_mf_gmat), intent(inout) :: gmat
    integer(kind=kint), intent(in) :: ng
    integer(kind=kint), allocatable :: idx(:), kptr(:), kid(:)
    integer(kind=kint) :: i, j, k, l, t, row, ptr, ncols

    ! the ids a row without an id is coupled to, ascending
    allocate(kptr(0:ng))
    kptr(0:ng) = 0
    if (any(gmat%gid(1:ng) == 0)) then
      ptr = 0
      do i = 1, size(gmat%srow)
        row = gmat%srow(i)
        ncols = gmat%stream(ptr+1)
        if (gmat%gid(row) == 0) kptr(row) = ncols
        ptr = ptr + 1 + ncols
      enddo
      do i = 1, ng
        kptr(i) = kptr(i-1) + kptr(i)
      enddo
    endif
    allocate(kid(max(kptr(ng), 1)))
    if (kptr(ng) > 0) then
      ptr = 0
      do i = 1, size(gmat%srow)
        row = gmat%srow(i)
        ncols = gmat%stream(ptr+1)
        if (gmat%gid(row) == 0) then
          do j = 1, ncols
            t = gmat%gid(gmat%stream(ptr+1+j))
            k = kptr(row-1) + j
            do l = k - 1, kptr(row-1) + 1, -1
              if (kid(l) <= t) exit
              kid(l+1) = kid(l)
            enddo
            kid(l+1) = t
          enddo
        endif
        ptr = ptr + 1 + ncols
      enddo
    endif

    ! heapsort
    allocate(idx(ng), gmat%g2s(ng))
    do i = 1, ng
      idx(i) = i
    enddo
    do i = ng/2, 1, -1
      call sift(i, ng)
    enddo
    do i = ng, 2, -1
      t = idx(1)
      idx(1) = idx(i)
      idx(i) = t
      call sift(1, i-1)
    enddo
    do i = 1, ng
      gmat%g2s(idx(i)) = i
    enddo
    do i = 1, ng
      idx(i) = gmat%gid(idx(i))
    enddo
    gmat%gid(1:ng) = idx(1:ng)
    deallocate(idx, kptr, kid)

  contains

    subroutine sift(s0, e0)
      integer(kind=kint), intent(in) :: s0, e0
      integer(kind=kint) :: p0, c0, t0
      p0 = s0
      do
        c0 = 2*p0
        if (c0 > e0) exit
        if (c0 < e0) then
          if (after(idx(c0+1), idx(c0))) c0 = c0 + 1
        endif
        if (.not. after(idx(c0), idx(p0))) exit
        t0 = idx(p0)
        idx(p0) = idx(c0)
        idx(c0) = t0
        p0 = c0
      enddo
    end subroutine sift

    !> row a0 is numbered after row b0
    logical function after(a0, b0)
      integer(kind=kint), intent(in) :: a0, b0
      integer(kind=kint) :: na0, nb0, l0
      after = a0 > b0
      if (gmat%gid(a0) /= gmat%gid(b0)) then
        after = gmat%gid(a0) == 0 .or. (gmat%gid(b0) /= 0 .and. gmat%gid(a0) > gmat%gid(b0))
      else if (gmat%gid(a0) == 0) then
        na0 = kptr(a0) - kptr(a0-1)
        nb0 = kptr(b0) - kptr(b0-1)
        do l0 = 1, min(na0, nb0)
          if (kid(kptr(a0-1)+l0) == kid(kptr(b0-1)+l0)) cycle
          after = kid(kptr(a0-1)+l0) > kid(kptr(b0-1)+l0)
          return
        enddo
        if (na0 /= nb0) after = na0 > nb0
      endif
    end function after

  end subroutine mf_gmat_order

  !> The columns of every global row without the diagonal, ascending (rptr/rcol): the union of the
  !> rows of the stream that stand for it, made structurally symmetric. An assembly can touch the
  !> row of a node another rank owns only one-sidedly (the fill of the contact elimination does),
  !> so the union is not always symmetric; a transposed position added here receives no block from
  !> the value exchange and stays zero.
  subroutine mf_gmat_merge(gmat, ng)
    implicit none
    type(hecmwST_mf_gmat), intent(inout) :: gmat
    integer(kind=kint), intent(in) :: ng
    integer(kind=kint), allocatable :: tptr(:), trow(:), rp(:), cols(:), xptr(:), xcol(:), fil(:)
    integer(kind=kint) :: ptr, i, j, k, l, g, ncols, pass

    ! the rows of every column, by a bucket sort of the stream
    allocate(tptr(0:ng), fil(ng))
    tptr(0:ng) = 0
    ptr = 0
    do i = 1, size(gmat%srow)
      ncols = gmat%stream(ptr+1)
      do j = 1, ncols
        g = gmat%stream(ptr+1+j)
        tptr(g) = tptr(g) + 1
      enddo
      ptr = ptr + 1 + ncols
    enddo
    do g = 1, ng
      tptr(g) = tptr(g-1) + tptr(g)
    enddo
    allocate(trow(max(tptr(ng), 1)))
    fil(1:ng) = tptr(0:ng-1)
    ptr = 0
    do i = 1, size(gmat%srow)
      ncols = gmat%stream(ptr+1)
      do j = 1, ncols
        g = gmat%stream(ptr+1+j)
        fil(g) = fil(g) + 1
        trow(fil(g)) = gmat%srow(i)
      enddo
      ptr = ptr + 1 + ncols
    enddo

    ! taking the columns in ascending order leaves the columns of a row ascending, and a column
    ! that several ranks have in the row comes again before the next one
    allocate(rp(0:ng))
    rp(0:ng) = 0
    fil(1:ng) = 0
    do g = 1, ng
      do k = tptr(g-1)+1, tptr(g)
        i = trow(k)
        if (fil(i) == g) cycle
        fil(i) = g
        rp(i) = rp(i) + 1
      enddo
    enddo
    do i = 1, ng
      rp(i) = rp(i-1) + rp(i)
    enddo
    allocate(cols(max(rp(ng), 1)))
    fil(1:ng) = rp(0:ng-1)
    do g = 1, ng
      do k = tptr(g-1)+1, tptr(g)
        i = trow(k)
        if (fil(i) > rp(i-1)) then
          if (cols(fil(i)) == g) cycle
        endif
        fil(i) = fil(i) + 1
        cols(fil(i)) = g
      enddo
    enddo
    deallocate(tptr, trow)

    ! the missing transposed positions. The row index i of the outer loop ascends, so row g is
    ! searched for column i from where the search for the previous one ended
    allocate(xptr(0:ng))
    xptr(0:ng) = 0
    do pass = 1, 2
      fil(1:ng) = rp(0:ng-1) + 1
      do i = 1, ng
        do k = rp(i-1)+1, rp(i)
          g = cols(k)
          do while (fil(g) <= rp(g))
            if (cols(fil(g)) >= i) exit
            fil(g) = fil(g) + 1
          enddo
          if (fil(g) <= rp(g)) then
            if (cols(fil(g)) == i) cycle
          endif
          if (pass == 1) then
            xptr(g) = xptr(g) + 1
          else
            xptr(g-1) = xptr(g-1) + 1
            xcol(xptr(g-1)) = i
          endif
        enddo
      enddo
      if (pass == 2) exit
      do g = 1, ng
        xptr(g) = xptr(g-1) + xptr(g)
      enddo
      if (xptr(ng) == 0) exit
      allocate(xcol(xptr(ng)))
      ! the second pass moves the start of a row to its end
    enddo
    if (.not. allocated(xcol)) then
      call move_alloc(rp, gmat%rptr)
      call move_alloc(cols, gmat%rcol)
      return
    endif

    ! merge them into the rows; xptr(g-1) is now the end of the missing columns of row g
    allocate(gmat%rptr(0:ng), gmat%rcol(rp(ng) + size(xcol)))
    gmat%rptr(0) = 0
    ptr = 0
    l = 1
    do g = 1, ng
      k = rp(g-1) + 1
      do while (k <= rp(g) .or. l <= xptr(g-1))
        ptr = ptr + 1
        if (l > xptr(g-1)) then
          gmat%rcol(ptr) = cols(k)
          k = k + 1
        else if (k > rp(g)) then
          gmat%rcol(ptr) = xcol(l)
          l = l + 1
        else if (cols(k) < xcol(l)) then
          gmat%rcol(ptr) = cols(k)
          k = k + 1
        else
          gmat%rcol(ptr) = xcol(l)
          l = l + 1
        endif
      enddo
      gmat%rptr(g) = ptr
    enddo
    deallocate(rp, cols, xptr, xcol, fil)
  end subroutine mf_gmat_merge

  !> Derive from the mapping the partial profile of this rank and the value routing, and
  !> drop the gathered structure (rank 0 also drops the full profile the ordering has read).
  !> A block pair belongs to the supernode of its earlier column and is held by
  !> the rank set of that supernode, a delay-proof superset of the per-entry owners; the
  !> index arrays keep the full length, the retained columns of a row are sorted ascending
  !> like the full profile, and D stays full length with the dropped blocks zeroed. The
  !> send and receive lists both enumerate the blocks of a source in its stream order, so
  !> the value transfer needs no structure traffic.
  subroutine hecmw_mf_dist_gmat_part(sym, map, gmat)
    implicit none
    type(hecmwST_mf_symbolic), intent(in) :: sym
    type(hecmwST_mf_map), intent(in) :: map
    type(hecmwST_mf_gmat), intent(inout) :: gmat
    integer(kind=kint), allocatable :: c2s(:), sptr(:)
    logical, allocatable :: filled(:)
    integer(kind=kint) :: np, me, ng, nd2, i, j, k, r, g, b, ptr, ptr0, k0, ncols, grow
    integer(kind=kint) :: ka, nl, nu, nrecv, r0, nr0, d

    np = map%nprocs
    me = map%myrank
    ng = gmat%ndisp(np+1)
    nd2 = gmat%mat%NDOF * gmat%mat%NDOF
    if (associated(gmat%mat%indexL)) then
      deallocate(gmat%mat%indexL, gmat%mat%indexU, gmat%mat%itemL, gmat%mat%itemU)
    endif
    allocate(c2s(sym%nnode))
    call mf_gmat_c2s(sym, c2s)

    ! the retained columns, kept in the ascending order of the full rows
    allocate(gmat%mat%indexL(0:ng), gmat%mat%indexU(0:ng))
    gmat%mat%indexL(0) = 0
    gmat%mat%indexU(0) = 0
    do i = 1, ng
      ka = sym%invp(i)
      nl = 0
      nu = 0
      do k = gmat%rptr(i-1)+1, gmat%rptr(i)
        g = gmat%rcol(k)
        if (.not. mine(ka, sym%invp(g))) cycle
        if (g < i) then
          nl = nl + 1
        else
          nu = nu + 1
        endif
      enddo
      gmat%mat%indexL(i) = gmat%mat%indexL(i-1) + nl
      gmat%mat%indexU(i) = gmat%mat%indexU(i-1) + nu
    enddo
    gmat%mat%NPL = gmat%mat%indexL(ng)
    gmat%mat%NPU = gmat%mat%indexU(ng)
    allocate(gmat%mat%itemL(max(gmat%mat%NPL, 1)), gmat%mat%itemU(max(gmat%mat%NPU, 1)))
    nl = 0
    nu = 0
    do i = 1, ng
      ka = sym%invp(i)
      do k = gmat%rptr(i-1)+1, gmat%rptr(i)
        g = gmat%rcol(k)
        if (.not. mine(ka, sym%invp(g))) cycle
        if (g < i) then
          nl = nl + 1
          gmat%mat%itemL(nl) = g
        else
          nu = nu + 1
          gmat%mat%itemU(nu) = g
        endif
      enddo
    enddo
    allocate(gmat%mat%D(int(ng, 8)*nd2))
    allocate(gmat%mat%AL(max(int(gmat%mat%NPL, 8)*nd2, 1_8)))
    allocate(gmat%mat%AU(max(int(gmat%mat%NPU, 8)*nd2, 1_8)))
    ! the value exchange never writes the dropped diagonal blocks and the positions
    ! mf_gmat_merge added, so they must be zero
    gmat%mat%D(:) = 0.0d0
    gmat%mat%AL(:) = 0.0d0
    gmat%mat%AU(:) = 0.0d0

    ! count the received blocks per source, then record the landing slot of every one of them,
    ! following the stream order of its source. The blocks arrive by ascending rank, so the
    ! sum of the shares of a block is always made in the same order
    allocate(gmat%rcnt(np))
    ptr = 0
    k = 0
    do r = 1, np
      gmat%rcnt(r) = 0
      do i = 1, gmat%nrow(r)
        k = k + 1
        ka = sym%invp(gmat%srow(k))
        ncols = gmat%stream(ptr+1)
        if (mine(ka, ka)) gmat%rcnt(r) = gmat%rcnt(r) + 1
        do j = 1, ncols
          if (mine(ka, sym%invp(gmat%stream(ptr+1+j)))) gmat%rcnt(r) = gmat%rcnt(r) + 1
        enddo
        ptr = ptr + 1 + ncols
      enddo
    enddo
    nrecv = sum(gmat%rcnt(1:np))
    allocate(gmat%rdst(max(nrecv, 1)), filled(gmat%mat%NPL + gmat%mat%NPU + ng))
    filled(:) = .false.
    ptr = 0
    b = 0
    do k = 1, size(gmat%srow)
      grow = gmat%srow(k)
      ka = sym%invp(grow)
      ncols = gmat%stream(ptr+1)
      if (mine(ka, ka)) call land(gmat%mat%NPL + gmat%mat%NPU + grow)
      do j = 1, ncols
        g = gmat%stream(ptr+1+j)
        if (.not. mine(ka, sym%invp(g))) cycle
        if (g < grow) then
          call land(place(gmat%mat%itemL, gmat%mat%indexL(grow-1)+1, gmat%mat%indexL(grow), g))
        else
          call land(gmat%mat%NPL + place(gmat%mat%itemU, gmat%mat%indexU(grow-1)+1, gmat%mat%indexU(grow), g))
        endif
      enddo
      ptr = ptr + 1 + ncols
    enddo

    ! send side: the blocks of my stream segment by destination rank set, kept in the
    ! stream order within a destination
    allocate(gmat%scnt(np), sptr(np))
    gmat%scnt(1:np) = 0
    ptr0 = sum(gmat%vblk(1:me))
    k0 = sum(gmat%nrow(1:me))
    ptr = ptr0
    do i = 1, gmat%nrow(me+1)
      ka = sym%invp(gmat%srow(k0+i))
      ncols = gmat%stream(ptr+1)
      call destrange(ka, ka, r0, nr0)
      gmat%scnt(r0+1:r0+nr0) = gmat%scnt(r0+1:r0+nr0) + 1
      do j = 1, ncols
        call destrange(ka, sym%invp(gmat%stream(ptr+1+j)), r0, nr0)
        gmat%scnt(r0+1:r0+nr0) = gmat%scnt(r0+1:r0+nr0) + 1
      enddo
      ptr = ptr + 1 + ncols
    enddo
    sptr(1) = 0
    do r = 2, np
      sptr(r) = sptr(r-1) + gmat%scnt(r-1)
    enddo
    allocate(gmat%ssel(max(sptr(np) + gmat%scnt(np), 1)))
    ptr = ptr0
    b = 0
    do i = 1, gmat%nrow(me+1)
      ka = sym%invp(gmat%srow(k0+i))
      ncols = gmat%stream(ptr+1)
      b = b + 1
      call destrange(ka, ka, r0, nr0)
      do d = r0 + 1, r0 + nr0
        sptr(d) = sptr(d) + 1
        gmat%ssel(sptr(d)) = b
      enddo
      do j = 1, ncols
        b = b + 1
        call destrange(ka, sym%invp(gmat%stream(ptr+1+j)), r0, nr0)
        do d = r0 + 1, r0 + nr0
          sptr(d) = sptr(d) + 1
          gmat%ssel(sptr(d)) = b
        enddo
      enddo
      ptr = ptr + 1 + ncols
    enddo
    deallocate(gmat%stream, gmat%srow, gmat%rptr, gmat%rcol, c2s, sptr, filled)

  contains

    !> this rank holds the pair at permuted column positions (ka0, kb0)
    logical function mine(ka0, kb0)
      integer(kind=kint), intent(in) :: ka0, kb0
      integer(kind=kint) :: s0
      s0 = c2s(min(ka0, kb0))
      mine = me >= map%rbeg(s0) .and. me < map%rbeg(s0) + map%rcnt(s0)
    end function mine

    !> rank range holding the pair at permuted column positions (ka0, kb0)
    subroutine destrange(ka0, kb0, r1, nr1)
      integer(kind=kint), intent(in) :: ka0, kb0
      integer(kind=kint), intent(out) :: r1, nr1
      integer(kind=kint) :: s0
      s0 = c2s(min(ka0, kb0))
      r1 = map%rbeg(s0)
      nr1 = map%rcnt(s0)
    end subroutine destrange

    !> the next received block goes to slot0: stored there by the first block of the slot, added
    !> by the later ones
    subroutine land(slot0)
      integer(kind=kint), intent(in) :: slot0
      b = b + 1
      gmat%rdst(b) = merge(-slot0, slot0, filled(slot0))
      filled(slot0) = .true.
    end subroutine land

    !> position of column g0 in the ascending items lo0..hi0, which contain it
    function place(item0, lo0, hi0, g0) result(p0)
      integer(kind=kint), pointer, intent(in) :: item0(:)
      integer(kind=kint), intent(in) :: lo0, hi0, g0
      integer(kind=kint) :: p0, l0, h0
      l0 = lo0
      h0 = hi0
      do while (l0 < h0)
        p0 = (l0 + h0) / 2
        if (item0(p0) < g0) then
          l0 = p0 + 1
        else
          h0 = p0
        endif
      enddo
      p0 = l0
    end function place

  end subroutine hecmw_mf_dist_gmat_part

  !> Move the values to their holding ranks through the routing of hecmw_mf_dist_gmat_part
  !> (built once per structure): the local block stream is packed by destination, exchanged all
  !> to all and scattered into the partial arrays, where the shares of a block are summed. Every
  !> retained slot is written on every call.
  subroutine hecmw_mf_dist_gmat_vals(hecMAT, gmat)
    implicit none
    type(hecmwST_matrix), intent(in) :: hecMAT
    type(hecmwST_mf_gmat), intent(inout) :: gmat
    real(kind=kreal), allocatable :: vbuf(:), sbuf(:), rbuf(:)
    integer(kind=kint), allocatable :: scs(:), sdisp(:), rcs(:), rdisp(:)
    integer(kind=kint) :: np, me, comm, nd2, i, k, r, t, nsend, nrecv
    integer(kind=8) :: ptr, b, base

    np = hecmw_comm_get_size()
    me = hecmw_comm_get_rank()
    comm = hecmw_comm_get_comm()
    gmat%mat%symmetric = hecMAT%symmetric
    nd2 = hecMAT%NDOF * hecMAT%NDOF
    allocate(vbuf(max(int(gmat%vblk(me+1), 8)*nd2, 1_8)))
    ptr = 0
    do i = 1, gmat%nrow(me+1)
      vbuf(ptr+1:ptr+nd2) = hecMAT%D(int(i-1, 8)*nd2+1:int(i, 8)*nd2)
      ptr = ptr + nd2
      do k = hecMAT%indexL(i-1)+1, hecMAT%indexL(i)
        vbuf(ptr+1:ptr+nd2) = hecMAT%AL(int(k-1, 8)*nd2+1:int(k, 8)*nd2)
        ptr = ptr + nd2
      enddo
      do k = hecMAT%indexU(i-1)+1, hecMAT%indexU(i)
        vbuf(ptr+1:ptr+nd2) = hecMAT%AU(int(k-1, 8)*nd2+1:int(k, 8)*nd2)
        ptr = ptr + nd2
      enddo
    enddo
    allocate(scs(np), sdisp(np), rcs(np), rdisp(np))
    nsend = 0
    nrecv = 0
    do r = 1, np
      scs(r) = gmat%scnt(r) * nd2
      rcs(r) = gmat%rcnt(r) * nd2
      sdisp(r) = nsend * nd2
      rdisp(r) = nrecv * nd2
      nsend = nsend + gmat%scnt(r)
      nrecv = nrecv + gmat%rcnt(r)
    enddo
    allocate(sbuf(max(int(nsend, 8)*nd2, 1_8)), rbuf(max(int(nrecv, 8)*nd2, 1_8)))
    do i = 1, nsend
      b = int(gmat%ssel(i) - 1, 8)*nd2
      base = int(i-1, 8)*nd2
      sbuf(base+1:base+nd2) = vbuf(b+1:b+nd2)
    enddo
    call hecmw_alltoallv_real(sbuf, scs, sdisp, rbuf, rcs, rdisp, comm)
    do b = 1, nrecv
      t = abs(gmat%rdst(b))
      base = (b-1)*nd2
      if (t <= gmat%mat%NPL) then
        call put_block(gmat%mat%AL, t, gmat%rdst(b) < 0)
      else if (t <= gmat%mat%NPL + gmat%mat%NPU) then
        call put_block(gmat%mat%AU, t - gmat%mat%NPL, gmat%rdst(b) < 0)
      else
        call put_block(gmat%mat%D, t - gmat%mat%NPL - gmat%mat%NPU, gmat%rdst(b) < 0)
      endif
    enddo
    deallocate(vbuf, sbuf, rbuf, scs, sdisp, rcs, rdisp)

  contains

    !> store the received block at base in block t0 of a, or add it
    subroutine put_block(a, t0, add)
      real(kind=kreal), pointer, intent(in) :: a(:)
      integer(kind=kint), intent(in) :: t0
      logical, intent(in) :: add
      integer(kind=8) :: b0
      b0 = int(t0-1, 8)*nd2
      if (add) then
        a(b0+1:b0+nd2) = a(b0+1:b0+nd2) + rbuf(base+1:base+nd2)
      else
        a(b0+1:b0+nd2) = rbuf(base+1:base+nd2)
      endif
    end subroutine put_block

  end subroutine hecmw_mf_dist_gmat_vals

  !> r = b - A x for the whole vectors, in the row numbering of the factorization. On one
  !> process mat is the whole matrix. Otherwise it is the part of hecmw_mf_dist_gmat_part: a
  !> block several ranks hold is used by one of them, chosen by its row, the products are summed
  !> over the ranks, and r is the same on all of them.
  subroutine hecmw_mf_dist_resid(mat, sym, map, b, x, r)
    implicit none
    type(hecmwST_matrix), intent(in) :: mat
    type(hecmwST_mf_symbolic), intent(in) :: sym
    type(hecmwST_mf_map), intent(in) :: map
    real(kind=kreal), intent(in) :: b(:)
    real(kind=kreal), intent(in) :: x(:)
    real(kind=kreal), intent(out) :: r(:)
    integer(kind=kint), allocatable :: c2s(:)
    integer(kind=kint) :: nd, nd2, i, j, k, d, e
    integer(kind=8) :: ie, je, bs
    real(kind=kreal) :: s

    nd = mat%NDOF
    nd2 = nd*nd
    allocate(c2s(sym%nnode))
    call mf_gmat_c2s(sym, c2s)
    ! a row is summed from its diagonal block on, as the matrix vector products of HEC-MW do
    !$omp parallel do default(shared) private(i, j, k, d, e, ie, je, bs, s)
    do i = 1, mat%N
      ie = int(i-1, 8)*nd
      r(ie+1:ie+nd) = 0.0d0
      if (mf_pair_rank(sym, map, c2s, i, i) == map%myrank) then
        bs = int(i-1, 8)*nd2
        do d = 1, nd
          s = 0.0d0
          do e = 1, nd
            s = s + mat%D(bs+(d-1)*nd+e)*x(ie+e)
          enddo
          r(ie+d) = s
        enddo
      endif
      do k = mat%indexL(i-1)+1, mat%indexL(i)
        j = mat%itemL(k)
        if (mf_pair_rank(sym, map, c2s, i, j) /= map%myrank) cycle
        je = int(j-1, 8)*nd
        bs = int(k-1, 8)*nd2
        do d = 1, nd
          s = r(ie+d)
          do e = 1, nd
            s = s + mat%AL(bs+(d-1)*nd+e)*x(je+e)
          enddo
          r(ie+d) = s
        enddo
      enddo
      do k = mat%indexU(i-1)+1, mat%indexU(i)
        j = mat%itemU(k)
        if (mf_pair_rank(sym, map, c2s, i, j) /= map%myrank) cycle
        je = int(j-1, 8)*nd
        bs = int(k-1, 8)*nd2
        do d = 1, nd
          s = r(ie+d)
          do e = 1, nd
            s = s + mat%AU(bs+(d-1)*nd+e)*x(je+e)
          enddo
          r(ie+d) = s
        enddo
      enddo
    enddo
    !$omp end parallel do
    if (map%nprocs > 1) call hecmw_allreduce_R_comm(r, mat%N*nd, hecmw_sum, map%comm)
    !$omp parallel do
    do i = 1, mat%N*nd
      r(i) = b(i) - r(i)
    enddo
    !$omp end parallel do
    deallocate(c2s)
  end subroutine hecmw_mf_dist_resid

  !> The rank that uses the block of row i and column j in hecmw_mf_dist_resid: one of those
  !> that hold it.
  pure function mf_pair_rank(sym, map, c2s, i, j) result(r)
    implicit none
    type(hecmwST_mf_symbolic), intent(in) :: sym
    type(hecmwST_mf_map), intent(in) :: map
    integer(kind=kint), intent(in) :: c2s(:)
    integer(kind=kint), intent(in) :: i, j
    integer(kind=kint) :: r, s

    s = c2s(min(sym%invp(i), sym%invp(j)))
    r = map%rbeg(s) + mod(i, map%rcnt(s))
  end function mf_pair_rank

  !> Where global row g comes from: the rank that owns it, and its place there among the internal
  !> rows of the same id.
  subroutine hecmw_mf_dist_gmat_origin(gmat, g, rank, place)
    implicit none
    type(hecmwST_mf_gmat), intent(in) :: gmat
    integer(kind=kint), intent(in) :: g
    integer(kind=kint), intent(out) :: rank
    integer(kind=kint), intent(out) :: place
    integer(kind=kint) :: r, k

    rank = 0
    place = 0
    do r = 1, size(gmat%nn)
      place = 0
      do k = gmat%ndisp(r)+1, gmat%ndisp(r+1)
        if (gmat%gid(gmat%g2s(k)) == gmat%gid(g)) place = place + 1
        if (gmat%g2s(k) == g) then
          rank = r - 1
          return
        endif
      enddo
    enddo
  end subroutine hecmw_mf_dist_gmat_origin

  !> Words this rank holds for the matrix (the values with the integer structure and
  !> routing at two integers per word) and the words the replicated design held per rank,
  !> for the memory log.
  subroutine hecmw_mf_dist_gmat_words(gmat, wpart, wrepl)
    implicit none
    type(hecmwST_mf_gmat), intent(in) :: gmat
    integer(kind=8), intent(out) :: wpart, wrepl
    integer(kind=8) :: ng, ni, nd2

    ng = size(gmat%mat%indexL, kind=8) - 1
    nd2 = int(gmat%mat%NDOF, 8)**2
    wpart = size(gmat%mat%D, kind=8) + size(gmat%mat%AL, kind=8) + size(gmat%mat%AU, kind=8)
    ni = 2*(ng+1) + size(gmat%mat%itemL, kind=8) + size(gmat%mat%itemU, kind=8) &
      + size(gmat%ssel, kind=8) + size(gmat%rdst, kind=8) &
      + size(gmat%scnt, kind=8) + size(gmat%rcnt, kind=8) + 3*size(gmat%nn, kind=8) + 1
    wpart = wpart + (ni + 1)/2
    wrepl = int(gmat%nblk, 8)*nd2 + (int(gmat%nblk, 8) - ng + 2*(ng+1) + int(gmat%nblk, 8) + 1)/2
  end subroutine hecmw_mf_dist_gmat_words

  !> Supernode of every permuted column position, from the own column ranges of sym.
  subroutine mf_gmat_c2s(sym, c2s)
    implicit none
    type(hecmwST_mf_symbolic), intent(in) :: sym
    integer(kind=kint), intent(out) :: c2s(:)
    integer(kind=kint) :: s, k

    do s = 1, sym%nsuper
      do k = sym%sptr(s), sym%sptr(s+1) - 1
        c2s(k) = s
      enddo
    enddo
  end subroutine mf_gmat_c2s

  !> Extract from the replicated matrix the part this rank reads under the distribution:
  !> the block pairs of the own columns of its supernodes. A pair belongs to the supernode
  !> of its earlier column in the elimination order; a single-rank supernode keeps its
  !> pairs on its rank, an upper front on its whole rank set, a superset of the per-entry
  !> owners that stays valid under any delayed growth. The index arrays keep the full
  !> length and the retained blocks keep their original order within a row, so the
  !> factorization reads bitwise the same values; D stays full length with the dropped
  !> blocks zeroed, an O(n) vector-class array indexed in place by the shared assembly.
  subroutine hecmw_mf_dist_gmat_extract(full, sym, map, part)
    implicit none
    type(hecmwST_matrix), intent(in) :: full
    type(hecmwST_mf_symbolic), intent(in) :: sym
    type(hecmwST_mf_map), intent(in) :: map
    type(hecmwST_matrix), intent(inout) :: part
    integer(kind=kint), allocatable :: c2s(:)
    integer(kind=kint) :: me, nd2, ng, i, k, ka, nl, nu
    integer(kind=8) :: bs, bd

    me = map%myrank
    nd2 = full%NDOF * full%NDOF
    ng = full%NP
    part%N = full%N
    part%NP = full%NP
    part%NDOF = full%NDOF
    part%symmetric = full%symmetric
    allocate(c2s(sym%nnode))
    call mf_gmat_c2s(sym, c2s)
    allocate(part%indexL(0:ng), part%indexU(0:ng))
    part%indexL(0) = 0
    part%indexU(0) = 0
    do i = 1, ng
      ka = sym%invp(i)
      nl = 0
      do k = full%indexL(i-1)+1, full%indexL(i)
        if (mine(ka, sym%invp(full%itemL(k)))) nl = nl + 1
      enddo
      nu = 0
      do k = full%indexU(i-1)+1, full%indexU(i)
        if (mine(ka, sym%invp(full%itemU(k)))) nu = nu + 1
      enddo
      part%indexL(i) = part%indexL(i-1) + nl
      part%indexU(i) = part%indexU(i-1) + nu
    enddo
    part%NPL = part%indexL(ng)
    part%NPU = part%indexU(ng)
    allocate(part%itemL(max(part%NPL, 1)), part%itemU(max(part%NPU, 1)))
    allocate(part%D(int(ng, 8)*nd2))
    allocate(part%AL(max(int(part%NPL, 8)*nd2, 1_8)))
    allocate(part%AU(max(int(part%NPU, 8)*nd2, 1_8)))
    nullify(part%B, part%X, part%A, part%indexA, part%itemA)
    nl = 0
    nu = 0
    do i = 1, ng
      ka = sym%invp(i)
      bd = int(i-1, 8)*nd2
      if (mine(ka, ka)) then
        part%D(bd+1:bd+nd2) = full%D(bd+1:bd+nd2)
      else
        part%D(bd+1:bd+nd2) = 0.0d0
      endif
      do k = full%indexL(i-1)+1, full%indexL(i)
        if (.not. mine(ka, sym%invp(full%itemL(k)))) cycle
        nl = nl + 1
        part%itemL(nl) = full%itemL(k)
        bs = int(k-1, 8)*nd2
        bd = int(nl-1, 8)*nd2
        part%AL(bd+1:bd+nd2) = full%AL(bs+1:bs+nd2)
      enddo
      do k = full%indexU(i-1)+1, full%indexU(i)
        if (.not. mine(ka, sym%invp(full%itemU(k)))) cycle
        nu = nu + 1
        part%itemU(nu) = full%itemU(k)
        bs = int(k-1, 8)*nd2
        bd = int(nu-1, 8)*nd2
        part%AU(bd+1:bd+nd2) = full%AU(bs+1:bs+nd2)
      enddo
    enddo
    deallocate(c2s)

  contains

    !> this rank holds the pair at permuted column positions (ka0, kb0)
    logical function mine(ka0, kb0)
      integer(kind=kint), intent(in) :: ka0, kb0
      integer(kind=kint) :: s0
      s0 = c2s(min(ka0, kb0))
      mine = me >= map%rbeg(s0) .and. me < map%rbeg(s0) + map%rcnt(s0)
    end function mine

  end subroutine hecmw_mf_dist_gmat_extract

  !> Gather the internal parts of a distributed vector into the replicated global vector, in
  !> the global row numbering.
  subroutine hecmw_mf_dist_gather_vec(gmat, v, gv)
    implicit none
    type(hecmwST_mf_gmat), intent(in) :: gmat
    real(kind=kreal), intent(in) :: v(:)
    real(kind=kreal), intent(out) :: gv(:)
    real(kind=kreal), allocatable :: vg(:)
    integer(kind=kint), allocatable :: vlen(:), vdisp(:)
    integer(kind=kint) :: np, me, comm, nd, r, k, d, g

    np = hecmw_comm_get_size()
    me = hecmw_comm_get_rank()
    comm = hecmw_comm_get_comm()
    nd = gmat%mat%NDOF
    allocate(vlen(np), vdisp(np), vg(gmat%ndisp(np+1)*nd))
    do r = 1, np
      vlen(r) = gmat%nn(r) * nd
      vdisp(r) = gmat%ndisp(r) * nd
    enddo
    call hecmw_allgatherv_real(v, vlen(me+1), vg, vlen, vdisp, comm)
    ! scatter the gathered layout into the gid row numbering of the matrix
    do k = 1, gmat%ndisp(np+1)
      g = gmat%g2s(k)
      do d = 1, nd
        gv((g-1)*nd + d) = vg((k-1)*nd + d)
      enddo
    enddo
    deallocate(vlen, vdisp, vg)
  end subroutine hecmw_mf_dist_gather_vec

  !> Take the internal rows of this rank from the replicated global vector.
  subroutine hecmw_mf_dist_local_vec(gmat, gv, v)
    implicit none
    type(hecmwST_mf_gmat), intent(in) :: gmat
    real(kind=kreal), intent(in) :: gv(:)
    real(kind=kreal), intent(inout) :: v(:)
    integer(kind=kint) :: me, nd, i, d, g

    me = hecmw_comm_get_rank()
    nd = gmat%mat%NDOF
    do i = 1, gmat%nn(me+1)
      g = gmat%g2s(gmat%ndisp(me+1) + i)
      do d = 1, nd
        v((i-1)*nd + d) = gv((g-1)*nd + d)
      enddo
    enddo
  end subroutine hecmw_mf_dist_local_vec

  subroutine hecmw_mf_dist_gmat_finalize(gmat)
    implicit none
    type(hecmwST_mf_gmat), intent(inout) :: gmat

    gmat%nblk = 0
    if (allocated(gmat%nn)) then
      deallocate(gmat%nn, gmat%ndisp, gmat%nrow, gmat%vblk)
      if (allocated(gmat%stream)) deallocate(gmat%stream)
      if (allocated(gmat%srow)) deallocate(gmat%srow)
      if (allocated(gmat%rptr)) deallocate(gmat%rptr, gmat%rcol)
      if (allocated(gmat%gid)) deallocate(gmat%gid)
      if (allocated(gmat%g2s)) deallocate(gmat%g2s)
      if (allocated(gmat%scnt)) deallocate(gmat%scnt, gmat%ssel, gmat%rcnt, gmat%rdst)
      if (associated(gmat%mat%indexL)) then
        deallocate(gmat%mat%indexL, gmat%mat%indexU, gmat%mat%itemL, gmat%mat%itemU)
      endif
      if (associated(gmat%mat%D)) deallocate(gmat%mat%D, gmat%mat%AL, gmat%mat%AU)
      nullify(gmat%mat%indexL, gmat%mat%indexU, gmat%mat%itemL, gmat%mat%itemU)
      nullify(gmat%mat%D, gmat%mat%AL, gmat%mat%AU)
    endif
  end subroutine hecmw_mf_dist_gmat_finalize

end module hecmw_mf_dist
