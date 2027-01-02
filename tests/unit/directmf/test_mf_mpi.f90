!-------------------------------------------------------------------------------
! Copyright (c) 2026 FrontISTR Commons
! This software is released under the MIT License, see License.txt
!-------------------------------------------------------------------------------
!> Unit checks of the MPI distributed factorization and solve of hecmw_mf_numeric
!> (subtree-to-subcube mapping, fan-in upper fronts). Run under mpirun with any process
!> count; every rank builds the identical replicated matrix, the symbolic stage runs on
!> rank 0 and is broadcast, mirroring the driver flow. The distributed factorization is
!> fed the partial matrix of hecmw_mf_dist_gmat_extract, so the checks cover the partial
!> holding the driver path builds. Links against the hecmw library and LAPACK; see
!> CMakeLists.txt.
!>
!> For each case:
!>   (a) the relative residual of the serial run is below 1e-8 and the one of the distributed
!>       run matches the single process level
!>   (b) a repeated distributed factorization and solve is bitwise reproducible, also on one thread
!>       when the test runs on more
!>   (c) the returned solution is bitwise identical on every rank
!>   (d) the per-rank factor words sum to the serial factor words
!>   (e) the solution is compared bitwise with the serial (np=1 equivalent) run on the same
!>       structure: required at np=1, reported as bitwise_serial=T/F at np>1 (the cross-np
!>       agreement is a design goal, checked through this common reference)
!>   (g) the stored panels of the upper fronts sum to the serial ones and, when a front has
!>       contribution rows, are held by at least two ranks (the 1D row distribution works)
!>   (f) with BLR, iterative refinement with the distributed factor reaches 1e-10
!>   (h) the zerodiag cases (every diagonal block zero, so delayed pivots climb to the root
!>       and the distributed exchanges with delayed columns and the root final panel are
!>       exercised) fail unless delayed pivots occurred
!>   (i) the per-rank inertia counts sum to the serial ones
!> and separately:
!>   (r1), (r2) the BLR rank reuse (run_reuse_case)
!>   (j) the BLR compression of a tile holding a NaN or an Inf gives up
!>   (s1) to (s4) the global matrix from rows that several ranks share (run_shared_case)
!>   (z1), (z2) a singular matrix is reported alike by all ranks (run_singular_case)
!> A process grid with two columns (hecmw_mf_dist_fsgrid) needs 4 or more processes and a front
!> of 8 or more fully summed tiles; the zd_grid2d_d1_t2, zd_grid3d_d1_t3 and sad_grid2d_d3_t3 cases and
!> their LU counterparts update tiles on it.
program test_mf_mpi
  !$ use omp_lib
  use hecmw_util
  use m_hecmw_comm_f
  use hecmw_ordering
  use hecmw_mf_graph
  use hecmw_mf_symbolic
  use hecmw_mf_dist
  use hecmw_mf_numeric
  use hecmw_mf_kernel, only: hecmw_mf_kernel_compress
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf
  implicit none

  integer(kind=kint) :: nfail, ntest, me, np, ierr
  integer(kind=8) :: seed
  real(kind=kreal), parameter :: irtol = 1.0d-10

  call MPI_Init(ierr)
  call hecmw_init_nocontrol
  me = hecmw_comm_get_rank()
  np = hecmw_comm_get_size()
  nfail = 0
  ntest = 0
  seed = 31415

  call run_case('spd_grid3d_d3_metis_t16',   'randspd',   3, 7, 6, 5, 3, 5, 16, 0, .false., 0.0d0)
  call run_case('spd_grid3d_d3_metis_t64',   'randspd',   3, 9, 8, 7, 3, 5, 64, 0, .false., 0.0d0)
  call run_case('sad_grid2d_d3_relax_t16',   'smoothsad', 2, 12, 10, 1, 3, 5, 16, 2, .false., 0.0d0)
  call run_case('lu_grid2d_d3_metis_t16',    'randoff',   2, 12, 10, 1, 3, 0, 16, 0, .false., 0.0d0)
  call run_case('blr_grid3d_d3_metis_t16',   'smoothspd', 3, 7, 6, 5, 3, 5, 16, 0, .true., 1.0d-8)
  call run_case('blrlu_grid3d_d3_metis_t16', 'smoothlu',  3, 7, 6, 5, 3, 5, 16, 0, .true., 1.0d-8)
  call run_case('zd_grid2d_d1_t8',    'zerodiag',   2, 16, 14, 1, 1, 5, 8, 0, .false., 0.0d0)
  call run_case('zd_grid2d_d3_t16',   'zerodiag',   2, 12, 10, 1, 3, 5, 16, 0, .false., 0.0d0)
  call run_case('zdlu_grid2d_d1_t8',  'zerodiaglu', 2, 16, 14, 1, 1, 5, 8, 0, .false., 0.0d0)
  call run_case('zdlu_grid2d_d3_t16', 'zerodiaglu', 2, 12, 10, 1, 3, 5, 16, 0, .false., 0.0d0)
  call run_case('zd_grid2d_d1_t2',    'zerodiag',   2, 16, 14, 1, 1, 5, 2, 0, .false., 0.0d0)
  call run_case('zd_grid2d_d1_t3',    'zerodiag',   2, 16, 14, 1, 1, 5, 3, 0, .false., 0.0d0)
  call run_case('zd_grid2d_d3_t3',    'zerodiag',   2, 12, 10, 1, 3, 5, 3, 0, .false., 0.0d0)
  call run_case('zdlu_grid2d_d3_t3',  'zerodiaglu', 2, 12, 10, 1, 3, 5, 3, 0, .false., 0.0d0)
  call run_case('zd_grid2d_d3_t5',    'zerodiag',   2, 12, 10, 1, 3, 5, 5, 0, .false., 0.0d0)
  call run_case('zd_grid2d_d3_t7',    'zerodiag',   2, 12, 10, 1, 3, 5, 7, 0, .false., 0.0d0)
  call run_case('zd_grid3d_d1_t3',    'zerodiag',   3, 7, 6, 5, 1, 5, 3, 0, .false., 0.0d0)
  call run_case('zd_grid3d_d3_t5',    'zerodiag',   3, 7, 6, 5, 3, 5, 5, 0, .false., 0.0d0)
  call run_case('sad_grid2d_d3_t3',   'smoothsad',  2, 12, 10, 1, 3, 5, 3, 2, .false., 0.0d0)
  call run_case('sad_grid2d_d3_t5',   'smoothsad',  2, 12, 10, 1, 3, 5, 5, 2, .false., 0.0d0)
  call run_case('zdblr_grid2d_d3_t3', 'zerodiag',   2, 12, 10, 1, 3, 5, 3, 0, .true., 1.0d-8)
  call run_case('zdblrlu_grid2d_d3_t3', 'zerodiaglu', 2, 12, 10, 1, 3, 5, 3, 0, .true., 1.0d-8)
  call run_case('zdblr_grid3d_d3_t5', 'zerodiag',   3, 7, 6, 5, 3, 5, 5, 0, .true., 1.0d-8)
  call run_case('zdlu_grid2d_d1_t2',  'zerodiaglu', 2, 16, 14, 1, 1, 5, 2, 0, .false., 0.0d0)
  call run_case('zdlu_grid3d_d1_t3',  'zerodiaglu', 3, 7, 6, 5, 1, 5, 3, 0, .false., 0.0d0)
  call run_case('nsd_grid2d_d3_t3',   'smoothnsd',  2, 12, 10, 1, 3, 5, 3, 2, .false., 0.0d0)
  call run_reuse_case('reuse_grid3d_d3_t16', 3, 7, 6, 5, 3, 5, 16)
  call run_compress_nonfinite('compress_nonfinite')
  call run_shared_case('shared_sad_d1', 'smoothsad', 1)
  call run_shared_case('shared_lu_d3',  'randoff',   3)
  call run_singular_case('singular_small', 'randspd', 16, 4, .false.)
  call run_singular_case('singular_large', 'randspd', 16, 4, .true.)
  call run_singular_case('singular_half',  'randspd', 12, 12, .false.)
  call run_singular_case('singular_half_lu', 'smoothlu', 12, 12, .false.)

  if (me == 0) write(*,'(a,i0,a,i0,a,i0)') 'test_mf_mpi: np=', np, ' failed ', nfail, ' of ', ntest
  call MPI_Finalize(ierr)
  if (nfail > 0) stop 1

contains

  subroutine run_case(name, kind, dim, nx, ny, nz, ndof, relax, tile, mstride, blr, eps)
    character(len=*), intent(in) :: name, kind
    integer(kind=kint), intent(in) :: dim, nx, ny, nz, ndof, relax, tile, mstride
    logical, intent(in) :: blr
    real(kind=kreal), intent(in) :: eps
    type(hecmwST_mf_graph) :: graph
    type(hecmwST_mf_symbolic) :: sym
    type(hecmwST_mf_map) :: map
    type(hecmwST_mf_factor) :: fct0, fct
    type(hecmwST_matrix) :: hecMAT, pmat
    integer(kind=kint), allocatable :: xadj(:), adjncy(:), perm(:), invp(:), nd(:)
    logical, allocatable :: ismult(:)
    real(kind=kreal), allocatable :: r(:), x0(:), x1(:), x2(:), dd(:)
    integer(kind=kint) :: n, it, ss, iw(1), iref(2), iw2(2), nthreads
    integer(kind=8) :: wref, wupref, wup
    logical :: hascb
    real(kind=kreal) :: resid0, resid, rir, bnrm, limit, w1(1)
    logical :: ok, bser
    character(len=8) :: sbser

    ntest = ntest + 1
    ok = .true.
    call make_graph(dim, nx, ny, nz, mstride, n, xadj, adjncy, ismult)
    allocate(nd(n), perm(n), invp(n))
    nd(1:n) = ndof
    call hecmw_mf_graph_set(graph, n, nd, xadj, adjncy)
    call make_matrix(n, ndof, xadj, adjncy, ismult, kind, hecMAT)

    ! symbolic on rank 0, broadcast (the driver flow)
    if (me == 0) then
      call hecmw_ordering_gen(n, n + (xadj(n+1)-1)/2, xadj, adjncy, perm, invp, 0, 0)
      call hecmw_mf_symbolic_build(graph, perm, relax, sym)
      if (blr) then
        call hecmw_mf_symbolic_cluster(graph, sym, perm)
        call hecmw_mf_symbolic_finalize(sym)
        call hecmw_mf_symbolic_build(graph, perm, relax, sym)
      endif
    endif
    call hecmw_mf_dist_symbolic_bcast(sym, 0)
    call hecmw_mf_dist_map_build(sym, map)
    call hecmw_mf_dist_gmat_extract(hecMAT, sym, map, pmat)

    allocate(x0(n*ndof), x1(n*ndof), x2(n*ndof), dd(n*ndof), r(n*ndof))
    bnrm = sqrt(dot_product(hecMAT%B, hecMAT%B))

    ! serial reference, run identically on every rank (equals the np=1 result by design)
    call hecmw_mf_numeric_init(graph, sym, tile, blr, merge(MF_BLR_ETA, 0, blr), fct0)
    fct0%blr = blr
    fct0%eps = eps
    call hecmw_mf_numeric_factor(hecMAT, sym, fct0, ierr)
    if (.not. reduced(ierr == 0)) then
      if (me == 0) write(*,'(a,a,a,i0)') '  ', name, ': serial factorization failed, ierr = ', ierr
      ok = .false.
    endif
    resid0 = 0.0d0
    wref = 0
    if (ok) then
      call hecmw_mf_numeric_solve(sym, fct0, hecMAT%B, x0)
      call residual(hecMAT, x0, r)
      resid0 = sqrt(dot_product(r, r)) / bnrm
      ! The limits of (a) follow this residual, so a wrong serial solve must not loosen them.
      if (.not. reduced(resid0 <= 1.0d-8)) then
        w1(1) = resid0
        call hecmw_allreduce_R_comm(w1, 1, hecmw_max, hecmw_comm_get_comm())
        if (me == 0) write(*,'(a,a,a,1pe12.4)') '  ', name, ': relative residual of the serial run = ', w1(1)
        ok = .false.
      endif
      wref = fct0%factor_words_act
      iref(1) = fct0%n_pos
      iref(2) = fct0%n_neg
      wupref = 0
      do it = 1, map%nupper
        wupref = wupref + hecmw_mf_numeric_front_words(fct0, map%uplist(it))
      enddo
    endif
    call hecmw_mf_numeric_finalize(fct0)

    ! distributed factorization and solve
    call hecmw_mf_numeric_init(graph, sym, tile, blr, merge(MF_BLR_ETA, 0, blr), fct, map)
    fct%blr = blr
    fct%eps = eps
    resid = 0.0d0
    if (ok) then
      call hecmw_mf_numeric_factor(pmat, sym, fct, ierr)
      if (ierr /= 0) then
        if (me == 0) write(*,'(a,a,a,i0)') '  ', name, ': distributed factorization failed, ierr = ', ierr
        ok = .false.
      endif
    endif
    if (ok) then
      call hecmw_mf_numeric_solve(sym, fct, hecMAT%B, x1)
      ! (a) residual at the single process level
      call residual(hecMAT, x1, r)
      resid = sqrt(dot_product(r, r)) / bnrm
      limit = 1.0d-9
      if (blr) limit = max(100.0d0*eps, 10.0d0*resid0)
      if (kind(1:8) == 'zerodiag') limit = max(1.0d-8, 100.0d0*resid0)
      if (.not. reduced(resid <= limit)) then
        w1(1) = resid
        call hecmw_allreduce_R_comm(w1, 1, hecmw_max, hecmw_comm_get_comm())
        if (me == 0) write(*,'(a,a,a,1pe12.4)') '  ', name, ': relative residual = ', w1(1)
        ok = .false.
      endif
    endif
    if (ok) then
      ! (b) repeated distributed run is bitwise reproducible
      call hecmw_mf_numeric_factor(pmat, sym, fct, ierr)
      call hecmw_mf_numeric_solve(sym, fct, hecMAT%B, x2)
      if (.not. reduced(all(x2 == x1) .and. ierr == 0)) then
        if (me == 0) write(*,'(a,a,a)') '  ', name, ': repeated distributed run is not bitwise reproducible'
        ok = .false.
      endif
      nthreads = 1
      !$ nthreads = omp_get_max_threads()
      if (nthreads > 1) then
        !$ call omp_set_num_threads(1)
        call hecmw_mf_numeric_factor(pmat, sym, fct, ierr)
        call hecmw_mf_numeric_solve(sym, fct, hecMAT%B, x2)
        !$ call omp_set_num_threads(nthreads)
        if (.not. reduced(all(x2 == x1) .and. ierr == 0)) then
          if (me == 0) write(*,'(a,a,a,i0,a)') '  ', name, ': the solutions on 1 and on ', nthreads, ' threads differ'
          ok = .false.
        endif
      endif
    endif
    if (ok) then
      ! (c) the solution is replicated bitwise across the ranks
      x2(1:n*ndof) = x1(1:n*ndof)
      call hecmw_allreduce_R_comm(x2, n*ndof, hecmw_max, hecmw_comm_get_comm())
      if (.not. reduced(all(x2 == x1))) then
        if (me == 0) write(*,'(a,a,a)') '  ', name, ': solution differs between ranks'
        ok = .false.
      endif
    endif
    if (ok) then
      ! (d) the per-rank factor words sum to the serial factor words
      w1(1) = real(fct%factor_words_act, kind=kreal)
      call hecmw_allreduce_R_comm(w1, 1, hecmw_sum, hecmw_comm_get_comm())
      if (nint(w1(1), kind=8) /= wref) then
        if (me == 0) write(*,'(a,a,a,i0,a,i0)') '  ', name, ': factor words sum ', nint(w1(1), kind=8), &
          ' vs serial ', wref
        ok = .false.
      endif
    endif
    if (ok) then
      ! (i) the per-rank inertia counts sum to the serial ones
      iw2(1) = fct%n_pos
      iw2(2) = fct%n_neg
      call hecmw_allreduce_I_comm(iw2, 2, hecmw_sum, hecmw_comm_get_comm())
      if (any(iw2 /= iref)) then
        if (me == 0) write(*,'(a,a,a,i0,a,i0,a,i0,a,i0)') '  ', name, ': inertia (+,-) = ', iw2(1), ',', iw2(2), &
          ' vs serial ', iref(1), ',', iref(2)
        ok = .false.
      endif
    endif
    if (ok) then
      ! (g) the upper front panels sum to the serial ones and are spread over the ranks
      wup = 0
      hascb = .false.
      do it = 1, map%nupper
        ss = map%uplist(it)
        wup = wup + hecmw_mf_numeric_front_words(fct, ss)
        if (sym%rptr(ss+1) - sym%rptr(ss) > sym%sptr(ss+1) - sym%sptr(ss)) hascb = .true.
      enddo
      w1(1) = real(wup, kind=kreal)
      call hecmw_allreduce_R_comm(w1, 1, hecmw_sum, hecmw_comm_get_comm())
      iw(1) = merge(1, 0, wup > 0)
      call hecmw_allreduce_I_comm(iw, 1, hecmw_sum, hecmw_comm_get_comm())
      if (nint(w1(1), kind=8) /= wupref .or. (np > 1 .and. hascb .and. iw(1) < 2)) then
        if (me == 0) write(*,'(a,a,a,i0,a,i0,a,i0)') '  ', name, ': upper front words ', nint(w1(1), kind=8), &
          ' vs serial ', wupref, ', holding ranks ', iw(1)
        ok = .false.
      endif
    endif
    if (ok .and. kind(1:8) == 'zerodiag') then
      ! (h) the case must exercise delayed pivots
      iw(1) = fct%n_delay
      call hecmw_allreduce_I_comm(iw, 1, hecmw_max, hecmw_comm_get_comm())
      if (iw(1) == 0) then
        if (me == 0) write(*,'(a,a,a)') '  ', name, ': no delayed pivots exercised'
        ok = .false.
      endif
    endif
    bser = .false.
    if (ok) then
      ! (e) bitwise agreement with the serial reference; required at np=1
      bser = reduced(all(x1 == x0))
      if (np == 1 .and. .not. bser) then
        if (me == 0) write(*,'(a,a,a)') '  ', name, ': np=1 run is not bitwise the serial one'
        ok = .false.
      endif
    endif
    rir = 0.0d0
    if (ok .and. blr) then
      ! (f) iterative refinement with the distributed factor
      x2(1:n*ndof) = x1(1:n*ndof)
      do it = 1, 40
        call residual(hecMAT, x2, r)
        rir = sqrt(dot_product(r, r)) / bnrm
        if (reduced(rir <= irtol)) exit
        call hecmw_mf_numeric_solve(sym, fct, r, dd)
        x2 = x2 + dd
      enddo
      if (.not. reduced(rir <= irtol)) then
        if (me == 0) write(*,'(a,a,a,1pe12.4)') '  ', name, ': refinement stalled at residual = ', rir
        ok = .false.
      endif
    endif

    iw(1) = merge(0, 1, ok)
    call hecmw_allreduce_I_comm(iw, 1, hecmw_max, hecmw_comm_get_comm())
    ok = iw(1) == 0
    if (me == 0) then
      sbser = 'F'
      if (bser) sbser = 'T'
      if (ok) then
        write(*,'(a,a,a,i0,a,i0,a,i0,a,i0,a,1pe10.2,a,1pe10.2,a,a)') 'PASS ', name, ': ndof_tot=', n*ndof, &
          ' nsuper=', sym%nsuper, ' upper=', map%nupper, ' delayed=', fct%n_delay, &
          ' resid=', resid, ' serial_resid=', resid0, ' bitwise_serial=', trim(sbser)
      else
        write(*,'(a,a)') 'FAIL ', name
      endif
    endif
    if (.not. ok) nfail = nfail + 1

    call hecmw_mf_numeric_finalize(fct)
    call hecmw_mf_dist_map_finalize(map)
    call hecmw_mf_symbolic_finalize(sym)
    call hecmw_mf_graph_finalize(graph)
    deallocate(hecMAT%D, hecMAT%AL, hecMAT%AU, hecMAT%indexL, hecMAT%indexU, hecMAT%itemL, hecMAT%itemU)
    deallocate(hecMAT%B, hecMAT%X)
    deallocate(pmat%D, pmat%AL, pmat%AU, pmat%indexL, pmat%indexU, pmat%itemL, pmat%itemU)
    deallocate(xadj, adjncy, perm, invp, nd, ismult)
    deallocate(x0, x1, x2, dd, r)
  end subroutine run_case

  !> BLR rank reuse: (r1) a sequential LU factorization with the reuse after an LDLt one on the
  !> same layout, (r2) a distributed BLR factorization with the reuse after one without BLR
  !> keeps the low rank tiles of the first BLR factorization
  subroutine run_reuse_case(name, dim, nx, ny, nz, ndof, relax, tile)
    character(len=*), intent(in) :: name
    integer(kind=kint), intent(in) :: dim, nx, ny, nz, ndof, relax, tile
    type(hecmwST_mf_graph) :: graph
    type(hecmwST_mf_symbolic) :: sym
    type(hecmwST_mf_map) :: map
    type(hecmwST_mf_factor) :: fct
    type(hecmwST_matrix) :: hecMAT, pmat
    integer(kind=kint), allocatable :: xadj(:), adjncy(:), perm(:), invp(:), nd(:)
    logical, allocatable :: ismult(:)
    real(kind=kreal), allocatable :: x(:), r(:)
    integer(kind=kint) :: n, iw(2)
    real(kind=kreal) :: bnrm, resid
    logical :: ok

    ntest = ntest + 1
    ok = .true.
    call make_graph(dim, nx, ny, nz, 0, n, xadj, adjncy, ismult)
    allocate(nd(n), perm(n), invp(n))
    nd(1:n) = ndof
    call hecmw_mf_graph_set(graph, n, nd, xadj, adjncy)
    call make_matrix(n, ndof, xadj, adjncy, ismult, 'smoothspd', hecMAT)
    if (me == 0) then
      call hecmw_ordering_gen(n, n + (xadj(n+1)-1)/2, xadj, adjncy, perm, invp, 0, 0)
      call hecmw_mf_symbolic_build(graph, perm, relax, sym)
      call hecmw_mf_symbolic_cluster(graph, sym, perm)
      call hecmw_mf_symbolic_finalize(sym)
      call hecmw_mf_symbolic_build(graph, perm, relax, sym)
    endif
    call hecmw_mf_dist_symbolic_bcast(sym, 0)
    call hecmw_mf_dist_map_build(sym, map)
    call hecmw_mf_dist_gmat_extract(hecMAT, sym, map, pmat)
    allocate(x(n*ndof), r(n*ndof))
    bnrm = sqrt(dot_product(hecMAT%B, hecMAT%B))

    ! (r2)
    call hecmw_mf_numeric_init(graph, sym, tile, .true., MF_BLR_ETA, fct, map)
    fct%eps = 1.0d-8
    fct%blr_reuse = .true.
    fct%blr = .true.
    call hecmw_mf_numeric_factor(pmat, sym, fct, ierr)
    iw(1) = int(fct%blr_tiles_lr, kind=kint)
    fct%blr = .false.
    if (ierr == 0) call hecmw_mf_numeric_factor(pmat, sym, fct, ierr)
    fct%blr = .true.
    if (ierr == 0) call hecmw_mf_numeric_factor(pmat, sym, fct, ierr)
    iw(2) = int(fct%blr_tiles_lr, kind=kint)
    call hecmw_allreduce_I_comm(iw, 2, hecmw_sum, hecmw_comm_get_comm())
    if (me == 0) write(*,'(a,a,a,i0,a,i0)') '  ', name, ': low rank tiles first ', iw(1), &
      ', after a factorization without BLR ', iw(2)
    if (.not. (ierr == 0 .and. iw(2) == iw(1))) ok = .false.
    call hecmw_mf_numeric_finalize(fct)

    ! (r1)
    call hecmw_mf_numeric_init(graph, sym, tile, .true., MF_BLR_ETA, fct)
    fct%blr = .true.
    fct%eps = 1.0d-8
    fct%blr_reuse = .true.
    fct%mode = 1
    call hecmw_mf_numeric_factor(hecMAT, sym, fct, ierr)
    if (ierr == 0) then
      fct%mode = 2
      call hecmw_mf_numeric_factor(hecMAT, sym, fct, ierr)
    endif
    resid = huge(1.0d0)
    if (ierr == 0) then
      call hecmw_mf_numeric_solve(sym, fct, hecMAT%B, x)
      call residual(hecMAT, x, r)
      resid = sqrt(dot_product(r, r)) / bnrm
    endif
    if (.not. (ierr == 0 .and. resid <= 1.0d-6)) then
      if (me == 0) write(*,'(a,a,a,i0,a,1pe12.4)') '  ', name, ': LU after LDLt, ierr = ', ierr, &
        ' residual = ', resid
      ok = .false.
    endif
    call hecmw_mf_numeric_finalize(fct)

    iw(1) = merge(0, 1, ok)
    call hecmw_allreduce_I_comm(iw, 1, hecmw_max, hecmw_comm_get_comm())
    ok = iw(1) == 0
    if (me == 0) then
      if (ok) then
        write(*,'(a,a,a,1pe10.2)') 'PASS ', name, ': LU after LDLt resid=', resid
      else
        write(*,'(a,a)') 'FAIL ', name
      endif
    endif
    if (.not. ok) nfail = nfail + 1
    call hecmw_mf_dist_map_finalize(map)
    call hecmw_mf_symbolic_finalize(sym)
    call hecmw_mf_graph_finalize(graph)
    deallocate(hecMAT%D, hecMAT%AL, hecMAT%AU, hecMAT%indexL, hecMAT%indexU, hecMAT%itemL, hecMAT%itemU)
    deallocate(hecMAT%B, hecMAT%X)
    deallocate(pmat%D, pmat%AL, pmat%AU, pmat%indexL, pmat%indexU, pmat%itemL, pmat%itemU)
    deallocate(xadj, adjncy, perm, invp, nd, ismult, x, r)
  end subroutine run_reuse_case

  !> (j) the BLR compression of a tile holding a NaN or an Inf gives up (rank -1)
  subroutine run_compress_nonfinite(name)
    character(len=*), intent(in) :: name
    real(kind=kreal) :: a(12,8), v(8,8), bad(2)
    integer(kind=kint) :: i, j, k, rk(2)
    logical :: ok

    ntest = ntest + 1
    bad(1) = ieee_value(1.0d0, ieee_quiet_nan)
    bad(2) = ieee_value(1.0d0, ieee_positive_inf)
    do k = 1, 2
      do j = 1, 8
        do i = 1, 12
          a(i,j) = 1.0d0 / real(i + j, kind=kreal)
        enddo
      enddo
      a(5,3) = bad(k)
      call hecmw_mf_kernel_compress(12, 8, 12, a, 1.0d-8, 8, v, rk(k))
    enddo
    ok = all(rk == -1)
    if (me == 0) then
      if (ok) then
        write(*,'(a,a)') 'PASS ', name
      else
        write(*,'(a,a,a,i0,a,i0)') 'FAIL ', name, ': rank with NaN ', rk(1), ', with Inf ', rk(2)
      endif
    endif
    if (.not. ok) nfail = nfail + 1
  end subroutine run_compress_nonfinite

  !> a condition that must hold on every rank
  function reduced(cond) result(res)
    logical, intent(in) :: cond
    logical :: res
    integer(kind=kint) :: iw(1)

    iw(1) = merge(1, 0, cond)
    call hecmw_allreduce_I_comm(iw, 1, hecmw_min, hecmw_comm_get_comm())
    res = iw(1) == 1
  end function reduced

  !> The global matrix of hecmw_mf_dist_gmat_build from rows that several ranks share, as in the
  !> contact analysis without elimination. The rows of a replicated matrix are owned by random
  !> ranks, every block of a node row is the sum of the halves two random ranks hold (in an
  !> internal or an external row), and a multiplier is wholly on its owner:
  !>   (s1) the rows are numbered as in the replicated matrix whatever the ranks are: the nodes by
  !>        their id, then the multipliers by the nodes they are coupled to
  !>   (s2) the part of every rank is bitwise the one hecmw_mf_dist_gmat_extract takes from the
  !>        replicated matrix, also when the values are transferred again; one block nobody has,
  !>        whose transposed one is there, is added with zeros
  !>   (s3) the residual with the distributed matrix is the one with the replicated matrix
  !>   (s4) vectors are gathered and returned in this numbering, and the origin of a row is found
  subroutine run_shared_case(name, kind, ndof)
    character(len=*), intent(in) :: name, kind
    integer(kind=kint), intent(in) :: ndof
    type(hecmwST_mf_graph) :: graph
    type(hecmwST_mf_symbolic) :: sym
    type(hecmwST_mf_map) :: map
    type(hecmwST_mf_gmat) :: gmat
    type(hecmwST_matrix) :: ref, loc, pmat
    integer(kind=kint), allocatable :: xadj(:), adjncy(:), perm(:), invp(:)
    integer(kind=kint), allocatable :: id(:), owner(:), home(:), nown(:), l2g(:), g2l(:), who(:,:)
    integer(kind=kint), allocatable :: row_id(:), row_owner(:)
    logical, allocatable :: ismult(:)
    real(kind=kreal), allocatable :: x(:), r(:), r0(:), gb(:), lb(:)
    real(kind=kreal), pointer :: v(:)
    real(kind=kreal) :: s
    integer(kind=kint) :: n, nd2, nr, nl, nu, i, j, k, l, m, ml, e, pass, rank, place, i0, j0
    logical :: ok(5)

    ntest = ntest + 1
    nd2 = ndof*ndof
    call make_graph(2, 12, 10, 1, 3, n, xadj, adjncy, ismult)
    call make_matrix(n, ndof, xadj, adjncy, ismult, kind, ref)

    ! three rows with one id on one rank, like the dofs of a node; home is the place on the owner
    allocate(id(n), owner(n), home(n), nown(0:np-1))
    nown(:) = 0
    do i = 1, n
      id(i) = merge(0, 100 + 7*((i+2)/3), ismult(i))
      owner(i) = min(int(rand01()*np), np-1)
      if (i > 1) then
        if (id(i) /= 0 .and. id(i) == id(i-1)) owner(i) = owner(i-1)
      endif
      nown(owner(i)) = nown(owner(i)) + 1
      home(i) = nown(owner(i))
    enddo

    ! the two ranks with a half of each block: AL, then AU, then D
    allocate(who(2, ref%NPL + ref%NPU + n))
    do i = 1, n
      ml = ref%indexL(i) - ref%indexL(i-1)
      do m = 0, ml + ref%indexU(i) - ref%indexU(i-1)
        if (m == 0) then
          e = ref%NPL + ref%NPU + i
          j = i
        else if (m <= ml) then
          e = ref%indexL(i-1) + m
          j = ref%itemL(e)
        else
          e = ref%NPL + ref%indexU(i-1) + m - ml
          j = ref%itemU(e - ref%NPL)
        endif
        do k = 1, 2
          who(k, e) = min(int(rand01()*np), np-1)
        enddo
        if (ismult(j)) who(:, e) = owner(j)
        if (ismult(i)) who(:, e) = owner(i)
      enddo
    enddo
    i0 = 50
    k = ref%indexU(i0-1) + 1
    j0 = ref%itemU(k)
    ref%AU((k-1)*nd2+1:k*nd2) = 0.0d0
    do k = ref%indexL(j0-1)+1, ref%indexL(j0)
      if (ref%itemL(k) /= i0) cycle
      ref%AL((k-1)*nd2+1:k*nd2) = 0.0d0
      who(:, k) = -1
    enddo

    ! the local rows: the own ones, then all nodes of the other ranks
    nr = nown(me) + count(owner(1:n) /= me .and. .not. ismult(1:n))
    allocate(l2g(nr), g2l(n), row_id(nr), row_owner(2*nr))
    g2l(:) = 0
    l = nown(me)
    do i = 1, n
      if (owner(i) == me) then
        g2l(i) = home(i)
      else if (.not. ismult(i)) then
        l = l + 1
        g2l(i) = l
      endif
      if (g2l(i) == 0) cycle
      l2g(g2l(i)) = i
      row_id(g2l(i)) = id(i)
      row_owner(2*g2l(i)-1) = home(i)
      row_owner(2*g2l(i)) = owner(i)
    enddo
    loc%N = nown(me)
    loc%NP = nr
    loc%NDOF = ndof
    loc%symmetric = ref%symmetric
    allocate(loc%indexL(0:nr), loc%indexU(0:nr), loc%D(nr*nd2), loc%B(nr*ndof), loc%X(nr*ndof))
    loc%indexL(0) = 0
    loc%indexU(0) = 0
    do pass = 1, 2
      nl = 0
      nu = 0
      do l = 1, nr
        i = l2g(l)
        s = 0.5d0*count(who(:, ref%NPL + ref%NPU + i) == me)
        loc%D((l-1)*nd2+1:l*nd2) = s*ref%D((i-1)*nd2+1:i*nd2)
        loc%B((l-1)*ndof+1:l*ndof) = ref%B((i-1)*ndof+1:i*ndof)
        ml = ref%indexL(i) - ref%indexL(i-1)
        do m = 1, ml + ref%indexU(i) - ref%indexU(i-1)
          if (m <= ml) then
            e = ref%indexL(i-1) + m
            j = ref%itemL(e)
            v => ref%AL((e-1)*nd2+1:e*nd2)
          else
            k = ref%indexU(i-1) + m - ml
            e = ref%NPL + k
            j = ref%itemU(k)
            v => ref%AU((k-1)*nd2+1:k*nd2)
          endif
          if (all(who(:, e) /= me)) cycle
          s = 0.5d0*count(who(:, e) == me)
          if (g2l(j) < l) then
            nl = nl + 1
            if (pass == 1) cycle
            loc%itemL(nl) = g2l(j)
            loc%AL((nl-1)*nd2+1:nl*nd2) = s*v(1:nd2)
          else
            nu = nu + 1
            if (pass == 1) cycle
            loc%itemU(nu) = g2l(j)
            loc%AU((nu-1)*nd2+1:nu*nd2) = s*v(1:nd2)
          endif
        enddo
        loc%indexL(l) = nl
        loc%indexU(l) = nu
      enddo
      if (pass == 2) exit
      loc%NPL = nl
      loc%NPU = nu
      allocate(loc%itemL(max(nl, 1)), loc%itemU(max(nu, 1)), loc%AL(max(nl, 1)*nd2), loc%AU(max(nu, 1)*nd2))
    enddo

    ! the driver flow
    call hecmw_mf_dist_gmat_build(loc, row_id, row_owner, .true., gmat)
    if (me == 0) then
      call hecmw_mf_graph_from_hecmat(gmat%mat, graph)
      allocate(perm(n), invp(n))
      call hecmw_ordering_gen(n, n + (graph%xadj(n+1)-1)/2, graph%xadj, graph%adjncy, perm, invp, 0, 0)
      call hecmw_mf_symbolic_build(graph, perm, 1, sym)
      call hecmw_mf_graph_finalize(graph)
      deallocate(perm, invp)
    endif
    call hecmw_mf_dist_symbolic_bcast(sym, 0)
    call hecmw_mf_dist_map_build(sym, map)
    call hecmw_mf_dist_gmat_part(sym, map, gmat)
    call hecmw_mf_dist_gmat_vals(loc, gmat)
    call hecmw_mf_dist_gmat_vals(loc, gmat)

    ok(1) = all(gmat%gid(1:n) == id(1:n))
    call hecmw_mf_dist_gmat_extract(ref, sym, map, pmat)
    ok(2) = all(gmat%mat%indexL(0:n) == pmat%indexL(0:n)) .and. all(gmat%mat%indexU(0:n) == pmat%indexU(0:n))
    if (ok(2)) then
      nl = pmat%indexL(n)
      nu = pmat%indexU(n)
      ok(2) = all(gmat%mat%itemL(1:nl) == pmat%itemL(1:nl)) .and. all(gmat%mat%itemU(1:nu) == pmat%itemU(1:nu)) &
        .and. all(gmat%mat%D(1:n*nd2) == pmat%D(1:n*nd2)) .and. all(gmat%mat%AL(1:nl*nd2) == pmat%AL(1:nl*nd2)) &
        .and. all(gmat%mat%AU(1:nu*nd2) == pmat%AU(1:nu*nd2))
    endif

    allocate(x(n*ndof), r(n*ndof), r0(n*ndof), gb(n*ndof), lb(nr*ndof))
    do i = 1, n*ndof
      x(i) = 2.0d0*rand01() - 1.0d0
    enddo
    call hecmw_mf_dist_resid(gmat%mat, sym, map, ref%B, x, r)
    call residual(ref, x, r0)
    ok(3) = maxval(abs(r - r0)) <= 1.0d-13*maxval(abs(r0))

    call hecmw_mf_dist_gather_vec(gmat, loc%B, gb)
    call hecmw_mf_dist_local_vec(gmat, gb, lb)
    ok(4) = all(gb(:) == ref%B(1:n*ndof)) .and. all(lb(1:loc%N*ndof) == loc%B(1:loc%N*ndof))
    ok(5) = .true.
    do i = 1, n
      call hecmw_mf_dist_gmat_origin(gmat, i, rank, place)
      ok(5) = ok(5) .and. rank == owner(i) .and. &
        place == count(owner(1:i) == owner(i) .and. id(1:i) == id(i))
    enddo

    do i = 1, 5
      ok(i) = reduced(ok(i))
    enddo
    if (me == 0) then
      if (all(ok)) then
        write(*,'(a,a,a,i0,a,i0,a,i0)') 'PASS ', name, ': rows=', n, ' nsuper=', sym%nsuper, ' upper=', map%nupper
      else
        write(*,'(a,a,a,5l2)') 'FAIL ', name, ': numbering, matrix, residual, vectors, origin =', ok
      endif
    endif
    if (.not. all(ok)) nfail = nfail + 1

    call hecmw_mf_dist_gmat_finalize(gmat)
    call hecmw_mf_dist_map_finalize(map)
    call hecmw_mf_symbolic_finalize(sym)
    deallocate(ref%D, ref%AL, ref%AU, ref%indexL, ref%indexU, ref%itemL, ref%itemU, ref%B, ref%X)
    deallocate(loc%D, loc%AL, loc%AU, loc%indexL, loc%indexU, loc%itemL, loc%itemU, loc%B, loc%X)
    deallocate(pmat%D, pmat%AL, pmat%AU, pmat%indexL, pmat%indexU, pmat%itemL, pmat%itemU)
  end subroutine run_shared_case

  !> Two grids of na x na and nb x nb nodes that are not connected, one of them with a zero row and
  !> column. Only the ranks that factorize this grid meet the error:
  !>   (z1) every rank returns the zero DOF as the one without a pivot
  !>   (z2) the same factor then takes the matrix without the zero row
  !> With a small singular grid beside a large one, the ranks that did not fail still have the upper
  !> fronts of the large grid before them.
  subroutine run_singular_case(name, kind, na, nb, first)
    character(len=*), intent(in) :: name, kind
    integer(kind=kint), intent(in) :: na, nb
    logical, intent(in) :: first   !< the zero row is in the first grid
    type(hecmwST_mf_graph) :: graph
    type(hecmwST_mf_symbolic) :: sym
    type(hecmwST_mf_map) :: map
    type(hecmwST_mf_factor) :: fct
    type(hecmwST_matrix) :: hecMAT, bad, pmat, pbad
    integer(kind=kint), allocatable :: xadj(:), adjncy(:), xb(:), ab(:), perm(:), invp(:), nd(:)
    logical, allocatable :: ismult(:), mb(:)
    real(kind=kreal), allocatable :: x(:), r(:)
    integer(kind=kint) :: n1, n, iz, i, idof
    real(kind=kreal) :: resid
    logical :: ok(2)

    ntest = ntest + 1
    call make_graph(2, na, na, 1, 0, n1, xadj, adjncy, ismult)
    call make_graph(2, nb, nb, 1, 0, n, xb, ab, mb)
    n = n1 + n
    adjncy = [adjncy, ab + n1]
    xadj = [xadj(1:n1), xb + xadj(n1+1) - 1]
    ismult = [ismult, mb]
    allocate(nd(n), perm(n), invp(n), x(n), r(n))
    nd(1:n) = 1
    call hecmw_mf_graph_set(graph, n, nd, xadj, adjncy)
    call make_matrix(n, 1, xadj, adjncy, ismult, kind, hecMAT)
    iz = merge(n1/2, n1 + (n - n1)/2, first)
    bad = hecMAT
    allocate(bad%D(n), bad%AL(hecMAT%NPL), bad%AU(hecMAT%NPU))
    bad%D(:) = hecMAT%D(:)
    bad%AL(:) = merge(0.0d0, hecMAT%AL(1:hecMAT%NPL), hecMAT%itemL(1:hecMAT%NPL) == iz)
    bad%AU(:) = merge(0.0d0, hecMAT%AU(1:hecMAT%NPU), hecMAT%itemU(1:hecMAT%NPU) == iz)
    bad%D(iz) = 0.0d0
    bad%AL(hecMAT%indexL(iz-1)+1:hecMAT%indexL(iz)) = 0.0d0
    bad%AU(hecMAT%indexU(iz-1)+1:hecMAT%indexU(iz)) = 0.0d0

    if (me == 0) then
      call hecmw_ordering_gen(n, n + (xadj(n+1)-1)/2, xadj, adjncy, perm, invp, 0, 0)
      call hecmw_mf_symbolic_build(graph, perm, 0, sym)
    endif
    call hecmw_mf_dist_symbolic_bcast(sym, 0)
    call hecmw_mf_dist_map_build(sym, map)
    call hecmw_mf_dist_gmat_extract(hecMAT, sym, map, pmat)
    call hecmw_mf_dist_gmat_extract(bad, sym, map, pbad)
    call hecmw_mf_numeric_init(graph, sym, 8, .false., 0, fct, map)

    call hecmw_mf_numeric_factor(pbad, sym, fct, ierr)
    idof = 0
    if (ierr > 0) idof = fct%pdof(ierr)
    ok(1) = reduced(idof == iz)
    i = ierr
    call hecmw_mf_numeric_factor(pmat, sym, fct, ierr)
    ok(2) = reduced(ierr == 0)
    resid = 0.0d0
    if (ok(2)) then
      call hecmw_mf_numeric_solve(sym, fct, hecMAT%B, x)
      call residual(hecMAT, x, r)
      resid = sqrt(dot_product(r, r) / dot_product(hecMAT%B, hecMAT%B))
      ok(2) = reduced(resid <= 1.0d-9)
    endif
    if (me == 0) then
      if (all(ok)) then
        write(*,'(a,a,a,i0,a,i0,a,i0,a,1pe10.2)') 'PASS ', name, ': ndof_tot=', n, ' nsuper=', sym%nsuper, &
          ' upper=', map%nupper, ' resid=', resid
      else
        write(*,'(a,a,a,2l2,a,i0,a,i0,a,i0)') 'FAIL ', name, ': error, next factorization =', ok, &
          ', ierr = ', i, ' of DOF ', idof, ' for DOF ', iz
      endif
    endif
    if (.not. all(ok)) nfail = nfail + 1

    call hecmw_mf_numeric_finalize(fct)
    call hecmw_mf_dist_map_finalize(map)
    call hecmw_mf_symbolic_finalize(sym)
    call hecmw_mf_graph_finalize(graph)
    deallocate(bad%D, bad%AL, bad%AU)
    deallocate(hecMAT%D, hecMAT%AL, hecMAT%AU, hecMAT%indexL, hecMAT%indexU, hecMAT%itemL, hecMAT%itemU)
    deallocate(hecMAT%B, hecMAT%X)
    deallocate(pmat%D, pmat%AL, pmat%AU, pmat%indexL, pmat%indexU, pmat%itemL, pmat%itemU)
    deallocate(pbad%D, pbad%AL, pbad%AU, pbad%indexL, pbad%indexU, pbad%itemL, pbad%itemU)
  end subroutine run_singular_case

  !> Grid graph (chain, 2D 9-point, 3D 27-point); with mstride > 0 every mstride-th grid node
  !> gets a multiplier node attached by a single edge (ismult).
  subroutine make_graph(dim, nx, ny, nz, mstride, n, xadj, adjncy, ismult)
    integer(kind=kint), intent(in) :: dim, nx, ny, nz, mstride
    integer(kind=kint), intent(out) :: n
    integer(kind=kint), allocatable, intent(out) :: xadj(:), adjncy(:)
    logical, allocatable, intent(out) :: ismult(:)
    integer(kind=kint), allocatable :: mult(:)
    integer(kind=kint) :: ix, iy, iz, jx, jy, jz, i, j, cnt, my, mz, pass, ng, nm

    my = ny
    mz = nz
    if (dim < 2) my = 1
    if (dim < 3) mz = 1
    ng = nx*my*mz
    allocate(mult(ng))
    mult(1:ng) = 0
    nm = 0
    if (mstride > 0) then
      do i = 1, ng, mstride
        nm = nm + 1
        mult(i) = ng + nm
      enddo
    endif
    n = ng + nm
    allocate(xadj(n+1), ismult(n))
    ismult(1:ng) = .false.
    ismult(ng+1:n) = .true.
    do pass = 1, 2
      cnt = 0
      xadj(1) = 1
      do iz = 1, mz
        do iy = 1, my
          do ix = 1, nx
            i = ix + nx*((iy-1) + my*(iz-1))
            do jz = max(1,iz-1), min(mz,iz+1)
              do jy = max(1,iy-1), min(my,iy+1)
                do jx = max(1,ix-1), min(nx,ix+1)
                  j = jx + nx*((jy-1) + my*(jz-1))
                  if (j == i) cycle
                  cnt = cnt + 1
                  if (pass == 2) adjncy(cnt) = j
                enddo
              enddo
            enddo
            if (mult(i) > 0) then
              cnt = cnt + 1
              if (pass == 2) adjncy(cnt) = mult(i)
            endif
            xadj(i+1) = cnt + 1
          enddo
        enddo
      enddo
      do i = 1, ng
        if (mult(i) == 0) cycle
        cnt = cnt + 1
        if (pass == 2) adjncy(cnt) = i
        xadj(mult(i)+1) = cnt + 1
      enddo
      if (pass == 1) allocate(adjncy(cnt))
    enddo
    deallocate(mult)
  end subroutine make_graph

  !> Block matrix in the row major block layout of hecmwST_matrix, the kinds of test_mf_blr:
  !> 'smooth' couplings are outer products of per-node vectors (low rank fronts), 'rand'
  !> couplings are random blocks; smoothsad carries zero diagonal multiplier nodes (delays),
  !> smoothlu unsymmetric couplings (LU), randoff a small random diagonal (row swaps).
  subroutine make_matrix(n, ndof, xadj, adjncy, ismult, kind, hecMAT)
    integer(kind=kint), intent(in) :: n, ndof
    integer(kind=kint), intent(in) :: xadj(:), adjncy(:)
    logical, intent(in) :: ismult(:)
    character(len=*), intent(in) :: kind
    type(hecmwST_matrix), intent(out) :: hecMAT
    integer(kind=kint) :: i, j, p, nl, nu, a, b, ku, kl, nd2
    integer(kind=kint), allocatable :: upos(:)
    real(kind=kreal), allocatable :: rowsum(:), uvec(:,:), vvec(:,:)
    real(kind=kreal) :: v
    logical :: smooth, lu

    smooth = (kind(1:6) == 'smooth')
    lu = (kind == 'smoothlu' .or. kind == 'smoothnsd' .or. kind == 'randoff' .or. kind == 'zerodiaglu')
    nd2 = ndof*ndof
    hecMAT%N = n
    hecMAT%NP = n
    hecMAT%NDOF = ndof
    hecMAT%symmetric = .not. lu
    allocate(hecMAT%indexL(0:n), hecMAT%indexU(0:n))
    allocate(hecMAT%itemL(xadj(n+1)-1), hecMAT%itemU(xadj(n+1)-1))
    hecMAT%indexL(0) = 0
    hecMAT%indexU(0) = 0
    nl = 0
    nu = 0
    do i = 1, n
      do p = xadj(i), xadj(i+1)-1
        j = adjncy(p)
        if (j < i) then
          nl = nl + 1
          hecMAT%itemL(nl) = j
        else
          nu = nu + 1
          hecMAT%itemU(nu) = j
        endif
      enddo
      hecMAT%indexL(i) = nl
      hecMAT%indexU(i) = nu
    enddo
    hecMAT%NPL = nl
    hecMAT%NPU = nu
    allocate(hecMAT%D(n*nd2), hecMAT%AL(nl*nd2), hecMAT%AU(nu*nd2), hecMAT%B(n*ndof), hecMAT%X(n*ndof))
    allocate(rowsum(n*ndof), upos(n), uvec(ndof, n), vvec(ndof, n))
    rowsum(:) = 0.0d0
    do i = 1, n
      do a = 1, ndof
        uvec(a, i) = 2.0d0*rand01() - 1.0d0
        vvec(a, i) = 2.0d0*rand01() - 1.0d0
      enddo
    enddo

    do i = 1, n
      do ku = hecMAT%indexU(i-1)+1, hecMAT%indexU(i)
        j = hecMAT%itemU(ku)
        do b = 1, ndof
          do a = 1, ndof
            if (smooth .and. .not. (ismult(i) .or. ismult(j))) then
              ! rank-1 coupling; multiplier couplings stay full rank (else singular)
              v = uvec(a, i) * vvec(b, j)
            else
              v = 2.0d0*rand01() - 1.0d0
            endif
            hecMAT%AU((ku-1)*nd2 + (a-1)*ndof + b) = v
          enddo
        enddo
      enddo
    enddo
    upos(1:n) = hecMAT%indexU(0:n-1) + 1
    do j = 1, n
      do kl = hecMAT%indexL(j-1)+1, hecMAT%indexL(j)
        i = hecMAT%itemL(kl)
        ku = upos(i)
        upos(i) = upos(i) + 1
        do a = 1, ndof
          do b = 1, ndof
            hecMAT%AL((kl-1)*nd2 + (a-1)*ndof + b) = hecMAT%AU((ku-1)*nd2 + (b-1)*ndof + a)
          enddo
        enddo
      enddo
    enddo
    if (lu) then
      ! unsymmetric values: an independent outer product (or random blocks) in the lower part
      do j = 1, n
        do kl = hecMAT%indexL(j-1)+1, hecMAT%indexL(j)
          i = hecMAT%itemL(kl)
          do b = 1, ndof
            do a = 1, ndof
              if (smooth .and. .not. (ismult(i) .or. ismult(j))) then
                v = uvec(a, j) * vvec(b, i)
              else
                v = 2.0d0*rand01() - 1.0d0
              endif
              hecMAT%AL((kl-1)*nd2 + (a-1)*ndof + b) = v
            enddo
          enddo
        enddo
      enddo
    endif

    do i = 1, n
      do kl = hecMAT%indexL(i-1)+1, hecMAT%indexL(i)
        do a = 1, ndof
          do b = 1, ndof
            rowsum((i-1)*ndof + a) = rowsum((i-1)*ndof + a) + abs(hecMAT%AL((kl-1)*nd2 + (a-1)*ndof + b))
          enddo
        enddo
      enddo
      do ku = hecMAT%indexU(i-1)+1, hecMAT%indexU(i)
        do a = 1, ndof
          do b = 1, ndof
            rowsum((i-1)*ndof + a) = rowsum((i-1)*ndof + a) + abs(hecMAT%AU((ku-1)*nd2 + (a-1)*ndof + b))
          enddo
        enddo
      enddo
      do a = 1, ndof
        do b = a+1, ndof
          v = 2.0d0*rand01() - 1.0d0
          hecMAT%D((i-1)*nd2 + (a-1)*ndof + b) = v
          hecMAT%D((i-1)*nd2 + (b-1)*ndof + a) = v
          rowsum((i-1)*ndof + a) = rowsum((i-1)*ndof + a) + abs(v)
          rowsum((i-1)*ndof + b) = rowsum((i-1)*ndof + b) + abs(v)
        enddo
      enddo
      do a = 1, ndof
        hecMAT%D((i-1)*nd2 + (a-1)*ndof + a) = rowsum((i-1)*ndof + a) + 1.0d0 + rand01()
      enddo
      if (kind == 'randoff') then
        do a = 1, ndof
          do b = 1, ndof
            if (a /= b) hecMAT%D((i-1)*nd2 + (a-1)*ndof + b) = 2.0d0*rand01() - 1.0d0
          enddo
          hecMAT%D((i-1)*nd2 + (a-1)*ndof + a) = 0.1d0*(2.0d0*rand01() - 1.0d0)
        enddo
      endif
      if ((kind == 'smoothsad' .or. kind == 'smoothnsd') .and. ismult(i)) then
        hecMAT%D((i-1)*nd2 + 1:i*nd2) = 0.0d0
      endif
      if (kind(1:8) == 'zerodiag') hecMAT%D((i-1)*nd2 + 1:i*nd2) = 0.0d0
    enddo

    do i = 1, n*ndof
      hecMAT%B(i) = 2.0d0*rand01() - 1.0d0
      hecMAT%X(i) = 0.0d0
    enddo
    deallocate(rowsum, upos, uvec, vvec)
  end subroutine make_matrix

  !> r = B - K X with the full (D, AL, AU) block storage.
  subroutine residual(hecMAT, x, r)
    type(hecmwST_matrix), intent(in) :: hecMAT
    real(kind=kreal), intent(in) :: x(:)
    real(kind=kreal), intent(out) :: r(:)
    integer(kind=kint) :: i, j, k, a, b, ndof, nd2

    ndof = hecMAT%NDOF
    nd2 = ndof*ndof
    r(:) = hecMAT%B(:)
    do i = 1, hecMAT%NP
      do a = 1, ndof
        do b = 1, ndof
          r((i-1)*ndof + a) = r((i-1)*ndof + a) - hecMAT%D((i-1)*nd2 + (a-1)*ndof + b)*x((i-1)*ndof + b)
        enddo
      enddo
      do k = hecMAT%indexL(i-1)+1, hecMAT%indexL(i)
        j = hecMAT%itemL(k)
        do a = 1, ndof
          do b = 1, ndof
            r((i-1)*ndof + a) = r((i-1)*ndof + a) - hecMAT%AL((k-1)*nd2 + (a-1)*ndof + b)*x((j-1)*ndof + b)
          enddo
        enddo
      enddo
      do k = hecMAT%indexU(i-1)+1, hecMAT%indexU(i)
        j = hecMAT%itemU(k)
        do a = 1, ndof
          do b = 1, ndof
            r((i-1)*ndof + a) = r((i-1)*ndof + a) - hecMAT%AU((k-1)*nd2 + (a-1)*ndof + b)*x((j-1)*ndof + b)
          enddo
        enddo
      enddo
    enddo
  end subroutine residual

  function rand01() result(v)
    real(kind=kreal) :: v

    seed = mod(1103515245_8*seed + 12345_8, 2147483648_8)
    v = real(seed, kind=kreal) / 2147483648.0d0
  end function rand01

end program test_mf_mpi
