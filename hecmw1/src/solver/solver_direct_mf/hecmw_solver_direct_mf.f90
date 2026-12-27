!-------------------------------------------------------------------------------
! Copyright (c) 2026 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> @brief Multifrontal direct solver (METHOD=DIRECTmf): LDLt with threshold pivoting for
!>        symmetric (possibly indefinite) matrices, LU for structurally symmetric matrices
!>        with unsymmetric values. Multi-process runs hold the global matrix partially per
!>        rank, run the symbolic stage on rank 0 and distribute the numeric stage
!>        subtree-to-subcube.
module hecmw_solver_direct_mf
  use hecmw_util
  use m_hecmw_comm_f
  use hecmw_matrix_misc
  use hecmw_ordering
  use hecmw_mf_graph
  use hecmw_mf_symbolic
  use hecmw_mf_dist
  use hecmw_mf_numeric
  use hecmw_mf_kernel
  use hecmw_solver_las
  use hecmw_solver_misc
  !$ use omp_lib
  implicit none

  private
  public :: hecmw_solve_direct_mf
  public :: hecmw_direct_mf_factor
  public :: hecmw_direct_mf_solve
  public :: hecmw_mf_print_no_pivot

  !> relaxed amalgamation target in columns (DOFs); converted to nodes with the block size
  integer(kind=kint), parameter :: MF_RELAX_COLS = 16
  !> target tile size in DOFs
  integer(kind=kint), parameter :: MF_TILE = 256
  !> default refinement steps of a BLR solve; a negative option turns the refinement off
  integer(kind=kint), parameter :: MF_IR_STEPS = 5
  !> default refinement stopping residual
  real(kind=kreal), parameter :: MF_IR_TOL = 1.0d-8

  type(hecmwST_mf_symbolic), save :: SYM
  type(hecmwST_mf_factor), save :: FCT
  !> the part of the matrix this rank factors; not used on one process, which reads hecMAT itself
  type(hecmwST_mf_gmat), save :: GMAT

contains

  !> Solve the system of hecMAT, whose rows are the nodes of hecMESH, with the refinement.
  !> istat is negative when no acceptable pivot was found, the same on all ranks.
  subroutine hecmw_solve_direct_mf(hecMESH, hecMAT, imsg, istat)
    implicit none
    type(hecmwST_local_mesh), intent(inout) :: hecMESH
    type(hecmwST_matrix), intent(inout) :: hecMAT
    integer(kind=kint), intent(in) :: imsg
    integer(kind=kint), intent(out) :: istat
    integer(kind=kint) :: node, dof
    character(len=64) :: place

    call hecmw_direct_mf_factor(hecMAT, hecMESH%global_node_ID, hecMESH%node_ID, imsg, istat, node, dof)
    if (istat /= 0) then
      write(place,'(a,i0,a,i0)') 'node ', node, ' dof ', dof
      if (hecmw_comm_get_rank() == 0) call hecmw_mf_print_no_pivot(imsg, place)
      return
    endif
    call hecmw_direct_mf_solve(hecMAT, imsg, hecMAT%B, hecMAT%X)
    call mf_refine(hecMESH, hecMAT)
    call hecmw_update_R(hecMESH, hecMAT%X, hecMAT%NP, hecMAT%NDOF)
  end subroutine hecmw_solve_direct_mf

  !> Factor hecMAT, as far as its flags ask for it: the symbolic stage with Iarray(98)=1, the
  !> numeric stage with Iarray(97)=1. The rows of hecMAT are identified by row_id and row_owner
  !> alone (see hecmw_mf_dist_gmat_build), so they need not be the nodes of a mesh. istat is
  !> negative when no acceptable pivot was found, the same on all ranks; the caller prints the
  !> message, since only the caller knows what a row stands for.
  subroutine hecmw_direct_mf_factor(hecMAT, row_id, row_owner, imsg, istat, row, dof)
    implicit none
    type(hecmwST_matrix), intent(inout) :: hecMAT
    integer(kind=kint), intent(in) :: row_id(:)
    integer(kind=kint), intent(in) :: row_owner(:)
    integer(kind=kint), intent(in) :: imsg
    integer(kind=kint), intent(out) :: istat
    integer(kind=kint), intent(out) :: row     !< row id of the row without an acceptable pivot
    integer(kind=kint), intent(out) :: dof     !< and the DOF in that row
    integer(kind=kint) :: ierr, idof

    istat = 0
    row = 0
    dof = 0
    if (hecMAT%Iarray(98) == 1) then
      call mf_symbolic_stage(hecMAT, row_id, row_owner)
      hecMAT%Iarray(98) = 0
    endif
    if (hecMAT%Iarray(97) == 1) then
      call mf_numeric_stage(hecMAT, imsg, ierr)
      if (ierr /= 0) then
        istat = -1
        idof = FCT%pdof(ierr)
        row = (idof-1)/hecMAT%NDOF + 1
        dof = idof - (row-1)*hecMAT%NDOF
        if (FCT%map%nprocs == 1) then
          row = row_id(row)
        else
          row = GMAT%gid(row)
        endif
        return
      endif
      hecMAT%Iarray(97) = 0
    endif
  end subroutine hecmw_direct_mf_factor

  !> x = A^-1 b with the factor of hecmw_direct_mf_factor, for the internal rows; no refinement.
  subroutine hecmw_direct_mf_solve(hecMAT, imsg, b, x)
    implicit none
    type(hecmwST_matrix), intent(in) :: hecMAT
    integer(kind=kint), intent(in) :: imsg
    real(kind=kreal), intent(in) :: b(:)
    real(kind=kreal), intent(inout) :: x(:)
    integer(kind=kint) :: loglevel, iterlog, timelog
    real(kind=kreal) :: t1, t2

    if (.not. FCT%factored) then
      if (hecmw_comm_get_rank() == 0) then
        write(imsg,*) 'ERROR: DIRECTmf: numeric factorization not performed'
        write(*,*) 'ERROR: DIRECTmf: numeric factorization not performed'
      endif
      call hecmw_abort(hecmw_comm_get_comm())
    endif
    call mf_log_flags(hecMAT, loglevel, iterlog, timelog)
    t1 = hecmw_wtime()
    call mf_solve_rows(b, x)
    t2 = hecmw_wtime()
    if (timelog > 0) write(*,'(a,f10.3,a)') '[DIRECTmf]: solve done (', t2 - t1, ' sec)'
  end subroutine hecmw_direct_mf_solve

  !> Print where the factorization found no acceptable pivot
  subroutine hecmw_mf_print_no_pivot(imsg, place)
    implicit none
    integer(kind=kint), intent(in) :: imsg
    character(len=*), intent(in) :: place

    write(imsg,'(3a)') 'ERROR: DIRECTmf: no acceptable pivot at ', trim(place), ' (the matrix may be singular)'
    write(*,'(3a)') 'ERROR: DIRECTmf: no acceptable pivot at ', trim(place), ' (the matrix may be singular)'
  end subroutine hecmw_mf_print_no_pivot

  !> TIMELOG holds the stage times, ITERLOG the refinement residuals, LOGLEVEL the diagnostics;
  !> an unset LOGLEVEL (-1) means no diagnostics here, with no fallback to the other two flags.
  !> Rank 0 prints. The final residual of the solve is printed by the caller (hecmw_solve, or
  !> solve_LINEQ_contact on the contact path without elimination).
  subroutine mf_log_flags(hecMAT, loglevel, iterlog, timelog)
    implicit none
    type(hecmwST_matrix), intent(in) :: hecMAT
    integer(kind=kint), intent(out) :: loglevel, iterlog, timelog

    loglevel = max(hecmw_mat_get_loglevel(hecMAT), 0)
    iterlog = hecmw_mat_get_iterlog(hecMAT)
    timelog = hecmw_mat_get_timelog(hecMAT)
    if (hecmw_comm_get_rank() /= 0) then
      loglevel = 0
      iterlog = 0
      timelog = 0
    endif
  end subroutine mf_log_flags

  !> Ordering and symbolic factorization. One process reads the structure of hecMAT itself. With
  !> several processes hecmw_mf_dist gathers the global structure (the full profile on rank 0
  !> only), rank 0 runs the stage on it and broadcasts the structure, and each rank keeps the
  !> partial matrix its supernodes read, whose values are transferred before every factorization.
  subroutine mf_symbolic_stage(hecMAT, row_id, row_owner)
    implicit none
    type(hecmwST_matrix), intent(in) :: hecMAT
    integer(kind=kint), intent(in) :: row_id(:)
    integer(kind=kint), intent(in) :: row_owner(:)
    type(hecmwST_mf_graph) :: graph
    type(hecmwST_mf_map) :: map
    integer(kind=kint), allocatable :: perm(:), invp(:)
    real(kind=kreal), allocatable :: wmr(:)
    integer(kind=kint) :: loglevel, iterlog, timelog, ordering, np, n, nerr, relax, tile, eta, i
    integer(kind=8) :: wrepl
    real(kind=kreal) :: t1, t2
    logical :: clustered

    call mf_log_flags(hecMAT, loglevel, iterlog, timelog)
    ordering = hecMAT%Iarray(41)
    clustered = hecMAT%Iarray(43) /= 0 .and. hecmw_mf_kernel_blr_available()
    tile = hecMAT%Iarray(45)
    if (tile <= 0) tile = MF_TILE
    relax = hecMAT%Iarray(46)
    if (relax <= 0) relax = MF_RELAX_COLS
    relax = max(1, relax / hecMAT%NDOF)
    eta = hecMAT%Iarray(47)
    if (eta == 0) eta = MF_BLR_ETA
    if (eta < 0) eta = 0

    np = hecmw_comm_get_size()
    t1 = hecmw_wtime()
    call hecmw_mf_numeric_finalize(FCT)
    call hecmw_mf_symbolic_finalize(SYM)
    if (np > 1) call hecmw_mf_dist_gmat_build(hecMAT, row_id, row_owner, GMAT)
    if (hecmw_comm_get_rank() == 0) then
      if (np > 1) then
        call hecmw_mf_graph_from_hecmat(GMAT%mat, graph)
      else
        call hecmw_mf_graph_from_hecmat(hecMAT, graph)
      endif
      n = graph%nnode
      allocate(perm(n), invp(n))
      call hecmw_ordering_gen(n, n + (graph%xadj(n+1)-1)/2, graph%xadj, graph%adjncy, perm, invp, ordering, loglevel)
      call hecmw_mf_symbolic_build(graph, perm, relax, SYM)
      if (clustered) then
        call hecmw_mf_symbolic_cluster(graph, SYM, perm)
        call hecmw_mf_symbolic_finalize(SYM)
        call hecmw_mf_symbolic_build(graph, perm, relax, SYM)
      endif
      deallocate(perm, invp)
    endif
    if (np > 1) then
      call hecmw_mf_dist_symbolic_bcast(SYM, 0)
      call hecmw_mf_dist_map_build(SYM, map)
      call hecmw_mf_numeric_init(graph, SYM, tile, clustered, eta, FCT, map)
      if (clustered .and. eta > 0) call hecmw_mf_numeric_admis_bcast(FCT, 0)
      call hecmw_mf_dist_gmat_part(SYM, FCT%map, GMAT)
      allocate(wmr(np))
      call mf_gather_matwords(GMAT, wmr, wrepl)
    else
      call hecmw_mf_numeric_init(graph, SYM, tile, clustered, eta, FCT)
    endif
    t2 = hecmw_wtime()

    if (timelog > 0) write(*,'(a,f10.3,a)') '[DIRECTmf]: symbolic fct done (', t2 - t1, ' sec)'
    if (loglevel > 0) then
      if (clustered) write(*,'(a)') '[DIRECTmf]: separator nodes clustered for BLR'
      if (np > 1) then
        write(*,'(a,i0,a,i0)') '[DIRECTmf]: MPI ranks = ', np, ', upper fronts = ', FCT%map%nupper
        write(*,'(a,i0,a,*(i0,1x))') '[DIRECTmf]: matrix words replicated = ', wrepl, ', held per rank = ', &
          (nint(wmr(i), kind=8), i = 1, np)
      endif
      call hecmw_mf_symbolic_print(SYM)
      call hecmw_mf_numeric_print(FCT)
    endif
    if (loglevel > 1) then
      call hecmw_mf_symbolic_check(graph, SYM, nerr)
      write(*,'(a,i0)') '[DIRECTmf]: self check violations = ', nerr
    endif
    call hecmw_mf_graph_finalize(graph)
  end subroutine mf_symbolic_stage

  !> Numeric factorization with the options of hecMAT, distributed subtree-to-subcube over the
  !> processes; the factor stays distributed, each rank holding the panels of its own supernodes
  !> only. ierr is the permuted DOF without an acceptable pivot, or 0; the errors another matrix
  !> cannot remedy stop the program.
  subroutine mf_numeric_stage(hecMAT, imsg, ierr)
    implicit none
    type(hecmwST_matrix), intent(in) :: hecMAT
    integer(kind=kint), intent(in) :: imsg
    integer(kind=kint), intent(out) :: ierr
    integer(kind=kint) :: loglevel, iterlog, timelog
    real(kind=kreal), allocatable :: wpr(:)
    real(kind=kreal) :: t1, t2

    call mf_log_flags(hecMAT, loglevel, iterlog, timelog)
    FCT%mode = hecMAT%Iarray(42)
    if (FCT%mode < 0 .or. FCT%mode > 2) then
      if (hecmw_comm_get_rank() == 0) write(*,'(a,i0,a)') &
        '[DIRECTmf]: WARNING: MF_Mode ', FCT%mode, ' is outside 0-2; using the automatic mode'
      FCT%mode = 0
    endif
    FCT%scan = loglevel > 1
    FCT%blr = hecMAT%Iarray(43) /= 0
    FCT%eps = hecMAT%Rarray(41)
    FCT%pivot_u = hecMAT%Rarray(43)
    ! threshold partial pivoting is defined for u in (0, 0.5]
    if (FCT%pivot_u > 0.5d0) then
      if (hecmw_comm_get_rank() == 0) write(*,'(a,1pe9.2,a)') &
        '[DIRECTmf]: WARNING: MF_PivotThreshold ', FCT%pivot_u, ' is above 0.5; using 0.5'
      FCT%pivot_u = 0.5d0
    endif
    FCT%pivot_zero = hecMAT%Rarray(44)
    FCT%blr_beta = hecMAT%Rarray(45)
    if (FCT%blr_beta <= 0.0d0) FCT%blr_beta = 1.0d0
    FCT%blr_reuse = hecMAT%Iarray(48) /= 0
    if (FCT%blr .and. .not. hecmw_mf_kernel_blr_available()) then
      FCT%blr = .false.
      ! the user asked for BLR, so the fallback is reported regardless of LOGLEVEL
      if (hecmw_comm_get_rank() == 0) write(*,'(a)') '[DIRECTmf]: BLR disabled (built without LAPACK)'
    endif

    if (FCT%map%nprocs == 1) then
      t1 = hecmw_wtime()
      call hecmw_mf_numeric_factor(hecMAT, SYM, FCT, ierr)
    else
      call hecmw_mf_dist_gmat_vals(hecMAT, GMAT)
      t1 = hecmw_wtime()
      call hecmw_mf_numeric_factor(GMAT%mat, SYM, FCT, ierr)
    endif
    t2 = hecmw_wtime()
    if (ierr > 0) return
    if (ierr < 0) then
      if (hecmw_comm_get_rank() == 0) then
        if (ierr == -1) then
          write(imsg,*) 'ERROR: DIRECTmf: block size of the matrix does not match the symbolic structure'
          write(*,*) 'ERROR: DIRECTmf: block size of the matrix does not match the symbolic structure'
        else
          write(imsg,*) 'ERROR: DIRECTmf: the nonzero structure of the matrix is not symmetric'
          write(*,*) 'ERROR: DIRECTmf: the nonzero structure of the matrix is not symmetric'
        endif
      endif
      call hecmw_abort(hecmw_comm_get_comm())
    endif

    allocate(wpr(FCT%map%nprocs))
    if (FCT%map%nprocs > 1) call mf_reduce_stats(FCT, wpr)
    if (timelog > 0) write(*,'(a,f10.3,a)') '[DIRECTmf]: numeric fct done (', t2 - t1, ' sec)'
    if (loglevel > 0) call mf_print_factor(loglevel, wpr)
    deallocate(wpr)
  end subroutine mf_numeric_stage

  !> Print the options and the statistics of the factorization; wpr has the factor words per rank.
  subroutine mf_print_factor(loglevel, wpr)
    implicit none
    integer(kind=kint), intent(in) :: loglevel
    real(kind=kreal), intent(in) :: wpr(:)
    integer(kind=kint) :: nthreads, i

    nthreads = 1
    !$ nthreads = omp_get_max_threads()
    if (FCT%map%nprocs > 1) then
      write(*,'(a,i0,a,i0)') '[DIRECTmf]: ranks = ', FCT%map%nprocs, ', threads per rank = ', nthreads
    else
      write(*,'(a,i0)') '[DIRECTmf]: threads = ', nthreads
    endif
    write(*,'(a,1pe9.2,a,1pe9.2)') '[DIRECTmf]: options: pivot u = ', FCT%pivot_u, &
      ', zero pivot factor = ', FCT%pivot_zero
    if (FCT%lu) then
      if (FCT%mode == 2) then
        write(*,'(a)') '[DIRECTmf]: mode = LU (forced by option)'
      else
        write(*,'(a)') '[DIRECTmf]: mode = LU (unsymmetric matrix)'
      endif
      if (loglevel > 1) write(*,'(a,1pe9.2)') '[DIRECTmf]: asymmetry = ', FCT%asym
      write(*,'(a,i0,a,i0,a,i0,a)') '[DIRECTmf]: row swaps = ', FCT%n_swap, ', delayed = ', FCT%n_delay, &
        ' (max front growth = ', FCT%max_growth, ' dofs)'
    else
      if (FCT%mode == 1) then
        write(*,'(a)') '[DIRECTmf]: mode = LDLt (forced by option)'
      else
        write(*,'(a)') '[DIRECTmf]: mode = LDLt'
      endif
      if (loglevel > 1) write(*,'(a,1pe9.2)') '[DIRECTmf]: asymmetry = ', FCT%asym
      write(*,'(a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a)') '[DIRECTmf]: inertia (+,-) = (', FCT%n_pos, ',', FCT%n_neg, &
        '), 2x2 pivots = ', FCT%n_2x2, ', swaps = ', FCT%n_swap, ', delayed = ', FCT%n_delay, &
        ' (max front growth = ', FCT%max_growth, ' dofs)'
    endif
    write(*,'(a,i0,a,f10.3,a,i0,a,i0)') '[DIRECTmf]: factor words = ', FCT%factor_words_act, ' (', &
      real(FCT%factor_words_act, kind=kreal)*8.0d0/1024.0d0**3, ' GB), stack peak words = ', FCT%stack_peak_act, &
      ', front words = ', FCT%front_words_act
    if (FCT%map%nprocs > 1) write(*,'(a,*(i0,1x))') '[DIRECTmf]: factor words per rank = ', &
      (nint(wpr(i), kind=8), i = 1, FCT%map%nprocs)
    if (FCT%blr) then
      write(*,'(a,1pe9.2,a,i0,a,0pf6.1,a)') '[DIRECTmf]: BLR: eps = ', FCT%eps, &
        ', factor words full rank = ', FCT%blr_words_fr, ' (', &
        100.0d0*(1.0d0 - real(FCT%factor_words_act, kind=kreal)/max(real(FCT%blr_words_fr, kind=kreal), 1.0d0)), &
        '% saved)'
      write(*,'(a,i0,a,f5.2,a,l1)') '[DIRECTmf]: BLR: skip eta = ', FCT%blr_eta, &
        ', gain cap beta = ', FCT%blr_beta, ', rank reuse = ', FCT%blr_reuse
      write(*,'(a,i0,a,i0,a,i0,a,i0,a,f8.1)') '[DIRECTmf]: BLR: tiles compressed = ', FCT%blr_tiles_lr, ' of ', &
        FCT%blr_tiles, ', skipped = ', FCT%blr_tiles_skip, ', rank max = ', FCT%blr_rank_max, ', rank avg = ', &
        real(FCT%blr_rank_sum, kind=kreal)/max(real(FCT%blr_tiles_lr, kind=kreal), 1.0d0)
    endif
    write(*,'(a,i0,a,f10.3,a)') '[DIRECTmf]: front words held concurrently (peak) = ', FCT%front_peak, ' (', &
      real(FCT%front_peak, kind=kreal)*8.0d0/1024.0d0**3, ' GB)'
  end subroutine mf_print_factor

  !> x = A^-1 b for the internal rows of this rank. The numeric stage works on the vectors of
  !> the whole matrix, which on one process are b and x themselves.
  subroutine mf_solve_rows(b, x)
    implicit none
    real(kind=kreal), intent(in) :: b(:)
    real(kind=kreal), intent(inout) :: x(:)
    real(kind=kreal), allocatable :: gb(:), gx(:)

    if (FCT%map%nprocs == 1) then
      call hecmw_mf_numeric_solve(SYM, FCT, b, x)
      return
    endif
    allocate(gb(FCT%ndof_tot), gx(FCT%ndof_tot))
    call hecmw_mf_dist_gather_vec(GMAT, b, gb)
    call hecmw_mf_numeric_solve(SYM, FCT, gb, gx)
    call hecmw_mf_dist_local_vec(GMAT, gx, x)
    deallocate(gb, gx)
  end subroutine mf_solve_rows

  !> Iterative refinement of hecMAT%X with the residual measured through the mesh.
  subroutine mf_refine(hecMESH, hecMAT)
    implicit none
    type(hecmwST_local_mesh), intent(inout) :: hecMESH
    type(hecmwST_matrix), intent(inout) :: hecMAT
    integer(kind=kint) :: loglevel, iterlog, timelog, irmax, it, n, ni
    real(kind=kreal) :: t1, t2, irtol, bnrm, rnrm, rprev, tcomm
    real(kind=kreal), allocatable :: rr(:), dd(:), xp(:)

    irmax = hecMAT%Iarray(44)
    if (FCT%blr .and. irmax == 0) irmax = MF_IR_STEPS
    if (irmax <= 0) return
    irtol = hecMAT%Rarray(42)
    if (.not. (irtol > 0.0d0)) irtol = MF_IR_TOL
    call mf_log_flags(hecMAT, loglevel, iterlog, timelog)

    n = hecMAT%NP * hecMAT%NDOF
    ni = hecMAT%N * hecMAT%NDOF
    allocate(rr(n), dd(n), xp(ni))
    tcomm = 0.0d0
    call hecmw_InnerProduct_R(hecMESH, hecMAT%NDOF, hecMAT%B, hecMAT%B, bnrm, tcomm)
    t1 = hecmw_wtime()
    rprev = huge(rprev)
    do it = 1, irmax
      call hecmw_matresid(hecMESH, hecMAT, hecMAT%X, hecMAT%B, rr, tcomm)
      call hecmw_InnerProduct_R(hecMESH, hecMAT%NDOF, rr, rr, rnrm, tcomm)
      rnrm = sqrt(rnrm / max(bnrm, tiny(bnrm)))
      if (iterlog > 0) write(*,'(a,i0,a,1pe11.4)') '[DIRECTmf]: refinement ', it - 1, ': residual = ', rnrm
      if (rnrm <= irtol) exit
      ! a step that grew the residual would hand back a worse solution than it got, so the step
      ! is undone and the sweep stops with a warning (rnrm is collective, every rank agrees)
      if (rnrm > rprev) then
        hecMAT%X(1:ni) = xp(1:ni)
        if (hecmw_comm_get_rank() == 0) write(*,'(a,1pe11.4)') &
          '[DIRECTmf]: WARNING: refinement diverged, reverted to residual = ', rprev
        exit
      endif
      rprev = rnrm
      xp(1:ni) = hecMAT%X(1:ni)
      call mf_solve_rows(rr, dd)
      hecMAT%X(1:ni) = hecMAT%X(1:ni) + dd(1:ni)
    enddo
    t2 = hecmw_wtime()
    if (timelog > 0) write(*,'(a,f10.3,a)') '[DIRECTmf]: refinement done (', t2 - t1, ' sec)'
    deallocate(rr, dd, xp)
  end subroutine mf_refine

  !> Gather the per-rank retained matrix words for the log and return the words the
  !> replicated design held per rank. The int8 words travel as reals, exact below 2^53.
  subroutine mf_gather_matwords(gmat, wmr, wrepl)
    implicit none
    type(hecmwST_mf_gmat), intent(in) :: gmat
    real(kind=kreal), intent(out) :: wmr(:)
    integer(kind=8), intent(out) :: wrepl
    real(kind=kreal) :: w1(1)
    integer(kind=kint), allocatable :: rcs(:), disp(:)
    integer(kind=kint) :: comm, np, r
    integer(kind=8) :: wpart

    comm = hecmw_comm_get_comm()
    np = hecmw_comm_get_size()
    call hecmw_mf_dist_gmat_words(gmat, wpart, wrepl)
    allocate(rcs(np), disp(np))
    do r = 1, np
      rcs(r) = 1
      disp(r) = r - 1
    enddo
    w1(1) = real(wpart, kind=kreal)
    call hecmw_allgatherv_real(w1, 1, wmr, rcs, disp, comm)
    deallocate(rcs, disp)
  end subroutine mf_gather_matwords

  !> Reduce the factorization statistics over the ranks for the log: counts and words are
  !> summed (the per-rank stack and front peaks summing to a bound on the concurrent global
  !> memory), the growth and rank maxima taken; wpr returns the per-rank factor words. The
  !> int8 words travel as reals, exact below 2^53.
  subroutine mf_reduce_stats(fct, wpr)
    implicit none
    type(hecmwST_mf_factor), intent(inout) :: fct
    real(kind=kreal), intent(out) :: wpr(:)
    real(kind=kreal) :: rs(13), rm(3), w1(1)
    integer(kind=kint), allocatable :: rcs(:), disp(:)
    integer(kind=kint) :: comm, np, r

    comm = hecmw_comm_get_comm()
    np = hecmw_comm_get_size()
    allocate(rcs(np), disp(np))
    do r = 1, np
      rcs(r) = 1
      disp(r) = r - 1
    enddo
    w1(1) = real(fct%factor_words_act, kind=kreal)
    call hecmw_allgatherv_real(w1, 1, wpr, rcs, disp, comm)
    deallocate(rcs, disp)
    rs(1) = real(fct%n_pos, kind=kreal)
    rs(2) = real(fct%n_neg, kind=kreal)
    rs(3) = real(fct%n_2x2, kind=kreal)
    rs(4) = real(fct%n_swap, kind=kreal)
    rs(5) = real(fct%n_delay, kind=kreal)
    rs(6) = real(fct%factor_words_act, kind=kreal)
    rs(7) = real(fct%stack_peak_act, kind=kreal)
    rs(8) = real(fct%front_peak, kind=kreal)
    rs(9) = real(fct%blr_words_fr, kind=kreal)
    rs(10) = real(fct%blr_tiles, kind=kreal)
    rs(11) = real(fct%blr_tiles_lr, kind=kreal)
    rs(12) = real(fct%blr_rank_sum, kind=kreal)
    rs(13) = real(fct%blr_tiles_skip, kind=kreal)
    call hecmw_allreduce_R_comm(rs, 13, hecmw_sum, comm)
    rm(1) = real(fct%max_growth, kind=kreal)
    rm(2) = real(fct%front_words_act, kind=kreal)
    rm(3) = real(fct%blr_rank_max, kind=kreal)
    call hecmw_allreduce_R_comm(rm, 3, hecmw_max, comm)
    fct%n_pos = nint(rs(1), kind=kint)
    fct%n_neg = nint(rs(2), kind=kint)
    fct%n_2x2 = nint(rs(3), kind=kint)
    fct%n_swap = nint(rs(4), kind=kint)
    fct%n_delay = nint(rs(5), kind=kint)
    fct%factor_words_act = nint(rs(6), kind=8)
    fct%stack_peak_act = nint(rs(7), kind=8)
    fct%front_peak = nint(rs(8), kind=8)
    fct%blr_words_fr = nint(rs(9), kind=8)
    fct%blr_tiles = nint(rs(10), kind=8)
    fct%blr_tiles_lr = nint(rs(11), kind=8)
    fct%blr_rank_sum = nint(rs(12), kind=8)
    fct%blr_tiles_skip = nint(rs(13), kind=8)
    fct%max_growth = nint(rm(1), kind=kint)
    fct%front_words_act = nint(rm(2), kind=8)
    fct%blr_rank_max = nint(rm(3), kind=kint)
  end subroutine mf_reduce_stats

end module hecmw_solver_direct_mf
