!-------------------------------------------------------------------------------
! Copyright (c) 2026 FrontISTR Commons
! This software is released under the MIT License, see License.txt
!-------------------------------------------------------------------------------
! Independent, strictly local DIRECTmf context for a periodic microproblem.
module m_fstr_fe2_linear
  use, intrinsic :: ieee_arithmetic
  use hecmw_util
  use hecmw_ordering
  use hecmw_mf_graph
  use hecmw_mf_symbolic
  use hecmw_mf_numeric
  !$ use omp_lib
  implicit none
  private
  public :: fe2_linear_context, fe2_linear_init, fe2_linear_clear, fe2_linear_add
  public :: fe2_linear_factor, fe2_linear_solve, fe2_linear_finalize

  type fe2_linear_context
    private
    type(hecmwST_matrix) :: mat
    type(hecmwST_mf_symbolic) :: sym
    type(hecmwST_mf_factor) :: factor
    integer(kind=kint) :: n = 0
    logical :: ready = .false., factored = .false.
  end type
contains
  subroutine fe2_linear_init(ctx, nodes, n, ierr)
    type(fe2_linear_context), intent(inout) :: ctx
    integer(kind=kint), intent(in) :: nodes(:,:), n
    integer(kind=kint), intent(out) :: ierr
    type(hecmwST_mf_graph) :: graph
    integer(kind=8), allocatable :: edges(:)
    integer(kind=kint), allocatable :: perm(:), invp(:)
    integer(kind=kint) :: e, a, b, i, j, k, count, unique, lo, up
    call fe2_linear_finalize(ctx)
    ierr = 0
    if (n == 0) return
    allocate(edges(size(nodes,1)**2*size(nodes,2)))
    count = 0
    do e = 1, size(nodes,2)
      do a = 1, size(nodes,1)
        i = nodes(a,e)
        if (i == 0) cycle
        do b = 1, size(nodes,1)
          j = nodes(b,e)
          if (j == 0 .or. j == i) cycle
          count = count+1
          edges(count) = int(i-1,8)*int(n,8)+j
        enddo
      enddo
    enddo
    call sort_edges(edges, count)
    unique = 0
    do k = 1, count
      if (k > 1) then
        if (edges(k) == edges(k-1)) cycle
      endif
      unique = unique+1
      ! In-place compaction must not destroy the previous comparison key.
      edges(unique) = edges(k)
    enddo
    ctx%n = n
    ctx%mat%N = n
    ctx%mat%NP = n
    ctx%mat%NDOF = 3
    ctx%mat%symmetric = .true.
    allocate(ctx%mat%indexL(0:n), ctx%mat%indexU(0:n))
    allocate(ctx%mat%itemL(unique/2), ctx%mat%itemU(unique/2))
    ctx%mat%indexL = 0
    ctx%mat%indexU = 0
    lo = 0
    up = 0
    do k = 1, unique
      i = int((edges(k)-1)/int(n,8),kint)+1
      j = int(mod(edges(k)-1,int(n,8)),kint)+1
      if (j < i) then
        lo = lo+1
        ctx%mat%itemL(lo) = j
        ctx%mat%indexL(i) = ctx%mat%indexL(i)+1
      else
        up = up+1
        ctx%mat%itemU(up) = j
        ctx%mat%indexU(i) = ctx%mat%indexU(i)+1
      endif
    enddo
    do i = 1, n
      ctx%mat%indexL(i) = ctx%mat%indexL(i)+ctx%mat%indexL(i-1)
      ctx%mat%indexU(i) = ctx%mat%indexU(i)+ctx%mat%indexU(i-1)
    enddo
    ctx%mat%NPL = lo
    ctx%mat%NPU = up
    allocate(ctx%mat%D(9*n), ctx%mat%AL(9*lo), ctx%mat%AU(9*up))
    ctx%ready = .true.
    call fe2_linear_clear(ctx)
    call hecmw_mf_graph_from_hecmat(ctx%mat, graph)
    allocate(perm(n), invp(n))
    ! Keep micro ordering independent of optional METIS. In particular, tiny
    ! periodic graphs can trigger a divide by zero inside METIS_NodeND.
    call hecmw_ordering_gen(n, n+unique/2, graph%xadj, graph%adjncy, perm, invp, 1, 0)
    call hecmw_mf_symbolic_build(graph, perm, 5, ctx%sym)
    call hecmw_mf_numeric_init(graph, ctx%sym, 64, .false., 0, ctx%factor)
    ctx%factor%mode = 1
    ctx%factor%blr = .false.
    call hecmw_mf_graph_finalize(graph)
  end subroutine

  subroutine fe2_linear_clear(ctx)
    type(fe2_linear_context), intent(inout) :: ctx
    ctx%factored = .false.
    if (.not. ctx%ready) return
    ctx%mat%D = 0.0_kreal
    ctx%mat%AL = 0.0_kreal
    ctx%mat%AU = 0.0_kreal
  end subroutine

  subroutine fe2_linear_add(ctx, nodes, ke)
    type(fe2_linear_context), intent(inout) :: ctx
    integer(kind=kint), intent(in) :: nodes(4)
    real(kind=kreal), intent(in) :: ke(12,12)
    integer(kind=kint) :: i, j, a, b, row, col, pos, off
    ctx%factored = .false.
    do i = 1, 4
      row = nodes(i)
      if (row == 0) cycle
      do j = 1, 4
        col = nodes(j)
        if (col == 0) cycle
        if (row == col) then
          pos = row
        elseif (col < row) then
          pos = locate(ctx%mat%itemL, ctx%mat%indexL(row-1)+1, ctx%mat%indexL(row), col)
        else
          pos = locate(ctx%mat%itemU, ctx%mat%indexU(row-1)+1, ctx%mat%indexU(row), col)
        endif
        do a = 1, 3
          do b = 1, 3
            off = 9*(pos-1)+3*(a-1)+b
            if (row == col) then
              ctx%mat%D(off) = ctx%mat%D(off)+ke(3*i-3+a,3*j-3+b)
            elseif (col < row) then
              ctx%mat%AL(off) = ctx%mat%AL(off)+ke(3*i-3+a,3*j-3+b)
            else
              ctx%mat%AU(off) = ctx%mat%AU(off)+ke(3*i-3+a,3*j-3+b)
            endif
          enddo
        enddo
      enddo
    enddo
  end subroutine

  subroutine fe2_linear_factor(ctx, ierr)
    type(fe2_linear_context), intent(inout) :: ctx
    integer(kind=kint), intent(out) :: ierr
    integer :: nthr
    ierr = 0
    if (ctx%factored) return
    if (ctx%n == 0) then
      ctx%factored = .true.
      return
    endif
    nthr = 1
    !$ nthr = omp_get_max_threads()
    !$ call omp_set_num_threads(1)
    call hecmw_mf_numeric_factor(ctx%mat, ctx%sym, ctx%factor, ierr)
    !$ call omp_set_num_threads(nthr)
    ctx%factored = ierr == 0
  end subroutine

  subroutine fe2_linear_solve(ctx, rhs, x, ierr)
    type(fe2_linear_context), intent(inout) :: ctx
    real(kind=kreal), intent(in) :: rhs(:)
    real(kind=kreal), intent(out) :: x(:)
    integer(kind=kint), intent(out) :: ierr
    real(kind=kreal), allocatable :: residual(:)
    real(kind=kreal) :: scale
    integer :: nthr
    ierr = 0
    x = 0.0_kreal
    if (ctx%n == 0) return
    if (.not. ctx%factored .or. size(rhs) /= 3*ctx%n .or. size(x) /= size(rhs)) then
      ierr = 1
      return
    endif
    if (.not. all(ieee_is_finite(rhs))) then
      ierr = 2
      return
    endif
    if (maxval(abs(rhs)) == 0.0_kreal) return
    nthr = 1
    !$ nthr = omp_get_max_threads()
    !$ call omp_set_num_threads(1)
    call hecmw_mf_numeric_solve(ctx%sym, ctx%factor, rhs, x)
    !$ call omp_set_num_threads(nthr)
    if (.not. all(ieee_is_finite(x))) then
      ierr = 2
      return
    endif
    allocate(residual(size(rhs)))
    call multiply(ctx, x, residual)
    residual = residual-rhs
    scale = maxval(abs(rhs))
    if (maxval(abs(residual))/scale > 1.0e-8_kreal) ierr = 2
  end subroutine

  subroutine multiply(ctx, x, y)
    type(fe2_linear_context), intent(in) :: ctx
    real(kind=kreal), intent(in) :: x(:)
    real(kind=kreal), intent(out) :: y(:)
    integer :: row, col, a, b, k
    y = 0.0_kreal
    do row = 1, ctx%n
      do a = 1, 3
        do b = 1, 3
          y(3*row-3+a) = y(3*row-3+a)+ctx%mat%D(9*(row-1)+3*(a-1)+b)*x(3*row-3+b)
        enddo
      enddo
      do k = ctx%mat%indexL(row-1)+1, ctx%mat%indexL(row)
        col = ctx%mat%itemL(k)
        do a = 1, 3
          do b = 1, 3
            y(3*row-3+a) = y(3*row-3+a)+ctx%mat%AL(9*(k-1)+3*(a-1)+b)*x(3*col-3+b)
          enddo
        enddo
      enddo
      do k = ctx%mat%indexU(row-1)+1, ctx%mat%indexU(row)
        col = ctx%mat%itemU(k)
        do a = 1, 3
          do b = 1, 3
            y(3*row-3+a) = y(3*row-3+a)+ctx%mat%AU(9*(k-1)+3*(a-1)+b)*x(3*col-3+b)
          enddo
        enddo
      enddo
    enddo
  end subroutine

  subroutine fe2_linear_finalize(ctx)
    type(fe2_linear_context), intent(inout) :: ctx
    call hecmw_mf_numeric_finalize(ctx%factor)
    call hecmw_mf_symbolic_finalize(ctx%sym)
    if (ctx%ready) then
      deallocate(ctx%mat%D,ctx%mat%AL,ctx%mat%AU)
      deallocate(ctx%mat%indexL,ctx%mat%indexU,ctx%mat%itemL,ctx%mat%itemU)
    endif
    ctx%n = 0
    ctx%ready = .false.
    ctx%factored = .false.
  end subroutine

  integer function locate(items, lo, hi, value) result(pos)
    integer(kind=kint), intent(in) :: items(:), lo, hi, value
    integer :: l, h, m
    l = lo
    h = hi
    do while (l <= h)
      m = (l+h)/2
      if (items(m) == value) then
        pos = m
        return
      elseif (items(m) < value) then
        l = m+1
      else
        h = m-1
      endif
    enddo
    ! The pattern is built from precisely the same reduced element connectivity.
    error stop 'FE2 internal error: element block missing from the symbolic pattern'
  end function

  subroutine sort_edges(a, n)
    integer(kind=8), intent(inout) :: a(:)
    integer, intent(in) :: n
    integer :: start, last, root, child
    integer(kind=8) :: tmp
    do start = n/2, 1, -1
      call sift(start,n)
    enddo
    do last = n, 2, -1
      tmp = a(last)
      a(last) = a(1)
      a(1) = tmp
      call sift(1,last-1)
    enddo
  contains
    subroutine sift(first, finish)
      integer, intent(in) :: first, finish
      root = first
      do while (2*root <= finish)
        child = 2*root
        if (child < finish) then
          if (a(child) < a(child+1)) child = child+1
        endif
        if (a(root) >= a(child)) exit
        tmp = a(root)
        a(root) = a(child)
        a(child) = tmp
        root = child
      enddo
    end subroutine
  end subroutine
end module m_fstr_fe2_linear
