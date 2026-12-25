!-------------------------------------------------------------------------------
! Copyright (c) 2026 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
! Checks hecmw_matvec when the matrix or the number of threads differs from that of the
! previous product, and when fewer threads run than omp_get_max_threads tells. The rows are
! shared among the threads by a table that hecmw_matvec keeps between the calls, and a table
! made for another matrix can miss rows.
! Each number of dof per node with its own routine (1, 2, 3, 4, 6) and one without (5) goes
! through the same sequence of products.
! The matrix and the vector hold small integers, so the products are exact in any order of
! summation and are compared for equality.
program test_matvec
  use hecmw_util
  use hecmw_matrix_misc
  use hecmw_solver_las
  !$ use omp_lib
  implicit none

  integer(kind=kint) :: nfail, ntest, ndof, nthread
#ifndef HECMW_SERIAL
  integer(kind=kint) :: ierr

  call MPI_Init( ierr )   ! hecmw_matvec calls MPI_Wtime
#endif

  nfail = 0
  ntest = 0
  nthread = 1
  !$ nthread = omp_get_max_threads()
  !$ call omp_set_max_active_levels( 1 )

  do ndof = 1, 6
    call check( ndof, 1000, 10, nthread, 'first product' )
    call check( ndof, 1000, 10, nthread, 'same matrix' )
    call check( ndof, 1001, 10, nthread, 'one more row' )
    call check( ndof, 1000, 10, nthread, 'one row fewer' )
    call check( ndof, 1000, 10, 1,       'one thread' )
    call check( ndof, 1000, 10, nthread, 'all threads' )
    ! fewer rows than the parts that the rows are divided into
    call check( ndof, 50,   10, nthread, 'few rows' )
    call check( ndof, 50,   10, 1,       'few rows, one thread' )
    call check( ndof, 50,   10, nthread, 'few rows, all threads' )
    call check( ndof, 51,   10, nthread, 'few rows, one more row' )
    ! the same number of nonzero blocks, diagonal ones included
    call check( ndof, 334,  1,  nthread, 'tridiagonal' )
    call check( ndof, 1000, 0,  nthread, 'diagonal, as many blocks' )
    ! hecmw_matvec called in a parallel region runs on one thread
    !$omp parallel
    !$omp single
    call check( ndof, 1000, 10, nthread, 'fewer threads than expected' )
    !$omp end single
    !$omp end parallel
  enddo

  write(*,'(a,i0,a,i0)') 'test_matvec: failed ', nfail, ' of ', ntest
#ifndef HECMW_SERIAL
  call MPI_Finalize( ierr )
#endif
  if( nfail > 0 ) stop 1

contains

  subroutine check( ndof, n, band, nt, name )
    integer(kind=kint), intent(in) :: ndof, n, band, nt
    character(len=*), intent(in)   :: name
    type(hecmwST_local_mesh) :: hecMESH
    type(hecmwST_matrix)     :: hecMAT
    real(kind=kreal), allocatable :: x(:), y(:), y_ref(:)
    integer(kind=kint) :: i, nwrong

    !$ call omp_set_num_threads( nt )
    hecMESH%n_neighbor_pe = 0
    call make_matrix( ndof, n, band, hecMAT )
    allocate( x(n*ndof), y(n*ndof), y_ref(n*ndof) )
    do i = 1, n*ndof
      x(i) = x_value( i )
    enddo
    call direct_product( ndof, n, band, y_ref )
    y(:) = huge( 1.d0 )
    call hecmw_matvec_setup( hecMAT )
    call hecmw_matvec( hecMESH, hecMAT, x, y )
    call hecmw_matvec_teardown( hecMAT )

    nwrong = count( y /= y_ref )
    ntest = ntest+1
    if( nwrong > 0 ) nfail = nfail+1
    write(*,'(a,a,i0,a,i0,a,i0,a,a,a,i0)') merge( 'PASS', 'FAIL', nwrong == 0 ), ' ndof=', ndof, &
      ' n=', n, ' threads=', nt, ' (', name, '): wrong values ', nwrong
    call hecmw_mat_finalize( hecMAT )
  end subroutine check

  !> Columns of row i other than i and not farther than band from it, in ascending order
  subroutine row_columns( n, band, i, ncol, col )
    integer(kind=kint), intent(in)  :: n, band, i
    integer(kind=kint), intent(out) :: ncol, col(4)
    integer(kind=kint), parameter :: offset(4) = [-10, -1, 1, 10]
    integer(kind=kint) :: k
    ncol = 0
    do k = 1, 4
      if( abs( offset(k) ) > band ) cycle
      if( i+offset(k) < 1 .or. i+offset(k) > n ) cycle
      ncol = ncol+1
      col(ncol) = i+offset(k)
    enddo
  end subroutine row_columns

  real(kind=kreal) function a_value( i, j, k, l )
    integer(kind=kint), intent(in) :: i, j, k, l
    a_value = mod( 7*i+13*j+3*k+5*l, 11 )-5
  end function a_value

  real(kind=kreal) function x_value( i )
    integer(kind=kint), intent(in) :: i
    x_value = mod( 17*i, 19 )-9
  end function x_value

  subroutine make_matrix( ndof, n, band, hecMAT )
    integer(kind=kint), intent(in)    :: ndof, n, band
    type(hecmwST_matrix), intent(out) :: hecMAT
    integer(kind=kint) :: i, k, ncol, col(4), nl, nu

    call hecmw_mat_init( hecMAT )
    hecMAT%N = n
    hecMAT%NP = n
    hecMAT%NDOF = ndof
    allocate( hecMAT%indexL(0:n), hecMAT%indexU(0:n), hecMAT%itemL(2*n), hecMAT%itemU(2*n) )
    allocate( hecMAT%D(ndof*ndof*n), hecMAT%AL(ndof*ndof*2*n), hecMAT%AU(ndof*ndof*2*n) )
    nl = 0
    nu = 0
    hecMAT%indexL(0) = 0
    hecMAT%indexU(0) = 0
    do i = 1, n
      call set_block( ndof, i, i, i, hecMAT%D )
      call row_columns( n, band, i, ncol, col )
      do k = 1, ncol
        if( col(k) < i ) then
          nl = nl+1
          hecMAT%itemL(nl) = col(k)
          call set_block( ndof, i, col(k), nl, hecMAT%AL )
        else
          nu = nu+1
          hecMAT%itemU(nu) = col(k)
          call set_block( ndof, i, col(k), nu, hecMAT%AU )
        endif
      enddo
      hecMAT%indexL(i) = nl
      hecMAT%indexU(i) = nu
    enddo
    hecMAT%NPL = nl
    hecMAT%NPU = nu
  end subroutine make_matrix

  subroutine set_block( ndof, i, j, pos, a )
    integer(kind=kint), intent(in)  :: ndof, i, j, pos
    real(kind=kreal), intent(inout) :: a(:)
    integer(kind=kint) :: k, l
    do k = 1, ndof
      do l = 1, ndof
        a(ndof*ndof*(pos-1)+ndof*(k-1)+l) = a_value( i, j, k, l )
      enddo
    enddo
  end subroutine set_block

  !> The product from a_value and x_value, without hecmwST_matrix
  subroutine direct_product( ndof, n, band, y )
    integer(kind=kint), intent(in) :: ndof, n, band
    real(kind=kreal), intent(out)  :: y(:)
    integer(kind=kint) :: i, k, l, m, ncol, col(5)
    y(:) = 0.d0
    do i = 1, n
      call row_columns( n, band, i, ncol, col )
      ncol = ncol+1
      col(ncol) = i
      do m = 1, ncol
        do k = 1, ndof
          do l = 1, ndof
            y(ndof*(i-1)+k) = y(ndof*(i-1)+k)+a_value( i, col(m), k, l )*x_value( ndof*(col(m)-1)+l )
          enddo
        enddo
      enddo
    enddo
  end subroutine direct_product

end program test_matvec
