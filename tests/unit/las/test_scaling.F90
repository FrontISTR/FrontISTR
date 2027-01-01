!-------------------------------------------------------------------------------
! Copyright (c) 2026 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
! Checks the scaling of the system by !SOLVER, SCALING=YES: hecmw_solver_scaling_fw turns [A] and
! {b} into [S][A][S] and [S]{b}, where the diagonal matrix [S] makes the diagonal of the result 1,
! and hecmw_solver_scaling_bk restores [A] and {b} and turns the solution {x} into [S]{x}.
! Each number of dof per node with its own routine (3, 4, 6) and those without (1, 2, 5) are checked.
! The diagonal of [A] holds powers of 4 and the other values are small integers, so everything is
! exact and compared for equality.
program test_scaling
  use hecmw_util
  use hecmw_matrix_misc
  use hecmw_solver_scaling
  implicit none

  integer(kind=kint), parameter :: N = 5
  integer(kind=kint) :: nfail, ntest, ndof
#ifndef HECMW_SERIAL
  integer(kind=kint) :: ierr

  call MPI_Init( ierr )   ! hecmw_solver_scaling_fw calls MPI_Wtime
#endif

  nfail = 0
  ntest = 0
  do ndof = 1, 6
    call check( ndof )
  enddo

  write(*,'(a,i0,a,i0)') 'test_scaling: failed ', nfail, ' of ', ntest
#ifndef HECMW_SERIAL
  call MPI_Finalize( ierr )
#endif
  if( nfail > 0 ) stop 1

contains

  subroutine check( ndof )
    integer(kind=kint), intent(in) :: ndof
    type(hecmwST_local_mesh) :: hecMESH
    type(hecmwST_matrix)     :: hecMAT
    real(kind=kreal) :: time
    integer(kind=kint) :: i

    hecMESH%n_neighbor_pe = 0
    hecMESH%n_node = N
    call make_system( ndof, hecMAT )
    call hecmw_mat_set_scaling( hecMAT, 1 )
    time = 0.d0

    call hecmw_solver_scaling_fw( hecMESH, hecMAT, time )
    call report( ndof, 'scaled [A]', wrong_matrix( ndof, hecMAT, .true. ) )
    call report( ndof, 'scaled {b}', count( hecMAT%B /= [(b_value( i )*s_value( i ), i=1,N*ndof)] ) )

    hecMAT%X(:) = 1.d0
    call hecmw_solver_scaling_bk( hecMAT )
    call report( ndof, 'restored [A]', wrong_matrix( ndof, hecMAT, .false. ) )
    call report( ndof, 'restored {b}', count( hecMAT%B /= [(b_value( i ), i=1,N*ndof)] ) )
    call report( ndof, 'solution {x}', count( hecMAT%X /= [(s_value( i ), i=1,N*ndof)] ) )
    call hecmw_mat_finalize( hecMAT )
  end subroutine check

  subroutine report( ndof, name, nwrong )
    integer(kind=kint), intent(in) :: ndof, nwrong
    character(len=*), intent(in)   :: name
    ntest = ntest+1
    if( nwrong > 0 ) nfail = nfail+1
    write(*,'(a,a,i0,a,a,a,i0)') merge( 'PASS', 'FAIL', nwrong == 0 ), ' ndof=', ndof, ' ', name, ': wrong values ', nwrong
  end subroutine report

  !> Diagonal value of [S] in row i. It differs between the dof of a node and between the nodes
  real(kind=kreal) function s_value( i )
    integer(kind=kint), intent(in) :: i
    s_value = 0.5d0**mod( 3*i, 13 )
  end function s_value

  real(kind=kreal) function a_value( i, j )
    integer(kind=kint), intent(in) :: i, j
    if( i == j ) then
      a_value = 1.d0/s_value( i )**2
    else
      a_value = mod( 7*i+13*j, 11 )-5
    endif
  end function a_value

  real(kind=kreal) function b_value( i )
    integer(kind=kint), intent(in) :: i
    b_value = mod( 17*i, 19 )-9
  end function b_value

  !> A system in which every node is connected to all the others
  subroutine make_system( ndof, hecMAT )
    integer(kind=kint), intent(in)    :: ndof
    type(hecmwST_matrix), intent(out) :: hecMAT
    integer(kind=kint) :: i, j, nl, nu

    call hecmw_mat_init( hecMAT )
    hecMAT%N = N
    hecMAT%NP = N
    hecMAT%NDOF = ndof
    hecMAT%NPL = N*(N-1)/2
    hecMAT%NPU = N*(N-1)/2
    allocate( hecMAT%indexL(0:N), hecMAT%indexU(0:N), hecMAT%itemL(hecMAT%NPL), hecMAT%itemU(hecMAT%NPU) )
    allocate( hecMAT%D(ndof**2*N), hecMAT%AL(ndof**2*hecMAT%NPL), hecMAT%AU(ndof**2*hecMAT%NPU) )
    allocate( hecMAT%B(ndof*N), hecMAT%X(ndof*N) )
    hecMAT%B(:) = [(b_value( i ), i=1,ndof*N)]
    hecMAT%indexL(0) = 0
    hecMAT%indexU(0) = 0
    nl = 0
    nu = 0
    do i = 1, N
      hecMAT%D(ndof**2*(i-1)+1:ndof**2*i) = block( ndof, i, i, .false. )
      do j = 1, N
        if( j < i ) then
          nl = nl+1
          hecMAT%itemL(nl) = j
          hecMAT%AL(ndof**2*(nl-1)+1:ndof**2*nl) = block( ndof, i, j, .false. )
        elseif( j > i ) then
          nu = nu+1
          hecMAT%itemU(nu) = j
          hecMAT%AU(ndof**2*(nu-1)+1:ndof**2*nu) = block( ndof, i, j, .false. )
        endif
      enddo
      hecMAT%indexL(i) = nl
      hecMAT%indexU(i) = nu
    enddo
  end subroutine make_system

  !> Values of [A], or of [S][A][S], between nodes i and j, row by row
  function block( ndof, i, j, scaled )
    integer(kind=kint), intent(in) :: ndof, i, j
    logical, intent(in) :: scaled
    real(kind=kreal) :: block(ndof**2)
    integer(kind=kint) :: k, l, row, col
    do k = 1, ndof
      do l = 1, ndof
        row = ndof*(i-1)+k
        col = ndof*(j-1)+l
        block(ndof*(k-1)+l) = a_value( row, col )
        if( scaled ) block(ndof*(k-1)+l) = a_value( row, col )*s_value( row )*s_value( col )
      enddo
    enddo
  end function block

  integer(kind=kint) function wrong_matrix( ndof, hecMAT, scaled )
    integer(kind=kint), intent(in)   :: ndof
    type(hecmwST_matrix), intent(in) :: hecMAT
    logical, intent(in) :: scaled
    integer(kind=kint) :: i, k
    wrong_matrix = 0
    do i = 1, N
      wrong_matrix = wrong_matrix+count( hecMAT%D(ndof**2*(i-1)+1:ndof**2*i) /= block( ndof, i, i, scaled ) )
      do k = hecMAT%indexL(i-1)+1, hecMAT%indexL(i)
        wrong_matrix = wrong_matrix+count( hecMAT%AL(ndof**2*(k-1)+1:ndof**2*k) /= block( ndof, i, hecMAT%itemL(k), scaled ) )
      enddo
      do k = hecMAT%indexU(i-1)+1, hecMAT%indexU(i)
        wrong_matrix = wrong_matrix+count( hecMAT%AU(ndof**2*(k-1)+1:ndof**2*k) /= block( ndof, i, hecMAT%itemU(k), scaled ) )
      enddo
    enddo
  end function wrong_matrix

end program test_scaling
