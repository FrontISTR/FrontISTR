!-------------------------------------------------------------------------------
! Copyright (c) 2026 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
! Checks the orderings that SSOR and ILU use for the threads: reverse Cuthill-McKee and
! multicolor. A small domain can have nodes that are connected only with nodes of other
! domains, or not at all, and each ordering must still number every node once.
program test_ordering
  use hecmw_util
  use m_hecmw_matrix_ordering_CM
  use m_hecmw_matrix_ordering_MC
  implicit none

  integer(kind=kint) :: nfail, ntest, i
  integer(kind=kint) :: none(2,0)

  nfail = 0
  ntest = 0
  ! nodes with a number larger than n belong to other domains
  call check( 'no nodes', 0, none )
  call check( 'one node', 1, none )
  call check( 'one node, connected with other domains', 1, reshape( [1,2, 1,3], [2,2] ) )
  call check( 'no two nodes connected', 3, none )
  call check( 'connected only with other domains', 3, reshape( [1,4, 2,4, 2,5, 3,5], [2,4] ) )
  call check( 'two parts and one node', 6, reshape( [1,2, 2,3, 4,5], [2,3] ) )
  call check( 'chain', 50, reshape( [(i, i+1, i=1,49)], [2,49] ) )

  write(*,'(a,i0,a,i0)') 'test_ordering: failed ', nfail, ' of ', ntest
  if( nfail > 0 ) stop 1

contains

  !> Order n nodes, connected by the given pairs (smaller number first)
  subroutine check( name, n, pairs )
    character(len=*), intent(in)   :: name
    integer(kind=kint), intent(in) :: n, pairs(:,:)
    integer(kind=kint) :: indexL(0:n), indexU(0:n), itemL(size(pairs,2)), itemU(size(pairs,2))
    integer(kind=kint) :: perm_rcm(n), perm(n), iperm(n), color(0:n), ncolor, i, k, nl, nu

    nl = 0
    nu = 0
    indexL(0) = 0
    indexU(0) = 0
    do i = 1, n
      do k = 1, size(pairs,2)
        if( pairs(2,k) == i ) then
          nl = nl+1
          itemL(nl) = pairs(1,k)
        else if( pairs(1,k) == i ) then
          nu = nu+1
          itemU(nu) = pairs(2,k)
        endif
      enddo
      indexL(i) = nl
      indexU(i) = nu
    enddo

    call hecmw_matrix_ordering_RCM( n, indexL, itemL, indexU, itemU, perm_rcm, iperm )
    call report( name, 'RCM', is_numbering( n, perm_rcm, iperm ) )
    call hecmw_matrix_ordering_MC( n, indexL, itemL, indexU, itemU, perm_rcm, 10, ncolor, color, perm, iperm )
    call report( name, 'MC', is_numbering( n, perm, iperm ) .and. is_coloring( n, pairs, 1, ncolor, color, iperm ) )
    call hecmw_matrix_ordering_MC_L1( n, indexL, itemL, indexU, itemU, perm_rcm, 10, ncolor, color, perm, iperm )
    call report( name, 'MC_L1', is_numbering( n, perm, iperm ) .and. is_coloring( n, pairs, 2, ncolor, color, iperm ) )
    call hecmw_matrix_ordering_MC_L2( n, indexL, itemL, indexU, itemU, perm_rcm, 10, ncolor, color, perm, iperm )
    call report( name, 'MC_L2', is_numbering( n, perm, iperm ) .and. is_coloring( n, pairs, 3, ncolor, color, iperm ) )
  end subroutine check

  subroutine report( name, ordering, passed )
    character(len=*), intent(in) :: name, ordering
    logical, intent(in)          :: passed
    ntest = ntest+1
    if( .not. passed ) nfail = nfail+1
    write(*,'(6a)') merge( 'PASS', 'FAIL', passed ), ' ', ordering, ' (', name, ')'
  end subroutine report

  !> Whether perm holds each of 1..n once and iperm is its inverse
  logical function is_numbering( n, perm, iperm )
    integer(kind=kint), intent(in) :: n, perm(:), iperm(:)
    integer(kind=kint) :: i
    is_numbering = all( perm >= 1 .and. perm <= n )
    if( is_numbering ) is_numbering = all( iperm(perm) == [(i, i=1,n)] )
  end function is_numbering

  !> Whether the colors hold all nodes and no two nodes of one color are linked by nlink connections or fewer
  !> (1 for ILU(0), 2 for ILU(1) and 3 for ILU(2), whose fill-in connects such nodes)
  logical function is_coloring( n, pairs, nlink, ncolor, color, iperm )
    integer(kind=kint), intent(in) :: n, pairs(:,:), nlink, ncolor, color(0:), iperm(:)
    logical :: connected(n,n), linked(n,n)
    integer(kind=kint) :: i, j, k
    is_coloring = ( ncolor >= 0 .and. ncolor <= n )
    if( is_coloring ) is_coloring = ( color(0) == 0 .and. color(ncolor) == n )
    if( .not. is_coloring ) return
    connected(:,:) = .false.
    do k = 1, size(pairs,2)
      if( pairs(2,k) > n ) cycle
      connected(pairs(1,k),pairs(2,k)) = .true.
      connected(pairs(2,k),pairs(1,k)) = .true.
    enddo
    linked(:,:) = connected(:,:)
    do k = 2, nlink
      linked = linked .or. matmul( linked, connected )
    enddo
    do j = 2, n
      do i = 1, j-1
        if( .not. linked(i,j) ) cycle
        if( color_of( iperm(i), ncolor, color ) == color_of( iperm(j), ncolor, color ) ) is_coloring = .false.
      enddo
    enddo
  end function is_coloring

  integer(kind=kint) function color_of( inew, ncolor, color )
    integer(kind=kint), intent(in) :: inew, ncolor, color(0:)
    color_of = count( color(0:ncolor-1) < inew )
  end function color_of

end program test_ordering
