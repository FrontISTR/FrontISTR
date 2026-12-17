!-------------------------------------------------------------------------------
! Copyright (c) 2026 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
! Subroutines that expand, shrink and reallocate pointer arrays of one type.
! Include this file with #include in the contains part of hecmw_setup_util.
! Before including it, define
!   HECMW_ARRAY_TYPE : the type of the elements
!   HECMW_ARRAY_ZERO : the value of the new elements
!   HECMW_ARRAY_LB   : the lower bound of the arrays
! and the names of the subroutines to define (leave a name undefined to skip it)
!   HECMW_EXPAND_ARRAY     : array(lb:) -> array(lb:), keeping the items
!   HECMW_EXPAND_ARRAY2    : array(old_size, column) -> array(new_size, column)
!   HECMW_DELETE_ARRAY     : removes the last items of array(lb:)
!   HECMW_REALLOCATE_ARRAY : allocates array(lb:) again without the items
! All these macros are undefined at the end of this file.

#ifdef HECMW_EXPAND_ARRAY
  subroutine HECMW_EXPAND_ARRAY( array, old_size, new_size )
    implicit none
    HECMW_ARRAY_TYPE, pointer :: array(:)
    integer(kind=kint) :: old_size, new_size, i
    HECMW_ARRAY_TYPE, pointer :: temp(:)
    integer(kind=kint), parameter :: lb = HECMW_ARRAY_LB

    if( old_size >= new_size ) then
      return
    end if

    if( associated( array ) ) then
      allocate(temp(lb:lb+old_size-1))
      do i=lb, lb+old_size-1
        temp(i) = array(i)
      end do
      deallocate(array)
      allocate(array(lb:lb+new_size-1))
      array = HECMW_ARRAY_ZERO
      do i=lb, lb+old_size-1
        array(i) = temp(i)
      end do
      deallocate(temp)
    else
      allocate(array(lb:lb+new_size-1))
      array = HECMW_ARRAY_ZERO
    end if
  end subroutine HECMW_EXPAND_ARRAY
#endif

#ifdef HECMW_EXPAND_ARRAY2
  ! array( old_size, column ) -> array( new_size, column )
  subroutine HECMW_EXPAND_ARRAY2( array, column, old_size, new_size )
    implicit none
    HECMW_ARRAY_TYPE, pointer :: array(:,:)
    integer(kind=kint) :: column, old_size, new_size, i,j
    HECMW_ARRAY_TYPE, pointer :: temp(:,:)

    if( old_size >= new_size ) then
      return
    end if

    if( associated( array ) ) then
      allocate(temp(old_size,column))
      do i=1, old_size
        do j=1,column
          temp(i,j) = array(i,j)
        end do
      end do
      deallocate(array)
      allocate(array(new_size,column))
      array = HECMW_ARRAY_ZERO
      do i=1, old_size
        do j=1,column
          array(i,j) = temp(i,j)
        end do
      end do
      deallocate(temp)
    else
      allocate(array(new_size, column))
      array = HECMW_ARRAY_ZERO
    end if
  end subroutine HECMW_EXPAND_ARRAY2
#endif

#ifdef HECMW_DELETE_ARRAY
  subroutine HECMW_DELETE_ARRAY( array, old_size, nitem )
    implicit none
    HECMW_ARRAY_TYPE, pointer    :: array(:)  !< array to be modified
    integer(kind=kint), intent(in) :: old_size  !< current array size
    integer(kind=kint), intent(in) :: nitem     !< number of items to be deleted
    integer(kind=kint) :: i
    HECMW_ARRAY_TYPE, pointer :: temp(:)
    integer(kind=kint), parameter :: lb = HECMW_ARRAY_LB

    if( old_size < nitem ) then
      return
    end if

    if( old_size == nitem ) then
      deallocate( array )
      return
    endif

    allocate(temp(lb:lb+old_size-1))
    do i=lb, lb+old_size-nitem-1
      temp(i) = array(i)
    end do
    deallocate(array)
    allocate(array(lb:lb+old_size-nitem-1))
    array = HECMW_ARRAY_ZERO
    do i=lb, lb+old_size-nitem-1
      array(i) = temp(i)
    end do
    deallocate(temp)
  end subroutine HECMW_DELETE_ARRAY
#endif

#ifdef HECMW_REALLOCATE_ARRAY
  subroutine HECMW_REALLOCATE_ARRAY( array, n )
    implicit none
    HECMW_ARRAY_TYPE, pointer :: array(:)
    integer(kind=kint) :: n
    integer(kind=kint), parameter :: lb = HECMW_ARRAY_LB

    if( associated( array )) deallocate(array)
    allocate( array(lb:lb+n-1))
  end subroutine HECMW_REALLOCATE_ARRAY
#endif

#undef HECMW_ARRAY_TYPE
#undef HECMW_ARRAY_ZERO
#undef HECMW_ARRAY_LB
#undef HECMW_EXPAND_ARRAY
#undef HECMW_EXPAND_ARRAY2
#undef HECMW_DELETE_ARRAY
#undef HECMW_REALLOCATE_ARRAY
