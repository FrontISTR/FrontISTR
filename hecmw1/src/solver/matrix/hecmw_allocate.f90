!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------

module hecmw_allocate
contains

  subroutine hecmw_allocate_matrix(hecMAT, mat, nBlock)
    use hecmw_util

    implicit none

    type (hecmwST_matrix):: hecMAT, mat
    integer:: nBlock
    integer:: ierr

    allocate( mat%AL( nBlock*hecMAT%NPL ), stat=ierr )
    if ( ierr /= 0 ) then
      write(0,*) 'Allocation error: Not enough memory for matrix!'
      stop
    end if
    allocate( mat%AU( nBlock*hecMAT%NPU ), stat=ierr )
    if ( ierr /= 0 ) then
      write(0,*) 'Allocation error: Not enough memory for matrix!'
      stop
    end if
    allocate( mat%D ( nBlock*hecMAT%NP  ), stat=ierr )
    if ( ierr /= 0 ) then
      write(0,*) 'Allocation error: Not enough memory for matrix!'
      stop
    end if

    MAT%AL = 0.0d0
    MAT%AU = 0.0d0
    MAT%D  = 0.0d0

  end subroutine hecmw_allocate_matrix

  subroutine hecMAT_finalize( hecMAT )
    use hecmw_util
    implicit none
    type( hecmwST_matrix ) :: hecMAT
    integer ::  ndof, nn, ierror, idbg
    ndof = hecMAT%NDOF
    nn = ndof*ndof
    idbg = 0
    if( associated(hecMAT%AL) ) then
      deallocate(hecMAT%AL                  ,stat=ierror)
      if( ierror /= 0 ) then
        write(idbg,*) 'stop due to deallocation error'
        call flush(idbg)
        call hecmw_abort( hecmw_comm_get_comm())
      end if
    endif
    if( associated(hecMAT%AU) ) then
      deallocate(hecMAT%AU                  ,stat=ierror)
      if( ierror /= 0 ) then
        write(idbg,*) 'stop due to deallocation error'
        call flush(idbg)
        call hecmw_abort( hecmw_comm_get_comm())
      end if
    endif
    if( associated(hecMAT%B) ) then
      deallocate(hecMAT%B                   ,stat=ierror)
      if( ierror /= 0 ) then
        write(idbg,*) 'stop due to deallocation error'
        call flush(idbg)
        call hecmw_abort( hecmw_comm_get_comm())
      end if
    endif
    if( associated(hecMAT%D) ) then
      deallocate(hecMAT%D                   ,stat=ierror)
      if( ierror /= 0 ) then
        write(idbg,*) 'stop due to deallocation error'
        call flush(idbg)
        call hecmw_abort( hecmw_comm_get_comm())
      end if
    endif
    if( associated(HECMAT%X) ) then
      deallocate(hecMAT%X                   ,stat=ierror)
      if( ierror /= 0 ) then
        write(idbg,*) 'stop due to deallocation error'
        call flush(idbg)
        call hecmw_abort( hecmw_comm_get_comm())
      end if
    endif
    if( associated(hecMAT%A) ) then
      deallocate(hecMAT%A                   ,stat=ierror)
      if( ierror /= 0 ) then
        write(idbg,*) 'stop due to deallocation error'
        call flush(idbg)
        call hecmw_abort( hecmw_comm_get_comm())
      end if
    endif
  end subroutine hecMAT_finalize

  subroutine hecmw_allocate_vector_I(vector, size)
    use hecmw_util
    implicit none

    integer(kind=kint), pointer:: vector(:)
    integer(kind=kint):: size
    integer(kind=kint):: ierr

    allocate( vector( size ), stat=ierr )
    if ( ierr /= 0 ) then
      write(0,*) 'Allocation error: Not enough memory for integer array!'
      stop
    end if

    vector = 0
  end subroutine hecmw_allocate_vector_I

  subroutine hecmw_allocate_vector_R(vector, size)
    use hecmw_util
    implicit none

    real(kind=kreal), pointer:: vector(:)
    integer(kind=kint):: size
    integer(kind=kint):: ierr

    allocate( vector( size ), stat=ierr )
    if ( ierr /= 0 ) then
      write(0,*) 'Allocation error: Not enough memory for real array!'
      stop
    end if

    vector = 0.0d0
  end subroutine hecmw_allocate_vector_R

end module hecmw_allocate
