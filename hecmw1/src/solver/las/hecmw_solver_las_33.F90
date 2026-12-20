!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------

module hecmw_solver_las_33
  use hecmw_util
  use hecmw_matrix_misc
  implicit none

  private

  public :: hecmw_matvec_33_setup
  public :: hecmw_matvec_33_teardown
  public :: hecmw_matvec_33
  public :: hecmw_matresid_33
  public :: hecmw_rel_resid_L2_33
  public :: hecmw_Tvec_33
  public :: hecmw_Ttvec_33

  ! Implementation in use between hecmw_matvec_33_setup and hecmw_matvec_33_teardown.
  ! Callers outside that interval (eigenvalue analysis, contact, heat conduction) find
  ! BSR here, which is the only implementation that needs no data of its own.
  integer(kind=kint), save :: matvec_impl = HECMW_MATVEC_IMPL_BSR

  ! a format may be selected on a build that carries no matvec for it; saying so once
  ! per run keeps the fallback from looking like the requested format took effect
  logical, save :: matvec_impl_missing_reported = .false.
#ifdef HECMW_ARCH_FX64

  integer(kind=kint), save :: N, NP, NZIN
  integer(kind=kint), allocatable, save :: index_i(:), item_i(:)
  real(kind=kreal), allocatable, save   :: A_i(:)
#endif
#ifdef USE_NLC_SBLAS

  ! add for NLC SBLAS >>>
  integer(kind=8), save :: hnd
  integer, allocatable, save :: iacol(:), iarow(:)
  real(kind=kreal), allocatable, save:: aval(:)
  ! <<< add for NLC SBLAS
#endif

  ! added for tuning >>>
  integer, parameter :: numOfBlockPerThread = 100
  logical, save :: isFirst = .true.
  integer, save :: numOfThread = 1
  integer, save, allocatable :: startPos(:), endPos(:)
  integer(kind=kint), save :: sectorCacheSize0, sectorCacheSize1
  ! <<< added for tuning

contains

  !C
  !C***
  !C*** hecmw_matvec_33_setup
  !C***
  !C
  subroutine hecmw_matvec_33_setup (hecMAT)
    use hecmw_util
    use hecmw_jad_type
    implicit none
    type (hecmwST_matrix), intent(in), target :: hecMAT

    ! JAD takes over the whole matvec, so the tuned implementations must stay out of it
    if (hecmw_JAD_IS_INITIALIZED().ne.0) return

    matvec_impl = hecmw_mat_get_matvec_impl(hecMAT)
    if (matvec_impl == HECMW_MATVEC_IMPL_CSR) call hecmw_matvec_setup_33(hecMAT)
    if (matvec_impl == HECMW_MATVEC_IMPL_SBLAS) call hecmw_matvec_33_setup_sblas(hecMAT)
  end subroutine hecmw_matvec_33_setup

  subroutine hecmw_matvec_33_setup_sblas (hecMAT)
    use hecmw_util
    use m_hecmw_comm_f
#ifdef USE_NLC_SBLAS
    use sblas
#endif
    implicit none
    type (hecmwST_matrix), intent(in), target :: hecMAT
#ifdef USE_NLC_SBLAS

    real(kind=kreal) :: START_TIME, END_TIME
    integer(kind=kint) :: i, j, nn
    integer :: ierr
    integer :: mrow, ncol, nnz, idx, ii, jj

    START_TIME = hecmw_Wtime()
    write(0,*) 'NLC SBLASS version'
    if(kreal .eq. 8) then
      ! the rows of the internal nodes as a general matrix: the values need not be
      ! symmetric, and y is written for its N*NDOF rows only
      nn=hecMAT%NDOF*hecMAT%NDOF
      mrow=hecMAT%N*hecMAT%NDOF
      ncol=hecMAT%NP*hecMAT%NDOF
      nnz=(hecMAT%indexL(hecMAT%N)+hecMAT%N+hecMAT%indexU(hecMAT%N))*nn
      allocate(iacol(nnz))
      allocate(iarow(nnz))
      allocate(aval(nnz))
      idx=1
      do i=1, hecMAT%N
        do j=hecMAT%indexL(i-1)+1, hecMAT%indexL(i)
          do ii=0, hecMAT%NDOF-1
            do jj=0, hecMAT%NDOF-1
              aval(idx)=hecMAT%AL((j-1)*nn+ii*hecMAT%NDOF+jj+1)
              iacol(idx)=(hecMAT%itemL(j)-1)*hecMAT%NDOF+1+jj
              iarow(idx)=(i-1)*hecMAT%NDOF+1+ii
              idx=idx+1
            enddo
          enddo
        enddo
        do ii=0, hecMAT%NDOF-1
          do jj=0, hecMAT%NDOF-1
            aval(idx)=hecMAT%D((i-1)*nn+ii*hecMAT%NDOF+jj+1)
            iacol(idx)=(i-1)*hecMAT%NDOF+1+jj
            iarow(idx)=(i-1)*hecMAT%NDOF+1+ii
            idx=idx+1
          enddo
        enddo
        do j=hecMAT%indexU(i-1)+1, hecMAT%indexU(i)
          do ii=0, hecMAT%NDOF-1
            do jj=0, hecMAT%NDOF-1
              aval(idx)=hecMAT%AU((j-1)*nn+ii*hecMAT%NDOF+jj+1)
              iacol(idx)=(hecMAT%itemU(j)-1)*hecMAT%NDOF+1+jj
              iarow(idx)=(i-1)*hecMAT%NDOF+1+ii
              idx=idx+1
            enddo
          enddo
        enddo
      enddo
      call sblas_create_matrix_handle_from_coo_rd (mrow, ncol, nnz, iarow, iacol,&
                                                   aval, SBLAS_INDEXING_1, SBLAS_GENERAL, hnd, ierr)
      if(ierr .ne. SBLAS_OK)then
        write(0,*) 'sblas_create_matrix_handle_from_coo_rd failed', ierr
        call hecmw_abort(hecmw_comm_get_comm())
      endif
      call sblas_analyze_mv_rd(SBLAS_NON_TRANSPOSE, hnd, ierr)
      if(ierr .ne. SBLAS_OK)then
        write(0,*) 'sblas_analyze_mv_rd failed', ierr
        call hecmw_abort(hecmw_comm_get_comm())
      endif
    else
      write(0,*) 'NLC-SBLAS single precision version is not implemented'
    endif
    END_TIME = hecmw_Wtime()
    write(0,*) 'sblas mv setup time=', END_TIME-START_TIME
#endif
  end subroutine hecmw_matvec_33_setup_sblas

  subroutine hecmw_matvec_setup_33 (hecMAT)
    use hecmw_jad_type
    use hecmw_matrix_misc
    implicit none
    type (hecmwST_matrix), intent(in), target :: hecMAT
#ifdef HECMW_ARCH_FX64

    integer(kind=kint) :: i, j, k

    if (hecmw_JAD_IS_INITIALIZED().ne.0) return

    N = hecMAT%N
    NP = hecMAT%NP
    if( allocated(index_i) ) deallocate(index_i)
    if( allocated(item_i) ) deallocate(item_i)
    if( allocated(A_i) ) deallocate(A_i)
    !if( allocated(index_o) ) deallocate(index_o)
    !if( allocated(item_o) ) deallocate(item_o)
    !if( allocated(A_o) ) deallocate(A_o)

    !count nonzero elements
    NZIN = hecMAT%indexL(N) + N + hecMAT%indexU(N)
    !NZOUT = 0
    !! upper
    !do i=1,N
    !  do k=hecMAT%indexU(i-1)+1,hecMAT%indexU(i)
    !    j = hecMAT%itemU(k)
    !    if( j > N ) NZOUT = NZOUT + 1
    !  end do
    !end do
    !NZIN = NZIN - NZOUT

    allocate(index_i(0:N),item_i(3*NZIN),A_i(9*NZIN))
    !allocate(index_o(0:N),item_o(3*NZOUT),A_o(9*NZOUT))

    ! set value
    NZIN = 0
    !NZOUT = 0
    index_i(0) = 0
    !index_o(0) = 0
    do i=1,N
      ! lower
      do k=hecMAT%indexL(i-1)+1,hecMAT%indexL(i)
        j = hecMAT%itemL(k)
        item_i(NZIN+1) = 3*j-2
        item_i(NZIN+2) = 3*j-1
        item_i(NZIN+3) = 3*j
        NZIN = NZIN + 3
        A_i(3*NZIN-8:3*NZIN) = hecMAT%AL(9*k-8:9*k)
        call hecmw_mat_block_transpose_33(A_i(3*NZIN-8:3*NZIN))
      end do
      ! diag
      item_i(NZIN+1) = 3*i-2
      item_i(NZIN+2) = 3*i-1
      item_i(NZIN+3) = 3*i
      NZIN = NZIN + 3
      A_i(3*NZIN-8:3*NZIN) = hecMAT%D(9*i-8:9*i)
      call hecmw_mat_block_transpose_33(A_i(3*NZIN-8:3*NZIN))
      ! upper
      do k=hecMAT%indexU(i-1)+1,hecMAT%indexU(i)
        j = hecMAT%itemU(k)
        !if( j > N ) then
        !  item_o(NZOUT+1) = 3*j-2
        !  item_o(NZOUT+2) = 3*j-1
        !  item_o(NZOUT+3) = 3*j
        !  NZOUT = NZOUT + 3
        !  A_o(3*NZOUT-8:3*NZOUT) = hecMAT%AU(9*k-8:9*k)
        !  call hecmw_mat_block_transpose_33(A_o(3*NZOUT-8:3*NZOUT))
        !else
          item_i(NZIN+1) = 3*j-2
          item_i(NZIN+2) = 3*j-1
          item_i(NZIN+3) = 3*j
          NZIN = NZIN + 3
          A_i(3*NZIN-8:3*NZIN) = hecMAT%AU(9*k-8:9*k)
          call hecmw_mat_block_transpose_33(A_i(3*NZIN-8:3*NZIN))
        !end if
      end do

      index_i(i) = NZIN
      !index_o(i) = NZOUT
    end do

#endif
  end subroutine hecmw_matvec_setup_33

  !C
  !C***
  !C*** hecmw_matvec_33_teardown
  !C***
  !C
  subroutine hecmw_matvec_33_teardown
#ifdef USE_NLC_SBLAS
    use sblas
#endif
    implicit none
#ifdef USE_NLC_SBLAS
    integer :: ierr
#endif

#ifdef HECMW_ARCH_FX64
    if( allocated(index_i) ) deallocate(index_i)
    if( allocated(item_i) ) deallocate(item_i)
    if( allocated(A_i) ) deallocate(A_i)
#endif
#ifdef USE_NLC_SBLAS
    if( allocated(aval) ) then
      call sblas_destroy_matrix_handle(hnd, ierr)
      if(ierr .ne. SBLAS_OK)then
        write(0,*) 'sblas_destroy_matrix_handle failed', ierr
        call hecmw_abort(hecmw_comm_get_comm())
      endif
    endif
    if( allocated(iacol) ) deallocate(iacol)
    if( allocated(iarow) ) deallocate(iarow)
    if( allocated(aval) ) deallocate(aval)
#endif
    matvec_impl = HECMW_MATVEC_IMPL_BSR
  end subroutine hecmw_matvec_33_teardown

  !C
  !C***
  !C*** hecmw_matvec_33
  !C***
  !C
  subroutine hecmw_matvec_33 (hecMESH, hecMAT, X, Y, time_Ax, COMMtime)
    use hecmw_util
    use hecmw_jad_type
    use m_hecmw_comm_f

    implicit none
    type (hecmwST_local_mesh), intent(in) :: hecMESH
    type (hecmwST_matrix), intent(in), target :: hecMAT
    real(kind=kreal), intent(inout) :: X(:)
    real(kind=kreal), intent(out) :: Y(:)
    real(kind=kreal), intent(inout) :: time_Ax
    real(kind=kreal), intent(inout), optional :: COMMtime

    real(kind=kreal) :: START_TIME, END_TIME, Tcomm

    if (hecmw_JAD_IS_INITIALIZED().ne.0) then
      Tcomm = 0.d0
      START_TIME = hecmw_Wtime()
      call hecmw_JAD_MATVEC(hecMESH, hecMAT, X, Y, Tcomm)
      END_TIME = hecmw_Wtime()
      time_Ax = time_Ax + END_TIME - START_TIME - Tcomm
      if (present(COMMtime)) COMMtime = COMMtime + Tcomm
    else
      select case (matvec_impl)
        case (HECMW_MATVEC_IMPL_BSR)
          call hecmw_matvec_33_generic(hecMESH, hecMAT, X, Y, time_Ax, COMMtime)
#ifdef HECMW_ARCH_FX64
        case (HECMW_MATVEC_IMPL_CSR)
          call hecmw_matvec_33_csr(hecMESH, hecMAT, X, Y, time_Ax, COMMtime)
#endif
#ifdef USE_NLC_SBLAS
        case (HECMW_MATVEC_IMPL_SBLAS)
          call hecmw_matvec_33_sblas(hecMESH, hecMAT, X, Y, time_Ax, COMMtime)
#endif
        case default
          if (.not. matvec_impl_missing_reported) then
            matvec_impl_missing_reported = .true.
            if (hecmw_comm_get_rank() == 0) write(*,'(a)') &
              '#### MATRIXFORMAT: this build has no matvec for the selected format '// &
              '-- running the BSR implementation'
          endif
          call hecmw_matvec_33_generic(hecMESH, hecMAT, X, Y, time_Ax, COMMtime)
      end select
    endif
  end subroutine hecmw_matvec_33

  !C
  !C***
  !C*** hecmw_matvec_33_generic ( private subroutine )
  !C***
  !C
  subroutine hecmw_matvec_33_generic (hecMESH, hecMAT, X, Y, time_Ax, COMMtime)
    use hecmw_util
    use m_hecmw_comm_f
    !$ use omp_lib

    implicit none
    type (hecmwST_local_mesh), intent(in) :: hecMESH
    type (hecmwST_matrix), intent(in), target :: hecMAT
    real(kind=kreal), intent(inout) :: X(:)
    real(kind=kreal), intent(out) :: Y(:)
    real(kind=kreal), intent(inout) :: time_Ax
    real(kind=kreal), intent(inout), optional :: COMMtime

    real(kind=kreal) :: START_TIME, END_TIME
    integer(kind=kint) :: i, j, jS, jE, in
    real(kind=kreal) :: YV1, YV2, YV3, X1, X2, X3

    integer(kind=kint) :: N, NP
    integer(kind=kint), pointer :: indexL(:), itemL(:), indexU(:), itemU(:), indexA(:), itemA(:)
    real(kind=kreal), pointer :: AL(:), AU(:), D(:), A(:)

    ! added for tuning >>>
    integer(kind=kint) :: threadNum, blockNum, numOfBlock
    integer(kind=kint) :: blockIndex
    ! <<< added for tuning

    N = hecMAT%N
    NP = hecMAT%NP
    indexL => hecMAT%indexL
    indexU => hecMAT%indexU
    indexA => hecMAT%indexA
    itemL => hecMAT%itemL
    itemU => hecMAT%itemU
    itemA => hecMAT%itemA
    AL => hecMAT%AL
    AU => hecMAT%AU
    D => hecMAT%D
    A => hecMAT%A

    ! added for tuning >>>
#ifdef _OPENACC
    if (.not. associated(indexA)) then
#endif
    if (.not. isFirst) then
      numOfBlock = numOfThread * numOfBlockPerThread
      if (endPos(numOfBlock-1) .ne. N-1) then
        deallocate(startPos, endPos)
        isFirst = .true.
      endif
    endif
    if (isFirst) then
      call setup_tuning_parameters(N, NP, indexL, indexU)
      isFirst = .false.
    endif
#ifdef _OPENACC
    endif
#endif
    ! <<< added for tuning

    START_TIME= HECMW_WTIME()
    call hecmw_update_R (hecMESH, X, NP, 3)
    END_TIME= HECMW_WTIME()
    if (present(COMMtime)) COMMtime = COMMtime + END_TIME - START_TIME

    START_TIME = hecmw_Wtime()

#ifdef _OPENACC
    ! the merged arrays exist only while an iterative solver runs (hecmw_mat_integrate builds them,
    ! hecmw_solve_iterative frees them); products requested elsewhere are computed on the host
    if (associated(indexA)) then
    !$acc kernels
    !$acc loop independent
    do i = 1, N
      X1= X(3*i-2)
      X2= X(3*i-1)
      X3= X(3*i  )
      YV1= 0
      YV2= 0
      YV3= 0
      jS= indexA(i-1) + 1
      jE= indexA(i)
      do j = jS, jE
        in = itemA(j)
        X1= X(3*in-2)
        X2= X(3*in-1)
        X3= X(3*in  )
        YV1= YV1 + A(9*j-8)*X1 + A(9*j-7)*X2 + A(9*j-6)*X3
        YV2= YV2 + A(9*j-5)*X1 + A(9*j-4)*X2 + A(9*j-3)*X3
        YV3= YV3 + A(9*j-2)*X1 + A(9*j-1)*X2 + A(9*j  )*X3
      enddo
      Y(3*i-2)= YV1
      Y(3*i-1)= YV2
      Y(3*i  )= YV3
    enddo
    !$acc end kernels
    else
#endif
    !call fapp_start("loopInMatvec33", 1, 0)
    !call start_collection("loopInMatvec33")

    !OCL CACHE_SECTOR_SIZE(sectorCacheSize0,sectorCacheSize1)
    !OCL CACHE_SUBSECTOR_ASSIGN(X)

    !$OMP PARALLEL DEFAULT(NONE) &
      !$OMP&PRIVATE(i,X1,X2,X3,YV1,YV2,YV3,jS,jE,j,in,threadNum,blockNum,blockIndex) &
      !$OMP&SHARED(D,AL,AU,indexL,itemL,indexU,itemU,X,Y,startPos,endPos,numOfThread,N)
    threadNum = 0
    !$ threadNum = omp_get_thread_num()
    do blockNum = 0 , numOfBlockPerThread - 1
      blockIndex = blockNum * numOfThread  + threadNum
      do i = startPos(blockIndex), endPos(blockIndex)
        X1= X(3*i-2)
        X2= X(3*i-1)
        X3= X(3*i  )
        YV1= D(9*i-8)*X1 + D(9*i-7)*X2 + D(9*i-6)*X3
        YV2= D(9*i-5)*X1 + D(9*i-4)*X2 + D(9*i-3)*X3
        YV3= D(9*i-2)*X1 + D(9*i-1)*X2 + D(9*i  )*X3

        jS= indexL(i-1) + 1
        jE= indexL(i  )
        do j= jS, jE
          in  = itemL(j)
          X1= X(3*in-2)
          X2= X(3*in-1)
          X3= X(3*in  )
          YV1= YV1 + AL(9*j-8)*X1 + AL(9*j-7)*X2 + AL(9*j-6)*X3
          YV2= YV2 + AL(9*j-5)*X1 + AL(9*j-4)*X2 + AL(9*j-3)*X3
          YV3= YV3 + AL(9*j-2)*X1 + AL(9*j-1)*X2 + AL(9*j  )*X3
        enddo
        jS= indexU(i-1) + 1
        jE= indexU(i  )
        do j= jS, jE
          in  = itemU(j)
          X1= X(3*in-2)
          X2= X(3*in-1)
          X3= X(3*in  )
          YV1= YV1 + AU(9*j-8)*X1 + AU(9*j-7)*X2 + AU(9*j-6)*X3
          YV2= YV2 + AU(9*j-5)*X1 + AU(9*j-4)*X2 + AU(9*j-3)*X3
          YV3= YV3 + AU(9*j-2)*X1 + AU(9*j-1)*X2 + AU(9*j  )*X3
        enddo
        Y(3*i-2)= YV1
        Y(3*i-1)= YV2
        Y(3*i  )= YV3
      enddo
    enddo
    !$OMP END PARALLEL

    !OCL END_CACHE_SUBSECTOR
    !OCL END_CACHE_SECTOR_SIZE

    !call stop_collection("loopInMatvec33")
    !call fapp_stop("loopInMatvec33", 1, 0)
#ifdef _OPENACC
    endif
#endif

    END_TIME = hecmw_Wtime()
    time_Ax = time_Ax + END_TIME - START_TIME

  end subroutine hecmw_matvec_33_generic

  !C
  !C***
  !C*** hecmw_matvec_33_csr ( private subroutine )
  !C***
  !C
  subroutine hecmw_matvec_33_csr (hecMESH, hecMAT, X, Y, time_Ax, COMMtime)
    use hecmw_util
    use m_hecmw_comm_f

    implicit none
    type (hecmwST_local_mesh), intent(in) :: hecMESH
    type (hecmwST_matrix), intent(in), target :: hecMAT
    real(kind=kreal), intent(inout) :: X(:)
    real(kind=kreal), intent(out) :: Y(:)
    real(kind=kreal), intent(inout) :: time_Ax
    real(kind=kreal), intent(inout), optional :: COMMtime
#ifdef HECMW_ARCH_FX64

    real(kind=kreal) :: START_TIME, END_TIME
    integer(kind=kint) :: N, NP
    integer(kind=kint) :: numOfBlock

    N = hecMAT%N
    NP = hecMAT%NP

    ! added for tuning >>>
    if (.not. isFirst) then
      numOfBlock = numOfThread * numOfBlockPerThread
      if (endPos(numOfBlock-1) .ne. N-1) then
        deallocate(startPos, endPos)
        isFirst = .true.
      endif
    endif
    if (isFirst) then
      call setup_tuning_parameters(N, NP, hecMAT%indexL, hecMAT%indexU)
      isFirst = .false.
    endif
    numOfBlock = numOfThread * numOfBlockPerThread
    ! <<< added for tuning

    START_TIME= HECMW_WTIME()
    call hecmw_update_R (hecMESH, X, NP, 3)
    END_TIME= HECMW_WTIME()
    if (present(COMMtime)) COMMtime = COMMtime + END_TIME - START_TIME

    START_TIME = hecmw_Wtime()

    !OCL CACHE_SECTOR_SIZE(sectorCacheSize0,sectorCacheSize1)
    call hecmw_matvec_33_core(N,NP,NZIN,X,Y,A_i,item_i,index_i, &
      numOfBlock,numOfThread,startPos,endPos)

    !OCL END_CACHE_SECTOR_SIZE

    END_TIME = hecmw_Wtime()
    time_Ax = time_Ax + END_TIME - START_TIME

#endif
  end subroutine hecmw_matvec_33_csr

  !C
  !C***
  !C*** hecmw_matvec_33_sblas ( private subroutine )
  !C***
  !C
  subroutine hecmw_matvec_33_sblas (hecMESH, hecMAT, X, Y, time_Ax, COMMtime)
    use hecmw_util
    use m_hecmw_comm_f
#ifdef USE_NLC_SBLAS
    use sblas
#endif

    implicit none
    type (hecmwST_local_mesh), intent(in) :: hecMESH
    type (hecmwST_matrix), intent(in), target :: hecMAT
    real(kind=kreal), intent(inout) :: X(:)
    real(kind=kreal), intent(out) :: Y(:)
    real(kind=kreal), intent(inout) :: time_Ax
    real(kind=kreal), intent(inout), optional :: COMMtime
#ifdef USE_NLC_SBLAS

    real(kind=kreal) :: START_TIME, END_TIME
    integer :: ierr
    real(kind=kreal):: alpha = 1.0d0
    real(kind=kreal):: beta = 0.0d0

    START_TIME= HECMW_WTIME()
    call hecmw_update_R (hecMESH, X, hecMAT%NP, 3)
    END_TIME= HECMW_WTIME()
    if (present(COMMtime)) COMMtime = COMMtime + END_TIME - START_TIME

    START_TIME = hecmw_Wtime()
    call sblas_execute_mv_rd(SBLAS_NON_TRANSPOSE, hnd, alpha, x, beta, y, ierr)
    END_TIME = hecmw_Wtime()
    time_Ax = time_Ax + END_TIME - START_TIME

#endif
  end subroutine hecmw_matvec_33_sblas

  subroutine hecmw_matvec_33_core(N,NP,NNZ,X,Y,aval,item,idx,numOfBlock,numOfThread,startPos,endPos)
    !$ use omp_lib
    integer(kind=kint), intent(in)  :: N
    integer(kind=kint), intent(in)  :: NP
    integer(kind=kint), intent(in)  :: NNZ
    real(kind=kreal), intent(in)    :: X(3*NP)
    real(kind=kreal), intent(inout) :: Y(3*N)
    real(kind=kreal), intent(in)    :: aval(3*NNZ)
    integer(kind=kint), intent(in)  :: item(NNZ)
    integer(kind=kint), intent(in)  :: idx(0:N)
    integer(kind=kint), intent(in)  :: numOfBlock
    integer(kind=kint), intent(in)  :: numOfThread
    integer(kind=kint), intent(in)  :: startPos(0:numOfBlock)
    integer(kind=kint), intent(in)  :: endPos(0:numOfBlock)
#ifdef HECMW_ARCH_FX64

    integer(kind=kint) :: i, j, jS, jE, in
    real(kind=kreal) :: YV1, YV2, YV3, X1
    integer(kind=kint) :: threadNum, blockNum, blockIndex

    !call fapp_start("loopInMatvec33", 1, 0)
    !call start_collection("loopInMatvec33")

    !OCL CACHE_SUBSECTOR_ASSIGN(X)

    if( numOfThread > 1 ) then

    !$OMP PARALLEL DEFAULT(NONE) &
      !$OMP&PRIVATE(i,X1,YV1,YV2,YV3,j,threadNum,blockNum,blockIndex) &
      !$OMP&SHARED(aval,item,idx,X,Y,startPos,endPos,numOfThread)
    threadNum = 0
    !$ threadNum = omp_get_thread_num()
    do blockNum = 0 , numOfBlockPerThread - 1
      blockIndex = blockNum * numOfThread  + threadNum
      do i = startPos(blockIndex), endPos(blockIndex)
        YV1= 0.d0
        YV2= 0.d0
        YV3= 0.d0

        do j= idx(i-1)+1, idx(i)
          X1= X(item(j))
          YV1= YV1 + aval(3*j-2)*X1
          YV2= YV2 + aval(3*j-1)*X1
          YV3= YV3 + aval(3*j  )*X1
        enddo

        Y(3*i-2) = YV1
        Y(3*i-1) = YV2
        Y(3*i  ) = YV3
      enddo
    enddo
    !$OMP END PARALLEL

    else

      do i = 1, N
        YV1= 0.d0
        YV2= 0.d0
        YV3= 0.d0

        do j= idx(i-1)+1, idx(i)
          X1= X(item(j))
          YV1= YV1 + aval(3*j-2)*X1
          YV2= YV2 + aval(3*j-1)*X1
          YV3= YV3 + aval(3*j  )*X1
        enddo

        Y(3*i-2)= YV1
        Y(3*i-1)= YV2
        Y(3*i  )= YV3
      enddo

    end if


    !OCL END_CACHE_SUBSECTOR

    !call stop_collection("loopInMatvec33")
    !call fapp_stop("loopInMatvec33", 1, 0)

#endif
  end subroutine

  subroutine setup_tuning_parameters(N, NP, indexL, indexU)
    use hecmw_tuning_fx
    !$ use omp_lib
    implicit none
    integer(kind=kint), intent(in) :: N, NP
    integer(kind=kint), pointer, intent(in) :: indexL(:), indexU(:)
    integer(kind=kint) :: i, blockNum, numOfBlock
    integer(kind=kint) :: numOfElement, elementCount
    real(kind=kreal) :: numOfElementPerBlock

    !$ numOfThread = omp_get_max_threads()
    numOfBlock = numOfThread * numOfBlockPerThread
    allocate (startPos(0 : numOfBlock - 1), endPos(0 : numOfBlock - 1))
    numOfElement = N + indexL(N) + indexU(N)
    numOfElementPerBlock = dble(numOfElement) / numOfBlock
    blockNum = 0
    elementCount = 0
    startPos(blockNum) = 1
    do i= 1, N
      elementCount = elementCount + 1
      elementCount = elementCount + (indexL(i) - indexL(i-1))
      elementCount = elementCount + (indexU(i) - indexU(i-1))
      if (elementCount > (blockNum + 1) * numOfElementPerBlock) then
        endPos(blockNum) = i
        ! write(9000+hecmw_comm_get_rank(),*) mod(blockNum, numOfThread), &
          !      startPos(blockNum), endPos(blockNum)
        blockNum = blockNum + 1
        startPos(blockNum) = i + 1
        if (blockNum == (numOfBlock - 1)) exit
      endif
    enddo
    endPos(blockNum) = N
    ! write(9000+hecmw_comm_get_rank(),*) mod(blockNum, numOfThread), &
      !      startPos(blockNum), endPos(blockNum)
    ! for irregular data
    do i= blockNum+1, numOfBlock-1
      startPos(i) = N
      endPos(i) = N-1
      ! write(9000+hecmw_comm_get_rank(),*) mod(i, numOfThread), &
        !      startPos(i), endPos(i)
    end do

    call hecmw_tuning_fx_calc_sector_cache(NP, 3, &
      sectorCacheSize0, sectorCacheSize1)
  end subroutine setup_tuning_parameters

  !C
  !C***
  !C*** hecmw_matresid_33
  !C***
  !C
  subroutine hecmw_matresid_33 (hecMESH, hecMAT, X, B, R, time_Ax, COMMtime)
    use hecmw_util
    implicit none
    type (hecmwST_local_mesh), intent(in) :: hecMESH
    type (hecmwST_matrix), intent(in)     :: hecMAT
    real(kind=kreal), intent(in) :: B(:)
    real(kind=kreal), intent(inout) :: X(:)
    real(kind=kreal), intent(out) :: R(:)
    real(kind=kreal), intent(inout) :: time_Ax
    real(kind=kreal), intent(inout), optional :: COMMtime

    integer(kind=kint) :: i
    real(kind=kreal) :: Tcomm

    Tcomm = 0.d0
    call hecmw_matvec_33 (hecMESH, hecMAT, X, R, time_Ax, Tcomm)
    if (present(COMMtime)) COMMtime = COMMtime + Tcomm
#ifdef _OPENACC
    !$acc kernels
    !$acc loop independent
#else
    !$omp parallel default(none),private(i),shared(hecMAT,R,B)
    !$omp do
#endif
    do i = 1, hecMAT%N * 3
      R(i) = B(i) - R(i)
    enddo
#ifdef _OPENACC
    !$acc end kernels
#else
    !$omp end do
    !$omp end parallel
#endif
  end subroutine hecmw_matresid_33

  !C
  !C***
  !C*** hecmw_rel_resid_L2_33
  !C***
  !C
  function hecmw_rel_resid_L2_33 (hecMESH, hecMAT, time_Ax, COMMtime)
    use hecmw_util
    use hecmw_solver_misc
    implicit none
    real(kind=kreal) :: hecmw_rel_resid_L2_33
    type ( hecmwST_local_mesh ), intent(in) :: hecMESH
    type ( hecmwST_matrix     ), intent(in) :: hecMAT
    real(kind=kreal), intent(inout) :: time_Ax
    real(kind=kreal), intent(inout), optional :: COMMtime

    real(kind=kreal), allocatable :: r(:)
    real(kind=kreal) :: bnorm2, rnorm2
    real(kind=kreal) :: Tcomm

    allocate(r(hecMAT%NDOF*hecMAT%NP))

    Tcomm = 0.d0
    call hecmw_InnerProduct_R(hecMESH, hecMAT%NDOF, &
      hecMAT%B, hecMAT%B, bnorm2, Tcomm)
    if (bnorm2 == 0.d0) then
      bnorm2 = 1.d0
    endif
    call hecmw_matresid_33(hecMESH, hecMAT, hecMAT%X, hecMAT%B, r, time_Ax, Tcomm)
    call hecmw_InnerProduct_R(hecMESH, hecMAT%NDOF, r, r, rnorm2, Tcomm)
    hecmw_rel_resid_L2_33 = sqrt(rnorm2 / bnorm2)

    if (present(COMMtime)) COMMtime = COMMtime + Tcomm

    deallocate(r)
  end function hecmw_rel_resid_L2_33

  !C
  !C***
  !C*** hecmw_Tvec_33
  !C***
  !C
  subroutine hecmw_Tvec_33 (hecMESH, X, Y, COMMtime)
    use hecmw_util
    use m_hecmw_comm_f
    implicit none
    type (hecmwST_local_mesh), intent(in) :: hecMESH
    real(kind=kreal), intent(inout) :: X(:)
    real(kind=kreal), intent(out) :: Y(:)
    real(kind=kreal), intent(inout) :: COMMtime

    real(kind=kreal) :: START_TIME, END_TIME
    integer(kind=kint) :: i, j, jj, k, kk

    START_TIME= HECMW_WTIME()
    call hecmw_update_R (hecMESH, X, hecMESH%n_node, 3)
    END_TIME= HECMW_WTIME()
    COMMtime = COMMtime + END_TIME - START_TIME

#ifdef _OPENACC
    !$acc kernels
    !$acc loop independent private(i)
#else
    !$omp parallel default(none),private(i,k,kk,j,jj),shared(hecMESH,X,Y)
    !$omp do
#endif
    do i= 1, hecMESH%nn_internal * hecMESH%n_dof
      Y(i)= X(i)
    enddo
#ifndef _OPENACC
    !$omp end do
#endif

#ifdef _OPENACC
    !$acc loop independent private(i,k,kk,j,jj)
#else
    !$omp do
#endif
    OUTER: do i= 1, hecMESH%mpc%n_mpc
      do j= hecMESH%mpc%mpc_index(i-1) + 1, hecMESH%mpc%mpc_index(i)
        if (hecMESH%mpc%mpc_dof(j) > 3) cycle OUTER
      enddo
      k = hecMESH%mpc%mpc_index(i-1) + 1
      kk = 3 * (hecMESH%mpc%mpc_item(k) - 1) + hecMESH%mpc%mpc_dof(k)
      Y(kk) = 0.d0
      do j= hecMESH%mpc%mpc_index(i-1) + 2, hecMESH%mpc%mpc_index(i)
        jj = 3 * (hecMESH%mpc%mpc_item(j) - 1) + hecMESH%mpc%mpc_dof(j)
        Y(kk) = Y(kk) - hecMESH%mpc%mpc_val(j) * X(jj)
      enddo
    enddo OUTER
#ifdef _OPENACC
    !$acc end kernels
#else
    !$omp end do
    !$omp end parallel
#endif

  end subroutine hecmw_Tvec_33

  !C
  !C***
  !C*** hecmw_Ttvec_33
  !C***
  !C
  subroutine hecmw_Ttvec_33 (hecMESH, X, Y, COMMtime)
    use hecmw_util
    use m_hecmw_comm_f
    implicit none
    type (hecmwST_local_mesh), intent(in) :: hecMESH
    real(kind=kreal), intent(inout) :: X(:)
    real(kind=kreal), intent(inout) :: Y(:)
    real(kind=kreal), intent(inout) :: COMMtime

    real(kind=kreal) :: START_TIME, END_TIME
    integer(kind=kint) :: i, j, jj, k, kk

    START_TIME= HECMW_WTIME()
    call hecmw_update_R (hecMESH, X, hecMESH%n_node, 3)
    END_TIME= HECMW_WTIME()
    COMMtime = COMMtime + END_TIME - START_TIME

#ifdef _OPENACC
    !$acc kernels
    !$acc loop independent private(i)
#else
    !$omp parallel default(none),private(i,k,kk,j,jj),shared(hecMESH,X,Y)
    !$omp do
#endif
    do i= 1, hecMESH%nn_internal * hecMESH%n_dof
      Y(i)= X(i)
    enddo
#ifndef _OPENACC
    !$omp end do
#endif

#ifdef _OPENACC
    !$acc loop independent private(i,k,kk,j,jj)
#else
    !$omp do
#endif
    OUTER: do i= 1, hecMESH%mpc%n_mpc
      do j= hecMESH%mpc%mpc_index(i-1) + 1, hecMESH%mpc%mpc_index(i)
        if (hecMESH%mpc%mpc_dof(j) > 3) cycle OUTER
      enddo
      k = hecMESH%mpc%mpc_index(i-1) + 1
      kk = 3 * (hecMESH%mpc%mpc_item(k) - 1) + hecMESH%mpc%mpc_dof(k)
      Y(kk) = 0.d0
      do j= hecMESH%mpc%mpc_index(i-1) + 2, hecMESH%mpc%mpc_index(i)
        jj = 3 * (hecMESH%mpc%mpc_item(j) - 1) + hecMESH%mpc%mpc_dof(j)
#ifdef _OPENACC
        !$acc atomic update
#else
        !$omp atomic
#endif
        Y(jj) = Y(jj) - hecMESH%mpc%mpc_val(j) * X(kk)
        !$acc end atomic
      enddo
    enddo OUTER
#ifdef _OPENACC
    !$acc end kernels
#else
    !$omp end do
    !$omp end parallel
#endif

  end subroutine hecmw_Ttvec_33

end module hecmw_solver_las_33
