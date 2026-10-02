!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------

!C
!C***
!C*** module hecmw_precond_SSOR_33
!C***
!C
module hecmw_precond_SSOR_33
  use hecmw_util
  use hecmw_matrix_misc
  use m_hecmw_matrix_ordering_CM
  use m_hecmw_matrix_ordering_MC
  use hecmw_matrix_reorder
#ifndef _OPENACC
  !$ use omp_lib
#endif

  private

  public:: hecmw_precond_SSOR_33_setup
  public:: hecmw_precond_SSOR_33_apply
  public:: hecmw_precond_SSOR_33_clear

  integer(kind=kint) :: N
#ifdef HECMW_ARCH_FX64
  integer(kind=kint) :: NP
#endif
  real(kind=kreal), pointer :: D(:) => null()
  real(kind=kreal), pointer :: AL(:) => null()
  real(kind=kreal), pointer :: AU(:) => null()
  integer(kind=kint), pointer :: indexL(:) => null()
  integer(kind=kint), pointer :: indexU(:) => null()
  integer(kind=kint), pointer :: itemL(:) => null()
  integer(kind=kint), pointer :: itemU(:) => null()
  real(kind=kreal), pointer :: ALU(:) => null()

  integer(kind=kint) :: NColor
  integer(kind=kint), pointer :: COLORindex(:) => null()
  integer(kind=kint), pointer :: perm(:) => null()
  integer(kind=kint), pointer :: iperm(:) => null()

#ifdef HECMW_ARCH_SXAT
  integer(kind=kint) :: jmaxU, jmaxL
  real(kind=kreal), pointer :: SW1(:) => null()
  real(kind=kreal), pointer :: SW2(:) => null()
  real(kind=kreal), pointer :: SW3(:) => null()

#endif
  ! taken from hecMAT at setup: _apply receives only ZP and cannot read it back
  integer(kind=kint) :: precond_impl = HECMW_PRECOND_IMPL_BSR

  ! a format may be selected on a build that carries no SSOR for it; saying so once
  ! per run keeps the fallback from looking like the requested format took effect
  logical, save :: precond_impl_missing_reported = .false.

  logical, save :: isFirst = .true.

  logical, save :: INITIALIZED = .false.

  ! relaxation parameter of
  !   M = 1/(2-OMEGA) (D/OMEGA + L) (D/OMEGA)^-1 (D/OMEGA + U)
  ! OMEGA = 1 is the classic (D+L) D^-1 (D+U).  _apply is handed only ZP, so setup
  ! leaves the value here for it.
  real(kind=kreal), save :: OMEGA = 1.d0

  ! for tuning
#ifdef HECMW_ARCH_SXAT
  integer(kind=kint), parameter :: numOfBlockPerThread = 1
#else
  integer(kind=kint), parameter :: numOfBlockPerThread = 100
#endif
  integer(kind=kint), save :: numOfThread = 1, numOfBlock
  integer(kind=kint), save, allocatable :: icToBlockIndex(:)
  integer(kind=kint), save, allocatable :: blockIndexToColorIndex(:)
  integer(kind=kint), save :: sectorCacheSize0, sectorCacheSize1

  integer(kind=kint), parameter :: SSOR_DEBUG = 0

contains

  subroutine hecmw_precond_SSOR_33_setup(hecMAT)
    implicit none
    type(hecmwST_matrix), intent(inout) :: hecMAT
    integer(kind=kint ) :: NPL, NPU
    integer(kind=kint ) :: NCOLOR_IN
    real   (kind=kreal) :: OMEGA_INV
    real   (kind=kreal) :: ALUtmp(3,3), PW(3)
    integer(kind=kint ) :: ii, i, j, k
    integer(kind=kint ) :: nthreads = 1
    integer(kind=kint ), allocatable :: perm_tmp(:)
    real   (kind=kreal) :: t0

    if (SSOR_DEBUG >= 1) then
      t0 = hecmw_Wtime()
      write(*,*) 'DEBUG: SSOR setup start', hecmw_Wtime()-t0
    endif

    if (INITIALIZED) then
      if (hecMAT%Iarray(98) == 1) then ! need symbolic and numerical setup
        call hecmw_precond_SSOR_33_clear()
      else if (hecMAT%Iarray(97) == 1) then ! need numerical setup only
        call hecmw_precond_SSOR_33_clear() ! TEMPORARY
      else
        return
      endif
    endif

#ifndef _OPENACC
    !$ nthreads = omp_get_max_threads()
#endif

    N = hecMAT%N
    ! N = hecMAT%NP
    NCOLOR_IN = hecmw_mat_get_ncolor_in(hecMAT)
    OMEGA = hecmw_mat_get_omega(hecMAT)
    OMEGA_INV = 1.d0 / OMEGA
    precond_impl = hecmw_mat_get_precond_impl(hecMAT)

#ifdef _OPENACC
    allocate(COLORindex(0:N), perm_tmp(N), perm(N), iperm(N))
    call hecmw_matrix_ordering_RCM(N, hecMAT%indexL, hecMAT%itemL, &
      hecMAT%indexU, hecMAT%itemU, perm_tmp, iperm)
    if (SSOR_DEBUG >= 1) write(*,*) 'DEBUG: RCM ordering done', hecmw_Wtime()-t0
    call hecmw_matrix_ordering_MC(N, hecMAT%indexL, hecMAT%itemL, &
      hecMAT%indexU, hecMAT%itemU, perm_tmp, &
      NCOLOR_IN, NColor, COLORindex, perm, iperm)
    if (SSOR_DEBUG >= 1) write(*,*) 'DEBUG: MC ordering done', hecmw_Wtime()-t0
    deallocate(perm_tmp)

#else
#ifdef HECMW_ARCH_SXAT
    ! the loop-exchanged apply takes the rows of a color to be independent
    if (nthreads == 1 .and. precond_impl /= HECMW_PRECOND_IMPL_SBLAS) then
#else
    if (nthreads == 1) then
#endif
      NColor = 1
      allocate(COLORindex(0:1), perm(N), iperm(N))
      COLORindex(0) = 0
      COLORindex(1) = N
      do i=1,N
        perm(i) = i
        iperm(i) = i
      end do
    else
      allocate(COLORindex(0:N), perm_tmp(N), perm(N), iperm(N))
      call hecmw_matrix_ordering_RCM(N, hecMAT%indexL, hecMAT%itemL, &
        hecMAT%indexU, hecMAT%itemU, perm_tmp, iperm)
      if (SSOR_DEBUG >= 1) write(*,*) 'DEBUG: RCM ordering done', hecmw_Wtime()-t0
      call hecmw_matrix_ordering_MC(N, hecMAT%indexL, hecMAT%itemL, &
        hecMAT%indexU, hecMAT%itemU, perm_tmp, &
        NCOLOR_IN, NColor, COLORindex, perm, iperm)
      if (SSOR_DEBUG >= 1) write(*,*) 'DEBUG: MC ordering done', hecmw_Wtime()-t0
      deallocate(perm_tmp)

    endif
#endif

    NPL = 0
    do i=1,N
      do j=hecMAT%indexU(i-1)+1,hecMAT%indexU(i)
        if( hecMAT%itemU(j) > N ) exit
        NPL = NPL + 1
      enddo
    enddo
    NPL = max(hecMAT%indexL(N),NPL)
    NPU = hecMAT%indexU(N)
    allocate(indexL(0:N), indexU(0:N), itemL(NPL), itemU(NPU))
    call hecmw_matrix_reorder_profile(N, perm, iperm, &
      hecMAT%indexL, hecMAT%indexU, hecMAT%itemL, hecMAT%itemU, &
      indexL, indexU, itemL, itemU)
    if (SSOR_DEBUG >= 1) write(*,*) 'DEBUG: reordering profile done', hecmw_Wtime()-t0


    allocate(D(9*N), AL(9*NPL), AU(9*NPU))
    call hecmw_matrix_reorder_values(N, 3, iperm, &
      hecMAT%indexL, hecMAT%indexU, hecMAT%itemL, hecMAT%itemU, &
      hecMAT%AL, hecMAT%AU, hecMAT%D, &
      indexL, indexU, itemL, itemU, AL, AU, D)
    if (SSOR_DEBUG >= 1) write(*,*) 'DEBUG: reordering values done', hecmw_Wtime()-t0

    call hecmw_matrix_reorder_renum_item(N, perm, indexL, itemL)
    call hecmw_matrix_reorder_renum_item(N, perm, indexU, itemU)

    allocate(ALU(9*N))
    ALU  = 0.d0

    do ii= 1, 9*N
      ALU(ii) = D(ii)
    enddo

#ifdef _OPENACC
    !$acc kernels
    !$acc loop independent private(ALUtmp,PW)
#else
    !$omp parallel default(none),private(ii,ALUtmp,k,i,j,PW),shared(N,ALU,OMEGA_INV)
    !$omp do
#endif
    do ii= 1, N
      ALUtmp(1,1)= ALU(9*ii-8) * OMEGA_INV
      ALUtmp(1,2)= ALU(9*ii-7) * OMEGA_INV
      ALUtmp(1,3)= ALU(9*ii-6) * OMEGA_INV
      ALUtmp(2,1)= ALU(9*ii-5) * OMEGA_INV
      ALUtmp(2,2)= ALU(9*ii-4) * OMEGA_INV
      ALUtmp(2,3)= ALU(9*ii-3) * OMEGA_INV
      ALUtmp(3,1)= ALU(9*ii-2) * OMEGA_INV
      ALUtmp(3,2)= ALU(9*ii-1) * OMEGA_INV
      ALUtmp(3,3)= ALU(9*ii  ) * OMEGA_INV
      do k= 1, 3
        ALUtmp(k,k)= 1.d0/ALUtmp(k,k)
        do i= k+1, 3
          ALUtmp(i,k)= ALUtmp(i,k) * ALUtmp(k,k)
          do j= k+1, 3
            PW(j)= ALUtmp(i,j) - ALUtmp(i,k)*ALUtmp(k,j)
          enddo
          do j= k+1, 3
            ALUtmp(i,j)= PW(j)
          enddo
        enddo
      enddo
      ALU(9*ii-8)= ALUtmp(1,1)
      ALU(9*ii-7)= ALUtmp(1,2)
      ALU(9*ii-6)= ALUtmp(1,3)
      ALU(9*ii-5)= ALUtmp(2,1)
      ALU(9*ii-4)= ALUtmp(2,2)
      ALU(9*ii-3)= ALUtmp(2,3)
      ALU(9*ii-2)= ALUtmp(3,1)
      ALU(9*ii-1)= ALUtmp(3,2)
      ALU(9*ii  )= ALUtmp(3,3)
    enddo
#ifdef _OPENACC
    !$acc end kernels
#else
    !$omp end do
    !$omp end parallel
#endif

    isFirst = .true.

    INITIALIZED = .true.
    hecMAT%Iarray(98) = 0 ! symbolic setup done
    hecMAT%Iarray(97) = 0 ! numerical setup done

    if (SSOR_DEBUG >= 1) write(*,*) 'DEBUG: SSOR setup done', hecmw_Wtime()-t0

    if (precond_impl == HECMW_PRECOND_IMPL_CSR) call hecmw_precond_SSOR_33_setup_csr(hecMAT)
    if (precond_impl == HECMW_PRECOND_IMPL_SBLAS) call hecmw_precond_SSOR_33_setup_aurora

  end subroutine hecmw_precond_SSOR_33_setup

  subroutine hecmw_precond_SSOR_33_setup_aurora
    implicit none
#ifdef HECMW_ARCH_SXAT
    integer(kind=kint ) :: i
    integer(kind=kint) :: isL, ieL, isU, ieU

    jmaxU=0
    jmaxL=0
    do i=1, N
      isL= indexL(i-1)+1
      ieL= indexL(i)
      if(jmaxL .lt. ieL-isL) then
        jmaxL=ieL-isL+1
      endif
      isU= indexU(i-1) + 1
      ieU= indexU(i)
      if(jmaxU .lt. ieU-isU) then
        jmaxU=ieU-isU+1
      endif
    enddo
    allocate(SW1(N))
    allocate(SW2(N))
    allocate(SW3(N))
#endif
  end subroutine hecmw_precond_SSOR_33_setup_aurora

  subroutine hecmw_precond_SSOR_33_setup_csr(hecMAT)
    implicit none
    type(hecmwST_matrix), intent(in) :: hecMAT
#ifdef HECMW_ARCH_FX64
    integer(kind=kint ) :: NPL, NPU
    real   (kind=kreal) :: Atmp(9)
    integer(kind=kint ) :: ii
    integer(kind=kint ), pointer :: item_tmp(:)

    NP = hecMAT%NP

    !$omp parallel default(none),private(ii,Atmp),shared(N,ALU)
    !$omp do
    do ii= 1, N
      Atmp(1)= ALU(9*ii-8)
      Atmp(2)= ALU(9*ii-7)
      Atmp(3)= ALU(9*ii-6)
      Atmp(4)= ALU(9*ii-5)
      Atmp(5)= ALU(9*ii-4)
      Atmp(6)= ALU(9*ii-3)
      Atmp(7)= ALU(9*ii-2)
      Atmp(8)= ALU(9*ii-1)
      Atmp(9)= ALU(9*ii  )

      ALU(9*ii  )= Atmp(9)
      ALU(9*ii-1)= -Atmp(8)*Atmp(9)
      ALU(9*ii-2)= (Atmp(4)*Atmp(8)-Atmp(7))*Atmp(9)
      ALU(9*ii-3)= -Atmp(5)*Atmp(6)*ALU(9*ii)
      ALU(9*ii-4)= Atmp(5)*(1.d0-Atmp(6)*ALU(9*ii-1))
      ALU(9*ii-5)= -Atmp(5)*(Atmp(4)+Atmp(6)*ALU(9*ii-2))
      ALU(9*ii-6)= -Atmp(1)*(Atmp(3)*ALU(9*ii)+Atmp(2)*ALU(9*ii-3))
      ALU(9*ii-7)= -Atmp(1)*(Atmp(3)*ALU(9*ii-1)+Atmp(2)*ALU(9*ii-4))
      ALU(9*ii-8)= Atmp(1)*(1.d0-Atmp(3)*ALU(9*ii-2)-Atmp(2)*ALU(9*ii-5))
    enddo
    !$omp end do
    !$omp end parallel

    ! setup sized itemL and itemU for BSR; the expansion below takes three entries per block
    NPL = indexL(N)
    NPU = indexU(N)
    allocate(item_tmp(3*NPL))
    item_tmp(1:NPL) = itemL(1:NPL)
    deallocate(itemL)
    itemL => item_tmp
    allocate(item_tmp(3*NPU))
    item_tmp(1:NPU) = itemU(1:NPU)
    deallocate(itemU)
    itemU => item_tmp

    do ii=1,N
      indexL(ii) = 3*indexL(ii)
      indexU(ii) = 3*indexU(ii)
    end do
    do ii=NPL,1,-1
      itemL(3*ii  ) = 3*itemL(ii)
      itemL(3*ii-1) = 3*itemL(ii)-1
      itemL(3*ii-2) = 3*itemL(ii)-2
    end do
    do ii=NPU,1,-1
      itemU(3*ii  ) = 3*itemU(ii)
      itemU(3*ii-1) = 3*itemU(ii)-1
      itemU(3*ii-2) = 3*itemU(ii)-2
    end do

    !$omp parallel default(none),private(ii),shared(NPL,AL)
    !$omp do
    do ii=1,NPL
      call hecmw_mat_block_transpose_33(AL(9*ii-8:9*ii))
    end do
    !$omp end do
    !$omp end parallel
    !$omp parallel default(none),private(ii),shared(NPU,AU)
    !$omp do
    do ii=1,NPU
      call hecmw_mat_block_transpose_33(AU(9*ii-8:9*ii))
    end do
    !$omp end do
    !$omp end parallel

#endif
  end subroutine hecmw_precond_SSOR_33_setup_csr

  subroutine setup_tuning_parameters
    use hecmw_tuning_fx
    implicit none
    integer(kind=kint) :: blockIndex, elementCount, numOfElement, ii
    real(kind=kreal) :: numOfElementPerBlock
    integer(kind=kint) :: my_rank
    integer(kind=kint) :: ic, i
    if (SSOR_DEBUG >= 1) write(*,*) 'DEBUG: setting up tuning parameters for SSOR'
#ifndef _OPENACC
    !$ numOfThread = omp_get_max_threads()
#endif

    numOfBlock = numOfThread * numOfBlockPerThread
    if (allocated(icToBlockIndex)) deallocate(icToBlockIndex)
    if (allocated(blockIndexToColorIndex)) deallocate(blockIndexToColorIndex)
    allocate (icToBlockIndex(0:NColor), &
         blockIndexToColorIndex(0:numOfBlock + NColor))
    numOfElement = N + indexL(N) + indexU(N)
    numOfElementPerBlock = dble(numOfElement) / numOfBlock
    blockIndex = 0
    icToBlockIndex = -1
    icToBlockIndex(0) = 0
    blockIndexToColorIndex = -1
    blockIndexToColorIndex(0) = 0
    my_rank = hecmw_comm_get_rank()
    ! write(9000+my_rank,*) &
    !      '# numOfElementPerBlock =', numOfElementPerBlock
    ! write(9000+my_rank,*) &
    !      '# ic, blockIndex, colorIndex, elementCount'
    do ic = 1, NColor
      elementCount = 0
      ii = 1
      do i = COLORindex(ic-1)+1, COLORindex(ic)
        elementCount = elementCount + 1
        elementCount = elementCount + (indexL(i) - indexL(i-1))
        elementCount = elementCount + (indexU(i) - indexU(i-1))
        if (elementCount > ii * numOfElementPerBlock &
             .or. i == COLORindex(ic)) then
          ii = ii + 1
          blockIndex = blockIndex + 1
          blockIndexToColorIndex(blockIndex) = i
          ! write(9000+my_rank,*) ic, blockIndex, &
          !      blockIndexToColorIndex(blockIndex), elementCount
        endif
      enddo
      icToBlockIndex(ic) = blockIndex
    enddo
    numOfBlock = blockIndex

    call hecmw_tuning_fx_calc_sector_cache( N, 3, &
         sectorCacheSize0, sectorCacheSize1 )
  end subroutine setup_tuning_parameters

  subroutine hecmw_precond_SSOR_33_apply(ZP)
    use m_hecmw_comm_f
    implicit none
    real(kind=kreal), intent(inout) :: ZP(:)

    select case (precond_impl)
      case (HECMW_PRECOND_IMPL_BSR)
        call hecmw_precond_SSOR_33_apply_generic(ZP)
#ifdef HECMW_ARCH_FX64
      case (HECMW_PRECOND_IMPL_CSR)
        call hecmw_precond_SSOR_33_apply_csr(ZP)
#endif
#ifdef HECMW_ARCH_SXAT
      case (HECMW_PRECOND_IMPL_SBLAS)
        call hecmw_precond_SSOR_33_apply_aurora(ZP)
#endif
      case default
        if (.not. precond_impl_missing_reported) then
          precond_impl_missing_reported = .true.
          if (hecmw_comm_get_rank() == 0) write(*,'(a)') &
            '#### MATRIXFORMAT: this build has no SSOR preconditioner for the selected '// &
            'format -- running the BSR implementation'
        endif
        call hecmw_precond_SSOR_33_apply_generic(ZP)
    end select
  end subroutine hecmw_precond_SSOR_33_apply

  subroutine hecmw_precond_SSOR_33_apply_generic(ZP)
    implicit none
    real(kind=kreal), intent(inout) :: ZP(:)
    integer(kind=kint) :: ic, i, iold, j, isL, ieL, isU, ieU, k
    real(kind=kreal) :: SW1, SW2, SW3, X1, X2, X3

    real(kind=kreal) :: OMEGA_FAC

    ! added for tuning >>>
    integer(kind=kint) :: blockIndex

#ifndef _OPENACC
    if (isFirst) then
      call setup_tuning_parameters
      isFirst = .false.
    endif
#endif
    ! <<< added for tuning

    OMEGA_FAC = 2.d0 - OMEGA

#ifndef _OPENACC
    !call start_collection("loopInPrecond33")

    !OCL CACHE_SECTOR_SIZE(sectorCacheSize0,sectorCacheSize1)
    !OCL CACHE_SUBSECTOR_ASSIGN(ZP)

#ifdef HECMW_ARCH_SXAT
    !$omp parallel default(none) &
      !$omp& shared(NColor,indexL,itemL,indexU,itemU,AL,AU,D,ALU,perm,&
      !$omp&       ZP,icToBlockIndex,blockIndexToColorIndex,OMEGA_FAC) &
      !$omp& private(SW1,SW2,SW3,X1,X2,X3,ic,i,iold,isL,ieL,isU,ieU,j,k,blockIndex) &
      !$omp& firstprivate(N)
#else
    !$omp parallel default(none) &
      !$omp&shared(NColor,indexL,itemL,indexU,itemU,AL,AU,D,ALU,perm,&
      !$omp&       ZP,icToBlockIndex,blockIndexToColorIndex,OMEGA_FAC) &
      !$omp&private(SW1,SW2,SW3,X1,X2,X3,ic,i,iold,isL,ieL,isU,ieU,j,k,blockIndex)
#endif
#endif

    !C-- FORWARD
    do ic=1,NColor
#ifdef _OPENACC
      !$acc kernels
      !$acc loop independent
      do i = COLORindex(ic-1)+1, COLORindex(ic)
#else
      !$omp do schedule (static, 1)
      do blockIndex = icToBlockIndex(ic-1)+1, icToBlockIndex(ic)
        do i = blockIndexToColorIndex(blockIndex-1)+1, &
            blockIndexToColorIndex(blockIndex)
#endif
          ! do i = startPos(threadNum, ic), endPos(threadNum, ic)
          iold = perm(i)
          SW1= OMEGA_FAC * ZP(3*iold-2)
          SW2= OMEGA_FAC * ZP(3*iold-1)
          SW3= OMEGA_FAC * ZP(3*iold  )
          isL= indexL(i-1)+1
          ieL= indexL(i)
          do j= isL, ieL
            !k= perm(itemL(j))
            k= itemL(j)
            X1= ZP(3*k-2)
            X2= ZP(3*k-1)
            X3= ZP(3*k  )
            SW1= SW1 - AL(9*j-8)*X1 - AL(9*j-7)*X2 - AL(9*j-6)*X3
            SW2= SW2 - AL(9*j-5)*X1 - AL(9*j-4)*X2 - AL(9*j-3)*X3
            SW3= SW3 - AL(9*j-2)*X1 - AL(9*j-1)*X2 - AL(9*j  )*X3
          enddo ! j

          X1= SW1
          X2= SW2
          X3= SW3
          X2= X2 - ALU(9*i-5)*X1
          X3= X3 - ALU(9*i-2)*X1 - ALU(9*i-1)*X2
          X3= ALU(9*i  )*  X3
          X2= ALU(9*i-4)*( X2 - ALU(9*i-3)*X3 )
          X1= ALU(9*i-8)*( X1 - ALU(9*i-6)*X3 - ALU(9*i-7)*X2)
#ifdef HECMW_ARCH_SXAT
          iold = perm(i)
#endif
          ZP(3*iold-2)= X1
          ZP(3*iold-1)= X2
          ZP(3*iold  )= X3
#ifdef _OPENACC
      enddo
      !$acc end kernels
#else
        enddo ! i
      enddo ! blockIndex
      !$omp end do
#endif
    enddo ! ic

    !C-- BACKWARD
    do ic=NColor, 1, -1
#ifdef _OPENACC
      !$acc kernels
      !$acc loop independent
      do i = COLORindex(ic-1)+1, COLORindex(ic)
#else
      !$omp do schedule (static, 1)
      do blockIndex = icToBlockIndex(ic), icToBlockIndex(ic-1)+1, -1
        do i = blockIndexToColorIndex(blockIndex), &
            blockIndexToColorIndex(blockIndex-1)+1, -1
#endif
          ! do blockIndex = icToBlockIndex(ic-1)+1, icToBlockIndex(ic)
          !   do i = blockIndexToColorIndex(blockIndex-1)+1, &
            !        blockIndexToColorIndex(blockIndex)
          !   do i = endPos(threadNum, ic), startPos(threadNum, ic), -1
          SW1= 0.d0
          SW2= 0.d0
          SW3= 0.d0
          isU= indexU(i-1) + 1
          ieU= indexU(i)
          do j= ieU, isU, -1
            !k= perm(itemU(j))
            k= itemU(j)
            X1= ZP(3*k-2)
            X2= ZP(3*k-1)
            X3= ZP(3*k  )
            SW1= SW1 + AU(9*j-8)*X1 + AU(9*j-7)*X2 + AU(9*j-6)*X3
            SW2= SW2 + AU(9*j-5)*X1 + AU(9*j-4)*X2 + AU(9*j-3)*X3
            SW3= SW3 + AU(9*j-2)*X1 + AU(9*j-1)*X2 + AU(9*j  )*X3
          enddo ! j

          X1= SW1
          X2= SW2
          X3= SW3
          X2= X2 - ALU(9*i-5)*X1
          X3= X3 - ALU(9*i-2)*X1 - ALU(9*i-1)*X2
          X3= ALU(9*i  )*  X3
          X2= ALU(9*i-4)*( X2 - ALU(9*i-3)*X3 )
          X1= ALU(9*i-8)*( X1 - ALU(9*i-6)*X3 - ALU(9*i-7)*X2)
          iold = perm(i)
          ZP(3*iold-2)=  ZP(3*iold-2) - X1
          ZP(3*iold-1)=  ZP(3*iold-1) - X2
          ZP(3*iold  )=  ZP(3*iold  ) - X3
#ifdef _OPENACC
      enddo
      !$acc end kernels
#else
        enddo ! i
      enddo ! blockIndex
      !$omp end do
#endif
    enddo ! ic
#ifndef _OPENACC
    !$omp end parallel

    !OCL END_CACHE_SUBSECTOR
    !OCL END_CACHE_SECTOR_SIZE

    !call stop_collection("loopInPrecond33")
#endif

  end subroutine hecmw_precond_SSOR_33_apply_generic

  !multicolor + loop exchange
  subroutine hecmw_precond_SSOR_33_apply_aurora(ZP)
    implicit none
    real(kind=kreal), intent(inout) :: ZP(:)
#ifdef HECMW_ARCH_SXAT
    integer(kind=kint) :: ic, i, iold, j, isL, ieL, isU, ieU, k
    real(kind=kreal) :: X1, X2, X3
    integer(kind=kint) :: j_offset

    real(kind=kreal) :: OMEGA_FAC

    ! added for turning >>>
    integer(kind=kint) :: blockIndex

    if (isFirst) then
      call setup_tuning_parameters
      isFirst = .false.
    endif

    OMEGA_FAC = 2.d0 - OMEGA

    !$omp parallel default(none) &
      !$omp& shared(NColor,indexL,itemL,indexU,itemU,AL,AU,D,ALU,perm,&
      !$omp&       ZP,icToBlockIndex,blockIndexToColorIndex,OMEGA_FAC) &
      !$omp& private(X1,X2,X3,ic,i,iold,isL,ieL,isU,ieU,j,k,blockIndex) &
      !$omp& firstprivate(N,jmaxU,jmaxL,SW1,SW2,SW3)

    !C-- FORWARD
    do ic=1,NColor
      do j_offset=0, jmaxL
        !$omp do schedule (static, 1)
        do blockIndex = icToBlockIndex(ic-1)+1, icToBlockIndex(ic)
!NEC$ ivdep
          do i = blockIndexToColorIndex(blockIndex-1)+1, &
              blockIndexToColorIndex(blockIndex)
            ! do i = startPos(threadNum, ic), endPos(threadNum, ic)
            iold = perm(i)
            if(j_offset .eq. 0) then
              SW1(i)= OMEGA_FAC * ZP(3*iold-2)
              SW2(i)= OMEGA_FAC * ZP(3*iold-1)
              SW3(i)= OMEGA_FAC * ZP(3*iold  )
            endif
            isL= indexL(i-1)+1
            ieL= indexL(i)
            j=isL+j_offset
            if(j .le. ieL) then
              !k= perm(itemL(j))
              k= itemL(j)
              X1= ZP(3*k-2)
              X2= ZP(3*k-1)
              X3= ZP(3*k  )
              SW1(i)= SW1(i) - AL(9*j-8)*X1 - AL(9*j-7)*X2 - AL(9*j-6)*X3
              SW2(i)= SW2(i) - AL(9*j-5)*X1 - AL(9*j-4)*X2 - AL(9*j-3)*X3
              SW3(i)= SW3(i) - AL(9*j-2)*X1 - AL(9*j-1)*X2 - AL(9*j  )*X3
            endif

            if((ieL .lt. isL .and. j_offset .eq.0) .or. j .eq. ieL) then
              X1= SW1(i)
              X2= SW2(i)
              X3= SW3(i)
              X2= X2 - ALU(9*i-5)*X1
              X3= X3 - ALU(9*i-2)*X1 - ALU(9*i-1)*X2
              X3= ALU(9*i  )*  X3
              X2= ALU(9*i-4)*( X2 - ALU(9*i-3)*X3 )
              X1= ALU(9*i-8)*( X1 - ALU(9*i-6)*X3 - ALU(9*i-7)*X2)
              ZP(3*iold-2)= X1
              ZP(3*iold-1)= X2
              ZP(3*iold  )= X3
            endif
          enddo ! i
        enddo ! blockIndex
      !$omp end do
      enddo !j
    enddo ! ic

    !C-- BACKWARD
    do ic=NColor, 1, -1
      do j_offset=0, jmaxU
        !$omp do schedule (static, 1)
        do blockIndex = icToBlockIndex(ic), icToBlockIndex(ic-1)+1, -1
!NEC$ ivdep
          do i = blockIndexToColorIndex(blockIndex), &
              blockIndexToColorIndex(blockIndex-1)+1, -1
            ! do blockIndex = icToBlockIndex(ic-1)+1, icToBlockIndex(ic)
            !   do i = blockIndexToColorIndex(blockIndex-1)+1, &
              !        blockIndexToColorIndex(blockIndex)
            !   do i = endPos(threadNum, ic), startPos(threadNum, ic), -1
            if(j_offset .eq. 0) then
              SW1(i)= 0.d0
              SW2(i)= 0.d0
              SW3(i)= 0.d0
            endif
            isU= indexU(i-1) + 1
            ieU= indexU(i)
            j=ieU-j_offset
            if(j .ge. isU) then
              !k= perm(itemU(j))
              k= itemU(j)
              X1= ZP(3*k-2)
              X2= ZP(3*k-1)
              X3= ZP(3*k  )
              SW1(i)= SW1(i) + AU(9*j-8)*X1 + AU(9*j-7)*X2 + AU(9*j-6)*X3
              SW2(i)= SW2(i) + AU(9*j-5)*X1 + AU(9*j-4)*X2 + AU(9*j-3)*X3
              SW3(i)= SW3(i) + AU(9*j-2)*X1 + AU(9*j-1)*X2 + AU(9*j  )*X3
            endif
            if(j .eq. isU) then
              X1= SW1(i)
              X2= SW2(i)
              X3= SW3(i)
              X2= X2 - ALU(9*i-5)*X1
              X3= X3 - ALU(9*i-2)*X1 - ALU(9*i-1)*X2
              X3= ALU(9*i  )*  X3
              X2= ALU(9*i-4)*( X2 - ALU(9*i-3)*X3 )
              X1= ALU(9*i-8)*( X1 - ALU(9*i-6)*X3 - ALU(9*i-7)*X2)
              iold = perm(i)
              ZP(3*iold-2)=  ZP(3*iold-2) - X1
              ZP(3*iold-1)=  ZP(3*iold-1) - X2
              ZP(3*iold  )=  ZP(3*iold  ) - X3
            endif
          enddo ! i
        enddo ! blockIndex
        !$omp end do
      enddo !j
    enddo ! ic
    !$omp end parallel

#endif
  end subroutine hecmw_precond_SSOR_33_apply_aurora

  subroutine hecmw_precond_SSOR_33_apply_csr(ZP)
    use hecmw_tuning_fx
    implicit none
    real(kind=kreal), intent(inout) :: ZP(:)
#ifdef HECMW_ARCH_FX64
    integer(kind=kint) :: ic, i

    real(kind=kreal) :: OMEGA_FAC

    ! added for turning >>>
    integer(kind=kint) :: blockIndex

    if (isFirst) then
      call setup_tuning_parameters
      isFirst = .false.
    endif
    ! <<< added for turning

    OMEGA_FAC = 2.d0 - OMEGA

    call hecmw_precond_SSOR_33_apply_inner( &
    N,NP,ZP,AL,AU,D,ALU,itemL,itemU,indexL,indexU,perm,icToBlockIndex,blockIndexToColorIndex, &
    indexL(N),indexU(N),NColor,numOfBlock,OMEGA_FAC)

#endif
  end subroutine hecmw_precond_SSOR_33_apply_csr

  subroutine hecmw_precond_SSOR_33_apply_inner( &
    N,NP,ZP,AL,AU,D,ALU,itemL,itemU,indexL,indexU,perm,icToBlockIndex,blockIndexToColorIndex, &
    NPL,NPU,NColor,numOfBlock,OMEGA_FAC)
    integer(kind=kint), intent(in)  :: N
    integer(kind=kint), intent(in)  :: NP
    real(kind=kreal), intent(inout) :: ZP(3*NP)
    real(kind=kreal), intent(in)    :: AL(3*NPL)
    real(kind=kreal), intent(in)    :: AU(3*NPU)
    real(kind=kreal), intent(in)    :: D(9*N)
    real(kind=kreal), intent(in)    :: ALU(9*N)
    integer(kind=kint), intent(in)  :: itemL(NPL)
    integer(kind=kint), intent(in)  :: itemU(NPU)
    integer(kind=kint), intent(in)  :: indexL(0:N)
    integer(kind=kint), intent(in)  :: indexU(0:N)
    integer(kind=kint), intent(in)  :: perm(N)
    integer(kind=kint), intent(in)  :: icToBlockIndex(0:NColor)
    integer(kind=kint), intent(in)  :: blockIndexToColorIndex(0:numOfBlock+NColor)
    integer(kind=kint), intent(in)  :: NPL
    integer(kind=kint), intent(in)  :: NPU
    integer(kind=kint), intent(in)  :: NColor
    integer(kind=kint), intent(in)  :: numOfBlock
    real(kind=kreal), intent(in)    :: OMEGA_FAC
#ifdef HECMW_ARCH_FX64

    integer(kind=kint) :: ic, i, iold, j, isL, ieL, isU, ieU, k
    integer(kind=kint) :: blockIndex
    real(kind=kreal) :: SW1, SW2, SW3, X1, X2, X3

    !call start_collection("loopInPrecond33")

    !OCL CACHE_SECTOR_SIZE(sectorCacheSize0,sectorCacheSize1)
    !OCL CACHE_SUBSECTOR_ASSIGN(ZP)

    if( NColor > 1 ) then

    !$omp parallel default(none) &
      !$omp&shared(NColor,indexL,itemL,indexU,itemU,AL,AU,D,ALU,perm,&
      !$omp&       ZP,icToBlockIndex,blockIndexToColorIndex,OMEGA_FAC) &
      !$omp&private(SW1,SW2,SW3,X1,X2,X3,ic,i,iold,isL,ieL,isU,ieU,j,k,blockIndex)

    !C-- FORWARD
    do ic=1,NColor
      !$omp do schedule (static, 1)
      do blockIndex = icToBlockIndex(ic-1)+1, icToBlockIndex(ic)
        do i = blockIndexToColorIndex(blockIndex-1)+1, &
            blockIndexToColorIndex(blockIndex)
          ! do i = startPos(threadNum, ic), endPos(threadNum, ic)
          iold = perm(i)
          SW1= OMEGA_FAC * ZP(3*iold-2)
          SW2= OMEGA_FAC * ZP(3*iold-1)
          SW3= OMEGA_FAC * ZP(3*iold  )
          isL= indexL(i-1)+1
          ieL= indexL(i)
          do j= isL, ieL
            !k= perm(itemL(j))
            X1= ZP(itemL(j))
            SW1= SW1 - AL(3*j-2)*X1
            SW2= SW2 - AL(3*j-1)*X1
            SW3= SW3 - AL(3*j  )*X1
          enddo ! j

          ZP(3*iold-2)= ALU(9*i-8)*SW1+ALU(9*i-7)*SW2+ALU(9*i-6)*SW3
          ZP(3*iold-1)= ALU(9*i-5)*SW1+ALU(9*i-4)*SW2+ALU(9*i-3)*SW3
          ZP(3*iold  )= ALU(9*i-2)*SW1+ALU(9*i-1)*SW2+ALU(9*i  )*SW3
        enddo ! i
      enddo ! blockIndex
      !$omp end do
    enddo ! ic

    !C-- BACKWARD
    do ic=NColor, 1, -1
      !$omp do schedule (static, 1)
      do blockIndex = icToBlockIndex(ic), icToBlockIndex(ic-1)+1, -1
        do i = blockIndexToColorIndex(blockIndex), &
            blockIndexToColorIndex(blockIndex-1)+1, -1
          ! do blockIndex = icToBlockIndex(ic-1)+1, icToBlockIndex(ic)
          !   do i = blockIndexToColorIndex(blockIndex-1)+1, &
            !        blockIndexToColorIndex(blockIndex)
          !   do i = endPos(threadNum, ic), startPos(threadNum, ic), -1
          SW1= 0.d0
          SW2= 0.d0
          SW3= 0.d0
          isU= indexU(i-1) + 1
          ieU= indexU(i)
          do j= ieU, isU, -1
            !k= perm(itemU(j))
            X1= ZP(itemU(j))
            SW1= SW1 + AU(3*j-2)*X1
            SW2= SW2 + AU(3*j-1)*X1
            SW3= SW3 + AU(3*j  )*X1
          enddo ! j

          iold = perm(i)
          ZP(3*iold-2)= ZP(3*iold-2) - ALU(9*i-8)*SW1 - ALU(9*i-7)*SW2 - ALU(9*i-6)*SW3
          ZP(3*iold-1)= ZP(3*iold-1) - ALU(9*i-5)*SW1 - ALU(9*i-4)*SW2 - ALU(9*i-3)*SW3
          ZP(3*iold  )= ZP(3*iold  ) - ALU(9*i-2)*SW1 - ALU(9*i-1)*SW2 - ALU(9*i  )*SW3
        enddo ! i
      enddo ! blockIndex
      !$omp end do
    enddo ! ic
    !$omp end parallel

    else

      !C-- FORWARD
      do i = 1, N
        iold = perm(i)
        SW1= OMEGA_FAC * ZP(3*iold-2)
        SW2= OMEGA_FAC * ZP(3*iold-1)
        SW3= OMEGA_FAC * ZP(3*iold  )
        isL= indexL(i-1)+1
        ieL= indexL(i)
        do j= isL, ieL
          !k= perm(itemL(j))
          X1= ZP(itemL(j))
          SW1= SW1 - AL(3*j-2)*X1
          SW2= SW2 - AL(3*j-1)*X1
          SW3= SW3 - AL(3*j  )*X1
        enddo ! j

        ZP(3*iold-2)= ALU(9*i-8)*SW1+ALU(9*i-7)*SW2+ALU(9*i-6)*SW3
        ZP(3*iold-1)= ALU(9*i-5)*SW1+ALU(9*i-4)*SW2+ALU(9*i-3)*SW3
        ZP(3*iold  )= ALU(9*i-2)*SW1+ALU(9*i-1)*SW2+ALU(9*i  )*SW3
      enddo ! i

      !C-- BACKWARD
      do i = N, 1, -1
        SW1= 0.d0
        SW2= 0.d0
        SW3= 0.d0
        isU= indexU(i-1) + 1
        ieU= indexU(i)
        do j= ieU, isU, -1
          X1= ZP(itemU(j))
          SW1= SW1 + AU(3*j-2)*X1
          SW2= SW2 + AU(3*j-1)*X1
          SW3= SW3 + AU(3*j  )*X1
        enddo ! j

        iold = perm(i)
        ZP(3*iold-2)= ZP(3*iold-2) - ALU(9*i-8)*SW1 - ALU(9*i-7)*SW2 - ALU(9*i-6)*SW3
        ZP(3*iold-1)= ZP(3*iold-1) - ALU(9*i-5)*SW1 - ALU(9*i-4)*SW2 - ALU(9*i-3)*SW3
        ZP(3*iold  )= ZP(3*iold  ) - ALU(9*i-2)*SW1 - ALU(9*i-1)*SW2 - ALU(9*i  )*SW3
      enddo ! i

    end if

    !OCL END_CACHE_SUBSECTOR
    !OCL END_CACHE_SECTOR_SIZE

    !call stop_collection("loopInPrecond33")

#endif
  end subroutine

  subroutine hecmw_precond_SSOR_33_clear()
    implicit none
    if (associated(COLORindex)) deallocate(COLORindex)
    if (associated(perm)) deallocate(perm)
    if (associated(iperm)) deallocate(iperm)
    if (associated(ALU)) deallocate(ALU)
    if (associated(D)) deallocate(D)
    if (associated(AL)) deallocate(AL)
    if (associated(AU)) deallocate(AU)
    if (associated(indexL)) deallocate(indexL)
    if (associated(indexU)) deallocate(indexU)
    if (associated(itemL)) deallocate(itemL)
    if (associated(itemU)) deallocate(itemU)
#ifdef HECMW_ARCH_SXAT
    if (associated(SW1)) deallocate(SW1)
    if (associated(SW2)) deallocate(SW2)
    if (associated(SW3)) deallocate(SW3)
    nullify(SW1)
    nullify(SW2)
    nullify(SW3)
#endif
    nullify(COLORindex)
    nullify(perm)
    nullify(iperm)
    nullify(ALU)
    nullify(D)
    nullify(AL)
    nullify(AU)
    nullify(indexL)
    nullify(indexU)
    nullify(itemL)
    nullify(itemU)
    INITIALIZED = .false.
  end subroutine hecmw_precond_SSOR_33_clear

end module     hecmw_precond_SSOR_33
