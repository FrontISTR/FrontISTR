!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> This module provides linear equation solver interface for Cluster Pardiso

module hecmw_solver_direct_ClusterMKL
  use hecmw_util
  use m_sparse_matrix
  use m_sparse_matrix_hec
  use m_hecmw_ClusterMKL_wrapper
  use hecmw_matrix_ass

  private
  public :: hecmw_solve_direct_ClusterMKL

  logical, save :: INITIALIZED = .false.
  type (sparse_matrix), save :: spMAT

contains

  !> On a failure the factorization is discarded, and the next call starts from the analysis
  subroutine hecmw_solve_direct_ClusterMKL(hecMESH,hecMAT,istat)
    implicit none
    type (hecmwST_local_mesh), intent(in) :: hecMESH
    type (hecmwST_matrix    ), intent(inout) :: hecMAT
    integer(kind=kint), intent(out) :: istat !< negative when the solve failed, the same on all ranks
    integer(kind=kint) :: spmat_type
    integer(kind=kint) :: spmat_symtype
    integer(kind=kint) :: phase_start
    integer(kind=kint) :: myrank
    real(kind=kreal) :: t1,t2

    t1=hecmw_wtime()

    myrank=hecmw_comm_get_rank()

    if (INITIALIZED .and. hecMAT%Iarray(98) .eq. 1) then
      call sparse_matrix_finalize(spMAT)
      INITIALIZED = .false.
    endif

    if (.not. INITIALIZED) then
      spmat_type = SPARSE_MATRIX_TYPE_CSR
      if (hecMAT%symmetric) then
        spmat_symtype = SPARSE_MATRIX_SYMTYPE_SYM
      else
        spmat_symtype = SPARSE_MATRIX_SYMTYPE_ASYM
      end if
      call sparse_matrix_set_type(spMAT, spmat_type, spmat_symtype)

      INITIALIZED = .true.
      hecMAT%Iarray(98) = 1
    endif

    !* Flag to activate symbolic factorization: 1(yes) 0(no)  hecMESH%Iarray(98)
    !* Flag to activate numeric  factorization: 1(yes) 0(no)  hecMESH%Iarray(97)

    phase_start = 3 ! SOLUTION only
    if (hecMAT%Iarray(98) .eq. 1) then
      ! ANALYSIS and FACTORIZATION
      call sparse_matrix_hec_init_prof(spMAT, hecMAT, hecMESH)
      call sparse_matrix_hec_set_vals(spMAT, hecMAT)
      phase_start = 1
      hecMAT%Iarray(98) = 0
      hecMAT%Iarray(97) = 0
    endif
    if (hecMAT%Iarray(97) .eq. 1) then
      ! FACTORIZATION
      call sparse_matrix_hec_set_vals(spMAT, hecMAT)
      phase_start = 2
      hecMAT%Iarray(97) = 0
    endif
    call sparse_matrix_hec_set_rhs(spMAT, hecMAT)

    t2=hecmw_wtime()
    if (myrank==0 .and. spMAT%loglevel > 0) &
       write(*,'(A)') ' [Cluster Pardiso]: Setup completed.'
    if (myrank==0 .and. spMAT%timelog > 0) &
       write(*,'(A,f10.3)') ' [Cluster Pardiso]: Setup time(sec)=',t2-t1

    ! SOLVE
    call hecmw_clustermkl_wrapper(spMAT, phase_start, hecMAT%X, istat)
    deallocate(spMAT%rhs)
    if (istat < 0) then
      call sparse_matrix_finalize(spMAT)
      INITIALIZED = .false.
    endif

  end subroutine hecmw_solve_direct_ClusterMKL

end module hecmw_solver_direct_ClusterMKL
