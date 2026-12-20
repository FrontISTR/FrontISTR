!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> \brief This module provides functions to solve sparse system of
!> \linear equitions using intel MKL direct sparse solver

module m_solve_LINEQ_MKL_contact
  use hecmw_util
  use m_sparse_matrix
  use m_sparse_matrix_contact
  use hecmw_matrix_dump
  use m_hecmw_MKL_wrapper
  use m_hecmw_ClusterMKL_wrapper
  use hecmw_matrix_ass
  use hecmw_matrix_misc
  use hecmw_ebc_defer

  implicit none

  private
  public :: solve_LINEQ_MKL_contact_init
  public :: solve_LINEQ_MKL_contact

  logical, save :: NEED_ANALYSIS = .true.
  type (sparse_matrix), save :: spMAT

contains

  subroutine solve_LINEQ_MKL_contact_init(hecMESH,is_sym)
    type (hecmwST_local_mesh), intent(in) :: hecMESH
    logical, intent(in) :: is_sym

    integer(kind=kint) :: spmat_type
    integer(kind=kint) :: spmat_symtype

    call sparse_matrix_finalize(spMAT)

    if (is_sym) then
      spmat_symtype = SPARSE_MATRIX_SYMTYPE_SYM
    else
      spmat_symtype = SPARSE_MATRIX_SYMTYPE_ASYM
    end if
    if(hecMESH%PETOT.GT.1) then
      spmat_type = SPARSE_MATRIX_TYPE_COO
    else
      spmat_type = SPARSE_MATRIX_TYPE_CSR
    endif
    call sparse_matrix_set_type(spMAT, spmat_type, spmat_symtype)

    NEED_ANALYSIS = .true.
  end subroutine solve_LINEQ_MKL_contact_init

  !> \brief This subroutine executes the MKL solver
  !> On a failure the factorization is discarded, and the next call starts from the analysis
  subroutine solve_LINEQ_MKL_contact(hecMESH,hecMAT,hecEBC,istat)
    type (hecmwST_local_mesh), intent(in) :: hecMESH
    type (hecmwST_matrix    ), intent(inout) :: hecMAT
    type (hecmwST_ebc), intent(inout) :: hecEBC !< prescribed displacements imposed after the MPC processing
    integer(kind=kint), intent(out) :: istat

    integer(kind=kint)  :: phase_start
    real(kind=kreal)    :: t1,t2
    integer(kind=kint)  :: mpc_method
    integer(kind=kint)  :: nndof, i
    real(kind=kreal), pointer :: solx(:)

    t1=hecmw_wtime()

    mpc_method = hecmw_mat_get_mpc_method(hecMAT)
    if (mpc_method /= 1 .and. mpc_method /= 3) then
      mpc_method = 1
      call hecmw_mat_set_mpc_method(hecMAT,mpc_method)
    endif
    if (mpc_method /= 1) then
      write(*,*) 'ERROR: MPCMETHOD other than penalty is not available for DIRECTmkl solver', &
          ' in contact analysis without elimination'
      call hecmw_abort(hecmw_comm_get_comm(), HECMW_EXIT_SOLVER_SETUP)
    endif
    call hecmw_mat_ass_equation(hecMESH, hecMAT)
    call hecmw_mat_ass_equation_rhs(hecMESH, hecMAT)
    call hecmw_ebc_apply(hecMESH, hecMAT, hecEBC)

    call hecmw_mat_dump(hecMAT, hecMESH)

    if (NEED_ANALYSIS) then
      !constrtuct new structure
      call sparse_matrix_contact_init_prof(spMAT, hecMAT, hecMESH)
    endif

    !  ----  For Parallel Contact with Multi-Partition Domains
    if(hecmw_comm_get_size() > 1) then
      call sparse_matrix_para_contact_set_vals(spMAT, hecMAT)
      call sparse_matrix_para_contact_set_rhs(spMAT, hecMAT)
    else
      call sparse_matrix_contact_set_vals(spMAT, hecMAT)
      call sparse_matrix_contact_set_rhs(spMAT, hecMAT)
    endif

    t2=hecmw_wtime()
    if ( hecmw_comm_get_rank() == 0 .and. spMAT%loglevel > 0) then
      if( hecMESH%PETOT .GT. 1 ) then
         write(*,'(A)') ' [Cluster Pardiso]: Setup completed.'
      else
         write(*,'(A)') ' [Pardiso]: Setup completed.'
      end if
    endif
    if ( hecmw_comm_get_rank() == 0 .and. spMAT%timelog > 0) then
      if( hecMESH%PETOT .GT. 1 ) then
         write(*,'(A,f10.3)') ' [Cluster Pardiso]: Setup time(sec)=',t2-t1
      else
         write(*,'(A,f10.3)') ' [Pardiso]: Setup time(sec)=',t2-t1
      end if
    endif

    phase_start = 2
    if (NEED_ANALYSIS) then
      phase_start = 1
      NEED_ANALYSIS = .false.
    endif

    ! SOLVE
    allocate(solx(spMAT%N_loc))
    if( hecMESH%PETOT.GT.1 ) then
      call hecmw_clustermkl_wrapper(spMAT, phase_start, solx, istat)
      call sparse_matrix_contact_get_rhs(spMAT, hecMAT)
    else
      call hecmw_mkl_wrapper(spMAT, phase_start, solx, istat)
      nndof = hecMAT%N*hecMAT%NDOF
      hecMAT%X(1:nndof) = solx(1:nndof)
      do i = 1, hecMAT%lagmat%num_lagrange
        hecMAT%lagmat%X_lagrange(i) = solx(nndof+i)
      enddo
      deallocate(spMAT%rhs)
    endif
    deallocate(solx)
    if (istat < 0) then
      call solve_LINEQ_MKL_contact_init(hecMESH, spMAT%symtype == SPARSE_MATRIX_SYMTYPE_SYM)
      return
    endif

    call hecmw_mat_dump_solution(hecMAT)
  end subroutine solve_LINEQ_MKL_contact

end module m_solve_LINEQ_MKL_contact
