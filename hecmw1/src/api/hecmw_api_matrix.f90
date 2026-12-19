!-------------------------------------------------------------------------------
! Copyright (c) 2026 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------

module hecmw_api_matrix
  use hecmw
  use iso_c_binding
  implicit none

contains

  !> @brief Generating matrix handler
  !! @return Matrix handler of type(c_ptr)
  type(c_ptr) function hecmw_api_matrix_new() &
    bind(C,name='hecmw_api_matrix_new')
    use m_hecmw_solve_init, only : hecmw_solve_init
    implicit none
    type(hecmwST_matrix), pointer :: hecMAT => null()
    allocate(hecMAT)
    call hecmw_nullify_matrix(hecMAT)
    call hecmw_solve_init(hecMAT)
    hecmw_api_matrix_new = c_loc(hecMAT)
  end function

  !> @brief Destroying the matrix handler
  !! @param[in] matrix : Matrix handler
  subroutine hecmw_api_matrix_delete(matrix) &
    bind(C,name='hecmw_api_matrix_delete')
    implicit none
    type(c_ptr), value :: matrix
    type(hecmwST_matrix), pointer :: hecMAT
    call c_f_pointer(cptr=matrix, fptr=hecMAT)
    call hecmw_mat_finalize(hecMAT)
    deallocate(hecMAT)
  end subroutine

  !> @brief Initialize solver parameter
  !! @param[in] mesh : Mesh handler
  !! @param[in] matrix : Matrix handler
  subroutine hecmw_api_matrix_init_solver(matrix) &
    bind(C,name='hecmw_api_matrix_init_solver')
    type(c_ptr), value :: matrix
    type(hecmwST_matrix), pointer :: hecMAT
    call c_f_pointer(cptr=matrix, fptr=hecMAT)
    call hecmw_mat_init_param(hecMAT)
  end subroutine

  !> @brief Apply mesh connectivity to a matrix
  !! @param[in] mesh : Mesh handler
  !! @param[in] matrix : Matrix handler
  subroutine hecmw_api_matrix_construct(mesh,matrix) &
    bind(C,name='hecmw_api_matrix_construct')
    type(c_ptr), value :: mesh
    type(c_ptr), value :: matrix
    type(hecmwST_local_mesh), pointer :: hecMESH
    type(hecmwST_matrix), pointer :: hecMAT
    call c_f_pointer(cptr=mesh, fptr=hecMESH)
    call c_f_pointer(cptr=matrix, fptr=hecMAT)
    call hecmw_mat_con(hecMESH,hecMAT)
  end subroutine

  !> @brief Allocate matrix component and initialize
  !! @param[in] mesh : Mesh handler
  !! @param[in] matrix : Matrix handler
  subroutine hecmw_api_matrix_init(matrix,ndof) &
    bind(C,name='hecmw_api_matrix_init')
    type(c_ptr), value :: matrix
    integer(c_int), value :: ndof
    type(hecmwST_matrix), pointer :: hecMAT
    call c_f_pointer(cptr=matrix, fptr=hecMAT)
    hecMAT%NDOF = ndof
    call hecMAT_init(hecMAT) ! allocate (assume ndof is assigned)
  end subroutine

  !> @brief Retrieve degrees of freedom
  !! @param[in] matrix : Matrix handler
  !! @return Degrees of freedom
  integer(c_int) function hecmw_api_matrix_ndof(matrix) &
    bind(C,name='hecmw_api_matrix_ndof')
    implicit none
    type(c_ptr), value :: matrix
    type(hecmwST_matrix), pointer :: hecMAT
    call c_f_pointer(cptr=matrix, fptr=hecMAT)
    hecmw_api_matrix_ndof = hecMAT%NDOF
  end function

  !> @brief Set solver parameters
  !! @param[in] matrix : Matrix handler
  !! @param[in] method : Solver method
  !! @param[in] precond : Solver preconditioner
  !! @param[in] niter : Number of iteration
  !! @param[in] residue : Residual threshold
  subroutine hecmw_api_matrix_set_solver(matrix,method,precond,niter,residue) &
    bind(C,name='hecmw_api_matrix_set_solver')
    use hecmw
    implicit none
    type(c_ptr), value :: matrix
    integer(c_int), value :: method
    integer(c_int), value :: precond
    integer(c_int), value :: niter
    real(c_double), value :: residue
    type(hecmwST_matrix), pointer :: hecMAT
    call c_f_pointer(cptr=matrix, fptr=hecMAT)
    call hecmw_mat_set_method(hecMAT,method)
    call hecmw_mat_set_precond(hecMAT,precond)
    call hecmw_mat_set_iter(hecMAT,niter)
    call hecmw_mat_set_resid(hecMAT,residue)
    call hecmw_mat_set_iterlog(hecMAT,1)
    call hecmw_mat_set_timelog(hecMAT,1)
    if( hecMAT%Iarray(2) <= 100 ) then
      hecMAT%Iarray(99) = 1  ! indirect method
    else
      hecMAT%Iarray(99) = hecMAT%Iarray(2)-99 !2  ! direct method
    end if
  end subroutine

  !> @brief Get solver parameters
  !! @param[in] matrix : Matrix handler
  !! @param[out] method : Solver method
  !! @param[out] precond : Solver preconditioner
  !! @param[out] niter : Number of iteration
  !! @param[out] residue : Residual threshold
  subroutine hecmw_api_matrix_get_solver(matrix,method,precond,niter,residue) &
    bind(C,name='hecmw_api_matrix_get_solver')
    implicit none
    type(c_ptr), value :: matrix
    integer(c_int) :: method
    integer(c_int) :: precond
    integer(c_int) :: niter
    real(c_double) :: residue
    type(hecmwST_matrix), pointer :: hecMAT
    call c_f_pointer(cptr=matrix, fptr=hecMAT)
    method = hecmw_mat_get_method(hecMAT)
    precond = hecmw_mat_get_precond(hecMAT)
    niter = hecmw_mat_get_iter(hecMAT)
    residue = hecmw_mat_get_resid(hecMAT)
  end subroutine

end module
