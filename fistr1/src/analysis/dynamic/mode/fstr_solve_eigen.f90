!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> This module provides a function to control eigen analysis
module m_fstr_solve_eigen
contains

  !> solve eigenvalue problem
  subroutine fstr_solve_eigen( hecMESH, hecMAT, fstrEIG, fstrSOLID, &
      & fstrRESULT, fstrPARAM)
    use hecmw_util
    use m_fstr
    use m_fstr_CreateMatrix_and_DampingForce
    use m_fstr_AddBC
    use m_fstr_EIG_setMASS
    use m_fstr_EIG_lanczos
    use m_fstr_EIG_output
    use m_static_lib
    use m_hecmw2fstr_mesh_conv
    use m_fstr_spring
    use hecmw_ebc_defer

    implicit none

    type(hecmwST_local_mesh)  :: hecMESH
    type(hecmwST_matrix)      :: hecMAT
    type(fstr_solid)          :: fstrSOLID
    type(hecmwST_result_data) :: fstrRESULT
    type(fstr_param)          :: fstrPARAM
    type(fstr_eigen)          :: fstrEIG

    type(hecmwST_local_mesh), pointer :: hecMESHmpc
    type(hecmwST_matrix), pointer :: hecMATmpc
    type(hecmwST_ebc) :: hecEBC
    real(kind=kreal), pointer :: mass_orig(:)
    real(kind=kreal), allocatable :: coord(:)
    real(kind=kreal) :: t1, t2

    t1 = hecmw_Wtime()

    call hecmw_mpc_mat_init(hecMESH, hecMAT, hecMESHmpc, hecMATmpc)

    fstrSOLID%dunode = 0.0d0
    call fstr_CreateMatrix_and_DampingForce(hecMESH, hecMAT, fstrSOLID, 0.0d0, 0.0d0)
    call fstr_AddSPRING(1, hecMESH, hecMAT, fstrSOLID)

    call hecmw_ebc_init(hecMAT, hecEBC)
    call fstr_AddBC(1,  hecMESH, hecMAT, fstrSOLID, fstrPARAM, 2, hecEBC)
    call hecmw_mpc_mat_ass(hecMESH, hecMAT, hecMESHmpc, hecMATmpc)
    call hecmw_mpc_trans_rhs(hecMESH, hecMAT, hecMATmpc)
    call hecmw_ebc_apply(hecMESHmpc, hecMATmpc, hecEBC)

    call setMASS(fstrSOLID, hecMESH, hecMAT, fstrEIG)
    mass_orig => fstrEIG%mass
    allocate(fstrEIG%mass(size(mass_orig)))
    fstrEIG%mass(:) = mass_orig(:)
    call hecmw_mpc_trans_mass(hecMESH, hecMAT, hecMATmpc, fstrEIG%mass)

    ! after a static analysis the stiffness may be formed on the deformed configuration
    allocate(coord(hecMESH%n_node*hecMESH%n_dof))
    call fstr_set_current_config_to_mesh(hecMESHmpc, fstrSOLID, coord)
    call fstr_solve_lanczos(hecMESHmpc, hecMATmpc, fstrSOLID, fstrEIG, hecEBC)
    call fstr_recover_initial_config_to_mesh(hecMESHmpc, coord)
    deallocate(coord)

    call hecmw_mpc_tback_eigvec(hecMESH, hecMAT, fstrEIG%iter, fstrEIG%eigvec)
    ! the slave dofs of the MPC elimination take part in the normalization only after the back transformation
    call fstr_eigen_normalize(hecMESH, hecMAT, fstrEIG)
    call fstr_eigen_residual(hecMESHmpc, hecMATmpc, fstrEIG, hecEBC)
    call hecmw_ebc_finalize(hecEBC)
    ! the eigenvectors are back in the original space, so is the mass used by the postprocessing
    deallocate(fstrEIG%mass)
    fstrEIG%mass => mass_orig

    call fstr_eigen_output(hecMESH, hecMAT, fstrEIG)

    if( fstrPARAM%fg_result.eq.1 ) then
      call fstr_eigen_output_result(hecMESH, fstrEIG)
    end if
    if( fstrPARAM%fg_visual.eq.1 ) then
      call fstr_eigen_output_visual(hecMESH, fstrEIG, fstrRESULT)
    end if

    call hecmw_mpc_mat_finalize(hecMESH, hecMAT, hecMESHmpc, hecMATmpc)

    t2 = hecmw_Wtime()

    if(myrank == 0)then
      write(IMSG,'("### FSTR_SOLVE_EIGEN FINISHED!")')
      write(*,'("### FSTR_SOLVE_EIGEN FINISHED!")')
    endif

  end subroutine fstr_solve_eigen
end module m_fstr_solve_eigen
