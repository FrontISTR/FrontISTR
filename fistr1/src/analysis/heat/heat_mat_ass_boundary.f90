!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> \brief This module provides a subroutine for all boundary conditions
!! needed in heat analysis
module m_heat_mat_ass_boundary
contains

  subroutine heat_mat_ass_boundary(hecMESH, hecMAT, hecMESHmpc, hecMATmpc, &
     & fstrSOLID, fstrHEAT, ISTEP, next_time, delta_time, zero_temp)
    use m_fstr
    use m_heat_mat_ass_bc_CFLUX
    use m_heat_mat_ass_bc_DFLUX
    use m_heat_mat_ass_bc_FIXT
    use m_heat_mat_ass_bc_FILM
    use m_heat_mat_ass_bc_RADIATE
    use hecmw_ebc_defer
    implicit none
    type(fstr_solid) :: fstrSOLID
    type(fstr_heat) :: fstrHEAT
    type(hecmwST_matrix) :: hecMAT
    type(hecmwST_matrix), pointer :: hecMATmpc
    type(hecmwST_local_mesh) :: hecMESH
    type(hecmwST_local_mesh), pointer :: hecMESHmpc
    type(hecmwST_ebc) :: hecEBC
    integer(kind=kint) :: ISTEP
    real(kind=kreal) :: next_time, delta_time
    real(kind=kreal), intent(in) :: zero_temp !< absolute zero in the temperatures, for !RADIATE

    !> !CFLUX
    call heat_mat_ass_bc_CFLUX(hecMESH, hecMAT, fstrHEAT, ISTEP, next_time)

    !> !DFLUX
    call heat_mat_ass_bc_DFLUX(hecMESH, hecMAT, fstrSOLID, fstrHEAT, ISTEP, next_time, delta_time)

    !> !FILM
    call heat_mat_ass_bc_FILM(hecMESH, hecMAT, fstrSOLID, fstrHEAT, ISTEP, next_time)

    !> !RADIATE
    call heat_mat_ass_bc_RADIATE(hecMESH, hecMAT, fstrSOLID, fstrHEAT, ISTEP, next_time, zero_temp)

    !> !BOUNDARY
    call hecmw_ebc_init(hecMAT, hecEBC)
    call heat_mat_ass_bc_FIXT(hecMESH, hecEBC, fstrHEAT, ISTEP, next_time)

    !> MPC
    call hecmw_mpc_mat_ass(hecMESH, hecMAT, hecMESHmpc, hecMATmpc)
    call hecmw_mpc_trans_rhs(hecMESH, hecMAT, hecMATmpc)
    call hecmw_ebc_apply(hecMESHmpc, hecMATmpc, hecEBC)
    call hecmw_ebc_finalize(hecEBC)

  end subroutine heat_mat_ass_boundary
end module m_heat_mat_ass_boundary
