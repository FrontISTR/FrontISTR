!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> \brief This module provides functions to initialize variables
!> when initial velocity or acceleration boundary conditions are given.
!> attention : just for rigid motion in the initial state.

module m_dynamic_init_variables

  use m_fstr
  use m_dynamic_mat_ass_load

contains

  subroutine dynamic_init_variables( hecMESH, hecMAT, fstrSOLID, fstrEIG, fstrDYNAMIC, fstrPARAM )

    implicit none

    type(hecmwST_local_mesh) :: hecMESH
    type(hecmwST_matrix)     :: hecMAT
    type(fstr_eigen)         :: fstrEIG
    type(fstr_solid)         :: fstrSOLID
    type(fstr_dynamic)       :: fstrDYNAMIC
    type(fstr_param)         :: fstrPARAM

    integer(kind=kint) :: j

    call dynamic_mat_ass_load (1, 0.d0, hecMESH, hecMAT, fstrSOLID, fstrDYNAMIC, fstrPARAM)

    ! A DOF without mass, such as the rotation about the normal of a shell, follows the same
    ! equation divided by the mass, with 0 in place of the load.
    if( fstrSOLID%VELOCITY_type == kbcInitial ) then
      do j = 1, hecMESH%n_node*hecMESH%n_dof
        if( fstrEIG%mass(j) == 0.0d0 ) then
          fstrDYNAMIC%ACC(j,1)=0.0d0-fstrDYNAMIC%ray_m*fstrDYNAMIC%VEL(j,1)
        else
          fstrDYNAMIC%ACC(j,1)=(hecMAT%B(j)-fstrDYNAMIC%ray_m*fstrEIG%mass(j)*fstrDYNAMIC%VEL(j,1))/&
            fstrEIG%mass(j)
        endif
      enddo
      ! the load is complete only at the internal nodes
      call hecmw_update_R( hecMESH, fstrDYNAMIC%ACC(:,1), hecMESH%n_node, hecMESH%n_dof )
    elseif( fstrSOLID%ACCELERATION_type == kbcInitial ) then
      do j = 1, hecMESH%n_node*hecMESH%n_dof
        if( fstrEIG%mass(j) == 0.0d0 ) then
          fstrDYNAMIC%VEL(j,1)=(0.0d0-fstrDYNAMIC%ACC(j,1))/fstrDYNAMIC%ray_m
        else
          fstrDYNAMIC%VEL(j,1)=(hecMAT%B(j)-fstrEIG%mass(j)*fstrDYNAMIC%ACC(j,1))/&
            (fstrDYNAMIC%ray_m*fstrEIG%mass(j))
        endif
      enddo
      call hecmw_update_R( hecMESH, fstrDYNAMIC%VEL(:,1), hecMESH%n_node, hecMESH%n_dof )
    endif

  end subroutine dynamic_init_variables

end module m_dynamic_init_variables
