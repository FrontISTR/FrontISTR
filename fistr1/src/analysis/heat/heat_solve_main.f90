!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> This module provides a function for stationary heat analysis
module m_heat_solve_main
contains

  subroutine heat_solve_main(hecMESH, hecMAT, hecMESHmpc, hecMATmpc, &
     & fstrSOLID, fstrPARAM, fstrHEAT, ISTEP, iterALL, next_time, delta_time)
    use m_fstr
    use m_heat_mat_ass_conductivity
    use m_heat_mat_ass_capacity
    use m_heat_mat_ass_boundary
    use m_solve_lineq
    use m_fstr_elemact
    implicit none
    integer(kind=kint) :: i, iterALL, ISTEP, bup_n_dof
    real(kind=kreal)   :: delta_time, next_time
    type(hecmwST_local_mesh)  :: hecMESH
    type(hecmwST_matrix)      :: hecMAT
    type(fstr_solid)          :: fstrSOLID
    type(fstr_heat)           :: fstrHEAT
    type(fstr_param)          :: fstrPARAM
    type(hecmwST_local_mesh), pointer :: hecMESHmpc
    type(hecmwST_matrix), pointer :: hecMATmpc
    logical :: is_converged

    if( fstrHEAT%elemact%ELEMACT_egrp_tot>0 ) &
      &  call fstr_update_elemact_heat( hecMESH, fstrHEAT%elemact, next_time, &
      &                                 sum(fstrHEAT%STEP_EETIME(1:ISTEP-1)), fstrSOLID%elements )

    iterALL = 0
    do
      iterALL = iterALL + 1
      hecMAT%X = 0.0d0

      call heat_mat_ass_conductivity(hecMESH, hecMAT, fstrSOLID, fstrHEAT, fstrHEAT%beta, fstrPARAM%zero_temp)
      if(fstrHEAT%is_steady == 0) call heat_mat_ass_capacity(hecMESH, hecMAT, fstrSOLID, fstrHEAT, delta_time)
      if( fstrHEAT%elemact%ELEMACT_egrp_tot>0 ) &
        &  call heat_mat_ass_inactive_nodes(hecMESH, hecMAT, fstrSOLID, fstrHEAT)
      call heat_mat_ass_boundary(hecMESH, hecMAT, hecMESHmpc, hecMATmpc, &
       & fstrSOLID, fstrHEAT, ISTEP, next_time, delta_time, fstrPARAM%zero_temp)

      hecMATmpc%Iarray(97) = 1 !Need numerical factorization
      bup_n_dof = hecMESH%n_dof
      hecMESH%n_dof = 1
      call solve_LINEQ(hecMESHmpc, hecMATmpc)
      hecMESH%n_dof = bup_n_dof
      fstrHEAT%is_solver_failed = hecmw_solve_failed(hecMATmpc)
      if(fstrHEAT%is_solver_failed) exit
      call hecmw_mpc_tback_sol(hecMESH, hecMAT, hecMATmpc)

      do i = 1, hecMESH%n_node
        fstrHEAT%TEMPC(i) = fstrHEAT%TEMP(i)
        fstrHEAT%TEMP (i) = hecMAT%X(i)
      enddo

      if( fstrHEAT%elemact%ELEMACT_egrp_tot>0 ) &
        &  call fstr_updatedof_elemact( 1, hecMESH, fstrSOLID%elements, fstrHEAT%TEMP0, fstrHEAT%TEMP )

      call heat_check_convergence(hecMESH, fstrHEAT, fstrPARAM, ISTEP, iterALL, is_converged)

      if(is_converged .or. fstrHEAT%is_iter_max_limit .or. fstrHEAT%beta == 0.0d0) exit
    enddo
  end subroutine heat_solve_main

  !> Keep the temperature of the nodes which belong to no active element.
  !> No element is assembled on them, so that their diagonal would be zero.
  subroutine heat_mat_ass_inactive_nodes(hecMESH, hecMAT, fstrSOLID, fstrHEAT)
    use m_fstr
    use m_fstr_elemact
    implicit none
    type(hecmwST_local_mesh)  :: hecMESH
    type(hecmwST_matrix)      :: hecMAT
    type(fstr_solid)          :: fstrSOLID
    type(fstr_heat)           :: fstrHEAT
    integer(kind=kint) :: i
    real(kind=kreal), pointer :: active(:)

    call fstr_get_active_nodes(hecMESH, fstrSOLID%elements, active)
    do i = 1, hecMESH%n_node
      if( active(i) > 0.0d0 ) cycle
      hecMAT%D(i) = 1.0d0
      hecMAT%B(i) = fstrHEAT%TEMP0(i)
    enddo
    deallocate(active)
  end subroutine heat_mat_ass_inactive_nodes

  subroutine heat_check_convergence(hecMESH, fstrHEAT, fstrPARAM, ISTEP, iterALL, is_converged)
    use m_fstr
    implicit none
    integer(kind=kint) :: i, iterALL, iter_max, ISTEP
    real(kind=kreal)   :: val, iter_eps
    type(hecmwST_local_mesh)  :: hecMESH
    type(fstr_heat)           :: fstrHEAT
    type(fstr_param)          :: fstrPARAM
    logical :: is_converged

    is_converged = .false.
    fstrHEAT%is_iter_max_limit = .false.
    iter_max = fstrHEAT%itmax(ISTEP)
    iter_eps = fstrHEAT%eps(ISTEP)

    val = 0.0d0
    do i = 1, hecMESH%nn_internal
      val = val + (fstrHEAT%TEMP(i) - fstrHEAT%TEMPC(i))**2
    enddo
    call hecmw_allREDUCE_R1(hecMESH, val, hecmw_sum)
    val = dsqrt(val)

    if(hecMESH%my_rank == 0)then
      write(*,'(i8,1pe16.6)') iterALL, val
    endif

    if(val < iter_eps)then
      if(hecMESH%my_rank == 0) write(IMSG,*) ' !!! CONVERGENCE ACHIEVED '
      is_converged = .true.
    else if(iter_max <= iterALL)then
      if(hecMESH%my_rank == 0) write(*,*) ' !!! ITERATION COUNT OVER : MAX = ', iter_max
      fstrHEAT%is_iter_max_limit = .true.
    endif
  end subroutine heat_check_convergence
end module m_heat_solve_main
