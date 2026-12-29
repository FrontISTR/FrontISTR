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
    integer(kind=kint) :: cstep
    logical :: is_contact

    t1 = hecmw_Wtime()

    ! The contact state is the one at the end of the static analysis. With all the contact open too, the linear solver
    ! stays the one of the contact analysis, which the static analysis has initialized.
    is_contact = fstrPARAM%solution_type == kstSTATICEIGEN .and. fstrSOLID%n_contacts + fstrSOLID%n_embeds > 0
    cstep = fstr_eigen_step(fstrSOLID, fstrPARAM)

    call hecmw_mpc_mat_init(hecMESH, hecMAT, hecMESHmpc, hecMATmpc)

    fstrSOLID%dunode = 0.0d0
    call fstr_CreateMatrix_and_DampingForce(hecMESH, hecMAT, fstrSOLID, 0.0d0, 0.0d0)
    call fstr_AddSPRING(cstep, hecMESH, hecMAT, fstrSOLID)
    if( is_contact ) call fstr_add_eigen_contact(cstep, hecMESH, hecMAT, fstrSOLID, fstrPARAM)

    call hecmw_ebc_init(hecMAT, hecEBC)
    call fstr_AddBC(cstep, hecMESH, hecMAT, fstrSOLID, fstrPARAM, 2, hecEBC)
    if( .not. is_contact ) then  ! otherwise done in solve_LINEQ_contact
      call hecmw_mpc_mat_ass(hecMESH, hecMAT, hecMESHmpc, hecMATmpc)
      call hecmw_mpc_trans_rhs(hecMESH, hecMAT, hecMATmpc)
      call hecmw_ebc_apply(hecMESHmpc, hecMATmpc, hecEBC)
    endif

    call setMASS(fstrSOLID, hecMESH, hecMAT, fstrEIG)
    mass_orig => fstrEIG%mass
    allocate(fstrEIG%mass(size(mass_orig)))
    fstrEIG%mass(:) = mass_orig(:)
    if( .not. is_contact ) call hecmw_mpc_trans_mass(hecMESH, hecMAT, hecMATmpc, fstrEIG%mass)

    ! after a static analysis the stiffness may be formed on the deformed configuration
    allocate(coord(hecMESH%n_node*hecMESH%n_dof))
    if( is_contact ) then
      call fstr_set_current_config_to_mesh(hecMESH, fstrSOLID, coord)
      call fstr_solve_lanczos(hecMESH, hecMAT, fstrSOLID, fstrEIG, hecEBC, is_contact)
      call fstr_recover_initial_config_to_mesh(hecMESH, coord)
      call fstr_eigen_normalize(hecMESH, hecMAT, fstrEIG)
      call fstr_eigen_residual_contact(hecMESH, hecMAT, fstrEIG, hecEBC)
    else
      call fstr_set_current_config_to_mesh(hecMESHmpc, fstrSOLID, coord)
      call fstr_solve_lanczos(hecMESHmpc, hecMATmpc, fstrSOLID, fstrEIG, hecEBC, is_contact)
      call fstr_recover_initial_config_to_mesh(hecMESHmpc, coord)

      call hecmw_mpc_tback_eigvec(hecMESH, hecMAT, fstrEIG%iter, fstrEIG%eigvec)
      ! the slave dofs of the MPC elimination take part in the normalization only after the back transformation
      call fstr_eigen_normalize(hecMESH, hecMAT, fstrEIG)
      call fstr_eigen_residual(hecMESHmpc, hecMATmpc, fstrEIG, hecEBC)
    endif
    deallocate(coord)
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

  !> Step whose boundary conditions and contact are in effect in the eigen analysis
  function fstr_eigen_step( fstrSOLID, fstrPARAM ) result(cstep)
    use m_fstr

    implicit none

    type(fstr_solid), intent(in) :: fstrSOLID
    type(fstr_param), intent(in) :: fstrPARAM
    integer(kind=kint) :: cstep

    cstep = 1
    ! fstr_solve_NLGEOM ends after the first step with the temperature read from a result file
    if( fstrPARAM%solution_type == kstSTATICEIGEN .and. fstrSOLID%TEMP_irres <= 0 ) cstep = fstrSOLID%nstep_tot
  end function fstr_eigen_step

  !> Add the stiffness of the contact and !EMBED of the step cstep, in the state at the end of the static analysis, and
  !> set solve_LINEQ_contact up
  subroutine fstr_add_eigen_contact( cstep, hecMESH, hecMAT, fstrSOLID, fstrPARAM )
    use m_fstr
    use mContact
    use fstr_matrix_con_contact
    use m_solve_LINEQ_contact

    implicit none

    integer(kind=kint), intent(in) :: cstep
    type(hecmwST_local_mesh)       :: hecMESH
    type(hecmwST_matrix)           :: hecMAT
    type(fstr_solid)               :: fstrSOLID
    type(fstr_param)               :: fstrPARAM

    call hecmw_mat_clear_external( hecMAT )
    if( fstr_is_contact_active() ) then
      ! the contact damping is not a stiffness
      if( fstrSOLID%n_contacts > 0 ) fstrSOLID%contacts(:)%damp_alpha = 0.0d0
      ! A mode has no direction of slip, so the closed nodes with friction are taken as sticking. Since dunode is 0 here,
      ! the friction force is the multiplier, which the static analysis has left in or on the friction cone, and the
      ! tangent of both is that of sticking.
      call fstr_AddContactStiffness( cstep, fstrPARAM%contact_algo, 1, hecMESH, hecMAT, fstrSOLID )
    endif
    if( associated(hecMAT%lagmat%B_lagrange) ) hecMAT%lagmat%B_lagrange = 0.0d0
    call solve_LINEQ_contact_init( hecMESH, hecMAT, &
      fstr_is_contact_symmetric(fstrPARAM%contact_algo, fstrSOLID, hecMESH) )
  end subroutine fstr_add_eigen_contact

  !> After a linear static analysis, which gave the displacements and the stresses in the infinitesimal strains, sets up
  !> the stiffness of the eigen analysis: with fstrEIG%with_preload it is the tangent of the finite strains at them,
  !> and otherwise that of the undeformed shape without them
  subroutine fstr_set_eigen_preload( fstrSOLID, fstrEIG )
    use m_fstr

    implicit none

    type(fstr_solid)             :: fstrSOLID
    type(fstr_eigen), intent(in) :: fstrEIG

    if( fstrEIG%with_preload ) then
      fstrSOLID%materials(:)%nlgeom_flag = TOTALLAG
    else
      fstrSOLID%unode(:) = 0.0d0
    endif
  end subroutine fstr_set_eigen_preload

  !> Before the static analysis, stops at a contact that the eigen analysis after it does not solve, and warns of the
  !> penalty in its stiffness. The multipliers of the augmented Lagrangian, which correct the static analysis, are not
  !> updated for the modes.
  subroutine fstr_check_eigen_contact( hecMESH, fstrSOLID, fstrPARAM )
    use m_fstr

    implicit none

    type(hecmwST_local_mesh) :: hecMESH
    type(fstr_solid)         :: fstrSOLID
    type(fstr_param)         :: fstrPARAM

    integer(kind=kint) :: i, cstep
    logical :: is_active

    cstep = fstr_eigen_step(fstrSOLID, fstrPARAM)
    is_active = .false.
    do i = 1, fstrSOLID%n_embeds
      if( fstr_isEmbedActive( fstrSOLID, fstrSOLID%embeds(i)%group, cstep ) ) is_active = .true.
    enddo
    do i = 1, fstrSOLID%n_contacts
      if( .not. fstr_isContactActive( fstrSOLID, fstrSOLID%contacts(i)%group, cstep ) ) cycle
      is_active = .true.
      if( fstrSOLID%contacts(i)%fcoeff == 0.0d0 ) cycle
      if( fstrPARAM%contact_algo == kcaALagrange .and. fstrSOLID%contacts(i)%symmetric ) cycle
      ! The stiffness of this friction is unsymmetric, which the Lanczos method cannot treat.
      if( hecMESH%my_rank == 0 ) write(*,'(a)') '### Error: an eigen analysis after a static analysis with '// &
        'friction of contact is not supported yet, except with TYPE=ALAGRANGE and FRICTION_CONE=FROZEN of CONTACT_ALGO'
      call fstr_abort( HECMW_EXIT_INPUT )
    enddo
    if( is_active .and. fstrPARAM%contact_algo == kcaALagrange .and. hecMESH%my_rank == 0 ) &
      write(*,'(a)') ' Warning: the natural frequencies are lower than those with a rigid contact, since the contact of '// &
      'TYPE=ALAGRANGE has a finite stiffness, the penalty. With a penalty per unit area, as in an inp file, the smaller '// &
      'the elements are, the larger the difference is. Give a larger slope of PRESSURE-OVERCLOSURE=LINEAR in an inp '// &
      'file, or a larger NPENALTY of !CONTACT in a cnt file. In an inp file, the slope does not change the stiffness of '// &
      '*TIE and PRESSURE-OVERCLOSURE=TIED. Without LINEAR, TYPE=MORTAR and TYPE=ALAGRANGE of *CONTACT_ALGO, they and '// &
      'HARD are solved by the Lagrange multipliers, which do not lower the frequencies'
  end subroutine fstr_check_eigen_contact
end module m_fstr_solve_eigen
