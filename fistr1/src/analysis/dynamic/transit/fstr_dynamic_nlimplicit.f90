!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> \brief This module contains subroutines for nonlinear implicit dynamic analysis

module fstr_dynamic_nlimplicit
  use m_fstr
  use m_dynamic_output
  use m_fstr_EIG_setMASS
  use m_dynamic_mat_ass_bc_ac
  use m_dynamic_mat_ass_bc
  use m_dynamic_mat_ass_bc_vl
  use m_dynamic_mat_ass_load
  use m_fstr_CreateMatrix_and_DampingForce
  use m_fstr_Update
  use m_fstr_Restart
  use fstr_matrix_con_contact
  use m_fstr_Residual
  use m_fstr_IterationControl
  use mContact
  use m_solve_LINEQ_contact
  use hecmw_ebc_defer
  use m_dynamic_init_variables
  use m_fstr_TimeInc
  use m_fstr_Cutback
  use m_fstr_spring
  use m_fstr_elemact

  !-------- for couple -------
  use m_dynamic_mat_ass_couple
  use m_fstr_rcap_io

  real(kind=kreal), parameter :: PI = 3.14159265358979323846D0

contains

  !> \brief This subroutine provides function of nonlinear implicit dynamic analysis using the Newmark or HHT method.
  !> Standard Lagrange multiplier algorithm for contact analysis is included in this subroutine.
  subroutine FSTR_SOLVE_NLGEOM_DYNAMIC_IMPLICIT_CONTACTSLAG(hecMESH,hecMAT,fstrSOLID,fstrEIG   &
      ,fstrDYNAMIC,fstrPARAM &
      ,fstrCPL,restart_step_num,restart_substep_num,infoCTChange  &
      ,restart_step_count )
    implicit none
    !C-- global variable
    type(hecmwST_local_mesh)             :: hecMESH
    type(hecmwST_matrix)                 :: hecMAT
    type(fstr_eigen)                     :: fstrEIG
    type(fstr_solid)                     :: fstrSOLID
    type(fstr_param)                     :: fstrPARAM
    type(fstr_dynamic)                   :: fstrDYNAMIC
    type(fstr_couple)                    :: fstrCPL !for COUPLE
    type(fstr_info_contactChange)        :: infoCTChange !< fstr_info_contactChange

    !C-- local variable
    integer(kind=kint) :: nnod, ndof, nn
    integer(kind=kint) :: tot_step_print, CBbound
    real(kind=kreal) :: time_1, time_2
    integer(kind=kint) :: sub_step

    integer(kind=kint) :: restart_step_num, restart_substep_num, restart_step_count, tot_step, step_count
    integer(kind=kint) :: ctAlgo
    type(fstr_info_contactChange)        :: infoCTChange_bak

    logical :: is_OutPoint
    integer(kind=kint) :: n_node_global
    logical :: is_mat_symmetric, is_interaction_active

    if(hecMESH%my_rank==0) call fstr_TimeInc_PrintSTATUS_init

    is_interaction_active = ( associated( fstrSOLID%contacts ) .or. associated( fstrSOLID%embeds ) )

    ! sum of n_node among all subdomains (to be used to calc res)
    n_node_global = hecMESH%nn_internal
    call hecmw_allreduce_I1(hecMESH,n_node_global,HECMW_SUM)

    ctAlgo = fstrPARAM%contact_algo

    hecMAT%NDOF=hecMESH%n_dof

    nnod=hecMESH%n_node
    ndof=hecMAT%NDOF
    nn=ndof*ndof

    if( associated( fstrSOLID%contacts ) ) then
      call initialize_contact_output_vectors(fstrSOLID,hecMAT)
      call setup_contact_elesurf_for_area( hecMESH, fstrSOLID )
    endif
    if( fstrSOLID%n_embeds > 0 ) call initialize_embed_vectors(fstrSOLID,hecMAT)

    !!-- initial value
    time_1 = hecmw_Wtime()

    !C-- check parameters
    if(dabs(fstrDYNAMIC%beta) < 1.0e-20) then
      if( hecMESH%my_rank == 0 ) then
        write(*,*) 'stop due to Newmark-beta = 0'
        write(imsg,*) 'stop due to Newmark-beta = 0'
      endif
      call fstr_abort( HECMW_EXIT_MODEL )
    endif

    ! the active elements at time 0 decide the loads of dynamic_init_variables and the initial state.
    ! STEP TIME is measured from time 0 in dynamic analysis, as for the loads (fstr_get_amplitude_dyn)
    if( fstrSOLID%elemact%ELEMACT_egrp_tot > 0 .and. restart_step_num == 1 .and. restart_substep_num == 1 ) &
      &  call fstr_update_elemact_solid( hecMESH, fstrSOLID, 1, 0.d0, 0.d0 )

    call setMASS_transient(fstrSOLID,hecMESH,hecMAT,fstrEIG)
    call fstr_report_lumped_mass_fallback( hecMESH, fstrDYNAMIC )

    hecMAT%Iarray(98) = 1   !Assembly complete
    hecMAT%Iarray(97) = 1   !Need numerical factorization

    !C-- initialize variables
    if( restart_step_num == 1 .and. restart_substep_num == 1 .and. &
      & fstrDYNAMIC%VarInitialize .and. abs(fstrDYNAMIC%ray_m) > 1.0d-15 ) then
      ! dynamic_init_variables solves for the initial values with the lumped mass only
      if( fstrDYNAMIC%idx_mas == kMassConsistent ) then
        if( hecMESH%my_rank == 0 ) then
          write(*,*) 'stop: initial velocity or acceleration with mass-proportional damping'// &
            ' is not available for consistent mass matrix !'
          write(imsg,*) 'stop: initial velocity or acceleration with mass-proportional damping'// &
            ' is not available for consistent mass matrix !'
        endif
        call fstr_abort( HECMW_EXIT_MODEL )
      endif
      call dynamic_init_variables( hecMESH, hecMAT, fstrSOLID, fstrEIG, fstrDYNAMIC, fstrPARAM )
    endif

    !C-- HHT: the force at t_0 is taken to balance the initial acceleration
    if( fstrDYNAMIC%idx_eqa == 2 .and. restart_step_num == 1 .and. restart_substep_num == 1 ) then
      call fstr_calc_mass_product( hecMESH, fstrSOLID, fstrDYNAMIC, fstrDYNAMIC%ACC(:,1), fstrDYNAMIC%HHT_FORCE )
    endif

    !C-- output of initial state
    if( restart_step_num == 1 .and. restart_substep_num == 1 ) then
      fstrDYNAMIC%kineticEnergy = fstr_calc_kinetic_energy( &
        hecMESH, fstrSOLID, fstrDYNAMIC, fstrDYNAMIC%VEL(:,1))
      call fstr_dynamic_Output(1, 0, 0.d0, hecMESH, fstrSOLID, fstrDYNAMIC, fstrPARAM, .true.)
      call dynamic_output_monit(1, 0, 0.d0, hecMESH, fstrDYNAMIC, fstrSOLID)
    endif

    fstrDYNAMIC%VEC3(:) =0.d0
    hecMAT%X(:) =0.d0

    call fstr_save_originalMatrixStructure(hecMAT)
    ! the step loop starts at 1 also on restart: restart_step_num is the step of the run that wrote the restart file
    if( restart_step_num > 1 .or. restart_substep_num > 1 ) then
      call fstr_set_contact_active_restart( 1, fstrSOLID, infoCTChange )
      infoCTChange%contactNode_current = infoCTChange%contactNode_previous
    else
      call fstr_scan_contact_state(restart_step_num, restart_step_num, 0, &
            ctAlgo, hecMESH, fstrSOLID, infoCTChange)
    endif

    if ( fstr_is_contact_active() ) then
      call fstr_mat_con_contact( 1, ctAlgo, hecMAT, fstrSOLID, &
          fstr_is_contact_active())
    endif
    is_mat_symmetric = fstr_is_contact_symmetric(ctAlgo,fstrSOLID,hecMESH)
    ! the contact-inactive phase of the elimination path solves hecMAT itself, whose
    ! symmetric flag (default .true.) is read by the direct solvers
    hecMAT%symmetric = fstr_is_tangent_symmetric(fstrSOLID,hecMESH)
    call solve_LINEQ_contact_init(hecMESH,hecMAT,is_mat_symmetric)

    fstrSOLID%FACTOR = 0.0d0
    call fstr_cutback_init( fstrSOLID )
    call fstr_cutback_save( fstrSOLID, infoCTChange, infoCTChange_bak )
    
    step_count = restart_step_count
    do tot_step=1, fstrSOLID%nstep_tot
      tot_step_print = tot_step+restart_step_num-1
      if(hecMESH%my_rank==0) write(*,*) ''
      if(hecMESH%my_rank==0) write(*,'(a,i5)') ' loading step=',tot_step_print

      sub_step = restart_substep_num
      do while(.true.)
        if (ndof == 4 .and. hecMESH%my_rank==0) write(*,'(a,i5)')"iter: ",sub_step
        ! ----- time history of factor
        call fstr_TimeInc_SetTimeIncrement( fstrSOLID%step_ctrl(tot_step), fstrPARAM, sub_step, fstrSOLID )

        fstrDYNAMIC%t_curr = fstr_get_time()
        fstrDYNAMIC%t_delta = fstr_get_timeinc()

        call fstr_Newton_dynamic_contactSLag(tot_step, hecMESH, hecMAT, fstrSOLID, &
            fstrDYNAMIC, fstrPARAM, fstrCPL, infoCTChange, &
            restart_step_num, sub_step, fstrDYNAMIC%t_curr, fstrDYNAMIC%t_delta)

        ! Time Increment
        if( hecMESH%my_rank == 0 ) call fstr_TimeInc_PrintSTATUS( fstrSOLID%step_ctrl(tot_step), fstrPARAM, &
          &  tot_step_print, sub_step, fstrSOLID )
        if( fstr_cutback_active() ) then

          if( fstrSOLID%CutBack_stat == 0 ) then ! converged
            call fstr_cutback_save( fstrSOLID, infoCTChange, infoCTChange_bak )  ! save analysis state
            call fstr_proceed_time()             ! current time += time increment
            fstrDYNAMIC%t_curr = fstr_get_time()

          else                                   ! not converged
            CBbound = fstrPARAM%ainc(fstrSOLID%step_ctrl(tot_step)%AincParam_id)%CBbound
            if( fstrSOLID%CutBack_stat == CBbound ) then
              if( hecMESH%my_rank == 0 ) then
                write(*,*) 'Number of successive cutback reached max number: ',CBbound
                call fstr_TimeInc_PrintSTATUS_final(.false.)
              endif
              call fstr_abort( HECMW_EXIT_NOCONV )
            endif
            call fstr_cutback_load( fstrSOLID, infoCTChange, infoCTChange_bak )  ! load analysis state
            call fstr_set_contact_active( infoCTChange%active )

            ! restore matrix structure for slagrange contact analysis
            if( is_interaction_active ) then
              call fstr_mat_con_contact( tot_step, fstrPARAM%contact_algo, hecMAT, fstrSOLID, &
                &  fstr_is_contact_active())
              call solve_LINEQ_contact_init(hecMESH, hecMAT, fstr_is_contact_symmetric(ctAlgo, fstrSOLID, hecMESH))
            endif
            if( hecMESH%my_rank == 0 ) write(*,*) '### State has been restored at time =',fstr_get_time()

            !stop if # of substeps reached upper bound.
            if( sub_step == fstrSOLID%step_ctrl(tot_step)%num_substep ) then
              if( hecMESH%my_rank == 0 ) then
                write(*,'(a,i5,a,f6.3)') '### Number of substeps reached max number: at total_step=', &
                  & tot_step_print, '  time=', fstr_get_time()
              endif
              call fstr_abort( HECMW_EXIT_NOCONV )
            endif

            ! output time
            time_2 = hecmw_Wtime()
            if( hecMESH%my_rank==0) write(IMSG,'(a,",",2(I8,","),f10.2)') &
              &  'step, substep, solve (sec) :', tot_step_print, sub_step, time_2 - time_1
            cycle
          endif
        else
          if( fstrSOLID%CutBack_stat > 0 ) then
            if( hecMESH%my_rank == 0 ) call fstr_TimeInc_PrintSTATUS_final(.false.)
            stop HECMW_EXIT_NOCONV
          endif
          call fstr_proceed_time() ! current time += time increment
          fstrDYNAMIC%t_curr = fstr_get_time()
        endif

        step_count = step_count + 1

        ! ----- Result output (include visualize output)
        is_OutPoint = fstr_TimeInc_isTimePoint( fstrSOLID%step_ctrl(tot_step), fstrPARAM ) &
          & .or. fstr_TimeInc_isStepFinished( fstrSOLID%step_ctrl(tot_step) )
        !C-- output new displacement, velocity and acceleration
        call fstr_dynamic_Output(tot_step, step_count, fstrDYNAMIC%t_curr, hecMESH, fstrSOLID, fstrDYNAMIC, fstrPARAM, is_OutPoint)

        !C-- output result of monitoring node
        call dynamic_output_monit(tot_step, sub_step, fstrDYNAMIC%t_curr, hecMESH, fstrDYNAMIC, fstrSOLID)

        !---  Restart info
        if( fstrDYNAMIC%restart_nout > 0 ) then
          if( mod(step_count,fstrDYNAMIC%restart_nout).eq.0 ) then
            call fstr_write_restart_dyna_nl(tot_step,sub_step,hecMESH,fstrSOLID,fstrDYNAMIC,fstrPARAM,&
              .false.,infoCTChange%contactNode_current,step_count)
          endif
        endif

        !if time reached the end time of step, exit loop.
        if( fstr_TimeInc_isStepFinished( fstrSOLID%step_ctrl(tot_step) ) ) exit

        if( sub_step == fstrSOLID%step_ctrl(tot_step)%num_substep ) then
          if( hecMESH%my_rank == 0 ) then
            write(*,'(a,i5,a,f6.3)') '### Number of substeps reached max number: at total_step=', &
              & tot_step_print, '  time=', fstr_get_time()
          endif
          if( hecMESH%my_rank == 0 ) call fstr_TimeInc_PrintSTATUS_final(.false.)
          stop HECMW_EXIT_NOCONV !stop if # of substeps reached upper bound.
        endif

        sub_step = sub_step + 1
      enddo

      !--- Restart at the end of step
      if( fstrDYNAMIC%restart_nout > 0 ) then
        call fstr_write_restart_dyna_nl(tot_step,sub_step,hecMESH,fstrSOLID,fstrDYNAMIC,fstrPARAM,&
          .true.,infoCTChange%contactNode_current,step_count)
      endif

      restart_substep_num = 1
      !C-- end of time step loop
    enddo

    !  message
    if( hecMESH%my_rank == 0 ) then
      call fstr_TimeInc_PrintSTATUS_final(.true.)
      write(IMSG,'("### FSTR_SOLVE_NLGEOM FINISHED!")')
      write(*,'("### FSTR_SOLVE_NLGEOM FINISHED!")')
    endif

  end subroutine FSTR_SOLVE_NLGEOM_DYNAMIC_IMPLICIT_CONTACTSLAG

  subroutine fstr_Newton_dynamic_contactSLag(cstep, hecMESH, hecMAT, fstrSOLID, &
      fstrDYNAMIC, fstrPARAM, fstrCPL, infoCTChange, &
      restart_step_num, istep, t_curr, t_delta)
    implicit none
    !C-- arguments
    integer(kind=kint), intent(in)       :: cstep, restart_step_num, istep
    real(kind=kreal), intent(in)         :: t_curr, t_delta
    type(hecmwST_local_mesh)             :: hecMESH
    type(hecmwST_matrix)                 :: hecMAT
    type(fstr_solid)                     :: fstrSOLID
    type(fstr_dynamic)                   :: fstrDYNAMIC
    type(fstr_param)                     :: fstrPARAM
    type(fstr_couple)                    :: fstrCPL
    type(fstr_info_contactChange)        :: infoCTChange

    !C-- local variables
    type(hecmwST_ebc) :: hecEBC
    integer(kind=kint) :: j
    integer(kind=kint) :: iter
    real(kind=kreal) :: a1, a2, a3, b1, b2, b3, c1, c2
    real(kind=kreal) :: coef(6)
    real(kind=kreal) :: hht_prev, work
    integer(kind=kint) :: count_step, stepcnt
    integer(kind=kint) :: contact_changed_global
    logical :: is_mat_symmetric, is_released
    logical :: is_cycle
    integer(kind=kint) :: ctAlgo, max_iter_contact
    integer(kind=kint) :: nnod, ndof, nn
    real(kind=kreal), allocatable :: coord(:)
    integer(kind=kint) :: iterStatus, nresid
    real(kind=kreal), allocatable :: resid_work(:)
    real(kind=kreal), allocatable :: mass_acc(:)
    type(fstr_convergence_state) :: cnvstat

    fstrSOLID%NRstat_i(:) = 0 ! logging newton iteration(init)

    !C-- initialize local variables
    ctAlgo = fstrPARAM%contact_algo
    max_iter_contact = fstrSOLID%step_ctrl(cstep)%max_contiter
    nnod = hecMESH%n_node
    ndof = hecMAT%NDOF
    nn = ndof*ndof
    allocate(coord(hecMESH%n_node*ndof))
    allocate(resid_work(hecMESH%n_node*ndof + hecMAT%NP*ndof))

    a1 = .5d0/fstrDYNAMIC%beta - 1.d0
    a2 = 1.d0/(fstrDYNAMIC%beta*t_delta)
    a3 = 1.d0/(fstrDYNAMIC%beta*t_delta*t_delta)
    b1 = ( .5d0*fstrDYNAMIC%gamma/fstrDYNAMIC%beta - 1.d0 )*t_delta
    b2 = fstrDYNAMIC%gamma/fstrDYNAMIC%beta - 1.d0
    b3 = fstrDYNAMIC%gamma/(fstrDYNAMIC%beta*t_delta)
    c1 = 1.d0 + fstrDYNAMIC%ray_k*b3
    c2 = a3 + fstrDYNAMIC%ray_m*b3

    coef(1) = a1; coef(2) = a2; coef(3) = a3
    coef(4) = b1; coef(5) = b2; coef(6) = b3

    ! HHT: the equation of motion divided by 1+alpha keeps alpha/(1+alpha) of the force at t_n
    hht_prev = 0.0d0
    if( fstrDYNAMIC%idx_eqa == 2 ) hht_prev = fstrDYNAMIC%alpha/(1.0d0+fstrDYNAMIC%alpha)

    if(hecMESH%my_rank==0) then
      write(*,'(A)')'-------------------------------------------------'
      write(*,'('' time step='',i10,'' time='',1pe13.4e3)') istep,t_curr
    endif

    do j = 1 ,ndof*nnod
      fstrDYNAMIC%VEC1(j) = a1*fstrDYNAMIC%ACC(j,1) + a2*fstrDYNAMIC%VEL(j,1)
      fstrDYNAMIC%VEC2(j) = b1*fstrDYNAMIC%ACC(j,1) + b2*fstrDYNAMIC%VEL(j,1)
    enddo

    call fstr_release_inactive_contact( cstep, hecMESH, fstrSOLID, infoCTChange, is_released )
    if( is_released ) then
      call fstr_mat_con_contact( cstep, ctAlgo, hecMAT, fstrSOLID, fstr_is_contact_active())
      is_mat_symmetric = fstr_is_contact_symmetric(ctAlgo,fstrSOLID,hecMESH)
      call solve_LINEQ_contact_init(hecMESH,hecMAT,is_mat_symmetric)
    endif

    ! ----- active elements at the end of the increment, as for the loads
    if( fstrSOLID%elemact%ELEMACT_egrp_tot > 0 ) then
      call fstr_update_elemact_solid( hecMESH, fstrSOLID, cstep, t_curr+t_delta, 0.d0 )
      fstrSOLID%dunode(:) = 0.d0
      call fstr_UpdateInitialQFORCE( hecMESH, hecMAT, fstrSOLID, fstrPARAM, t_curr, t_delta )
    endif

    count_step = 0
    stepcnt = 0

    !C for couple analysis
    do
      fstrSOLID%dunode(:) =0.d0
      ! call fstr_UpdateEPState( hecMESH, fstrSOLID )
      call fstr_solve_dynamic_nlimplicit_couple_init(fstrPARAM, fstrCPL)

    loopFORcontactAnalysis: do while( .TRUE. )
    count_step = count_step + 1

      ! ----- Inner Iteration
      do iter = 1, fstrSOLID%step_ctrl(cstep)%max_iter
        stepcnt=stepcnt+1
        call fstr_CreateMatrix_and_DampingForce( hecMESH, hecMAT, fstrSOLID, t_curr, t_delta, fstrDYNAMIC, coef )

        call fstr_AddSPRING(cstep, hecMESH, hecMAT, fstrSOLID)

        !C-- mechanical boundary condition
        call dynamic_mat_ass_load (cstep, t_curr+t_delta, hecMESH, hecMAT, fstrSOLID, fstrDYNAMIC, fstrPARAM, iter )
        do j=1, hecMESH%n_node*  hecMESH%n_dof
          hecMAT%B(j) = hecMAT%B(j) - fstrSOLID%QFORCE(j) + fstrSOLID%DFORCE(j)
        enddo
        if( fstrDYNAMIC%idx_eqa == 2 ) then
          do j=1, hecMESH%n_node*  hecMESH%n_dof
            hecMAT%B(j) = hecMAT%B(j) - hht_prev*fstrDYNAMIC%HHT_FORCE(j)
          enddo
        endif

        call fstr_Update_NDForce_spring( cstep, hecMESH, fstrSOLID, hecMAT%B )

        !C for couple analysis
        call fstr_solve_dynamic_nlimplicit_couple_pre(hecMESH, hecMAT, fstrSOLID, &
          & fstrPARAM, fstrDYNAMIC, fstrCPL, restart_step_num, istep)

        ! the force of the first term of an !EQUATION may be on an external node
        call hecmw_update_R( hecMESH, hecMAT%B, hecMESH%n_node, hecMESH%n_dof )
        call fstr_Update_NDForce_MPC( hecMESH, hecMAT%B )

        call hecmw_mat_clear_external( hecMAT )
        call hecmw_mat_clear_b_external( hecMAT )
        if( associated(hecMAT%lagmat%B_lagrange) ) hecMAT%lagmat%B_lagrange = 0.0d0

        if( fstr_is_contact_active() ) then
          call fstr_Update_NDForce_contact(cstep,ctAlgo,hecMESH,hecMAT,fstrSOLID)
          call fstr_AddContactStiffness(cstep,ctAlgo,iter,hecMESH,hecMAT,fstrSOLID)
        endif

        call set_mpc_const_of_correction( hecMESH, fstrSOLID, ndof )

        !C-- geometrical boundary condition
        call hecmw_ebc_init(hecMAT, hecEBC)
        call dynamic_mat_ass_bc   (cstep, hecMESH, hecMAT, fstrSOLID, fstrDYNAMIC, &
          &  fstrPARAM, hecEBC, t_curr+t_delta, stepcnt)
        call dynamic_mat_ass_bc_vl(cstep, hecMESH, hecMAT, fstrSOLID, fstrDYNAMIC, &
          &  fstrPARAM, hecEBC, t_curr+t_delta, stepcnt)
        call dynamic_mat_ass_bc_ac(cstep, hecMESH, hecMAT, fstrSOLID, fstrDYNAMIC, &
          &  fstrPARAM, hecEBC, t_curr+t_delta, stepcnt)
        ! the residual at the constrained DOFs is the reaction; the solver call below
        ! overwrites these entries anyway, so put the prescribed values there for the check
        do j = 1, hecMAT%N*ndof
          if( hecEBC%mark(j) == 0 ) cycle
          hecMAT%B(j) = hecEBC%val(j)
        enddo
        do j = hecMAT%N*ndof+1, hecMAT%NP*ndof
          if( hecEBC%mark(j) == 0 ) cycle
          hecMAT%B(j) = 0.0d0
        enddo
        ! along the constrained local axes: the prescribed value at internal nodes, 0 at external nodes
        call hecmw_ebc_project_local(hecEBC, hecMAT%NP, hecMAT%B)
        call hecmw_ebc_prescribe_local(hecEBC, hecMAT%N, hecMAT%B)

        ! ----- check convergence
        call fstr_assemble_residual_contact(hecMAT, hecMESH, resid_work, nresid)

        call fstr_check_convergence(hecMESH, hecMAT, fstrSOLID, fstrPARAM, &
            ndof, iter, istep, cstep, &
            resid_work, cnvstat, iterStatus)
        if (iterStatus == kitrConverged) then
          call hecmw_ebc_finalize(hecEBC)
          exit
        endif
        if (iterStatus == kitrDiverged .or. iterStatus == kitrFloatingError) then
          call hecmw_ebc_finalize(hecEBC)
          fstrSOLID%NRstat_i(knstCITER) = count_step
          return
        endif

        !   ----  For Parallel Contact with Multi-Partition Domains
        hecMAT%X = 0.0d0
        call fstr_set_current_config_to_mesh(hecMESH,fstrSOLID,coord)
        call solve_LINEQ_contact(hecMESH,hecMAT,hecEBC,1.0D0,fstr_is_contact_active())
        call fstr_recover_initial_config_to_mesh(hecMESH,coord)
        call hecmw_ebc_finalize(hecEBC)
        ! ----- check matrix solver error
        call fstr_check_linear_solver(hecMESH, hecMAT, fstrSOLID, cstep, istep, iterStatus)
        if( iterStatus /= kitrContinue ) then
          fstrSOLID%NRstat_i(knstCITER) = count_step
          return
        endif

        ! ----- update external nodal displacement increments
        call hecmw_update_R (hecMESH, hecMAT%X, hecMAT%NP, hecMAT%NDOF)

        ! ----- update the strain, stress, and internal force
        do j=1,hecMESH%n_node*ndof
          fstrSOLID%dunode(j)  = fstrSOLID%dunode(j)+hecMAT%X(j)
        enddo
        call fstr_UpdateNewton( hecMESH, hecMAT, fstrSOLID, fstrPARAM, t_curr, &
          &   t_delta,iter )

        ! ----- update reaction force at constrained DOFs using converged QFORCE
        call fstr_Update_REACTION_SPC( cstep, hecMESH, fstrSOLID, fstrDYNAMIC )

        ! ----- update the Lagrange multipliers
        ! Done before the nlgeom early-exit so the multipliers are accumulated
        ! even for infinitesimal analysis. Otherwise hecMAT%lagmat%lagrange stays
        ! zero when NONLINEAR is not specified, and the contact output forces
        ! CONT_NFORCE/CONT_FRIC (computed from the multipliers) are always zero
        ! even though contact is enforced. Matches the unconditional update in
        ! the static path (fstr_solve_NonLinear).
        if( fstr_is_contact_active() ) then
          do j=1,hecMAT%lagmat%num_lagrange
            hecMAT%lagmat%lagrange(j) = hecMAT%lagmat%lagrange(j) + hecMAT%lagmat%X_lagrange(j)
          enddo
        endif

        if(.not. fstrPARAM%nlgeom) exit
      enddo

      fstrSOLID%NRstat_i(knstMAXIT) = max(fstrSOLID%NRstat_i(knstMAXIT),iter) ! logging newton iteration(maxtier)
      fstrSOLID%NRstat_i(knstSUMIT) = fstrSOLID%NRstat_i(knstSUMIT) + iter    ! logging newton iteration(sum of iter)

      ! ----- compute CONT_NFORCE/CONT_FRIC for output
      if( fstr_is_contact_active() ) &
        call fstr_calc_contact_output_force(cstep,ctAlgo,hecMESH,hecMAT,fstrSOLID)

      call fstr_scan_contact_state(cstep, istep, count_step, ctAlgo, &
                                   hecMESH, fstrSOLID, infoCTChange)

      is_mat_symmetric = fstr_is_contact_symmetric(ctAlgo,fstrSOLID,hecMESH)
      contact_changed_global=0
      if( fstr_is_contact_conv(infoCTChange,hecMESH) ) then
        exit loopFORcontactAnalysis
      elseif( fstr_is_matrixStructure_changed(infoCTChange) ) then
        call fstr_mat_con_contact( cstep, ctAlgo, hecMAT, fstrSOLID, fstr_is_contact_active())
        contact_changed_global=1
      endif
      call hecmw_allreduce_I1(hecMESH,contact_changed_global,HECMW_MAX)
      if (contact_changed_global > 0) then
        call hecmw_mat_clear_b( hecMAT )
        if( associated(hecMAT%lagmat%B_lagrange) ) hecMAT%lagmat%B_lagrange = 0.0d0
        call solve_LINEQ_contact_init(hecMESH,hecMAT,is_mat_symmetric)
      endif

      if( count_step > max_iter_contact ) exit loopFORcontactAnalysis

      ! ----- check divergence
      if( count_step >= fstrSOLID%step_ctrl(cstep)%max_contiter ) then
        if( hecMESH%my_rank == 0) then
          write(   *,'(a,i5,a,i5)') '     ### Contact failed to Converge  : at total_step=', cstep, '  sub_step=', istep
        end if
        fstrSOLID%NRstat_i(knstCITER) = count_step                              ! logging contact iteration
        fstrSOLID%CutBack_stat = fstrSOLID%CutBack_stat + 1
        fstrSOLID%NRstat_i(knstDRESN) = 3
        return
      end if

    enddo loopFORcontactAnalysis

    fstrSOLID%NRstat_i(knstCITER) = count_step ! logging contact iteration

    !C for couple analysis
      call fstr_solve_dynamic_nlimplicit_couple_post(fstrSOLID, &
        & fstrPARAM, fstrDYNAMIC, fstrCPL, a1, a2, a3, b1, b2, b3, istep, is_cycle)
      if(is_cycle) cycle
      exit
    enddo

    !C-- new displacement, velocity and acceleration
    fstrDYNAMIC%kineticEnergy = 0.0d0
    do j = 1 ,ndof*nnod
      fstrDYNAMIC%ACC (j,2) = -a1*fstrDYNAMIC%ACC(j,1) - a2*fstrDYNAMIC%VEL(j,1) + &
        a3*fstrSOLID%dunode(j)
      fstrDYNAMIC%VEL (j,2) = -b1*fstrDYNAMIC%ACC(j,1) - b2*fstrDYNAMIC%VEL(j,1) + &
        b3*fstrSOLID%dunode(j)
      fstrDYNAMIC%ACC (j,1) = fstrDYNAMIC%ACC (j,2)
      fstrDYNAMIC%VEL (j,1) = fstrDYNAMIC%VEL (j,2)

      fstrSOLID%unode(j)  = fstrSOLID%unode(j)+fstrSOLID%dunode(j)
      fstrDYNAMIC%DISP(j,2) = fstrSOLID%unode(j)
    enddo
    fstrDYNAMIC%kineticEnergy = fstr_calc_kinetic_energy( &
      hecMESH, fstrSOLID, fstrDYNAMIC, fstrDYNAMIC%VEL(:,2))
    if( fstrDYNAMIC%idx_eqa == 2 ) then
      allocate(mass_acc(ndof*nnod))
      call fstr_calc_mass_product( hecMESH, fstrSOLID, fstrDYNAMIC, fstrDYNAMIC%ACC(:,1), mass_acc )
      do j = 1 ,ndof*nnod
        fstrDYNAMIC%HHT_FORCE(j) = (mass_acc(j) + fstrDYNAMIC%alpha*fstrDYNAMIC%HHT_FORCE(j)) &
          /(1.0d0+fstrDYNAMIC%alpha)
      enddo
      deallocate(mass_acc)
    endif

    ! work of the internal force over the increment by the trapezoidal rule; QFORCE_bak is the force at its start
    call hecmw_innerProduct_R( hecMESH, ndof, 0.5d0*(fstrSOLID%QFORCE+fstrSOLID%QFORCE_bak), fstrSOLID%dunode, work )
    fstrDYNAMIC%strainEnergy = fstrDYNAMIC%strainEnergy + work

    call fstr_UpdateState( hecMESH, fstrSOLID, t_delta )
    call fstr_update_contact_TangentForce( cstep, fstrSOLID )
    if( fstrSOLID%n_embeds > 0 ) then
      if( paraContactFlag ) call fstr_setup_parancon_contactvalue(hecMESH,ndof,fstrSOLID%EMBED_NFORCE,1)
      ! the reaction includes EMBED_NFORCE, which is computed after the iterations
      call fstr_Update_REACTION_SPC( cstep, hecMESH, fstrSOLID, fstrDYNAMIC )
    endif

    deallocate(coord)
    deallocate(resid_work)
    fstrSOLID%CutBack_stat = 0
  end subroutine fstr_Newton_dynamic_contactSLag

  !> The linear equations are solved for the correction of the displacement, so the constant of an !EQUATION there is
  !> what the current displacement lacks to satisfy it.
  subroutine set_mpc_const_of_correction( hecMESH, fstrSOLID, ndof )
    implicit none
    type(hecmwST_local_mesh), intent(inout) :: hecMESH
    type(fstr_solid), intent(in)            :: fstrSOLID
    integer(kind=kint), intent(in)          :: ndof
    integer(kind=kint) :: i, j, k, js, je
    real(kind=kreal)   :: const

    do i = 1, fstrSOLID%n_fix_mpc
      if( fstrSOLID%mpc_const(i) == 0.d0 ) cycle
      js = hecMESH%mpc%mpc_index(i-1) + 1
      je = hecMESH%mpc%mpc_index(i)
      if( any( hecMESH%mpc%mpc_dof(js:je) > ndof ) ) cycle
      const = fstrSOLID%mpc_const(i) * hecMESH%mpc%mpc_val(js)
      do j = js, je
        k = ndof*(hecMESH%mpc%mpc_item(j) - 1) + hecMESH%mpc%mpc_dof(j)
        const = const - hecMESH%mpc%mpc_val(j) * (fstrSOLID%unode(k) + fstrSOLID%dunode(k))
      enddo
      hecMESH%mpc%mpc_const(i) = const
    enddo
  end subroutine set_mpc_const_of_correction

  subroutine fstr_solve_dynamic_nlimplicit_couple_init(fstrPARAM, fstrCPL)
    implicit none
    type(fstr_param)         :: fstrPARAM
    type(fstr_couple)        :: fstrCPL
    if( fstrPARAM%fg_couple == 1) then
      if( fstrPARAM%fg_couple_type==1 .or. &
          fstrPARAM%fg_couple_type==3 .or. &
          fstrPARAM%fg_couple_type==5 ) call fstr_rcap_get( fstrCPL )
    endif
  end subroutine fstr_solve_dynamic_nlimplicit_couple_init

  subroutine fstr_solve_dynamic_nlimplicit_couple_pre(hecMESH, hecMAT, fstrSOLID, &
    & fstrPARAM, fstrDYNAMIC, fstrCPL, restart_step_num, i)
    implicit none
    type(hecmwST_local_mesh) :: hecMESH
    type(hecmwST_matrix)     :: hecMAT
    type(fstr_solid)         :: fstrSOLID
    type(fstr_param)         :: fstrPARAM
    type(fstr_dynamic)       :: fstrDYNAMIC
    type(fstr_couple)        :: fstrCPL
    integer(kint) :: kkk0, kkk1, j, kk, i, restart_step_num
    real(kreal) :: bsize

    if( fstrPARAM%fg_couple == 1) then
      if( fstrPARAM%fg_couple_first /= 0 ) then
        bsize = dfloat( i ) / dfloat( fstrPARAM%fg_couple_first )
        if( bsize > 1.0 ) bsize = 1.0
        do kkk0 = 1, fstrCPL%coupled_node_n
          kkk1 = 3 * kkk0
          fstrCPL%trac(kkk1-2) = bsize * fstrCPL%trac(kkk1-2)
          fstrCPL%trac(kkk1-1) = bsize * fstrCPL%trac(kkk1-1)
          fstrCPL%trac(kkk1  ) = bsize * fstrCPL%trac(kkk1  )
        enddo
      endif
      if( fstrPARAM%fg_couple_window > 0 ) then
        j = i - restart_step_num + 1
        kk = fstrDYNAMIC%n_step - restart_step_num + 1
        bsize = 0.5*(1.0-cos(2.0*PI*dfloat(j)/dfloat(kk)))
        do kkk0 = 1, fstrCPL%coupled_node_n
          kkk1 = 3 * kkk0
          fstrCPL%trac(kkk1-2) = bsize * fstrCPL%trac(kkk1-2)
          fstrCPL%trac(kkk1-1) = bsize * fstrCPL%trac(kkk1-1)
          fstrCPL%trac(kkk1  ) = bsize * fstrCPL%trac(kkk1  )
        enddo
      endif
      call dynamic_mat_ass_couple( hecMESH, hecMAT, fstrSOLID, fstrCPL )
    endif
  end subroutine fstr_solve_dynamic_nlimplicit_couple_pre

  subroutine fstr_solve_dynamic_nlimplicit_couple_post(fstrSOLID, &
    & fstrPARAM, fstrDYNAMIC, fstrCPL, a1, a2, a3, b1, b2, b3, i, is_cycle)
    implicit none
    type(fstr_solid)         :: fstrSOLID
    type(fstr_param)         :: fstrPARAM
    type(fstr_dynamic)       :: fstrDYNAMIC
    type(fstr_couple)        :: fstrCPL
    integer(kint) :: kkk0, kkk1, j, i, revocap_flag
    real(kreal) :: a1, a2, a3, b1, b2, b3
    logical :: is_cycle

    is_cycle = .false.

    if( fstrPARAM%fg_couple == 1 ) then
      if( fstrPARAM%fg_couple_type>1 ) then
        do j=1, fstrCPL%coupled_node_n
          if( fstrCPL%dof == 3 ) then
            kkk0 = j*3
            kkk1 = fstrCPL%coupled_node(j)*3

            fstrCPL%disp (kkk0-2) = fstrSOLID%unode(kkk1-2) + fstrSOLID%dunode(kkk1-2)
            fstrCPL%disp (kkk0-1) = fstrSOLID%unode(kkk1-1) + fstrSOLID%dunode(kkk1-1)
            fstrCPL%disp (kkk0  ) = fstrSOLID%unode(kkk1  ) + fstrSOLID%dunode(kkk1  )

            fstrCPL%velo (kkk0-2) = -b1*fstrDYNAMIC%ACC(kkk1-2,1) - b2*fstrDYNAMIC%VEL(kkk1-2,1) + &
              b3*fstrSOLID%dunode(kkk1-2)
            fstrCPL%velo (kkk0-1) = -b1*fstrDYNAMIC%ACC(kkk1-1,1) - b2*fstrDYNAMIC%VEL(kkk1-1,1) + &
              b3*fstrSOLID%dunode(kkk1-1)
            fstrCPL%velo (kkk0  ) = -b1*fstrDYNAMIC%ACC(kkk1,1) - b2*fstrDYNAMIC%VEL(kkk1,1) + &
              b3*fstrSOLID%dunode(kkk1)
            fstrCPL%accel(kkk0-2) = -a1*fstrDYNAMIC%ACC(kkk1-2,1) - a2*fstrDYNAMIC%VEL(kkk1-2,1) + &
              a3*fstrSOLID%dunode(kkk1-2)
            fstrCPL%accel(kkk0-1) = -a1*fstrDYNAMIC%ACC(kkk1-1,1) - a2*fstrDYNAMIC%VEL(kkk1-1,1) + &
              a3*fstrSOLID%dunode(kkk1-1)
            fstrCPL%accel(kkk0  ) = -a1*fstrDYNAMIC%ACC(kkk1,1) - a2*fstrDYNAMIC%VEL(kkk1,1) + &
              a3*fstrSOLID%dunode(kkk1)
          else
            kkk0 = j*2
            kkk1 = fstrCPL%coupled_node(j)*2

            fstrCPL%disp (kkk0-1) = fstrSOLID%unode(kkk1-1) + fstrSOLID%dunode(kkk1-1)
            fstrCPL%disp (kkk0  ) = fstrSOLID%unode(kkk1  ) + fstrSOLID%dunode(kkk1  )

            fstrCPL%velo (kkk0-1) = -b1*fstrDYNAMIC%ACC(kkk1-1,1) - b2*fstrDYNAMIC%VEL(kkk1-1,1) + &
              b3*fstrSOLID%dunode(kkk1-1)
            fstrCPL%velo (kkk0  ) = -b1*fstrDYNAMIC%ACC(kkk1,1) - b2*fstrDYNAMIC%VEL(kkk1,1) + &
              b3*fstrSOLID%dunode(kkk1)
            fstrCPL%accel(kkk0-1) = -a1*fstrDYNAMIC%ACC(kkk1-1,1) - a2*fstrDYNAMIC%VEL(kkk1-1,1) + &
              a3*fstrSOLID%dunode(kkk1-1)
            fstrCPL%accel(kkk0  ) = -a1*fstrDYNAMIC%ACC(kkk1,1) - a2*fstrDYNAMIC%VEL(kkk1,1) + &
              a3*fstrSOLID%dunode(kkk1)
          endif
        enddo
        call fstr_rcap_send( fstrCPL )
      endif

      select case ( fstrPARAM%fg_couple_type )
        case (4)
          call fstr_rcap_get( fstrCPL )
        case (5)
          call fstr_get_convergence( revocap_flag )
          if( revocap_flag==0 ) is_cycle = .true.
        case (6)
          call fstr_get_convergence( revocap_flag )
          if( revocap_flag==0 ) then
            call fstr_rcap_get( fstrCPL )
            is_cycle = .true.
          else
            if( i /= fstrDYNAMIC%n_step ) call fstr_rcap_get( fstrCPL )
          endif
      end select
    endif
  end subroutine fstr_solve_dynamic_nlimplicit_couple_post

end module fstr_dynamic_nlimplicit
