!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> \brief This module contains subroutines for nonlinear explicit dynamic analysis

module fstr_dynamic_nlexplicit
  use m_fstr
  use m_static_lib
  use m_dynamic_output
  use m_fstr_EIG_setMASS
  use m_dynamic_mat_ass_bc_ac
  use m_dynamic_mat_ass_bc
  use m_dynamic_mat_ass_bc_vl
  use m_dynamic_mat_ass_load
  use m_fstr_Update
  use m_fstr_Residual
  use m_fstr_Restart
  use m_dynamic_mat_ass_couple
  use m_fstr_rcap_io
  use mContact
  use m_fstr_contact_elem_common, only: computeTm_Tt
  use m_fstr_TimeInc
  use m_fstr_elemact
  use hecmw_ebc_defer

contains

  !C================================================================C
  !C-- subroutine  fstr_solve_LINEAR_DYNAMIC
  !C================================================================C
  subroutine fstr_solve_dynamic_nlexplicit(hecMESH,hecMAT,fstrSOLID,fstrEIG   &
      ,fstrDYN,fstrPARAM,infoCTChange &
      ,fstrCPL, restrt_step_num, restrt_step_count )
    implicit none
    type(hecmwST_local_mesh)             :: hecMESH
    type(hecmwST_matrix)                 :: hecMAT
    type(fstr_eigen)                     :: fstrEIG
    type(fstr_solid)                     :: fstrSOLID
    type(fstr_param)                     :: fstrPARAM
    type(fstr_dynamic)                   :: fstrDYN
    type(fstr_info_contactChange)        :: infoCTChange !< fstr_info_contactChange
    type(fstr_couple)                    :: fstrCPL !for COUPLE
    type(hecmwST_matrix), pointer :: hecMATmpc
    integer(kind=kint) :: nnod, ndof, nn
    integer(kind=kint) :: ierror
    real(kind=kreal), allocatable :: prevB(:)
    integer(kind=kint) :: restrt_step_num
    integer(kind=kint) :: restrt_step_count
    integer(kind=kint) :: tot_step, sub_step, step_count
    integer(kind=kint) :: out_step, out_substep, out_count
    logical :: is_OutPoint, is_pending

    call hecmw_mpc_mat_init_explicit(hecMESH, hecMAT, hecMATmpc)

    hecMAT%NDOF=hecMESH%n_dof
    nnod=hecMESH%n_node
    ndof=hecMAT%NDOF
    nn=ndof*ndof

    if( fstrPARAM%fg_couple == 1) then
      if( fstrPARAM%fg_couple_type==5 .or. &
          fstrPARAM%fg_couple_type==6 ) then
        allocate( prevB(hecMAT%NP*ndof)      ,stat=ierror )
        prevB = 0.0d0
        if( ierror /= 0 ) then
          write(idbg,*) 'stop due to allocation error <fstr_solve_dynamic_nlexplicit, prevB>'
          write(idbg,*) '  rank = ', hecMESH%my_rank,'  ierror = ',ierror
          call flush(idbg)
          call hecmw_abort( hecmw_comm_get_comm())
        endif
      endif
    endif

    fstrSOLID%dunode(:) =0.d0

    ! the active elements at time 0 decide the mass
    if( restrt_step_count == 0 .and. fstrSOLID%elemact%ELEMACT_egrp_tot > 0 ) &
      &  call fstr_update_elemact_solid( hecMESH, fstrSOLID, 1, 0.d0, 0.d0 )

    ! VEC1 is built from this t_delta, so t_delta is kept in all the increments
    fstrDYN%t_delta = fstrSOLID%step_ctrl(1)%initdt
    call fstr_prepare_dynamic_explicit( hecMESH, hecMAT, hecMATmpc, fstrSOLID, fstrEIG, fstrDYN, &
      & ndof, nnod, restrt_step_count )

    if( associated( fstrSOLID%contacts ) )  then
      if( ndof /= 3 ) then
        if( hecMESH%my_rank == 0 ) write(*,*) 'Explicit contact analysis requires three displacement DOFs per node'
        call hecmw_abort(hecmw_comm_get_comm())
      endif
      call initialize_contact_output_vectors(fstrSOLID,hecMAT)
      call setup_contact_elesurf_for_area( hecMESH, fstrSOLID )
      if( restrt_step_count == 0 ) then
        call forward_increment_Lagrange(1,ndof,fstrDYN%VEC1,hecMESH,fstrSOLID,infoCTChange,&
          & fstrSOLID%ddunode,.true.)
      else
        ! The first increment goes on from the contact state of the restart file, as the increment
        ! of a calculation without restart does: one more correction here would change that state.
        infoCTChange%contactNode_current = infoCTChange%contactNode_previous
      endif
    endif

    if( restrt_step_count == 0 ) then
      ! ----- kinetic energy of the initial velocity
      call hecmw_innerProduct_R( hecMESH, ndof, fstrEIG%mass*fstrDYN%VEL(:,1), fstrDYN%VEL(:,1), fstrDYN%kineticEnergy )
      fstrDYN%kineticEnergy = 0.5d0*fstrDYN%kineticEnergy
      call fstr_dynamic_Output(1, 0, 0.d0, hecMESH, fstrSOLID, fstrDYN, fstrPARAM, .true.)
      call dynamic_output_monit(1, 0, 0.d0, hecMESH, fstrDYN, fstrSOLID)
    end if

    ! The central difference velocity and acceleration of a time need the displacement of the next
    ! time. So the results of the time an increment reaches are written in the next increment, once
    ! fstr_predict_dynamic_explicit has given them and before fstr_update_dynamic_explicit leaves
    ! that time. Those of the last time of a step are written by fstr_output_last_dynamic_explicit.
    is_pending = .false.

    step_count = restrt_step_count
    do tot_step = 1, fstrSOLID%nstep_tot
      if(hecMESH%my_rank==0) write(*,'(a,i5)') ' loading step=',tot_step

      sub_step = restrt_step_num
      do while(.true.)
        call fstr_TimeInc_SetTimeIncrement( fstrSOLID%step_ctrl(tot_step), fstrPARAM, sub_step, fstrSOLID )

        fstrDYN%t_curr = fstr_get_time()

        step_count = step_count + 1

        call fstr_predict_dynamic_explicit( tot_step, sub_step, &
            hecMESH, hecMAT, hecMATmpc, fstrSOLID, fstrEIG, fstrDYN, fstrPARAM, &
            fstrCPL, infoCTChange, &
            restrt_step_num, ndof, nnod, prevB, &
            fstr_TimeInc_isStepFinished( fstrSOLID%step_ctrl(tot_step) ), .true. )

        if( is_pending ) call fstr_output_dynamic_explicit( out_step, out_substep, out_count, is_OutPoint, &
            hecMESH, fstrSOLID, fstrDYN, fstrPARAM )

        call fstr_update_dynamic_explicit( tot_step, hecMESH, hecMAT, fstrSOLID, fstrDYN, fstrPARAM, ndof, nnod )

        ! ----- Result output (include visualize output)
        ! Evaluate isTimePoint before time advance, then OR with isStepFinished after
        is_OutPoint = fstr_TimeInc_isTimePoint( fstrSOLID%step_ctrl(tot_step), fstrPARAM )

        call fstr_proceed_time()
        fstrDYN%t_curr = fstr_get_time()

        ! isStepFinished must be evaluated after fstr_proceed_time
        is_OutPoint = is_OutPoint .or. fstr_TimeInc_isStepFinished( fstrSOLID%step_ctrl(tot_step) )

        is_pending = .true.
        out_step = tot_step
        out_substep = sub_step
        out_count = step_count

        ! ----- Restart info
        ! The file must hold the time of its state, the end of the increment: a restart starts the
        ! next increment from the time in the file.
        if( fstrDYN%restart_nout > 0 ) then
          if ( mod(step_count,fstrDYN%restart_nout).eq.0 ) then
            call fstr_write_restart_dyna_nl(tot_step,sub_step,hecMESH,fstrSOLID,fstrDYN,fstrPARAM,&
              .false.,infoCTChange%contactNode_current,step_count)
          end if
        end if

        if( fstr_TimeInc_isStepFinished( fstrSOLID%step_ctrl(tot_step) ) ) exit

        if( sub_step == fstrSOLID%step_ctrl(tot_step)%num_substep ) then
          call fstr_output_last_dynamic_explicit( tot_step, sub_step, step_count, is_OutPoint, &
              hecMESH, hecMAT, hecMATmpc, fstrSOLID, fstrEIG, fstrDYN, fstrPARAM, &
              fstrCPL, infoCTChange, &
              restrt_step_num, ndof, nnod, prevB )
          if( hecMESH%my_rank == 0 ) then
            write(*,'(a,i5,a,f6.3)') '### Number of substeps reached max number: at total_step=', &
              & tot_step, '  time=', fstr_get_time()
          endif
          call fstr_abort( HECMW_EXIT_NOCONV )
        endif

        sub_step = sub_step + 1
      enddo

      if( fstrDYN%restart_nout > 0 ) then
        call fstr_write_restart_dyna_nl(tot_step,sub_step,hecMESH,fstrSOLID,fstrDYN,fstrPARAM,&
          .true.,infoCTChange%contactNode_current,step_count)
      end if

      ! after the restart file, which must hold the state before the prediction of this output
      call fstr_output_last_dynamic_explicit( tot_step, sub_step, step_count, is_OutPoint, &
          hecMESH, hecMAT, hecMATmpc, fstrSOLID, fstrEIG, fstrDYN, fstrPARAM, &
          fstrCPL, infoCTChange, &
          restrt_step_num, ndof, nnod, prevB )
      is_pending = .false.
      restrt_step_num = 1
    enddo

    if( fstrPARAM%fg_couple == 1) then
      if( fstrPARAM%fg_couple_type==5 .or. &
          fstrPARAM%fg_couple_type==6 ) then
        deallocate( prevB      ,stat=ierror )
        if( ierror /= 0 ) then
          write(idbg,*) 'stop due to deallocation error <fstr_solve_dynamic_nlexplicit, prevB>'
          write(idbg,*) '  rank = ', hecMESH%my_rank,'  ierror = ',ierror
          call flush(idbg)
          call hecmw_abort( hecmw_comm_get_comm())
        endif
      endif
    endif

    call hecmw_mpc_mat_finalize_explicit(hecMESH, hecMAT, hecMATmpc)

  end subroutine fstr_solve_dynamic_nlexplicit

  !> \brief Prepare initial state for explicit dynamic analysis (central difference).
  !!
  !! Computes the diagonal effective mass VEC1 = (1/dt^2 + ray_m/(2*dt)) * mass
  !! and the virtual past displacements DISP(:,3) = u(-dt), DISP(:,2) = u(-2*dt)
  !! used to start the central-difference scheme. All scheme-specific
  !! coefficients are local to this subroutine.
  subroutine fstr_prepare_dynamic_explicit( hecMESH, hecMAT, hecMATmpc, fstrSOLID, fstrEIG, fstrDYN, &
      ndof, nnod, restrt_step_count )
    implicit none
    type(hecmwST_local_mesh), intent(inout) :: hecMESH
    type(hecmwST_matrix), intent(inout)     :: hecMAT
    type(hecmwST_matrix), pointer, intent(inout) :: hecMATmpc
    type(fstr_solid), intent(inout)         :: fstrSOLID
    type(fstr_eigen), intent(inout)         :: fstrEIG
    type(fstr_dynamic), intent(inout)       :: fstrDYN
    integer(kind=kint), intent(in)          :: ndof
    integer(kind=kint), intent(in)          :: nnod
    integer(kind=kint), intent(in)          :: restrt_step_count

    integer(kind=kint) :: j
    real(kind=kreal)   :: a1, a2

    a1 = 1.d0/fstrDYN%t_delta**2
    a2 = 1.d0/(2.d0*fstrDYN%t_delta)

    call fstr_set_explicit_mass( hecMESH, hecMAT, hecMATmpc, fstrSOLID, fstrEIG, fstrDYN, ndof, nnod )

    !C-- virtual past displacements for central-difference startup
    if( restrt_step_count == 0 ) then
      do j = 1 ,ndof*nnod
        fstrDYN%DISP(j,3) = fstrDYN%DISP(j,1) - fstrDYN%VEL (j,1)/(2.d0*a2)  + fstrDYN%ACC (j,1)/ (2.d0*a1)
        fstrDYN%DISP(j,2) = fstrDYN%DISP(j,1) - fstrDYN%VEL (j,1)/ a2 + fstrDYN%ACC (j,1)/ (2.d0*a1) * 4.d0
      end do
    endif

  end subroutine fstr_prepare_dynamic_explicit

  !> Set the lumped mass and VEC1 of the present active elements
  subroutine fstr_set_explicit_mass( hecMESH, hecMAT, hecMATmpc, fstrSOLID, fstrEIG, fstrDYN, ndof, nnod )
    implicit none
    type(hecmwST_local_mesh), intent(inout) :: hecMESH
    type(hecmwST_matrix), intent(inout)     :: hecMAT
    type(hecmwST_matrix), pointer, intent(inout) :: hecMATmpc
    type(fstr_solid), intent(inout)         :: fstrSOLID
    type(fstr_eigen), intent(inout)         :: fstrEIG
    type(fstr_dynamic), intent(inout)       :: fstrDYN
    integer(kind=kint), intent(in)          :: ndof
    integer(kind=kint), intent(in)          :: nnod

    integer(kind=kint), allocatable :: mark(:)
    real(kind=kreal), allocatable :: free_dof(:), free_in_step(:)
    integer(kind=kint) :: j, istep, ig0, ig, ik, in
    real(kind=kreal)   :: a1, a2

    a1 = 1.d0/fstrDYN%t_delta**2
    a2 = 1.d0/(2.d0*fstrDYN%t_delta)

    call setMASS_transient(fstrSOLID,hecMESH,hecMAT,fstrEIG)
    call hecmw_mpc_trans_mass(hecMESH, hecMAT, hecMATmpc, fstrEIG%mass)

    allocate(mark(hecMAT%NP * hecMAT%NDOF))
    call hecmw_mpc_mark_slave(hecMESH, hecMAT, mark)

    ! the boundary conditions give the displacement as B = u*VEC1, which needs no mass,
    ! but VEC1 is not built at each step, so a DOF without mass must be constrained in all the steps
    allocate(free_dof(hecMAT%NP * hecMAT%NDOF), free_in_step(hecMAT%NP * hecMAT%NDOF))
    free_dof(:) = 0.d0
    do istep = 1, fstrSOLID%nstep_tot
      free_in_step(:) = 1.d0
      call mask_explicit_contact_constraints(istep, ndof, hecMESH, fstrSOLID, free_in_step)
      free_dof(:) = max(free_dof(:), free_in_step(:))
    enddo

    do j = 1 ,ndof*nnod
      fstrDYN%VEC1(j) = (a1 + a2 *fstrDYN%ray_m) * fstrEIG%mass(j)
      if(mark(j) == 1) fstrDYN%VEC1(j) = 1.d0
      if(dabs(fstrDYN%VEC1(j)) < 1.0e-20 .and. free_dof(j) == 0.d0) fstrDYN%VEC1(j) = 1.d0
      if(dabs(fstrDYN%VEC1(j)) < 1.0e-20) call explicit_massless_dof_err_stop(hecMESH, ndof, j)
    end do

    deallocate(mark, free_dof, free_in_step)

    ! A boundary condition in local axes is imposed with VEC1 of the node as one number
    ! (dynamic_explicit_ass_bc), and the contact correction works on the global DOFs.
    if( fstrSOLID%TRANSFORM_ngrp_tot > 0 ) then
      do ig0 = 1, fstrSOLID%BOUNDARY_ngrp_tot
        if( fstrSOLID%BOUNDARY_ngrp_rotID(ig0) > 0 ) cycle
        ig = fstrSOLID%BOUNDARY_ngrp_ID(ig0)
        do ik = hecMESH%node_group%grp_index(ig-1) + 1, hecMESH%node_group%grp_index(ig)
          in = hecMESH%node_group%grp_item(ik)
          if( fstrSOLID%node_frame(in) == 0 ) cycle
          if( associated( fstrSOLID%contacts ) ) then
            write(*,'(a)') '### Error: boundary conditions in local axes (!TRANSFORM) are not supported' // &
              ' in explicit dynamic analysis with contact'
            call hecmw_abort( hecmw_comm_get_comm() )
          endif
          if( maxval(abs(fstrDYN%VEC1(ndof*in-2:ndof*in) - fstrDYN%VEC1(ndof*in-2))) > &
            & 1.d-12*abs(fstrDYN%VEC1(ndof*in-2)) ) then
            write(*,'(a,i0,a)') '### Error: node ', hecMESH%global_node_ID(in), ' has a boundary condition in' // &
              ' local axes, but its lumped mass differs among the three directions; this is not supported' // &
              ' in explicit dynamic analysis'
            call hecmw_abort( hecmw_comm_get_comm() )
          endif
        enddo
      enddo
    endif

  end subroutine fstr_set_explicit_mass

  !> Stop at the DOF j without mass, told as the node and the DOF of the input
  subroutine explicit_massless_dof_err_stop( hecMESH, ndof, j )
    use hecmw_setup_util, only : get_grp_id
    implicit none
    type(hecmwST_local_mesh), intent(in) :: hecMESH
    integer(kind=kint), intent(in)       :: ndof, j
    integer(kind=kint) :: inode, idof, icel, is, nn, k, ig
    logical :: is_rot, in_mesh
    character(len=HECMW_MSG_LEN) :: msg
    character(len=*), parameter :: ROT_NO_MASS = ' The rotation about the normal of 731, 741 and 743 shells and'// &
      ' all the rotations of 731 and 741 with solid elements have no mass'

    inode = (j-1)/ndof+1
    idof = mod(j-1,ndof)+1
    is_rot = idof > 3
    ! dof 1-3 of a dummy node of 641/761/781 is a rotation; the generated dummy nodes are not in ALL,
    ! and are told as dof 4-6 of their paired nodes, as fstr_convert_rotation_dof moves them
    in_mesh = .false.
    ig = get_grp_id( hecMESH, 'node_grp', 'ALL' )
    if( ig > 0 ) in_mesh = any( hecMESH%node_group%grp_item( &
      & hecMESH%node_group%grp_index(ig-1)+1:hecMESH%node_group%grp_index(ig) ) == inode )
    find_pair: do icel = 1, hecMESH%n_elem
      if( .not. hecmw_is_etype_33struct(hecMESH%elem_type(icel)) ) cycle
      nn = hecmw_get_max_node(hecMESH%elem_type(icel))/2
      is = hecMESH%elem_node_index(icel-1)
      do k = 1, nn
        if( hecMESH%elem_node_item(is+nn+k) /= inode ) cycle
        is_rot = .true.
        if( .not. in_mesh ) then
          inode = hecMESH%elem_node_item(is+k)
          idof = idof + 3
        endif
        exit find_pair
      enddo
    enddo find_pair
    write(msg,'(a,i0,a,i0)') '###ERROR### : Explicit dynamic analysis requires a mass at each DOF that is not '// &
      'constrained in all the steps: node ', hecMESH%global_node_ID(inode), ', DOF ', idof
    write(*,'(a)') trim(msg)
    if( is_rot ) write(*,'(a)') ROT_NO_MASS
    if( hecMESH%my_rank == 0 ) then
      write(imsg,'(a)') trim(msg)
      if( is_rot ) write(imsg,'(a)') ROT_NO_MASS
    end if
    call fstr_abort( HECMW_EXIT_MODEL )
  end subroutine explicit_massless_dof_err_stop

  !> \brief Write the results of the time the last increment reached
  !!
  !! Called after fstr_predict_dynamic_explicit, which gives the velocity, the acceleration and the
  !! kinetic energy of that time, the current time. The numbers are those of the increment that reached it.
  subroutine fstr_output_dynamic_explicit( cstep, istep, step_count, is_OutPoint, hecMESH, fstrSOLID, fstrDYN, fstrPARAM )
    implicit none
    integer(kind=kint), intent(in)       :: cstep        !< loading step of the increment
    integer(kind=kint), intent(in)       :: istep        !< sub-step of the increment
    integer(kind=kint), intent(in)       :: step_count   !< total count of the increments
    logical, intent(in)                  :: is_OutPoint  !< if true, result will be output regardless of step_count
    type(hecmwST_local_mesh), intent(in) :: hecMESH
    type(fstr_solid), intent(inout)      :: fstrSOLID
    type(fstr_dynamic), intent(inout)    :: fstrDYN
    type(fstr_param), intent(in)         :: fstrPARAM

    !C-- output displacement, velocity and acceleration
    call fstr_dynamic_Output(cstep, step_count, fstrDYN%t_curr, hecMESH, fstrSOLID, fstrDYN, fstrPARAM, is_OutPoint)

    !C-- output result of monitoring node
    call dynamic_output_monit(cstep, istep, fstrDYN%t_curr, hecMESH, fstrDYN, fstrSOLID)

  end subroutine fstr_output_dynamic_explicit

  !> \brief Write the results of the last time of a step, or of a calculation that stops in a step
  !!
  !! No increment of the step follows to give the velocity and the acceleration of that time, so one
  !! more prediction gives them, with the conditions of the step: they do not depend on the next
  !! step, and a calculation restarted from the end of a step writes the same results as the one
  !! that goes through. The contact state and the displacement increment are put back, so that the
  !! next step starts from what the last increment left, as a restarted calculation does.
  subroutine fstr_output_last_dynamic_explicit( cstep, istep, step_count, is_OutPoint, &
      hecMESH, hecMAT, hecMATmpc, fstrSOLID, fstrEIG, fstrDYN, fstrPARAM, &
      fstrCPL, infoCTChange, &
      restrt_step_num, ndof, nnod, prevB )
    implicit none
    integer(kind=kint), intent(in)               :: cstep           !< loading step of the last increment
    integer(kind=kint), intent(in)               :: istep           !< sub-step of the last increment
    integer(kind=kint), intent(in)               :: step_count      !< total count of the increments
    logical, intent(in)                          :: is_OutPoint     !< if true, result will be output regardless of step_count
    type(hecmwST_local_mesh), intent(inout)      :: hecMESH
    type(hecmwST_matrix), intent(inout)          :: hecMAT
    type(hecmwST_matrix), pointer, intent(inout) :: hecMATmpc
    type(fstr_solid), intent(inout)              :: fstrSOLID
    type(fstr_eigen), intent(inout)              :: fstrEIG
    type(fstr_dynamic), intent(inout)            :: fstrDYN
    type(fstr_param), intent(inout)              :: fstrPARAM
    type(fstr_couple), intent(inout)             :: fstrCPL
    type(fstr_info_contactChange), intent(inout) :: infoCTChange
    integer(kind=kint), intent(in)               :: restrt_step_num
    integer(kind=kint), intent(in)               :: ndof
    integer(kind=kint), intent(in)               :: nnod
    real(kind=kreal), allocatable, intent(inout) :: prevB(:)

    integer(kind=kint)               :: i, n, ns
    type(tContactState), allocatable :: states(:)
    type(fstr_info_contactChange)    :: infoCTChange_bak
    real(kind=kreal), allocatable    :: dunode(:)

    allocate( dunode(size(fstrSOLID%dunode)) )
    dunode(:) = fstrSOLID%dunode(:)
    if( associated( fstrSOLID%contacts ) ) then
      n = 0
      do i = 1, fstrSOLID%n_contacts
        n = n + size(fstrSOLID%contacts(i)%states)
      enddo
      allocate( states(n) )
      n = 0
      do i = 1, fstrSOLID%n_contacts
        ns = size(fstrSOLID%contacts(i)%states)
        states(n+1:n+ns) = fstrSOLID%contacts(i)%states(:)
        n = n + ns
      enddo
      infoCTChange_bak = infoCTChange
    endif

    call fstr_predict_dynamic_explicit( cstep, istep, &
        hecMESH, hecMAT, hecMATmpc, fstrSOLID, fstrEIG, fstrDYN, fstrPARAM, &
        fstrCPL, infoCTChange, &
        restrt_step_num, ndof, nnod, prevB, .true., .false. )
    call fstr_output_dynamic_explicit( cstep, istep, step_count, is_OutPoint, hecMESH, fstrSOLID, fstrDYN, fstrPARAM )

    fstrSOLID%dunode(:) = dunode(:)
    if( associated( fstrSOLID%contacts ) ) then
      n = 0
      do i = 1, fstrSOLID%n_contacts
        ns = size(fstrSOLID%contacts(i)%states)
        fstrSOLID%contacts(i)%states(:) = states(n+1:n+ns)
        n = n + ns
      enddo
      infoCTChange = infoCTChange_bak
    endif

  end subroutine fstr_output_last_dynamic_explicit

  !> \brief Predict the displacement of the next time of explicit dynamic analysis
  !!
  !! Leaves it in hecMAT%X for fstr_update_dynamic_explicit, and sets the central difference velocity
  !! and acceleration and the kinetic energy of the current time. The state stays that of the current time.
  subroutine fstr_predict_dynamic_explicit( cstep, istep, &
      hecMESH, hecMAT, hecMATmpc, fstrSOLID, fstrEIG, fstrDYN, fstrPARAM, &
      fstrCPL, infoCTChange, &
      restrt_step_num, ndof, nnod, prevB, &
      is_last_step, is_coupled )
    implicit none
    integer(kind=kint), intent(in)               :: cstep           !< current loading step
    integer(kind=kint), intent(in)               :: istep           !< current sub-step (time step index)
    type(hecmwST_local_mesh), intent(inout)      :: hecMESH
    type(hecmwST_matrix), intent(inout)          :: hecMAT
    type(hecmwST_matrix), pointer, intent(inout) :: hecMATmpc
    type(fstr_solid), intent(inout)              :: fstrSOLID
    type(fstr_eigen), intent(inout)              :: fstrEIG
    type(fstr_dynamic), intent(inout)            :: fstrDYN
    type(fstr_param), intent(inout)              :: fstrPARAM
    type(fstr_couple), intent(inout)             :: fstrCPL
    type(fstr_info_contactChange), intent(inout) :: infoCTChange
    integer(kind=kint), intent(in)               :: restrt_step_num
    integer(kind=kint), intent(in)               :: ndof
    integer(kind=kint), intent(in)               :: nnod
    real(kind=kreal), allocatable, intent(inout) :: prevB(:)
    logical, intent(in)                          :: is_last_step
    !> false for a prediction that no update follows: the tractions held are applied, without exchange
    logical, intent(in)                          :: is_coupled

    integer(kind=kint) :: j, kk, kkk0, kkk1
    integer(kind=kint) :: revocap_flag
    real(kind=kreal)   :: bsize
    real(kind=kreal), parameter :: PI = 3.14159265358979323846D0
    real(kind=kreal)   :: a1, a2
    real(kind=kreal)   :: b1, b2, b3, a3
    real(kind=kreal)   :: xmax
    logical            :: is_changed

    !C-- central-difference coefficients (depend only on dt)
    a1 = 1.d0/fstrDYN%t_delta**2
    a2 = 1.d0/(2.d0*fstrDYN%t_delta)
    !C-- coupling-only coefficients (kept zero for central difference)
    a3 = 0.d0
    b1 = 0.d0; b2 = 0.d0; b3 = 0.d0

    !C-- active elements at the time of the loads (fstr_get_amplitude_dyn)
    if( fstrSOLID%elemact%ELEMACT_egrp_tot > 0 ) then
      call fstr_update_elemact_solid( hecMESH, fstrSOLID, cstep, fstrDYN%t_curr, 0.d0, is_changed )
      if( is_changed ) then
        call fstr_set_explicit_mass( hecMESH, hecMAT, hecMATmpc, fstrSOLID, fstrEIG, fstrDYN, ndof, nnod )
        fstrSOLID%dunode(:) = 0.d0
        call fstr_UpdateInitialQFORCE( hecMESH, hecMAT, fstrSOLID, fstrPARAM, fstrDYN%t_curr, fstrDYN%t_delta )
      endif
    endif

    !C-- mechanical boundary condition
    call dynamic_mat_ass_load (cstep, fstrDYN%t_curr, hecMESH, hecMAT, fstrSOLID, fstrDYN, fstrPARAM)
    call hecmw_update_R(hecMESH, hecMAT%B, hecMESH%n_node, hecMESH%n_dof)
    do j=1, hecMESH%n_node*  hecMESH%n_dof
      hecMAT%B(j)=hecMAT%B(j)-fstrSOLID%QFORCE(j)
    end do

    !C ********************************************************************************
    !C for couple analysis
    if( fstrPARAM%fg_couple == 1 ) then
      if( fstrPARAM%fg_couple_type==5 .or. &
          fstrPARAM%fg_couple_type==6 ) then
        do j = 1, hecMAT%NP * ndof
          prevB(j) = hecMAT%B(j)
        enddo
      endif
    endif
    do
      if( fstrPARAM%fg_couple == 1 .and. .not. is_coupled ) then
        call dynamic_mat_ass_couple( hecMESH, hecMAT, fstrSOLID, fstrCPL )
      else if( fstrPARAM%fg_couple == 1 ) then
        if( fstrPARAM%fg_couple_type==1 .or. &
          fstrPARAM%fg_couple_type==3 .or. &
          fstrPARAM%fg_couple_type==5 ) call fstr_rcap_get( fstrCPL )
        if( fstrPARAM%fg_couple_first /= 0 ) then
          bsize = dfloat( istep ) / dfloat( fstrPARAM%fg_couple_first )
          if( bsize > 1.0 ) bsize = 1.0
          do kkk0 = 1, fstrCPL%coupled_node_n
            kkk1 = 3 * kkk0
            fstrCPL%trac(kkk1-2) = bsize * fstrCPL%trac(kkk1-2)
            fstrCPL%trac(kkk1-1) = bsize * fstrCPL%trac(kkk1-1)
            fstrCPL%trac(kkk1  ) = bsize * fstrCPL%trac(kkk1  )
          enddo
        endif
        if( fstrPARAM%fg_couple_window > 0 ) then
          j = istep - restrt_step_num + 1
          kk = fstrDYN%n_step - restrt_step_num + 1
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
      !C ********************************************************************************

      call hecmw_mpc_trans_rhs(hecMESH, hecMAT, hecMATmpc)

      do j = 1 ,ndof*nnod
        hecMATmpc%B(j) = hecMATmpc%B(j) + 2.d0*a1* fstrEIG%mass(j) * fstrDYN%DISP(j,1)  &
          + (- a1 + a2 * fstrDYN%ray_m) * fstrEIG%mass(j) * fstrDYN%DISP(j,3)
      end do

      !C
      !C-- geometrical boundary condition
      ! The displacement condition gives the displacement this increment solves for, at the end of the
      ! increment. The velocity and acceleration conditions give the central difference velocity and
      ! acceleration, at the time of the loads.

      call dynamic_explicit_ass_bc(cstep, hecMESH, hecMATmpc, fstrSOLID, fstrDYN, fstrDYN%t_curr+fstrDYN%t_delta)
      call dynamic_explicit_ass_vl(cstep, hecMESH, hecMATmpc, fstrSOLID, fstrDYN, fstrDYN%t_curr)
      call dynamic_explicit_ass_ac(cstep, hecMESH, hecMATmpc, fstrSOLID, fstrDYN, fstrDYN%t_curr)
      call move_explicit_bc_of_mpc_slave(cstep, hecMESH, hecMATmpc, fstrSOLID, fstrDYN%VEC1)

      ! Finish the calculation
      xmax = 0.d0
      do j = 1 ,ndof*nnod
        hecMATmpc%X(j) = hecMATmpc%B(j) / fstrDYN%VEC1(j)
        if(dabs(hecMATmpc%X(j)) > xmax) xmax = dabs(hecMATmpc%X(j))
      end do
      ! The processes must agree on the divergence and stop together: one that stops alone leaves
      ! the rank 0 no time to write the message, and the others none to flush their files.
      call hecmw_allreduce_R1(hecMESH, xmax, hecmw_max)
      if(xmax > 1.0d+5) then
        if( hecMESH%my_rank == 0 ) then
          print *, 'Displacement increment too large, please adjust your step size!',istep,xmax
          write(imsg,*) 'Displacement increment too large, please adjust your step size!',istep,xmax
        end if
        call fstr_abort( HECMW_EXIT_NOCONV )
      end if
      call hecmw_mpc_tback_sol(hecMESH, hecMAT, hecMATmpc)

      !C *****************************************************
      !C for couple analysis
      if( fstrPARAM%fg_couple == 1 .and. is_coupled ) then
        if( fstrPARAM%fg_couple_type>1 ) then
          do j=1, fstrCPL%coupled_node_n
            if( fstrCPL%dof == 3 ) then
              kkk0 = j*3
              kkk1 = fstrCPL%coupled_node(j)*3

              fstrCPL%disp (kkk0-2) = hecMAT%X(kkk1-2)
              fstrCPL%disp (kkk0-1) = hecMAT%X(kkk1-1)
              fstrCPL%disp (kkk0  ) = hecMAT%X(kkk1  )

              fstrCPL%velo (kkk0-2) = -b1*fstrDYN%ACC(kkk1-2,1) - b2*fstrDYN%VEL(kkk1-2,1) + &
                b3*( hecMAT%X(kkk1-2) - fstrDYN%DISP(kkk1-2,1) )
              fstrCPL%velo (kkk0-1) = -b1*fstrDYN%ACC(kkk1-1,1) - b2*fstrDYN%VEL(kkk1-1,1) + &
                b3*( hecMAT%X(kkk1-1) - fstrDYN%DISP(kkk1-1,1) )
              fstrCPL%velo (kkk0  ) = -b1*fstrDYN%ACC(kkk1,1) - b2*fstrDYN%VEL(kkk1,1) + &
                b3*( hecMAT%X(kkk1) - fstrDYN%DISP(kkk1,1) )
              fstrCPL%accel(kkk0-2) = -a1*fstrDYN%ACC(kkk1-2,1) - a2*fstrDYN%VEL(kkk1-2,1) + &
                a3*( hecMAT%X(kkk1-2) - fstrDYN%DISP(kkk1-2,1) )
              fstrCPL%accel(kkk0-1) = -a1*fstrDYN%ACC(kkk1-1,1) - a2*fstrDYN%VEL(kkk1-1,1) + &
                a3*( hecMAT%X(kkk1-1) - fstrDYN%DISP(kkk1-1,1) )
              fstrCPL%accel(kkk0  ) = -a1*fstrDYN%ACC(kkk1,1) - a2*fstrDYN%VEL(kkk1,1) + &
                a3*( hecMAT%X(kkk1) - fstrDYN%DISP(kkk1,1) )
            else
              kkk0 = j*2
              kkk1 = fstrCPL%coupled_node(j)*2

              fstrCPL%disp (kkk0-1) = hecMAT%X(kkk1-1)
              fstrCPL%disp (kkk0  ) = hecMAT%X(kkk1  )

              fstrCPL%velo (kkk0-1) = -b1*fstrDYN%ACC(kkk1-1,1) - b2*fstrDYN%VEL(kkk1-1,1) + &
                b3*( hecMAT%X(kkk1-1) - fstrDYN%DISP(kkk1-1,1) )
              fstrCPL%velo (kkk0  ) = -b1*fstrDYN%ACC(kkk1,1) - b2*fstrDYN%VEL(kkk1,1) + &
                b3*( hecMAT%X(kkk1) - fstrDYN%DISP(kkk1,1) )
              fstrCPL%accel(kkk0-1) = -a1*fstrDYN%ACC(kkk1-1,1) - a2*fstrDYN%VEL(kkk1-1,1) + &
                a3*( hecMAT%X(kkk1-1) - fstrDYN%DISP(kkk1-1,1) )
              fstrCPL%accel(kkk0  ) = -a1*fstrDYN%ACC(kkk1,1) - a2*fstrDYN%VEL(kkk1,1) + &
                a3*( hecMAT%X(kkk1) - fstrDYN%DISP(kkk1,1) )
            endif
          end do
          call fstr_rcap_send( fstrCPL )
        endif

        select case ( fstrPARAM%fg_couple_type )
          case (4)
            call fstr_rcap_get( fstrCPL )
          case (5)
            call fstr_get_convergence( revocap_flag )
            if( revocap_flag==0 ) then
              do j = 1, hecMAT%NP * ndof
                hecMAT%B(j) = prevB(j)
              enddo
              cycle
            endif
          case (6)
            call fstr_get_convergence( revocap_flag )
            if( revocap_flag==0 ) then
              do j = 1, hecMAT%NP * ndof
                hecMAT%B(j) = prevB(j)
              enddo
              call fstr_rcap_get( fstrCPL )
              cycle
            else
              if( .not. is_last_step ) call fstr_rcap_get( fstrCPL )
            endif
        end select
      endif
      exit
    enddo

    !C *****************************************************
    !C-- contact corrector
    !C
    do j = 1 ,ndof*nnod
      fstrSOLID%unode(j)  = fstrDYN%DISP(j,1)
      fstrSOLID%dunode(j)  = hecMAT%X(j)-fstrDYN%DISP(j,1)
    enddo
    if( associated( fstrSOLID%contacts ) )  then
      !call fstr_scan_contact_state( cstep, fstrDYN%t_delta, kcaSLAGRANGE, hecMESH, fstrSOLID, infoCTChange )
      call forward_increment_Lagrange(cstep,ndof,fstrDYN%VEC1,hecMESH,fstrSOLID,infoCTChange,&
        & fstrSOLID%ddunode,.false.)
      do j = 1 ,ndof*nnod
        hecMAT%X(j)  = hecMAT%X(j) + fstrSOLID%ddunode(j)
      enddo
    endif

    !C-- velocity and acceleration of the current time
    do j = 1 ,ndof*nnod
      fstrDYN%ACC (j,1) = a1*(hecMAT%X(j) - 2.d0*fstrDYN%DISP(j,1) + fstrDYN%DISP(j,3))
      fstrDYN%VEL (j,1) = a2*(hecMAT%X(j) - fstrDYN%DISP(j,3))
    end do

    ! ----- kinetic energy of the lumped mass, summed over the domains
    call hecmw_innerProduct_R( hecMESH, ndof, fstrEIG%mass*fstrDYN%VEL(:,1), fstrDYN%VEL(:,1), fstrDYN%kineticEnergy )
    fstrDYN%kineticEnergy = 0.5d0*fstrDYN%kineticEnergy

  end subroutine fstr_predict_dynamic_explicit

  !> \brief Move the state of explicit dynamic analysis to the next time
  !!
  !! Takes the displacement that fstr_predict_dynamic_explicit left in hecMAT%X. The velocity, the
  !! acceleration and the kinetic energy stay those of the time before, until the next prediction.
  subroutine fstr_update_dynamic_explicit( cstep, hecMESH, hecMAT, fstrSOLID, fstrDYN, fstrPARAM, ndof, nnod )
    implicit none
    integer(kind=kint), intent(in)          :: cstep           !< current loading step
    type(hecmwST_local_mesh), intent(inout) :: hecMESH
    type(hecmwST_matrix), intent(inout)     :: hecMAT
    type(fstr_solid), intent(inout)         :: fstrSOLID
    type(fstr_dynamic), intent(inout)       :: fstrDYN
    type(fstr_param), intent(inout)         :: fstrPARAM
    integer(kind=kint), intent(in)          :: ndof
    integer(kind=kint), intent(in)          :: nnod

    integer(kind=kint) :: j
    real(kind=kreal)   :: work

    !C-- new displacement
    do j = 1 ,ndof*nnod
      fstrSOLID%unode(j)  = fstrDYN%DISP(j,1)
      fstrSOLID%dunode(j)  = hecMAT%X(j)-fstrDYN%DISP(j,1)
      fstrDYN%DISP(j,3) = fstrDYN%DISP(j,1)
      fstrDYN%DISP(j,1) = hecMAT%X(j)
      hecMAT%X(j)  = fstrSOLID%dunode(j)
    end do

    ! ----- update strain, stress, and internal force
    call fstr_UpdateNewton( hecMESH, hecMAT, fstrSOLID, fstrPARAM, fstrDYN%t_curr, fstrDYN%t_delta, 0 )

    ! ----- update reaction force at constrained DOFs using converged QFORCE
    call fstr_Update_REACTION_SPC( cstep, hecMESH, fstrSOLID, fstrDYN )

    ! work of the internal force over the increment by the trapezoidal rule; QFORCE_bak is the force at its start
    call hecmw_innerProduct_R( hecMESH, ndof, 0.5d0*(fstrSOLID%QFORCE+fstrSOLID%QFORCE_bak), fstrSOLID%dunode, work )
    fstrDYN%strainEnergy = fstrDYN%strainEnergy + work

    do j = 1 ,ndof*nnod
      fstrSOLID%unode(j) = fstrSOLID%unode(j) + fstrSOLID%dunode(j)
    end do
    call fstr_UpdateState( hecMESH, fstrSOLID, fstrDYN%t_delta )

  end subroutine fstr_update_dynamic_explicit

  !> The slave DOF of an !EQUATION is computed from its masters, so that the displacement given to it
  !> as B = u*VEC1 is moved to the master, as in the static and the implicit dynamic analysis
  subroutine move_explicit_bc_of_mpc_slave(cstep, hecMESH, hecMATmpc, fstrSOLID, vec1)
    integer(kind=kint), intent(in)          :: cstep
    type(hecmwST_local_mesh), intent(in)    :: hecMESH
    type(hecmwST_matrix), intent(inout)     :: hecMATmpc
    type(fstr_solid), intent(in)            :: fstrSOLID
    real(kind=kreal), intent(in)            :: vec1(:)
    type(hecmwST_ebc)                       :: hecEBC
    integer(kind=kint), allocatable         :: is_slave(:)
    real(kind=kreal), allocatable           :: free_dof(:)
    integer(kind=kint) :: ndof, n_moved, in, idof, j

    n_moved = hecMESH%mpc%n_mpc
    call hecmw_allreduce_I1(hecMESH, n_moved, hecmw_sum)
    if( n_moved == 0 ) return

    ndof = hecMATmpc%NDOF
    allocate( is_slave(hecMATmpc%NP*ndof), free_dof(hecMATmpc%NP*ndof) )
    call hecmw_mpc_mark_slave(hecMESH, hecMATmpc, is_slave)
    free_dof(:) = 1.d0
    call mask_explicit_contact_constraints(cstep, ndof, hecMESH, fstrSOLID, free_dof)
    n_moved = count( is_slave == 1 .and. free_dof == 0.d0 )
    call hecmw_allreduce_I1(hecMESH, n_moved, hecmw_sum)
    if( n_moved == 0 ) return

    call hecmw_ebc_init(hecMATmpc, hecEBC)
    do in = 1, hecMESH%n_node
      if( has_local_bc(in) ) cycle
      do idof = 1, ndof
        j = ndof*(in-1)+idof
        if( free_dof(j) == 0.d0 ) call hecmw_ebc_set(hecEBC, in, idof, hecMATmpc%B(j)/vec1(j))
      enddo
    enddo
    call hecmw_ebc_extend(hecMESH, hecMATmpc, hecEBC)
    call hecmw_ebc_convert_slave(hecMESH, hecMATmpc, hecEBC)
    do in = 1, hecMESH%n_node
      do idof = 1, ndof
        j = ndof*(in-1)+idof
        if( hecEBC%mark(j) == 0 ) cycle
        ! The moved value replaces a global component of the node, which breaks its condition along the local axis.
        ! Remove this error when the two conditions are imposed together.
        if( has_local_bc(in) ) then
          write(*,'(a,i0,a)') '### Error: node ', hecMESH%global_node_ID(in), &
            ' has a boundary condition in global axes, moved from the slave of an !EQUATION,'// &
            ' and one in local axes; this combination is not supported yet'
          call hecmw_abort( hecmw_comm_get_comm() )
        endif
        hecMATmpc%B(j) = hecEBC%val(j)*vec1(j)
      enddo
    enddo
    call hecmw_ebc_finalize(hecEBC)

  contains

    logical function has_local_bc(in)
      integer(kind=kint), intent(in) :: in
      has_local_bc = .false.
      if( fstrSOLID%TRANSFORM_ngrp_tot == 0 ) return
      has_local_bc = fstrSOLID%node_frame(in) > 0 .and. any( free_dof(ndof*(in-1)+1:ndof*in) == 0.d0 )
    end function has_local_bc

  end subroutine move_explicit_bc_of_mpc_slave

  !< This subroutine implements Forward increment Lagrange multiplier method( NJ Carpenter et al. Int.J.Num.Meth.Eng.,32(1991),103-128 )
  subroutine forward_increment_Lagrange(cstep,ndof,mmat,hecMESH,fstrSOLID,infoCTChange,uc,is_init)
    integer, intent(in)                    :: cstep
    integer, intent(in)                    :: ndof
    real(kind=kreal), intent(in)           :: mmat(:)
    type( hecmwST_local_mesh ), intent(in) :: hecMESH       !< type mesh
    type(fstr_solid), intent(inout)        :: fstrSOLID
    type(fstr_info_contactChange)          :: infoCTChange
    real(kind=kreal), intent(out)          :: uc(:)
    logical, intent(in)                    :: is_init
    integer :: i, j, k, slave, nn, iSS, sid, iter, offset
    real(kind=kreal), allocatable :: contact_force(:), friction_force(:), compliance(:)
    real(kind=kreal) :: fdum, conv, dlambda, rel_t(3), tangent(3), friction(3)
    real(kind=kreal) :: tangent_compliance, friction_limit, friction_norm, rel_t_norm
    real(kind=kreal) :: element_disp(3*(l_max_surface_node+1))
    real(kind=kreal) :: Tm(3,3*(l_max_surface_node+1)), Tt(3,3*(l_max_surface_node+1))
    real(kind=kreal) :: Bn(3*(l_max_surface_node+1))
    integer, parameter :: MAX_CONTACT_ITER = 1000

    uc = 0.d0
    call fstr_scan_contact_state_exp( cstep, is_init, hecMESH, fstrSOLID, infoCTChange )
    if( .not. infoCTChange%active ) return

    allocate(contact_force(hecMESH%n_node*ndof), friction_force(hecMESH%n_node*ndof), &
      compliance(hecMESH%n_node*ndof))
    compliance = 1.d0/mmat
    call mask_explicit_contact_constraints(cstep, ndof, hecMESH, fstrSOLID, compliance)

    do i=1,fstrSOLID%n_contacts
      do j=1,size(fstrSOLID%contacts(i)%slave)
        if( .not. is_contact_active(fstrSOLID%contacts(i)%states(j)%state) ) cycle
        fstrSOLID%contacts(i)%states(j)%multiplier(:) = 0.d0
        fstrSOLID%contacts(i)%states(j)%wkdist = 0.d0
      enddo
    enddo

    ! multiplier(1) is positive in compression as in the implicit analysis: the contact state
    ! scan releases a node by a tensile (negative) one, and the output takes it as it is
    iter = 0
    do
      contact_force = 0.d0
      do i=1,fstrSOLID%n_contacts
        do j= 1, size(fstrSOLID%contacts(i)%slave)
          if( .not. is_contact_active(fstrSOLID%contacts(i)%states(j)%state) ) cycle
          if( fstrSOLID%contacts(i)%states(j)%distance>epsilon(1.d0) ) then
            fstrSOLID%contacts(i)%states(j)%state = CONTACTFREE
            cycle
          endif
          slave = fstrSOLID%contacts(i)%slave(j)
          sid = fstrSOLID%contacts(i)%states(j)%surface
          nn = size( fstrSOLID%contacts(i)%master(sid)%nodes )
          if( nn > l_max_surface_node ) then
            if( hecMESH%my_rank == 0 ) write(*,*) 'Too many nodes on explicit contact surface:', nn
            call hecmw_abort(hecmw_comm_get_comm())
          endif
          call computeTm_Tt(fstrSOLID%contacts(i)%states(j), fstrSOLID%contacts(i)%master(sid), &
            0.d0, Tm, Tt, fstrSOLID%contacts(i)%smoothing, Bn)
          offset = (slave-1)*ndof
          contact_force(offset+1:offset+3) = contact_force(offset+1:offset+3) &
            - fstrSOLID%contacts(i)%states(j)%multiplier(1)*Bn(1:3)
          do k=1,nn
            iSS = fstrSOLID%contacts(i)%master(sid)%nodes(k)
            offset = (iSS-1)*ndof
            contact_force(offset+1:offset+3) = contact_force(offset+1:offset+3) &
              - fstrSOLID%contacts(i)%states(j)%multiplier(1)*Bn(3*k+1:3*k+3)
          enddo
        enddo
      enddo

      call hecmw_assemble_R(hecMESH, contact_force, hecMESH%n_node, ndof)
      call hecmw_update_R(hecMESH, contact_force, hecMESH%n_node, ndof)

      conv = 0.d0
      do i=1,fstrSOLID%n_contacts
        do j= 1, size(fstrSOLID%contacts(i)%slave)
          if( .not. is_contact_active(fstrSOLID%contacts(i)%states(j)%state) ) cycle
          slave = fstrSOLID%contacts(i)%slave(j)
          sid = fstrSOLID%contacts(i)%states(j)%surface
          nn = size( fstrSOLID%contacts(i)%master(sid)%nodes )
          call computeTm_Tt(fstrSOLID%contacts(i)%states(j), fstrSOLID%contacts(i)%master(sid), &
            0.d0, Tm, Tt, fstrSOLID%contacts(i)%smoothing, Bn)
          offset = (slave-1)*ndof
          fstrSOLID%contacts(i)%states(j)%wkdist = &
            dot_product(Bn(1:3), contact_force(offset+1:offset+3)*compliance(offset+1:offset+3))
          fdum = dot_product(Bn(1:3), Bn(1:3)*compliance(offset+1:offset+3))
          do k=1,nn
            iSS = fstrSOLID%contacts(i)%master(sid)%nodes(k)
            offset = (iSS-1)*ndof
            fstrSOLID%contacts(i)%states(j)%wkdist = fstrSOLID%contacts(i)%states(j)%wkdist &
              + dot_product(Bn(3*k+1:3*k+3), contact_force(offset+1:offset+3)*compliance(offset+1:offset+3))
            fdum = fdum + dot_product(Bn(3*k+1:3*k+3), Bn(3*k+1:3*k+3)*compliance(offset+1:offset+3))
          enddo
          dlambda = 0.d0
          if( fdum > 1.d-20 ) &
            dlambda = (fstrSOLID%contacts(i)%states(j)%distance-fstrSOLID%contacts(i)%states(j)%wkdist)/fdum
          conv = conv + dlambda*dlambda
          fstrSOLID%contacts(i)%states(j)%multiplier(1) = fstrSOLID%contacts(i)%states(j)%multiplier(1) - dlambda
        enddo
      enddo
      call hecmw_allreduce_R1(hecMESH, conv, HECMW_SUM)
      iter = iter+1
      if( dsqrt(conv)<1.d-8 ) exit
      if( iter >= MAX_CONTACT_ITER ) then
        if( hecMESH%my_rank == 0 ) write(*,*) 'Explicit contact correction failed to converge'
        call hecmw_abort(hecmw_comm_get_comm())
      endif
    enddo

    contact_force = 0.d0
    do i=1,fstrSOLID%n_contacts
      do j=1,size(fstrSOLID%contacts(i)%slave)
        if( .not. is_contact_active(fstrSOLID%contacts(i)%states(j)%state) ) cycle
        slave = fstrSOLID%contacts(i)%slave(j)
        sid = fstrSOLID%contacts(i)%states(j)%surface
        nn = size(fstrSOLID%contacts(i)%master(sid)%nodes)
        call computeTm_Tt(fstrSOLID%contacts(i)%states(j), fstrSOLID%contacts(i)%master(sid), &
          0.d0, Tm, Tt, fstrSOLID%contacts(i)%smoothing, Bn)
        offset = (slave-1)*ndof
        contact_force(offset+1:offset+3) = contact_force(offset+1:offset+3) &
          - fstrSOLID%contacts(i)%states(j)%multiplier(1)*Bn(1:3)
        do k=1,nn
          iSS = fstrSOLID%contacts(i)%master(sid)%nodes(k)
          offset = (iSS-1)*ndof
          contact_force(offset+1:offset+3) = contact_force(offset+1:offset+3) &
            - fstrSOLID%contacts(i)%states(j)%multiplier(1)*Bn(3*k+1:3*k+3)
        enddo
      enddo
    enddo
    call hecmw_assemble_R(hecMESH, contact_force, hecMESH%n_node, ndof)
    call hecmw_update_R(hecMESH, contact_force, hecMESH%n_node, ndof)

    do i=1,hecMESH%n_node*ndof
      uc(i) = contact_force(i)*compliance(i)
    enddo

    friction_force = 0.d0
    do i=1,fstrSOLID%n_contacts
      do j=1,size(fstrSOLID%contacts(i)%slave)
        if( .not. is_contact_active(fstrSOLID%contacts(i)%states(j)%state) ) cycle
        if( fstrSOLID%contacts(i)%fcoeff <= 0.d0 ) then
          fstrSOLID%contacts(i)%states(j)%tangentForce_final(:) = 0.d0
          fstrSOLID%contacts(i)%states(j)%reldisp(:) = 0.d0
          cycle
        endif

        slave = fstrSOLID%contacts(i)%slave(j)
        sid = fstrSOLID%contacts(i)%states(j)%surface
        nn = size(fstrSOLID%contacts(i)%master(sid)%nodes)
        call computeTm_Tt(fstrSOLID%contacts(i)%states(j), fstrSOLID%contacts(i)%master(sid), &
          fstrSOLID%contacts(i)%fcoeff, Tm, Tt, fstrSOLID%contacts(i)%smoothing)

        offset = (slave-1)*ndof
        element_disp(1:3) = fstrSOLID%dunode(offset+1:offset+3) + uc(offset+1:offset+3)
        do k=1,nn
          iSS = fstrSOLID%contacts(i)%master(sid)%nodes(k)
          offset = (iSS-1)*ndof
          element_disp(3*k+1:3*k+3) = fstrSOLID%dunode(offset+1:offset+3) + uc(offset+1:offset+3)
        enddo
        rel_t = matmul(Tt(1:3,1:3*(nn+1)), element_disp(1:3*(nn+1)))
        fstrSOLID%contacts(i)%states(j)%reldisp(:) = rel_t

        rel_t_norm = dsqrt(dot_product(rel_t,rel_t))
        friction = 0.d0
        if( rel_t_norm > 1.d-20 ) then
          tangent = rel_t/rel_t_norm
          offset = (slave-1)*ndof
          tangent_compliance = sum(matmul(tangent,Tt(1:3,1:3))**2*compliance(offset+1:offset+3))
          do k=1,nn
            iSS = fstrSOLID%contacts(i)%master(sid)%nodes(k)
            offset = (iSS-1)*ndof
            tangent_compliance = tangent_compliance &
              + sum(matmul(tangent,Tt(1:3,3*k+1:3*k+3))**2*compliance(offset+1:offset+3))
          enddo
          if( tangent_compliance > 1.d-20 ) friction = rel_t/tangent_compliance
        endif

        friction_limit = fstrSOLID%contacts(i)%fcoeff &
          * dabs(fstrSOLID%contacts(i)%states(j)%multiplier(1))
        friction_norm = dsqrt(dot_product(friction,friction))
        if( friction_norm > friction_limit .and. friction_norm > 1.d-20 ) then
          friction = friction*(friction_limit/friction_norm)
          fstrSOLID%contacts(i)%states(j)%state = CONTACTSLIP
        else
          fstrSOLID%contacts(i)%states(j)%state = CONTACTSTICK
        endif
        friction_norm = dsqrt(dot_product(friction,friction))
        fstrSOLID%contacts(i)%states(j)%tangentForce_final(:) = friction
        fstrSOLID%contacts(i)%states(j)%multiplier(2) = friction_norm
        fstrSOLID%contacts(i)%states(j)%multiplier(3) = 0.d0

        offset = (slave-1)*ndof
        friction_force(offset+1:offset+3) = friction_force(offset+1:offset+3) &
          - matmul(transpose(Tm(1:3,1:3)), friction)
        do k=1,nn
          iSS = fstrSOLID%contacts(i)%master(sid)%nodes(k)
          offset = (iSS-1)*ndof
          friction_force(offset+1:offset+3) = friction_force(offset+1:offset+3) &
            - matmul(transpose(Tm(1:3,3*k+1:3*k+3)), friction)
        enddo
      enddo
    enddo
    call hecmw_assemble_R(hecMESH, friction_force, hecMESH%n_node, ndof)
    call hecmw_update_R(hecMESH, friction_force, hecMESH%n_node, ndof)
    do i=1,hecMESH%n_node*ndof
      uc(i) = (contact_force(i)+friction_force(i))*compliance(i)
    enddo

    call fstr_update_contact_TangentForce(cstep, fstrSOLID)
    deallocate(contact_force, friction_force, compliance)
  end subroutine forward_increment_Lagrange

  subroutine mask_explicit_contact_constraints(cstep, ndof, hecMESH, fstrSOLID, compliance)
    integer(kind=kint), intent(in)          :: cstep
    integer(kind=kint), intent(in)          :: ndof
    type(hecmwST_local_mesh), intent(in)    :: hecMESH
    type(fstr_solid), intent(in)            :: fstrSOLID
    real(kind=kreal), intent(inout)         :: compliance(:)
    integer(kind=kint) :: ig0, ig, ityp, idofS, idofE, iS0, iE0, ik, node, idof

    do ig0=1,fstrSOLID%BOUNDARY_ngrp_tot
      if( .not. fstr_isBoundaryActive( fstrSOLID, fstrSOLID%BOUNDARY_ngrp_GRPID(ig0), cstep ) ) cycle
      ig = fstrSOLID%BOUNDARY_ngrp_ID(ig0)
      ityp = fstrSOLID%BOUNDARY_ngrp_type(ig0)
      idofS = ityp/10
      idofE = ityp-idofS*10
      if( fstrSOLID%BOUNDARY_ngrp_rotID(ig0) > 0 ) then
        idofS = 1
        idofE = min(ndof,3)
      endif
      iS0 = hecMESH%node_group%grp_index(ig-1)+1
      iE0 = hecMESH%node_group%grp_index(ig)
      do ik=iS0,iE0
        node = hecMESH%node_group%grp_item(ik)
        do idof=idofS,min(idofE,ndof)
          compliance((node-1)*ndof+idof) = 0.d0
        enddo
      enddo
    enddo

    if( fstrSOLID%VELOCITY_type /= kbcInitial ) then
      do ig0=1,fstrSOLID%VELOCITY_ngrp_tot
        if( .not. fstr_isBoundaryActive( fstrSOLID, fstrSOLID%VELOCITY_ngrp_GRPID(ig0), cstep ) ) cycle
        ig = fstrSOLID%VELOCITY_ngrp_ID(ig0)
        ityp = fstrSOLID%VELOCITY_ngrp_type(ig0)
        idofS = ityp/10
        idofE = ityp-idofS*10
        if( fstrSOLID%VELOCITY_ngrp_rotID(ig0) > 0 ) then
          idofS = 1
          idofE = min(ndof,3)
        endif
        iS0 = hecMESH%node_group%grp_index(ig-1)+1
        iE0 = hecMESH%node_group%grp_index(ig)
        do ik=iS0,iE0
          node = hecMESH%node_group%grp_item(ik)
          do idof=idofS,min(idofE,ndof)
            compliance((node-1)*ndof+idof) = 0.d0
          enddo
        enddo
      enddo
    endif

    if( fstrSOLID%ACCELERATION_type /= kbcInitial ) then
      do ig0=1,fstrSOLID%ACCELERATION_ngrp_tot
        if( .not. fstr_isBoundaryActive( fstrSOLID, fstrSOLID%ACCELERATION_ngrp_GRPID(ig0), cstep ) ) cycle
        ig = fstrSOLID%ACCELERATION_ngrp_ID(ig0)
        ityp = fstrSOLID%ACCELERATION_ngrp_type(ig0)
        idofS = ityp/10
        idofE = ityp-idofS*10
        iS0 = hecMESH%node_group%grp_index(ig-1)+1
        iE0 = hecMESH%node_group%grp_index(ig)
        do ik=iS0,iE0
          node = hecMESH%node_group%grp_item(ik)
          do idof=idofS,min(idofE,ndof)
            compliance((node-1)*ndof+idof) = 0.d0
          enddo
        enddo
      enddo
    endif
  end subroutine mask_explicit_contact_constraints

end module fstr_dynamic_nlexplicit
