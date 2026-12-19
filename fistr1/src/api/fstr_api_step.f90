!-------------------------------------------------------------------------------
! Copyright (c) 2026 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------

module fstr_api_step
  use iso_c_binding
  use m_step, only : step_info
  implicit none

contains

  !> @brief Retrieve number of steps
  !! @param[in] solid : A solid analysis handler
  !! @return Number of steps
  integer(c_int) function fstr_api_solid_nstep_tot(solid) &
    bind(C,name='fstr_api_solid_nstep_tot')
    use m_fstr, only : fstr_solid
    implicit none
    type(c_ptr), value :: solid
    type(fstr_solid), pointer :: fstrSOLID
    call c_f_pointer(cptr=solid, fptr=fstrSOLID)
    fstr_api_solid_nstep_tot = fstrSOLID%nstep_tot
  end function

  !> @brief Generate and initialize step info
  !! @param[in] solid : A solid analysis handler
  !! @param[in] n : Number of steps
  subroutine fstr_api_solid_init_step(solid,n) &
    bind(C,name='fstr_api_solid_init_step')
    use m_fstr, only : fstr_solid
    use m_step, only : init_stepInfo
    implicit none
    type(c_ptr), value :: solid
    integer(c_int), value, intent(in) :: n
    type(fstr_solid), pointer :: fstrSOLID
    integer :: i
    call c_f_pointer(cptr=solid, fptr=fstrSOLID)
    fstrSOLID%nstep_tot = n
    allocate( fstrSOLID%step_ctrl(n) )
    do i=1, n
      call init_stepInfo( fstrSOLID%step_ctrl(i) )
    end do
  end subroutine

  !> @brief Extract a step_info from fstr_solid and generate a handler
  !! @return Step handler of type(c_ptr)
  type(c_ptr) function fstr_api_solid_step_info(solid,cstep) &
    bind(C,name='fstr_api_solid_step_info')
    use m_fstr, only : fstr_solid
    implicit none
    type(c_ptr), value :: solid
    integer(c_int), value, intent(in) :: cstep
    type(fstr_solid), pointer :: fstrSOLID
    call c_f_pointer(cptr=solid, fptr=fstrSOLID)
    fstr_api_solid_step_info = c_loc(fstrSOLID%step_ctrl(cstep))
  end function

  !> @brief Retrieve the step type (solution component of type step_info)
  !! @param[in] step : Step handler
  !! @return step type
  integer(c_int) function fstr_api_step_type(step) &
    bind(C,name='fstr_api_step_type')
    implicit none
    type(c_ptr), value :: step
    type(step_info), pointer :: step_ctrl
    call c_f_pointer(cptr=step, fptr=step_ctrl)
    fstr_api_step_type = step_ctrl%solution
  end function

  !> @brief Set the step type
  !! @param[in] step : Step handler
  !! @param[in] stype : step type
  !! @remark It does not change the default amplitude type.
  !! To match !STEP, TYPE=VISCO of cnt, also set STEP_AMP_STEP to amp_default_type.
  subroutine fstr_api_step_set_type(step,stype) &
    bind(C,name='fstr_api_step_set_type')
    implicit none
    type(c_ptr), value :: step
    type(step_info), pointer :: step_ctrl
    integer(c_int), value :: stype
    call c_f_pointer(cptr=step, fptr=step_ctrl)
    step_ctrl%solution = stype
  end subroutine

  !> @brief Retrieve the default amplitude type
  !! @param[in] step : Step handler
  !! @return default amplitude type
  integer(c_int) function fstr_api_step_amp_default_type(step) &
    bind(C,name='fstr_api_step_amp_default_type')
    implicit none
    type(c_ptr), value :: step
    type(step_info), pointer :: step_ctrl
    call c_f_pointer(cptr=step, fptr=step_ctrl)
    fstr_api_step_amp_default_type = step_ctrl%amp_default_type
  end function

  !> @brief Set the default amplitude type
  !! @param[in] step : Step handler
  !! @param[in] atype : default amplitude type
  subroutine fstr_api_step_set_amp_default_type(step,atype) &
    bind(C,name='fstr_api_step_set_amp_default_type')
    implicit none
    type(c_ptr), value :: step
    type(step_info), pointer :: step_ctrl
    integer(c_int), value :: atype
    call c_f_pointer(cptr=step, fptr=step_ctrl)
    step_ctrl%amp_default_type = atype
  end subroutine

  !> @brief Retrieve the increment type
  !! @param[in] step : Step handler
  !! @return increment type
  integer(c_int) function fstr_api_step_inc_type(step) &
    bind(C,name='fstr_api_step_inc_type')
    implicit none
    type(c_ptr), value :: step
    type(step_info), pointer :: step_ctrl
    call c_f_pointer(cptr=step, fptr=step_ctrl)
    fstr_api_step_inc_type = step_ctrl%inc_type
  end function

  !> @brief Set the increment type
  !! @param[in] step : Step handler
  !! @param[in] inc_type : increment type
  subroutine fstr_api_step_set_inc_type(step,inc_type) &
    bind(C,name='fstr_api_step_set_inc_type')
    implicit none
    type(c_ptr), value :: step
    type(step_info), pointer :: step_ctrl
    integer(c_int), value :: inc_type
    call c_f_pointer(cptr=step, fptr=step_ctrl)
    step_ctrl%inc_type = inc_type
  end subroutine

  !> @brief Retrieve the substep
  !! @param[in] step : Step handler
  !! @return substep
  integer(c_int) function fstr_api_step_substep(step) &
    bind(C,name='fstr_api_step_substep')
    implicit none
    type(c_ptr), value :: step
    type(step_info), pointer :: step_ctrl
    call c_f_pointer(cptr=step, fptr=step_ctrl)
    fstr_api_step_substep = step_ctrl%num_substep
  end function

  !> @brief Set the substep
  !! @param[in] step : Step handler
  !! @param[in] substep : substep
  subroutine fstr_api_step_set_substep(step,substep) &
    bind(C,name='fstr_api_step_set_substep')
    implicit none
    type(c_ptr), value :: step
    integer(c_int), value, intent(in) :: substep
    type(step_info), pointer :: step_ctrl

    call c_f_pointer(cptr=step, fptr=step_ctrl)
    step_ctrl%num_substep = substep
  end subroutine

  !> @brief Retrieve the converg
  !! @param[in] step : Step handler
  !! @return converg
  real(c_double) function fstr_api_step_converg(step) &
    bind(C,name='fstr_api_step_converg')
    implicit none
    type(c_ptr), value :: step
    type(step_info), pointer :: step_ctrl
    call c_f_pointer(cptr=step, fptr=step_ctrl)
    fstr_api_step_converg = step_ctrl%converg
  end function

  !> @brief Set the converg
  !! @param[in] step : Step handler
  !! @param[in] converg : converg
  subroutine fstr_api_step_set_converg(step,converg) &
    bind(C,name='fstr_api_step_set_converg')
    use m_step, only : setup_stepInfo_converg
    implicit none
    type(c_ptr), value :: step
    real(c_double), value, intent(in) :: converg
    type(step_info), pointer :: step_ctrl

    call c_f_pointer(cptr=step, fptr=step_ctrl)
    step_ctrl%converg = converg
    call setup_stepInfo_converg( step_ctrl )
  end subroutine

  !> @brief Retrieve the max iteration
  !! @param[in] step : Step handler
  !! @return max iteration
  integer(c_int) function fstr_api_step_max_iter(step) &
    bind(C,name='fstr_api_step_max_iter')
    implicit none
    type(c_ptr), value :: step
    type(step_info), pointer :: step_ctrl
    call c_f_pointer(cptr=step, fptr=step_ctrl)
    fstr_api_step_max_iter = step_ctrl%max_iter
  end function

  !> @brief Set the max iteration
  !! @param[in] step : Step handler
  !! @param[in] maxiter : max iteration
  subroutine fstr_api_step_set_max_iter(step,maxiter) &
    bind(C,name='fstr_api_step_set_max_iter')
    implicit none
    type(c_ptr), value :: step
    integer(c_int), value, intent(in) :: maxiter
    type(step_info), pointer :: step_ctrl

    call c_f_pointer(cptr=step, fptr=step_ctrl)
    step_ctrl%max_iter = maxiter
  end subroutine

  !> @brief Get elapsed time
  !! @param[in] step : Step handler
  !! @return elapsed time
  real(c_double) function fstr_api_step_elapsed_time(step) &
    bind(C,name='fstr_api_step_elapsed_time')
    use m_fstr_TimeInc
    implicit none
    type(c_ptr), value :: step
    type(step_info), pointer :: step_ctrl
    call c_f_pointer(cptr=step, fptr=step_ctrl)
    fstr_api_step_elapsed_time = step_ctrl%elapsetime
  end function

  !> @brief Set elapsed time
  !! @param[in] step : Step handler
  !! @param[in] elapsed_time : elapsed time
  subroutine fstr_api_step_set_elapsed_time(step,elapsed_time) &
    bind(C,name='fstr_api_step_set_elapsed_time')
    implicit none
    type(c_ptr), value :: step
    real(c_double), value :: elapsed_time
    type(step_info), pointer :: step_ctrl
    call c_f_pointer(cptr=step, fptr=step_ctrl)
    step_ctrl%elapsetime = elapsed_time
  end subroutine

  !> @brief Set time increments of step
  !! @param[in] step : Step handler
  !! @param[in] init_dt : Initial time increment
  !! @param[in] min_dt : Lower bound for time increment
  !! @param[in] max_dt : Upper bound for time increment
  subroutine fstr_api_step_set_delta_t(step,init_dt,min_dt,max_dt) &
    bind(C,name='fstr_api_step_set_delta_t')
    implicit none
    type(c_ptr), value :: step
    real(c_double), value :: init_dt
    real(c_double), value :: min_dt
    real(c_double), value :: max_dt
    type(step_info), pointer :: step_ctrl
    call c_f_pointer(cptr=step, fptr=step_ctrl)
    step_ctrl%initdt = init_dt
    step_ctrl%mindt = min_dt
    step_ctrl%maxdt = max_dt
  end subroutine

  !> @brief Get time increments of step
  !! @param[in] step : Step handler
  !! @param[out] init_dt : Initial time increment
  !! @param[out] min_dt : Lower bound for time increment
  !! @param[out] max_dt : Upper bound for time increment
  subroutine fstr_api_step_get_delta_t(step,init_dt,min_dt,max_dt) &
    bind(C,name='fstr_api_step_get_delta_t')
    implicit none
    type(c_ptr), value :: step
    real(c_double), intent(out) :: init_dt
    real(c_double), intent(out) :: min_dt
    real(c_double), intent(out) :: max_dt
    type(step_info), pointer :: step_ctrl
    call c_f_pointer(cptr=step, fptr=step_ctrl)
    init_dt = step_ctrl%initdt
    min_dt = step_ctrl%mindt
    max_dt = step_ctrl%maxdt
  end subroutine

  !> @brief Activate boundary conditions
  !! @param[in] step : Step handler
  !! @param[in] n_boundary : number of boundary conditions
  !! @param[in] boundary_id : ids of boundary conditions
  subroutine fstr_api_step_set_active_boundary(step,n_boundary,boundary_id) &
    bind(C,name='fstr_api_step_set_active_boundary')
    implicit none
    type(c_ptr), value :: step
    type(step_info), pointer :: step_ctrl
    integer(c_int), value, intent(in) :: n_boundary
    integer(c_int), intent(in) :: boundary_id(n_boundary)
    integer :: i
    call c_f_pointer(cptr=step, fptr=step_ctrl)
    if( associated(step_ctrl%Boundary) ) deallocate( step_ctrl%Boundary )
    allocate( step_ctrl%Boundary(n_boundary) )
    do i = 1, n_boundary
      step_ctrl%Boundary(i) = boundary_id(i)
    enddo
  end subroutine

  !> @brief Activate load conditions
  !! @param[in] step : Step handler
  !! @param[in] n_load : number of load conditions
  !! @param[in] load_id : ids of load conditions
  subroutine fstr_api_step_set_active_load(step,n_load,load_id) &
    bind(C,name='fstr_api_step_set_active_load')
    implicit none
    type(c_ptr), value :: step
    type(step_info), pointer :: step_ctrl
    integer(c_int), value, intent(in) :: n_load
    integer(c_int), intent(in) :: load_id(n_load)
    integer :: i
    call c_f_pointer(cptr=step, fptr=step_ctrl)
    if( associated(step_ctrl%Load) ) deallocate( step_ctrl%Load )
    allocate( step_ctrl%Load(n_load) )
    do i = 1, n_load
      step_ctrl%Load(i) = load_id(i)
    enddo
  end subroutine

  !> @brief Activate contact conditions
  !! @param[in] step : Step handler
  !! @param[in] n_contact : number of contact conditions
  !! @param[in] contact_id : ids of contact conditions
  subroutine fstr_api_step_set_active_contact(step,n_contact,contact_id) &
    bind(C,name='fstr_api_step_set_active_contact')
    implicit none
    type(c_ptr), value :: step
    type(step_info), pointer :: step_ctrl
    integer(c_int), value, intent(in) :: n_contact
    integer(c_int), intent(in) :: contact_id(n_contact)
    integer :: i
    call c_f_pointer(cptr=step, fptr=step_ctrl)
    if( associated(step_ctrl%Contact) ) deallocate( step_ctrl%Contact )
    allocate( step_ctrl%Contact(n_contact) )
    do i = 1, n_contact
      step_ctrl%Contact(i) = contact_id(i)
    enddo
  end subroutine

  !> @brief Activate element activation conditions
  !! @param[in] step : Step handler
  !! @param[in] n_elemact : number of element activation conditions
  !! @param[in] elemact_id : ids of element activation conditions
  subroutine fstr_api_step_set_active_elemact(step,n_elemact,elemact_id) &
    bind(C,name='fstr_api_step_set_active_elemact')
    implicit none
    type(c_ptr), value :: step
    type(step_info), pointer :: step_ctrl
    integer(c_int), value, intent(in) :: n_elemact
    integer(c_int), intent(in) :: elemact_id(n_elemact)
    integer :: i
    call c_f_pointer(cptr=step, fptr=step_ctrl)
    if( associated(step_ctrl%ElemActivation) ) deallocate( step_ctrl%ElemActivation )
    allocate( step_ctrl%ElemActivation(n_elemact) )
    do i = 1, n_elemact
      step_ctrl%ElemActivation(i) = elemact_id(i)
    enddo
  end subroutine

  !> @brief Get active boundary conditions
  !! @param[in] step : Step handler
  !! @param[out] buf : array pointer of active boundary conditions
  !! @param[out] len : number of active boundary conditions
  !! @remark buf points to the array held by step; do not free it. It is valid until the next set_active_boundary.
  subroutine fstr_api_step_get_active_boundary(step,buf,len) &
    bind(C,name='fstr_api_step_get_active_boundary')
    implicit none
    type(c_ptr), value :: step
    type(c_ptr), intent(out) :: buf
    integer(c_int), intent(out) :: len
    type(step_info), pointer :: step_ctrl

    call c_f_pointer(cptr=step, fptr=step_ctrl)
    len = 0
    buf = c_null_ptr
    if(associated(step_ctrl%Boundary)) then
      len = size(step_ctrl%Boundary)
      buf = c_loc(step_ctrl%Boundary)
    end if
  end subroutine

  !> @brief Get active load conditions
  !! @param[in] step : Step handler
  !! @param[out] buf : array pointer of active load conditions
  !! @param[out] len : number of active load conditions
  !! @remark buf points to the array held by step; do not free it. It is valid until the next set_active_load.
  subroutine fstr_api_step_get_active_load(step,buf,len) &
    bind(C,name='fstr_api_step_get_active_load')
    implicit none
    type(c_ptr), value :: step
    type(c_ptr), intent(out) :: buf
    integer(c_int), intent(out) :: len
    type(step_info), pointer :: step_ctrl

    call c_f_pointer(cptr=step, fptr=step_ctrl)
    len = 0
    buf = c_null_ptr
    if(associated(step_ctrl%Load)) then
      len = size(step_ctrl%Load)
      buf = c_loc(step_ctrl%Load)
    end if
  end subroutine

  !> @brief Get active contact conditions
  !! @param[in] step : Step handler
  !! @param[out] buf : array pointer of active contact conditions
  !! @param[out] len : number of active contact conditions
  !! @remark buf points to the array held by step; do not free it. It is valid until the next set_active_contact.
  subroutine fstr_api_step_get_active_contact(step,buf,len) &
    bind(C,name='fstr_api_step_get_active_contact')
    implicit none
    type(c_ptr), value :: step
    type(c_ptr), intent(out) :: buf
    integer(c_int), intent(out) :: len
    type(step_info), pointer :: step_ctrl

    call c_f_pointer(cptr=step, fptr=step_ctrl)
    len = 0
    buf = c_null_ptr
    if(associated(step_ctrl%Contact)) then
      len = size(step_ctrl%Contact)
      buf = c_loc(step_ctrl%Contact)
    end if
  end subroutine

  !> @brief Get active element activation conditions
  !! @param[in] step : Step handler
  !! @param[out] buf : array pointer of active element activation conditions
  !! @param[out] len : number of active element activation conditions
  !! @remark buf points to the array held by step; do not free it. It is valid until the next set_active_elemact.
  subroutine fstr_api_step_get_active_elemact(step,buf,len) &
    bind(C,name='fstr_api_step_get_active_elemact')
    implicit none
    type(c_ptr), value :: step
    type(c_ptr), intent(out) :: buf
    integer(c_int), intent(out) :: len
    type(step_info), pointer :: step_ctrl

    call c_f_pointer(cptr=step, fptr=step_ctrl)
    len = 0
    buf = c_null_ptr
    if(associated(step_ctrl%ElemActivation)) then
      len = size(step_ctrl%ElemActivation)
      buf = c_loc(step_ctrl%ElemActivation)
    end if
  end subroutine

  !> @brief Check whether the step analysis has finished
  !! @param[in] step : Step handler
  !! @return max iteration
  logical(c_bool) function fstr_api_step_is_finished(step) &
    bind(C,name='fstr_api_step_is_finished')
    use m_fstr_TimeInc, only : fstr_TimeInc_isStepFinished
    implicit none
    type(c_ptr), value :: step
    type(step_info), pointer :: step_ctrl
    call c_f_pointer(cptr=step, fptr=step_ctrl)
    fstr_api_step_is_finished = fstr_TimeInc_isStepFinished(step_ctrl)
  end function

  !> @brief Proceed simulation time
  subroutine fstr_api_proceed_time() &
    bind(C,name='fstr_api_proceed_time')
    use m_fstr_TimeInc, only : fstr_proceed_time
    implicit none
    call fstr_proceed_time()
  end subroutine

end module
