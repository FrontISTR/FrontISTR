!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> \brief  This module manages step information
module m_step
  use hecmw
  use fstr_ctrl_util_f

  implicit none

  integer, parameter :: stepStatic = 1
  integer, parameter :: stepVisco  = 2
  integer, parameter :: stepFixedInc = 1
  integer, parameter :: stepAutoInc  = 2
  integer, parameter :: stepAmpRamp = 1  ! prescribed disp. ramped over the step (default for static)
  integer, parameter :: stepAmpStep = 2  ! prescribed disp. applied in full at step start (default for visco)

  ! statistics of newton iteration
  integer(kind=kint),parameter :: knstMAXIT  = 1 ! maximum number of newton iteration
  integer(kind=kint),parameter :: knstSUMIT  = 2 ! total number of newton iteration
  integer(kind=kint),parameter :: knstCITER  = 3 ! number of contact iteration
  integer(kind=kint),parameter :: knstDRESN  = 4 ! reason of not to converged

  ! indices of the convergence criteria: (quantity, DOF group, norm)
  integer(kind=kint),parameter :: kcnvResidual    = 1
  integer(kind=kint),parameter :: kcnvCorrection  = 2
  integer(kind=kint),parameter :: kcnvTranslation = 1
  integer(kind=kint),parameter :: kcnvRotation    = 2
  integer(kind=kint),parameter :: kcnvLagrange    = 3
  integer(kind=kint),parameter :: kcnvL2          = 1
  integer(kind=kint),parameter :: kcnvMax         = 2

  !> Step control such as active boundary condition, convergent condition etc.
  type step_info
    integer             :: solution           !< solution type; 1: static;  2:visco
    integer             :: inc_type           !< increment type; 1: fixed;  2:auto
    character( len=80 ) :: CONTROL            !< control type, such as arclength etc
    character( len=80 ) :: ConvControl        !< Judgement of convergency, such as nodal force residual
    !< disp increment, energy
    real(kind=kreal)    :: converg            !< value of convergent judgement (residual force)
    real(kind=kreal)    :: converg_lag        !< value of convergent judgement (Lagrange), negative if not given
    real(kind=kreal)    :: converg_ddisp      !< value of convergent judgement (disp increment)
    real(kind=kreal)    :: maxres             !< upper bound of NR residual
    real(kind=kreal)    :: dalpha_max         !< bound of the change of the degree of cure in an increment; none unless positive
    logical             :: cnv_check(2,3,2)   !< criterion is checked (CHECK) or not (SKIP); (quantity, DOF group, norm)
    real(kind=kreal)    :: cnv_tol(2,3,2)     !< threshold of the criterion
    real(kind=kreal)    :: aug_tol(2)         !< threshold of the Lagrange criterion for the augmentation; (norm)

    integer :: num_substep                    !< substeps user given
    integer :: max_iter                       !< max number of iteration
    integer :: max_contiter                   !< max number of contact iteration
    integer :: amp_id                         !< id of amplitude definition
    integer :: amp_default_type               !< default sub-step loading of prescribed disp.; stepAmpRamp/stepAmpStep
    real(kind=kreal) :: initdt                !< time increment
    real(kind=kreal) :: elapsetime            !< elapse time of this step
    real(kind=kreal) :: mindt                 !< lower bound of time increment
    real(kind=kreal) :: maxdt                 !< upper bound of time increment
    real(kind=kreal) :: starttime             !< start time of this step
    integer, pointer :: Boundary(:)=>null()   !< active group of boundary conditions of current step
    integer, pointer :: Load(:)=>null()       !< active group of external load conditions of current step
    integer, pointer :: LoadRemoved(:)=>null() !< group of Load decreasing linearly to zero in current step
    integer, pointer :: Contact(:)=>null()    !< active group of contact conditions of current step
    integer, pointer :: ElemActivation(:)=>null()      !< active group of elemact conditions of current step
    integer :: timepoint_id                   !< id of timepoint
    integer :: AincParam_id                   !< id of auto increment parameter
  end type

  type tParamAutoInc
    character(HECMW_NAME_LEN)  :: name
    real(kind=kreal)     :: ainc_Rs            !< time increment decreasing ratio
    real(kind=kreal)     :: ainc_Rl            !< time increment increasing ratio
    integer( kind=kint ) :: NRbound_s(10)      !< # of NR iteration bound to decrease time increment
    integer( kind=kint ) :: NRbound_l(10)      !< # of NR iteration bound to increase time increment
    integer( kind=kint ) :: NRtimes_s          !< # of times that decreasing condition is satisfied
    integer( kind=kint ) :: NRtimes_l          !< # of times that increasing condition is satisfied
    real(kind=kreal)     :: ainc_Rc            !< time increment decreasing ratio for cutback
    integer( kind=kint ) :: CBbound            !< maximum # of successive cutback
  end type

  !> Convergence criteria of !CONVERG_PARAM, indexed like step_info%cnv_check
  type tParamConverg
    character(HECMW_NAME_LEN) :: name
    logical              :: given(2,3,2)      !< the criterion is given in the card
    logical              :: check(2,3,2)      !< CHECK or SKIP
    real(kind=kreal)     :: tol(2,3,2)        !< threshold
  end type

contains

  !> Initializer
  subroutine init_stepInfo( stepinfo )
    type( step_info ), intent(out) :: stepinfo !< step info
    stepinfo%solution = stepStatic
    stepinfo%inc_type = stepFixedInc
    stepinfo%num_substep = 1
    stepinfo%max_iter = 50
    stepinfo%max_contiter = 10
    stepinfo%amp_id = -1
    stepinfo%amp_default_type = stepAmpRamp
    stepinfo%initdt = 1.d0
    stepinfo%mindt = 1.d-4
    stepinfo%maxdt = 1.d0
    stepinfo%elapsetime = 1.d0
    stepinfo%starttime = 0.d0
    stepinfo%converg = 1.d-3
    stepinfo%converg_lag = -1.d0
    stepinfo%converg_ddisp = 1.d-8
    stepinfo%maxres = 1.d+10
    stepinfo%dalpha_max = 0.d0
    stepinfo%timepoint_id = 0
    stepinfo%AincParam_id = 0
    call setup_stepInfo_converg( stepinfo )
  end subroutine

  !> Fix the convergence criteria of a step. For each criterion the built-in default is overridden by CONVERG,
  !> CONVERG_DDISP and CONVERG_LAG of !STEP, which are in turn overridden by the lines given in !CONVERG_PARAM.
  !>
  !> The Lagrange criterion has two thresholds, which differ in the built-in default only: cnv_tol for the Newton
  !> iteration of the standard Lagrange multiplier method and aug_tol for the augmentation of the augmented
  !> Lagrangian method.
  subroutine setup_stepInfo_converg( stepinfo, cnvparam )
    type( step_info ), intent(inout)            :: stepinfo !< step info
    type( tParamConverg ), intent(in), optional :: cnvparam !< criteria referred to by the step

    ! In the Newton iteration the multiplier criterion guards against a gap constraint left unsatisfied, which the
    ! force residual cannot see; the accuracy of the solution is carried by the residual criterion, so this one is
    ! left loose enough that it does not decide the iteration count on its own.
    real(kind=kreal), parameter :: LAG_TOL_NEWTON = 1.d-2
    ! The augmentation is ended by this criterion alone, which therefore decides the accuracy of the contact force.
    real(kind=kreal), parameter :: LAG_TOL_AUGMENTATION = 1.d-3
    integer :: iq, ig, inorm

    stepinfo%cnv_check(:,:,:) = .false.
    stepinfo%cnv_tol(:,:,:) = 0.d0
    stepinfo%cnv_check(kcnvResidual, kcnvTranslation:kcnvRotation, kcnvL2) = .true.
    stepinfo%cnv_tol(kcnvResidual, kcnvTranslation:kcnvRotation, kcnvL2) = stepinfo%converg
    stepinfo%cnv_check(kcnvCorrection, kcnvTranslation:kcnvRotation, kcnvL2) = .true.
    stepinfo%cnv_tol(kcnvCorrection, kcnvTranslation:kcnvRotation, kcnvL2) = stepinfo%converg_ddisp
    stepinfo%cnv_check(kcnvCorrection, kcnvLagrange, kcnvL2) = .true.
    stepinfo%cnv_tol(kcnvCorrection, kcnvLagrange, kcnvL2) = LAG_TOL_NEWTON
    stepinfo%aug_tol(:) = 0.d0
    stepinfo%aug_tol(kcnvL2) = LAG_TOL_AUGMENTATION
    if( stepinfo%converg_lag >= 0.d0 ) then
      stepinfo%cnv_tol(kcnvCorrection, kcnvLagrange, kcnvL2) = stepinfo%converg_lag
      stepinfo%aug_tol(kcnvL2) = stepinfo%converg_lag
    endif
    if( .not. present(cnvparam) ) return
    do inorm = kcnvL2, kcnvMax
      if( cnvparam%given(kcnvCorrection,kcnvLagrange,inorm) ) &
        stepinfo%aug_tol(inorm) = cnvparam%tol(kcnvCorrection,kcnvLagrange,inorm)
      do ig = kcnvTranslation, kcnvLagrange
        do iq = kcnvResidual, kcnvCorrection
          if( .not. cnvparam%given(iq,ig,inorm) ) cycle
          stepinfo%cnv_check(iq,ig,inorm) = cnvparam%check(iq,ig,inorm)
          stepinfo%cnv_tol(iq,ig,inorm) = cnvparam%tol(iq,ig,inorm)
        end do
      end do
    end do
  end subroutine

  subroutine setup_stepInfo_starttime( stepinfos )
    type( step_info ), pointer, intent(inout) :: stepinfos(:) !< step info

    integer :: i

    stepinfos(1)%starttime = 0.d0
    do i=1,size(stepinfos)-1
      stepinfos(i+1)%starttime = stepinfos(i)%starttime + stepinfos(i)%elapsetime
    end do
  end subroutine

  !> Is boundary condition in this step active
  logical function isBoundaryActive( bnd, stepinfo )
    integer, intent(in)           :: bnd      !< group number of boundary condition
    type( step_info ), intent(in) :: stepinfo !< current step info
    isBoundaryActive = .false.
    if( .not. associated( stepinfo%Boundary ) ) return
    if( any( stepinfo%Boundary== bnd ) ) isBoundaryActive = .true.
  end function

  !> Is external load in this step active
  logical function isLoadActive( bnd, stepinfo )
    integer, intent(in)           :: bnd      !< group number of boundary condition
    type( step_info ), intent(in) :: stepinfo !< current step info
    isLoadActive = .false.
    if( .not. associated( stepinfo%Load ) ) return
    if( any( stepinfo%Load == bnd ) ) isLoadActive = .true.
  end function

  !> Is external load in this step removed, decreasing to zero in the step
  logical function isLoadRemoved( bnd, stepinfo )
    integer, intent(in)           :: bnd      !< group number of boundary condition
    type( step_info ), intent(in) :: stepinfo !< current step info
    isLoadRemoved = .false.
    if( .not. associated( stepinfo%LoadRemoved ) ) return
    if( any( stepinfo%LoadRemoved == bnd ) ) isLoadRemoved = .true.
  end function

  !> Is contact condition in this step active
  logical function isContactActive( bnd, stepinfo )
    integer, intent(in)           :: bnd      !< group number of boundary condition
    type( step_info ), intent(in) :: stepinfo !< current step info
    isContactActive = .false.
    if( .not. associated( stepinfo%Contact ) ) return
    if( any( stepinfo%Contact== bnd ) ) isContactActive = .true.
  end function

  !> Is elemact condition in this step active
  logical function isElemActivationActive( bnd, stepinfo )
    integer, intent(in)           :: bnd      !< group number of boundary condition
    type( step_info ), intent(in) :: stepinfo !< current step info
    isElemActivationActive = .false.
    if( .not. associated( stepinfo%ElemActivation ) ) return
    if( any( stepinfo%ElemActivation== bnd ) ) isElemActivationActive = .true.
  end function

  !> Finalizer
  subroutine free_stepInfo( step )
    type(step_info), intent(inout) :: step  !< step info
    if( associated( step%Boundary ) ) deallocate( step%Boundary )
    if( associated( step%Load ) )     deallocate( step%Load )
    if( associated( step%LoadRemoved ) ) deallocate( step%LoadRemoved )
    if( associated( step%Contact ) )  deallocate( step%Contact )
    if( associated( step%ElemActivation ) )    deallocate( step%ElemActivation )
  end subroutine

  !> Initializer
  subroutine init_AincParam( aincparam )
    type( tParamAutoInc ), intent(out) :: aincparam !< auto increment parameter

    aincparam%name      = ''
    aincparam%ainc_Rs   = 0.5d0
    aincparam%ainc_Rl   = 1.75d0
    aincparam%NRbound_s = 0
    aincparam%NRbound_s(knstMAXIT) = 20
    aincparam%NRbound_s(knstSUMIT) = 100
    aincparam%NRbound_s(knstCITER) = 10
    aincparam%NRbound_l = 0
    aincparam%NRbound_l(knstMAXIT) = 10
    aincparam%NRbound_l(knstSUMIT) = 50
    aincparam%NRbound_l(knstCITER) = 5
    aincparam%NRtimes_s = 2
    aincparam%NRtimes_l = 2
    aincparam%ainc_Rc   = 0.25d0
    aincparam%CBbound   = 5
  end subroutine

  !> Initializer
  subroutine init_ConvergParam( cnvparam )
    type( tParamConverg ), intent(out) :: cnvparam !< convergence criteria

    cnvparam%name  = ''
    cnvparam%given = .false.
    cnvparam%check = .false.
    cnvparam%tol   = 0.d0
  end subroutine

end module
