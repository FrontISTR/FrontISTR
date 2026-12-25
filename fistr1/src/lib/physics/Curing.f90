!-------------------------------------------------------------------------------
! Copyright (c) 2026 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> This module provides the cure kinetics and the cure shrinkage of thermosetting resins
module mCuring
  use hecmw_util
  use mMaterial
  use mMechGauss
  implicit none

  private
  public :: cure_rate
  public :: cure_integrate
  public :: cure_ln_theta_sh
  public :: updateCureTrial
  public :: updateCureState
  public :: updateCureStress
  public :: updateCureStretch
  public :: updateCureStressTL
  public :: cure_stretch
  public :: cure_stiffness_degree
  public :: cure_element_average
  public :: cure_increment_max

  integer(kind=kint), parameter :: MAX_SUBSTEPS = 1000000
  integer(kind=kint), parameter :: MAX_ITERS = 100
  !> bound of the change of the degree of cure in a substep, which sets the accuracy of the first order integration
  real(kind=kreal), parameter :: DALPHA_SUBSTEP_MAX = 1.d-3

contains

  !> Integrate the trial degree of cure from the converged state over the increment
  subroutine updateCureTrial( gauss, temp, tempn, dtime )
    type(tGaussStatus), intent(inout) :: gauss
    real(kind=kreal), intent(in)      :: temp     !< temperature at the end of the increment
    real(kind=kreal), intent(in)      :: tempn    !< temperature at the start of the increment
    real(kind=kreal), intent(in)      :: dtime    !< time increment

    real(kind=kreal) :: kinetics(7)
    integer(kind=kint) :: ierr
    logical :: lerr

    call fetch_TableData( MC_CURE_KINETICS, gauss%pMaterial%dict, kinetics, lerr )
    if( lerr ) stop "Cure kinetics not defined"
    call cure_integrate( kinetics(1:6), kinetics(7), tempn, temp, dtime, DALPHA_SUBSTEP_MAX, &
      gauss%fstatus(1), gauss%fstatus(2), ierr )
    if( ierr /= 0 ) stop "Integration of the degree of cure failed"
  end subroutine updateCureTrial

  !> Commit the trial degree of cure and the trial stretch of a converged increment
  subroutine updateCureState( gauss )
    type(tGaussStatus), intent(inout) :: gauss
    gauss%fstatus(1) = gauss%fstatus(2)
    if( gauss%pMaterial%nlgeom_flag == TOTALLAG ) gauss%fstatus(3) = gauss%fstatus(4)
  end subroutine updateCureState

  !> Update the stress of the infinitesimal deformation incrementally from the converged state, so that a stiffness
  !> rising with the cure gives no stress from the past strain. The cure shrinkage counts after the gel point.
  subroutine updateCureStress( gauss, D, strain )
    type(tGaussStatus), intent(inout) :: gauss
    real(kind=kreal), intent(in)      :: D(6,6)     !< elastic matrix at the midpoint of the increment
    real(kind=kreal), intent(in)      :: strain(6)  !< total strain less the thermal strain of the increment

    real(kind=kreal) :: alpha_gel, dstrain(6), dstress(6)

    alpha_gel = cure_material_value( gauss%pMaterial, MC_CURE_GEL_POINT )
    dstrain(1:6) = strain(1:6)-gauss%strain_bak(1:6)
    dstrain(1:3) = dstrain(1:3)-cure_ln_theta_sh( max(gauss%fstatus(2), alpha_gel), max(gauss%fstatus(1), alpha_gel), &
      cure_material_value( gauss%pMaterial, MC_CURE_SHRINKAGE ) )
    dstress(1:6) = matmul( D(1:6, 1:6), dstrain(1:6) )
    gauss%stress(1:6) = gauss%stress_bak(1:6)+dstress(1:6)
    gauss%strain_energy = gauss%strain_energy_bak+dot_product( gauss%stress_bak(1:6)+0.5d0*dstress(1:6), dstrain(1:6) )
  end subroutine updateCureStress

  !> Advance the trial logarithm of the isotropic stretch of TOTALLAG from the converged state by the thermal strain
  !> and the cure shrinkage of the increment. The cure shrinkage counts after the gel point.
  subroutine updateCureStretch( gauss, dthermal )
    type(tGaussStatus), intent(inout) :: gauss
    real(kind=kreal), intent(in)      :: dthermal  !< thermal strain of the increment

    real(kind=kreal) :: alpha_gel

    alpha_gel = cure_material_value( gauss%pMaterial, MC_CURE_GEL_POINT )
    gauss%fstatus(4) = gauss%fstatus(3)+dthermal+cure_ln_theta_sh( max(gauss%fstatus(2), alpha_gel), &
      max(gauss%fstatus(1), alpha_gel), cure_material_value( gauss%pMaterial, MC_CURE_SHRINKAGE ) )
  end subroutine updateCureStretch

  !> Trial isotropic stretch of TOTALLAG by the thermal expansion and the cure shrinkage
  real(kind=kreal) function cure_stretch( gauss )
    type(tGaussStatus), intent(in) :: gauss
    cure_stretch = exp( gauss%fstatus(4) )
  end function cure_stretch

  !> Update the 2nd Piola-Kirchhoff stress of TOTALLAG incrementally from the converged state. With the isotropic
  !> stretch theta, the elastic Green-Lagrange strain is Ee = (E+I/2)/theta**2-I/2, and the stress is theta times
  !> that on the stress-free intermediate configuration, which advances by C:(Ee-Ee_n) with the elastic matrix C.
  !> The elastic strain is assumed small. The strain energy is per unit volume of the initial configuration.
  subroutine updateCureStressTL( gauss, D )
    type(tGaussStatus), intent(inout) :: gauss  !< its strain is the total Green-Lagrange strain
    real(kind=kreal), intent(in)      :: D(6,6) !< elastic matrix at the midpoint of the increment over the trial stretch

    real(kind=kreal) :: theta, theta_n, dstrain(6)

    theta_n = exp( gauss%fstatus(3) )
    theta   = exp( gauss%fstatus(4) )
    dstrain(1:6) = gauss%strain(1:6)/theta**2-gauss%strain_bak(1:6)/theta_n**2
    dstrain(1:3) = dstrain(1:3)+0.5d0/theta**2-0.5d0/theta_n**2
    gauss%stress(1:6) = (theta/theta_n)*gauss%stress_bak(1:6)+theta**2*matmul( D(1:6, 1:6), dstrain(1:6) )
    gauss%strain_energy = gauss%strain_energy_bak &
      +0.5d0*dot_product( theta_n**2*gauss%stress_bak(1:6)+theta**2*gauss%stress(1:6), dstrain(1:6) )
  end subroutine updateCureStressTL

  !> Degree of cure at the midpoint of the increment for the elastic constants, which do not change before the gel point
  real(kind=kreal) function cure_stiffness_degree( gauss )
    type(tGaussStatus), intent(in) :: gauss
    real(kind=kreal) :: alpha_gel
    alpha_gel = cure_material_value( gauss%pMaterial, MC_CURE_GEL_POINT )
    cure_stiffness_degree = 0.5d0*( max(gauss%fstatus(1), alpha_gel)+max(gauss%fstatus(2), alpha_gel) )
  end function cure_stiffness_degree

  !> Value of a single-valued curing table of the material, 0 if not defined
  real(kind=kreal) function cure_material_value( matl, key )
    type(tMaterial), intent(in) :: matl
    character(len=*), intent(in) :: key
    real(kind=kreal) :: outa(1)
    logical :: lerr
    call fetch_TableData( key, matl%dict, outa, lerr )
    cure_material_value = 0.d0
    if( .not. lerr ) cure_material_value = outa(1)
  end function cure_material_value

  !> Average of the converged degree of cure over the quadrature points of an element
  real(kind=kreal) function cure_element_average( element )
    type(tElement), intent(in) :: element
    integer(kind=kint) :: i
    cure_element_average = 0.d0
    if( .not. associated(element%gausses) ) return
    if( .not. element%gausses(1)%pMaterial%is_curing ) return
    do i = 1, size(element%gausses)
      cure_element_average = cure_element_average + element%gausses(i)%fstatus(1)
    enddo
    cure_element_average = cure_element_average/size(element%gausses)
  end function cure_element_average

  !> Largest change of the degree of cure over the quadrature points in the increment, counted after the gel point
  real(kind=kreal) function cure_increment_max( elements )
    type(tElement), intent(in) :: elements(:)
    integer(kind=kint) :: i, j
    real(kind=kreal) :: alpha_gel
    cure_increment_max = 0.d0
    do i = 1, size(elements)
      if( .not. associated(elements(i)%gausses) ) cycle
      if( .not. elements(i)%gausses(1)%pMaterial%is_curing ) cycle
      alpha_gel = cure_material_value( elements(i)%gausses(1)%pMaterial, MC_CURE_GEL_POINT )
      do j = 1, size(elements(i)%gausses)
        cure_increment_max = max( cure_increment_max, &
          abs( max(elements(i)%gausses(j)%fstatus(2), alpha_gel)-max(elements(i)%gausses(j)%fstatus(1), alpha_gel) ) )
      enddo
    enddo
  end function cure_increment_max

  !> Kamal's rate (k1+k2*alpha^m)*(1-alpha)^n with Arrhenius k1 and k2, and its derivative with respect to alpha
  subroutine cure_rate( kinetics, toffset, temp, alpha, rate, drate )
    real(kind=kreal), intent(in)  :: kinetics(6)  !< A1, E1/R, A2, E2/R, m, n
    real(kind=kreal), intent(in)  :: toffset      !< absolute temperature at the model temperature 0
    real(kind=kreal), intent(in)  :: temp         !< temperature
    real(kind=kreal), intent(in)  :: alpha        !< degree of cure in [0,1]
    real(kind=kreal), intent(out) :: rate         !< d(alpha)/dt
    real(kind=kreal), intent(out) :: drate        !< d(rate)/d(alpha)

    real(kind=kreal) :: tabs, k1, k2, am, dam, bn, dbn

    tabs = temp + toffset
    k1 = kinetics(1)*exp(-kinetics(2)/tabs)
    k2 = kinetics(3)*exp(-kinetics(4)/tabs)
    ! the clipped bases keep the derivatives finite where m<1 at alpha=0 or n<1 at alpha=1
    am  = alpha**kinetics(5)
    dam = kinetics(5)*max(alpha, tiny(1.d0))**(kinetics(5)-1.d0)
    bn  = (1.d0-alpha)**kinetics(6)
    dbn = -kinetics(6)*max(1.d0-alpha, tiny(1.d0))**(kinetics(6)-1.d0)
    rate  = (k1+k2*am)*bn
    drate = k2*dam*bn + (k1+k2*am)*dbn
  end subroutine cure_rate

  !> Integrate the degree of cure over an increment by the backward Euler method with substeps.
  !> The temperature varies linearly within the increment. Each substep brackets its root
  !> in [alpha, alpha+dalpha_max] and is halved when it cannot.
  subroutine cure_integrate( kinetics, toffset, temp_n, temp_np1, dtime, dalpha_max, alpha_n, alpha_np1, ierr )
    real(kind=kreal), intent(in)    :: kinetics(6)  !< A1, E1/R, A2, E2/R, m, n
    real(kind=kreal), intent(in)    :: toffset      !< absolute temperature at the model temperature 0
    real(kind=kreal), intent(in)    :: temp_n       !< temperature at the start of the increment
    real(kind=kreal), intent(in)    :: temp_np1     !< temperature at the end of the increment
    real(kind=kreal), intent(in)    :: dtime        !< time increment
    real(kind=kreal), intent(in)    :: dalpha_max   !< upper bound of the change of alpha in a substep
    real(kind=kreal), intent(in)    :: alpha_n      !< converged degree of cure
    real(kind=kreal), intent(out)   :: alpha_np1    !< degree of cure at the end of the increment
    integer(kind=kint), intent(out) :: ierr         !< 0: success, 1: too many substeps

    integer(kind=kint) :: nsub
    real(kind=kreal) :: t, h, temp, alpha, anew
    logical :: last, found

    ierr = 0
    alpha_np1 = alpha_n
    if( dtime <= 0.d0 ) return

    alpha = alpha_n
    t = 0.d0
    h = dtime
    nsub = 0
    do
      last = ( h >= dtime-t )
      if( last ) h = dtime-t
      temp = temp_n + (temp_np1-temp_n)*(t+h)/dtime
      call backward_euler_step( kinetics, toffset, temp, h, dalpha_max, alpha, anew, found )
      nsub = nsub+1
      if( nsub > MAX_SUBSTEPS ) then
        ierr = 1
        return
      endif
      if( .not. found ) then
        h = 0.5d0*h
        cycle
      endif
      alpha = anew
      if( last ) exit
      t = t+h
      h = 2.d0*h
    enddo
    alpha_np1 = alpha
  end subroutine cure_integrate

  !> Solve alpha - alpha_s - h*rate(alpha) = 0 in [alpha_s, min(1, alpha_s+dalpha_max)]
  !> by the Newton method safeguarded with bisection
  subroutine backward_euler_step( kinetics, toffset, temp, h, dalpha_max, alpha_s, alpha, found )
    real(kind=kreal), intent(in)  :: kinetics(6)
    real(kind=kreal), intent(in)  :: toffset
    real(kind=kreal), intent(in)  :: temp
    real(kind=kreal), intent(in)  :: h
    real(kind=kreal), intent(in)  :: dalpha_max
    real(kind=kreal), intent(in)  :: alpha_s
    real(kind=kreal), intent(out) :: alpha
    logical, intent(out)          :: found

    integer(kind=kint) :: iter
    real(kind=kreal) :: lo, hi, rate, drate, r, dr, anew

    found = .false.
    alpha = alpha_s
    lo = alpha_s
    hi = min( 1.d0, alpha_s+dalpha_max )

    call cure_rate( kinetics, toffset, temp, hi, rate, drate )
    if( hi-alpha_s-h*rate < 0.d0 ) return

    call cure_rate( kinetics, toffset, temp, lo, rate, drate )
    r = -h*rate
    if( r >= 0.d0 ) then
      found = .true.
      return
    endif

    alpha = lo
    do iter = 1, MAX_ITERS
      dr = 1.d0-h*drate
      anew = alpha
      if( dr > 0.d0 ) anew = alpha-r/dr
      if( anew <= lo .or. anew >= hi ) anew = 0.5d0*(lo+hi)
      if( abs(anew-alpha) <= 1.d-14*max(1.d0, abs(alpha)) ) then
        alpha = anew
        exit
      endif
      alpha = anew
      call cure_rate( kinetics, toffset, temp, alpha, rate, drate )
      r = alpha-alpha_s-h*rate
      if( r < 0.d0 ) then
        lo = alpha
      else
        hi = alpha
      endif
    enddo
    found = .true.
  end subroutine backward_euler_step

  !> Logarithm of the isotropic stretch by cure shrinkage relative to the reference degree of cure.
  !> The volume ratio is (1-s*alpha)/(1-s*alpha_ref) with the volume shrinkage s of the full cure.
  real(kind=kreal) function cure_ln_theta_sh( alpha, alpha_ref, shrinkage )
    real(kind=kreal), intent(in) :: alpha      !< degree of cure
    real(kind=kreal), intent(in) :: alpha_ref  !< degree of cure of the stress-free state
    real(kind=kreal), intent(in) :: shrinkage  !< volume shrinkage of the full cure
    cure_ln_theta_sh = log( (1.d0-shrinkage*alpha)/(1.d0-shrinkage*alpha_ref) )/3.d0
  end function cure_ln_theta_sh

end module mCuring
