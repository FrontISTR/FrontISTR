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
  public :: cure_element_average

  integer(kind=kint), parameter :: MAX_SUBSTEPS = 1000000
  integer(kind=kint), parameter :: MAX_ITERS = 100
  !> bound of the change of the degree of cure in a substep, which sets the accuracy of the first order integration
  real(kind=kreal), parameter :: DALPHA_MAX = 1.d-3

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
    call cure_integrate( kinetics(1:6), kinetics(7), tempn, temp, dtime, DALPHA_MAX, &
      gauss%fstatus(1), gauss%fstatus(2), ierr )
    if( ierr /= 0 ) stop "Integration of the degree of cure failed"
  end subroutine updateCureTrial

  !> Commit the trial degree of cure of a converged increment
  subroutine updateCureState( gauss )
    type(tGaussStatus), intent(inout) :: gauss
    gauss%fstatus(1) = gauss%fstatus(2)
  end subroutine updateCureState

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
