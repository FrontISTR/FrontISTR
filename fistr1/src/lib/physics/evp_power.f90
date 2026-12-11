!-------------------------------------------------------------------------------
! Copyright (c) 2026 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> Isotropic, small-strain J2 power-law viscoplasticity, backward Euler.
!> Voigt order: 11,22,33,12,23,31; strain vectors use engineering shear.
module mEvpPower
  use hecmw_util, only: kreal
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: tEvpPower, evp_validate, evp_elastic, evp_update

  type tEvpPower
    real(kind=kreal) :: E = 0.0d0, nu = 0.0d0
    real(kind=kreal) :: rate = 0.0d0, exponent = 1.0d0
    real(kind=kreal) :: a = 0.0d0, b = 1.0d0, c = 1.0d0
  end type tEvpPower

contains

  subroutine evp_validate(mat, ok)
    type(tEvpPower), intent(in) :: mat
    logical, intent(out) :: ok
    ok = all(ieee_is_finite([mat%E, mat%nu, mat%rate, mat%exponent, mat%a, mat%b, mat%c]))
    if (.not. ok) return
    ok = mat%E > 0.0d0 .and. mat%nu > -1.0d0 .and. mat%nu < 0.5d0 .and. &
      mat%rate >= 0.0d0 .and. mat%exponent >= 1.0d0 .and. mat%a >= 0.0d0 .and. &
      mat%b > 0.0d0 .and. mat%c > 0.0d0
  end subroutine evp_validate

  subroutine evp_elastic(mat, C)
    type(tEvpPower), intent(in) :: mat
    real(kind=kreal), intent(out) :: C(6,6)
    real(kind=kreal) :: mu, bulk
    integer :: i
    mu = 0.5d0*mat%E/(1.0d0+mat%nu)
    bulk = mat%E/(3.0d0*(1.0d0-2.0d0*mat%nu))
    C = 0.0d0
    C(1:3,1:3) = bulk-2.0d0*mu/3.0d0
    do i=1,3
      C(i,i) = C(i,i)+2.0d0*mu
      C(i+3,i+3) = mu
    enddo
  end subroutine evp_elastic

  !> ierr: 0 success, 1 invalid input, 2 numerical failure. Committed inputs are immutable.
  subroutine evp_update(mat, strain, dt, ep_n, p_n, stress, tangent, ep, p, ierr)
    type(tEvpPower), intent(in) :: mat
    real(kind=kreal), intent(in) :: strain(6), dt, ep_n(6), p_n
    real(kind=kreal), intent(out) :: stress(6), tangent(6,6), ep(6), p
    integer, intent(out) :: ierr
    real(kind=kreal) :: Ce(6,6), Cdev(6,6), s(6), unit(6), mu, bulk, meanstress
    real(kind=kreal) :: qtr, scale, dpmax, dp, y, x, xlo, xhi, xn, f, df, tol
    real(kind=kreal) :: logg, hard_fraction, logtime, logq, logdpmax, logflow, radial, h, z
    integer :: i, j, iter
    logical :: ok, converged

    ierr = 1
    stress = 0.0d0
    tangent = 0.0d0
    ep = ep_n
    p = p_n
    call evp_validate(mat, ok)
    if (.not. ok) return
    if (.not. all(ieee_is_finite(strain)) .or. .not. all(ieee_is_finite(ep_n))) return
    if (.not. ieee_is_finite(dt) .or. .not. ieee_is_finite(p_n)) return
    if (dt < 0.0d0 .or. p_n < 0.0d0) return
    ierr = 2
    call evp_elastic(mat, Ce)
    if (.not. all(ieee_is_finite(Ce))) return
    stress = matmul(Ce, strain-ep_n)
    if (.not. all(ieee_is_finite(stress))) return
    tangent = Ce
    if (dt == 0.0d0 .or. mat%rate == 0.0d0) then
      ierr = 0
      return
    endif

    mu = 0.5d0*mat%E/(1.0d0+mat%nu)
    bulk = mat%E/(3.0d0*(1.0d0-2.0d0*mat%nu))
    Cdev = Ce
    Cdev(1:3,1:3) = Cdev(1:3,1:3)-bulk
    meanstress = sum(stress(1:3)/3.0d0)
    s = stress
    s(1:3) = s(1:3)-meanstress
    scale = maxval(abs(s))
    logtime = log(dt)+log(mat%rate)
    if (scale == 0.0d0) then
      ! For n=1, the derivative at zero stress is viscous, even though the update is zero.
      if (mat%exponent == 1.0d0) then
        call resistance(mat, p_n, logg, hard_fraction)
        z = log(3.0d0*mu)+logtime-logg
        if (z > 0.0d0) then
          y = exp(-z)/(1.0d0+exp(-z))
        else
          y = 1.0d0/(1.0d0+exp(z))
        endif
        tangent = y*Cdev
        tangent(1:3,1:3) = tangent(1:3,1:3)+bulk
      endif
      ierr = 0
      return
    endif
    unit = s/scale
    qtr = sqrt(1.5d0*(sum(unit(1:3)**2)+2.0d0*sum(unit(4:6)**2)))
    if (scale > huge(scale)/qtr) return
    qtr = scale*qtr
    unit = s/qtr
    dpmax = qtr/(3.0d0*mu)
    if (dpmax <= 0.0d0) return
    logq = log(qtr)
    logdpmax = log(dpmax)

    call resistance(mat, p_n, logg, hard_fraction)
    logflow = logtime+mat%exponent*(logq-logg)
    z = logflow-logdpmax
    ! q <= q_trial and g(p) >= g(p_n), so exp(logflow) bounds the flow.
    ! Only return the elastic predictor when even twice that bound rounds to
    ! zero below the smallest subnormal AND the tangent correction is below
    ! machine precision. This is representational underflow, not a yield cutoff.
    if (logflow+log(2.0d0) < log(tiny(x))+log(epsilon(x))-log(2.0d0)) then
      if (z+log(6.0d0)+log(mat%exponent) < log(epsilon(x)/2.0d0)) then
        ierr = 0
        return
      endif
    endif

    ! Solve for x=log(q/q_trial). This preserves q>=0 without cancellation near
    ! complete relaxation and avoids overflow in (q/g)**n. The material law is unchanged.
    xlo = -1.0d0
    do iter=1,100
      call residual(xlo, f, df)
      if (f >= 0.0d0) exit
      xlo = 2.0d0*xlo
    enddo
    if (iter > 100 .or. .not. ieee_is_finite(f)) return
    xhi = 0.0d0
    x = 0.5d0*xlo
    ! At low stress, x can be hundreds of orders of magnitude closer to zero
    ! than to the lower bracket. An elastic predictor for the viscous increment
    ! supplies an interior initial guess without changing the equation, its
    ! bracket, or its convergence tolerance. Keep even tiny representable flow.
    if (z < -1.0d0) then
      y = exp(z)
      if (y > 0.0d0) x = -y
    endif
    converged = .false.
    do iter=1,200
      call residual(x, f, df)
      if (.not. ieee_is_finite(f) .or. .not. ieee_is_finite(df)) return
      tol = 64.0d0*epsilon(x)*max(1.0d0,abs(logdpmax),abs(logtime),abs(mat%exponent*(logq+x-logg)))
      if (abs(f) <= tol) then
        converged = .true.
        exit
      endif
      if (f > 0.0d0) then
        xlo = x
      else
        xhi = x
      endif
      ! residual returns (1-exp(x))*df/dx, avoiding 1/x overflow when the
      ! representable plastic increment or relative relaxation is subnormal.
      xn = x-f*one_minus_exp(x)/df
      if (xn <= xlo .or. xn >= xhi .or. .not. ieee_is_finite(xn)) xn = 0.5d0*(xlo+xhi)
      if (xn == x) then
        converged = .true.
        exit
      endif
      x = xn
    enddo
    if (.not. converged) return

    y = exp(x)
    dp = dpmax*one_minus_exp(x)
    p = p_n+dp
    call resistance(mat, p, logg, hard_fraction)
    ep(1:3) = ep_n(1:3)+1.5d0*dp*unit(1:3)
    ep(4:6) = ep_n(4:6)+3.0d0*dp*unit(4:6)
    stress = y*s
    stress(1:3) = stress(1:3)+meanstress

    ! dq/dq_trial, differentiated from the same backward-Euler equation.
    h = 0.0d0
    if (p > 0.0d0) h = mat%exponent*mat%b*hard_fraction*(dp/p)
    radial = y*(1.0d0+h)/(y*(1.0d0+h)+mat%exponent*one_minus_exp(x))
    tangent = y*Cdev
    tangent(1:3,1:3) = tangent(1:3,1:3)+bulk
    do j=1,6
      do i=1,6
        tangent(i,j) = tangent(i,j)+3.0d0*mu*(radial-y)*unit(i)*unit(j)
      enddo
    enddo
    if (.not. all(ieee_is_finite(stress)) .or. .not. all(ieee_is_finite(tangent))) return
    if (.not. all(ieee_is_finite(ep)) .or. .not. ieee_is_finite(p)) return
    ierr = 0

  contains

    subroutine residual(xx, value, deriv)
      real(kind=kreal), intent(in) :: xx
      real(kind=kreal), intent(out) :: value, deriv
      real(kind=kreal) :: frac, pp, inc, yy, omy, hard_deriv
      yy = exp(xx)
      omy = one_minus_exp(xx)
      inc = dpmax*omy
      pp = p_n+inc
      call resistance(mat, pp, logg, frac)
      value = logdpmax+log(omy)-logtime-mat%exponent*(logq+xx-logg)
      ! pp>0 at every interior iterate, including b<1 and p_n=0.
      hard_deriv = 0.0d0
      if (frac > 0.0d0 .and. pp > 0.0d0) hard_deriv = mat%b*frac*(inc/pp)*yy
      deriv = -yy-mat%exponent*(omy+hard_deriv)
    end subroutine residual
  end subroutine evp_update

  !> Stable log(a*p**b+c) and fractional hardening contribution, including p=0.
  subroutine resistance(mat, p, logg, fraction)
    type(tEvpPower), intent(in) :: mat
    real(kind=kreal), intent(in) :: p
    real(kind=kreal), intent(out) :: logg, fraction
    real(kind=kreal) :: logh, logc, larger
    logc = log(mat%c)
    logg = logc
    fraction = 0.0d0
    if (mat%a == 0.0d0 .or. p == 0.0d0) return
    logh = log(mat%a)+mat%b*log(p)
    larger = max(logh,logc)
    logg = larger+log(exp(logh-larger)+exp(logc-larger))
    fraction = exp(logh-logg)
  end subroutine resistance

  real(kind=kreal) function one_minus_exp(x) result(value)
    real(kind=kreal), intent(in) :: x
    if (abs(x) < 1.0d-3) then
      value = -x*(1.0d0+x*(0.5d0+x*(1.0d0/6.0d0+x*(1.0d0/24.0d0+x/120.0d0))))
    else
      value = 1.0d0-exp(x)
    endif
  end function one_minus_exp
end module mEvpPower
