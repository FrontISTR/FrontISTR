!-------------------------------------------------------------------------------
! Copyright (c) 2026 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
! Checks mCuring against reference solutions of the cure kinetics:
!  - d(alpha)/dt = k(1-alpha)   : alpha = 1-(1-alpha0)exp(-kt), first order in the time step
!  - d(alpha)/dt = k(1-alpha)^2 : alpha = kt/(1+kt) from alpha0 = 0, first order in the time step
!  - one large increment split into substeps by the bound of the change of alpha
!  - Kamal's model with m = 2 in one increment of 15, isothermal and with a temperature ramp,
!    against a fine Runge-Kutta solution (alpha = 0.32; a single backward Euler step gives 0.81)
!  - the logarithmic stretch of the cure shrinkage
program test_curing
  use hecmw_util
  use mCuring
  implicit none

  integer(kind=kint) :: nfail, ntest

  nfail = 0
  ntest = 0

  call check_order( 'first_order', [0.7d0, 0.d0, 0.d0, 0.d0, 1.d0, 1.d0], 0.1d0, 1 )
  call check_order( 'second_order', [0.7d0, 0.d0, 0.d0, 0.d0, 1.d0, 2.d0], 0.d0, 2 )
  call check_arrhenius_substeps()
  call check_kamal( 'kamal_isothermal', [1.d-2, 0.d0, 1.d0, 0.d0, 2.d0, 1.5d0], 0.d0, 0.d0 )
  ! the same rates as above at temperature 0
  call check_kamal( 'kamal_ramp', [1.d-2*exp(500.d0/273.15d0), 500.d0, exp(500.d0/273.15d0), 500.d0, 2.d0, 1.5d0], &
    -20.d0, 20.d0 )
  call check_shrinkage()

  write(*,'(a,i0,a,i0)') 'test_curing: failed ', nfail, ' of ', ntest
  if( nfail > 0 ) stop 1

contains

  real(kind=kreal) function exact( kind, k, alpha0, t )
    integer(kind=kint), intent(in) :: kind
    real(kind=kreal), intent(in)   :: k, alpha0, t
    if( kind == 1 ) then
      exact = 1.d0-(1.d0-alpha0)*exp(-k*t)
    else
      exact = k*t/(1.d0+k*t)
    endif
  end function exact

  subroutine report( name, ok, detail )
    character(len=*), intent(in) :: name, detail
    logical, intent(in)          :: ok
    ntest = ntest+1
    if( ok ) then
      write(*,'(a,a,a,a)') 'PASS ', name, ': ', detail
    else
      nfail = nfail+1
      write(*,'(a,a,a,a)') 'FAIL ', name, ': ', detail
    endif
  end subroutine report

  real(kind=kreal) function integrate( kinetics, alpha0, tend, nstep, dalpha_max, temp_s, temp_e ) result(alpha)
    real(kind=kreal), intent(in)   :: kinetics(6), alpha0, tend, dalpha_max, temp_s, temp_e
    integer(kind=kint), intent(in) :: nstep
    integer(kind=kint) :: i, ierr
    real(kind=kreal) :: dt, a, t0, t1
    dt = tend/nstep
    alpha = alpha0
    do i = 1, nstep
      t0 = temp_s+(temp_e-temp_s)*(i-1)/nstep
      t1 = temp_s+(temp_e-temp_s)*i/nstep
      call cure_integrate( kinetics, 273.15d0, t0, t1, dt, dalpha_max, alpha, a, ierr )
      if( ierr /= 0 ) stop 'cure_integrate failed'
      alpha = a
    enddo
  end function integrate

  subroutine check_order( name, kinetics, alpha0, kind )
    character(len=*), intent(in)   :: name
    real(kind=kreal), intent(in)   :: kinetics(6), alpha0
    integer(kind=kint), intent(in) :: kind
    integer(kind=kint) :: i
    real(kind=kreal) :: err(4), ratio
    character(len=128) :: detail
    logical :: ok
    ok = .true.
    do i = 1, 4
      err(i) = abs( integrate( kinetics, alpha0, 2.d0, 10*2**(i-1), 1.d0, 0.d0, 0.d0 ) &
        - exact( kind, kinetics(1), alpha0, 2.d0 ) )
    enddo
    do i = 2, 4
      ratio = err(i-1)/err(i)
      if( ratio < 1.9d0 .or. ratio > 2.1d0 ) ok = .false.
    enddo
    write(detail,'(a,4(1pe10.3))') 'errors for 10,20,40,80 steps', err
    call report( name, ok, trim(detail) )
  end subroutine check_order

  subroutine check_arrhenius_substeps()
    real(kind=kreal) :: kinetics(6), k, alpha, err
    character(len=128) :: detail
    kinetics = [2.d0, 300.d0, 0.d0, 0.d0, 1.d0, 1.d0]
    k = kinetics(1)*exp(-kinetics(2)/(100.d0+273.15d0))
    alpha = integrate( kinetics, 0.1d0, 2.d0, 1, 1.d-3, 100.d0, 100.d0 )
    err = abs( alpha-exact( 1, k, 0.1d0, 2.d0 ) )
    write(detail,'(a,1pe10.3)') 'one increment, dalpha_max=1e-3, error', err
    call report( 'arrhenius_substeps', err < 1.d-3, trim(detail) )
  end subroutine check_arrhenius_substeps

  subroutine check_kamal( name, kinetics, temp_s, temp_e )
    character(len=*), intent(in) :: name
    real(kind=kreal), intent(in) :: kinetics(6), temp_s, temp_e
    real(kind=kreal) :: ref, alpha, err
    character(len=128) :: detail
    ref = runge_kutta( kinetics, 0.d0, 15.d0, 200000, temp_s, temp_e )
    alpha = integrate( kinetics, 0.d0, 15.d0, 1, 1.d-3, temp_s, temp_e )
    err = abs( alpha-ref )
    write(detail,'(a,f10.6,a,f10.6)') 'one increment of 15, dalpha_max=1e-3, alpha=', alpha, ', reference=', ref
    call report( name, err < 1.d-2, trim(detail) )
  end subroutine check_kamal

  real(kind=kreal) function runge_kutta( kinetics, alpha0, tend, nstep, temp_s, temp_e ) result(alpha)
    real(kind=kreal), intent(in)   :: kinetics(6), alpha0, tend, temp_s, temp_e
    integer(kind=kint), intent(in) :: nstep
    integer(kind=kint) :: i
    real(kind=kreal) :: h, t, r1, r2, r3, r4
    h = tend/nstep
    alpha = alpha0
    do i = 1, nstep
      t = (i-1)*h
      r1 = rate_at( kinetics, temp_s+(temp_e-temp_s)*t/tend, alpha )
      r2 = rate_at( kinetics, temp_s+(temp_e-temp_s)*(t+0.5d0*h)/tend, alpha+0.5d0*h*r1 )
      r3 = rate_at( kinetics, temp_s+(temp_e-temp_s)*(t+0.5d0*h)/tend, alpha+0.5d0*h*r2 )
      r4 = rate_at( kinetics, temp_s+(temp_e-temp_s)*(t+h)/tend, alpha+h*r3 )
      alpha = alpha+h*(r1+2.d0*r2+2.d0*r3+r4)/6.d0
    enddo
  end function runge_kutta

  real(kind=kreal) function rate_at( kinetics, temp, alpha )
    real(kind=kreal), intent(in) :: kinetics(6), temp, alpha
    real(kind=kreal) :: drate
    call cure_rate( kinetics, 273.15d0, temp, min(max(alpha, 0.d0), 1.d0), rate_at, drate )
  end function rate_at

  subroutine check_shrinkage()
    real(kind=kreal) :: v1, v2
    character(len=128) :: detail
    v1 = cure_ln_theta_sh( 1.d0, 0.d0, 0.05d0 )
    v2 = cure_ln_theta_sh( 0.6d0, 0.6d0, 0.05d0 )
    write(detail,'(a,f10.6,a,1pe10.3)') 'full cure of s=0.05:', v1, ', at the reference:', v2
    call report( 'shrinkage', abs(v1-log(0.95d0)/3.d0) < 1.d-14 .and. abs(v2) < 1.d-14, trim(detail) )
  end subroutine check_shrinkage

end program test_curing
