!-------------------------------------------------------------------------------
! Copyright (c) 2026 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
! Checks Mohr-Coulomb and Drucker-Prager of !PLASTIC with one strain increment from a hydrostatic stress:
!  - the tangent matrix is the derivative of the stress update, on each part of the yield surfaces
!  - the matrix is symmetric when the friction angle is equal to the dilatancy angle
!  - the stress after the return satisfies the yield condition, written with the friction angle
!  - the plastic strain follows the flow rule, written with the dilatancy angle
!  - the return to the apex, also with zero cohesion, gives the pressure c cot(phi)
!  - the stress stays at the apex in an increment without strain, and so does zero stress with zero cohesion
!  - the API stores the same constants as the control file, and gives back the input, with BILINEAR and MULTILINEAR
! The tolerance of the matrices is 1e-6 of the elastic matrix: the differences are up to 3e-9, which come from the
! convergence of the stress update and the central difference.
program test_plasticity
  use hecmw_util
  use mMaterial
  use mMechGauss
  use m_ElastoPlastic
  use fstr_ctrl_material
  implicit none

  integer(kind=kint), parameter :: MOHR = 2, DRUCKER = 3   ! order of YIELD
  real(kind=kreal), parameter :: PI = 3.14159265358979d0
  real(kind=kreal), parameter :: TOL = 1.d-6
  real(kind=kreal), parameter :: POISSON = 0.2d0
  ! strain increments: between the edges, to the two edges, and to the apex
  real(kind=kreal), parameter :: SURF(6)  = [ 1.2d-3,  2.d-4, -1.6d-3, 1.d-4, 3.d-4, -2.d-4 ]
  real(kind=kreal), parameter :: RIGHT(6) = [ 9.d-3, -6.d-3, -6.d-3, 1.d-5, 2.d-5, -1.d-5 ]
  real(kind=kreal), parameter :: LEFT(6)  = [ 6.d-3,  6.d-3, -9.d-3, 1.d-5, 2.d-5, -1.d-5 ]
  real(kind=kreal), parameter :: APEX(6)  = [ 4.d-3,  2.d-3,  3.d-3, 2.d-4, 1.d-4, -3.d-4 ]
  real(kind=kreal), parameter :: UNIT(6)  = [ 1.d0, 1.d0, 1.d0, 0.d0, 0.d0, 0.d0 ]

  type(tMaterial), target :: matl
  integer(kind=kint) :: nfail, ntest, yield
  real(kind=kreal)   :: youngs, pressure, cohesion, phi, harden, psi

  nfail = 0
  ntest = 0

  call set_material( MOHR, 1.d5, 100.d0, 10.d0, 30.d0, 1.d3, 10.d0 )
  call check_tangent( 'mohr_coulomb_surface', SURF, 1 )
  call check_tangent( 'mohr_coulomb_right_edge', RIGHT, 2 )
  call check_tangent( 'mohr_coulomb_left_edge', LEFT, 3 )
  call check_tangent( 'mohr_coulomb_apex', APEX, 4 )
  ! two principal strains are equal
  call check_tangent( 'mohr_coulomb_triaxial_right_edge', [ 9.d-3, -6.d-3, -6.d-3, 0.d0, 0.d0, 0.d0 ], 2 )
  call check_tangent( 'mohr_coulomb_triaxial_left_edge', [ 6.d-3, 6.d-3, -9.d-3, 0.d0, 0.d0, 0.d0 ], 3 )
  call check_return( 'mohr_coulomb_surface', SURF )
  call check_return( 'mohr_coulomb_right_edge', RIGHT )
  call check_return( 'mohr_coulomb_left_edge', LEFT )
  call check_return( 'mohr_coulomb_apex', APEX )
  call set_material( MOHR, 1.d5, 100.d0, 10.d0, 30.d0, 0.d0, 30.d0 )
  call check_tangent( 'mohr_coulomb_associated_surface', SURF, 1 )
  call check_tangent( 'mohr_coulomb_associated_right_edge', RIGHT, 2 )
  call check_tangent( 'mohr_coulomb_associated_left_edge', LEFT, 3 )
  call check_apex( 'mohr_coulomb', 4, 10.d0/tan(PI/6.d0) )
  ! strains of the order of 1e-7
  call set_material( MOHR, 1.d11, 1.d4, 1.d3, 30.d0, 0.d0, 10.d0 )
  call check_tangent( 'mohr_coulomb_stiff', 1.d-4*SURF, 1 )
  call set_material( MOHR, 1.d5, 100.d0, 0.d0, 30.d0, 0.d0, 30.d0 )
  call check_tangent( 'mohr_coulomb_no_cohesion', SURF, 1 )
  call check_return( 'mohr_coulomb_no_cohesion', SURF )
  call check_apex( 'mohr_coulomb_no_cohesion', 4, 0.d0 )
  call check_no_stress( 'mohr_coulomb_no_cohesion' )

  call set_material( DRUCKER, 1.d5, 100.d0, 10.d0, 30.d0, 1.d3, 10.d0 )
  call check_tangent( 'drucker_prager_surface', LEFT, 1 )
  call check_tangent( 'drucker_prager_apex', 3.d0*APEX, 2 )
  call check_return( 'drucker_prager_surface', LEFT )
  call check_return( 'drucker_prager_apex', 3.d0*APEX )
  call check_api( 'drucker_prager', 'BILINEAR', 1, reshape( [ 10.d0, 30.d0, 1.d3, 10.d0 ], [4,1] ) )
  call check_api( 'drucker_prager_multilinear', 'MULTILINEAR', 2, &
    reshape( [ 30.d0, 10.d0,  10.d0, 0.d0,  15.d0, 5.d-3,  18.d0, 2.d-2 ], [2,4] ) )
  call set_material( DRUCKER, 1.d5, 100.d0, 10.d0, 30.d0, 0.d0, 30.d0 )
  call check_tangent( 'drucker_prager_associated', LEFT, 1 )
  call check_apex( 'drucker_prager', 2, 10.d0/tan(PI/6.d0) )
  call set_material( DRUCKER, 1.d5, 100.d0, 0.d0, 30.d0, 0.d0, 30.d0 )
  call check_tangent( 'drucker_prager_no_cohesion', LEFT, 1 )
  call check_return( 'drucker_prager_no_cohesion', LEFT )
  call check_apex( 'drucker_prager_no_cohesion', 2, 0.d0 )
  call check_no_stress( 'drucker_prager_no_cohesion' )

  call finalizeMaterial( matl )
  write(*,'(a,i0,a,i0)') 'test_plasticity: failed ', nfail, ' of ', ntest
  if( nfail > 0 ) stop 1

contains

  !> The material that the control file reader makes from !ELASTIC and !PLASTIC. The angles are in degrees.
  subroutine set_material( model, e, confinement, c, friction, h, dilatancy )
    integer(kind=kint), intent(in) :: model
    real(kind=kreal), intent(in)   :: e, confinement, c, friction, h, dilatancy
    real(kind=kreal) :: elastic(2,1), plastic(4,1)
    if( ntest > 0 ) call finalizeMaterial( matl )
    call initMaterial( matl )
    elastic(:,1) = [ e, POISSON ]
    plastic(:,1) = [ c, friction, h, dilatancy ]
    if( fstr_ctrl_set_ELASTICITY( matl%mtype, matl%variables, matl%dict, 1, 0, elastic ) /= 0 ) stop 2
    if( fstr_ctrl_set_PLASTICITY( matl%mtype, matl%variables, matl%dict, model, 1, 0, plastic ) /= 0 ) stop 2
    yield = model
    youngs = e
    pressure = confinement
    cohesion = c
    phi = friction*PI/180.d0
    harden = h
    psi = dilatancy*PI/180.d0
  end subroutine set_material

  subroutine report( name, ok, val )
    character(len=*), intent(in) :: name
    logical, intent(in)          :: ok
    real(kind=kreal), intent(in) :: val
    ntest = ntest+1
    if( .not. ok ) nfail = nfail+1
    write(*,'(a,1x,a,a,es12.4)') merge( 'PASS', 'FAIL', ok ), name, ': ', val
  end subroutine report

  subroutine elastic_matrix( D )
    real(kind=kreal), intent(out) :: D(6,6)
    real(kind=kreal) :: lame, shear
    integer(kind=kint) :: i
    shear = youngs/(2.d0*(1.d0+POISSON))
    lame = youngs*POISSON/((1.d0+POISSON)*(1.d0-2.d0*POISSON))
    D = 0.d0
    D(1:3,1:3) = lame
    do i = 1, 3
      D(i,i) = lame+2.d0*shear
      D(i+3,i+3) = shear
    enddo
  end subroutine elastic_matrix

  !> Stress and state after a strain increment from a hydrostatic stress
  subroutine update( dstrain, gauss )
    real(kind=kreal), intent(in)      :: dstrain(6)
    type(tGaussStatus), intent(inout) :: gauss
    real(kind=kreal) :: elastic(6,6)
    if( .not. associated(gauss%pMaterial) ) then
      gauss%pMaterial => matl
      call initGauss( gauss )
    endif
    call elastic_matrix( elastic )
    gauss%stress = -pressure*UNIT + matmul( elastic, dstrain )
    call BackwardEuler( matl, gauss%stress, gauss%plstrain, gauss%istatus(1), gauss%fstatus, gauss%plpotential, 0.d0 )
  end subroutine update

  subroutine tangent( gauss, D )
    type(tGaussStatus), intent(in) :: gauss
    real(kind=kreal), intent(out)  :: D(6,6)
    call calElastoPlasticMatrix( matl, D3, gauss%stress, gauss%istatus(1), gauss%fstatus, gauss%plstrain, D, 0.d0 )
  end subroutine tangent

  subroutine check_tangent( name, dstrain, state )
    character(len=*), intent(in)   :: name
    real(kind=kreal), intent(in)   :: dstrain(6)
    integer(kind=kint), intent(in) :: state     !< expected plastic state
    type(tGaussStatus) :: gauss, plus, minus
    real(kind=kreal)   :: D(6,6), diff(6,6), elastic(6,6), de(6), h
    integer(kind=kint) :: istat, j
    call elastic_matrix( elastic )
    call update( dstrain, gauss )
    call tangent( gauss, D )
    istat = gauss%istatus(1)
    h = 1.d-6*maxval( abs(dstrain) )
    do j = 1, 6
      de = dstrain
      de(j) = dstrain(j)+h
      call update( de, plus )
      de(j) = dstrain(j)-h
      call update( de, minus )
      if( plus%istatus(1) /= istat .or. minus%istatus(1) /= istat ) istat = -1
      diff(:,j) = D(:,j) - (plus%stress-minus%stress)/(2.d0*h)
    enddo
    call report( name//' state', istat == state, dble(istat) )
    ! maxval may skip a NaN
    call report( name//' tangent', all( abs(diff) < TOL*maxval( abs(elastic) ) ), maxval( abs(diff) )/maxval( abs(elastic) ) )
    diff = abs( D-transpose(D) )/maxval( abs(elastic) )
    call report( name//' symmetry', all( diff < 1.d-9 ) .or. phi /= psi, maxval( diff ) )
    call finalizeGauss( gauss )
    call finalizeGauss( plus )
    call finalizeGauss( minus )
  end subroutine check_tangent

  !> Yield condition and flow rule, where ep is the accumulated plastic strain and ev the volume of the plastic strain
  !> Mohr-Coulomb:   (s1-s3) + (s1+s3) sin(phi) = 2 (c + H ep) cos(phi), with the largest s1 and the smallest s3
  !>                 ev / ep = sin(psi)/cos(phi), also on the edges and at the apex
  !> Drucker-Prager: q (3 + sin(phi)) + 6 p sin(phi) = 6 (c + H ep) cos(phi), the cone through the edges of
  !>                 Mohr-Coulomb in triaxial extension
  !>                 ev / ep = sin(psi)/cos(phi) (3+sin(phi))/(3+sin(psi))
  subroutine check_return( name, dstrain )
    use m_utilities, only: eigen3
    character(len=*), intent(in) :: name
    real(kind=kreal), intent(in) :: dstrain(6)
    type(tGaussStatus) :: gauss
    real(kind=kreal)   :: s(3), axes(3,3), dev(6), p, q, c, ep, ev, error
    call update( dstrain, gauss )
    ep = gauss%fstatus(1)
    c = cohesion+harden*ep
    p = sum( gauss%stress(1:3) )/3.d0
    if( yield == MOHR ) then
      call eigen3( gauss%stress, s, axes )
      error = maxval(s)-minval(s) + (maxval(s)+minval(s))*sin(phi) - 2.d0*c*cos(phi)
    else
      dev = gauss%stress - p*UNIT
      q = sqrt( 1.5d0*sum( dev(1:3)**2 ) + 3.d0*sum( dev(4:6)**2 ) )
      error = q*(3.d0+sin(phi)) + 6.d0*p*sin(phi) - 6.d0*c*cos(phi)
    endif
    error = abs(error)/pressure
    call report( name//' yield condition', error < TOL, error )
    ev = sum( dstrain(1:3) ) - (p+pressure)*3.d0*(1.d0-2.d0*POISSON)/youngs
    error = ep*sin(psi)/cos(phi)
    if( yield == DRUCKER ) error = error*(3.d0+sin(phi))/(3.d0+sin(psi))
    error = abs(ev-error)/maxval( abs(dstrain) )
    call report( name//' flow rule', ep > 0.d0 .and. error < TOL, error )
    call finalizeGauss( gauss )
  end subroutine check_return

  !> The return to the apex, and an increment without strain after it
  subroutine check_apex( name, state, tension )
    character(len=*), intent(in)   :: name
    integer(kind=kint), intent(in) :: state     !< plastic state of the apex
    real(kind=kreal), intent(in)   :: tension   !< expected mean stress
    type(tGaussStatus) :: gauss
    real(kind=kreal)   :: diff(6), D(6,6)
    call update( APEX, gauss )
    call report( name//' apex state', gauss%istatus(1) == state, dble(gauss%istatus(1)) )
    diff = abs( gauss%stress - tension*UNIT )/pressure
    call report( name//' apex stress', all( diff < TOL ), maxval( diff ) )
    call updateEPState( gauss )
    call BackwardEuler( matl, gauss%stress, gauss%plstrain, gauss%istatus(1), gauss%fstatus, gauss%plpotential, 0.d0 )
    diff = abs( gauss%stress - tension*UNIT )/pressure
    call report( name//' apex stress without a strain increment', all( diff < TOL ), maxval( diff ) )
    call tangent( gauss, D )
    call report( name//' apex tangent without a strain increment', all( abs(D) < 10.d0*youngs ), maxval( abs(D) ) )
    call finalizeGauss( gauss )
  end subroutine check_apex

  subroutine check_no_stress( name )
    character(len=*), intent(in) :: name
    type(tGaussStatus) :: gauss
    real(kind=kreal)   :: saved
    saved = pressure
    pressure = 0.d0
    call update( 0.d0*UNIT, gauss )
    pressure = saved
    call report( name//' no stress', all( abs(gauss%stress) < 1.d-12 ), maxval( abs(gauss%stress) ) )
    call report( name//' no stress state', gauss%istatus(1) == 0, dble(gauss%istatus(1)) )
    call finalizeGauss( gauss )
  end subroutine check_no_stress

  !> Drucker-Prager from the data lines of !PLASTIC. MULTILINEAR has the angles in the first line, and then the table.
  subroutine check_api( name, harden_name, harden_type, lines )
    use, intrinsic :: iso_c_binding
    use fstr_api_material
    character(len=*), intent(in)   :: name, harden_name
    integer(kind=kint), intent(in) :: harden_type          ! order of HARDEN
    real(kind=kreal), intent(in)   :: lines(:,:)
    type(tMaterial), target :: file, api
    real(c_double) :: given(size(lines)), back(size(lines))
    real(kind=kreal) :: error(M_PLCONST5-M_PLCONST1+1)
    given = reshape( lines, [size(lines)] )
    call initMaterial( file )
    call initMaterial( api )
    if( fstr_ctrl_set_PLASTICITY( file%mtype, file%variables, file%dict, DRUCKER, harden_type, 0, lines ) /= 0 ) stop 2
    call fstr_api_material_set_plastic( c_loc(api), c_char_'DRUCKER-PRAGER'//c_null_char, harden_name//c_null_char, &
      given, max( 1, size(lines,2)-1 ), size(lines,1) )
    error = abs( api%variables(M_PLCONST1:M_PLCONST5) - file%variables(M_PLCONST1:M_PLCONST5) )
    ! maxval may skip a NaN
    call report( name//' constants of the API', all( error < 1.d-12 ), maxval( error ) )
    call fstr_api_material_get_plastic_vars( c_loc(api), back )
    call report( name//' input given back by the API', all( abs(back-given) < 1.d-10 ), maxval( abs(back-given) ) )
    call finalizeMaterial( file )
    call finalizeMaterial( api )
  end subroutine check_api
end program test_plasticity
