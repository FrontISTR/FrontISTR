!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!>  This module contains subroutines used in 3d eigen analysis for
module m_dynamic_mass
  use m_fstr

contains

  subroutine mass_C2(etype, nn, ecoord, gausses, sec_opt, thick, mass, lumped, temperature, is_lumped)
    use mMechGauss
    use m_MatMatrix
    use elementInfo
    implicit none
    type(tGaussStatus), intent(in) :: gausses(:)             !< status of quadrature points
    integer(kind=kint), intent(in) :: etype                  !< element type
    integer(kind=kint), intent(in) :: nn                     !< number of elemental nodes
    real(kind=kreal), intent(in)  :: ecoord(2,nn)           !< coordinates of elemental nodes
    real(kind=kreal), intent(out) :: mass(:,:)              !< mass matrix
    real(kind=kreal), intent(out) :: lumped(:)              !< mass matrix
    real(kind=kreal), intent(in), optional :: temperature(nn) !< temperature
    logical, intent(in), optional :: is_lumped
    type(tMaterial), pointer :: matl !< material information
    integer(kind=kint), parameter :: ndof = 2
    integer(kind=kint) :: i, j, LX, sec_opt
    real(kind=kreal) :: naturalCoord(2)
    real(kind=kreal) :: func(nn), thick
    real(kind=kreal) :: det, wg, rho, PI
    real(kind=kreal) :: D(2,2), N(2, nn*ndof), DN(2, nn*ndof)
    real(kind=kreal) :: gderiv(nn,2)
    logical :: do_lumping

    mass(:,:) = 0.0d0
    lumped = 0.0d0
    matl => gausses(1)%pMaterial

    if(getSectType(sec_opt) == AxisSymmetric) thick = 1.0d0
    PI = 4.d0*atan(1.d0)

    do LX = 1, NumOfQuadPoints(etype)
      call getQuadPoint(etype, LX, naturalCoord)
      call getShapeFunc(etype, naturalCoord, func)
      call getGlobalDeriv(etype, nn, naturalcoord, ecoord, det, gderiv)

      if(present(temperature))then
        !ina(1) = temperature
        !call fetch_TableData(MC_ISOELASTIC, matl%dict, outa, ierr, ina)
        !if(ierr)then
          rho = matl%variables(M_DENSITY)
        !else
        !  rho = outa(1)
        !endif
      else
        !call fetch_TableData(MC_ISOELASTIC, matl%dict, outa, ierr)
        !if(ierr)then
          rho = matl%variables(M_DENSITY)
        !else
        !  rho = outa(1)
        !endif
      endif

      D = 0.0d0
      D(1,1) = rho*thick
      D(2,2) = rho*thick

      wg = getWeight(etype, LX)*det
      if(getSectType(sec_opt) == AxisSymmetric) wg = wg*dot_product(func(1:nn), ecoord(1,1:nn))*2.d0*PI

      N = 0.0d0
      do i = 1, nn
        N(1,2*i-1) = func(i)
        N(2,2*i  ) = func(i)
      enddo

      DN(1:2, 1:nn*ndof) = matmul(D, N(1:2, 1:nn*ndof))
      do  j = 1,nn*ndof
        do i = 1,nn*ndof
          mass(i,j) = mass(i,j) + dot_product(N(:,i), DN(:,j))*wg
        enddo
      enddo
    enddo

    do_lumping = .true.
    if(present(is_lumped)) do_lumping = is_lumped
    if(do_lumping) call get_lumped_mass(nn, ndof, mass, lumped)
  end subroutine mass_C2

  subroutine mass_C3(etype, nn, ecoord, gausses, mass, lumped, temperature, is_lumped)
    use mMechGauss
    use m_MatMatrix
    use elementInfo
    implicit none
    type(tGaussStatus), intent(in) :: gausses(:)             !< status of quadrature points
    integer(kind=kint), intent(in) :: etype                  !< element type
    integer(kind=kint), intent(in) :: nn                     !< number of elemental nodes
    real(kind=kreal), intent(in)  :: ecoord(3,nn)           !< coordinates of elemental nodes
    real(kind=kreal), intent(out) :: mass(:,:)              !< mass matrix
    real(kind=kreal), intent(out) :: lumped(:)              !< mass matrix
    real(kind=kreal), intent(in), optional :: temperature(nn) !< temperature
    logical, intent(in), optional :: is_lumped
    type(tMaterial), pointer :: matl !< material information
    integer(kind=kint), parameter :: ndof = 3
    integer(kind=kint) :: i, j, LX
    real(kind=kreal) :: naturalCoord(3)
    real(kind=kreal) :: func(nn)
    real(kind=kreal) :: det, wg, rho
    real(kind=kreal) :: D(3, 3), N(3, nn*ndof), DN(3, nn*ndof)
    real(kind=kreal) :: gderiv(nn, 3)
    logical :: do_lumping

    mass(:,:) = 0.0d0
    lumped = 0.0d0
    matl => gausses(1)%pMaterial

    do LX = 1, NumOfQuadPoints(etype)
      call getQuadPoint(etype, LX, naturalCoord)
      call getShapeFunc(etype, naturalCoord, func)
      call getGlobalDeriv(etype, nn, naturalcoord, ecoord, det, gderiv)

      if(present(temperature))then
        !ina(1) = temperature
        !call fetch_TableData(MC_ISOELASTIC, matl%dict, outa, ierr, ina)
        !if(ierr)then
          rho = matl%variables(M_DENSITY)
        !else
        !  rho = outa(1)
        !endif
      else
        !call fetch_TableData(MC_ISOELASTIC, matl%dict, outa, ierr)
        !if(ierr)then
          rho = matl%variables(M_DENSITY)
        !else
        !  rho = outa(1)
        !endif
      endif

      D = 0.0d0
      D(1,1) = rho
      D(2,2) = rho
      D(3,3) = rho

      wg = getWeight(etype,LX)*det

      N = 0.0d0
      do i = 1, nn
        N(1,3*i-2) = func(i)
        N(2,3*i-1) = func(i)
        N(3,3*i  ) = func(i)
      enddo

      DN(1:3, 1:nn*ndof) = matmul(D, N(1:3, 1:nn*ndof))
      do  j = 1,nn*ndof
        do i = 1,nn*ndof
          mass(i,j) = mass(i,j) + dot_product(N(:,i), DN(:,j))*wg
        enddo
      enddo
    enddo

    do_lumping = .true.
    if(present(is_lumped)) do_lumping = is_lumped
    if(do_lumping) call get_lumped_mass(nn, ndof, mass, lumped)
  end subroutine mass_C3

  !> nsm is the non-structural mass per unit area
  subroutine mass_S3(surf, thick, rho, nsm, mass)
    implicit none
    real(kind=kreal) :: surf
    real(kind=kreal) :: thick
    real(kind=kreal) :: rho
    real(kind=kreal) :: nsm
    real(kind=kreal), intent(out) :: mass(:,:)
    integer(kint) :: i
    mass = 0.0d0
    do i = 1, 9
      mass(i,i) = surf*(thick*rho + nsm)/3.0d0
    enddo
  end subroutine mass_S3

  !> nsm is the non-structural mass per unit area
  subroutine mass_S4(surf, thick, rho, nsm, mass)
    implicit none
    real(kind=kreal) :: surf
    real(kind=kreal) :: thick
    real(kind=kreal) :: rho
    real(kind=kreal) :: nsm
    real(kind=kreal), intent(out) :: mass(:,:)
    integer(kint) :: i
    mass = 0.0d0
    do i = 1, 12
      mass(i,i) = surf*(thick*rho + nsm)/4.0d0
    enddo
  end subroutine mass_S4

  !> Lumped mass of 611 beams. The rotational inertia rho*(Iy+Iz)*length/2 is given about all
  !> the three axes, so that the diagonal mass does not depend on the direction of the beam.
  !> nsm is the non-structural mass per unit length, which has no rotational inertia.
  subroutine mass_Beam(surf, length, rho, Iy, Iz, nsm, mass)
    implicit none
    real(kind=kreal) :: surf
    real(kind=kreal) :: length
    real(kind=kreal) :: rho
    real(kind=kreal) :: Iy, Iz
    real(kind=kreal) :: nsm
    real(kind=kreal), intent(out) :: mass(:,:)
    integer(kint) :: i
    mass = 0.0d0
    do i = 1, 12
      if( mod(i-1, 6) < 3 ) then
        mass(i,i) = 0.5d0*(surf*rho + nsm)*length
      else
        mass(i,i) = 0.5d0*(Iy + Iz)*length*rho
      endif
    enddo
  end subroutine mass_Beam

  !> Lumped mass of 641 beams, whose nodes 3 and 4 carry the rotations of the nodes 1 and 2
  subroutine mass_Beam_33(surf, length, rho, Iy, Iz, nsm, mass)
    implicit none
    real(kind=kreal) :: surf
    real(kind=kreal) :: length
    real(kind=kreal) :: rho
    real(kind=kreal) :: Iy, Iz
    real(kind=kreal) :: nsm
    real(kind=kreal), intent(out) :: mass(:,:)
    integer(kint) :: i
    mass = 0.0d0
    do i = 1, 12
      if( i <= 6 ) then
        mass(i,i) = 0.5d0*(surf*rho + nsm)*length
      else
        mass(i,i) = 0.5d0*(Iy + Iz)*length*rho
      endif
    enddo
  end subroutine mass_Beam_33

  !> Add the non-structural mass nsm per unit area of 731, 741 and 743 shells to the translations.
  !> The consistent mass integrates nsm*N^T*N on the reference surface, where the interpolation of
  !> the translations has no term of the rotations. The lumped mass distributes nsm*(area) to the
  !> nodes in proportion to the diagonal of the consistent mass, as mass_Shell does.
  subroutine mass_Shell_nsm(etype, nn, elem, nsm, mass, lumped)
    use elementInfo
    implicit none
    integer(kind=kint), intent(in) :: etype, nn
    real(kind=kreal), intent(in) :: elem(3, nn), nsm
    real(kind=kreal), intent(inout) :: mass(:, :), lumped(:)

    integer(kind=kint), parameter :: ndof = 6
    integer(kind=kint) :: lx, a, b, i
    real(kind=kreal) :: naturalcoord(2), shapefunc(nn), shapederiv(nn, 2)
    real(kind=kreal) :: g1(3), g2(3), g3(3), weight, area, totdiag, diag(nn)

    area = 0.0d0
    diag(:) = 0.0d0
    do lx = 1, NumOfQuadPoints(etype)
      call getQuadPoint(etype, lx, naturalcoord)
      call getShapeFunc(etype, naturalcoord, shapefunc)
      call getShapeDeriv(etype, naturalcoord, shapederiv)
      g1 = matmul(elem, shapederiv(:, 1))
      g2 = matmul(elem, shapederiv(:, 2))
      g3(1) = g1(2)*g2(3) - g1(3)*g2(2)
      g3(2) = g1(3)*g2(1) - g1(1)*g2(3)
      g3(3) = g1(1)*g2(2) - g1(2)*g2(1)
      weight = getWeight(etype, lx)*sqrt(dot_product(g3, g3))
      area = area + weight
      do a = 1, nn
        diag(a) = diag(a) + nsm*weight*shapefunc(a)*shapefunc(a)
        do b = 1, nn
          do i = 1, 3
            mass(ndof*(a-1)+i, ndof*(b-1)+i) = mass(ndof*(a-1)+i, ndof*(b-1)+i) &
              + nsm*weight*shapefunc(a)*shapefunc(b)
          enddo
        enddo
      enddo
    enddo

    totdiag = sum(diag)
    do a = 1, nn
      do i = 1, 3
        lumped(ndof*(a-1)+i) = lumped(ndof*(a-1)+i) + diag(a)*nsm*area/totdiag
      enddo
    enddo
  end subroutine mass_Shell_nsm

  subroutine get_lumped_mass(nn, ndof, mass, lumped)
    use hecmw
    implicit none
    integer(kind=kint) :: i, j, nn, ndof
    real(kind=kreal) :: lumped(:), mass(:,:)
    real(kind=kreal) :: diag_mass, total_mass

    total_mass = 0.0d0
    do i = 1, nn*ndof, ndof
      do j = 1, nn*ndof, ndof
        total_mass = total_mass + mass(j,i)
      enddo
    enddo

    diag_mass = 0.0d0
    do i = 1, nn*ndof, ndof
      diag_mass = diag_mass + mass(i,i)
    enddo

    diag_mass = 1.0d0/diag_mass
    do i = 1, nn*ndof
      lumped(i) = lumped(i) + mass(i,i)*total_mass*diag_mass
    enddo

    mass = 0.0d0
    do i = 1, nn*ndof
      mass(i,i) = lumped(i)
    enddo
  end subroutine get_lumped_mass

  function get_length(ecoord)
    use hecmw
    implicit none
    real(kind=kreal) :: get_length, ecoord(3,20)

    get_length = dsqrt( &
      (ecoord(1,2) - ecoord(1,1))**2 + &
      (ecoord(2,2) - ecoord(2,1))**2 + &
      (ecoord(3,2) - ecoord(3,1))**2 )
  end function get_length

  function get_face3(ecoord)
    use hecmw
    implicit none
    real(kind=kreal) :: get_face3, ecoord(3,20)
    real(kind=kreal) :: a1, a2, a3
    real(kind=kreal) :: X(3), Y(3), Z(3)

    X(1) = ecoord(1,1); Y(1) = ecoord(2,1); Z(1) = ecoord(3,1)
    X(2) = ecoord(1,2); Y(2) = ecoord(2,2); Z(2) = ecoord(3,2)
    X(3) = ecoord(1,3); Y(3) = ecoord(2,3); Z(3) = ecoord(3,3)

    a1 = (X(2) - X(1))**2 + (Y(2) - Y(1))**2 + (Z(2) - Z(1))**2
    a2 = (X(1) - X(3))*(X(2) - X(1)) &
     & + (Y(1) - Y(3))*(Y(2) - Y(1)) &
     & + (Z(1) - Z(3))*(Z(2) - Z(1))
    a3 = (X(3) - X(1))**2 + (Y(3) - Y(1))**2 + (Z(3) - Z(1))**2

    get_face3 = 0.5d0*dsqrt(a1*a3 - a2*a2)
  end function get_face3

  function get_face4(ecoord)
    use hecmw
    implicit none
    integer(kind=kint) :: LX, LY
    real(kind=kreal) :: get_face4, ecoord(3,20)
    real(kind=kreal) :: XG(2), RI, SI, RP, SP, RM, SM, HR(4), HS(4)
    real(kind=kreal) :: XR, XS, YR, YS, ZR, ZS
    real(kind=kreal) :: X(4), Y(4), Z(4), det

    X(1) = ecoord(1,1); Y(1) = ecoord(2,1); Z(1) = ecoord(3,1)
    X(2) = ecoord(1,2); Y(2) = ecoord(2,2); Z(2) = ecoord(3,2)
    X(3) = ecoord(1,3); Y(3) = ecoord(2,3); Z(3) = ecoord(3,3)
    X(4) = ecoord(1,4); Y(4) = ecoord(2,4); Z(4) = ecoord(3,4)

    XG(1) = -0.5773502691896258D0
    XG(2) = -XG(1)
    get_face4 = 0.0d0

    do LX = 1, 2
      RI = XG(LX)
      do LY = 1, 2
        SI = XG(LY)
        RP = 1.0d0 + RI
        SP = 1.0d0 + SI
        RM = 1.0d0 - RI
        SM = 1.0d0 - SI

        !C*  FOR R-COORDINATE
        HR(1) =  0.25d0*SP
        HR(2) = -0.25d0*SP
        HR(3) = -0.25d0*SM
        HR(4) =  0.25d0*SM

        !C*  FOR S-COORDINATE
        HS(1) =  0.25d0*RP
        HS(2) =  0.25d0*RM
        HS(3) = -0.25d0*RM
        HS(4) = -0.25d0*RP

        !C*JACOBI MATRIX
        XR = HR(1)*X(1) + HR(2)*X(2) + HR(3)*X(3) + HR(4)*X(4)
        XS = HS(1)*X(1) + HS(2)*X(2) + HS(3)*X(3) + HS(4)*X(4)
        YR = HR(1)*Y(1) + HR(2)*Y(2) + HR(3)*Y(3) + HR(4)*Y(4)
        YS = HS(1)*Y(1) + HS(2)*Y(2) + HS(3)*Y(3) + HS(4)*Y(4)
        ZR = HR(1)*Z(1) + HR(2)*Z(2) + HR(3)*Z(3) + HR(4)*Z(4)
        ZS = HS(1)*Z(1) + HS(2)*Z(2) + HS(3)*Z(3) + HS(4)*Z(4)

        det = (YR*ZS - ZR*YS)**2 + (ZR*XS - XR*ZS)**2 + (XR*YS - YR*XS)**2
        det = dsqrt(det)

        get_face4 = get_face4 + det
      enddo
    enddo
  end function get_face4

end module m_dynamic_mass
