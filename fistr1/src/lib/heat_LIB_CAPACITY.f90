!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
module m_heat_LIB_CAPACITY
  use m_dynamic_mass

contains

  subroutine heat_capacity_C1(etype, nn, ecoord, temperature, surf, lumped, &
      fstrHEAT, IMAT)
    use hecmw
    implicit none
    integer(kind=kint), intent(in) :: etype !< element type
    integer(kind=kint), intent(in) :: nn !< number of elemental nodes
    real(kind=kreal), intent(in) :: temperature(nn) !< temperature
    real(kind=kreal), intent(inout) :: lumped(:) !< mass matrix
    real(kind=kreal) :: ecoord(3, nn)
    real(kind=kreal) :: dx, dy, dz, surf, val, temp(1), length
    real(kind=kreal) :: SPE(1), DEN(1)
    type(fstr_heat) :: fstrHEAT
    integer(kind=kint) :: IMAT
    logical :: ierr

    if(etype == 611)then
      ecoord(1,2) = ecoord(1,3); ecoord(2,2) = ecoord(2,3); ecoord(3,2) = ecoord(3,3)
    endif

    dx = ecoord(1,2) - ecoord(1,1)
    dy = ecoord(2,2) - ecoord(2,1)
    dz = ecoord(3,2) - ecoord(3,1)
    length = dsqrt(dx*dx + dy*dy + dz*dz)
    val = surf*length

    temp(1) = (temperature(1) + temperature(2))*0.5d0
    call fetch_TableData( MC_SPECIFIC_HEAT, fstrHEAT%materials(IMAT)%dict, SPE, ierr, temp )
    call fetch_TableData( MC_DENSITY, fstrHEAT%materials(IMAT)%dict, DEN, ierr, temp )

    lumped(1) = val*SPE(1)*DEN(1)*0.5d0
    lumped(2) = val*SPE(1)*DEN(1)*0.5d0
  end subroutine heat_capacity_C1

  subroutine heat_capacity_C2(etype, nn, ecoord, temperature, thick, lumped, mass, &
      fstrHEAT, IMAT)
    use mMechGauss
    use m_MatMatrix
    use elementInfo
    implicit none
    !type(tGaussStatus), intent(in) :: gausses(:)             !< status of qudrature points
    integer(kind=kint), intent(in) :: etype                  !< element type
    integer(kind=kint), intent(in) :: nn                     !< number of elemental nodes
    real(kind=kreal), intent(in)  :: ecoord(2,nn)           !< coordinates of elemental nodes
    real(kind=kreal), intent(out) :: mass(:,:)              !< mass matrix
    real(kind=kreal), intent(out) :: lumped(:)              !< mass matrix
    real(kind=kreal), intent(in) :: temperature(nn) !< temperature
    integer(kind=kint) :: i, j, LX ! , ntab1, ntab2
    real(kind=kreal) :: naturalCoord(2)
    real(kind=kreal) :: func(nn), thick, temp(1)
    real(kind=kreal) :: det, wg
    real(kind=kreal) :: D(1,1), N(1,nn), DN(1,nn)
    real(kind=kreal) :: gderiv(nn,2)
    real(kind=kreal) :: SPE(1), DEN(1)
    logical :: is_lumped, ierr
    type(fstr_heat) :: fstrHEAT
    integer(kind=kint) :: IMAT

    mass = 0.0d0
    lumped = 0.0d0

    do LX = 1, NumOfQuadPoints(etype)
      call getQuadPoint(etype, LX, naturalCoord)
      call getShapeFunc(etype, naturalCoord, func)
      call getGlobalDeriv(etype, nn, naturalcoord, ecoord, det, gderiv)

      temp(1) = dot_product(func, temperature)
      call fetch_TableData( MC_SPECIFIC_HEAT, fstrHEAT%materials(IMAT)%dict, SPE, ierr, temp )
      call fetch_TableData( MC_DENSITY, fstrHEAT%materials(IMAT)%dict, DEN, ierr, temp )

      D(1,1) = SPE(1)*DEN(1)*thick
      wg = getWeight(etype, LX)*det

      N = 0.0d0
      do i = 1, nn
        N(1,i) = func(i)
      enddo

      DN = matmul(D, N)
      do  j = 1,nn
        do i = 1,nn
          mass(i,j) = mass(i,j) + dot_product(N(:,i), DN(:,j))*wg
        enddo
      enddo 
    enddo

    is_lumped = .true.
    if(is_lumped) call get_lumped_mass(nn, 1, mass, lumped)
  end subroutine heat_capacity_C2

  subroutine heat_capacity_C3(etype, nn, ecoord, temperature, lumped, mass, &
      fstrHEAT, IMAT)
    use mMechGauss
    use m_MatMatrix
    use elementInfo
    implicit none
    !type(tGaussStatus), intent(in) :: gausses(:)             !< status of qudrature points
    integer(kind=kint), intent(in) :: etype                  !< element type
    integer(kind=kint), intent(in) :: nn                     !< number of elemental nodes
    real(kind=kreal), intent(in)  :: ecoord(3,nn)           !< coordinates of elemental nodes
    real(kind=kreal), intent(out) :: mass(:,:)              !< mass matrix
    real(kind=kreal), intent(out) :: lumped(:)              !< mass matrix
    real(kind=kreal), intent(in), optional :: temperature(nn) !< temperature
    type(fstr_heat), intent(in) :: fstrHEAT
    integer(kind=kint), intent(in) :: IMAT
    integer(kind=kint) :: i, j, LX
    real(kind=kreal) :: naturalCoord(3)
    real(kind=kreal) :: func(nn), temp(1)
    real(kind=kreal) :: det, wg
    real(kind=kreal) :: D(1, 1), N(1, nn), DN(1, nn)
    real(kind=kreal) :: gderiv(nn, 3)
    real(kind=kreal) :: SPE(1), DEN(1)
    logical :: is_lumped, ierr

    mass = 0.0d0
    lumped = 0.0d0

    do LX = 1, NumOfQuadPoints(etype)
      call getQuadPoint(etype, LX, naturalCoord)
      call getShapeFunc(etype, naturalCoord, func)
      call getGlobalDeriv(etype, nn, naturalcoord, ecoord, det, gderiv)

      temp(1) = dot_product(func, temperature)
      call fetch_TableData( MC_SPECIFIC_HEAT, fstrHEAT%materials(IMAT)%dict, SPE, ierr, temp )
      call fetch_TableData( MC_DENSITY, fstrHEAT%materials(IMAT)%dict, DEN, ierr, temp )

      D = 0.0d0
      D(1,1) = SPE(1)*DEN(1)
      wg = getWeight(etype, LX)*det

      N = 0.0d0
      do i = 1, nn
        N(1,i) = func(i)
      enddo

      DN = matmul(D, N)
      do j = 1,nn
        do i = 1,nn
          mass(i,j) = mass(i,j) + dot_product(N(:,i), DN(:,j))*wg
        enddo
      enddo
    enddo

    is_lumped = .true.
    if(is_lumped) call get_lumped_mass(nn, 1, mass, lumped)
  end subroutine heat_capacity_C3

  subroutine heat_capacity_shell_731(nn, ecoord, temperature, thick, lumped, mass, &
      fstrHEAT, IMAT)
    use mMechGauss
    use m_MatMatrix
    use elementInfo
    use m_dynamic_mass
    implicit none
    !type(tGaussStatus), intent(in) :: gausses(:)             !< status of qudrature points
    integer(kind=kint), intent(in) :: nn                     !< number of elemental nodes
    real(kind=kreal), intent(in)  :: ecoord(3,nn)           !< coordinates of elemental nodes
    real(kind=kreal), intent(out) :: mass(:,:)              !< mass matrix
    real(kind=kreal), intent(out) :: lumped(:)              !< mass matrix
    real(kind=kreal), intent(in), optional :: temperature(nn) !< temperature
    type(fstr_heat), intent(in) :: fstrHEAT
    integer(kind=kint), intent(in) :: IMAT
    integer(kind=kint) :: i
    real(kind=kreal) :: surf, thick, temp(1)
    real(kind=kreal) :: SPE(1), DEN(1)
    logical :: is_lumped, ierr

    mass = 0.0d0
    lumped = 0.0d0

    surf = get_face3(ecoord)

    do i = 1, nn
      temp(1) = temperature(i)
      call fetch_TableData( MC_SPECIFIC_HEAT, fstrHEAT%materials(IMAT)%dict, SPE, ierr, temp )
      call fetch_TableData( MC_DENSITY, fstrHEAT%materials(IMAT)%dict, DEN, ierr, temp )

      mass(i,i) = mass(i,i) + surf*thick*SPE(1)*DEN(1)/3.0d0
    enddo

    is_lumped = .true.
    if(is_lumped) call get_lumped_mass(nn, 1, mass, lumped)
  end subroutine heat_capacity_shell_731

  subroutine heat_capacity_shell_741(nn, ecoord, temperature, thick, lumped, mass, &
      fstrHEAT, IMAT)
    use mMechGauss
    use m_MatMatrix
    use elementInfo
    implicit none
    !type(tGaussStatus), intent(in) :: gausses(:)             !< status of qudrature points
    integer(kind=kint), intent(in) :: nn                     !< number of elemental nodes
    real(kind=kreal), intent(in)  :: ecoord(3,nn)           !< coordinates of elemental nodes
    real(kind=kreal), intent(out) :: mass(:,:)              !< mass matrix
    real(kind=kreal), intent(out) :: lumped(:)              !< mass matrix
    real(kind=kreal), intent(in), optional :: temperature(nn) !< temperature
    type(fstr_heat), intent(in) :: fstrHEAT
    integer(kind=kint), intent(in) :: IMAT
    integer(kind=kint) :: i, LX, LY
    real(kind=kreal) :: thick, temp(1)
    real(kind=kreal) :: det
    real(kind=kreal) :: SPE(1), DEN(1)
    real(kind=kreal) :: XG(2), RI, SI, RP, SP, RM, SM, HR(4), HS(4)
    real(kind=kreal) :: XR, XS, YR, YS, ZR, ZS
    real(kind=kreal) :: H(4), X(4), Y(4), Z(4)
    logical :: is_lumped, ierr

    mass = 0.0d0
    lumped = 0.0d0

    X(1) = ecoord(1,1); Y(1) = ecoord(2,1); Z(1) = ecoord(3,1)
    X(2) = ecoord(1,2); Y(2) = ecoord(2,2); Z(2) = ecoord(3,2)
    X(3) = ecoord(1,3); Y(3) = ecoord(2,3); Z(3) = ecoord(3,3)
    X(4) = ecoord(1,4); Y(4) = ecoord(2,4); Z(4) = ecoord(3,4)

    XG(1) = -0.5773502691896258D0
    XG(2) = -XG(1)

    do LX = 1, 2
      RI = XG(LX)
      do LY = 1, 2
        SI = XG(LY)
        RP = 1.0d0 + RI
        SP = 1.0d0 + SI
        RM = 1.0d0 - RI
        SM = 1.0d0 - SI

        !C*INTERPOLATION FUNCTION
        H(1) = 0.25d0*RP*SP
        H(2) = 0.25d0*RM*SP
        H(3) = 0.25d0*RM*SM
        H(4) = 0.25d0*RP*SM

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

        temp(1) = 0.0d0
        do i = 1, 4
          temp(1) = temp(1) + temperature(i)*H(i)
        enddo
        call fetch_TableData( MC_SPECIFIC_HEAT, fstrHEAT%materials(IMAT)%dict, SPE, ierr, temp )
        call fetch_TableData( MC_DENSITY, fstrHEAT%materials(IMAT)%dict, DEN, ierr, temp )

        do i = 1, 4
          mass(i,i) = mass(i,i) + SPE(1)*DEN(1)*H(i)*det*thick
        enddo
      enddo
    enddo

    is_lumped = .true.
    if(is_lumped) call get_lumped_mass(nn, 1, mass, lumped)
  end subroutine heat_capacity_shell_741
end module m_heat_LIB_CAPACITY
