!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!>   This module provide common functions of 3D truss elements
module m_static_LIB_1d
  use hecmw, only : kint, kreal, HECMW_EXIT_MODEL
  use elementInfo
  use m_fstr, only : fstr_abort
  use mMechGauss
  use m_MatMatrix
  implicit none

contains
  !
  !=====================================================================*
  !  STF_C1
  !=====================================================================*
  !>  This subroutine calculate stiff matrix of 2-nodes truss element
  subroutine STF_C1( nn,ecoord,area,gausses,stiff, u ,temperature )
    integer(kind=kint), intent(in)  :: nn                  !< number of elemental nodes
    real(kind=kreal),   intent(in)  :: ecoord(3,nn)        !< coordinates of elemental nodes
    real(kind=kreal),   intent(in)  :: area                !< section area
    type(tGaussStatus), intent(in)  :: gausses(:)          !< status of quadrature points
    real(kind=kreal),   intent(out) :: stiff(:,:)          !< stiff matrix
    real(kind=kreal),   intent(in), optional :: u(:,:)     !< nodal displacement
    real(kind=kreal),   intent(in), optional :: temperature(nn)     !< temperature

    real(kind=kreal) llen, llen0, elem(3,nn)
    logical :: ierr
    real(kind=kreal) ina(1), outa(1), direc(3), direc0(3), coeff, strain
    integer(kind=kint) :: i,j

    ! we suppose the same material type in the element
    if( present(u) ) then
      elem(:,:) = ecoord(:,:) + u(:,:)
    else
      elem(:,:) = ecoord(:,:)
    endif

    direc = elem(:,2)-elem(:,1)
    llen = dsqrt( dot_product(direc, direc) )
    direc = direc/llen
    direc0 = ecoord(:,2)-ecoord(:,1)
    llen0 = dsqrt( dot_product(direc0, direc0) )

    if( present(temperature) ) then
      ina(1) = 0.5d0*(temperature(1)+temperature(2))
      call fetch_TableData( MC_ISOELASTIC, gausses(1)%pMaterial%dict, outa, ierr, ina )
    else
      call fetch_TableData( MC_ISOELASTIC, gausses(1)%pMaterial%dict, outa, ierr )
    endif
    if( ierr ) outa(1) = gausses(1)%pMaterial%variables(M_YOUNGS)
    coeff = outa(1)*area*llen0/(llen*llen)
    strain = gausses(1)%strain(1)

    stiff(:,:) = 0.d0
    do i=1,3
      stiff(i,i) = coeff*strain
      do j=1,3
        stiff(i,j) = stiff(i,j) + coeff*(1.d0-2.d0*strain)*direc(i)*direc(j)
      enddo
    enddo

    stiff(4:6,1:3) = -stiff(1:3,1:3)
    stiff(1:3,4:6) = transpose(stiff(4:6,1:3))
    stiff(4:6,4:6) = stiff(1:3,1:3)

  end subroutine STF_C1

  !
  !> Update strain and stress inside element
  !---------------------------------------------------------------------*
  subroutine UPDATE_C1( nn, ecoord, area, u, du, qf ,gausses, reftemp, TT, T0 )
    !---------------------------------------------------------------------*
    use m_fstr
    ! I/F VARIABLES
    integer(kind=kint), intent(in)     :: nn              !< \param [in] number of elemental nodes
    real(kind=kreal),   intent(in)     :: ecoord(3,nn)    !< \param [in] coordinates of elemental nodes
    real(kind=kreal),   intent(in)     :: area            !< section area
    real(kind=kreal),   intent(in)     :: u(3,nn)         !< \param [in] nodal displacements
    real(kind=kreal),   intent(in)     :: du(3,nn)       !< \param [in] nodal displacement ( solutions of solver )
    real(kind=kreal),   intent(out)    :: qf(nn*3)        !< \param [out] Internal Force
    type(tGaussStatus), intent(inout)  :: gausses(:)      !< \param [out] status of quadrature points
    real(kind=kreal),   intent(in)     :: reftemp         !< reference temperature
    real(kind=kreal),   intent(in), optional :: TT(nn)    !< current temperature
    real(kind=kreal),   intent(in), optional :: T0(nn)    !< reference temperature

    ! LOCAL VARIABLES
    real(kind=kreal)   :: direc(3), direc0(3)
    real(kind=kreal)   :: llen, llen0, ina(1), outa(1)
    real(kind=kreal)   :: elem(3,nn)
    real(kind=kreal)   :: young
    real(kind=kreal)   :: ttc, tt0, alp, alp0, epsth
    logical            :: ierr

    qf(:)              = 0.d0
    ! we suppose the same material type in the element
    elem(:,:) = ecoord(:,:) + u(:,:) + du(:,:)

    direc = elem(:,2)-elem(:,1)
    llen = dsqrt( dot_product(direc, direc) )
    direc = direc/llen
    direc0 = ecoord(:,2)-ecoord(:,1)
    llen0 = dsqrt( dot_product(direc0, direc0) )

    epsth = 0.d0
    if( present(tt) .and. present(t0) ) then
      ttc = 0.5d0*(TT(1)+TT(2))
      tt0 = 0.5d0*(T0(1)+T0(2))

      ina(1) = ttc
      call fetch_TableData( MC_ISOELASTIC, gausses(1)%pMaterial%dict, outa, ierr, ina )
      if( ierr ) outa(1) = gausses(1)%pMaterial%variables(M_YOUNGS)
      young = outa(1)

      call fetch_TableData( MC_THERMOEXP, gausses(1)%pMaterial%dict, outa(:), ierr, ina )
      if( ierr ) outa(1) = gausses(1)%pMaterial%variables(M_EXPANSION)
      alp = outa(1)

      ina(1) = tt0
      call fetch_TableData( MC_THERMOEXP, gausses(1)%pMaterial%dict, outa(:), ierr, ina )
      if( ierr ) outa(1) = gausses(1)%pMaterial%variables(M_EXPANSION)
      alp0 = outa(1)

      epsth=alp*(ttc-reftemp)-alp0*(tt0-reftemp)
    else
      call fetch_TableData( MC_ISOELASTIC, gausses(1)%pMaterial%dict, outa, ierr )
      if( ierr ) outa(1) = gausses(1)%pMaterial%variables(M_YOUNGS)
      young = outa(1)
    endif

    gausses(1)%strain(1) = dlog(llen/llen0)
    gausses(1)%stress(1) = young*(gausses(1)%strain(1)-epsth)

    gausses(1)%strain_energy = 0.5d0*gausses(1)%stress(1)*gausses(1)%strain(1)*area*llen0

    !set stress and strain for output
    gausses(1)%strain_out(1) = gausses(1)%strain(1)
    gausses(1)%stress_out(1) = gausses(1)%stress(1)

    qf(1) = gausses(1)%stress(1)*area*llen0/llen
    qf(1:3) = -qf(1)*direc
    qf(4:6) = -qf(1:3)

  end subroutine UPDATE_C1

  !----------------------------------------------------------------------*
  subroutine NodalStress_C1(NN,gausses,ndstrain,ndstress)
    !----------------------------------------------------------------------*
    !
    ! Calculate Strain and Stress increment of solid elements
    !
    integer(kind=kint), intent(in) :: NN
    type(tGaussStatus), intent(in) :: gausses(:)
    real(kind=kreal), intent(out)  :: ndstrain(NN,6)
    real(kind=kreal), intent(out)  :: ndstress(NN,6)

    ndstrain(1,1:6) = gausses(1)%strain(1:6)
    ndstress(1,1:6) = gausses(1)%stress(1:6)
    ndstrain(2,1:6) = gausses(1)%strain(1:6)
    ndstress(2,1:6) = gausses(1)%stress(1:6)

  end subroutine

  !----------------------------------------------------------------------*
  subroutine ElementStress_C1(gausses,strain,stress)
    !----------------------------------------------------------------------*
    !
    ! Calculate Strain and Stress increment of solid elements
    !
    type(tGaussStatus), intent(in) :: gausses(:)
    real(kind=kreal), intent(out)  :: strain(6)
    real(kind=kreal), intent(out)  :: stress(6)


    strain(:) = gausses(1)%strain(1:6)
    stress(:) = gausses(1)%stress(1:6)

  end subroutine

  !----------------------------------------------------------------------*
  !> Nodal force of !DLOAD on the line elements of two nodes: 301 trusses, and 611 and 641 beams. The body force on
  !> the axis is integrated with the linear shape functions into the translations of the nodes 1 and 2, which are
  !> dof 1-3 of the first two nodes. The rotations of beams (dof 4-6 of 611, the nodes 3 and 4 of 641) take no load.
  subroutine DL_C1(nn, ndof, xx, yy, zz, rho, area, ltype, params, &
      vect, nsize)
    !----------------------------------------------------------------------*
    !**  SET DLOAD
    !   BX   LTYPE=1  :BODY FORCE IN X-DIRECTION
    !   BY   LTYPE=2  :BODY FORCE IN Y-DIRECTION
    !   BZ   LTYPE=3  :BODY FORCE IN Z-DIRECTION
    !   GRAV LTYPE=4  :GRAVITY FORCE
    !   CENT LTYPE=5  :CENTRIFUGAL LOAD
    ! I/F VARIABLES
    integer(kind = kint), intent(in)  :: nn, ndof
    real(kind = kreal), intent(in)    :: xx(:), yy(:), zz(:)
    real(kind = kreal), intent(in)    :: params(0:6)
    real(kind = kreal), intent(inout) :: vect(:)
    real(kind = kreal) :: rho, area
    integer(kind = kint) :: ltype, nsize
    ! LOCAL VARIABLES
    integer(kind = kint) :: i
    real(kind = kreal) :: val, volume, elem(3,2), radial(3), body_force(3,2)
    !--------------------------------------------------------------------
    val = params(0)
    elem(1,1:2) = xx(1:2)
    elem(2,1:2) = yy(1:2)
    elem(3,1:2) = zz(1:2)
    volume = area*dsqrt( sum( ( elem(1:3,2)-elem(1:3,1) )**2 ) )

    body_force(1:3,1:2) = 0.0D0
    select case( ltype )
    case( 1, 2, 3 )
      body_force(ltype,1:2) = val
    case( 4 )
      do i = 1, 2
        body_force(1:3,i) = rho*val*params(1:3)/dsqrt( sum( params(1:3)**2 ) )
      end do
    case( 5 )
      do i = 1, 2
        radial(1:3) = elem(1:3,i) - params(1:3)
        radial(1:3) = radial(1:3) - dot_product( radial(1:3), params(4:6) )/sum( params(4:6)**2 )*params(4:6)
        body_force(1:3,i) = rho*val*dabs(val)*radial(1:3)
      end do
    case default
      ! These elements have no face, and the section does not give the width that takes the pressure.
      ! Remove this stop when the load per unit length is supported.
      write(*,*) '###ERROR### : The pressure of !DLOAD on trusses and beams is not supported yet.'
      write(*,*) ' Give it to an element group without the elements 301, 611 and 641'
      call fstr_abort( HECMW_EXIT_MODEL )
    end select

    nsize = nn*ndof
    vect(1:nsize) = 0.0D0
    vect(1:3) = volume*( 2.0D0*body_force(1:3,1) + body_force(1:3,2) )/6.0D0
    vect(ndof+1:ndof+3) = volume*( body_force(1:3,1) + 2.0D0*body_force(1:3,2) )/6.0D0
  end subroutine

  !----------------------------------------------------------------------*
  subroutine truss_diag_modify(hecMAT,hecMESH)
    !----------------------------------------------------------------------*
    !
    use hecmw
    type (hecmwST_matrix)     :: hecMAT
    type (hecmwST_local_mesh) :: hecMESH
    integer(kind=kint) :: itype, is, iE, ic_type, icel, jS, j, n

    do itype = 1, hecMESH%n_elem_type
      ic_type = hecMESH%elem_type_item(itype)
      if(ic_type == 301)then
        is = hecMESH%elem_type_index(itype-1) + 1
        iE = hecMESH%elem_type_index(itype  )
        do icel = is, iE
          jS = hecMESH%elem_node_index(icel-1)
          do j=1,2
            n = hecMESH%elem_node_item(jS+j)
            if( hecMAT%D(9*n-8) == 0.0d0)then
              hecMAT%D(9*n-8) = 1.0d0
            endif
            if( hecMAT%D(9*n-4) == 0.0d0)then
              hecMAT%D(9*n-4) = 1.0d0
            endif
            if( hecMAT%D(9*n  ) == 0.0d0)then
              hecMAT%D(9*n  ) = 1.0d0
            endif
          enddo
        enddo
      endif
    enddo

  end subroutine

  !>  This subroutine calculate stiff matrix of 2-nodes connector element
  subroutine STF_CONNECTOR( nn, ecoord, gausses, stiff, cdsys_ID, coords, u )
    use m_common_struct
    integer(kind=kint), intent(in)  :: nn                  !< number of elemental nodes
    real(kind=kreal),   intent(in)  :: ecoord(3,nn)        !< coordinates of elemental nodes
    type(tGaussStatus), intent(in)  :: gausses(:)          !< status of quadrature points
    real(kind=kreal),   intent(out) :: stiff(:,:)          !< stiff matrix
    integer(kind=kint), intent(in)  :: cdsys_ID
    real(kind=kreal),   intent(inout) :: coords(3,3)       !< variables to define local coordinate system
    real(kind=kreal),   intent(in)  :: u(:,:)              !< nodal displacement

    integer(kind=kint) :: serr
    real(kind=kreal)   :: coordsys(3,3)

    coordsys = reshape( (/1.d0,0.d0,0.d0, 0.d0,1.d0,0.d0, 0.d0,0.d0,1.d0/), (/3,3/) )
    if( cdsys_ID > 0 ) call set_localcoordsys( coords, g_LocalCoordSys(cdsys_ID), coordsys, serr )

    stiff(:,:) = 0.d0

    ! if spring_d is assigned, add the stiffness to stiff
    if( getNumOfSpring_dParam( gausses(1)%pMaterial ) > 0 ) then
      call STF_SPRING_D( gausses, stiff, coordsys )
    endif

    ! if spring_a is assigned, add the stiffness to stiff
    if( getNumOfSpring_aParam( gausses(1)%pMaterial ) > 0 ) then
      call STF_SPRING_A( gausses, ecoord, u, stiff )
    endif

  end subroutine

  !>  This subroutine calculate damping matrix of 2-nodes connector element
  subroutine DMP_CONNECTOR( nn, ecoord, gausses, damping, cdsys_ID, coords, u )
    use m_common_struct
    integer(kind=kint), intent(in)  :: nn                  !< number of elemental nodes
    real(kind=kreal),   intent(in)  :: ecoord(3,nn)        !< coordinates of elemental nodes
    type(tGaussStatus), intent(in)  :: gausses(:)          !< status of quadrature points
    real(kind=kreal),   intent(out) :: damping(:,:)        !< damping matrix
    integer(kind=kint), intent(in)  :: cdsys_ID
    real(kind=kreal),   intent(inout) :: coords(3,3)       !< variables to define local coordinate system
    real(kind=kreal),   intent(in)  :: u(:,:)              !< nodal displacement

    integer(kind=kint) :: serr
    real(kind=kreal)   :: coordsys(3,3)

    coordsys = reshape( (/1.d0,0.d0,0.d0, 0.d0,1.d0,0.d0, 0.d0,0.d0,1.d0/), (/3,3/) )
    if( cdsys_ID > 0 ) call set_localcoordsys( coords, g_LocalCoordSys(cdsys_ID), coordsys, serr )

    damping(:,:) = 0.d0

    ! if dashpot_d is assigned, calculate the damping matrix
    if( getNumOfDashpot_dParam( gausses(1)%pMaterial ) > 0 ) then
      call STF_DASHPOT_D( gausses, damping, coordsys )
    endif

    ! if dashpot_a is assigned, calculate the damping matrix
    if( getNumOfDashpot_aParam( gausses(1)%pMaterial ) > 0 ) then 
      call STF_DASHPOT_A( gausses, ecoord, u, damping )
    endif

  end subroutine

  !> Update strain and stress inside spring element
  !---------------------------------------------------------------------*
  subroutine UPDATE_CONNECTOR( nn, ecoord, u, du, cdsys_ID, coords, qf ,gausses )
    !---------------------------------------------------------------------*
    use m_fstr
    ! I/F VARIABLES
    integer(kind=kint), intent(in)     :: nn              !< \param [in] number of elemental nodes
    real(kind=kreal),   intent(in)     :: ecoord(3,nn)    !< \param [in] coordinates of elemental nodes
    real(kind=kreal),   intent(in)     :: u(3,nn)         !< \param [in] nodal displacements
    real(kind=kreal),   intent(in)     :: du(3,nn)        !< \param [in] nodal displacement ( solutions of solver )
    integer(kind=kint), intent(in)     :: cdsys_ID
    real(kind=kreal),   intent(inout)  :: coords(3,3)     !< variables to define local coordinate system
    real(kind=kreal),   intent(out)    :: qf(nn*3)        !< \param [out] Internal Force
    type(tGaussStatus), intent(inout)  :: gausses(:)      !< \param [out] status of quadrature points

    integer(kind=kint) :: serr
    real(kind=kreal)   :: coordsys(3,3)

    coordsys = reshape( (/1.d0,0.d0,0.d0, 0.d0,1.d0,0.d0, 0.d0,0.d0,1.d0/), (/3,3/) )
    if( cdsys_ID > 0 ) call set_localcoordsys( coords, g_LocalCoordSys(cdsys_ID), coordsys, serr )

    qf = 0.d0
    !clear stress and strain
    gausses(1)%strain(:) = 0.d0
    gausses(1)%stress(:) = 0.d0

    ! if spring_d is assigned, add the equivalent force to qf
    if( getNumOfSpring_dParam( gausses(1)%pMaterial ) > 0 ) then
      call UPDATE_SPRING_D( gausses, u, du, qf, coordsys )
    endif

    ! if spring_a is assigned, add the stiffness to stiff
    if( getNumOfSpring_aParam( gausses(1)%pMaterial ) > 0 ) then
      call UPDATE_SPRING_A( gausses, ecoord, u, du, qf )
    endif

    !set stress and strain for output
    gausses(1)%strain_out(:) = gausses(1)%strain(:)
    gausses(1)%stress_out(:) = gausses(1)%stress(:)

  end subroutine

  subroutine STF_SPRING_D( gausses, stiff, coordsys )
    type(tGaussStatus), intent(in)  :: gausses(:)          !< status of quadrature points
    real(kind=kreal),   intent(inout) :: stiff(:,:)          !< stiff matrix
    real(kind=kreal),   intent(in)    :: coordsys(3,3) !< local coordinate system (rows = local axes)

    real(kind=kreal) :: params(1)
    integer(kind=kint) :: iparams(2)                   !< Array to store parameters from GetConnectorProperty
    integer(kind=kint) :: i, n_ndof

    n_ndof = getNumOfSpring_dParam( gausses(1)%pMaterial )

    do i=1,n_ndof
      call GetConnectorProperty( gausses(1), M_SPRING_DOF, i, params, iparams )
      call STF_DOF_PAIR_LOCAL( params(1), iparams(1), iparams(2), coordsys, stiff )
    enddo
  end subroutine

  subroutine UPDATE_SPRING_D( gausses, u, du, qf, coordsys )
    type(tGaussStatus), intent(inout)  :: gausses(:)      !< \param [out] status of quadrature points
    real(kind=kreal),   intent(in)     :: u(:,:)         !< \param [in] nodal displacements
    real(kind=kreal),   intent(in)     :: du(:,:)        !< \param [in] nodal displacement ( solutions of solver )
    real(kind=kreal),   intent(inout)  :: qf(:)        !< \param [out] Internal Force
    real(kind=kreal),   intent(in)    :: coordsys(3,3) !< \param [in] local coordinate system (rows = local axes)

    ! LOCAL VARIABLES
    real(kind=kreal) :: params(1)
    integer(kind=kint) :: iparams(2)                   !< Array to store parameters from GetConnectorProperty
    real(kind=kreal) :: totaldisp(3,2), stretch, sforce
    integer(kind=kint) :: i, n_ndof, dof1, dof2

    n_ndof = getNumOfSpring_dParam( gausses(1)%pMaterial )
    totaldisp(1:3,1:2) = u(1:3,1:2) + du(1:3,1:2)

    do i=1,n_ndof
      call GetConnectorProperty( gausses(1), M_SPRING_DOF, i, params, iparams )
      dof1 = iparams(1)
      dof2 = iparams(2)
      stretch = dot_product( coordsys(dof1,1:3), totaldisp(1:3,1) ) &
        &     - dot_product( coordsys(dof2,1:3), totaldisp(1:3,2) )
      sforce = params(1) * stretch
      if( dof1 == dof2 ) then
        gausses(1)%strain(dof1) = gausses(1)%strain(dof1) + stretch
        gausses(1)%stress(dof1) = gausses(1)%stress(dof1) + sforce
      endif
      qf(1:3) = qf(1:3) + sforce*coordsys(dof1,1:3)
      qf(4:6) = qf(4:6) - sforce*coordsys(dof2,1:3)
    enddo
  end subroutine

  subroutine STF_SPRING_A( gausses, ecoord, u, stiff )
    type(tGaussStatus), intent(in)  :: gausses(:)          !< Status of quadrature points
    real(kind=kreal),   intent(in)  :: ecoord(:,:)        !< Coordinates of elemental nodes
    real(kind=kreal),   intent(in)  :: u(:,:)              !< Nodal displacement
    real(kind=kreal),   intent(inout) :: stiff(:,:)          !< Stiffness matrix

    real(kind=kreal) :: params(1)                             !< Array to store parameters from GetConnectorProperty
    integer(kind=kint) :: iparams(2)                   !< Array to store parameters from GetConnectorProperty
    integer(kind=kint) :: i, j  !< Integer variables for indexing and degrees of freedom
    real(kind=kreal) :: llen, llen0, elem(3,2)               !< Lengths of deformed and undeformed elements
    real(kind=kreal) :: direc(3), direc0(3), ratio            !< Direction vectors and length ratio

    ! Retrieve connector properties using the first Gauss point
    call GetConnectorProperty( gausses(1), M_SPRING_AXIAL, 0, params, iparams )

    ! Calculate the current positions of the elemental nodes after displacement
    elem(1:3,1:2) = ecoord(1:3,1:2) + u(1:3,1:2)

    ! Compute the direction vector for the deformed element
    direc = elem(1:3,1) - elem(1:3,2)
    llen = dsqrt( dot_product(direc, direc) ) !< Current length of the element after deformation

    ! Compute the direction vector for the undeformed element
    direc0 = ecoord(1:3,1) - ecoord(1:3,2)
    llen0 = dsqrt( dot_product(direc0, direc0) )  !< Original length of the element

    ! Check for near-zero length to avoid division by zero
    if( llen < 1.d-10 ) then
      direc(1:3) = 0.d0             !< Set direction to a default value
      ratio = 1.d0                  !< Set ratio to zero to avoid undefined behavior
    else
      direc(1:3) = direc(1:3) / llen        !< Normalize the direction vector
      ratio = (llen - llen0) / llen         !< Calculate the length ratio
    endif
    
    ! Populate the stiffness matrix
    do i = 1, 3
      stiff(i,i) = stiff(i,i) + params(1) * ratio     !< Diagonal terms based on stiffness and ratio
      do j = 1, 3
        stiff(i,j) = stiff(i,j) + params(1) * (1.d0 - ratio) * direc(i) * direc(j)  !< Off-diagonal terms
      enddo
    enddo

    ! Symmetric stiffness matrix assembly for the other degrees of freedom
    stiff(4:6, 1:3) = -stiff(1:3, 1:3)             !< Negative of the first three rows for the next three rows
    stiff(1:3, 4:6) = transpose(stiff(4:6, 1:3))   !< Transpose to maintain symmetry
    stiff(4:6, 4:6) = stiff(1:3, 1:3)              !< Assign the same values to the lower right block

  end subroutine

  subroutine UPDATE_SPRING_A( gausses, ecoord, u, du, qf )
    type(tGaussStatus), intent(inout)  :: gausses(:)      !< \param [out] status of quadrature points
    real(kind=kreal),   intent(in)     :: ecoord(:,:)    !< \param [in] coordinates of elemental nodes
    real(kind=kreal),   intent(in)     :: u(:,:)         !< \param [in] nodal displacements
    real(kind=kreal),   intent(in)     :: du(:,:)        !< \param [in] additional nodal displacements (solutions of solver)
    real(kind=kreal),   intent(inout)  :: qf(:)          !< \param [out] Internal Force vector

    ! LOCAL VARIABLES
    real(kind=kreal) :: params(1)                      !< Array to store parameters from GetConnectorProperty
    integer(kind=kint) :: iparams(2)                   !< Array to store parameters from GetConnectorProperty
    real(kind=kreal) :: llen, llen0, elem(3,2)         !< Lengths of deformed (llen) and undeformed (llen0) elements
    real(kind=kreal) :: direc(3), direc0(3)            !< Direction vectors for deformed and undeformed elements

    ! Retrieve connector properties for the first Gauss point
    call GetConnectorProperty( gausses(1), M_SPRING_AXIAL, 0, params, iparams )

    ! Calculate the current positions of the elemental nodes after applying displacements
    elem(1:3,1:2) = ecoord(1:3,1:2) + u(1:3,1:2) + du(1:3,1:2)

    ! Compute the direction vector for the deformed element
    direc = elem(1:3,1) - elem(1:3,2)
    llen = dsqrt( dot_product(direc, direc) )  ! Current length of the deformed element

    ! Compute the direction vector for the undeformed element
    direc0 = ecoord(1:3,1) - ecoord(1:3,2)
    llen0 = dsqrt( dot_product(direc0, direc0) )  ! Original length of the element

    ! Check for near-zero length to avoid division by zero
    if( llen < 1.d-10 ) then
      direc(1:3) = 1.d0  ! Set direction to a default value to avoid undefined behavior
    else
      direc(1:3) = direc(1:3) / llen  ! Normalize the direction vector to unit length
    endif

    ! Update strain and stress for the first Gauss point
    gausses(1)%strain(1) = llen - llen0  ! Calculate strain as the change in length
    gausses(1)%stress(1) = params(1) * gausses(1)%strain(1)  ! Calculate stress using material properties

    ! Update the internal force vector based on calculated stress
    qf(1:3) = qf(1:3) + gausses(1)%stress(1)*direc(1:3)  ! Add stress contribution to the first three components
    qf(4:6) = qf(4:6) - gausses(1)%stress(1)*direc(1:3)  ! Subtract stress contribution for the next three components
  end subroutine  

  subroutine STF_DASHPOT_D( gausses, stiff, coordsys )
    type(tGaussStatus), intent(in)  :: gausses(:)      !< status of quadrature points
    real(kind=kreal),   intent(inout) :: stiff(:,:)      !< stiff matrix
    real(kind=kreal),   intent(in)    :: coordsys(3,3) !< local coordinate system (rows = local axes)

    real(kind=kreal)   :: params(1)
    integer(kind=kint) :: iparams(2)                   !< Array to store parameters from GetConnectorProperty
    integer(kind=kint) :: i, n_ndof

    n_ndof = getNumOfDashpot_dParam( gausses(1)%pMaterial )

    do i=1,n_ndof
      call GetConnectorProperty( gausses(1), M_DASHPOT_DOF, i, params, iparams )
      call STF_DOF_PAIR_LOCAL( params(1), iparams(1), iparams(2), coordsys, stiff )
    enddo
  end subroutine

  !> Adds k [a a^T, -a b^T; -b a^T, b b^T], the matrix of the stretch a.u1 - b.u2 between
  !> local axis dof1 of node 1 and local axis dof2 of node 2 (a, b = rows dof1, dof2 of coordsys)
  subroutine STF_DOF_PAIR_LOCAL( k, dof1, dof2, coordsys, stiff )
    real(kind=kreal),   intent(in)    :: k                !< coefficient
    integer(kind=kint), intent(in)    :: dof1, dof2       !< local axes of node 1 and node 2
    real(kind=kreal),   intent(in)    :: coordsys(3,3)    !< local coordinate system (rows = local axes)
    real(kind=kreal),   intent(inout) :: stiff(:,:)       !< stiff matrix

    real(kind=kreal)   :: a(3), b(3)
    integer(kind=kint) :: i, j

    a(1:3) = coordsys(dof1,1:3)
    b(1:3) = coordsys(dof2,1:3)
    do j=1,3
      do i=1,3
        stiff(i,  j  ) = stiff(i,  j  ) + k*(a(i)*a(j))
        stiff(i,  3+j) = stiff(i,  3+j) - k*(a(i)*b(j))
        stiff(3+i,j  ) = stiff(3+i,j  ) - k*(b(i)*a(j))
        stiff(3+i,3+j) = stiff(3+i,3+j) + k*(b(i)*b(j))
      enddo
    enddo
  end subroutine

  subroutine STF_DASHPOT_A( gausses, ecoord, u, stiff )
    type(tGaussStatus), intent(in)  :: gausses(:)       !< Status of quadrature points
    real(kind=kreal),   intent(in)  :: ecoord(:,:)      !< Coordinates of elemental nodes
    real(kind=kreal),   intent(in)  :: u(:,:)           !< Nodal displacement
    real(kind=kreal),   intent(inout) :: stiff(:,:)       !< Stiffness matrix

    real(kind=kreal) :: params(1)                             !< Array to store parameters from GetConnectorProperty
    integer(kind=kint) :: iparams(2)                   !< Array to store parameters from GetConnectorProperty
    integer(kind=kint) :: i, j  !< Integer variables for indexing and degrees of freedom
    real(kind=kreal) :: llen, elem(3,2)               !< Lengths of deformed and undeformed elements
    real(kind=kreal) :: direc(3), ratio            !< Direction vectors and length ratio

    ! Retrieve connector properties using the first Gauss point
    call GetConnectorProperty( gausses(1), M_DASHPOT_AXIAL, 0, params, iparams )

    ! Calculate the current positions of the elemental nodes after displacement
    elem(1:3,1:2) = ecoord(1:3,1:2) + u(1:3,1:2)

    ! Compute the direction vector for the deformed element
    direc = elem(1:3,1) - elem(1:3,2)
    llen = dsqrt( dot_product(direc, direc) ) !< Current length of the element after deformation

    ! Check for near-zero length to avoid division by zero
    if( llen < 1.d-10 ) then
      direc(1:3) = 0.d0             !< Set direction to a default value
      ratio = 1.d0                  !< Set ratio to zero to avoid undefined behavior
    else
      direc(1:3) = direc(1:3) / llen        !< Normalize the direction vector
      ratio = gausses(1)%strain(1) / llen   !< Calculate the length ratio
    endif

    ! Populate the stiffness matrix
    do i = 1, 3
      stiff(i,i) = stiff(i,i) + params(1) * ratio !< Diagonal terms based on stiffness
      do j = 1, 3
        stiff(i,j) = stiff(i,j) + params(1) * (1.d0 - ratio) * direc(i) * direc(j) !< Off-diagonal terms
      enddo
    enddo

    ! Symmetric stiffness matrix assembly for the other degrees of freedom
    stiff(4:6, 1:3) = -stiff(1:3, 1:3)             !< Negative of the first three rows for the next three rows
    stiff(1:3, 4:6) = transpose(stiff(4:6, 1:3))   !< Transpose to maintain symmetry
    stiff(4:6, 4:6) = stiff(1:3, 1:3)              !< Assign the same values to the lower right block

  end subroutine

end module m_static_LIB_1d
