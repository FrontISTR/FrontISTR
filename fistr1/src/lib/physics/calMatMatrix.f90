!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!>  \brief   This module manages calculation relates with materials
module m_MatMatrix
  use hecmw_util
  use mMaterial
  use mMechGauss
  use m_ElasticLinear
  use mHyperElastic
  use m_ElastoPlastic
  use mViscoElastic
  use mCreep
  use mUElastic
  use mUmat
  use mEvpPower, only: evp_update, evp_elastic

  implicit none

contains

  !> Fetch the nlgeom flag of the material
  integer function getNlgeomFlag( gauss )
    type( tGaussStatus ), intent(in) :: gauss      !> status of qudrature point
    getNlgeomFlag = gauss%pMaterial%nlgeom_flag
  end function

  !> Calculate constituive matrix
  subroutine MatlMatrix( gauss, sectType, matrix, time, dtime, cdsys, temperature, isEp, hdflag )
    type( tGaussStatus ), intent(in) :: gauss          !> status of qudrature point
    integer, intent(in)              :: sectType       !> plane strain/stress or 3D
    real(kind=kreal), intent(out)    :: matrix(:,:)    !> constitutive matrix
    real(kind=kreal), intent(in)     :: time           !> current time
    real(kind=kreal), intent(in)     :: dtime          !> time increment
    real(kind=kreal), intent(in)     :: cdsys(3,3)     !> material coordinate system
    real(kind=kreal), intent(in)     :: temperature   !> temperature
    integer(kind=kint), intent(in), optional :: isEp
    integer(kind=kint), intent(in), optional :: hdflag  !> return only hyd and dev term if specified

    integer :: i, evp_error
    integer :: flag, hdflag_in
    real(kind=kreal)            :: cijkl(3,3,3,3)
    real(kind=kreal)            :: evp_stress(6), evp_ep(6), evp_p, evp_tangent(6,6)
    type( tMaterial ), pointer  :: matl
    matl=>gauss%pMaterial

    flag = 0
    if( present(isEp) )then
      if( isEp == 1 )flag = 1
    endif

    hdflag_in = 0
    if( present(hdflag) ) hdflag_in = hdflag

    if( matl%mtype==EVP_POWER ) then
      ! A cache hit returns the tangent of the very same trial stress. A changed dt
      ! (including the first evaluation of a new increment) is evaluated from committed state.
      if( gauss%fstatus(58)==1.d0 .and. gauss%fstatus(57)==dtime .and. &
          all(gauss%fstatus(51:56)==gauss%strain) ) then
        matrix = reshape(gauss%fstatus(15:50), [6,6])
      else
        call evp_update(matl%evp,gauss%strain,dtime,gauss%fstatus(1:6),gauss%fstatus(7), &
          evp_stress,evp_tangent,evp_ep,evp_p,evp_error)
        matrix = evp_tangent
      endif
    elseif( matl%mtype==USERELASTIC ) then
      call uElasticMatrix( matl%variables(101:), gauss%strain, matrix )
    elseif( isViscoelastic(matl%mtype) ) then
      call calViscoelasticMatrix( matl, dtime, matrix, temperature )
    elseif( isElastic(matl%mtype) .or. flag==1 ) then
      if(flag==1)then
        i = getElasticType(ELASTIC)
      else
        i = getElasticType(gauss%pMaterial%mtype)
      endif

      if( i==0 ) then
        call calElasticMatrix( matl, sectTYPE, matrix, temperature, hdflag=hdflag_in )
      elseif(  i==1 ) then
        call calElasticMatrix_ortho( gauss%pMaterial, cdsys, matrix, temperature, hdflag=hdflag_in )
      else
        !$omp critical
        print *, "Elasticity type", matl%mtype, "not supported"
        !$omp end critical
        stop
      endif

    elseif( matl%mtype==NEOHOOKE .or. matl%mtype==MOONEYRIVLIN ) then
      call calElasticMooneyRivlin( matl, cijkl, gauss%strain, hdflag=hdflag_in )
      call mat_c2d( cijkl, matrix, sectType )
    elseif( matl%mtype==ARRUDABOYCE )  then
      call calElasticArrudaBoyce( matl, cijkl, gauss%strain )
      call mat_c2d( cijkl, matrix, sectType )
    elseif( matl%mtype==MOONEYRIVLIN_ANISO ) then
      call calElasticMooneyRivlinAniso( matl, cijkl, gauss%strain, cdsys, hdflag=hdflag_in )
      call mat_c2d( cijkl, matrix, sectType )
    elseif( matl%mtype==USERHYPERELASTIC )  then
      call uElasticMatrix( matl%variables(101:), gauss%strain, matrix )
    elseif( isElastoplastic(matl%mtype) )  then
      call calElastoPlasticMatrix( matl, sectType, gauss%stress,  &
        gauss%istatus(1), gauss%fstatus, gauss%plstrain, matrix, temperature, hdflag=hdflag_in  )
    elseif( matl%mtype==USERMATERIAL ) then
      call uMatlMatrix( matl%name, matl%variables(101:), gauss%strain,  &
        gauss%stress, gauss%fstatus, matrix, dtime, time )
    elseif( matl%mtype==NORTON ) then
      call iso_creep( matl, sectTYPE, gauss%stress,  &
        gauss%plstrain, dtime, time, matrix, temperature, hdflag=hdflag_in )
    else
      stop "Material type not supported!"
    endif

  end subroutine

  !
  !> Update strain and stress for elastic and hyperelastic materials
  subroutine StressUpdate( gauss, sectType, strain, stress, cdsys, time, dtime, temp, tempn, hdflag  )
    type( tGaussStatus ), intent(inout) :: gauss      !> status of qudrature point
    integer, intent(in)                 :: sectType   !> plane strain/stress or 3D
    real(kind=kreal), intent(in)        :: strain(6)  !> strain
    real(kind=kreal), intent(inout)     :: stress(6)  !> stress
    real(kind=kreal), intent(in)        :: cdsys(3,3) !> material coordinate system
    real(kind=kreal), intent(in), optional  :: time   !> current time
    real(kind=kreal), intent(in), optional  :: dtime  !> time increment
    real(kind=kreal), intent(in)        :: temp       !> current temperature
    real(kind=kreal), intent(in)        :: tempn      !> temperature at last step
    integer(kind=kint), intent(in)      :: hdflag  !> return only hyd and dev term if specified
    integer :: evp_error
    real(kind=kreal) :: evp_dt, evp_ep(6), evp_p, evp_tangent(6,6)

    if( gauss%pMaterial%mtype==EVP_POWER ) then
      gauss%istatus = 0
      gauss%fstatus(58) = 0.d0
      if( .not.present(dtime) .or. sectType/=D3 .or. &
          gauss%pMaterial%nlgeom_flag/=INFINITESIMAL .or. hdflag/=0 ) then
        gauss%istatus(1) = 1
        return
      endif
      evp_dt = dtime
      call evp_update(gauss%pMaterial%evp,strain,evp_dt,gauss%fstatus(1:6),gauss%fstatus(7), &
        stress,evp_tangent,evp_ep,evp_p,evp_error)
      gauss%istatus(1) = evp_error
      if( evp_error/=0 ) return
      gauss%fstatus(8:13) = evp_ep
      gauss%fstatus(14) = evp_p
      gauss%fstatus(15:50) = reshape(evp_tangent, [36])
      gauss%fstatus(51:56) = strain
      gauss%fstatus(57) = evp_dt
      gauss%fstatus(58) = 1.d0
      gauss%istatus(2) = 1
    elseif( gauss%pMaterial%mtype==NEOHOOKE .or. gauss%pMaterial%mtype==MOONEYRIVLIN ) then
      call calUpdateElasticMooneyRivlin( gauss%pMaterial, strain, stress, gauss%strain_energy, hdflag=hdflag )
    elseif( gauss%pMaterial%mtype==ARRUDABOYCE ) then ! Arruda-Boyce Hyperelastic material
      call calUpdateElasticArrudaBoyce( gauss%pMaterial, strain, stress )
    elseif( gauss%pMaterial%mtype==MOONEYRIVLIN_ANISO ) then
      call calUpdateElasticMooneyRivlinAniso( gauss%pMaterial, strain, stress, cdsys, hdflag=hdflag )
    elseif( gauss%pMaterial%mtype==USERHYPERELASTIC .or. gauss%pMaterial%mtype==USERELASTIC ) then ! user-defined
      call uElasticUpdate( gauss%pMaterial%variables(101:), strain, stress )
    elseif( isElastoplastic( gauss%pMaterial%mtype ) ) then
      call BackwardEuler( gauss%pMaterial, stress, gauss%plstrain, gauss%istatus(1), gauss%fstatus, &
        gauss%plpotential, temp )
    elseif( isViscoelastic( gauss%pMaterial%mtype) ) then
      if( .not. present(dtime) ) stop "error in viscoelastic update!"
      call UpdateViscoelastic( gauss%pMaterial, sectType, strain, stress, gauss%fstatus, dtime, temp, tempn )
    elseif ( gauss%pMaterial%mtype==NORTON ) then
      if( .not. present(dtime)  ) stop "error in viscoelastic update!"
      call update_iso_creep( gauss%pMaterial, stress, gauss%fstatus, &
        &  gauss%plstrain, dtime, time, temp, hdflag=hdflag )
    elseif ( gauss%pMaterial%mtype==USERMATERIAL)  then ! user-defined
      call uUpdate(  gauss%pMaterial%name, gauss%pMaterial%variables(101:),   &
        strain, stress, gauss%fstatus, dtime, time )
    end if

  end subroutine StressUpdate

  !> Commit the material history of a converged increment
  subroutine MatlStateUpdate( gauss, tincr )
    type( tGaussStatus ), intent(inout) :: gauss  !> status of qudrature point
    real(kind=kreal), intent(in)        :: tincr  !> time increment

    if( gauss%pMaterial%mtype==EVP_POWER ) then
      if( tincr>0.d0 .and. gauss%istatus(1)==0 .and. gauss%istatus(2)==1 ) then
        gauss%fstatus(1:7) = gauss%fstatus(8:14)
        gauss%plstrain = gauss%fstatus(7)
      endif
      gauss%istatus(2) = 0
      gauss%fstatus(58) = 0.d0
    elseif( isElastoplastic( gauss%pMaterial%mtype ) ) then
      call updateEPState( gauss )
    elseif( gauss%pMaterial%mtype==NORTON ) then
      if( tincr>0.d0 ) call updateViscoState( gauss )
    elseif( isViscoelastic( gauss%pMaterial%mtype ) ) then
      if( tincr>0.d0 ) call updateViscoElasticState( gauss )
    endif

  end subroutine MatlStateUpdate

  !> Transfer rank 4 constituive matrix to rank 2 form
  subroutine mat_c2d( cijkl, dij, itype )
    real(kind=kreal),   intent(in)  :: cijkl(3,3,3,3)
    real(kind=kreal),   intent(out) :: dij(6,6)
    integer,            intent(in)  :: itype

    dij(:,:) = 0.d0
    select case( itype )
      case( D3 )
        dij(1,1) = cijkl(1,1,1,1)   ! ---
        dij(1,2) = cijkl(1,1,2,2)
        dij(1,3) = cijkl(1,1,3,3)
        dij(1,4) = cijkl(1,1,1,2)
        dij(1,5) = cijkl(1,1,2,3)
        dij(1,6) = cijkl(1,1,3,1)
        dij(2,1) = cijkl(2,2,1,1)   ! ---
        dij(2,2) = cijkl(2,2,2,2)
        dij(2,3) = cijkl(2,2,3,3)
        dij(2,4) = cijkl(2,2,1,2)
        dij(2,5) = cijkl(2,2,2,3)
        dij(2,6) = cijkl(2,2,3,1)
        dij(3,1) = cijkl(3,3,1,1)   ! ---
        dij(3,2) = cijkl(3,3,2,2)
        dij(3,3) = cijkl(3,3,3,3)
        dij(3,4) = cijkl(3,3,1,2)
        dij(3,5) = cijkl(3,3,2,3)
        dij(3,6) = cijkl(3,3,3,1)
        dij(4,1) = cijkl(1,2,1,1)   ! ---
        dij(4,2) = cijkl(1,2,2,2)
        dij(4,3) = cijkl(1,2,3,3)
        dij(4,4) = cijkl(1,2,1,2)
        dij(4,5) = cijkl(1,2,2,3)
        dij(4,6) = cijkl(1,2,3,1)
        dij(5,1) = cijkl(2,3,1,1)   ! ---
        dij(5,2) = cijkl(2,3,2,2)
        dij(5,3) = cijkl(2,3,3,3)
        dij(5,4) = cijkl(2,3,1,2)
        dij(5,5) = cijkl(2,3,2,3)
        dij(5,6) = cijkl(2,3,3,1)
        dij(6,1) = cijkl(3,1,1,1)   ! ---
        dij(6,2) = cijkl(3,1,2,2)
        dij(6,3) = cijkl(3,1,3,3)
        dij(6,4) = cijkl(3,1,1,2)
        dij(6,5) = cijkl(3,1,2,3)
        dij(6,6) = cijkl(3,1,3,1)
        !
      case( PlaneStress, PlaneStrain )
        dij(1,1) = cijkl(1,1,1,1)   ! ---
        dij(1,2) = cijkl(1,1,2,2)
        dij(1,3) = cijkl(1,1,1,2)
        dij(2,1) = cijkl(2,2,1,1)   ! ---
        dij(2,2) = cijkl(2,2,2,2)
        dij(2,3) = cijkl(2,2,1,2)
        dij(3,1) = cijkl(1,2,1,1)   ! ---
        dij(3,2) = cijkl(1,2,2,2)
        dij(3,3) = cijkl(1,2,1,2)
      case( AxisSymetric )
        dij(1,1) = cijkl(1,1,1,1)
        dij(1,2) = cijkl(1,1,2,2)
        dij(1,3) = cijkl(1,1,1,2)
        dij(1,4) = cijkl(1,1,3,3)
        dij(2,1) = cijkl(2,2,1,1)
        dij(2,2) = cijkl(2,2,2,2)
        dij(2,3) = cijkl(2,2,1,2)
        dij(2,4) = cijkl(2,2,3,3)
        dij(3,1) = cijkl(1,2,1,1)
        dij(3,2) = cijkl(1,2,2,2)
        dij(3,3) = cijkl(1,2,1,2)
        dij(3,4) = cijkl(1,2,3,3)
        dij(4,1) = cijkl(3,3,1,1)
        dij(4,2) = cijkl(3,3,2,2)
        dij(4,3) = cijkl(3,3,1,2)
        dij(4,4) = cijkl(3,3,3,3)
      case( Shell )
    end select

  end subroutine mat_c2d

  ! (Gaku Hashimoto, The University of Tokyo, 2012/11/15) <
  !####################################################################
  subroutine MatlMatrix_Shell                        &
      (gauss, sectType, D,                    &
      e1_hat, e2_hat, e3_hat, cg1, cg2, cg3, &
      alpha, n_layer, cdsys)
    !####################################################################

    type(tGaussStatus), intent(in)  :: gauss
    integer, intent(in)             :: sectType, n_layer
    real(kind = kreal), intent(out) :: D(:, :)
    real(kind = kreal), intent(in)  :: e1_hat(3), e2_hat(3), e3_hat(3)
    real(kind = kreal), intent(in)  :: cg1(3), cg2(3), cg3(3)
    real(kind = kreal), intent(out) :: alpha
    real(kind = kreal), intent(in), optional :: cdsys(3, 3)

    !--------------------------------------------------------------------

    real(kind = kreal)       :: c(3, 3, 3, 3)
    type(tMaterial), pointer :: matl

    !--------------------------------------------------------------------

    matl => gauss%pMaterial

    !--------------------------------------------------------------------

    if( isElastic(matl%mtype) ) then
      call LinearElastic_Shell                     &
        (matl, sectType, c,                     &
        e1_hat, e2_hat, e3_hat, cg1, cg2, cg3, &
        alpha, n_layer, cdsys)

      call mat_c2d_Shell(c, D, sectType)
    else
      stop "Material type not supported!"
    end if

    !--------------------------------------------------------------------

    return

    !####################################################################
  end subroutine MatlMatrix_Shell
  !####################################################################
  ! > (Gaku Hashimoto, The University of Tokyo, 2012/11/15)


  ! (Gaku Hashimoto, The University of Tokyo, 2012/11/15) <
  !####################################################################
  subroutine mat_c2d_Shell(c, D, itype)
    !####################################################################

    real(kind = kreal), intent(in)  :: c(:, :, :, :)
    real(kind = kreal), intent(out) :: D(:, :)
    integer, intent(in)             :: itype

    !--------------------------------------------------------------------

    integer :: index_i(5), index_j(5), &
      index_k(5), index_l(5)
    integer :: i, j, k, l
    integer :: is, js

    !--------------------------------------------------------------------

    index_i(1) = 1
    index_i(2) = 2
    index_i(3) = 1
    index_i(4) = 2
    index_i(5) = 3

    index_j(1) = 1
    index_j(2) = 2
    index_j(3) = 2
    index_j(4) = 3
    index_j(5) = 1

    index_k(1) = 1
    index_k(2) = 2
    index_k(3) = 1
    index_k(4) = 2
    index_k(5) = 3

    index_l(1) = 1
    index_l(2) = 2
    index_l(3) = 2
    index_l(4) = 3
    index_l(5) = 1

    !--------------------------------------------------------------------

    D(:, :) = 0.0D0

    !--------------------------------------------------------------------

    select case( itype )
      case( Shell )

        do js = 1, 5

          do is = 1, 5

            i = index_i(is)
            j = index_j(is)
            k = index_k(js)
            l = index_l(js)

            D(is, js) = c(i, j, k, l)

          end do

        end do

    end select

    !--------------------------------------------------------------------

    return

    !####################################################################
  end subroutine mat_c2d_Shell
  !####################################################################
  ! > (Gaku Hashimoto, The University of Tokyo, 2012/11/15)

  subroutine GetConnectorProperty( gauss, ctype, dofid, rparams, iparams, stretch )
    type( tGaussStatus ), intent(in)         :: gauss          !> status of qudrature point
    integer(kind=kint), intent(in)           :: ctype          !> connector type
    integer(kind=kint), intent(in)           :: dofid          !> dofid ( used only in ***_D type connector )
    real(kind=kreal), intent(out)            :: rparams(:)      !> real paramters
    integer(kind=kint), intent(out)          :: iparams(:)      !> integer paramters
    real(kind=kreal), intent(in), optional   :: stretch        !> current stretch

    real(kind=kreal) ina(1), outa(4)
    logical :: ierr
    character(len=DICT_KEY_LENGTH) :: cnkey

    rparams(:) = 0.d0
    iparams(:) = 0

    if( ctype == M_SPRING_DOF ) then ! Dof Spring
      !$omp critical
      write(cnkey,'(A,I0)') trim(MC_SPRING),dofid
      !$omp end critical
      iparams(1) = gauss%pMaterial%variables_i(M_SPRING_D_NDOFFSET+2*dofid  )
      iparams(2) = gauss%pMaterial%variables_i(M_SPRING_D_NDOFFSET+2*dofid+1)
    else if( ctype == M_SPRING_AXIAL ) then ! Dof Spring
      !$omp critical
      write(cnkey,'(A,A)') trim(MC_SPRING),'_A'
      !$omp end critical
    else if( ctype == M_DASHPOT_DOF ) then ! Dof Dashpot
      !$omp critical
      write(cnkey,'(A,I0)') trim(MC_DASHPOT),dofid
      !$omp end critical
      iparams(1) = gauss%pMaterial%variables_i(M_DASHPOT_D_NDOFFSET+2*dofid  )
      iparams(2) = gauss%pMaterial%variables_i(M_DASHPOT_D_NDOFFSET+2*dofid+1)
    else if( ctype == M_DASHPOT_AXIAL ) then ! Dof Dashpot
      !$omp critical
      write(cnkey,'(A,A)') trim(MC_DASHPOT),'_A'
      !$omp end critical
    else
      stop "CONNECTOR ctype is not defined"
    endif

    if( present(stretch) ) then
      ina(1) = stretch
      call fetch_TableData( cnkey, gauss%pMaterial%dict, outa(1:1), ierr, ina )
    else
      call fetch_TableData( cnkey, gauss%pMaterial%dict, outa(1:1), ierr )
    endif
    rparams(1) = outa(1)

  end subroutine

  !> Calculate material matrix for u-p mixed formulation
  !> Returns deviatoric tangent D, volumetric coupling vector d2,
  !> inverse of penalty parameter alpha_inv, and volumetric constraint g
  !> Inverse of the bulk modulus (1/K) for the u-p mixed formulation.
  !> Evaluated from the isotropic elastic constants (E, nu). For materials whose
  !> volumetric response is not characterised by (E, nu) this is an approximation;
  !> full multi-material support is left as future work.
  subroutine getBulkModulusInv( matl, temperature, alpha_inv )
    type( tMaterial ), intent(in) :: matl        !> material properties
    real(kind=kreal), intent(in)  :: temperature !> current temperature
    real(kind=kreal), intent(out) :: alpha_inv   !> 1/K
    real(kind=kreal) :: EE, PP, KK, ina(1), outa(2)
    logical :: ierr

    ina(1) = temperature
    call fetch_TableData( MC_ISOELASTIC, matl%dict, outa, ierr, ina )
    if( ierr ) then
      EE = matl%variables(M_YOUNGS)
      PP = matl%variables(M_POISSON)
    else
      EE = outa(1)
      PP = outa(2)
    endif

    KK = EE / ( 3.0D0*( 1.0D0-2.0D0*PP ) )  ! bulk modulus
    alpha_inv = 1.0D0 / KK
  end subroutine getBulkModulusInv

  !> Constitutive matrix for the u-p mixed formulation.
  !> Returns the deviatoric tangent D (K=0), the volumetric coupling vector d2,
  !> the inverse bulk modulus alpha_inv and the volumetric strain g.
  subroutine MatlMatrix_up( gauss, sectType, D, d2, alpha_inv, g, time, dtime, cdsys, temperature )
    type( tGaussStatus ), intent(in) :: gauss
    integer, intent(in)              :: sectType
    real(kind=kreal), intent(out)    :: D(:,:)
    real(kind=kreal), intent(out)    :: d2(6)
    real(kind=kreal), intent(out)    :: alpha_inv
    real(kind=kreal), intent(out)    :: g
    real(kind=kreal), intent(in)     :: time          !> current time
    real(kind=kreal), intent(in)     :: dtime         !> time increment
    real(kind=kreal), intent(in)     :: cdsys(3,3)    !> material coordinate system
    real(kind=kreal), intent(in), optional :: temperature

    real(kind=kreal) :: temp
    type( tMaterial ), pointer :: matl

    matl => gauss%pMaterial

    temp = 0.0D0
    if( present(temperature) ) temp = temperature

    ! Deviatoric tangent (hdflag=1 sets K=0). MatlMatrix dispatches over every
    ! material type, so the material branching is not duplicated here.
    call MatlMatrix( gauss, sectType, D, time, dtime, cdsys, temp, hdflag=1 )

    ! d2 = dS/dlambda = I (Voigt notation: normal components only)
    d2(1:3) = 1.0D0
    d2(4:6) = 0.0D0

    ! alpha_inv = 1/K (compressibility parameter)
    call getBulkModulusInv( matl, temp, alpha_inv )

    ! g = volumetric strain = tr(strain)
    g = gauss%strain(1) + gauss%strain(2) + gauss%strain(3)

  end subroutine MatlMatrix_up

  !> Update stress for the u-p mixed formulation.
  !> Deviatoric stress from the material law (K=0) plus the pressure lambda.
  subroutine StressUpdate_up( gauss, sectType, strain, stress, lambda, g, cdsys )
    type( tGaussStatus ), intent(inout) :: gauss
    integer, intent(in)                 :: sectType
    real(kind=kreal), intent(in)        :: strain(6)
    real(kind=kreal), intent(out)       :: stress(6)
    real(kind=kreal), intent(in)        :: lambda
    real(kind=kreal), intent(out)       :: g
    real(kind=kreal), intent(in)        :: cdsys(3,3)  !> material coordinate system

    real(kind=kreal) :: D(6,6)
    type( tMaterial ), pointer :: matl

    matl => gauss%pMaterial

    if( isElastic(matl%mtype) ) then
      ! elastic : StressUpdate has no elastic branch, so S_dev = D_dev*strain here
      call calElasticMatrix( matl, sectType, D, 0.0D0, hdflag=1 )
      stress(1:6) = matmul( D(1:6,1:6), strain(1:6) )
    else
      ! hyperelastic / user material : deviatoric stress via StressUpdate (hdflag=1)
      call StressUpdate( gauss, sectType, strain, stress, cdsys, temp=0.0D0, tempn=0.0D0, hdflag=1 )
    endif

    ! pressure (Lagrange multiplier) contribution: S = S_dev + lambda*I
    stress(1) = stress(1) + lambda
    stress(2) = stress(2) + lambda
    stress(3) = stress(3) + lambda

    ! volumetric strain g = tr(strain)
    g = strain(1) + strain(2) + strain(3)

  end subroutine StressUpdate_up

end module m_MatMatrix
