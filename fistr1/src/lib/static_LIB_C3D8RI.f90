!-------------------------------------------------------------------------------
! Copyright (c) 2026 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> \brief  Uniform strain, reduced integration of the 8 node hexahedron (FORM361=RI).
!>
!> STF_C3, UPDATE_C3 and TLOAD_C3 take the single point of the rule from the size of
!> gausses, and use getMeanDeriv in the place of getGlobalDeriv on it. The routines of
!> this module add the hourglass control. The thermal load has none, and is TLOAD_C3.
module m_static_LIB_C3D8RI

  use hecmw, only : kint, kreal
  use mMechGauss
  use m_static_LIB_3d, only: STF_C3, UPDATE_C3
  use m_static_LIB_hourglass

  implicit none

  private
  public :: STF_C3D8RI, UPDATE_C3D8RI

contains

  !> Tangent stiffness: STF_C3 on the single point, with the hourglass stiffness.
  subroutine STF_C3D8RI                                            &
      (etype, nn, ecoord, gausses, stiff, cdsys_ID, coords, &
      time, tincr, u ,temperature, hg_shear)

    integer(kind=kint), intent(in)  :: etype                  !< element type
    integer(kind=kint), intent(in)  :: nn                     !< number of elemental nodes
    real(kind=kreal),   intent(in)  :: ecoord(3,nn)           !< coordinates of elemental nodes
    type(tGaussStatus), intent(in)  :: gausses(:)             !< status of quadrature points
    real(kind=kreal),   intent(out) :: stiff(:,:)             !< stiff matrix
    integer(kind=kint), intent(in)  :: cdsys_ID
    real(kind=kreal), intent(inout) :: coords(3,3)            !< variables to define material coordinate system
    real(kind=kreal), intent(in)    :: time                   !< current time
    real(kind=kreal), intent(in)    :: tincr                  !< time increment
    real(kind=kreal), intent(in)    :: temperature(nn) !< temperature
    real(kind=kreal), intent(in), optional :: u(:,:)          !< nodal displacement
    real(kind=kreal), intent(in)    :: hg_shear               !< initial shear modulus

    call STF_C3( etype, nn, ecoord, gausses, stiff, cdsys_ID, coords, time, tincr, u, temperature )
    call add_hourglass_stiffness( etype, nn, 3, ecoord, 1.d0, hg_shear, stiff )

  end subroutine STF_C3D8RI

  !> Update of the state and the internal force: UPDATE_C3 on the single point, with the hourglass force.
  subroutine UPDATE_C3D8RI                                   &
      (etype,nn,ecoord, u, ddu, cdsys_ID, coords, qf, &
      gausses, time, tincr, TT, T0, TN, reftemp, hg_shear)

    integer(kind=kint), intent(in)    :: etype         !< \param [in] element type
    integer(kind=kint), intent(in)    :: nn            !< \param [in] number of elemental nodes
    real(kind=kreal), intent(in)      :: ecoord(3, nn) !< \param [in] coordinates of elemental nodes
    real(kind=kreal), intent(in)      :: u(3, nn)      !< \param [in] nodal displacements
    real(kind=kreal), intent(in)      :: ddu(3, nn)    !< \param [in] nodal displacement
    integer(kind=kint), intent(in)    :: cdsys_ID
    real(kind=kreal), intent(inout)   :: coords(3, 3)  !< variables to define material coordinate system
    real(kind=kreal), intent(out)     :: qf(nn*3)      !< \param [out] Internal Force
    type(tGaussStatus), intent(inout) :: gausses(:)    !< \param [out] status of quadrature points
    real(kind=kreal), intent(in)      :: time          !< current time
    real(kind=kreal), intent(in)      :: tincr         !< time increment
    real(kind=kreal), intent(in)      :: TT(nn)   !< current temperature
    real(kind=kreal), intent(in)      :: T0(nn)   !< reference temperature
    real(kind=kreal), intent(in)      :: TN(nn)   !< reference temperature
    real(kind=kreal), intent(in)      :: reftemp  !< reference temperature
    real(kind=kreal), intent(in)      :: hg_shear !< initial shear modulus

    call UPDATE_C3( etype, nn, ecoord, u, ddu, cdsys_ID, coords, qf, gausses, time, tincr, TT, T0, TN, reftemp )
    call add_hourglass_force( etype, nn, 3, ecoord, 1.d0, hg_shear, u+ddu, qf )

  end subroutine UPDATE_C3D8RI

end module m_static_LIB_C3D8RI
