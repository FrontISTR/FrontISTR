!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> This modules just summarizes all modules used in heat analysis
module m_heat_LIB

  use m_fstr, only: fstr_heat
  use hecmw
  use mMaterial
!  use m_heat_LIB_conductivity
!  use m_heat_lib_capacity
!  use m_heat_lib_dflux
!  use m_heat_lib_film
!  use m_heat_lib_radiate

contains

  subroutine heat_GET_coefficient(Tpoi, coef, ntab, temp, funcA, funcB)
    use hecmw
    implicit none
    real(kind=kreal) :: coef(3)
    integer(kind=kint) :: in, itab, ntab
    real(kind=kreal) :: Tpoi, temp(ntab), funcA(ntab+1), funcB(ntab+1)

    itab = 0
    if(Tpoi < temp(1)) then
      itab = 1
    elseif(temp(ntab) <= Tpoi)then
      itab = ntab + 1
    else
      do in = 1, ntab - 1
        if(temp(in) <= Tpoi .and. Tpoi < temp(in+1))then
          itab = in + 1
          exit
        endif
      enddo
    endif

    coef(1) = funcA(itab)*Tpoi + funcB(itab)
    coef(2) = coef(1)
    coef(3) = coef(1)
  end subroutine heat_GET_coefficient

  subroutine heat_fetch_density(fstrHEAT,IMAT,tpoi,den)
    implicit none
    type(fstr_heat) :: fstrHEAT
    integer(kind=kint) :: IMAT
    real(kind=kreal) :: tpoi
    real(kind=kreal), intent(out) :: den(3)
    real(kind=kreal) :: a(1), outa(1)
    logical :: ierr
!    call heat_GET_coefficient(tpoi, den, &
!      fstrHEAT%RHOtab(IMAT), fstrHEAT%RHOtemp(IMAT,:), &
!      fstrHEAT%RHOfuncA(IMAT,:), fstrHEAT%RHOfuncB(IMAT,:))
    a(1) = tpoi
    call fetch_TableData( MC_DENSITY, fstrHEAT%materials(IMAT)%dict, outa, ierr, a )
!    print *, "RHO", tpoi, den(1), outa(1), den(1)-outa(1)
!    den(1) = outa(1)
!    den(2) = outa(1)
!    den(3) = outa(1)
  end subroutine

  subroutine heat_fetch_specheat(fstrHEAT,IMAT,tpoi,spe)
    implicit none
    type(fstr_heat) :: fstrHEAT
    integer(kind=kint) :: IMAT
    real(kind=kreal) :: tpoi
    real(kind=kreal), intent(out) :: spe(3)
    real(kind=kreal) :: a(1), outa(1)
    logical :: ierr
!    call heat_GET_coefficient(tpoi, spe, &
!      fstrHEAT%CPtab(IMAT), fstrHEAT%CPtemp(IMAT,:), &
!      fstrHEAT%CPfuncA(IMAT,:), fstrHEAT%CPfuncB(IMAT,:))
    a(1) = tpoi
    call fetch_TableData( MC_SPECIFIC_HEAT, fstrHEAT%materials(IMAT)%dict, outa, ierr, a )
!    print *, "CP", tpoi, spe(1), outa(1), spe(1)-outa(1)
!    spe(1) = outa(1)
!    spe(2) = outa(1)
!    spe(3) = outa(1)
  end subroutine

  subroutine heat_fetch_conductivity(fstrHEAT,IMAT,tpoi,cc)
    implicit none
    type(fstr_heat) :: fstrHEAT
    integer(kind=kint) :: IMAT
    real(kind=kreal) :: tpoi
    real(kind=kreal), intent(out) :: cc(3)
    real(kind=kreal) :: a(1), outa(1)
    logical :: ierr
!    call heat_GET_coefficient(tpoi, cc, &
!      fstrHEAT%CONDtab(IMAT), fstrHEAT%CONDtemp(IMAT,:), &
!      fstrHEAT%CONDfuncA(IMAT,:), fstrHEAT%CONDfuncB(IMAT,:))
    a(1) = tpoi
    call fetch_TableData( MC_CONDUCTIVITY, fstrHEAT%materials(IMAT)%dict, outa, ierr, a )
!    print *, "COND", tpoi, cc(1), outa(1), cc(1)-outa(1)
!    cc(1) = outa(1)
!    cc(2) = outa(1)
!    cc(3) = outa(1)
  end subroutine

end module m_heat_LIB

