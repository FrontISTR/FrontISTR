!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> This modules just summarizes all modules used in heat analysis
module m_heat_LIB

  use m_fstr, only: fstr_heat
  use hecmw
!  use m_heat_LIB_conductivity
!  use m_heat_lib_capacity
!  use m_heat_lib_dflux
!  use m_heat_lib_film
!  use m_heat_lib_radiate

contains

  subroutine dict_test(fstrHEAT,IMAT)
    use mMaterial
    use m_table, only : tTable
    use Table_DICTS, only : DICT_STRUCT
    implicit none
    type(fstr_heat) :: fstrHEAT
    integer(kind=kint) :: IMAT
    type(DICT_STRUCT), pointer :: dict
    type(tTable) :: mattable
    real(kind=kreal), allocatable :: fval(:,:)
    integer(kind=kint) :: rows, cols

    call dict_create( dict, 'INIT', DICT_NULL )

    rows = size(fstrHEAT%COND(IMAT,:))
    cols = 2
    allocate(fval(cols,rows))
    fval(1,:) = fstrHEAT%COND(IMAT,:)
    fval(2,:) = fstrHEAT%CONDtemp(IMAT,:)
    call init_table( mattable, 1, cols, rows, fval )
    call dict_add_key( dict, MC_CONDUCTIVITY, mattable )
    call finalize_table( mattable )
    deallocate(fval)

    rows = size(fstrHEAT%CP(IMAT,:))
    cols = 2
    allocate(fval(cols,rows))
    fval(1,:) = fstrHEAT%CP(IMAT,:)
    fval(2,:) = fstrHEAT%CPtemp(IMAT,:)
    call init_table( mattable, 1, cols, rows, fval )
    call dict_add_key( dict, MC_SPECIFIC_HEAT, mattable )
    call finalize_table( mattable )
    deallocate(fval)

    rows = size(fstrHEAT%RHO(IMAT,:))
    cols = 2
    allocate(fval(cols,rows))
    fval(1,:) = fstrHEAT%RHO(IMAT,:)
    fval(2,:) = fstrHEAT%RHOtemp(IMAT,:)
    call init_table( mattable, 1, cols, rows, fval )
    call dict_add_key( dict, MC_DENSITY, mattable )
    call finalize_table( mattable )
    deallocate(fval)

!   call fetch_TableData( MC_CONDUCTIVITY, dict, outa, ierr, a )

    call dict_destroy(dict)
  end subroutine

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
    real(kind=kreal) :: den(3)
    call heat_GET_coefficient(tpoi, den, &
      fstrHEAT%RHOtab(IMAT), fstrHEAT%RHOtemp(IMAT,:), &
      fstrHEAT%RHOfuncA(IMAT,:), fstrHEAT%RHOfuncB(IMAT,:))
  end subroutine

  subroutine heat_fetch_specheat(fstrHEAT,IMAT,tpoi,spe)
    implicit none
    type(fstr_heat) :: fstrHEAT
    integer(kind=kint) :: IMAT
    real(kind=kreal) :: tpoi
    real(kind=kreal) :: spe(3)
    call heat_GET_coefficient(tpoi, spe, &
      fstrHEAT%CPtab(IMAT), fstrHEAT%CPtemp(IMAT,:), &
      fstrHEAT%CPfuncA(IMAT,:), fstrHEAT%CPfuncB(IMAT,:))
  end subroutine

  subroutine heat_fetch_conductivity(fstrHEAT,IMAT,tpoi,cc)
    implicit none
    type(fstr_heat) :: fstrHEAT
    integer(kind=kint) :: IMAT
    real(kind=kreal) :: tpoi
    real(kind=kreal) :: cc(3)
    call heat_GET_coefficient(tpoi, cc, &
      fstrHEAT%CONDtab(IMAT), fstrHEAT%CONDtemp(IMAT,:), &
      fstrHEAT%CONDfuncA(IMAT,:), fstrHEAT%CONDfuncB(IMAT,:))
  end subroutine

end module m_heat_LIB

