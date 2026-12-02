!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> \brief This module provides a subroutine for setting fixed temperature
!! boundary conditions
module m_heat_mat_ass_bc_FIXT
contains

  subroutine heat_mat_ass_bc_FIXT(hecMESH, hecEBC, fstrHEAT, ISTEP, CTIME)
    use m_fstr
    use m_heat_get_amplitude
    use hecmw_ebc_defer
    implicit none
    type(hecmwST_local_mesh) :: hecMESH
    type(fstr_heat)      :: fstrHEAT
    type(hecmwST_ebc)    :: hecEBC
    integer(kind=kint) :: ib, ii, id, ISTEP
    real(kind=kreal)   :: CTIME, QQ

    do ib = 1, fstrHEAT%T_FIX_tot
      ii = fstrHEAT%T_FIX_node(ib)
      id = fstrHEAT%T_FIX_ampl(ib)
      QQ = fstrHEAT%T_FIX_VAL(ib)
      call heat_get_amplitude(hecMESH, fstrHEAT, ISTEP, id, CTIME, QQ)

      call hecmw_ebc_set(hecEBC, ii, 1, QQ)
    enddo
  end subroutine heat_mat_ass_bc_FIXT
end module m_heat_mat_ass_bc_FIXT
