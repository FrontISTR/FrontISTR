!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> \brief This module provide a function to get amplitude definition
module m_heat_get_amplitude
contains
  !> \brief Evaluate the amplitude-scaled value of a heat boundary condition.
  !!
  !! On entry `value` holds the nominal card value; on exit it holds the value
  !! at the given time. The card time is resolved as STEP time by default
  !! (TIME=TOTAL keeps the total time), and the evaluation is delegated to
  !! hecmw_get_amplitude_value as in fstr_get_amplitude.
  subroutine heat_get_amplitude( hecMESH, fstrHEAT, ISTEP, id, TT, value )

    use m_fstr

    implicit none
    type(hecmwST_local_mesh), intent(in) :: hecMESH  !< hecmw mesh
    type(fstr_heat), intent(in)          :: fstrHEAT !< fstr_heat
    integer(kind=kint), intent(in)       :: ISTEP    !< current step
    integer(kind=kint), intent(in)       :: id       !< amplitude id (<=0: none)
    real(kind=kreal), intent(in)         :: TT       !< total time
    real(kind=kreal), intent(inout)      :: value    !< in:nominal value, out:value at TT

    real(kind=kreal) :: t_eval

    if( id <= 0 ) return

    if( hecMESH%amp%amp_type_time(id) == HECMW_AMP_TYPETIME_TOTAL ) then
      t_eval = TT
    else
      t_eval = TT - sum( fstrHEAT%STEP_EETIME(1:ISTEP-1) )
    endif

    call hecmw_get_amplitude_value(hecMESH%amp, id, t_eval, value)

  end subroutine heat_get_amplitude
end module m_heat_get_amplitude
