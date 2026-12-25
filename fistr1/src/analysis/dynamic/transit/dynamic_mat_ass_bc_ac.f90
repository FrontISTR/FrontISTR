!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> \brief This module contains functions to set acceleration boundary condition in dynamic analysis

module m_dynamic_mat_ass_bc_ac
contains

  !C***
  !> This subroutine set acceleration boundary condition in implicit dynamic analysis
  !C***

  subroutine DYNAMIC_MAT_ASS_BC_AC(cstep, hecMESH, hecMAT, fstrSOLID ,fstrDYNAMIC, fstrPARAM, hecEBC, &
      t_curr, iter)
    use m_fstr
    use m_table_dyn
    use m_dynamic_bc_util
    use mContact
    use hecmw_ebc_defer

    implicit none
    integer(kind=kint)                   :: cstep
    type(hecmwST_matrix)                 :: hecMAT
    type(hecmwST_local_mesh)             :: hecMESH
    type(fstr_solid)                     :: fstrSOLID
    type(fstr_dynamic)                   :: fstrDYNAMIC
    type(fstr_param)                     :: fstrPARAM !< analysis control parameters
    type(hecmwST_ebc)                    :: hecEBC !< prescribed displacements to be imposed after the MPC processing
    real(kind=kreal)                     :: t_curr
    integer :: iter

    type(tBCGroup)     :: bc
    integer(kind=kint) :: ig0, NDOF, ik, in, idof, k
    integer(kind=kint) :: flag_u
    real(kind=kreal)   :: b2, b3, b4
    real(kind=kreal)   :: RHS

    if( fstrSOLID%ACCELERATION_type == kbcInitial )return

    flag_u = 3

    b2 = fstrDYNAMIC%t_delta
    b3 = fstrDYNAMIC%t_delta**2*(0.5d0-fstrDYNAMIC%beta)
    b4 = fstrDYNAMIC%t_delta**2*fstrDYNAMIC%beta

    NDOF = hecMAT%NDOF

    do ig0 = 1, fstrSOLID%ACCELERATION_ngrp_tot
      call get_bc_group(cstep, hecMESH, fstrSOLID, flag_u, ig0, bc)
      if( .not. bc%active ) cycle
      call fstr_get_amplitude_dyn(hecMESH, fstrSOLID, fstrDYNAMIC, ig0, t_curr, bc%val, flag_u)

      do ik = bc%iS0, bc%iE0
        in = hecMESH%node_group%grp_item(ik)
        do idof = bc%idofS, bc%idofE
          k = NDOF*(in-1) + idof
          if( iter>1 ) then   ! increment
            RHS = 0.d0
          else
            RHS = b2*fstrDYNAMIC%VEL(k,1) + b3*fstrDYNAMIC%ACC(k,1) + b4*bc%val
          endif
          call hecmw_ebc_set(hecEBC, in, idof, RHS)
          if( fstr_is_contact_active() .and. fstrPARAM%contact_algo == kcaSLagrange  &
              .and. fstrPARAM%nlgeom .and. fstrDYNAMIC%idx_resp == 1 ) then
            call hecmw_mat_ass_bc_contactlag(hecMAT,in,idof,RHS)
          endif
        enddo
      enddo
    enddo

  end subroutine DYNAMIC_MAT_ASS_BC_AC


  !C***
  !> This function sets initial condition of acceleration
  !C***
  subroutine DYNAMIC_BC_INIT_AC(hecMESH, hecMAT, fstrSOLID ,fstrDYNAMIC, t_curr)
    use m_fstr
    use m_table_dyn
    use m_dynamic_bc_util

    implicit none
    type(hecmwST_matrix)     :: hecMAT
    type(hecmwST_local_mesh) :: hecMESH
    type(fstr_solid)         :: fstrSOLID
    type(fstr_dynamic)       :: fstrDYNAMIC
    real(kind=kreal)         :: t_curr

    type(tBCGroup)     :: bc
    integer(kind=kint) :: NDOF, ig0, ik, in, idof
    integer(kind=kint) :: flag_u

    if( fstrSOLID%ACCELERATION_type == kbcTransit )return

    flag_u = 3
    NDOF = hecMAT%NDOF

    do ig0 = 1, fstrSOLID%ACCELERATION_ngrp_tot
      call get_bc_group(1, hecMESH, fstrSOLID, flag_u, ig0, bc)
      if( .not. bc%active ) cycle
      call fstr_get_amplitude_dyn(hecMESH, fstrSOLID, fstrDYNAMIC, ig0, t_curr, bc%val, flag_u)

      do ik = bc%iS0, bc%iE0
        in = hecMESH%node_group%grp_item(ik)
        do idof = bc%idofS, bc%idofE
          fstrDYNAMIC%ACC(NDOF*(in-1)+idof,1) = bc%val
        end do
      enddo
    enddo

  end subroutine DYNAMIC_BC_INIT_AC

  !C***
  !> This subroutine set acceleration boundary condition in explicit dynamic analysis
  !C***
  subroutine DYNAMIC_EXPLICIT_ASS_AC(cstep, hecMESH, hecMAT, fstrSOLID ,fstrDYNAMIC, t_curr)
    use m_fstr
    use m_table_dyn
    use m_dynamic_bc_util

    implicit none
    integer(kind=kint)                   :: cstep
    type(hecmwST_matrix)                 :: hecMAT
    type(hecmwST_local_mesh)             :: hecMESH
    type(fstr_solid)                     :: fstrSOLID
    type(fstr_dynamic)                   :: fstrDYNAMIC
    real(kind=kreal)                     :: t_curr

    type(tBCGroup)     :: bc
    integer(kind=kint) :: ig0, NDOF, ik, in, idof, k
    integer(kind=kint) :: flag_u
    real(kind=kreal)   :: c1
    real(kind=kreal)   :: RHS

    if( fstrSOLID%ACCELERATION_type == kbcInitial )return

    flag_u = 3

    c1 = fstrDYNAMIC%t_delta**2

    NDOF = hecMAT%NDOF

    do ig0 = 1, fstrSOLID%ACCELERATION_ngrp_tot
      call get_bc_group(cstep, hecMESH, fstrSOLID, flag_u, ig0, bc)
      if( .not. bc%active ) cycle
      call fstr_get_amplitude_dyn(hecMESH, fstrSOLID, fstrDYNAMIC, ig0, t_curr, bc%val, flag_u)

      do ik = bc%iS0, bc%iE0
        in = hecMESH%node_group%grp_item(ik)
        do idof = bc%idofS, bc%idofE
          k = NDOF*(in-1) + idof
          RHS = 2.0*fstrDYNAMIC%DISP(k,1) - fstrDYNAMIC%DISP(k,3) + c1*bc%val
          hecMAT%B(k) = RHS*fstrDYNAMIC%VEC1(k)
        end do
      enddo
    enddo

  end subroutine DYNAMIC_EXPLICIT_ASS_AC

end module m_dynamic_mat_ass_bc_ac
