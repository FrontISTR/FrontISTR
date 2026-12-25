!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> \brief This module contains functions to set displacement boundary condition in dynamic analysis

module m_dynamic_mat_ass_bc

contains


  !>  This subroutine setup disp boundary condition in implicit dynamic analysis
  subroutine DYNAMIC_MAT_ASS_BC(cstep, hecMESH, hecMAT, fstrSOLID ,fstrDYNAMIC, fstrPARAM, hecEBC, &
      t_curr, iter)
    use m_fstr
    use m_table_dyn
    use m_dynamic_bc_util
    use mContact
    use m_utilities
    use hecmw_ebc_defer

    implicit none
    integer, intent(in)                  :: cstep !< current step
    type(hecmwST_matrix)                 :: hecMAT
    type(hecmwST_local_mesh)             :: hecMESH
    type(fstr_solid)                     :: fstrSOLID
    type(fstr_dynamic)                   :: fstrDYNAMIC
    type(fstr_param)                     :: fstrPARAM !< analysis control parameters
    type(hecmwST_ebc)                    :: hecEBC !< prescribed displacements to be imposed after the MPC processing
    real(kind=kreal)                     :: t_curr
    integer                              :: iter

    type(tBCGroup)     :: bc
    integer(kind=kint) :: ig0, ig, NDOF, iS0, iE0, ik, in, idof, iframe

    integer(kind=kint) :: flag_u
    real(kind=kreal)   :: RHS, f_t, f_t1

    !for rotation
    integer(kind=kint) :: n_rot, rid
    type(tRotInfo)     :: rinfo
    real(kind=kreal)   :: ccoord(3), cdiff(3), cdiff0(3)
    real(kind=kreal)   :: cddisp(3)
    integer(kind=kint) :: ntdof
    !
    ndof = hecMAT%NDOF
    ntdof = min(ndof,3)
    n_rot = fstrSOLID%BOUNDARY_ngrp_rot
    if( n_rot > 0 ) call fstr_RotInfo_init(n_rot, rinfo)

    flag_u = 1

    do ig0 = 1, fstrSOLID%BOUNDARY_ngrp_tot
      call get_bc_group(cstep, hecMESH, fstrSOLID, flag_u, ig0, bc)
      if( .not. bc%active ) cycle

      if( iter>1 ) then
        RHS=0.d0
      else
        f_t1 = bc%val
        call fstr_get_amplitude_dyn(hecMESH, fstrSOLID, fstrDYNAMIC, ig0, t_curr-fstrDYNAMIC%t_delta, f_t1, flag_u)
        f_t = bc%val
        call fstr_get_amplitude_dyn(hecMESH, fstrSOLID, fstrDYNAMIC, ig0, t_curr, f_t, flag_u)
        RHS = f_t - f_t1
      endif

      if( fstrSOLID%BOUNDARY_ngrp_rotID(ig0) > 0 ) then ! setup rotation information
        call fstr_RotInfo_set(rinfo, fstrSOLID%BOUNDARY_ngrp_rotID(ig0), fstrSOLID%BOUNDARY_ngrp_centerID(ig0), &
          fstrSOLID%BOUNDARY_ngrp_ID(ig0), fstrSOLID%BOUNDARY_ngrp_type(ig0), RHS)
        cycle
      endif

      do ik = bc%iS0, bc%iE0
        in = hecMESH%node_group%grp_item(ik)
        if( fstrSOLID%TRANSFORM_ngrp_tot > 0 ) then
          iframe = fstrSOLID%node_frame(in)
          if( iframe > 0 ) then
            do idof = bc%idofS, bc%idofE
              call hecmw_ebc_set_local(hecEBC, in, idof, RHS, fstrSOLID%frame_rot(:,:,iframe))
            enddo
            cycle
          endif
        endif

        do idof = bc%idofS, bc%idofE
          call hecmw_ebc_set(hecEBC, in, idof, RHS)
          if( fstr_is_contact_active() .and. fstrPARAM%contact_algo == kcaSLagrange  &
              .and. fstrPARAM%nlgeom .and. fstrDYNAMIC%idx_resp == 1 )  then
            call hecmw_mat_ass_bc_contactlag(hecMAT,in,idof,RHS)
          endif
        enddo
      enddo

    enddo

    !Apply rotational boundary condition
    do rid = 1, n_rot
      if( .not. rinfo%conds(rid)%active ) cycle
      cdiff = 0.d0
      cdiff0 = 0.d0
      cddisp = 0.d0

      if( iter<=1 ) then
        ig = rinfo%conds(rid)%center_ngrp_id
        call get_rotcenter_coord(hecMESH, fstrSOLID, ig, ndof, ccoord)
        do idof = 1, ntdof
          cddisp(idof) = hecmw_ngrp_get_totalvalue(hecMESH, ig, ndof, idof, hecEBC%val)
        enddo
      endif

      ig = rinfo%conds(rid)%torque_ngrp_id
      iS0 = hecMESH%node_group%grp_index(ig-1) + 1
      iE0 = hecMESH%node_group%grp_index(ig  )
      do ik = iS0, iE0
        in = hecMESH%node_group%grp_item(ik)
        if( iter<=1 ) then
          cdiff0(1:ntdof) = hecMESH%node(3*(in-1)+1:3*(in-1)+ntdof) &
            + fstrSOLID%unode(ndof*(in-1)+1:ndof*(in-1)+ntdof) - ccoord(1:ntdof)
          cdiff(1:3) = cdiff0(1:3)
          call rotate_3dvector_by_Rodrigues_formula(rinfo%conds(rid)%vec(1:3),cdiff(1:3))
        endif
        do idof = 1, ntdof
          RHS = cdiff(idof)-cdiff0(idof)+cddisp(idof)
          call hecmw_ebc_set(hecEBC, in, idof, RHS)
          if( fstr_is_contact_active() .and. fstrPARAM%solution_type == kstSTATIC   &
              .and. fstrPARAM%contact_algo == kcaSLagrange ) then
            call hecmw_mat_ass_bc_contactlag(hecMAT,in,idof,RHS)
          endif
        enddo
      enddo
    enddo

    if( n_rot > 0 ) call fstr_RotInfo_finalize(rinfo)

  end subroutine DYNAMIC_MAT_ASS_BC


  !C***
  !> This subroutine setup initial condition of displacement
  !C***
  subroutine DYNAMIC_BC_INIT(hecMESH, hecMAT, fstrSOLID ,fstrDYNAMIC, t_curr)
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
    integer(kind=kint) :: NDOF, ig0, ik, in, idof, iframe
    integer(kind=kint) :: flag_u
    real(kind=kreal)   :: t(3)

    flag_u = 1
    NDOF = hecMAT%NDOF

    do ig0 = 1, fstrSOLID%BOUNDARY_ngrp_tot
      if( fstrSOLID%BOUNDARY_ngrp_rotID(ig0) > 0 ) cycle
      call get_bc_group(1, hecMESH, fstrSOLID, flag_u, ig0, bc)
      if( .not. bc%active ) cycle
      call fstr_get_amplitude_dyn(hecMESH, fstrSOLID, fstrDYNAMIC, ig0, t_curr, bc%val, flag_u)

      do ik = bc%iS0, bc%iE0
        in = hecMESH%node_group%grp_item(ik)
        if( fstrSOLID%TRANSFORM_ngrp_tot > 0 ) then
          iframe = fstrSOLID%node_frame(in)
          if( iframe > 0 ) then
            do idof = bc%idofS, bc%idofE
              t(:) = fstrSOLID%frame_rot(idof,:,iframe)
              fstrDYNAMIC%DISP(NDOF*in-2:NDOF*in,1) = fstrDYNAMIC%DISP(NDOF*in-2:NDOF*in,1) &
                & + t(:)*( bc%val - dot_product(t(:), fstrDYNAMIC%DISP(NDOF*in-2:NDOF*in,1)) )
            end do
            cycle
          endif
        endif

        do idof = bc%idofS, bc%idofE
          fstrDYNAMIC%DISP(NDOF*(in-1)+idof,1) = bc%val
        end do
      enddo
    enddo

  end subroutine DYNAMIC_BC_INIT

  !>  This subroutine setup disp boundary condition in explicit dynamic analysis
  subroutine DYNAMIC_EXPLICIT_ASS_BC(cstep, hecMESH, hecMAT, fstrSOLID ,fstrDYNAMIC, t_curr)
    use m_fstr
    use m_table_dyn
    use m_dynamic_bc_util
    use m_utilities

    implicit none
    integer, intent(in)                  :: cstep !< current step
    type(hecmwST_matrix)                 :: hecMAT
    type(hecmwST_local_mesh)             :: hecMESH
    type(fstr_solid)                     :: fstrSOLID
    type(fstr_dynamic)                   :: fstrDYNAMIC
    real(kind=kreal)                     :: t_curr

    type(tBCGroup)     :: bc
    integer(kind=kint) :: ig0, ig, NDOF, iS0, iE0, ik, in, idof, iframe, k

    integer(kind=kint) :: flag_u
    real(kind=kreal)   :: RHS, t(3)

    !for rotation
    integer(kind=kint) :: n_rot, rid
    type(tRotInfo)     :: rinfo
    real(kind=kreal)   :: ccoord(3), cdiff(3), cdiff0(3)
    real(kind=kreal)   :: cdisp(3)
    integer(kind=kint) :: ntdof
    !
    ndof = hecMAT%NDOF
    ntdof = min(ndof,3)
    n_rot = fstrSOLID%BOUNDARY_ngrp_rot
    if( n_rot > 0 ) call fstr_RotInfo_init(n_rot, rinfo)

    flag_u = 1

    do ig0 = 1, fstrSOLID%BOUNDARY_ngrp_tot
      call get_bc_group(cstep, hecMESH, fstrSOLID, flag_u, ig0, bc)
      if( .not. bc%active ) cycle
      call fstr_get_amplitude_dyn(hecMESH, fstrSOLID, fstrDYNAMIC, ig0, t_curr, bc%val, flag_u)

      if( fstrSOLID%BOUNDARY_ngrp_rotID(ig0) > 0 ) then ! setup rotation information
        call fstr_RotInfo_set(rinfo, fstrSOLID%BOUNDARY_ngrp_rotID(ig0), fstrSOLID%BOUNDARY_ngrp_centerID(ig0), &
          fstrSOLID%BOUNDARY_ngrp_ID(ig0), fstrSOLID%BOUNDARY_ngrp_type(ig0), bc%val)
        cycle
      endif

      do ik = bc%iS0, bc%iE0
        in = hecMESH%node_group%grp_item(ik)
        ! VEC1 of a node with a frame is the same in the three directions (fstr_set_explicit_mass)
        if( fstrSOLID%TRANSFORM_ngrp_tot > 0 ) then
          iframe = fstrSOLID%node_frame(in)
          if( iframe > 0 ) then
            do idof = bc%idofS, bc%idofE
              t(:) = fstrSOLID%frame_rot(idof,:,iframe)
              hecMAT%B(NDOF*in-2:NDOF*in) = hecMAT%B(NDOF*in-2:NDOF*in) &
                & + t(:)*( bc%val*fstrDYNAMIC%VEC1(NDOF*in-2) - dot_product(t(:), hecMAT%B(NDOF*in-2:NDOF*in)) )
            end do
            cycle
          endif
        endif

        do idof = bc%idofS, bc%idofE
          k = NDOF*(in-1) + idof
          hecMAT%B(k) = bc%val*fstrDYNAMIC%VEC1(k)
        end do
      enddo
    enddo

    !Apply rotational boundary condition (prescribed absolute displacement)
    !  The explicit scheme stores the absolute prescribed displacement in hecMAT%B
    !  (B = u*VEC1, so that X = B/VEC1 = u). The rotation factor in rinfo%vec is the
    !  total rotation at t_curr (val*f_t), hence the original offset r0 = x0 - c is
    !  rotated and u = (R*r0 - r0) + c_disp.
    do rid = 1, n_rot
      if( .not. rinfo%conds(rid)%active ) cycle
      cdiff = 0.d0
      cdiff0 = 0.d0
      cdisp = 0.d0

      ig = rinfo%conds(rid)%center_ngrp_id
      do idof = 1, ntdof
        ccoord(idof) = hecmw_ngrp_get_totalvalue(hecMESH, ig, 3, idof, hecMESH%node)
        cdisp(idof)  = hecmw_ngrp_get_totalvalue(hecMESH, ig, ndof, idof, fstrSOLID%unode)
      enddo

      ig = rinfo%conds(rid)%torque_ngrp_id
      iS0 = hecMESH%node_group%grp_index(ig-1) + 1
      iE0 = hecMESH%node_group%grp_index(ig  )
      do ik = iS0, iE0
        in = hecMESH%node_group%grp_item(ik)
        cdiff0(1:ntdof) = hecMESH%node(3*(in-1)+1:3*(in-1)+ntdof) - ccoord(1:ntdof)
        cdiff(1:3) = cdiff0(1:3)
        call rotate_3dvector_by_Rodrigues_formula(rinfo%conds(rid)%vec(1:3),cdiff(1:3))
        do idof = 1, ntdof
          k = NDOF*(in-1) + idof
          RHS = cdiff(idof) - cdiff0(idof) + cdisp(idof)
          hecMAT%B(k) = RHS*fstrDYNAMIC%VEC1(k)
        enddo
      enddo
    enddo

    if( n_rot > 0 ) call fstr_RotInfo_finalize(rinfo)

  end subroutine DYNAMIC_EXPLICIT_ASS_BC

end module m_dynamic_mat_ass_bc
