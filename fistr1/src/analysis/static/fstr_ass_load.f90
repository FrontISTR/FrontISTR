!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> \brief  This module provides functions to take into account external load

module m_fstr_ass_load
  use m_fstr
  use m_static_lib
  use m_fstr_precheck
  use m_fstr_elemact
  use mMechGauss
  use mReadTemp
  use mULoad
  use m_fstr_spring
  use m_common_struct
  use m_utilities
  
  implicit none
  
contains
  !
  !======================================================================!
  !> This subroutine assemble following external force into fstrSOLID%GL and hecMAT%B afterwards
  !>  -#  concentrated nodal force
  !>  -#  surface pressure
  !>  -#  volume force
  !>  -#  thermal force

  subroutine fstr_ass_load(cstep, ctime, hecMESH, hecMAT, fstrSOLID, fstrPARAM)
    !======================================================================!
    integer(kind=kint), intent(in)       :: cstep !< current step
    real(kind=kreal), intent(in)         :: ctime  !< target time
    type(hecmwST_matrix), intent(inout)  :: hecMAT !< hecmw matrix
    type(hecmwST_local_mesh), intent(in) :: hecMESH !< hecmw mesh
    type(fstr_solid), intent(inout)      :: fstrSOLID !< fstr_solid
    type(fstr_param), intent(inout)      :: fstrPARAM !< analysis control parameters

    ! Initialize the global load vector
    fstrSOLID%GL(:) = 0.0d0
    fstrSOLID%EFORCE(:) = 0.0d0

    ! Process concentrated nodal forces (CLOAD)
    call process_concentrated_loads(cstep, ctime, hecMESH, fstrSOLID)
    
    ! Process distributed loads (DLOAD) - surface pressure and volume force
    call process_distributed_loads(cstep, ctime, hecMESH, fstrSOLID)
    
    ! Process user-defined loads
    call process_user_loads(cstep, fstrSOLID)
    
    ! Update global load vector
    call hecmw_update_R(hecMESH, fstrSOLID%GL, hecMESH%n_node, hecMESH%n_dof)
    
    ! Update right-hand side vector
    call hecmw_mat_clear_b(hecMAT)
    call update_rhs_vector(hecMESH, hecMAT, fstrSOLID)
    
    ! Process thermal loads (TLOAD)
    call process_thermal_loads(cstep, ctime, hecMESH, hecMAT, fstrSOLID, fstrPARAM)
    
    ! Process spring forces
    call fstr_Update_NDForce_spring(cstep, hecMESH, fstrSOLID, hecMAT%B)
    
  end subroutine fstr_ass_load

  !======================================================================!
  !> Process concentrated nodal forces (CLOAD)
  !======================================================================!
  subroutine process_concentrated_loads(cstep, ctime, hecMESH, fstrSOLID)
    integer(kind=kint), intent(in)       :: cstep
    real(kind=kreal), intent(in)         :: ctime
    type(hecmwST_local_mesh), intent(in) :: hecMESH
    type(fstr_solid), intent(inout)      :: fstrSOLID
    
    integer(kind=kint) :: n_rot, rid, n_nodes, idof, ndof, ntdof
    integer(kind=kint) :: ig0, ig, ityp, iS0, iE0, ik, in, grpid, jj_n_amp, iframe
    real(kind=kreal)   :: aval, fval, tval
    real(kind=kreal)   :: normal(3), ccoord(3), cdisp(3), cdiff(3)
    real(kind=kreal)   :: vect(60)
    type(tRotInfo)     :: rinfo
    
    ndof = hecMESH%n_dof
    ntdof = min(ndof,3)

    ! Initialize rotation information for torque loads
    n_rot = fstrSOLID%CLOAD_ngrp_rot
    if (n_rot > 0) call fstr_RotInfo_init(n_rot, rinfo)

    ! Process all concentrated loads
    do ig0 = 1, fstrSOLID%CLOAD_ngrp_tot
      grpid = fstrSOLID%CLOAD_ngrp_GRPID(ig0)
      if (.not. fstr_isLoadActive(fstrSOLID, grpid, cstep)) cycle
      ig = fstrSOLID%CLOAD_ngrp_ID(ig0)
      ityp = fstrSOLID%CLOAD_ngrp_DOF(ig0)
      fval = fstrSOLID%CLOAD_ngrp_val(ig0)
      jj_n_amp = fstrSOLID%CLOAD_ngrp_amp(ig0)
      aval = fval
      if (jj_n_amp <= 0) then  ! Amplitude not defined
        aval = fstrSOLID%FACTOR(2) * fval
      else
        call fstr_get_amplitude(hecMESH, fstrSOLID, cstep, jj_n_amp, ctime, aval)
      endif

      ! A load continuing from a previous step is held at its nominal value,
      ! BUT only when no amplitude is given. An explicit AMP= prescribes the
      ! load's time history, so it is honored in every active step (consistent
      ! with the dynamic load path, which has no such override).
      ! A load removed in this step decreases linearly from it to zero, likewise.
      if (jj_n_amp <= 0 .and. fstr_isLoadActive(fstrSOLID, grpid, cstep-1)) aval = fval
      if (jj_n_amp <= 0 .and. fstr_isLoadRemoved(fstrSOLID, grpid, cstep)) aval = (1.0d0 - fstrSOLID%FACTOR(2)) * fval
      iS0 = hecMESH%node_group%grp_index(ig-1) + 1
      iE0 = hecMESH%node_group%grp_index(ig)

      if( fstrSOLID%CLOAD_ngrp_rotID(ig0) > 0 ) then ! setup torque load information
        rid = fstrSOLID%CLOAD_ngrp_rotID(ig0)
        if (.not. rinfo%conds(rid)%active) then
          rinfo%conds(rid)%active = .true.
          rinfo%conds(rid)%center_ngrp_id = fstrSOLID%CLOAD_ngrp_centerID(ig0)
          rinfo%conds(rid)%torque_ngrp_id = ig
        endif
        rinfo%conds(rid)%vec(mod(ityp-1,3)+1) = aval
        cycle
      endif
      if( ityp > ndof ) cycle

      do ik = iS0, iE0
        in = hecMESH%node_group%grp_item(ik)
        if (fstrSOLID%TRANSFORM_ngrp_tot > 0) then
          iframe = fstrSOLID%node_frame(in)
          if (iframe > 0) then
            fstrSOLID%GL(ndof*(in-1)+1:ndof*in) = fstrSOLID%GL(ndof*(in-1)+1:ndof*in) &
              + aval * fstrSOLID%frame_rot(ityp,:,iframe)
            cycle
          endif
        endif
        fstrSOLID%GL(ndof*(in-1)+ityp) = fstrSOLID%GL(ndof*(in-1)+ityp) + aval
      enddo
    enddo

    !Add torque load to fstrSOLID%GL
    do rid = 1, n_rot
      if (.not. rinfo%conds(rid)%active) cycle
      ! Get number of slave nodes
      n_nodes = hecmw_ngrp_get_number(hecMESH, rinfo%conds(rid)%torque_ngrp_id)

      ! Get center node
      ig = rinfo%conds(rid)%center_ngrp_id
      do idof = 1, ntdof
        ccoord(idof) = hecmw_ngrp_get_totalvalue(hecMESH, ig, 3, idof, hecMESH%node)
        cdisp(idof) = hecmw_ngrp_get_totalvalue(hecMESH, ig, ndof, idof, fstrSOLID%unode)
        cdisp(idof) = cdisp(idof) + hecmw_ngrp_get_totalvalue(hecMESH, ig, ndof, idof, fstrSOLID%dunode)
      enddo
      ccoord(1:ntdof) = ccoord(1:ntdof) + cdisp(1:ntdof)

      tval = dsqrt(dot_product(rinfo%conds(rid)%vec(1:3), rinfo%conds(rid)%vec(1:3)))
      if (tval < 1.d-16) then
        write(*,*) '###ERROR### : norm of torque vector must be > 0.0'
        call hecmw_abort(hecmw_comm_get_comm())
      endif
      normal(1:3) = rinfo%conds(rid)%vec(1:3) / tval
      tval = tval / dble(n_nodes)

      cdiff = 0.d0
      ig = rinfo%conds(rid)%torque_ngrp_id
      iS0 = hecMESH%node_group%grp_index(ig-1) + 1
      iE0 = hecMESH%node_group%grp_index(ig)
      do ik = iS0, iE0
        in = hecMESH%node_group%grp_item(ik)
        cdiff(1:ntdof) = hecMESH%node(3*(in-1)+1:3*(in-1)+ntdof) + fstrSOLID%unode(ndof*(in-1)+1:ndof*(in-1)+ntdof) &
          & + fstrSOLID%dunode(ndof*(in-1)+1:ndof*(in-1)+ntdof) - ccoord(1:ntdof)
        call cross_product(normal,cdiff,vect(1:3))
        fval = dot_product(vect(1:3), vect(1:3))
        if (fval < 1.d-16) then
          write(*,*) '###ERROR### : torque node is at the same position as that of center node in rotational surface.'
          call hecmw_abort(hecmw_comm_get_comm())
        endif
        vect(1:ntdof) = (tval/fval) * vect(1:ntdof)
        fstrSOLID%GL(ndof*(in-1)+1:ndof*(in-1)+ntdof) = fstrSOLID%GL(ndof*(in-1)+1:ndof*(in-1)+ntdof) + vect(1:ntdof)
      enddo
    enddo
    if (n_rot > 0) call fstr_RotInfo_finalize(rinfo)
    
  end subroutine process_concentrated_loads
    !
    ! -------------------------------------------------------------------
    !  DLOAD
    ! -------------------------------------------------------------------
  subroutine process_distributed_loads(cstep, ctime, hecMESH, fstrSOLID)
    integer(kind=kint), intent(in)       :: cstep
    real(kind=kreal), intent(in)         :: ctime
    type(hecmwST_local_mesh), intent(in) :: hecMESH
    type(fstr_solid), intent(inout)      :: fstrSOLID
    
    integer(kind=kint) :: ndof, ig0, ig, ltype, iS0, iE0, ik, icel, ic_type, nn, is
    integer(kind=kint) :: isect, id, iset, ihead, nsize, grpid, i, j, jj_n_amp
    integer(kind=kint) :: iwk(60), nodLocal(20)
    real(kind=kreal)   :: xx(20), yy(20), zz(20), vect(60), params(0:6)
    real(kind=kreal)   :: factor, aval, rho, thick, pa1
    logical            :: fg_surf
    type(tMaterial), pointer :: material
    
    ndof = hecMESH%n_dof
    
    do ig0 = 1, fstrSOLID%DLOAD_ngrp_tot
      grpid = fstrSOLID%DLOAD_ngrp_GRPID(ig0)
      if (.not. fstr_isLoadActive(fstrSOLID, grpid, cstep)) cycle
      jj_n_amp = fstrSOLID%DLOAD_ngrp_amp(ig0)
      ig = fstrSOLID%DLOAD_ngrp_ID(ig0)
      ltype = fstrSOLID%DLOAD_ngrp_LID(ig0)
      do i = 0, 6
        params(i) = fstrSOLID%DLOAD_ngrp_params(i, ig0)
      enddo
      if (jj_n_amp <= 0) then  ! Amplitude not defined
        factor = fstrSOLID%factor(2)
      else
        ! params(0) is the load magnitude (pressure / body force value,
        ! gravity acceleration, or angular velocity). Passing it to the
        ! evaluator lets VALUE=ABSOLUTE replace the magnitude with the
        ! amplitude value, while VALUE=RELATIVE reduces the factor to a(t).
        aval = params(0)
        call fstr_get_amplitude(hecMESH, fstrSOLID, cstep, jj_n_amp, ctime, aval)
        if (dabs(params(0)) > 1.d-30) then
          factor = aval / params(0)
        else
          factor = 1.0d0
        endif
      endif

      ! Continuing load held at nominal only when no amplitude is given;
      ! an explicit AMP= is honored in every active step (see CLOAD above).
      if (jj_n_amp <= 0 .and. fstr_isLoadActive(fstrSOLID, grpid, cstep-1)) factor = 1.0d0
      if (jj_n_amp <= 0 .and. fstr_isLoadRemoved(fstrSOLID, grpid, cstep)) factor = 1.0d0 - fstrSOLID%FACTOR(2)
      ! ----- START & END
      fg_surf = (ltype == 100)
      if( fg_surf ) then                  ! surface group
        iS0 = hecMESH%surf_group%grp_index(ig-1) + 1
        iE0 = hecMESH%surf_group%grp_index(ig)
      else                                ! element group
        iS0 = hecMESH%elem_group%grp_index(ig-1) + 1
        iE0 = hecMESH%elem_group%grp_index(ig)
      endif
      do ik = iS0, iE0
        if( fg_surf ) then                ! surface group
          ltype = hecMESH%surf_group%grp_item(2*ik) * 10
          icel = hecMESH%surf_group%grp_item(2*ik-1)
          ic_type = hecMESH%elem_type(icel)
        else                              ! element group
          icel = hecMESH%elem_group%grp_item(ik)
          ic_type = hecMESH%elem_type(icel)
        endif

        !ELEMENT ACTIVATION
        if( fstrSOLID%elements(icel)%elemact_flag == kELACT_INACTIVE ) cycle

        if (hecmw_is_etype_link(ic_type)) cycle
        if (hecmw_is_etype_patch(ic_type)) cycle
        ! if( ic_type==3422 ) ic_type=342
        nn = hecmw_get_max_node(ic_type)
        ! ----- node ID
        is = hecMESH%elem_node_index(icel-1)
        if (fstrSOLID%DLOAD_follow == 0) then
          do j = 1, nn
            nodLOCAL(j) = hecMESH%elem_node_item (is+j)
            ! ----- nodal coordinate
            xx(j) = hecMESH%node( 3*nodLOCAL(j)-2 )
            yy(j) = hecMESH%node( 3*nodLOCAL(j)-1 )
            zz(j) = hecMESH%node( 3*nodLOCAL(j)   )
            ! ----- create iwk array ***
            do i = 1, ndof
              iwk( ndof*(j-1)+i ) = ndof*( nodLOCAL(j)-1 )+i
            enddo
          enddo
        else
          do j = 1, nn
            nodLOCAL(j) = hecMESH%elem_node_item (is+j)
            ! ----- nodal coordinate
            if (ndof==2) then
              xx(j) = hecMESH%node( 3*nodLOCAL(j)-2 )+fstrSOLID%unode( 2*nodLOCAL(j)-1 )+fstrSOLID%dunode( 2*nodLOCAL(j)-1 )
              yy(j) = hecMESH%node( 3*nodLOCAL(j)-1 )+fstrSOLID%unode( 2*nodLOCAL(j)   )+fstrSOLID%dunode( 2*nodLOCAL(j)   )
            else if (ndof==3) then
              xx(j) = hecMESH%node( 3*nodLOCAL(j)-2 )+fstrSOLID%unode( 3*nodLOCAL(j)-2 )+fstrSOLID%dunode( 3*nodLOCAL(j)-2 )
              yy(j) = hecMESH%node( 3*nodLOCAL(j)-1 )+fstrSOLID%unode( 3*nodLOCAL(j)-1 )+fstrSOLID%dunode( 3*nodLOCAL(j)-1 )
              zz(j) = hecMESH%node( 3*nodLOCAL(j)   )+fstrSOLID%unode( 3*nodLOCAL(j)   )+fstrSOLID%dunode( 3*nodLOCAL(j)   )
            else if (ndof==6) then
              xx(j) = hecMESH%node( 3*nodLOCAL(j)-2 )+fstrSOLID%unode( 6*nodLOCAL(j)-5 )+fstrSOLID%dunode( 6*nodLOCAL(j)-5 )
              yy(j) = hecMESH%node( 3*nodLOCAL(j)-1 )+fstrSOLID%unode( 6*nodLOCAL(j)-4 )+fstrSOLID%dunode( 6*nodLOCAL(j)-4 )
              zz(j) = hecMESH%node( 3*nodLOCAL(j)   )+fstrSOLID%unode( 6*nodLOCAL(j)-3 )+fstrSOLID%dunode( 6*nodLOCAL(j)-3 )
            endif
            ! ----- create iwk array ***
            do i = 1, ndof
              iwk( ndof*(j-1)+i ) = ndof*( nodLOCAL(j)-1 )+i
            enddo
          enddo
        endif
        ! ----- section  ID
        isect = hecMESH%section_ID(icel)
        ! ----- Get Properties
        material => fstrSOLID%elements(icel)%gausses(1)%pMaterial
        rho = material%variables(M_DENSITY)
        call fstr_get_thickness(hecMESH, isect, thick)
        ! ----- Section Data
        if (ndof == 2) then
          id = hecMESH%section%sect_opt(isect)
          iset = getSectType(id)
          pa1 = 1.d0
        endif
        ! ----- Create local stiffness
        if (ic_type==301)then
          ihead = hecMESH%section%sect_R_index(isect-1)
          call DL_C1(nn,ndof,xx(1:nn),yy(1:nn),zz(1:nn),rho,thick,ltype,params,vect(1:nn*ndof),nsize)

        elseif( ic_type == 241 .or. ic_type == 242 .or. ic_type == 231 .or. ic_type == 232 .or. ic_type == 2322 ) then
          call DL_C2(ic_type,nn,xx(1:nn),yy(1:nn),rho,pa1,ltype,params,vect(1:nn*ndof),nsize,iset)

        else if ( ic_type == 341 .or. ic_type == 351 .or. ic_type == 361 .or.   &
            ic_type == 342 .or. ic_type == 352 .or. ic_type == 362 ) then
          call DL_C3(ic_type,nn,xx(1:nn),yy(1:nn),zz(1:nn),rho,ltype,params,vect(1:nn*ndof),nsize)

        else if ( ic_type == 641 ) then
          ihead = hecMESH%section%sect_R_index(isect-1)
          rho = rho + fstrSOLID%sections(isect)%nsm/hecMESH%section%sect_R_item(ihead+4)
          call DL_Beam_641(ic_type, nn, xx(1:nn), yy(1:nn), zz(1:nn), rho, ltype, params, &
            hecMESH%section%sect_R_item(ihead+1:), vect(1:nn*ndof), nsize)

        else if( ( ic_type == 741 ) .or. ( ic_type == 743 ) .or. ( ic_type == 731 ) ) then
          rho = rho + fstrSOLID%sections(isect)%nsm/thick
          call DL_Shell(ic_type, nn, ndof, xx, yy, zz, rho, thick, ltype, params, vect, nsize, &
            fstrSOLID%elements(icel)%gausses, fstrSOLID%elements(icel))

        else if( ( ic_type==761 ) .or. ( ic_type==781 ) ) then
          rho = rho + fstrSOLID%sections(isect)%nsm/thick
          call DL_Shell_33(ic_type, nn, ndof, xx, yy, zz, rho, thick, ltype, params, vect, nsize, &
            fstrSOLID%elements(icel)%gausses)

        else
          nsize = 0
          write(*,*)"### WARNING: DLOAD",ic_type

        endif
        ! ----- Add vector
        do j = 1, nsize
          fstrSOLID%GL(iwk(j)) = fstrSOLID%GL(iwk(j)) + factor * vect(j)
        enddo
      enddo
    enddo
    
  end subroutine process_distributed_loads

    ! -----Uload
  subroutine process_user_loads(cstep, fstrSOLID)
    integer(kind=kint), intent(in)  :: cstep
    type(fstr_solid), intent(inout) :: fstrSOLID
    
    real(kind=kreal) :: factor
    
    factor = fstrSOLID%factor(2)
    call uloading(cstep, factor, fstrSOLID%GL)
    
  end subroutine process_user_loads

  !======================================================================!
  !> Update right-hand side vector
  !======================================================================!
  subroutine update_rhs_vector(hecMESH, hecMAT, fstrSOLID)
    type(hecmwST_local_mesh), intent(in) :: hecMESH
    type(hecmwST_matrix), intent(inout)  :: hecMAT
    type(fstr_solid), intent(inout)      :: fstrSOLID
    
    integer(kind=kint) :: i
    
    do i = 1, hecMESH%n_node * hecMESH%n_dof
      hecMAT%B(i) = fstrSOLID%GL(i) - fstrSOLID%QFORCE(i)
    enddo
    
    do i = 1, hecMAT%NDOF * hecMAT%NP
      !thermal load is not considered
      fstrSOLID%EFORCE(i) = fstrSOLID%GL(i)
    enddo
    
  end subroutine update_rhs_vector

    ! -------------------------------------------------------------------
    !  TLOAD : THERMAL LOAD USING TEMPERATURE
    ! -------------------------------------------------------------------
  subroutine process_thermal_loads(cstep, ctime, hecMESH, hecMAT, fstrSOLID, fstrPARAM)
    integer(kind=kint), intent(in)       :: cstep
    real(kind=kreal), intent(in)         :: ctime
    type(hecmwST_local_mesh), intent(in) :: hecMESH
    type(hecmwST_matrix), intent(inout)  :: hecMAT
    type(fstr_solid), intent(inout)      :: fstrSOLID
    type(fstr_param), intent(in)         :: fstrPARAM
    
    integer(kind=kint) :: ndof, ig0, ig, iS0, iE0, ik, in, grpid
    integer(kind=kint) :: itype, is, iE, icel, ic_type, nn, isect, cdsys_ID, id, iset
    integer(kind=kint) :: i, j, ihead, nodLocal(20), iwk(60)
    real(kind=kreal)   :: factor, fval, pa1
    real(kind=kreal)   :: xx(20), yy(20), zz(20), tt(20), tt0(20), coords(3,3), vect(60)
    real(kind=kreal)   :: local_coords(3,3)  ! Local copy for coordinate transformation
    
    ndof = hecMESH%n_dof
    
    if (fstrSOLID%TEMP_ngrp_tot > 0 .or. fstrSOLID%TEMP_irres > 0) then
      do ig0 = 1, fstrSOLID%TEMP_ngrp_tot
        grpid = fstrSOLID%TEMP_ngrp_GRPID(ig0)
        if (.not. fstr_isLoadActive(fstrSOLID, grpid, cstep)) cycle
        factor = fstrSOLID%factor(2)
        if (fstr_isLoadActive(fstrSOLID, grpid, cstep-1)) factor = 1.0d0
        ig = fstrSOLID%TEMP_ngrp_ID(ig0)
        fval = fstrSOLID%TEMP_ngrp_val(ig0)
        iS0 = hecMESH%node_group%grp_index(ig-1) + 1
        iE0 = hecMESH%node_group%grp_index(ig)
        do ik = iS0, iE0
          in = hecMESH%node_group%grp_item(ik)
          pa1 = fstrSOLID%temp_bak(in)
          fstrSOLID%temperature(in) = pa1 + (fval - pa1) * factor
        enddo
      enddo
      
      if (fstrSOLID%TEMP_irres > 0) then
        call read_temperature_result(hecMESH, fstrSOLID%TEMP_irres, fstrSOLID%TEMP_tstep, &
          &  fstrSOLID%TEMP_rtype, fstrSOLID%TEMP_interval, fstrSOLID%TEMP_factor, ctime, &
          &  fstrSOLID%temperature, fstrSOLID%temp_bak)
      endif
    endif

    ! ----- elemact element
    if( fstrSOLID%elemact%ELEMACT_egrp_tot > 0 ) &
      &  call fstr_update_elemact_solid( hecMESH, fstrSOLID, cstep, ctime )

    if( fstrSOLID%TEMP_ngrp_tot > 0 .or. fstrSOLID%TEMP_irres > 0 ) then
      ! ----- element TYPE loop.
      do itype = 1, hecMESH%n_elem_type
        is = hecMESH%elem_type_index(itype-1) + 1
        iE = hecMESH%elem_type_index(itype)
        ic_type = hecMESH%elem_type_item(itype)
        if (hecmw_is_etype_link(ic_type)) cycle
        if (hecmw_is_etype_patch(ic_type)) cycle
        if (ic_type == 511) cycle ! springs and dashpots do not expand
        ! ----- Set number of nodes
        nn = hecmw_get_max_node(ic_type)
        
        ! ----- element loop
        do icel = is, iE

          !ELEMENT ACTIVATION
          if( fstrSOLID%elements(icel)%elemact_flag == kELACT_INACTIVE ) cycle

          ! ----- node ID
          is = hecMESH%elem_node_index(icel-1)
          do j = 1, nn
            nodLocal(j) = hecMESH%elem_node_item(is+j)
            ! ----- nodal coordinate
            if (ndof == 2) then
              xx(j) = hecMESH%node(3*nodLocal(j)-2) + fstrSOLID%unode(ndof*nodLocal(j)-1)
              yy(j) = hecMESH%node(3*nodLocal(j)-1) + fstrSOLID%unode(ndof*nodLocal(j))
            else if (ndof == 3) then
              xx(j) = hecMESH%node(3*nodLocal(j)-2) + fstrSOLID%unode(ndof*nodLocal(j)-2)
              yy(j) = hecMESH%node(3*nodLocal(j)-1) + fstrSOLID%unode(ndof*nodLocal(j)-1)
              zz(j) = hecMESH%node(3*nodLocal(j)) + fstrSOLID%unode(ndof*nodLocal(j))
            endif
            tt0(j) = fstrSOLID%last_temp(nodLocal(j))
            tt(j) = fstrSOLID%temperature(nodLocal(j))
            ! ----- create iwk array ***
            do i = 1, ndof
              iwk(ndof*(j-1)+i) = ndof*(nodLocal(j)-1)+i
            enddo
          enddo
          
          ! ----- section  Data
          isect = hecMESH%section_ID(icel)
          cdsys_ID = hecMESH%section%sect_orien_ID(isect)
          call get_coordsys(cdsys_ID, hecMESH, fstrSOLID, coords, icel)

          if( ndof == 2 ) then
            id=hecMESH%section%sect_opt(isect)
            iset = getSectType(id)
            pa1 = 1.0d0
          endif
          
          if (ic_type == 641) then
            isect = hecMESH%section_ID(icel)
            ihead = hecMESH%section%sect_R_index(isect-1)
            
            call TLOAD_Beam_641( nn, ndof, xx(1:nn), yy(1:nn), zz(1:nn), tt(1:nn), tt0(1:nn),    &
              fstrSOLID%elements(icel)%gausses, hecMESH%section%sect_R_item(ihead+1:), &
              fstrSOLID%ref_temp, &
              vect(1:nn*ndof))
            
            do j = 1, ndof*nn
              hecMAT%B(iwk(j)) = hecMAT%B(iwk(j)) + vect(j)
            enddo
            cycle
          endif
          
          ! Local copy of coordinate data
          local_coords = coords
          
          ! Calculate thermal load based on element type
          call calculate_thermal_load(ic_type, nn, xx, yy, zz, tt, tt0, isect, ndof, &
                                     fstrSOLID, fstrPARAM, icel, vect, cdsys_ID, local_coords, &
                                     iset, pa1, iwk, hecMAT%B)
        enddo
      enddo
    endif
    
  end subroutine process_thermal_loads

  !======================================================================!
  !> Calculate thermal load based on element type
  !======================================================================!
  subroutine calculate_thermal_load(ic_type, nn, xx, yy, zz, tt, tt0, isect, ndof, &
                                   fstrSOLID, fstrPARAM, icel, vect, cdsys_ID, coords, &
                                   iset, pa1, iwk, B)
    integer(kind=kint), intent(in)       :: ic_type, nn, isect, ndof, cdsys_ID, iset
    real(kind=kreal), intent(in)         :: xx(*), yy(*), zz(*), tt(*), tt0(*), pa1
    real(kind=kreal), intent(inout)      :: coords(3,3)  ! Changed INTENT from IN to INOUT
    type(fstr_solid), intent(in)         :: fstrSOLID
    type(fstr_param), intent(in)         :: fstrPARAM
    integer(kind=kint), intent(in)       :: icel
    real(kind=kreal), intent(out)        :: vect(*)
    integer(kind=kint), intent(in)       :: iwk(*)
    real(kind=kreal), intent(inout)      :: B(*)
    
    integer(kind=kint) :: j, etype
    
    ! 2D elements
    if (ic_type == 241 .or. ic_type == 242 .or. ic_type == 231 .or. ic_type == 232) then
      call TLOAD_C2(ic_type, nn, xx(1:nn), yy(1:nn), tt(1:nn), tt0(1:nn), &
                   fstrSOLID%elements(icel)%gausses, pa1, iset, vect(1:nn*2))
    
    else if (ic_type == 361) then
      if (fstrSOLID%sections(isect)%elemopt361 == kel361FI) then
              call TLOAD_C3                                                          &
                ( ic_type, nn, xx(1:nn), yy(1:nn), zz(1:nn), tt(1:nn), tt0(1:nn), fstrSOLID%ref_temp, &
                     fstrSOLID%elements(icel)%gausses, vect(1:nn*ndof), cdsys_ID, coords)
      else if (fstrSOLID%sections(isect)%elemopt361 == kel361BBAR) then
              call TLOAD_C3D8Bbar                                                          &
                ( ic_type, nn, xx(1:nn), yy(1:nn), zz(1:nn), tt(1:nn), tt0(1:nn), fstrSOLID%ref_temp, &
                           fstrSOLID%elements(icel)%gausses, vect(1:nn*ndof), cdsys_ID, coords)
      else if (fstrSOLID%sections(isect)%elemopt361 == kel361IC) then
              call TLOAD_C3D8IC                                                            &
                ( ic_type, nn, xx(1:nn), yy(1:nn), zz(1:nn), tt(1:nn), tt0(1:nn), fstrSOLID%ref_temp, &
                         fstrSOLID%elements(icel)%gausses, vect(1:nn*ndof), cdsys_ID, coords)
      else if (fstrSOLID%sections(isect)%elemopt361 == kel361FBAR) then
              call TLOAD_C3D8Fbar                                                            &
                ( ic_type, nn, xx(1:nn), yy(1:nn), zz(1:nn), tt(1:nn), tt0(1:nn), fstrSOLID%ref_temp, &
                           fstrSOLID%elements(icel)%gausses, vect(1:nn*ndof), cdsys_ID, coords)
      else if (fstrSOLID%sections(isect)%elemopt361 == kel361UP) then
              ! UP element : reuse the standard C3 thermal load. Note the thermal
              ! strain is volumetric and TLOAD_C3 uses the full elastic matrix, so
              ! this is not strictly consistent with the u-p deviatoric/pressure
              ! split (see report); provided for basic thermal loading support.
              call TLOAD_C3                                                          &
                ( ic_type, nn, xx(1:nn), yy(1:nn), zz(1:nn), tt(1:nn), tt0(1:nn), fstrSOLID%ref_temp, &
                fstrSOLID%elements(icel)%gausses, vect(1:nn*ndof), cdsys_ID, coords )
      else if (fstrSOLID%sections(isect)%elemopt361 == kel361RI) then
              call TLOAD_C3D8RI                                                      &
                ( ic_type, nn, xx(1:nn), yy(1:nn), zz(1:nn), tt(1:nn), tt0(1:nn), fstrSOLID%ref_temp, &
                fstrSOLID%elements(icel)%gausses, vect(1:nn*ndof), cdsys_ID, coords )
      endif

    else if (ic_type == 341 .or. ic_type == 351 .or. &
             ic_type == 342 .or. ic_type == 352 .or. ic_type == 362) then
            call TLOAD_C3                                                                &
              ( ic_type, nn, xx(1:nn), yy(1:nn), zz(1:nn), tt(1:nn), tt0(1:nn), fstrSOLID%ref_temp, &
                   fstrSOLID%elements(icel)%gausses, vect(1:nn*ndof), cdsys_ID, coords)
    
    else if (ic_type == 741 .or. ic_type == 743 .or. ic_type == 731 .or. &
             ic_type == 761 .or. ic_type == 781) then
      ! 761 and 781 are made of 731 and 741 of the mesh
      etype = ic_type
      if (ic_type == 761) etype = 731
      if (ic_type == 781) etype = 741
      write(*,*) '###ERROR### : Element type not supported for thermal loads'
      write(*,'(a,i0)') '  ic_type = ', etype
      call fstr_abort( HECMW_EXIT_MODEL )
    endif
    
          ! ----- Add vector
    do j = 1, ndof*nn
      B(iwk(j)) = B(iwk(j)) + vect(j)
    enddo
    
  end subroutine calculate_thermal_load

end module m_fstr_ass_load
