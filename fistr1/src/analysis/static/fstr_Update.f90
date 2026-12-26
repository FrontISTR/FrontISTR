!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> \brief  This module provides function to calculate to do updates
module m_fstr_Update
  use m_fstr
  implicit none

  private :: Update_abort

contains

  !=====================================================================*
  !  UPDATE_C3
  !>  \brief Update displacement, stress, strain and internal forces
  !>  \author     K. Sato(Advancesoft), X. YUAN(AdvanceSoft)
  !>  \version    0.00
  !> \if AS
  !>    \par Subroutine Structure
  !>    -# Update displacement      \f$ u_{n+1}^{(k)} = u_{n+1}^{(k-1)} + \delta u^{(k)} \f$
  !>    -# Update stress and strain
  !>       \f$ \varepsilon_{n+1}^{(k)} = \varepsilon_{n+1}^{(k-1)} + \delta \varepsilon^{(k)} \f$,
  !>       \f$ \sigma_{n+1}^{(k)} = \sigma_{n+1}^{(k-1)} + \delta \sigma^{(k)} \f$
  !>    -# Update internal (equivalent nodal) force  \f$ Q_{n+1}^{(k-1)} ( u_{n+1}^{(k-1)} ) \f$
  !> \endif
  subroutine fstr_UpdateNewton ( hecMESH, hecMAT, fstrSOLID, fstrPARAM, time, tincr,iter, strainEnergy)
    !=====================================================================*
    use m_static_lib
    use m_elemact
    use m_fstr_NodalKinematics, only: fstr_ensure_finite_rotation_state

    type (hecmwST_matrix)       :: hecMAT    !< linear equation, its right side modified here
    type (hecmwST_local_mesh)   :: hecMESH   !< mesh information
    type (fstr_solid)           :: fstrSOLID !< we need boundary conditions of curr step
    type (fstr_param)           :: fstrPARAM !< parameters
    real(kind=kreal),intent(in) :: time      !< current time
    real(kind=kreal),intent(in) :: tincr     !< time increment
    integer, intent(in)         :: iter      !< NR iterations

    integer(kind=kint) :: nodLOCAL(fstrSOLID%max_ncon)
    real(kind=kreal)   :: ecoord(3, fstrSOLID%max_ncon)
    real(kind=kreal)   :: thick
    integer(kind=kint) :: ndof, itype, is, iE, ic_type, nn, icel, iiS, i, j, nbase

    real(kind=kreal)   :: total_disp(6, fstrSOLID%max_ncon), du(6, fstrSOLID%max_ncon), ddu(6, fstrSOLID%max_ncon)
    real(kind=kreal)   :: triad_tri(9, fstrSOLID%max_ncon)
    real(kind=kreal)   :: triad_cur(9, fstrSOLID%max_ncon)
    real(kind=kreal)   :: triad_ref(9, fstrSOLID%max_ncon)
    real(kind=kreal)   :: shell_drill(fstrSOLID%max_ncon)
    real(kind=kreal)   :: tt(fstrSOLID%max_ncon), tt0(fstrSOLID%max_ncon), ttn(fstrSOLID%max_ncon)
    real(kind=kreal)   :: qf(fstrSOLID%max_ncon*6), coords(3, 3)
    integer            :: isect, ihead, cdsys_ID
    integer            :: ndim, initt

    real(kind=kreal), optional :: strainEnergy
    real(kind=kreal) :: tmp, lambda(1), ddlambda(1)
    real(kind=kreal)   :: ddaux(3,3)
    real(kind=kreal), allocatable :: patch_energy(:)

    ndof = hecMAT%NDOF
    fstrSOLID%QFORCE=0.0d0
    call fstr_ensure_finite_rotation_state( hecMESH, fstrSOLID, ndof )
    if( fstrSOLID%is_smoothing_active ) allocate(patch_energy(hecMESH%n_elem+1:size(fstrSOLID%elements)))

    tt0 = 0.d0
    ttn = 0.d0
    tt = 0.d0

    ! if initial temperature exists
    initt = 0
    if( associated(g_InitialCnd) ) then
        do j=1,size(g_InitialCnd)
          if( g_InitialCnd(j)%cond_name=="temperature" ) then
            initt=j
            exit
          endif
        end do
    endif

    ! --------------------------------------------------------------------
    !      updated
    !   1. stress and strain  : ep^(k) = ep^(k-1)+dep^(k)
    !                           sgm^(k) = sgm^(k-1)+dsgm^(k)
    !   2. Internal Force     : Q^(k-1) ( u^(k-1) )
    ! --------------------------------------------------------------------
    ! ----------------------------------------------------------------------------------
    !      calculate the Strain and Stress and Internal Force ( Equivalent Nodal Force )
    ! ----------------------------------------------------------------------------------

    do itype = 1, hecMESH%n_elem_type
      is = hecMESH%elem_type_index(itype-1)+1
      iE = hecMESH%elem_type_index(itype  )
      ic_type= hecMESH%elem_type_item(itype)
      if (hecmw_is_etype_link(ic_type)) cycle
      if (hecmw_is_etype_patch(ic_type)) cycle

      !element loop
      !$omp parallel default(none), &
        !$omp&  private(icel,iiS,j,nn,nodLOCAL,i,nbase,ecoord,ddu,du,total_disp,triad_tri,triad_cur, &
        !$omp&  triad_ref, &
        !$omp&  shell_drill, &
        !$omp&  cdsys_ID,coords,thick,qf,isect,ihead,tmp,ndim,ddaux, &
        !$omp&  lambda,ddlambda), &
        !$omp&  shared(iS,iE,hecMESH,fstrSOLID,ndof,hecMAT,ic_type,fstrPARAM, &
        !$omp&         strainEnergy,patch_energy,iter,time,tincr,initt,g_InitialCnd), &
        !$omp&  firstprivate(tt0,ttn,tt)
      !$omp do
      do icel = is, iE

        ! ----- nodal coordinate, displacement and temperature
        iiS = hecMESH%elem_node_index(icel-1)
        nn = hecMESH%elem_node_index(icel)-iiS
        !if( nn>150 ) stop "elemental nodes > 150!"

        do j = 1, nn
          nodLOCAL(j) = hecMESH%elem_node_item (iiS+j)
          do i = 1, 3
            ecoord(i,j) = hecMESH%node(3*nodLOCAL(j)+i-3)
          enddo
          do i = 1, ndof
            ddu(i,j) = hecMAT%X(ndof*nodLOCAL(j)+i-ndof)
            du(i,j)  = fstrSOLID%dunode(ndof*nodLOCAL(j)+i-ndof)
            total_disp(i,j) = fstrSOLID%unode(ndof*nodLOCAL(j)+i-ndof)
          enddo

          if( fstrSOLID%TEMP_ngrp_tot > 0 .or. fstrSOLID%TEMP_irres > 0 ) then
            if( isElastoplastic(fstrSOLID%elements(icel)%gausses(1)%pMaterial%mtype) .or. &
                isCreep(fstrSOLID%elements(icel)%gausses(1)%pMaterial%mtype) .or. &
                fstrSOLID%elements(icel)%gausses(1)%pMaterial%is_curing .or. &
                fstrSOLID%elements(icel)%gausses(1)%pMaterial%nlgeom_flag == UPDATELAG ) then
              tt0(j)=fstrSOLID%last_temp( nodLOCAL(j) )
            else
              tt0(j) = 0.d0
              if( hecMESH%hecmw_flag_initcon == 1 ) tt0(j) = hecMESH%node_init_val_item(nodLOCAL(j))
              if( initt>0 ) tt0(j) = g_InitialCnd(initt)%realval(nodLOCAL(j))
            endif
            ttn(j) = fstrSOLID%last_temp( nodLOCAL(j) )
            tt(j)  = fstrSOLID%temperature( nodLOCAL(j) )
          endif
        enddo

        isect = hecMESH%section_ID(icel)
        ihead = hecMESH%section%sect_R_index(isect-1)
        thick = hecMESH%section%sect_R_item(ihead+1)
        cdsys_ID = hecMESH%section%sect_orien_ID(isect)
        if( cdsys_ID > 0 ) call get_coordsys(cdsys_ID, hecMESH, fstrSOLID, coords, icel)

        if (ic_type == 741 .or. ic_type == 743 .or. ic_type == 731) then
          do j = 1, nn
            nbase = 9*(nodLOCAL(j)-1)
            triad_tri(1:9,j) = 0.0D0
            triad_cur(1:9,j) = 0.0D0
            triad_ref(1:9,j) = 0.0D0
            shell_drill(j) = 0.0D0
            if( associated(fstrSOLID%shell_dtriad) )    triad_tri(1:9,j) = fstrSOLID%shell_dtriad(nbase+1:nbase+9)
            if( associated(fstrSOLID%shell_triad) )     triad_cur(1:9,j) = fstrSOLID%shell_triad(nbase+1:nbase+9)
            if( associated(fstrSOLID%shell_ref_triad) ) triad_ref(1:9,j) = fstrSOLID%shell_ref_triad(nbase+1:nbase+9)
            if( associated(fstrSOLID%shell_ddrill) )    shell_drill(j) = fstrSOLID%shell_ddrill(nodLOCAL(j))
          enddo
        endif

        if( ic_type == 761 .or. ic_type == 781 ) then
          do j = 1, nn/2
            nbase = 9*(nodLOCAL(j+nn/2)-1)
            triad_tri(1:9,j) = 0.0D0
            triad_cur(1:9,j) = 0.0D0
            triad_ref(1:9,j) = 0.0D0
            shell_drill(j) = 0.0D0
            if( associated(fstrSOLID%shell_dtriad) )    triad_tri(1:9,j) = fstrSOLID%shell_dtriad(nbase+1:nbase+9)
            if( associated(fstrSOLID%shell_triad) )     triad_cur(1:9,j) = fstrSOLID%shell_triad(nbase+1:nbase+9)
            if( associated(fstrSOLID%shell_ref_triad) ) triad_ref(1:9,j) = fstrSOLID%shell_ref_triad(nbase+1:nbase+9)
            if( associated(fstrSOLID%shell_ddrill) )    shell_drill(j) = fstrSOLID%shell_ddrill(nodLOCAL(j+nn/2))
          enddo
        endif

        ! ===== calculate the Internal Force
        if( ic_type == 241 .or. ic_type == 242 .or. ic_type == 231 .or. ic_type == 232 .or. ic_type == 2322 ) then
          if( ic_type == 241 .and. fstrSOLID%sections(isect)%elemopt241 == kel241RI ) then ! reduced integration
            call UPDATE_C2D4RI( ic_type,nn,ecoord(1:3,1:nn),fstrSOLID%elements(icel)%gausses(:), &
              thick,fstrSOLID%elements(icel)%iset,                             &
              total_disp(1:2,1:nn), ddu(1:2,1:nn), qf(1:nn*ndof),              &
              tt(1:nn), tt0(1:nn), ttn(1:nn), fstrSOLID%ref_temp, fstrSOLID%elements(icel)%hg_shear )
          else
            call UPDATE_C2( ic_type,nn,ecoord(1:3,1:nn),fstrSOLID%elements(icel)%gausses(:), &
              thick,fstrSOLID%elements(icel)%iset,                             &
              total_disp(1:2,1:nn), ddu(1:2,1:nn), qf(1:nn*ndof),              &
              tt(1:nn), tt0(1:nn), ttn(1:nn), fstrSOLID%ref_temp  )
          endif

        else if( ic_type == 301 ) then
          call UPDATE_C1( nn,ecoord(:,1:nn), thick, total_disp(1:3,1:nn), du(1:3,1:nn), &
            qf(1:nn*ndof), fstrSOLID%elements(icel)%gausses(:), fstrSOLID%ref_temp )

        else if( ic_type == 361 ) then
          if( fstrSOLID%sections(isect)%elemopt361 == kel361FI ) then ! full integration element
            call UPDATE_C3( ic_type, nn, ecoord(:,1:nn), total_disp(1:3,1:nn), du(1:3,1:nn), cdsys_ID, coords, &
              qf(1:nn*ndof), fstrSOLID%elements(icel)%gausses(:), time, tincr, &
              tt(1:nn), tt0(1:nn), ttn(1:nn), fstrSOLID%ref_temp  )
          else if( fstrSOLID%sections(isect)%elemopt361 == kel361BBAR ) then ! B-bar element
            call UPDATE_C3D8Bbar( ic_type, nn, ecoord(:,1:nn), total_disp(1:3,1:nn), du(1:3,1:nn), cdsys_ID, coords,    &
              qf(1:nn*ndof), fstrSOLID%elements(icel)%gausses(:), time, tincr, &
              tt(1:nn), tt0(1:nn), ttn(1:nn), fstrSOLID%ref_temp  )
          else if( fstrSOLID%sections(isect)%elemopt361 == kel361IC ) then ! incompatible element
            call UPDATE_C3D8IC( ic_type,nn,ecoord(:,1:nn), total_disp(1:3,1:nn), du(1:3,1:nn), ddu(1:3,1:nn), cdsys_ID, coords,&
              qf(1:nn*ndof), fstrSOLID%elements(icel)%gausses(:), iter, time, tincr, &
              fstrSOLID%elements(icel)%aux, ddaux(1:3,1:3), tt(1:nn), tt0(1:nn), ttn(1:nn), fstrSOLID%ref_temp, &
              fstrSOLID%first_update )
            fstrSOLID%elements(icel)%aux(1:3,1:3) = fstrSOLID%elements(icel)%aux(1:3,1:3) + ddaux(1:3,1:3)
          else if( fstrSOLID%sections(isect)%elemopt361 == kel361FBAR ) then ! F-bar element
            call UPDATE_C3D8Fbar( ic_type, nn, ecoord(:,1:nn), total_disp(1:3,1:nn), du(1:3,1:nn), cdsys_ID, coords,    &
              qf(1:nn*ndof), fstrSOLID%elements(icel)%gausses(:), time, tincr, &
              tt(1:nn), tt0(1:nn), ttn(1:nn), fstrSOLID%ref_temp  )
          else if( fstrSOLID%sections(isect)%elemopt361 == kel361UP ) then ! UP element
              lambda(1) = -0.5D0*fstrSOLID%elements(icel)%p(1)
              CALL Update_C3_up                                                                      &
                   ( ic_type, nn, ecoord(:,1:nn), total_disp(1:3,1:nn), du(1:3,1:nn), ddu(1:3,1:nn), &
                     cdsys_ID, coords, qf(1:nn*ndof), fstrSOLID%elements(icel)%gausses(:),           &
                     iter, time, tincr, 1, lambda, ddlambda, tt(1:nn), tt0(1:nn) )
              lambda(1) = lambda(1) + ddlambda(1)
              fstrSOLID%elements(icel)%p(1) = -2.0D0*lambda(1)
          else if( fstrSOLID%sections(isect)%elemopt361 == kel361RI ) then ! reduced integration element
            call UPDATE_C3D8RI( ic_type, nn, ecoord(:,1:nn), total_disp(1:3,1:nn), du(1:3,1:nn), cdsys_ID, coords, &
              qf(1:nn*ndof), fstrSOLID%elements(icel)%gausses(:), time, tincr, &
              tt(1:nn), tt0(1:nn), ttn(1:nn), fstrSOLID%ref_temp, fstrSOLID%elements(icel)%hg_shear )
          endif
        else if (ic_type == 341 .or. ic_type == 351 .or. ic_type == 342 .or. ic_type == 352 .or. ic_type == 362 ) then
          if( ic_type==341 .and. fstrSOLID%sections(isect)%elemopt341 == kel341SESNS ) cycle ! skip smoothed fem
          call UPDATE_C3( ic_type, nn, ecoord(:,1:nn), total_disp(1:3,1:nn), du(1:3,1:nn), cdsys_ID, coords, &
            qf(1:nn*ndof), fstrSOLID%elements(icel)%gausses(:), time, tincr, &
            tt(1:nn), tt0(1:nn), ttn(1:nn), fstrSOLID%ref_temp  )

        else if( ic_type == 511) then
          call UPDATE_CONNECTOR( nn,ecoord(:,1:nn), total_disp(1:3,1:nn), du(1:3,1:nn), cdsys_ID, coords, &
            qf(1:nn*ndof),fstrSOLID%elements(icel)%gausses(:) )
  
        else if( ic_type == 611) then
          if( fstrSOLID%elements(icel)%gausses(1)%pMaterial%nlgeom_flag /= INFINITESIMAL ) call Update_abort( ic_type, 2 )
          CALL UpdateST_Beam(nn, ecoord, total_disp(1:6,1:nn), du(1:6,1:nn), &
            hecMESH%section%sect_R_item(ihead+1:), fstrSOLID%elements(icel)%gausses(:), qf(1:nn*ndof), &
            fstrSOLID%sections(isect)%elemopt611, fstrSOLID%sections(isect)%kappa)

        else if( ic_type == 641 ) then
          if( fstrSOLID%elements(icel)%gausses(1)%pMaterial%nlgeom_flag /= INFINITESIMAL ) call Update_abort( 611, 2 )
          call UpdateST_Beam_641_from_611(ecoord(1:3,1:4), total_disp(1:ndof,1:4), du(1:ndof,1:4), &
            fstrSOLID%elements(icel)%gausses(:), hecMESH%section%sect_R_item(ihead+1:), &
            qf(1:nn*ndof), fstrSOLID%sections(isect)%elemopt611, fstrSOLID%sections(isect)%kappa)

        else if( ( ic_type == 741 ) .or. ( ic_type == 743 ) .or. ( ic_type == 731 ) ) then
          call UPDATE_Shell_MITC(ic_type, nn, ndof, ecoord(1:3,1:nn), total_disp(1:ndof,1:nn), &
            du(1:ndof,1:nn), fstrSOLID%elements(icel)%gausses(:), qf(1:nn*ndof), thick, 0, &
            element=fstrSOLID%elements(icel), ndtriad=triad_tri(1:9,1:nn), &
            ndreftriad=triad_ref(1:9,1:nn), &
            ndcurtriad=triad_cur(1:9,1:nn), nddrill=shell_drill(1:nn), &
            cdsys_ID=cdsys_ID, coords=coords)

        else if( ic_type == 761 ) then   !for shell-solid mixed analysis
          if( fstrPARAM%nlgeom ) then
            call UPDATE_Shell_MITC33(731, 3, 6, ecoord(1:3, 1:3), total_disp(1:ndof,1:nn), du(1:ndof,1:nn), &
              fstrSOLID%elements(icel)%gausses(:), qf(1:nn*ndof), thick, 2, &
              element=fstrSOLID%elements(icel), ndtriad=triad_tri(1:9,1:3), &
              ndreftriad=triad_ref(1:9,1:3), ndcurtriad=triad_cur(1:9,1:3), nddrill=shell_drill(1:3), &
              cdsys_ID=cdsys_ID, coords=coords)
          else
            call UPDATE_Shell_MITC33(731, 3, 6, ecoord(1:3, 1:3), total_disp(1:ndof,1:nn), du(1:ndof,1:nn), &
              fstrSOLID%elements(icel)%gausses(:), qf(1:nn*ndof), thick, 2, &
              cdsys_ID=cdsys_ID, coords=coords)
          endif

        else if( ic_type == 781 ) then   !for shell-solid mixed analysis
          call UPDATE_Shell_MITC33(741, 4, 6, ecoord(1:3, 1:4), total_disp(1:ndof,1:nn), du(1:ndof,1:nn), &
            fstrSOLID%elements(icel)%gausses(:), qf(1:nn*ndof), thick, 1, &
            element=fstrSOLID%elements(icel), ndtriad=triad_tri(1:9,1:4), &
            ndreftriad=triad_ref(1:9,1:4), ndcurtriad=triad_cur(1:9,1:4), nddrill=shell_drill(1:4), &
            cdsys_ID=cdsys_ID, coords=coords)

        else if ( ic_type == 3414 ) then
          if(fstrSOLID%elements(icel)%gausses(1)%pMaterial%mtype /= INCOMP_NEWTONIAN) &
            &  call Update_abort( ic_type, 3, fstrSOLID%elements(icel)%gausses(1)%pMaterial%mtype )
          call UPDATE_C3_vp                                                       &
            ( ic_type, nn, ecoord(:,1:nn), total_disp(1:4,1:nn), du(1:4,1:nn), &
            fstrSOLID%elements(icel)%gausses(:) )
          qf = 0.0d0

        else if ( ic_type == 881 .or. ic_type == 891 ) then  !for selective es/ns smoothed fem
          call UPDATE_C3_SESNS( ic_type, nn, nodLOCAL, ecoord(:,1:nn), total_disp(1:3,1:nn), du(1:3,1:nn), cdsys_ID, coords, &
            qf(1:nn*ndof), fstrSOLID%elements(icel)%gausses(:), time, tincr, tt(1:nn), tt0(1:nn), ttn(1:nn), &
            fstrSOLID%ref_temp, patch_energy(icel) )

        else
          !$omp critical
          write(*, *) '###ERROR### : Element type not supported'
          write(*, *) ' ic_type = ', ic_type
          !$omp end critical
          call fstr_abort( HECMW_EXIT_MODEL )

        endif

        ! elemact element
        if( fstrSOLID%elements(icel)%elemact_flag == kELACT_INACTIVE ) then
          call UPDATE_DUMMY( ndof, nn, ecoord(:,1:nn), total_disp(1:3,1:nn), &
            &  du(1:3,1:nn), qf(1:nn*ndof), fstrSOLID%elements(icel) )
          !qf(:) = fstrSOLID%elements(icel)%elemact_coeff*qf(:)
        end if

        ! ----- calculate the global internal force ( Q(u_{n+1}^{k-1}) )
        do j = 1, nn
          do i = 1, ndof
            !$omp atomic
            fstrSOLID%QFORCE(ndof*(nodLOCAL(j)-1)+i) = fstrSOLID%QFORCE(ndof*(nodLOCAL(j)-1)+i)+qf(ndof*(j-1)+i)
          enddo
        enddo

        ! ----- calculate strain energy
        if(present(strainEnergy))then
          ndim = getSpaceDimension( fstrSOLID%elements(icel)%etype )
          do j = 1, nn
            do i = 1, ndim
              tmp = 0.5d0*( fstrSOLID%elements(icel)%equiForces(ndim*(j-1)+i)+qf(ndim*(j-1)+i) )*ddu(i,j)
              !$omp atomic
              strainEnergy = strainEnergy+tmp
              fstrSOLID%elements(icel)%equiForces(ndim*(j-1)+i) = qf(ndim*(j-1)+i)
            enddo
          enddo
        endif

      enddo ! icel
      !$omp end do
      !$omp end parallel
    enddo   ! itype

    if( allocated(patch_energy) ) call fstr_MapStrainEnergy_C3D4_SESNS( hecMESH, fstrSOLID, patch_energy )

    !C
    !C Update for fstrSOLID%QFORCE
    !C
    call hecmw_update_R(hecMESH,fstrSOLID%QFORCE,hecMESH%n_node, ndof)
    fstrSOLID%first_update = .false.
  end subroutine fstr_UpdateNewton

  !> Calculate the internal force at the beginning of an increment, where the temperature and
  !> the active elements are new and the displacement increment is zero.
  !> The states of the elements are put back, so that the first stiffness is of the last converged state.
  subroutine fstr_UpdateInitialQFORCE( hecMESH, hecMAT, fstrSOLID, fstrPARAM, time, tincr )
    use mMechGauss
    type (hecmwST_local_mesh)   :: hecMESH   !< mesh information
    type (hecmwST_matrix)       :: hecMAT    !< linear equation, its solution is cleared here
    type (fstr_solid)           :: fstrSOLID !< QFORCE is updated here
    type (fstr_param)           :: fstrPARAM !< parameters
    real(kind=kreal),intent(in) :: time      !< current time
    real(kind=kreal),intent(in) :: tincr     !< time increment

    type(tElement), allocatable :: elements_bak(:)
    integer(kind=kint) :: i, j, ng
    logical            :: first_update

    allocate( elements_bak(size(fstrSOLID%elements)) )
    do i = 1, size(fstrSOLID%elements)
      if( .not. associated( fstrSOLID%elements(i)%gausses ) ) cycle
      ng = size( fstrSOLID%elements(i)%gausses )
      allocate( elements_bak(i)%gausses(ng) )
      do j = 1, ng
        elements_bak(i)%gausses(j)%pMaterial => fstrSOLID%elements(i)%gausses(j)%pMaterial
        call fstr_init_gauss( elements_bak(i)%gausses(j) )
        call fstr_copy_gauss( fstrSOLID%elements(i)%gausses(j), elements_bak(i)%gausses(j) )
      enddo
      call fstr_init_shell_layer_gausses( elements_bak(i), ng, &
        fstrSOLID%elements(i)%shell_nlayer, fstrSOLID%elements(i)%shell_nthick )
      call fstr_copy_shell_layer_gausses( fstrSOLID%elements(i), elements_bak(i) )
      if( associated( fstrSOLID%elements(i)%aux ) ) then
        allocate( elements_bak(i)%aux(3,size(fstrSOLID%elements(i)%aux,2)) )
        elements_bak(i)%aux(:,:) = fstrSOLID%elements(i)%aux(:,:)
      endif
      elements_bak(i)%p = fstrSOLID%elements(i)%p
    enddo

    hecMAT%X = 0.0d0
    ! the stress is put back below, so the next update is still the first one of the increment
    first_update = fstrSOLID%first_update
    call fstr_UpdateNewton( hecMESH, hecMAT, fstrSOLID, fstrPARAM, time, tincr, 0 )
    fstrSOLID%first_update = first_update

    do i = 1, size(fstrSOLID%elements)
      if( .not. associated( fstrSOLID%elements(i)%gausses ) ) cycle
      do j = 1, size( fstrSOLID%elements(i)%gausses )
        call fstr_copy_gauss( elements_bak(i)%gausses(j), fstrSOLID%elements(i)%gausses(j) )
        call fstr_finalize_gauss( elements_bak(i)%gausses(j) )
      enddo
      deallocate( elements_bak(i)%gausses )
      call fstr_copy_shell_layer_gausses( elements_bak(i), fstrSOLID%elements(i) )
      call fstr_finalize_shell_layer_gausses( elements_bak(i) )
      if( associated( elements_bak(i)%aux ) ) then
        fstrSOLID%elements(i)%aux(:,:) = elements_bak(i)%aux(:,:)
        deallocate( elements_bak(i)%aux )
      endif
      fstrSOLID%elements(i)%p = elements_bak(i)%p
    enddo
    deallocate( elements_bak )
  end subroutine fstr_UpdateInitialQFORCE

  subroutine fstr_MapStrainEnergy_C3D4_SESNS( hecMESH, fstrSOLID, patch_energy )
    use m_static_LIB_C3D4SESNS, only: Get_EnergyMapInfo_C3D4_SESNS, Map_StrainEnergy_C3D4_SESNS
    type(hecmwST_local_mesh), intent(in) :: hecMESH
    type(fstr_solid), intent(inout) :: fstrSOLID
    real(kind=kreal), intent(in) :: patch_energy(hecMESH%n_elem+1:)

    type(hecmwST_varray_int), allocatable :: node_patches(:)
    real(kind=kreal), allocatable :: patch_volume(:)
    integer(kind=kint), allocatable :: patch_keys(:,:)
    real(kind=kreal) :: ecoord(3,fstrSOLID%max_ncon), volume, source_volume(10), source_energy(10)
    integer(kind=kint) :: nodes(fstrSOLID%max_ncon), keys(2,10)
    integer(kind=kint) :: itype, ic_type, icel, isect, jS, nn, nid, ipatch, source, matches, i, j

    call HECMW_varray_int_initialize_all(node_patches, hecMESH%n_node, 2)
    allocate(patch_volume(hecMESH%elem_type_index(hecMESH%n_elem_type)))
    allocate(patch_keys(2,size(patch_volume)))

    do itype=1,hecMESH%n_elem_type
      ic_type = hecMESH%elem_type_item(itype)
      if( ic_type /= 881 .and. ic_type /= 891 ) cycle
      do icel=hecMESH%elem_type_index(itype-1)+1,hecMESH%elem_type_index(itype)
        jS = hecMESH%elem_node_index(icel-1)
        nn = hecMESH%elem_node_index(icel)-jS
        nodes(1:nn) = hecMESH%elem_node_item(jS+1:jS+nn)
        do i=1,nn
          ecoord(:,i) = hecMESH%node(3*nodes(i)-2:3*nodes(i))
        enddo
        call Get_EnergyMapInfo_C3D4_SESNS(ic_type, nn, nodes(1:nn), ecoord(:,1:nn), &
          patch_keys(:,icel:icel), patch_volume(icel))
        nid = patch_keys(1,icel)
        call HECMW_varray_int_add(node_patches(nid), icel)
      enddo
    enddo

    do itype=1,hecMESH%n_elem_type
      if( hecMESH%elem_type_item(itype) /= 341 ) cycle
      do icel=hecMESH%elem_type_index(itype-1)+1,hecMESH%elem_type_index(itype)
        isect = hecMESH%section_ID(icel)
        if( fstrSOLID%sections(isect)%elemopt341 /= kel341SESNS ) cycle
        jS = hecMESH%elem_node_index(icel-1)
        nn = hecMESH%elem_node_index(icel)-jS
        nodes(1:nn) = hecMESH%elem_node_item(jS+1:jS+nn)
        do i=1,nn
          ecoord(:,i) = hecMESH%node(3*nodes(i)-2:3*nodes(i))
        enddo
        call Get_EnergyMapInfo_C3D4_SESNS(341, nn, nodes(1:nn), ecoord(:,1:nn), keys, volume)
        do i=1,size(keys,2)
          nid = keys(1,i)
          matches = 0
          source = 0
          do j=1,HECMW_varray_int_get_nitem(node_patches(nid))
            ipatch = HECMW_varray_int_get_item(node_patches(nid), j)
            if( hecMESH%section_ID(ipatch) /= isect ) cycle
            if( any(patch_keys(:,ipatch) /= keys(:,i)) ) cycle
            matches = matches+1
            source = ipatch
          enddo
          if( matches /= 1 ) then
            write(*,*) '###ERROR### : Missing or duplicate smoothing region, element, section, key = ', &
              icel, isect, keys(:,i)
            call hecmw_abort(hecmw_comm_get_comm())
          endif
          source_volume(i) = patch_volume(source)
          source_energy(i) = patch_energy(source)
        enddo
        fstrSOLID%elements(icel)%gausses(1)%strain_energy = &
          Map_StrainEnergy_C3D4_SESNS(volume,source_volume,source_energy)
      enddo
    enddo

    call HECMW_varray_int_finalize_all(node_patches)
    deallocate(patch_volume,patch_keys)

  end subroutine fstr_MapStrainEnergy_C3D4_SESNS

  !> Update elastoplastic status
  subroutine fstr_UpdateState( hecMESH, fstrSOLID, tincr)
    use m_fstr
    use m_static_lib
    use m_MatMatrix, only: MatlStateUpdate
    type(hecmwST_local_mesh) :: hecMESH     !< hecmw mesh
    type(fstr_solid) :: fstrSOLID   !< fstr_solid
    real(kind=kreal) :: tincr
    integer(kind=kint) :: itype, is, iE, ic_type, icel, i
    integer(kind=kint) :: ishell, iiS, nn, nid, nbase
    real(kind=kreal) :: ecoord(3, fstrSOLID%max_ncon), umid(3, fstrSOLID%max_ncon)

    if( associated( fstrSOLID%temperature ) ) then
      do i = 1, hecMESH%n_node
        fstrSOLID%last_temp(i) = fstrSOLID%temperature(i)
      end do
    endif

    do itype = 1, hecMESH%n_elem_type
      is = hecMESH%elem_type_index(itype-1) + 1
      iE = hecMESH%elem_type_index(itype  )
      ic_type= hecMESH%elem_type_item(itype)
      if( ic_type == 301 ) ic_type = 111
      if( hecmw_is_etype_link(ic_type) ) cycle
      if( hecmw_is_etype_patch(ic_type) ) cycle

      do icel = is, iE
        do i = 1, size( fstrSOLID%elements(icel)%gausses )
          call MatlStateUpdate( fstrSOLID%elements(icel)%gausses(i), tincr )
          fstrSOLID%elements(icel)%gausses(i)%strain_bak = fstrSOLID%elements(icel)%gausses(i)%strain
          fstrSOLID%elements(icel)%gausses(i)%stress_bak = fstrSOLID%elements(icel)%gausses(i)%stress
          fstrSOLID%elements(icel)%gausses(i)%strain_energy_bak = fstrSOLID%elements(icel)%gausses(i)%strain_energy
        enddo

        if( associated( fstrSOLID%elements(icel)%shell_layer_gausses ) ) then
          do ishell = 1, size( fstrSOLID%elements(icel)%shell_layer_gausses )
            call MatlStateUpdate( fstrSOLID%elements(icel)%shell_layer_gausses(ishell), tincr )
            fstrSOLID%elements(icel)%shell_layer_gausses(ishell)%strain_bak = &
              fstrSOLID%elements(icel)%shell_layer_gausses(ishell)%strain
            fstrSOLID%elements(icel)%shell_layer_gausses(ishell)%stress_bak = &
              fstrSOLID%elements(icel)%shell_layer_gausses(ishell)%stress
            fstrSOLID%elements(icel)%shell_layer_gausses(ishell)%strain_energy_bak = &
              fstrSOLID%elements(icel)%shell_layer_gausses(ishell)%strain_energy
          enddo
        endif

        ! clear the added increment, as this is called also at the start of a step
        if( associated( fstrSOLID%elements(icel)%aux ) ) then
          if( fstrSOLID%elements(icel)%gausses(1)%pMaterial%nlgeom_flag == UPDATELAG .and. &
              size( fstrSOLID%elements(icel)%aux, 2 ) == 6 ) then
            iiS = hecMESH%elem_node_index(icel-1)
            nn = hecMESH%elem_node_index(icel)-iiS
            do i = 1, nn
              nid = hecMESH%elem_node_item(iiS+i)
              nbase = hecMESH%n_dof*(nid-1)
              ecoord(1:3,i) = hecMESH%node(3*nid-2:3*nid)
              umid(1:3,i) = fstrSOLID%unode(nbase+1:nbase+3) - 0.5d0*fstrSOLID%dunode(nbase+1:nbase+3)
            enddo
            fstrSOLID%elements(icel)%aux(1:3,4:6) = &
              SumAux_C3D8IC( ic_type, nn, ecoord(:,1:nn), umid(:,1:nn), fstrSOLID%elements(icel)%aux )
            fstrSOLID%elements(icel)%aux(1:3,1:3) = 0.0d0
          endif
        endif
      enddo
    enddo

    do i = 1, hecMESH%n_node
      fstrSOLID%QFORCE_bak(i) = fstrSOLID%QFORCE(i)
    end do

  end subroutine fstr_UpdateState

  subroutine Update_abort( ic_type, flag, mtype )
    integer(kind=kint), intent(in) :: ic_type
    integer(kind=kint), intent(in) :: flag
    integer(kind=kint), intent(in), optional :: mtype

    !$omp critical
    if( flag == 1 ) then
      write(*,*) '###ERROR### : Element type not supported'
    else if( flag == 2 ) then
      write(*,*) '###ERROR### : Element type not supported for geometrically nonlinear analysis'
    else if( flag == 3 ) then
      write(*,*) '###ERROR### : This element is not supported for this material'
    endif
    write(*,*) ' ic_type = ', ic_type
    if( present(mtype) ) write(*,*) ' mtype = ', mtype
    !$omp end critical
    call fstr_abort( HECMW_EXIT_MODEL )
  end subroutine

end module m_fstr_Update
