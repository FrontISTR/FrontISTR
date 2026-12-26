!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> \brief This module assembles the tangent stiffness matrix and, in the
!> implicit dynamic case, also the effective dynamic system matrix
!> A = c1*K + c2*M (+ b3*C for connectors) together with the corresponding
!> RHS contribution stored in fstrSOLID%DFORCE.

module m_fstr_CreateMatrix_and_DampingForce
  use m_fstr
  implicit none

  private
  public :: fstr_CreateMatrix_and_DampingForce
  public :: fstr_calc_kinetic_energy
  public :: fstr_calc_mass_product
  public :: fstr_report_lumped_mass_fallback

  !> element types without a consistent mass formulation; calc_mass_elem returns their lumped mass
  integer(kind=kint), parameter :: kLumpedMassFallbackTypes(5) = (/ 301, 611, 641, 761, 781 /)

contains

  !---------------------------------------------------------------------*
  !> \brief Assemble the system matrix and, optionally, the dynamic damping force.
  !!
  !! Static / eigen / frequency (fstrDYNAMIC and coef absent):
  !!   Assemble only the tangent stiffness matrix K into hecMAT.
  !!
  !! Implicit dynamic (fstrDYNAMIC and coef present):
  !!   Assemble the effective dynamic system matrix
  !!     A = c1*K + c2*M  (+ b3*C  for connector elements)
  !!   into hecMAT, and accumulate the mass / Rayleigh damping / connector
  !!   damping contribution to the RHS into fstrSOLID%DFORCE.
  subroutine fstr_CreateMatrix_and_DampingForce( hecMESH, hecMAT, fstrSOLID, time, tincr, fstrDYNAMIC, coef )
  !---------------------------------------------------------------------*
    use m_static_LIB
    use mMechGauss
    use m_dynamic_mass
    use m_elemact
    use m_fstr_NodalKinematics, only: fstr_ensure_finite_rotation_state
    use m_fstr_FiniteRotationKinematics, only: fstr_uses_finite_rotation_kinematics, &
      ShellComposeNodalDisplacement

    type(hecmwST_local_mesh)              :: hecMESH      !< mesh information
    type(hecmwST_matrix)                  :: hecMAT       !< system matrix
    type(fstr_solid)                      :: fstrSOLID    !< solid state
    real(kind=kreal), intent(in)          :: time         !< current time
    real(kind=kreal), intent(in)          :: tincr        !< time increment
    type(fstr_dynamic), intent(in), optional :: fstrDYNAMIC !< dynamic info (omit for static)
    real(kind=kreal), intent(in), optional :: coef(6)     !< Newmark time-integration coefficients

    integer(kind=kint) :: ndof, itype, iS, iE, ic_type, nn, icel, iiS, i, j, in, jn
    integer(kind=kint) :: nodLOCAL(fstrSOLID%max_ncon)
    real(kind=kreal)   :: stiff_mat(fstrSOLID%max_ncon_stf*6, fstrSOLID%max_ncon_stf*6)
    real(kind=kreal)   :: mass_mat(fstrSOLID%max_ncon_stf*6, fstrSOLID%max_ncon_stf*6)
    real(kind=kreal)   :: damp_mat(fstrSOLID%max_ncon_stf*6, fstrSOLID%max_ncon_stf*6)
    real(kind=kreal)   :: mat(fstrSOLID%max_ncon_stf*6, fstrSOLID%max_ncon_stf*6), lumped(fstrSOLID%max_ncon_stf*6)
    real(kind=kreal)   :: tt(fstrSOLID%max_ncon), ecoord(3,fstrSOLID%max_ncon)
    real(kind=kreal)   :: u(6,fstrSOLID%max_ncon), u_inc(6,fstrSOLID%max_ncon)
    real(kind=kreal)   :: du(fstrSOLID%max_ncon_stf*6), u_prev(6,fstrSOLID%max_ncon)
    real(kind=kreal)   :: triad_tri(9,fstrSOLID%max_ncon)
    real(kind=kreal)   :: triad_cur(9,fstrSOLID%max_ncon)
    real(kind=kreal)   :: triad_ref(9,fstrSOLID%max_ncon)
    real(kind=kreal)   :: shell_drill(fstrSOLID%max_ncon)
    real(kind=kreal)   :: vecA(fstrSOLID%max_ncon_stf*6), vecB(fstrSOLID%max_ncon_stf*6)
    real(kind=kreal)   :: acc(fstrSOLID%max_ncon_stf*6), vec(fstrSOLID%max_ncon_stf*6), df(fstrSOLID%max_ncon_stf*6)
    real(kind=kreal)   :: a1, a2, a3, b1, b2, b3, wm, thick
    type(tMaterial), pointer :: material
    logical            :: is_dynamic, use_lumped_mass

    is_dynamic = present(fstrDYNAMIC) .and. present(coef)
    use_lumped_mass = .true.
    if( is_dynamic ) use_lumped_mass = (fstrDYNAMIC%idx_mas == kMassLumped)
    a1 = 0.0d0; a2 = 0.0d0; a3 = 0.0d0
    b1 = 0.0d0; b2 = 0.0d0; b3 = 0.0d0
    wm = 1.0d0

    call hecmw_mat_clear( hecMAT )
    if( is_dynamic ) then
      fstrSOLID%DFORCE = 0.0d0
      a1 = coef(1); a2 = coef(2); a3 = coef(3)
      b1 = coef(4); b2 = coef(5); b3 = coef(6)
      ! HHT: the equation of motion is divided by 1+alpha, which leaves only the inertia scaled
      if( fstrDYNAMIC%idx_eqa == 2 ) wm = 1.0d0/(1.0d0+fstrDYNAMIC%alpha)
    endif

    ndof = hecMAT%NDOF
    call fstr_ensure_finite_rotation_state( hecMESH, fstrSOLID, ndof )

    do itype = 1, hecMESH%n_elem_type
      iS = hecMESH%elem_type_index(itype-1) + 1
      iE = hecMESH%elem_type_index(itype  )
      ic_type = hecMESH%elem_type_item(itype)

      ! ----- Ignore link and patch elements
      if (hecmw_is_etype_link(ic_type)) cycle
      if (hecmw_is_etype_patch(ic_type)) cycle

      nn = hecmw_get_max_node(ic_type)

      !$omp parallel default(none), &
        !$omp&  private(icel,iiS,nn,j,nodLOCAL,i,in,jn,ecoord,du,u,u_inc,u_prev,tt, &
        !$omp&          triad_tri,triad_cur,triad_ref,shell_drill, &
        !$omp&          material,thick,stiff_mat,mass_mat,damp_mat, &
        !$omp&          lumped,mat,df,vec,acc,vecA,vecB), &
        !$omp&  shared(iS,iE,hecMESH,ndof,fstrSOLID,ic_type,hecMAT,time,tincr,fstrDYNAMIC, &
        !$omp&         is_dynamic,use_lumped_mass,a1,a2,a3,b1,b2,b3,wm)
      !$omp do
      do icel = iS, iE

        ! ----- nodal coordinate & displacement
        iiS = hecMESH%elem_node_index(icel-1)
        nn  = hecMESH%elem_node_index(icel) - iiS

        ! ----- rows beyond nn_internal are not equations, so an element with no internal node assembles nothing used here
        if( .not. hecmw_has_internal_node( hecMESH, nn, hecMESH%elem_node_item(iiS+1:iiS+nn) ) ) cycle

        tt(:) = 0.d0
        do j = 1, nn
          in = hecMESH%elem_node_item(iiS+j)
          nodLOCAL(j) = in
          do i = 1, 3
            ecoord(i,j) = hecMESH%node(3*(in-1)+i)
          enddo
          do i = 1, ndof
            u_inc(i,j) = fstrSOLID%dunode(ndof*(in-1)+i)
            u_prev(i,j) = fstrSOLID%unode(ndof*(in-1)+i)
            u(i,j) = u_prev(i,j)+u_inc(i,j)
          enddo
          if( fstrSOLID%TEMP_ngrp_tot > 0 .or. fstrSOLID%TEMP_irres > 0 ) then
            tt(j) = fstrSOLID%temperature( nodLOCAL(j) )
          endif
          if( ic_type == 741 .or. ic_type == 743 .or. ic_type == 731 ) then
            triad_tri(1:9,j) = 0.0D0
            triad_cur(1:9,j) = 0.0D0
            triad_ref(1:9,j) = 0.0D0
            shell_drill(j) = 0.0D0
            if( associated(fstrSOLID%shell_dtriad) )    triad_tri(1:9,j) = fstrSOLID%shell_dtriad(9*(in-1)+1:9*(in-1)+9)
            if( associated(fstrSOLID%shell_triad) )     triad_cur(1:9,j) = fstrSOLID%shell_triad(9*(in-1)+1:9*(in-1)+9)
            if( associated(fstrSOLID%shell_ref_triad) ) triad_ref(1:9,j) = fstrSOLID%shell_ref_triad(9*(in-1)+1:9*(in-1)+9)
            if( associated(fstrSOLID%shell_ddrill) )    shell_drill(j) = fstrSOLID%shell_ddrill(in)
          endif
        enddo

        if( ic_type == 761 .or. ic_type == 781 ) then
          do j = 1, nn/2
            in = nodLOCAL(j+nn/2)
            triad_tri(1:9,j) = 0.0D0
            triad_cur(1:9,j) = 0.0D0
            triad_ref(1:9,j) = 0.0D0
            shell_drill(j) = 0.0D0
            if( associated(fstrSOLID%shell_dtriad) )    triad_tri(1:9,j) = fstrSOLID%shell_dtriad(9*(in-1)+1:9*(in-1)+9)
            if( associated(fstrSOLID%shell_triad) )     triad_cur(1:9,j) = fstrSOLID%shell_triad(9*(in-1)+1:9*(in-1)+9)
            if( associated(fstrSOLID%shell_ref_triad) ) triad_ref(1:9,j) = fstrSOLID%shell_ref_triad(9*(in-1)+1:9*(in-1)+9)
            if( associated(fstrSOLID%shell_ddrill) )    shell_drill(j) = fstrSOLID%shell_ddrill(in)
          enddo
        endif

        if( ic_type == 741 .or. ic_type == 743 .or. ic_type == 731 ) then
          material => fstrSOLID%elements(icel)%gausses(1)%pMaterial
          if( fstr_uses_finite_rotation_kinematics(ic_type, nn, material) ) then
            call ShellComposeNodalDisplacement(ndof, nn, u_prev(1:6,1:nn), u_inc(1:6,1:nn), u(1:6,1:nn))
          endif
        endif

        ! ----- inactive element : assemble dummy stiffness and skip the rest
        if( fstrSOLID%elements(icel)%elemact_flag == kELACT_INACTIVE ) then
          stiff_mat = 0.0d0
          call STF_DUMMY( ndof, nn, ecoord(:,1:nn), &
            &  stiff_mat(1:nn*ndof, 1:nn*ndof), fstrSOLID%elements(icel) )
          call hecmw_mat_ass_elem(hecMAT, nn, nodLOCAL, stiff_mat)
          cycle
        endif

        ! ----- element K, M, C (section / material context resolved inside)
        stiff_mat = 0.0d0
        mass_mat  = 0.0d0
        damp_mat  = 0.0d0

        call calc_stiff_and_mass_elem( ic_type, nn, ndof, ecoord, u, u_prev, tt, &
          time, tincr, is_dynamic, fstrSOLID, hecMESH, icel, nodLOCAL, &
          triad_tri, triad_cur, triad_ref, shell_drill, &
          stiff_mat, mass_mat, damp_mat, lumped, use_lumped_mass )

        ! ----- assemble system matrix (and the dynamic damping force)
        if( is_dynamic ) then
          ! gathered with nn and nodLOCAL returned by calc_stiff_and_mass_elem, which compresses them for smoothed elements
          do j = 1, nn
            in = nodLOCAL(j)
            do i = 1, ndof
              du (ndof*(j-1)+i) = fstrSOLID%dunode(ndof*(in-1)+i)
              vec(ndof*(j-1)+i) = fstrDYNAMIC%VEL(ndof*(in-1)+i,1)
              acc(ndof*(j-1)+i) = fstrDYNAMIC%ACC(ndof*(in-1)+i,1)
            enddo
          enddo

          ! Newmark intermediate vectors
          do i = 1, nn*ndof
            vecA(i) = -a3*du(i) + a2*vec(i) + a1*acc(i)
            vecB(i) = -b3*du(i) + b2*vec(i) + b1*acc(i)
          enddo

          ! effective dynamic system matrix A = c1*K + c2*M (+ b3*C) and damping force df
          material => fstrSOLID%elements(icel)%gausses(1)%pMaterial
          call calc_damping_mat_and_force_elem( ic_type, nn, ndof, material, fstrDYNAMIC, &
            a3, b3, wm, vecA, vecB, stiff_mat, mass_mat, damp_mat, mat, df )

          call hecmw_mat_ass_elem(hecMAT, nn, nodLOCAL, mat)

          do j = 1, nn
            do i = 1, ndof
              !$omp atomic
              fstrSOLID%DFORCE(ndof*(nodLOCAL(j)-1)+i) = fstrSOLID%DFORCE(ndof*(nodLOCAL(j)-1)+i)+df(ndof*(j-1)+i)
            enddo
          enddo
        else
          ! static / eigen / frequency : assemble K only
          call hecmw_mat_ass_elem(hecMAT, nn, nodLOCAL, stiff_mat)
        endif

      enddo      ! icel
      !$omp end do
      !$omp end parallel
    enddo        ! itype

  end subroutine fstr_CreateMatrix_and_DampingForce

  !> Recompute each element mass matrix and evaluate 0.5*v^T*M*v.
  !! Only rows owned by this rank are accumulated before the global reduction.
  real(kind=kreal) function fstr_calc_kinetic_energy( &
      hecMESH, fstrSOLID, fstrDYNAMIC, velocity) result(kinetic_energy)
    use m_elemact

    type(hecmwST_local_mesh), intent(in) :: hecMESH
    type(fstr_solid), intent(in) :: fstrSOLID
    type(fstr_dynamic), intent(in) :: fstrDYNAMIC
    real(kind=kreal), intent(in) :: velocity(:)

    integer(kind=kint) :: ndof, itype, iS, iE, ic_type, icel, iiS, nn
    integer(kind=kint) :: i, j, row, in, nsize
    integer(kind=kint) :: nodLOCAL(fstrSOLID%max_ncon)
    real(kind=kreal) :: ecoord(3,fstrSOLID%max_ncon)
    real(kind=kreal) :: mass_mat(20*6,20*6), lumped(20*6), elem_velocity(20*6)
    logical :: use_lumped_mass

    ndof = hecMESH%n_dof
    use_lumped_mass = (fstrDYNAMIC%idx_mas == kMassLumped)
    kinetic_energy = 0.0d0

    do itype = 1, hecMESH%n_elem_type
      iS = hecMESH%elem_type_index(itype-1) + 1
      iE = hecMESH%elem_type_index(itype)
      ic_type = hecMESH%elem_type_item(itype)

      if( hecmw_is_etype_link(ic_type) ) cycle
      if( hecmw_is_etype_patch(ic_type) ) cycle
      if( hecmw_is_etype_smoothing(ic_type) ) cycle

      !$omp parallel default(none), &
        !$omp& private(icel,iiS,nn,i,j,row,in,nsize,nodLOCAL,ecoord,mass_mat,lumped,elem_velocity), &
        !$omp& shared(iS,iE,ic_type,ndof,hecMESH,fstrSOLID,velocity,use_lumped_mass) &
        !$omp& reduction(+:kinetic_energy)
      !$omp do
      do icel = iS, iE
        iiS = hecMESH%elem_node_index(icel-1)
        nn = hecMESH%elem_node_index(icel) - iiS
        if( .not.hecmw_has_internal_node(hecMESH, nn, hecMESH%elem_node_item(iiS+1:iiS+nn)) ) cycle
        if( fstrSOLID%elements(icel)%elemact_flag == kELACT_INACTIVE ) cycle

        ecoord = 0.0d0
        elem_velocity = 0.0d0
        do j = 1, nn
          in = hecMESH%elem_node_item(iiS+j)
          nodLOCAL(j) = in
          ecoord(1:3,j) = hecMESH%node(3*(in-1)+1:3*in)
          elem_velocity(ndof*(j-1)+1:ndof*j) = velocity(ndof*(in-1)+1:ndof*in)
        enddo

        mass_mat = 0.0d0
        lumped = 0.0d0
        call calc_mass_elem(ic_type, nn, ndof, ecoord, fstrSOLID, hecMESH, icel, &
          use_lumped_mass, mass_mat, lumped)

        nsize = nn*ndof
        do j = 1, nn
          if( nodLOCAL(j) > hecMESH%nn_internal ) cycle
          do i = 1, ndof
            row = ndof*(j-1)+i
            kinetic_energy = kinetic_energy + &
              elem_velocity(row)*dot_product(mass_mat(row,1:nsize), elem_velocity(1:nsize))
          enddo
        enddo
      enddo
      !$omp end do
      !$omp end parallel
    enddo

    call hecmw_allreduce_R1(hecMESH, kinetic_energy, HECMW_SUM)
    kinetic_energy = 0.5d0*kinetic_energy
  end function fstr_calc_kinetic_energy

  !> Recompute each element mass matrix and evaluate M*vec.
  !! Only rows owned by this rank are computed; the other rows are set to zero.
  subroutine fstr_calc_mass_product( hecMESH, fstrSOLID, fstrDYNAMIC, vec, mass_vec )
    use m_elemact

    type(hecmwST_local_mesh), intent(in) :: hecMESH
    type(fstr_solid), intent(in) :: fstrSOLID
    type(fstr_dynamic), intent(in) :: fstrDYNAMIC
    real(kind=kreal), intent(in) :: vec(:)
    real(kind=kreal), intent(out) :: mass_vec(:)

    integer(kind=kint) :: ndof, itype, iS, iE, ic_type, icel, iiS, nn
    integer(kind=kint) :: i, j, row, in, nsize
    integer(kind=kint) :: nodLOCAL(fstrSOLID%max_ncon)
    real(kind=kreal) :: ecoord(3,fstrSOLID%max_ncon)
    real(kind=kreal) :: mass_mat(20*6,20*6), lumped(20*6), elem_vec(20*6), prod
    logical :: use_lumped_mass

    ndof = hecMESH%n_dof
    use_lumped_mass = (fstrDYNAMIC%idx_mas == kMassLumped)
    mass_vec(:) = 0.0d0

    do itype = 1, hecMESH%n_elem_type
      iS = hecMESH%elem_type_index(itype-1) + 1
      iE = hecMESH%elem_type_index(itype)
      ic_type = hecMESH%elem_type_item(itype)

      if( hecmw_is_etype_link(ic_type) ) cycle
      if( hecmw_is_etype_patch(ic_type) ) cycle
      if( hecmw_is_etype_smoothing(ic_type) ) cycle

      !$omp parallel default(none), &
        !$omp& private(icel,iiS,nn,i,j,row,in,nsize,nodLOCAL,ecoord,mass_mat,lumped,elem_vec,prod), &
        !$omp& shared(iS,iE,ic_type,ndof,hecMESH,fstrSOLID,vec,mass_vec,use_lumped_mass)
      !$omp do
      do icel = iS, iE
        iiS = hecMESH%elem_node_index(icel-1)
        nn = hecMESH%elem_node_index(icel) - iiS
        if( .not.hecmw_has_internal_node(hecMESH, nn, hecMESH%elem_node_item(iiS+1:iiS+nn)) ) cycle
        if( fstrSOLID%elements(icel)%elemact_flag == kELACT_INACTIVE ) cycle

        ecoord = 0.0d0
        elem_vec = 0.0d0
        do j = 1, nn
          in = hecMESH%elem_node_item(iiS+j)
          nodLOCAL(j) = in
          ecoord(1:3,j) = hecMESH%node(3*(in-1)+1:3*in)
          elem_vec(ndof*(j-1)+1:ndof*j) = vec(ndof*(in-1)+1:ndof*in)
        enddo

        mass_mat = 0.0d0
        lumped = 0.0d0
        call calc_mass_elem(ic_type, nn, ndof, ecoord, fstrSOLID, hecMESH, icel, &
          use_lumped_mass, mass_mat, lumped)

        nsize = nn*ndof
        do j = 1, nn
          in = nodLOCAL(j)
          if( in > hecMESH%nn_internal ) cycle
          do i = 1, ndof
            row = ndof*(j-1)+i
            prod = dot_product(mass_mat(row,1:nsize), elem_vec(1:nsize))
            !$omp atomic
            mass_vec(ndof*(in-1)+i) = mass_vec(ndof*(in-1)+i) + prod
          enddo
        enddo
      enddo
      !$omp end do
      !$omp end parallel
    enddo
  end subroutine fstr_calc_mass_product

  !> Report the element types that use the lumped mass although the consistent mass is selected.
  !! The element types are gathered from all ranks.
  subroutine fstr_report_lumped_mass_fallback( hecMESH, fstrDYNAMIC )
    type(hecmwST_local_mesh), intent(in) :: hecMESH
    type(fstr_dynamic), intent(in) :: fstrDYNAMIC

    integer(kind=kint) :: itype, i
    integer(kind=kint) :: found(size(kLumpedMassFallbackTypes))

    if( fstrDYNAMIC%idx_mas /= kMassConsistent ) return

    found = 0
    do itype = 1, hecMESH%n_elem_type
      ! a distributed mesh may list element types that have no element in this subdomain
      if( hecMESH%elem_type_index(itype) == hecMESH%elem_type_index(itype-1) ) cycle
      do i = 1, size(kLumpedMassFallbackTypes)
        if( hecMESH%elem_type_item(itype) == kLumpedMassFallbackTypes(i) ) found(i) = 1
      enddo
    enddo
    call hecmw_allreduce_I(hecMESH, found, size(found), HECMW_MAX)

    if( hecMESH%my_rank /= 0 ) return
    do i = 1, size(kLumpedMassFallbackTypes)
      if( found(i) == 0 ) cycle
      write(IMSG,'(a,i0,a)') 'INFO: consistent mass is unavailable for element type ', &
        kLumpedMassFallbackTypes(i), '; lumped mass is used'
    enddo
  end subroutine fstr_report_lumped_mass_fallback

  !---------------------------------------------------------------------*
  !> Compute the element tangent stiffness (and, in the dynamic case, the
  !> element mass and connector damping matrices) for the given element type.
  !!
  !! Special case: 341 elements with the selective ES/NS smoothed FEM option
  !! (kel341SESNS) leave stiff_mat as zero here because their stiffness is
  !! assembled separately through the 881/891 element-type path. The mass
  !! matrix is still computed normally so that the dynamic system matrix
  !! contains the proper inertia contribution.
  subroutine calc_stiff_and_mass_elem( ic_type, nn, ndof, ecoord, u, u_prev, tt, &
      time, tincr, is_dynamic, fstrSOLID, hecMESH, icel, nodLOCAL, &
      triad_tri, triad_cur, triad_ref, shell_drill, &
      stiff_mat, mass_mat, damp_mat, lumped, use_lumped_mass )
  !---------------------------------------------------------------------*
    use m_static_LIB
    use mMechGauss

    integer(kind=kint), intent(in)    :: ic_type, ndof
    integer(kind=kint), intent(inout) :: nn  ! some legacy STF_* routines mutate this
    real(kind=kreal),   intent(in)    :: ecoord(:,:), u(:,:), u_prev(:,:), tt(:)
    real(kind=kreal),   intent(in)    :: time, tincr
    logical,            intent(in)    :: is_dynamic
    type(fstr_solid),               intent(inout) :: fstrSOLID
    type(hecmwST_local_mesh),       intent(in)    :: hecMESH
    integer(kind=kint),             intent(in)    :: icel
    integer(kind=kint),             intent(inout) :: nodLOCAL(:)
    real(kind=kreal),   intent(in)    :: triad_tri(:,:), triad_cur(:,:)
    real(kind=kreal),   intent(in)    :: triad_ref(:,:), shell_drill(:)
    real(kind=kreal),   intent(inout) :: stiff_mat(:,:), mass_mat(:,:), damp_mat(:,:)
    real(kind=kreal),   intent(inout) :: lumped(:)
    logical,            intent(in)    :: use_lumped_mass

    type(tMaterial), pointer :: material
    integer(kind=kint) :: isect, ihead, cdsys_ID
    real(kind=kreal) :: coords(3,3), thick

    ! ----- section / material context
    isect = hecMESH%section_ID(icel)
    ihead = hecMESH%section%sect_R_index(isect-1)
    cdsys_ID = hecMESH%section%sect_orien_ID(isect)
    coords = 0.0d0
    if( cdsys_ID > 0 ) call get_coordsys(cdsys_ID, hecMESH, fstrSOLID, coords, icel)

    material => fstrSOLID%elements(icel)%gausses(1)%pMaterial
    thick = hecMESH%section%sect_R_item(ihead+1)

    if( ic_type==241 .or. ic_type==242 .or. ic_type==231 .or. ic_type==232 .or. ic_type==2322) then
      if( material%nlgeom_flag /= INFINITESIMAL ) call CreateMat_abort( ic_type, 2 )
      if( ic_type==241 .and. fstrSOLID%sections(isect)%elemopt241 == kel241RI ) then ! reduced integration
        call STF_C2D4RI( ic_type, nn, ecoord(1:2,1:nn), fstrSOLID%elements(icel)%gausses(:), thick, &
          stiff_mat(1:nn*ndof,1:nn*ndof), fstrSOLID%elements(icel)%iset, u(1:2,1:nn), &
          fstrSOLID%elements(icel)%hg_shear )
      else
        call STF_C2( ic_type, nn, ecoord(1:2,1:nn), fstrSOLID%elements(icel)%gausses(:), thick, &
          stiff_mat(1:nn*ndof,1:nn*ndof), fstrSOLID%elements(icel)%iset, u(1:2,1:nn) )
      endif

    elseif( ic_type==301 ) then
      call STF_C1( nn, ecoord(:,1:nn), thick, fstrSOLID%elements(icel)%gausses(:), &
        stiff_mat(1:nn*ndof,1:nn*ndof), u(1:3,1:nn) )

    elseif( ic_type==361 ) then
      if( fstrSOLID%sections(isect)%elemopt361 == kel361FI ) then ! full integration element
        call STF_C3( ic_type, nn, ecoord(:,1:nn), fstrSOLID%elements(icel)%gausses(:), &
          stiff_mat(1:nn*ndof,1:nn*ndof), cdsys_ID, coords, time, tincr, u(1:3,1:nn), tt(1:nn) )
      else if( fstrSOLID%sections(isect)%elemopt361 == kel361BBAR ) then ! B-bar element
        call STF_C3D8Bbar( ic_type, nn, ecoord(:,1:nn), fstrSOLID%elements(icel)%gausses(:), &
          stiff_mat(1:nn*ndof,1:nn*ndof), cdsys_ID, coords, time, tincr, u(1:3,1:nn), tt(1:nn) )
      else if( fstrSOLID%sections(isect)%elemopt361 == kel361IC ) then ! incompatible element
        call STF_C3D8IC( ic_type, nn, ecoord(:,1:nn), fstrSOLID%elements(icel)%gausses(:), &
          stiff_mat(1:nn*ndof,1:nn*ndof), cdsys_ID, coords, time, tincr, u(1:3,1:nn), &
          fstrSOLID%elements(icel)%aux(1:3,1:3), tt(1:nn) )
      else if( fstrSOLID%sections(isect)%elemopt361 == kel361FBAR ) then ! F-bar element
        call STF_C3D8Fbar( ic_type, nn, ecoord(:,1:nn), fstrSOLID%elements(icel)%gausses(:), &
          stiff_mat(1:nn*ndof,1:nn*ndof), cdsys_ID, coords, time, tincr, u(1:3,1:nn), tt(1:nn) )
      else if( fstrSOLID%sections(isect)%elemopt361 == kel361UP ) then ! UP (u-p mixed) element
        call STF_C3_up( ic_type, nn, ecoord(:,1:nn), fstrSOLID%elements(icel)%gausses(:), &
          stiff_mat(1:nn*ndof,1:nn*ndof), cdsys_ID, coords, time, tincr, &
          1, u(1:3,1:nn), tt(1:nn) )
      else if( fstrSOLID%sections(isect)%elemopt361 == kel361RI ) then ! reduced integration element
        call STF_C3D8RI( ic_type, nn, ecoord(:,1:nn), fstrSOLID%elements(icel)%gausses(:), &
          stiff_mat(1:nn*ndof,1:nn*ndof), cdsys_ID, coords, time, tincr, u(1:3,1:nn), tt(1:nn), &
          fstrSOLID%elements(icel)%hg_shear )
      endif

    elseif( ic_type==341 .or. ic_type==351 .or. ic_type==342 .or. ic_type==352 .or. ic_type==362 ) then
      ! SESNS option: stiffness is assembled separately via ic_type==881/891;
      ! return stiff_mat = 0 here and still compute the element mass below.
      if( .not. (ic_type==341 .and. fstrSOLID%sections(isect)%elemopt341 == kel341SESNS) ) then
        call STF_C3( ic_type, nn, ecoord(:,1:nn), fstrSOLID%elements(icel)%gausses(:), &
          stiff_mat(1:nn*ndof,1:nn*ndof), cdsys_ID, coords, time, tincr, u(1:3,1:nn), tt(1:nn) )
      endif

    else if( ic_type == 511 ) then
      call STF_CONNECTOR( nn, ecoord(:,1:nn), fstrSOLID%elements(icel)%gausses(:), &
        stiff_mat(1:nn*ndof,1:nn*ndof), cdsys_ID, coords, u(1:3,1:nn))

      if( is_dynamic ) call DMP_CONNECTOR( nn, ecoord(:,1:nn), fstrSOLID%elements(icel)%gausses(:), &
        damp_mat(1:nn*ndof,1:nn*ndof), cdsys_ID, coords, u(1:3,1:nn))

    else if( ic_type == 611 ) then
      if( material%nlgeom_flag /= INFINITESIMAL ) call CreateMat_abort( ic_type, 2 )
      call STF_Beam(nn, ecoord, hecMESH%section%sect_R_item(ihead+1:), &
        material%variables(M_YOUNGS), material%variables(M_POISSON), stiff_mat(1:nn*ndof,1:nn*ndof), &
        fstrSOLID%sections(isect)%elemopt611, fstrSOLID%sections(isect)%kappa)

    else if( ic_type == 641 ) then
      if( material%nlgeom_flag /= INFINITESIMAL ) call CreateMat_abort( 611, 2 )
      call STF_Beam_641_from_611(ecoord(1:3,1:4), fstrSOLID%elements(icel)%gausses(:), &
        hecMESH%section%sect_R_item(ihead+1:), stiff_mat(1:nn*ndof,1:nn*ndof), &
        fstrSOLID%sections(isect)%elemopt611, fstrSOLID%sections(isect)%kappa)

    else if( ( ic_type == 741 ) .or. ( ic_type == 743 ) .or. ( ic_type == 731 ) ) then
      call STF_Shell_MITC(ic_type, nn, ndof, ecoord(1:3,1:nn), fstrSOLID%elements(icel)%gausses(:), &
        stiff_mat(1:nn*ndof,1:nn*ndof), thick, 0, nddisp=u(1:ndof,1:nn), &
        element=fstrSOLID%elements(icel), ndtriad=triad_tri(1:9,1:nn), &
        ndreftriad=triad_ref(1:9,1:nn), &
        ndcurtriad=triad_cur(1:9,1:nn), nddrill=shell_drill(1:nn), cdsys_ID=cdsys_ID, coords=coords)

    else if( ic_type == 761 ) then   ! for shell-solid mixed analysis
      if( material%nlgeom_flag == INFINITESIMAL ) then
        call STF_Shell_MITC(731, 3, 6, ecoord(1:3,1:3), fstrSOLID%elements(icel)%gausses(:), &
          stiff_mat(1:nn*ndof,1:nn*ndof), thick, 2, cdsys_ID=cdsys_ID, coords=coords)
      else
        call STF_Shell_MITC33(731, 3, 6, ecoord(1:3,1:3), u(1:3,1:6), u_prev(1:3,1:6), &
          fstrSOLID%elements(icel)%gausses(:), stiff_mat(1:nn*ndof,1:nn*ndof), thick, 2, &
          fstrSOLID%elements(icel), triad_tri(1:9,1:3), triad_ref(1:9,1:3), &
          triad_cur(1:9,1:3), shell_drill(1:3), cdsys_ID=cdsys_ID, coords=coords)
      endif

    else if( ic_type == 781 ) then   ! for shell-solid mixed analysis
      call STF_Shell_MITC33(741, 4, 6, ecoord(1:3,1:4), u(1:3,1:8), u_prev(1:3,1:8), &
        fstrSOLID%elements(icel)%gausses(:), stiff_mat(1:nn*ndof,1:nn*ndof), thick, 1, &
        fstrSOLID%elements(icel), triad_tri(1:9,1:4), triad_ref(1:9,1:4), &
        triad_cur(1:9,1:4), shell_drill(1:4), cdsys_ID=cdsys_ID, coords=coords)

    elseif( ic_type==3414 ) then
      if( material%mtype /= INCOMP_NEWTONIAN ) call CreateMat_abort( ic_type, 3, material%mtype )
      call STF_C3_vp( ic_type, nn, ecoord(:,1:nn), fstrSOLID%elements(icel)%gausses(:), &
        stiff_mat(1:nn*ndof,1:nn*ndof), tincr, u_prev(1:4,1:nn) )

    else if( ic_type == 881 .or. ic_type == 891 ) then  ! for selective es/ns smoothed fem
      call STF_C3D4_SESNS( ic_type, nn, nodLOCAL, ecoord(:,1:nn), fstrSOLID%elements(icel)%gausses(:), &
        stiff_mat, cdsys_ID, coords, time, tincr, u(1:3,1:nn), tt(1:nn) )

    else
      call CreateMat_abort( ic_type, 1 )
    endif

    if( is_dynamic ) call calc_mass_elem( ic_type, nn, ndof, ecoord, fstrSOLID, hecMESH, icel, &
      use_lumped_mass, mass_mat, lumped )

  end subroutine calc_stiff_and_mass_elem

  !---------------------------------------------------------------------*
  !> Compute the element mass matrix for the given element type.
  !!
  !! use_lumped_mass selects the lumped or the consistent mass. Element types
  !! in kLumpedMassFallbackTypes return their lumped mass in either case, and
  !! element types without inertia return mass_mat unchanged.
  !! Every element type accepted by calc_stiff_and_mass_elem must be listed
  !! here, otherwise the dynamic analysis aborts.
  subroutine calc_mass_elem( ic_type, nn, ndof, ecoord, fstrSOLID, hecMESH, icel, &
      use_lumped_mass, mass_mat, lumped )
  !---------------------------------------------------------------------*
    use m_static_LIB
    use mMechGauss
    use m_dynamic_mass

    integer(kind=kint), intent(in)    :: ic_type, nn, ndof, icel
    real(kind=kreal),   intent(in)    :: ecoord(:,:)
    type(fstr_solid),               intent(in)    :: fstrSOLID
    type(hecmwST_local_mesh),       intent(in)    :: hecMESH
    logical,            intent(in)    :: use_lumped_mass
    real(kind=kreal),   intent(inout) :: mass_mat(:,:), lumped(:)

    type(tMaterial), pointer :: material
    integer(kind=kint) :: i, isect, ihead, sec_opt
    real(kind=kreal) :: thick, rho, length, surf

    isect = hecMESH%section_ID(icel)
    ihead = hecMESH%section%sect_R_index(isect-1)
    sec_opt = hecMESH%section%sect_opt(isect)

    material => fstrSOLID%elements(icel)%gausses(1)%pMaterial
    thick = hecMESH%section%sect_R_item(ihead+1)

    if( ic_type==241 .or. ic_type==242 .or. ic_type==231 .or. ic_type==232 .or. ic_type==2322) then
      call mass_C2(ic_type, nn, ecoord(1:2,1:nn), fstrSOLID%elements(icel)%gausses, &
        sec_opt, thick, mass_mat, lumped, is_lumped=use_lumped_mass)

    elseif( ic_type==361 .or. ic_type==341 .or. ic_type==351 .or. ic_type==342 .or. ic_type==352 &
        .or. ic_type==362 ) then
      call mass_C3(ic_type, nn, ecoord(1:3,1:nn), fstrSOLID%elements(icel)%gausses, &
        mass_mat, lumped, is_lumped=use_lumped_mass)

    else if( ( ic_type == 741 ) .or. ( ic_type == 743 ) .or. ( ic_type == 731 ) ) then
      rho = material%variables(M_DENSITY)
      call mass_shell(ic_type, nn, ecoord(1:3,1:nn), rho, thick, fstrSOLID%elements(icel)%gausses, mass_mat, lumped)
      if( fstrSOLID%sections(isect)%nsm > 0.0d0 ) &
        call mass_Shell_nsm(ic_type, nn, ecoord(1:3,1:nn), fstrSOLID%sections(isect)%nsm, mass_mat, lumped)
      if( use_lumped_mass ) call set_diagonal_mass(nn*ndof, lumped, mass_mat)

    elseif( ic_type==301 ) then
      surf = hecMESH%section%sect_R_item(ihead+1)
      length = get_length(ecoord(1:3,1:nn))
      rho = material%variables(M_DENSITY)
      mass_mat = 0.0d0
      do i = 1, nn*ndof
        mass_mat(i,i) = 0.5d0*surf*length*rho
      enddo

    else if( ic_type == 611 ) then
      surf = hecMESH%section%sect_R_item(ihead+4)
      length = get_length(ecoord(1:3,1:nn))
      rho = material%variables(M_DENSITY)
      call mass_Beam(surf, length, rho, hecMESH%section%sect_R_item(ihead+5), &
        hecMESH%section%sect_R_item(ihead+6), fstrSOLID%sections(isect)%nsm, mass_mat)

    else if( ic_type == 641 ) then
      surf = hecMESH%section%sect_R_item(ihead+4)
      length = get_length(ecoord(1:3,1:nn))
      rho = material%variables(M_DENSITY)
      call mass_Beam_33(surf, length, rho, hecMESH%section%sect_R_item(ihead+5), &
        hecMESH%section%sect_R_item(ihead+6), fstrSOLID%sections(isect)%nsm, mass_mat)

    else if( ic_type == 761 ) then   ! for shell-solid mixed analysis
      surf = get_face3(ecoord(1:3,1:nn))
      rho = material%variables(M_DENSITY)
      call mass_S3(surf, thick, rho, fstrSOLID%sections(isect)%nsm, mass_mat)

    else if( ic_type == 781 ) then   ! for shell-solid mixed analysis
      surf = get_face4(ecoord(1:3,1:nn))
      rho = material%variables(M_DENSITY)
      call mass_S4(surf, thick, rho, fstrSOLID%sections(isect)%nsm, mass_mat)

    else if( ic_type == 511 .or. ic_type == 3414 .or. ic_type == 881 .or. ic_type == 891 ) then
      ! no element mass

    else
      call CreateMat_abort( ic_type, 4 )
    endif

  end subroutine calc_mass_elem

  subroutine set_diagonal_mass(nsize, lumped, mass)
    integer(kind=kint), intent(in) :: nsize
    real(kind=kreal), intent(in) :: lumped(:)
    real(kind=kreal), intent(inout) :: mass(:,:)
    integer(kind=kint) :: i

    mass = 0.0d0
    do i = 1, nsize
      mass(i,i) = lumped(i)
    enddo
  end subroutine set_diagonal_mass

  !---------------------------------------------------------------------*
  !> Combine the element K, M (and connector C) into the effective dynamic
  !> system matrix mat = c1*K + c2*M (+ b3*C) and compute the corresponding
  !> RHS contribution df.
  !!
  !! Per-material Rayleigh damping (is_elem_Rayleigh_damping) overrides the
  !! global fstrDYNAMIC%ray_{m,k} for the current element.
  !! wm scales the inertia term only, not the mass-proportional damping.
  subroutine calc_damping_mat_and_force_elem( ic_type, nn, ndof, material, fstrDYNAMIC, &
      a3, b3, wm, vecA, vecB, stiff_mat, mass_mat, damp_mat, mat, df )
  !---------------------------------------------------------------------*
    integer(kind=kint), intent(in) :: ic_type, nn, ndof
    type(tMaterial), pointer, intent(in)    :: material
    type(fstr_dynamic),       intent(in)    :: fstrDYNAMIC
    real(kind=kreal),         intent(in)    :: a3, b3, wm
    real(kind=kreal),         intent(in)    :: vecA(:), vecB(:)
    real(kind=kreal),         intent(in)    :: stiff_mat(:,:), mass_mat(:,:), damp_mat(:,:)
    real(kind=kreal),         intent(out)   :: mat(:,:), df(:)

    integer(kind=kint) :: i, j
    real(kind=kreal)   :: ray_m, ray_k, c1, c2
    real(kind=kreal)   :: vecC(nn*ndof), Kb(nn*ndof)

    if( material%is_elem_Rayleigh_damping ) then
      ray_m = material%variables(M_DAMPING_RM)
      ray_k = material%variables(M_DAMPING_RK)
    else
      ray_m = fstrDYNAMIC%ray_m
      ray_k = fstrDYNAMIC%ray_k
    endif

    ! ----- LHS: A = c1*K + c2*M (+ b3*C for connector)
    c1 = 1.d0 + ray_k*b3
    c2 = wm*a3 + ray_m*b3
    do i = 1, nn*ndof
      do j = 1, nn*ndof
        mat(j,i) = c1*stiff_mat(j,i) + c2*mass_mat(j,i)
      enddo
    enddo
    if( ic_type == 511 ) then
      do i = 1, nn*ndof
        do j = 1, nn*ndof
          mat(j,i) = mat(j,i) + b3*damp_mat(j,i)
        enddo
      enddo
    endif

    ! ----- RHS: df = M*(wm*vecA + ray_m*vecB) + ray_k*K*vecB (+ C*vecB for connector)
    do i = 1, nn*ndof
      vecC(i) = wm*vecA(i) + ray_m*vecB(i)
    enddo

    Kb = 0.0d0
    do i = 1, nn*ndof
      do j = 1, nn*ndof
        Kb(i) = Kb(i) + stiff_mat(i,j)*vecB(j)
      enddo
    enddo

    df = 0.0d0
    df(1:nn*ndof) = matmul(mass_mat(1:nn*ndof,1:nn*ndof), vecC(1:nn*ndof))
    do i = 1, nn*ndof
      df(i) = df(i) + ray_k*Kb(i)
    enddo
    if( ic_type == 511 ) then
      do i = 1, nn*ndof
        do j = 1, nn*ndof
          df(i) = df(i) + damp_mat(i,j)*vecB(j)
        enddo
      enddo
    endif

  end subroutine calc_damping_mat_and_force_elem

  subroutine CreateMat_abort( ic_type, flag, mtype )
    integer(kind=kint), intent(in)           :: ic_type
    integer(kind=kint), intent(in)           :: flag
    integer(kind=kint), intent(in), optional :: mtype

    !$omp critical
    if( flag == 1 ) then
      write(*,*) '###ERROR### : Element type not supported'
    else if( flag == 2 ) then
      write(*,*) '###ERROR### : Element type not supported for geometrically nonlinear analysis'
    else if( flag == 3 ) then
      write(*,*) '###ERROR### : This element is not supported for this material'
    else if( flag == 4 ) then
      write(*,*) '###ERROR### : Element type not supported for dynamic analysis'
    endif
    write(*,*) ' ic_type = ', ic_type
    if( present(mtype) ) write(*,*) ' mtype = ', mtype
    !$omp end critical
    call fstr_abort( HECMW_EXIT_MODEL )
  end subroutine CreateMat_abort

end module m_fstr_CreateMatrix_and_DampingForce
