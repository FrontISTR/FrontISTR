!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> This module provide a function to prepare output of static analysis
module m_make_result
  use m_fstr, only: kint, HECMW_NAME_LEN, output_info, hecmwST_result_data, &
    HECMW_RESULT_DTYPE_NODE, HECMW_RESULT_DTYPE_ELEM
  private

  public:: fstr_write_result
  public:: fstr_write_result_add
  public:: fstr_make_result
  public:: fstr_merge_result
  public:: fstr_reorder_node_shell
  public:: fstr_reorder_rot_shell
  public:: fstr_reorder_rot_beam
  public:: fstr_reorder_node_beam
  public:: setup_contact_output_variables
  public:: fstr_get_output_group

  integer(kind=kint), parameter :: NODE = HECMW_RESULT_DTYPE_NODE
  integer(kind=kint), parameter :: ELEM = HECMW_RESULT_DTYPE_ELEM

  !> Destination of the output items listed in add_items
  type t_item_dest
    type(output_info)             :: info           !< items to be output
    integer(kind=kint)            :: ndof           !< number of DOF per node
    character(len=HECMW_NAME_LEN) :: label_suffix   !< appended to the labels of all the items
    logical                       :: to_vis         !< to the visualization data, or to the result file
    ! --- used for the visualization data
    logical                       :: store          !< store the values in vis, or only count the items
    type(hecmwST_result_data)     :: vis
    integer(kind=kint)            :: ncomp(NODE:ELEM)       !< number of the items so far
    integer(kind=kint)            :: nitem(NODE:ELEM)       !< number of the values for a node or an element so far
    integer(kind=kint)            :: nitem_all(NODE:ELEM)   !< nitem after all the items
  end type t_item_dest

contains

  !> Local IDs of the nodes and the elements of the group given by GROUP of !OUTPUT_RES or
  !> !OUTPUT_VIS, in ascending order. A node group gives its nodes and the elements whose nodes
  !> are all in it; an element group gives its elements and their nodes.
  subroutine fstr_get_output_group( hecMESH, outinfo, node_grp, elem_grp )
    use m_fstr
    use m_out

    implicit none
    type (hecmwST_local_mesh), intent(in)        :: hecMESH
    type (output_info), intent(in)               :: outinfo
    integer(kind=kint), allocatable, intent(out) :: node_grp(:), elem_grp(:)
    logical, allocatable :: in_node(:), in_elem(:)
    integer(kind=kint) :: i, j, ig

    allocate( in_node(hecMESH%n_node), in_elem(hecMESH%n_elem) )
    in_node(:) = .false.
    in_elem(:) = .false.
    ig = outinfo%grp_id
    if( outinfo%grp_elem ) then
      do i = hecMESH%elem_group%grp_index(ig-1)+1, hecMESH%elem_group%grp_index(ig)
        in_elem( hecMESH%elem_group%grp_item(i) ) = .true.
      enddo
      do i = 1, hecMESH%n_elem
        if( .not. in_elem(i) ) cycle
        do j = hecMESH%elem_node_index(i-1)+1, hecMESH%elem_node_index(i)
          in_node( hecMESH%elem_node_item(j) ) = .true.
        enddo
      enddo
    else
      do i = hecMESH%node_group%grp_index(ig-1)+1, hecMESH%node_group%grp_index(ig)
        in_node( hecMESH%node_group%grp_item(i) ) = .true.
      enddo
      do i = 1, hecMESH%n_elem
        in_elem(i) = all( in_node( hecMESH%elem_node_item(hecMESH%elem_node_index(i-1)+1:hecMESH%elem_node_index(i)) ) )
      enddo
    endif
    node_grp = pack( [(i, i=1,hecMESH%n_node)], in_node )
    elem_grp = pack( [(i, i=1,hecMESH%n_elem)], in_elem )
    deallocate( in_node, in_elem )
  end subroutine fstr_get_output_group

  !C***
  !>  OUTPUT result file for static and dynamic analysis
  !C***
  subroutine fstr_write_result( hecMESH, fstrSOLID, istep, time, flag, fstrDYNAMIC)
    use m_fstr
    use hecmw_util

    implicit none
    type (hecmwST_local_mesh) :: hecMESH
    type (fstr_solid)         :: fstrSOLID
    integer(kind=kint)        :: istep, flag
    type (fstr_dynamic), intent(in), optional  :: fstrDYNAMIC
    real(kind=kreal)          :: time        !< current time
    integer(kind=kint) :: id
    real(kind=kreal)   :: work(1)
    character(len=HECMW_HEADER_LEN) :: header
    character(len=HECMW_MSG_LEN)    :: comment
    character(len=HECMW_NAME_LEN)   :: label, nameID, addfname
    integer(kind=kint), allocatable :: node_grp(:), elem_grp(:)

    ! --- INITIALIZE
    header = '*fstrresult'
    if( present(fstrDYNAMIC) ) then
      comment = 'dynamic_result'
    else
      comment = 'static_result'
    endif
    if( fstrSOLID%output_ctrl(3)%outinfo%grp_id > 0 ) then
      call fstr_get_output_group( hecMESH, fstrSOLID%output_ctrl(3)%outinfo, node_grp, elem_grp )
      call hecmw_result_init( hecMESH, istep, header, comment, node_grp, elem_grp )
    else
      call hecmw_result_init( hecMESH, istep, header, comment )
    endif

    ! --- TIME
    id = HECMW_RESULT_DTYPE_GLOBAL
    label = 'TOTALTIME'
    work(1) = time
    call hecmw_result_add( id, 1, label, work )

    if( present(fstrDYNAMIC) ) then
      call fstr_write_result_add( hecMESH, fstrSOLID, istep, "", fstrDYNAMIC )
    else
      call fstr_write_result_add( hecMESH, fstrSOLID, istep, "" )
    endif

    ! --- WRITE
    nameID = 'fstrRES'
    if( flag==0 ) then
      call hecmw_result_write_by_name( nameID )
    else
      addfname = '_dif'
      call hecmw_result_write_by_addfname( nameID, addfname )
    endif

    ! --- FINALIZE
    call hecmw_result_finalize
  end subroutine fstr_write_result

  !C***
  !>  ADD result items of static and dynamic analysis to the result file being written.
  !>  label_suffix is appended to every label, so that plural sets of the same items
  !>  can be held in one result file.
  !C***
  subroutine fstr_write_result_add( hecMESH, fstrSOLID, istep, label_suffix, fstrDYNAMIC)
    use m_fstr

    implicit none
    type (hecmwST_local_mesh) :: hecMESH
    type (fstr_solid)         :: fstrSOLID
    integer(kind=kint)        :: istep
    character(len=*)          :: label_suffix
    type (fstr_dynamic), intent(in), optional  :: fstrDYNAMIC
    type (t_item_dest) :: dest

    dest%info = fstrSOLID%output_ctrl(3)%outinfo
    dest%ndof = hecMESH%n_dof
    dest%label_suffix = label_suffix
    dest%to_vis = .false.
    call add_items( dest, hecMESH, fstrSOLID, istep, fstrDYNAMIC )
  end subroutine fstr_write_result_add

  !> The output items of static and dynamic analysis, in the order of the output.
  !> To add an item, add it here and to initOutInfo of m_out. dest%to_vis tells the items and the order
  !> that differ between the result file and the visualization data.
  subroutine add_items( dest, hecMESH, fstrSOLID, istep, fstrDYNAMIC )
    use m_fstr
    use mCuring, only: cure_element_average

    implicit none
    type (t_item_dest), intent(inout) :: dest
    type (hecmwST_local_mesh) :: hecMESH
    type (fstr_solid)         :: fstrSOLID
    integer(kind=kint), intent(in)            :: istep
    type (fstr_dynamic), intent(in), optional :: fstrDYNAMIC
    integer(kind=kint) :: i, idx
    real(kind=kreal), pointer :: disp(:), val(:), work(:)
    character(len=12) :: cnum
    logical :: is_dynamic

    is_dynamic = present(fstrDYNAMIC)
    idx = 1
    if( is_dynamic ) then
      if( fstrDYNAMIC%idx_eqa/=11 .and. istep>0 ) idx = 2
    endif

    if( is_dynamic ) then
      disp => fstrDYNAMIC%DISP(:,idx)
    else
      disp => fstrSOLID%unode
    endif
    call add_displacement( dest, hecMESH, fstrSOLID, disp )
    if( .not. dest%to_vis ) call add_rotation( dest, hecMESH, fstrSOLID, disp )
    if( is_dynamic ) then
      val => fstrDYNAMIC%VEL(:,idx)
      call add_item( dest, NODE, 15, 'VELOCITY', val )
      val => fstrDYNAMIC%ACC(:,idx)
      call add_item( dest, NODE, 16, 'ACCELERATION', val )
    endif
    if( dest%to_vis ) then
      call add_item( dest, NODE, 17, 'TEMPERATURE', fstrSOLID%temperature )
      call add_rotation( dest, hecMESH, fstrSOLID, disp )
    endif
    call add_item( dest, NODE, 2, 'REACTION_FORCE', fstrSOLID%REACTION )

    if( fstrSOLID%is_33shell == 1 .or. dest%ndof == 6 ) then
      call add_physic_items( dest, hecMESH, fstrSOLID, fstrSOLID%SHELL, "" )
    else
      call add_physic_items( dest, hecMESH, fstrSOLID, fstrSOLID%SOLID, "" )
    endif
    ! laminated shell
    if( associated(fstrSOLID%SHELL) .and. dest%info%on(27) .and. &
        (.not. dest%to_vis .or. fstrSOLID%is_33shell == 1) ) then
      do i = 1, fstrSOLID%max_lyr
        write(cnum,'(i0)') i
        call add_physic_items( dest, hecMESH, fstrSOLID, fstrSOLID%SHELL%LAYER(i)%PLUS,  "_L"//trim(cnum)//"+" )
        call add_physic_items( dest, hecMESH, fstrSOLID, fstrSOLID%SHELL%LAYER(i)%MINUS, "_L"//trim(cnum)//"-" )
      enddo
    endif

    call add_item( dest, NODE, 12, 'THERMAL_NodalSTRAIN', fstrSOLID%TNSTRAIN )

    if( dest%to_vis ) then
      allocate( work(max(hecMESH%n_node, hecMESH%n_elem)) )
    else
      allocate( work(6*max(hecMESH%n_node, hecMESH%n_elem)) )
      call add_gauss_items( dest, hecMESH, fstrSOLID, work )
      call add_item( dest, ELEM, 13, 'THERMAL_ElementalSTRAIN', fstrSOLID%TESTRAIN )
      if( associated(fstrSOLID%TESTRAIN) ) then
        ! no values are set, as the thermal strain is not held at the integration points
        do i = 1, fstrSOLID%maxn_gauss
          write(cnum,'(i0)') i
          call add_item( dest, ELEM, 14, 'THERMAL_GaussSTRAIN'//trim(cnum), work )
        enddo
      endif
      call add_item( dest, ELEM, 29, 'YIELD_RATIO', fstrSOLID%YIELD_RATIO )
    endif
    call add_item( dest, NODE, 30, 'CONTACT_NFORCE', fstrSOLID%CONT_NFORCE )
    call add_item( dest, NODE, 31, 'CONTACT_FRICTION', fstrSOLID%CONT_FRIC )
    call add_item( dest, NODE, 32, 'CONTACT_RELVEL', fstrSOLID%CONT_RELVEL )
    call add_item( dest, NODE, 33, 'CONTACT_STATE', fstrSOLID%CONT_STATE )
    call add_item( dest, NODE, 36, 'CONTACT_NTRACTION', fstrSOLID%CONT_NTRAC )
    call add_item( dest, NODE, 37, 'CONTACT_FTRACTION', fstrSOLID%CONT_FTRAC )

    if( dest%to_vis ) call add_ids( dest, hecMESH, work )
    if( dest%info%on(44) ) then
      do i = 1, hecMESH%n_elem
        work(i) = 0.d0
        if( fstrSOLID%elements(i)%elemact_flag /= kELACT_INACTIVE ) work(i) = 1.d0
      enddo
      call add_item( dest, ELEM, 44, 'ELEMACT', work )
    endif
    if( dest%info%on(45) ) then
      call fstr_nodal_cure_degree( hecMESH, fstrSOLID, work )
      call add_item( dest, NODE, 45, 'NodalCUREDEGREE', work )
    endif
    if( dest%info%on(46) ) then
      do i = 1, hecMESH%n_elem
        work(i) = cure_element_average( fstrSOLID%elements(i) )
      enddo
      call add_item( dest, ELEM, 46, 'ElementalCUREDEGREE', work )
    endif
    deallocate( work )
  end subroutine add_items

  !> The items held in fstr_solid_physic_val: those of the solid, the shell or a surface of a layer of the shell
  subroutine add_physic_items( dest, hecMESH, fstrSOLID, RES, clyr )
    use m_fstr

    implicit none
    type (t_item_dest), intent(inout)        :: dest
    type (hecmwST_local_mesh)                :: hecMESH
    type (fstr_solid)                        :: fstrSOLID
    type (fstr_solid_physic_val), intent(in) :: RES
    character(len=*), intent(in)             :: clyr   !< name of the surface of the layer, appended to the labels

    call add_item( dest, NODE, 3, 'NodalSTRAIN'//clyr, RES%STRAIN )
    call add_item( dest, NODE, 4, 'NodalSTRESS'//clyr, RES%STRESS )
    call add_item( dest, NODE, 5, 'NodalMISES'//clyr, RES%MISES )
    call add_item( dest, NODE, 19, 'NodalPrincipalSTRESS'//clyr, RES%PSTRESS )
    if( dest%to_vis ) then
      call add_vectors( dest, NODE, 23, 'NodalPrincipalSTRESSVector', clyr, RES%PSTRESS_VECT )
      call add_item( dest, NODE, 21, 'NodalPrincipalSTRAIN'//clyr, RES%PSTRAIN )
    else
      call add_item( dest, NODE, 21, 'NodalPrincipalSTRAIN'//clyr, RES%PSTRAIN )
      call add_vectors( dest, NODE, 23, 'NodalPrincipalSTRESSVector', clyr, RES%PSTRESS_VECT )
    endif
    call add_vectors( dest, NODE, 25, 'NodalPrincipalSTRAINVector', clyr, RES%PSTRAIN_VECT )

    call add_item( dest, ELEM, 6, 'ElementalSTRAIN'//clyr, RES%ESTRAIN )
    call add_item( dest, ELEM, 7, 'ElementalSTRESS'//clyr, RES%ESTRESS )
    if( .not. dest%to_vis ) call add_item( dest, ELEM, 35, 'ElementalNQM'//clyr, RES%ENQM )
    call add_item( dest, ELEM, 8, 'ElementalMISES'//clyr, RES%EMISES )
    call add_item( dest, ELEM, 20, 'ElementalPrincipalSTRESS'//clyr, RES%EPSTRESS )
    call add_item( dest, ELEM, 22, 'ElementalPrincipalSTRAIN'//clyr, RES%EPSTRAIN )
    call add_vectors( dest, ELEM, 24, 'ElementalPrincipalSTRESSVector', clyr, RES%EPSTRESS_VECT )
    call add_vectors( dest, ELEM, 26, 'ElementalPrincipalSTRAINVector', clyr, RES%EPSTRAIN_VECT )
    call add_item( dest, ELEM, 43, 'ElementalPLSTRAIN'//clyr, RES%EPLSTRAIN )
    if( dest%to_vis ) call add_orientation( dest, hecMESH, fstrSOLID, clyr )
  end subroutine add_physic_items

  !> The axes of the local coordinate system of the elements, one item for each axis
  subroutine add_orientation( dest, hecMESH, fstrSOLID, clyr )
    use m_fstr

    implicit none
    type (t_item_dest), intent(inout) :: dest
    type (hecmwST_local_mesh)         :: hecMESH
    type (fstr_solid)                 :: fstrSOLID
    character(len=*), intent(in)      :: clyr
    integer(kind=kint) :: i, j, isect, cdsys_ID, serr
    real(kind=kreal)   :: coords(3,3), coordsys(3,3)
    real(kind=kreal), pointer :: axes(:,:)

    if( .not. dest%info%on(42) ) return
    allocate( axes(3*hecMESH%n_elem,3) )
    ! hecMESH%section_ID holds the MPC or contact pair index for the pseudo
    ! elements of HEC-MW, not a section ID
    do i = 1, hecMESH%n_elem
      isect = hecMESH%section_ID(i)
      if( isect >= 1 .and. isect <= hecMESH%section%n_sect ) then
        cdsys_ID = hecMESH%section%sect_orien_ID(isect)
      else
        cdsys_ID = -1
      endif
      if( cdsys_ID == -1 ) then
        coordsys(:,:) = 0.0d0
      else
        call get_coordsys( cdsys_ID, hecMESH, fstrSOLID, coords, i )
        call set_localcoordsys( coords, g_LocalCoordSys(cdsys_ID), coordsys, serr )
      endif
      do j = 1, 3
        axes(3*i-2:3*i,j) = coordsys(j,:)
      enddo
    enddo
    call add_vectors( dest, ELEM, 42, 'ORIENTATION', clyr, axes )
    deallocate( axes )
  end subroutine add_orientation

  !> IDs of the nodes, and of the materials, the elements and the sections of the elements
  subroutine add_ids( dest, hecMESH, work )
    use m_fstr

    implicit none
    type (t_item_dest), intent(inout)     :: dest
    type (hecmwST_local_mesh), intent(in) :: hecMESH
    real(kind=kreal), pointer, intent(in) :: work(:)   !< values of an item
    integer(kind=kint) :: i, isect

    work(1:hecMESH%n_node) = hecMESH%global_node_ID(1:hecMESH%n_node)
    call add_item( dest, NODE, 38, 'NODE_ID', work )
    ! hecMESH%section_ID holds the MPC or contact pair index for the pseudo
    ! elements of HEC-MW, not a section ID
    do i = 1, hecMESH%n_elem
      isect = hecMESH%section_ID(i)
      work(i) = 0.d0
      if( isect >= 1 .and. isect <= hecMESH%section%n_sect ) work(i) = hecMESH%section%sect_mat_ID_item(isect)
    enddo
    call add_item( dest, ELEM, 34, 'MATERIAL_ID', work )
    work(1:hecMESH%n_elem) = hecMESH%global_elem_ID(1:hecMESH%n_elem)
    call add_item( dest, ELEM, 39, 'ELEM_ID', work )
    work(1:hecMESH%n_elem) = hecMESH%section_ID(1:hecMESH%n_elem)
    call add_item( dest, ELEM, 40, 'SECTION_ID', work )
  end subroutine add_ids

  !> Displacement, or velocity and pressure of the elements with 4 DOF per node
  subroutine add_displacement( dest, hecMESH, fstrSOLID, disp )
    use m_fstr

    implicit none
    type (t_item_dest), intent(inout)     :: dest
    type (hecmwST_local_mesh)             :: hecMESH
    type (fstr_solid)                     :: fstrSOLID
    real(kind=kreal), pointer, intent(in) :: disp(:)
    real(kind=kreal), allocatable, target :: unode(:)
    real(kind=kreal), pointer             :: val(:)

    if( .not. dest%info%on(1) ) return
    if( dest%ndof == 4 ) then
      call add_dofs( dest, 1, 'VELOCITY', disp, 1, 3 )
      call add_dofs( dest, 1, 'PRESSURE', disp, 4, 4 )
    else if( dest%ndof == 6 ) then
      call add_dofs( dest, 1, 'DISPLACEMENT', disp, 1, 3 )
    else
      allocate( unode(size(disp)) )
      unode(:) = disp(:)
      if( fstrSOLID%is_33beam == 1 ) call fstr_reorder_node_beam(hecMESH, unode)
      if( fstrSOLID%is_33shell == 1 ) call fstr_reorder_node_shell(hecMESH, unode)
      val => unode
      call add_item( dest, NODE, 1, 'DISPLACEMENT', val )
      deallocate( unode )
    endif
  end subroutine add_displacement

  !> Rotation of the nodes with 6 DOF, or of the rotation nodes of 761/781 shells and 641 beams
  subroutine add_rotation( dest, hecMESH, fstrSOLID, disp )
    use m_fstr

    implicit none
    type (t_item_dest), intent(inout)     :: dest
    type (hecmwST_local_mesh)             :: hecMESH
    type (fstr_solid)                     :: fstrSOLID
    real(kind=kreal), pointer, intent(in) :: disp(:)
    real(kind=kreal), allocatable, target :: unode(:)
    real(kind=kreal), pointer             :: val(:)

    if( .not. dest%info%on(18) ) return
    if( dest%ndof == 6 ) then
      call add_dofs( dest, 18, 'ROTATION', disp, 4, 6 )
    else if( fstrSOLID%is_33shell == 1 .or. fstrSOLID%is_33beam == 1 ) then
      allocate( unode(size(disp)) )
      unode = 0.0d0
      if( fstrSOLID%is_33shell == 1 ) call fstr_reorder_rot_shell(fstrSOLID, hecMESH, unode)
      if( fstrSOLID%is_33beam == 1 ) call fstr_reorder_rot_beam(fstrSOLID, hecMESH, unode)
      val => unode
      call add_item( dest, NODE, 18, 'ROTATION', val )
      deallocate( unode )
    endif
  end subroutine add_rotation

  !> The item of the DOFs is to ie of each node
  subroutine add_dofs( dest, no, label, disp, is, ie )
    use m_fstr

    implicit none
    type (t_item_dest), intent(inout) :: dest
    integer(kind=kint), intent(in)    :: no
    character(len=*), intent(in)      :: label
    real(kind=kreal), intent(in)      :: disp(:)
    integer(kind=kint), intent(in)    :: is, ie
    integer(kind=kint) :: i, nn
    real(kind=kreal), pointer :: val(:)

    nn = ie-is+1
    allocate( val(size(disp)/dest%ndof*nn) )
    do i = 1, size(disp)/dest%ndof
      val(nn*(i-1)+1:nn*i) = disp(dest%ndof*(i-1)+is:dest%ndof*(i-1)+ie)
    enddo
    call add_item( dest, NODE, no, label, val, nn )
    deallocate( val )
  end subroutine add_dofs

  !> The three principal axes, one item for each
  subroutine add_vectors( dest, dtype, no, label, clyr, vect )
    use m_fstr

    implicit none
    type (t_item_dest), intent(inout)     :: dest
    integer(kind=kint), intent(in)        :: dtype, no
    character(len=*), intent(in)          :: label, clyr
    real(kind=kreal), pointer, intent(in) :: vect(:,:)
    integer(kind=kint) :: k
    real(kind=kreal), pointer :: val(:)
    character(len=12) :: cnum

    if( .not. associated(vect) ) return
    do k = 1, 3
      write(cnum,'(i0)') k
      val => vect(:,k)
      call add_item( dest, dtype, no, label//trim(cnum)//clyr, val )
    enddo
  end subroutine add_vectors

  !> Add the item to the destination if it is ON and its values are given
  subroutine add_item( dest, dtype, no, label, val, ndim )
    use m_fstr

    implicit none
    type (t_item_dest), intent(inout)        :: dest
    integer(kind=kint), intent(in)           :: dtype    !< NODE or ELEM
    integer(kind=kint), intent(in)           :: no       !< number of the item in output_info
    character(len=*), intent(in)             :: label
    real(kind=kreal), pointer, intent(in)    :: val(:)
    integer(kind=kint), intent(in), optional :: ndim     !< dimension that gives the number of components; ndof if absent
    integer(kind=kint) :: i, j, nn, ic, is, stride
    real(kind=kreal), pointer :: dst(:)
    character(len=HECMW_NAME_LEN) :: name

    if( .not. dest%info%on(no) .or. .not. associated(val) ) return
    if( present(ndim) ) then
      nn = n_comp_valtype( dest%info%vtype(no), ndim )
    else
      nn = n_comp_valtype( dest%info%vtype(no), dest%ndof )
    endif
    name = label//trim(dest%label_suffix)

    if( .not. dest%to_vis ) then
      call hecmw_result_add( dtype, nn, name, val )
      return
    endif

    ic = dest%ncomp(dtype) + 1
    is = dest%nitem(dtype)
    dest%ncomp(dtype) = ic
    dest%nitem(dtype) = is + nn
    if( .not. dest%store ) return
    if( dtype == NODE ) then
      dest%vis%nn_dof(ic) = nn
      dest%vis%node_label(ic) = name
      dst => dest%vis%node_val_item
    else
      dest%vis%ne_dof(ic) = nn
      dest%vis%elem_label(ic) = name
      dst => dest%vis%elem_val_item
    endif
    stride = dest%nitem_all(dtype)
    do i = 1, size(dst)/stride
      do j = 1, nn
        dst(stride*(i-1)+is+j) = val(nn*(i-1)+j)
      enddo
    enddo
  end subroutine add_item

  !> The strain, the stress and the plastic strain at the integration points, one item for each point
  subroutine add_gauss_items( dest, hecMESH, fstrSOLID, work )
    use m_fstr

    implicit none
    type (t_item_dest), intent(inout)     :: dest
    type (hecmwST_local_mesh)             :: hecMESH
    type (fstr_solid)                     :: fstrSOLID
    real(kind=kreal), pointer, intent(in) :: work(:)   !< values of an item
    integer(kind=kint) :: i, j, k, nitem, ngauss
    character(len=12)  :: cnum

    ngauss = fstrSOLID%maxn_gauss
    if( dest%info%on(11) .or. (dest%ndof/=6 .and. any(dest%info%on(9:10))) ) then
      do i = 1, hecMESH%n_elem
        if( associated(fstrSOLID%elements(i)%shell_layer_gausses) ) then
          ngauss = max(ngauss, size(fstrSOLID%elements(i)%shell_layer_gausses))
        endif
      enddo
      call hecmw_allreduce_I1(hecMESH, ngauss, HECMW_MAX)
    endif
    if( dest%ndof==6 ) call add_shell_gauss_items( dest, hecMESH, fstrSOLID )

    ! --- STRAIN @gauss
    if( dest%info%on(9) .and. dest%ndof/=6 ) then
      nitem = n_comp_valtype( dest%info%vtype(9), dest%ndof )
      work(:) = 0.d0
      do k = 1, ngauss
        ! Preserve legacy solid slots; clear shell padding per element below.
        if( k>fstrSOLID%maxn_gauss ) work(:) = 0.d0
        do i = 1, hecMESH%n_elem
          if( associated(fstrSOLID%elements(i)%shell_layer_gausses) ) then
            work(nitem*(i-1)+1:nitem*i) = 0.d0
            if( k <= size(fstrSOLID%elements(i)%shell_layer_gausses) ) then
              work(nitem*(i-1)+1:nitem*i) = fstrSOLID%elements(i)%shell_layer_gausses(k)%strain_out(1:nitem)
            endif
          else if( associated(fstrSOLID%elements(i)%gausses) ) then
            if( k <= size(fstrSOLID%elements(i)%gausses) ) then
              do j = 1, nitem
                work(nitem*(i-1)+j) = fstrSOLID%elements(i)%gausses(k)%strain_out(j)
              enddo
            else if( fstr_element_is_reduced( fstrSOLID%elements(i) ) ) then
              work(nitem*(i-1)+1:nitem*i) = 0.d0
            endif
          end if
        enddo
        write(cnum,'(i0)') k
        call add_item( dest, ELEM, 9, 'GaussSTRAIN'//trim(cnum), work )
      enddo
    endif

    ! --- STRESS @gauss
    if( dest%info%on(10) .and. dest%ndof/=6 ) then
      nitem = n_comp_valtype( dest%info%vtype(10), dest%ndof )
      work(:) = 0.d0
      do k = 1, ngauss
        if( k>fstrSOLID%maxn_gauss ) work(:) = 0.d0
        do i = 1, hecMESH%n_elem
          if( associated(fstrSOLID%elements(i)%shell_layer_gausses) ) then
            work(nitem*(i-1)+1:nitem*i) = 0.d0
            if( k <= size(fstrSOLID%elements(i)%shell_layer_gausses) ) then
              work(nitem*(i-1)+1:nitem*i) = fstrSOLID%elements(i)%shell_layer_gausses(k)%stress_out(1:nitem)
            endif
          else if( associated(fstrSOLID%elements(i)%gausses) ) then
            if( k <= size(fstrSOLID%elements(i)%gausses) ) then
              do j = 1, nitem
                work(nitem*(i-1)+j) = fstrSOLID%elements(i)%gausses(k)%stress_out(j)
              enddo
            else if( fstr_element_is_reduced( fstrSOLID%elements(i) ) ) then
              work(nitem*(i-1)+1:nitem*i) = 0.d0
            endif
          end if
        enddo
        write(cnum,'(i0)') k
        call add_item( dest, ELEM, 10, 'GaussSTRESS'//trim(cnum), work )
      enddo
    endif

    ! --- PLASTIC STRAIN @gauss
    if( dest%info%on(11) ) then
      work(:) = 0.d0
      do k = 1, ngauss
        if( k>fstrSOLID%maxn_gauss ) work(:) = 0.d0
        do i = 1, hecMESH%n_elem
          ! Shell histories are ordered by surface point, layer, then thickness point.
          if( associated(fstrSOLID%elements(i)%shell_layer_gausses) ) then
            work(i) = 0.d0
            if( k <= size(fstrSOLID%elements(i)%shell_layer_gausses) ) then
              work(i) = fstrSOLID%elements(i)%shell_layer_gausses(k)%plstrain
            endif
          else if( associated(fstrSOLID%elements(i)%gausses) ) then
            if( k <= size(fstrSOLID%elements(i)%gausses) ) then
              work(i) = fstrSOLID%elements(i)%gausses(k)%plstrain
            else if( fstr_element_is_reduced( fstrSOLID%elements(i) ) ) then
              work(i) = 0.d0
            endif
          endif
        enddo
        write(cnum,'(i0)') k
        call add_item( dest, ELEM, 11, 'PLASTIC_GaussSTRAIN'//trim(cnum), work )
      enddo
    endif
  end subroutine add_gauss_items

  !> The strain and the stress at the thickness points of the shells with 6 DOF per node,
  !> one point at a time, sharing evaluation of strain and stress.
  subroutine add_shell_gauss_items( dest, hecMESH, fstrSOLID )
    use m_fstr
    use mMechGauss, only: fstr_shell_output_point_count
    use m_fstr_NodalStress, only: fstr_get_shell_gauss_output
    implicit none
    type(t_item_dest), intent(inout)     :: dest
    type(hecmwST_local_mesh), intent(in) :: hecMESH
    type(fstr_solid), intent(inout)      :: fstrSOLID
    integer(kind=kint) :: i, k, ngauss, nfield
    real(kind=kreal) :: strain(6), stress(6)
    real(kind=kreal), allocatable, target :: values(:,:)
    real(kind=kreal), pointer :: val(:)
    character(len=12) :: cnum

    nfield = count(dest%info%on(9:10))
    if( nfield==0 ) return
    ngauss = 0
    do i=1,hecMESH%n_elem
      ngauss = max(ngauss, fstr_shell_output_point_count(fstrSOLID%elements(i)))
    enddo
    call hecmw_allreduce_I1(hecMESH, ngauss, HECMW_MAX)
    allocate(values(6*hecMESH%n_elem,nfield))
    do k=1,ngauss
      do i=1,hecMESH%n_elem
        call fstr_get_shell_gauss_output(hecMESH, fstrSOLID, i, k, strain, stress)
        if( dest%info%on(9) ) values(6*i-5:6*i,1) = strain
        if( dest%info%on(10) ) values(6*i-5:6*i,nfield) = stress
      enddo
      write(cnum,'(i0)') k
      val => values(:,1)
      call add_item( dest, ELEM, 9, 'GaussSTRAIN'//trim(cnum), val )
      val => values(:,nfield)
      call add_item( dest, ELEM, 10, 'GaussSTRESS'//trim(cnum), val )
    enddo
    deallocate(values)
  end subroutine add_shell_gauss_items

  !> Degree of cure at nodes, averaged over the element averages of the curing elements sharing the node
  subroutine fstr_nodal_cure_degree( hecMESH, fstrSOLID, nodal )
    use m_fstr
    use hecmw_util
    use mCuring, only: cure_element_average
    type (hecmwST_local_mesh) :: hecMESH
    type (fstr_solid)         :: fstrSOLID
    real(kind=kreal), intent(out) :: nodal(:)
    integer(kind=kint) :: i, j, inode
    integer(kind=kint), allocatable :: nnumber(:)
    real(kind=kreal) :: alpha

    allocate( nnumber(hecMESH%n_node) )
    nnumber(:) = 0
    nodal(1:hecMESH%n_node) = 0.d0
    do i = 1, hecMESH%n_elem
      if( .not. associated(fstrSOLID%elements(i)%gausses) ) cycle
      if( .not. fstrSOLID%elements(i)%gausses(1)%pMaterial%is_curing ) cycle
      alpha = cure_element_average( fstrSOLID%elements(i) )
      do j = hecMESH%elem_node_index(i-1)+1, hecMESH%elem_node_index(i)
        inode = hecMESH%elem_node_item(j)
        nodal(inode) = nodal(inode) + alpha
        nnumber(inode) = nnumber(inode) + 1
      enddo
    enddo
    do i = 1, hecMESH%n_node
      if( nnumber(i) > 0 ) nodal(i) = nodal(i)/nnumber(i)
    enddo
    call hecmw_update_R( hecMESH, nodal, hecMESH%n_node, 1 )
    deallocate( nnumber )
  end subroutine fstr_nodal_cure_degree

  !C***
  !>  MAKE RESULT for static and dynamic analysis (WITHOUT ELEMENTAL RESULTS) --------------------------------------------------------------
  !C***
  subroutine fstr_make_result( hecMESH, fstrSOLID, fstrRESULT, istep, time, fstrDYNAMIC, label_suffix )
    use m_fstr

    implicit none
    character(len=*), intent(in), optional  :: label_suffix
    type (hecmwST_local_mesh) :: hecMESH
    type (fstr_solid)         :: fstrSOLID
    type(hecmwST_result_data) :: fstrRESULT
    integer(kind=kint)        :: istep
    real(kind=kreal) :: time
    type(fstr_dynamic), intent(in), optional  :: fstrDYNAMIC
    type (t_item_dest) :: dest

    dest%info = fstrSOLID%output_ctrl(4)%outinfo
    dest%ndof = hecMESH%n_dof
    dest%label_suffix = ''
    if( present(label_suffix) ) dest%label_suffix = label_suffix
    dest%to_vis = .true.

    ! --- COUNT THE ITEMS AND THEIR COMPONENTS
    dest%store = .false.
    dest%ncomp(:) = 0
    dest%nitem(:) = 0
    call add_items( dest, hecMESH, fstrSOLID, istep, fstrDYNAMIC )

    call hecmw_nullify_result_data( fstrRESULT )
    fstrRESULT%ng_component = 1
    fstrRESULT%nn_component = dest%ncomp(NODE)
    fstrRESULT%ne_component = dest%ncomp(ELEM)
    allocate( fstrRESULT%ng_dof(1) )
    allocate( fstrRESULT%global_label(1) )
    allocate( fstrRESULT%global_val_item(1) )
    allocate( fstrRESULT%nn_dof(dest%ncomp(NODE)) )
    allocate( fstrRESULT%node_label(dest%ncomp(NODE)) )
    allocate( fstrRESULT%node_val_item(dest%nitem(NODE)*hecMESH%n_node) )
    allocate( fstrRESULT%ne_dof(dest%ncomp(ELEM)) )
    allocate( fstrRESULT%elem_label(dest%ncomp(ELEM)) )
    allocate( fstrRESULT%elem_val_item(dest%nitem(ELEM)*hecMESH%n_elem) )

    ! --- TIME
    fstrRESULT%ng_dof(1) = 1
    fstrRESULT%global_label(1) = "TOTALTIME"
    fstrRESULT%global_val_item(1) = time

    ! --- STORE THE VALUES
    dest%store = .true.
    dest%vis = fstrRESULT   ! refers to the arrays allocated above
    dest%nitem_all(:) = dest%nitem(:)
    dest%ncomp(:) = 0
    dest%nitem(:) = 0
    call add_items( dest, hecMESH, fstrSOLID, istep, fstrDYNAMIC )
  end subroutine fstr_make_result

  !C***
  !>  MERGE the node and the element components of two result data into one, so that
  !>  plural sets of the same items can be visualized at once. Both hold the global
  !>  values of the same step, so those of fstrRESULT are kept.
  !C***
  subroutine fstr_merge_result( hecMESH, fstrRESULT, fstrRESULT_add )
    use m_fstr
    use hecmw_util

    implicit none
    type (hecmwST_local_mesh) :: hecMESH
    type (hecmwST_result_data) :: fstrRESULT      !< merged here
    type (hecmwST_result_data) :: fstrRESULT_add  !< appended to fstrRESULT

    type (hecmwST_result_data) :: res
    integer(kind=kint) :: i, j, gitem, nitem, eitem, nitem_a, eitem_a

    gitem   = sum( fstrRESULT%ng_dof(1:fstrRESULT%ng_component) )
    nitem   = sum( fstrRESULT%nn_dof(1:fstrRESULT%nn_component) )
    eitem   = sum( fstrRESULT%ne_dof(1:fstrRESULT%ne_component) )
    nitem_a = sum( fstrRESULT_add%nn_dof(1:fstrRESULT_add%nn_component) )
    eitem_a = sum( fstrRESULT_add%ne_dof(1:fstrRESULT_add%ne_component) )

    call hecmw_nullify_result_data( res )
    res%ng_component = fstrRESULT%ng_component
    res%nn_component = fstrRESULT%nn_component + fstrRESULT_add%nn_component
    res%ne_component = fstrRESULT%ne_component + fstrRESULT_add%ne_component
    allocate( res%ng_dof(res%ng_component), res%global_label(res%ng_component) )
    allocate( res%nn_dof(res%nn_component), res%node_label(res%nn_component) )
    allocate( res%ne_dof(res%ne_component), res%elem_label(res%ne_component) )
    allocate( res%global_val_item(gitem) )
    allocate( res%node_val_item((nitem+nitem_a)*hecMESH%n_node) )
    allocate( res%elem_val_item((eitem+eitem_a)*hecMESH%n_elem) )

    res%ng_dof(1:res%ng_component) = fstrRESULT%ng_dof(1:res%ng_component)
    res%global_label(1:res%ng_component) = fstrRESULT%global_label(1:res%ng_component)
    res%global_val_item(1:gitem) = fstrRESULT%global_val_item(1:gitem)

    res%nn_dof(1:fstrRESULT%nn_component) = fstrRESULT%nn_dof(1:fstrRESULT%nn_component)
    res%nn_dof(fstrRESULT%nn_component+1:) = fstrRESULT_add%nn_dof(1:fstrRESULT_add%nn_component)
    res%node_label(1:fstrRESULT%nn_component) = fstrRESULT%node_label(1:fstrRESULT%nn_component)
    res%node_label(fstrRESULT%nn_component+1:) = fstrRESULT_add%node_label(1:fstrRESULT_add%nn_component)
    do i = 1, hecMESH%n_node
      do j = 1, nitem
        res%node_val_item((nitem+nitem_a)*(i-1)+j) = fstrRESULT%node_val_item(nitem*(i-1)+j)
      enddo
      do j = 1, nitem_a
        res%node_val_item((nitem+nitem_a)*(i-1)+nitem+j) = fstrRESULT_add%node_val_item(nitem_a*(i-1)+j)
      enddo
    enddo

    res%ne_dof(1:fstrRESULT%ne_component) = fstrRESULT%ne_dof(1:fstrRESULT%ne_component)
    res%ne_dof(fstrRESULT%ne_component+1:) = fstrRESULT_add%ne_dof(1:fstrRESULT_add%ne_component)
    res%elem_label(1:fstrRESULT%ne_component) = fstrRESULT%elem_label(1:fstrRESULT%ne_component)
    res%elem_label(fstrRESULT%ne_component+1:) = fstrRESULT_add%elem_label(1:fstrRESULT_add%ne_component)
    do i = 1, hecMESH%n_elem
      do j = 1, eitem
        res%elem_val_item((eitem+eitem_a)*(i-1)+j) = fstrRESULT%elem_val_item(eitem*(i-1)+j)
      enddo
      do j = 1, eitem_a
        res%elem_val_item((eitem+eitem_a)*(i-1)+eitem+j) = fstrRESULT_add%elem_val_item(eitem_a*(i-1)+j)
      enddo
    enddo

    call hecmw_result_free( fstrRESULT )
    fstrRESULT = res
  end subroutine fstr_merge_result

  subroutine fstr_reorder_node_shell(hecMESH, unode)
    use m_fstr
    use m_out
    use m_static_lib

    implicit none
    type (hecmwST_local_mesh) :: hecMESH
    integer(kind=kint) :: j, itype, is, iE, ic_type, jS, icel
    integer(kind=kint) :: n1, n2
    real(kind=kreal), allocatable   :: unode(:)

    do itype = 1, hecMESH%n_elem_type
      is = hecMESH%elem_type_index(itype-1) + 1
      iE = hecMESH%elem_type_index(itype  )
      ic_type = hecMESH%elem_type_item(itype)
      if(ic_type == 781)then
        do icel = is, iE
          jS = hecMESH%elem_node_index(icel-1)
          do j = 1, 4
            n1 = hecMESH%elem_node_item(jS+j  )
            n2 = hecMESH%elem_node_item(jS+j+4)
            unode(3*n2-2) = unode(3*n1-2)
            unode(3*n2-1) = unode(3*n1-1)
            unode(3*n2  ) = unode(3*n1  )
          enddo
        enddo
      elseif(ic_type == 761)then
        do icel = is, iE
          jS = hecMESH%elem_node_index(icel-1)
          do j = 1, 3
            n1 = hecMESH%elem_node_item(jS+j  )
            n2 = hecMESH%elem_node_item(jS+j+3)
            unode(3*n2-2) = unode(3*n1-2)
            unode(3*n2-1) = unode(3*n1-1)
            unode(3*n2  ) = unode(3*n1  )
          enddo
        enddo
      endif
    enddo

  end subroutine fstr_reorder_node_shell

  subroutine fstr_reorder_rot_shell(fstrSOLID, hecMESH, unode)
    use m_fstr
    use m_out
    use m_static_lib

    implicit none
    type (fstr_solid)         :: fstrSOLID
    type (hecmwST_local_mesh) :: hecMESH
    integer(kind=kint) :: j, itype, is, iE, ic_type, jS, icel
    integer(kind=kint) :: n1, n2
    real(kind=kreal), allocatable   :: unode(:)

    do itype = 1, hecMESH%n_elem_type
      is = hecMESH%elem_type_index(itype-1) + 1
      iE = hecMESH%elem_type_index(itype  )
      ic_type = hecMESH%elem_type_item(itype)
      if(ic_type == 781)then
        do icel = is, iE
          jS = hecMESH%elem_node_index(icel-1)
          do j = 1, 4
            n1 = hecMESH%elem_node_item(jS+j)
            n2 = hecMESH%elem_node_item(jS+j+4)
            unode(3*n1-2) = fstrSOLID%unode(3*n2-2)
            unode(3*n1-1) = fstrSOLID%unode(3*n2-1)
            unode(3*n1  ) = fstrSOLID%unode(3*n2  )
            unode(3*n2-2) = fstrSOLID%unode(3*n2-2)
            unode(3*n2-1) = fstrSOLID%unode(3*n2-1)
            unode(3*n2  ) = fstrSOLID%unode(3*n2  )
          enddo
        enddo
      elseif(ic_type == 761)then
        do icel = is, iE
          jS = hecMESH%elem_node_index(icel-1)
          do j = 1, 3
            n1 = hecMESH%elem_node_item(jS+j)
            n2 = hecMESH%elem_node_item(jS+j+3)

            unode(3*n1-2) = fstrSOLID%unode(3*n2-2)
            unode(3*n1-1) = fstrSOLID%unode(3*n2-1)
            unode(3*n1  ) = fstrSOLID%unode(3*n2  )
            unode(3*n2-2) = fstrSOLID%unode(3*n2-2)
            unode(3*n2-1) = fstrSOLID%unode(3*n2-1)
            unode(3*n2  ) = fstrSOLID%unode(3*n2  )
          enddo
        enddo
      endif
    enddo

  end subroutine fstr_reorder_rot_shell

  !> Rotation of 641 beams: nodes 3 and 4 carry the rotations of nodes 1 and 2 as their
  !> displacements. Each pair gets that rotation, as fstr_reorder_rot_shell does for shells.
  subroutine fstr_reorder_rot_beam(fstrSOLID, hecMESH, unode)
    use m_fstr

    implicit none
    type (fstr_solid)         :: fstrSOLID
    type (hecmwST_local_mesh) :: hecMESH
    real(kind=kreal)          :: unode(:)
    integer(kind=kint) :: j, itype, is, iE, ic_type, jS, icel
    integer(kind=kint) :: n1, n2

    do itype = 1, hecMESH%n_elem_type
      is = hecMESH%elem_type_index(itype-1) + 1
      iE = hecMESH%elem_type_index(itype  )
      ic_type = hecMESH%elem_type_item(itype)
      if(ic_type /= 641) cycle
      do icel = is, iE
        jS = hecMESH%elem_node_index(icel-1)
        do j = 1, 2
          n1 = hecMESH%elem_node_item(jS+j)
          n2 = hecMESH%elem_node_item(jS+j+2)
          unode(3*n1-2:3*n1) = fstrSOLID%unode(3*n2-2:3*n2)
          unode(3*n2-2:3*n2) = fstrSOLID%unode(3*n2-2:3*n2)
        enddo
      enddo
    enddo

  end subroutine fstr_reorder_rot_beam

  subroutine fstr_reorder_node_beam(hecMESH, unode)
    use m_fstr
    use m_out
    use m_static_lib

    implicit none
    type (hecmwST_local_mesh) :: hecMESH
    integer(kind=kint) :: j, itype, is, iE, ic_type, jS, icel
    integer(kind=kint) :: a, b
    real(kind=kreal), allocatable   :: unode(:)

    do itype = 1, hecMESH%n_elem_type
      is = hecMESH%elem_type_index(itype-1) + 1
      iE = hecMESH%elem_type_index(itype  )
      ic_type = hecMESH%elem_type_item(itype)
      if(ic_type == 641)then
        do icel = is, iE
          jS = hecMESH%elem_node_index(icel-1)
          do j = 1, 2
            a = hecMESH%elem_node_item(jS+j)
            b = hecMESH%elem_node_item(jS+j+2)
            unode(3*b-2) = unode(3*a-2)
            unode(3*b-1) = unode(3*a-1)
            unode(3*b  ) = unode(3*a  )
          enddo
        enddo
      endif
    enddo

  end subroutine fstr_reorder_node_beam

  subroutine setup_contact_output_variables( hecMESH, fstrSOLID, phase, dtime, expflag )
    use m_fstr
    use hecmw_util
    use mContact
    implicit none
    type(hecmwST_local_mesh), intent(in)  :: hecMESH
    type (fstr_solid), intent(inout)      :: fstrSOLID
    integer(kind=kint), intent(in)        :: phase !< -1:clear,3:result,4:vis
    real(kind=kreal), optional, intent(in) :: dtime   !< time increment for CONT_RELVEL calculation
    logical, optional, intent(in) :: expflag !< explicit dynamic: build CONT_NFORCE from stored contact multipliers

    integer(kind=kint), parameter :: nval = 10
    ! Force threshold (|F|^2) below which an output contact force counts as zero.
    real(kind=kreal), parameter :: cont_force_eps2 = 1.d-40
    logical, save :: updated(nval) = .false.
    integer(kind=kint) :: ndof, i, ic, is, jn, slave
    real(kind=kreal) :: area, dt_use

    ndof = hecMESH%n_dof

    if( phase == -1 ) then
      updated(1:nval) = .false.
      return
    else
      if( phase /= 3 .and. phase /= 4 ) return !irregular case
    end if

    ! Update contact state vectors if dtime is provided
    ! present() is tested on its own: .and. does not short-circuit, so an absent dtime would be referenced
    dt_use = 1.d0  ! default value if dtime not available
    if( present(dtime) ) then
      if( dtime > 0.d0 ) dt_use = dtime
    endif
    if( .not. updated(3) .and. .not. updated(4) ) then
      call fstr_update_contact_state_vectors( fstrSOLID, dt_use )
    endif

    ! MORTAR=YES: make the displayed contact state consistent with the displayed force.
    ! The state vector above aggregates each segment's state onto its slave nodes, so a node
    ! whose multiplier has already relaxed can still be shown as in contact, and the segment
    ! state cannot distinguish stick from slip. For every mortar slave node that carries a
    ! nonzero output force, take the state from that node's converged friction state
    ! (slip if any master rank slipped, else stick); nodes with round-off-zero force keep the
    ! scanned state (FREE right after separation). Limited to mortar slave nodes: CONT_NFORCE
    ! is also written on master nodes and by the NODE-SURF path. Runs before the parallel
    ! contact-value assembly so that rank-local force and state are compared in the same index
    ! space; the existing max-assembly of CONT_STATE then heals boundary nodes.
    if( associated(fstrSOLID%CONT_STATE) .and. associated(fstrSOLID%CONT_NFORCE) ) then
      do ic = 1, fstrSOLID%n_contacts
        if( fstrSOLID%contacts(ic)%method /= CONTACTS2S ) cycle
        if( .not. associated(fstrSOLID%contacts(ic)%slave_surf) ) cycle
        do is = 1, size(fstrSOLID%contacts(ic)%slave_surf)
          do jn = 1, size(fstrSOLID%contacts(ic)%slave_surf(is)%nodes)
            slave = fstrSOLID%contacts(ic)%slave_surf(is)%nodes(jn)
            if( dot_product( fstrSOLID%CONT_NFORCE(3*slave-2:3*slave), &
              &              fstrSOLID%CONT_NFORCE(3*slave-2:3*slave) ) > cont_force_eps2 ) then
              if( any( fstrSOLID%contacts(ic)%slave_surf(is)%lam_work_fstate(jn, &
                &        1:fstrSOLID%contacts(ic)%slave_surf(is)%lam_work_n) == CONTACTSLIP ) ) then
                fstrSOLID%CONT_STATE(slave) = dble(CONTACTSLIP)
              else
                fstrSOLID%CONT_STATE(slave) = dble(CONTACTSTICK)
              endif
            endif
          enddo
        enddo
      enddo
    endif

    ! --- CONTACT NORMAL FORCE @node
    if( fstrSOLID%output_ctrl(phase)%outinfo%on(30) .and. associated(fstrSOLID%CONT_NFORCE) ) then
      if( .not. updated(1) ) then
        ! Explicit dynamic has no Lagrange matrix, so the solver cannot fill CONT_NFORCE
        ! via fstr_calc_contact_output_force. Build it here from the stored contact
        ! multipliers before the parallel aggregation. Implicit/static keep the value
        ! already computed inside the solver (flag absent), so this is a no-op for them.
        ! present() is tested on its own, as for dtime above
        if( present(expflag) ) then
          if( expflag ) call fstr_calc_contact_output_force_exp( hecMESH, fstrSOLID )
        end if
        if( paraContactFlag ) then
          call fstr_setup_parancon_contactvalue(hecMESH,ndof,fstrSOLID%CONT_NFORCE,1)
        end if
      end if
      updated(1) = .true.
    endif

    ! --- CONTACT FRICTION FORCE @node
    if( fstrSOLID%output_ctrl(phase)%outinfo%on(31) .and. associated(fstrSOLID%CONT_FRIC) ) then
      if( paraContactFlag .and. .not. updated(2)) then
        call fstr_setup_parancon_contactvalue(hecMESH,ndof,fstrSOLID%CONT_FRIC,1)
      end if
      updated(2) = .true.
    endif

    ! --- CONTACT RELATIVE VELOCITY @node
    if( fstrSOLID%output_ctrl(phase)%outinfo%on(32) .and. associated(fstrSOLID%CONT_RELVEL) ) then
      if( paraContactFlag .and. .not. updated(3)) then
        call fstr_setup_parancon_contactvalue(hecMESH,ndof,fstrSOLID%CONT_RELVEL,1)
      end if
      updated(3) = .true.
    endif

    ! --- CONTACT STATE @node
    if( fstrSOLID%output_ctrl(phase)%outinfo%on(33) .and. associated(fstrSOLID%CONT_STATE) ) then
      if( paraContactFlag .and. .not. updated(4)) then
        call fstr_setup_parancon_contactvalue(hecMESH,1,fstrSOLID%CONT_STATE,2)
      end if
      updated(4) = .true.
    endif

    ! --- CONTACT AREA for CONTACT TRACTION
    if( fstrSOLID%output_ctrl(phase)%outinfo%on(36) .or. fstrSOLID%output_ctrl(phase)%outinfo%on(37) ) then
      if( .not. updated(5)) call calc_contact_area( hecMESH, fstrSOLID, 0 )
      ! fstr_setup_parancon_contactvalue is not necessary because
      ! contact area is calculated from original surface group
    end if

    ! --- CONTACT NORMAL TRACTION @node
    if( fstrSOLID%output_ctrl(phase)%outinfo%on(36) .and. associated(fstrSOLID%CONT_NTRAC) ) then
      if( paraContactFlag .and. .not. updated(6)) then
        if( .not. updated(1)) call fstr_setup_parancon_contactvalue(hecMESH,ndof,fstrSOLID%CONT_NFORCE,1)
      end if
      fstrSOLID%CONT_NTRAC(:) = 0.d0
      do i=1,hecMESH%nn_internal
        area = fstrSOLID%CONT_AREA(i)
        if( area < 1.d-16 ) cycle
        fstrSOLID%CONT_NTRAC(3*i-2:3*i) = fstrSOLID%CONT_NFORCE(3*i-2:3*i)/area
      end do
      if( paraContactFlag ) call fstr_setup_parancon_contactvalue(hecMESH,ndof,fstrSOLID%CONT_NTRAC,1)
      updated(6) = .true.
    endif

    ! --- CONTACT FRICTION TRACTION @node
    if( fstrSOLID%output_ctrl(phase)%outinfo%on(37) .and. associated(fstrSOLID%CONT_FTRAC) ) then
      if( paraContactFlag .and. .not. updated(7)) then
        if( .not. updated(1)) call fstr_setup_parancon_contactvalue(hecMESH,ndof,fstrSOLID%CONT_FRIC,1)
      end if
      fstrSOLID%CONT_FTRAC(:) = 0.d0
      do i=1,hecMESH%nn_internal
        area = fstrSOLID%CONT_AREA(i)
        if( area < 1.d-16 ) cycle
        fstrSOLID%CONT_FTRAC(3*i-2:3*i) = fstrSOLID%CONT_FRIC(3*i-2:3*i)/area
      end do
      if( paraContactFlag ) call fstr_setup_parancon_contactvalue(hecMESH,ndof,fstrSOLID%CONT_FTRAC,1)
      updated(7) = .true.
    endif

  end subroutine

end module m_make_result
