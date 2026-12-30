!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> This module provide a function to prepare output of static analysis
module m_make_result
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
    use m_out
    use m_static_lib
    use mMaterial
    use hecmw_util
    use mCuring, only: cure_element_average

    implicit none
    type (hecmwST_local_mesh) :: hecMESH
    type (fstr_solid)         :: fstrSOLID
    integer(kind=kint)        :: istep
    character(len=*)          :: label_suffix
    type (fstr_dynamic), intent(in), optional  :: fstrDYNAMIC
    integer(kind=kint) :: ntot_lyr, is_33shell, is_33beam
    integer(kind=kint) :: i, j, k, ndof, mdof, id, nitem, nn, mm, ngauss
    real(kind=kreal), pointer :: tnstrain(:), testrain(:), yield_ratio(:)
    integer(kind=kint) :: idx
    real(kind=kreal), allocatable   :: work(:), unode(:), rnode(:)
    character(len=HECMW_NAME_LEN)   :: s, label, cnum
    character(len=16), allocatable   :: clyr(:)
    logical :: is_dynamic

    tnstrain => fstrSOLID%TNSTRAIN
    testrain => fstrSOLID%TESTRAIN
    yield_ratio => fstrSOLID%YIELD_RATIO

    is_dynamic = present(fstrDYNAMIC)

    idx = 1
    if( is_dynamic ) then
      if( fstrDYNAMIC%idx_eqa/=11 .and. istep>0 ) idx = 2
    endif

    ndof = hecMESH%n_dof
    mm   = hecMESH%n_node
    if( hecMESH%n_elem > hecMESH%n_node ) mm = hecMESH%n_elem
    if( ndof==2 ) mdof = 3
    if( ndof==3 ) mdof = 6
    if( ndof==4 ) mdof = 6
    if( ndof==6 ) mdof = 6

    ntot_lyr   = fstrSOLID%max_lyr
    is_33shell = fstrSOLID%is_33shell
    is_33beam  = fstrSOLID%is_33beam

    nn = mm * mdof
    allocate( work(nn) )

    ! --- DISPLACEMENT
    if( fstrSOLID%output_ctrl(3)%outinfo%on(1) ) then
      if(ndof == 4) then
        id = HECMW_RESULT_DTYPE_NODE
        ! for VELOCITY
        nitem = n_comp_valtype( fstrSOLID%output_ctrl(3)%outinfo%vtype(1), 3 )
        allocate( unode(3*hecMESH%n_node) )
        unode = 0.0d0
        do i=1, hecMESH%n_node
          do j = 1, 3
            unode((i-1)*3 + j) = fstrDYNAMIC%DISP((i-1)*4 + j, idx)
          enddo
        enddo
        label = 'VELOCITY'
        call result_add( id, nitem, label, label_suffix, unode )
        deallocate( unode )
        ! for PRESSURE
        nitem = n_comp_valtype( fstrSOLID%output_ctrl(3)%outinfo%vtype(1), 1 )
        allocate( unode(hecMESH%n_node) )
        unode = 0.0d0
        do i=1, hecMESH%n_node
          unode(i) = fstrDYNAMIC%DISP(i*4, idx)
        enddo
        label = 'PRESSURE'
        call result_add( id, nitem, label, label_suffix, unode )
        deallocate( unode )
      else if(ndof == 6) then
        id = HECMW_RESULT_DTYPE_NODE
        nitem = n_comp_valtype( fstrSOLID%output_ctrl(3)%outinfo%vtype(1), 3 )
        allocate( unode(hecMESH%n_node*3) )
        unode = 0.0d0
        if( is_dynamic ) then
          do i=1, hecMESH%n_node
            unode((i-1)*3+1:(i-1)*3+3) = fstrDYNAMIC%DISP((i-1)*ndof+1:(i-1)*ndof+3, idx)
          enddo
        else
          do i=1, hecMESH%n_node
            unode((i-1)*3+1:(i-1)*3+3) = fstrSOLID%unode((i-1)*ndof+1:(i-1)*ndof+3)
          enddo
        endif
        label = 'DISPLACEMENT'
        call result_add( id, nitem, label, label_suffix, unode )
        deallocate( unode )
      else
        id = HECMW_RESULT_DTYPE_NODE
        nitem = n_comp_valtype( fstrSOLID%output_ctrl(3)%outinfo%vtype(1), ndof )
        allocate( unode(hecMESH%n_node*ndof) )
        unode = 0.0d0
        if( is_dynamic ) then
          unode(:) = fstrDYNAMIC%DISP(:,idx)
        else
          unode(:) = fstrSOLID%unode
        endif
        label = 'DISPLACEMENT'
        if(is_33beam == 1)then
          call fstr_reorder_node_beam(hecMESH, unode)
        endif
        if(is_33shell == 1)then
          call fstr_reorder_node_shell(hecMESH, unode)
        endif
        call result_add( id, nitem, label, label_suffix, unode )
        deallocate( unode )
      endif
    endif

    ! --- ROTATION
    if (fstrSOLID%output_ctrl(3)%outinfo%on(18)) then
      if(ndof == 6) then
        id = HECMW_RESULT_DTYPE_NODE
        nitem = n_comp_valtype( fstrSOLID%output_ctrl(3)%outinfo%vtype(1), 3 )
        label = 'ROTATION'
        allocate( rnode(hecMESH%n_node*3) )
        rnode = 0.0d0
        if( is_dynamic ) then
          do i=1, hecMESH%n_node
            rnode((i-1)*3+1:(i-1)*3+3) = fstrDYNAMIC%DISP((i-1)*ndof+4:(i-1)*ndof+6, idx)
          enddo
        else
          do i=1, hecMESH%n_node
            rnode((i-1)*3+1:(i-1)*3+3) = fstrSOLID%unode((i-1)*ndof+4:(i-1)*ndof+6)
          enddo
        endif
        call result_add( id, nitem, label, label_suffix, rnode )
        deallocate( rnode )
      else
        if ( is_33shell == 1 .or. is_33beam == 1 ) then
          id = HECMW_RESULT_DTYPE_NODE
          nitem = n_comp_valtype( fstrSOLID%output_ctrl(3)%outinfo%vtype(1), ndof )
          label = 'ROTATION'
          allocate( rnode(hecMESH%n_node*ndof) )
          rnode = 0.0d0
          if( is_dynamic ) then
            if( is_33shell == 1 ) call fstr_reorder_rot_shell(fstrDYNAMIC%DISP(:,idx), hecMESH, rnode)
            if( is_33beam == 1 ) call fstr_reorder_rot_beam(fstrDYNAMIC%DISP(:,idx), hecMESH, rnode)
          else
            if( is_33shell == 1 ) call fstr_reorder_rot_shell(fstrSOLID%unode, hecMESH, rnode)
            if( is_33beam == 1 ) call fstr_reorder_rot_beam(fstrSOLID%unode, hecMESH, rnode)
          endif
          call result_add( id, nitem, label, label_suffix, rnode )
          deallocate( rnode )
        end if
      end if
    endif

    ! --- VELOCITY
    if( is_dynamic .and. fstrSOLID%output_ctrl(3)%outinfo%on(15) ) then
      id = HECMW_RESULT_DTYPE_NODE
      nitem = n_comp_valtype( fstrSOLID%output_ctrl(3)%outinfo%vtype(15), ndof )
      label = 'VELOCITY'
      call result_add( id, nitem, label, label_suffix, fstrDYNAMIC%VEL(:,idx) )
    endif

    ! --- ACCELERATION
    if( is_dynamic .and. fstrSOLID%output_ctrl(3)%outinfo%on(16) ) then
      id = HECMW_RESULT_DTYPE_NODE
      nitem = n_comp_valtype( fstrSOLID%output_ctrl(3)%outinfo%vtype(16), ndof )
      label = 'ACCELERATION'
      call result_add( id, nitem, label, label_suffix, fstrDYNAMIC%ACC(:,idx) )
    endif

    ! --- REACTION FORCE
    if( fstrSOLID%output_ctrl(3)%outinfo%on(2) ) then
      id = HECMW_RESULT_DTYPE_NODE
      nitem = n_comp_valtype( fstrSOLID%output_ctrl(3)%outinfo%vtype(2), ndof )
      label = 'REACTION_FORCE'
      call result_add( id, nitem, label, label_suffix, fstrSOLID%REACTION )
    endif

    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

    if(is_33shell == 1 .or. ndof == 6)then
      call fstr_write_result_main( hecMESH, fstrSOLID, fstrSOLID%SHELL, "                ", label_suffix )
    else
      call fstr_write_result_main( hecMESH, fstrSOLID, fstrSOLID%SOLID, "                ", label_suffix )
    endif

    !laminated shell
    if( associated(fstrSOLID%SHELL) .and. fstrSOLID%output_ctrl(3)%outinfo%on(27) ) then
      allocate(clyr(2*ntot_lyr))
      do i=1,ntot_lyr
        write(cnum,"(i0)")i
        clyr(2*i-1)="_L"//trim(cnum)//"+"
        clyr(2*i  )="_L"//trim(cnum)//"-"
      enddo
      do i=1,ntot_lyr
        call fstr_write_result_main( hecMESH, fstrSOLID, fstrSOLID%SHELL%LAYER(i)%PLUS,  clyr(2*i-1), label_suffix )
        call fstr_write_result_main( hecMESH, fstrSOLID, fstrSOLID%SHELL%LAYER(i)%MINUS, clyr(2*i  ), label_suffix )
      enddo
      deallocate(clyr)
    endif

    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    ngauss = fstrSOLID%maxn_gauss
    if( fstrSOLID%output_ctrl(3)%outinfo%on(11) .or. &
        (ndof/=6 .and. any(fstrSOLID%output_ctrl(3)%outinfo%on(9:10))) ) then
      do i = 1, hecMESH%n_elem
        if( associated(fstrSOLID%elements(i)%shell_layer_gausses) ) then
          ngauss = max(ngauss, size(fstrSOLID%elements(i)%shell_layer_gausses))
        endif
      enddo
      call hecmw_allreduce_I1(hecMESH, ngauss, HECMW_MAX)
    endif
    if( ndof==6 ) call fstr_write_shell_gauss_result(hecMESH, fstrSOLID, label_suffix)

    ! --- STRAIN @gauss
    if( fstrSOLID%output_ctrl(3)%outinfo%on(9) .and. ndof/=6 ) then
      id = HECMW_RESULT_DTYPE_ELEM
      nitem = n_comp_valtype( fstrSOLID%output_ctrl(3)%outinfo%vtype(9), ndof )
      work(:) = 0.d0
      do k = 1, ngauss
        ! Preserve legacy solid slots; clear shell padding per element below.
        if( k>fstrSOLID%maxn_gauss ) work(:) = 0.d0
        write(s,*) k
        write(label,'(a,a)') 'GaussSTRAIN',trim(adjustl(s))
        label = adjustl(label)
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
        call result_add( id, nitem, label, label_suffix, work )
      enddo
    endif

    ! --- STRESS @gauss
    if( fstrSOLID%output_ctrl(3)%outinfo%on(10) .and. ndof/=6 ) then
      id = HECMW_RESULT_DTYPE_ELEM
      nitem = n_comp_valtype( fstrSOLID%output_ctrl(3)%outinfo%vtype(10), ndof )
      work(:) = 0.d0
      do k = 1, ngauss
        if( k>fstrSOLID%maxn_gauss ) work(:) = 0.d0
        write(s,*) k
        write(label,'(a,a)') 'GaussSTRESS',trim(adjustl(s))
        label = adjustl(label)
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
        call result_add( id, nitem, label, label_suffix, work )
      enddo
    endif

    ! --- PLASTIC STRAIN @gauss
    if( fstrSOLID%output_ctrl(3)%outinfo%on(11) ) then
      id = HECMW_RESULT_DTYPE_ELEM
      nitem = n_comp_valtype( fstrSOLID%output_ctrl(3)%outinfo%vtype(11), ndof )
      work(:) = 0.d0
      do k = 1, ngauss
        if( k>fstrSOLID%maxn_gauss ) work(:) = 0.d0
        write(s,*) k
        write(label,'(a,a)') 'PLASTIC_GaussSTRAIN',trim(adjustl(s))
        label = adjustl(label)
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
        call result_add( id, nitem, label, label_suffix, work )
      enddo
    endif

    ! --- THERMAL STRAIN @node
    if( fstrSOLID%output_ctrl(3)%outinfo%on(12) .and. associated(tnstrain) ) then
      id = HECMW_RESULT_DTYPE_NODE
      nitem = n_comp_valtype( fstrSOLID%output_ctrl(3)%outinfo%vtype(12), ndof )
      label = 'THERMAL_NodalSTRAIN'
      call result_add( id, nitem, label, label_suffix, tnstrain )
    endif

    ! --- THERMAL STRAIN @element
    if( fstrSOLID%output_ctrl(3)%outinfo%on(13) .and. associated(testrain) ) then
      id = HECMW_RESULT_DTYPE_ELEM
      nitem = n_comp_valtype( fstrSOLID%output_ctrl(3)%outinfo%vtype(13), ndof )
      label = 'THERMAL_ElementalSTRAIN'
      call result_add( id, nitem, label, label_suffix, testrain )
    endif

    ! --- THERMAL STRAIN @gauss
    if( fstrSOLID%output_ctrl(3)%outinfo%on(14) .and. associated(testrain) ) then
      id = HECMW_RESULT_DTYPE_ELEM
      nitem = n_comp_valtype( fstrSOLID%output_ctrl(3)%outinfo%vtype(14), ndof )
      ngauss = fstrSOLID%maxn_gauss
      do k = 1, ngauss
        write(s,*) k
        write(label,'(a,a)') 'THERMAL_GaussSTRAIN',trim(adjustl(s))
        label = adjustl(label)
        do i = 1, hecMESH%n_elem
          if( k > ngauss ) then
            do j = 1, nitem
              work(nitem*(i-1)+j) = 0.d0
            enddo
          else
            do j = 1, nitem
              !                work(nitem*(i-1)+j) = fstrSOLID%elements(i)%gausses(k)%tstrain(j)
            enddo
          end if
        enddo
        call result_add( id, nitem, label, label_suffix, work )
      enddo
    endif

    ! --- YIELD RATIO
    if( fstrSOLID%output_ctrl(3)%outinfo%on(29) ) then
      id = HECMW_RESULT_DTYPE_ELEM
      nitem = n_comp_valtype( fstrSOLID%output_ctrl(3)%outinfo%vtype(29), ndof )
      label = "YIELD_RATIO"
      call result_add( id, nitem, label, label_suffix, yield_ratio )
    endif

    ! --- CONTACT NORMAL FORCE @node
    if( fstrSOLID%output_ctrl(3)%outinfo%on(30) .and. associated(fstrSOLID%CONT_NFORCE) ) then
      id = HECMW_RESULT_DTYPE_NODE
      nitem = n_comp_valtype( fstrSOLID%output_ctrl(3)%outinfo%vtype(30), ndof )
      label = 'CONTACT_NFORCE'
      call result_add( id, nitem, label, label_suffix, fstrSOLID%CONT_NFORCE )
    endif

    ! --- CONTACT FRICTION FORCE @node
    if( fstrSOLID%output_ctrl(3)%outinfo%on(31) .and. associated(fstrSOLID%CONT_FRIC) ) then
      id = HECMW_RESULT_DTYPE_NODE
      nitem = n_comp_valtype( fstrSOLID%output_ctrl(3)%outinfo%vtype(31), ndof )
      label = 'CONTACT_FRICTION'
      call result_add( id, nitem, label, label_suffix, fstrSOLID%CONT_FRIC )
    endif

    ! --- CONTACT RELATIVE VELOCITY @node
    if( fstrSOLID%output_ctrl(3)%outinfo%on(32) .and. associated(fstrSOLID%CONT_RELVEL) ) then
      id = HECMW_RESULT_DTYPE_NODE
      nitem = n_comp_valtype( fstrSOLID%output_ctrl(3)%outinfo%vtype(32), ndof )
      label = 'CONTACT_RELVEL'
      call result_add( id, nitem, label, label_suffix, fstrSOLID%CONT_RELVEL )
    endif

    ! --- CONTACT STATE @node
    if( fstrSOLID%output_ctrl(3)%outinfo%on(33) .and. associated(fstrSOLID%CONT_STATE) ) then
      id = HECMW_RESULT_DTYPE_NODE
      nitem = n_comp_valtype( fstrSOLID%output_ctrl(3)%outinfo%vtype(33), ndof )
      label = 'CONTACT_STATE'
      call result_add( id, nitem, label, label_suffix, fstrSOLID%CONT_STATE )
    endif

    ! --- CONTACT NORMAL TRACTION @node
    if( fstrSOLID%output_ctrl(3)%outinfo%on(36) .and. associated(fstrSOLID%CONT_NTRAC) ) then
      id = HECMW_RESULT_DTYPE_NODE
      nitem = n_comp_valtype( fstrSOLID%output_ctrl(3)%outinfo%vtype(36), ndof )
      label = 'CONTACT_NTRACTION'
      call result_add( id, nitem, label, label_suffix, fstrSOLID%CONT_NTRAC )
    endif

    ! --- CONTACT FRICTION TRACTION @node
    if( fstrSOLID%output_ctrl(3)%outinfo%on(37) .and. associated(fstrSOLID%CONT_FTRAC) ) then
      id = HECMW_RESULT_DTYPE_NODE
      nitem = n_comp_valtype( fstrSOLID%output_ctrl(3)%outinfo%vtype(37), ndof )
      label = 'CONTACT_FTRACTION'
      call result_add( id, nitem, label, label_suffix, fstrSOLID%CONT_FTRAC )
    endif

    ! --- TEMPERATURE @node
    !if(present(fstrPARAM))then
    !  if( fstrSOLID%output_ctrl(4)%outinfo%on(38) .and. fstrPARAM%solution_type == kstHEATSTATIC)then
    !    ncomp = ncomp + 1
    !    nn = n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(38), ndof )
    !    fstrRESULT%nn_dof(ncomp) = nn
    !    fstrRESULT%node_label(ncomp) = 'TEMPERATURE'
    !    do i = 1, hecMESH%n_node
    !      do j = 1, nn
    !        fstrRESULT%node_val_item(nitem*(i-1)+j+iitem) = fstrSOLID%temperature(nn*(i-1)+j)
    !      enddo
    !    enddo
    !    iitem = iitem + nn
    !  endif
    !endif

    ! --- ELEMACT flag @element
    if( fstrSOLID%output_ctrl(3)%outinfo%on(44) ) then
      id = HECMW_RESULT_DTYPE_ELEM
      nitem = n_comp_valtype( fstrSOLID%output_ctrl(3)%outinfo%vtype(44), ndof )
      label = 'ELEMACT'
      work(:) = 0.d0
      do i = 1, hecMESH%n_elem
        if( fstrSOLID%elements(i)%elemact_flag /= kELACT_INACTIVE ) work(i) = 1.d0
      enddo
      call result_add( id, nitem, label, label_suffix, work )
    endif

    ! --- DEGREE OF CURE @node
    if( fstrSOLID%output_ctrl(3)%outinfo%on(45) ) then
      id = HECMW_RESULT_DTYPE_NODE
      nitem = n_comp_valtype( fstrSOLID%output_ctrl(3)%outinfo%vtype(45), ndof )
      label = 'NodalCUREDEGREE'
      call fstr_nodal_cure_degree( hecMESH, fstrSOLID, work )
      call result_add( id, nitem, label, label_suffix, work )
    endif

    ! --- DEGREE OF CURE @element
    if( fstrSOLID%output_ctrl(3)%outinfo%on(46) ) then
      id = HECMW_RESULT_DTYPE_ELEM
      nitem = n_comp_valtype( fstrSOLID%output_ctrl(3)%outinfo%vtype(46), ndof )
      label = 'ElementalCUREDEGREE'
      do i = 1, hecMESH%n_elem
        work(i) = cure_element_average( fstrSOLID%elements(i) )
      enddo
      call result_add( id, nitem, label, label_suffix, work )
    endif

    deallocate( work )
  end subroutine fstr_write_result_add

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

  !> Write one thickness-point field at a time, sharing evaluation of strain and stress.
  subroutine fstr_write_shell_gauss_result(hecMESH, fstrSOLID, label_suffix)
    use m_fstr
    use mMechGauss, only: ShellOutputPointCount
    use m_fstr_NodalStress, only: fstr_get_shell_gauss_output
    implicit none
    type(hecmwST_local_mesh), intent(in) :: hecMESH
    type(fstr_solid), intent(inout) :: fstrSOLID
    character(len=*), intent(in) :: label_suffix
    integer(kind=kint) :: i, k, ngauss, nfield
    real(kind=kreal) :: strain(6), stress(6)
    real(kind=kreal), allocatable :: values(:,:)
    character(len=HECMW_NAME_LEN) :: label

    nfield = count(fstrSOLID%output_ctrl(3)%outinfo%on(9:10))
    if( nfield==0 ) return
    ngauss = 0
    do i=1,hecMESH%n_elem
      ngauss = max(ngauss, ShellOutputPointCount(fstrSOLID%elements(i)))
    enddo
    call hecmw_allreduce_I1(hecMESH, ngauss, HECMW_MAX)
    allocate(values(6*hecMESH%n_elem,nfield))
    do k=1,ngauss
      do i=1,hecMESH%n_elem
        call fstr_get_shell_gauss_output(hecMESH, fstrSOLID, i, k, strain, stress)
        if( fstrSOLID%output_ctrl(3)%outinfo%on(9) ) values(6*i-5:6*i,1) = strain
        if( fstrSOLID%output_ctrl(3)%outinfo%on(10) ) values(6*i-5:6*i,nfield) = stress
      enddo
      if( fstrSOLID%output_ctrl(3)%outinfo%on(9) ) then
        write(label,'(a,i0)') 'GaussSTRAIN',k
        call result_add(HECMW_RESULT_DTYPE_ELEM, 6, label, label_suffix, values(:,1))
      endif
      if( fstrSOLID%output_ctrl(3)%outinfo%on(10) ) then
        write(label,'(a,i0)') 'GaussSTRESS',k
        call result_add(HECMW_RESULT_DTYPE_ELEM, 6, label, label_suffix, values(:,nfield))
      endif
    enddo
    deallocate(values)
  end subroutine fstr_write_shell_gauss_result

  subroutine result_add( dtype, n_dof, label, label_suffix, data )
    use m_fstr
    use hecmw_util

    implicit none
    integer(kind=kint), intent(in) :: dtype
    integer(kind=kint), intent(in) :: n_dof
    character(len=*), intent(in)   :: label
    character(len=*), intent(in)   :: label_suffix
    real(kind=kreal)               :: data(:)
    character(len=HECMW_NAME_LEN)  :: name

    name = trim(label)//trim(label_suffix)
    call hecmw_result_add( dtype, n_dof, name, data )
  end subroutine result_add

  subroutine fstr_write_result_main( hecMESH, fstrSOLID, RES, clyr, label_suffix )
    use m_fstr
    use m_out
    use m_static_lib
    use mMaterial
    use hecmw_util

    implicit none
    type (hecmwST_local_mesh) :: hecMESH
    type (fstr_solid)         :: fstrSOLID
    type (fstr_solid_physic_val) :: RES

    character(len=HECMW_NAME_LEN)   :: label
    character(len=16)                :: clyr
    character(len=*)                 :: label_suffix
    character(len=12)                :: cnum
    integer(kind=kint) :: k, ndof, id, nitem
    real(kind=kreal), allocatable   :: work(:)

    ndof = hecMESH%n_dof
    allocate( work(hecMESH%n_elem) )

    ! --- STRAIN @node
    if (fstrSOLID%output_ctrl(3)%outinfo%on(3)) then
      id = HECMW_RESULT_DTYPE_NODE
      nitem = n_comp_valtype( fstrSOLID%output_ctrl(3)%outinfo%vtype(3), ndof )
      label = 'NodalSTRAIN'//trim(clyr)
      call result_add( id, nitem, label, label_suffix, RES%STRAIN )
    endif

    ! --- STRESS @node
    if( fstrSOLID%output_ctrl(3)%outinfo%on(4) ) then
      id = HECMW_RESULT_DTYPE_NODE
      nitem = n_comp_valtype( fstrSOLID%output_ctrl(3)%outinfo%vtype(4), ndof )
      label = 'NodalSTRESS'//trim(clyr)
      call result_add( id, nitem, label, label_suffix, RES%STRESS )
    endif

    ! --- MISES @node
    if( fstrSOLID%output_ctrl(3)%outinfo%on(5) ) then
      id = HECMW_RESULT_DTYPE_NODE
      nitem = n_comp_valtype( fstrSOLID%output_ctrl(3)%outinfo%vtype(5), ndof )
      label = 'NodalMISES'//trim(clyr)
      call result_add( id, nitem, label, label_suffix, RES%MISES )
    endif

    ! --- NODAL PRINC STRESS
    if( fstrSOLID%output_ctrl(3)%outinfo%on(19) ) then
      id = HECMW_RESULT_DTYPE_NODE
      nitem = n_comp_valtype( fstrSOLID%output_ctrl(3)%outinfo%vtype(19), ndof )
      label = 'NodalPrincipalSTRESS'//trim(clyr)
      call result_add( id, nitem, label, label_suffix, RES%PSTRESS )
    endif

    ! --- NODAL PRINC STRAIN
    if( fstrSOLID%output_ctrl(3)%outinfo%on(21) ) then
      id = HECMW_RESULT_DTYPE_NODE
      nitem = n_comp_valtype( fstrSOLID%output_ctrl(3)%outinfo%vtype(21), ndof )
      label = 'NodalPrincipalSTRAIN'//trim(clyr)
      call result_add( id, nitem, label, label_suffix, RES%PSTRAIN )
    endif

    ! --- NODAL PRINC STRESS VECTOR
    if( fstrSOLID%output_ctrl(3)%outinfo%on(23) ) then
      id = HECMW_RESULT_DTYPE_NODE
      do k=1,3
        write(cnum,'(i0)')k
        nitem = n_comp_valtype( fstrSOLID%output_ctrl(3)%outinfo%vtype(23), ndof )
        label = 'NodalPrincipalSTRESSVector'//trim(cnum)//trim(clyr)
        call result_add( id, nitem, label, label_suffix, RES%PSTRESS_VECT(:,k) )
      end do
    endif

    ! --- NODAL PRINC STRAIN VECTOR
    if( fstrSOLID%output_ctrl(3)%outinfo%on(25) ) then
      id = HECMW_RESULT_DTYPE_NODE
      do k=1,3
        write(cnum,'(i0)')k
        nitem = n_comp_valtype( fstrSOLID%output_ctrl(3)%outinfo%vtype(25), ndof )
        label = 'NodalPrincipalSTRAINVector'//trim(cnum)//trim(clyr)
        call result_add( id, nitem, label, label_suffix, RES%PSTRAIN_VECT(:,k) )
      end do
    endif

    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    ! --- STRAIN @element
    if( fstrSOLID%output_ctrl(3)%outinfo%on(6) ) then
      id = HECMW_RESULT_DTYPE_ELEM
      nitem = n_comp_valtype( fstrSOLID%output_ctrl(3)%outinfo%vtype(6), ndof )
      label = 'ElementalSTRAIN'//trim(clyr)
      call result_add( id, nitem, label, label_suffix, RES%ESTRAIN )
    endif

    ! --- STRESS @element
    if( fstrSOLID%output_ctrl(3)%outinfo%on(7) ) then
      id = HECMW_RESULT_DTYPE_ELEM
      nitem = n_comp_valtype( fstrSOLID%output_ctrl(3)%outinfo%vtype(7), ndof )
      label = 'ElementalSTRESS'//trim(clyr)
      call result_add( id, nitem, label, label_suffix, RES%ESTRESS )
    endif

    ! --- NQM @element
    if( fstrSOLID%output_ctrl(3)%outinfo%on(35) ) then
      id = HECMW_RESULT_DTYPE_ELEM
      nitem = n_comp_valtype( fstrSOLID%output_ctrl(3)%outinfo%vtype(35), ndof )
      label = 'ElementalNQM'//trim(clyr)
      call result_add( id, nitem, label, label_suffix, RES%ENQM )
    endif

    ! --- MISES @element
    if( fstrSOLID%output_ctrl(3)%outinfo%on(8)) then
      id = HECMW_RESULT_DTYPE_ELEM
      nitem = n_comp_valtype( fstrSOLID%output_ctrl(3)%outinfo%vtype(8), ndof )
      label = 'ElementalMISES'//trim(clyr)
      call result_add( id, nitem, label, label_suffix, RES%EMISES )
    endif

    ! --- Principal_STRESS @element
    if( fstrSOLID%output_ctrl(3)%outinfo%on(20) ) then
      id = HECMW_RESULT_DTYPE_ELEM
      nitem = n_comp_valtype( fstrSOLID%output_ctrl(3)%outinfo%vtype(20), ndof )
      label = 'ElementalPrincipalSTRESS'//trim(clyr)
      call result_add( id, nitem, label, label_suffix, RES%EPSTRESS )
    endif

    ! --- Principal_STRAIN @element
    if( fstrSOLID%output_ctrl(3)%outinfo%on(22) ) then
      id = HECMW_RESULT_DTYPE_ELEM
      nitem = n_comp_valtype( fstrSOLID%output_ctrl(3)%outinfo%vtype(22), ndof )
      label = 'ElementalPrincipalSTRAIN'//trim(clyr)
      call result_add( id, nitem, label, label_suffix, RES%EPSTRAIN )
    endif

    ! --- ELEM PRINC STRESS VECTOR
    if( fstrSOLID%output_ctrl(3)%outinfo%on(24) ) then
      id = HECMW_RESULT_DTYPE_ELEM
      do k=1,3
        write(cnum,'(i0)')k
        nitem = n_comp_valtype( fstrSOLID%output_ctrl(3)%outinfo%vtype(24), ndof )
        label = 'ElementalPrincipalSTRESSVector'//trim(cnum)//trim(clyr)
        call result_add( id, nitem, label, label_suffix, RES%EPSTRESS_VECT(:,k) )
      end do
    endif

    !ELEM PRINC STRAIN VECTOR
    if( fstrSOLID%output_ctrl(3)%outinfo%on(26) ) then
      id = HECMW_RESULT_DTYPE_ELEM
      do k=1,3
        write(cnum,'(i0)')k
        nitem = n_comp_valtype( fstrSOLID%output_ctrl(3)%outinfo%vtype(26), ndof )
        label = 'ElementalPrincipalSTRAINVector'//trim(cnum)//trim(clyr)
        call result_add( id, nitem, label, label_suffix, RES%EPSTRAIN_VECT(:,k) )
      end do
    endif

    ! --- PLASTIC STRAIN @element
    if( fstrSOLID%output_ctrl(3)%outinfo%on(43) ) then
      id = HECMW_RESULT_DTYPE_ELEM
      nitem = n_comp_valtype( fstrSOLID%output_ctrl(3)%outinfo%vtype(43), ndof )
      label = 'ElementalPLSTRAIN'//trim(clyr)
      call result_add( id, nitem, label, label_suffix, RES%EPLSTRAIN )
    endif
    deallocate( work )
  
  end subroutine fstr_write_result_main

  !C***
  !>  MAKE RESULT for static and dynamic analysis (WITHOUT ELEMENTAL RESULTS) --------------------------------------------------------------
  !C***
  subroutine fstr_make_result( hecMESH, fstrSOLID, fstrRESULT, istep, time, fstrDYNAMIC, label_suffix )
    use m_fstr
    use mMechGauss, only: getAveragePlstrain
    use mCuring, only: cure_element_average
    use hecmw_util

    implicit none
    character(len=*), intent(in), optional  :: label_suffix
    type (hecmwST_local_mesh) :: hecMESH
    type (fstr_solid)         :: fstrSOLID
    type(hecmwST_result_data) :: fstrRESULT
    integer(kind=kint)        :: istep
    real(kind=kreal) :: time
    type(fstr_dynamic), intent(in), optional  :: fstrDYNAMIC
    integer(kind=kint) :: ntot_lyr, coef33, is_33shell, is_33beam
    integer(kind=kint) :: i, j, ndof, mdof, gcomp, gitem, ncomp, nitem, iitem, ecomp, eitem, jitem, nn, mm
    integer(kind=kint) :: idx
    real(kind=kreal), pointer :: tnstrain(:), testrain(:)
    real(kind=kreal), allocatable   ::unode(:)
    character(len=12) :: cnum
    character(len=16), allocatable   :: clyr(:)
    logical :: is_dynamic

    is_dynamic = present(fstrDYNAMIC)

    tnstrain => fstrSOLID%TNSTRAIN
    testrain => fstrSOLID%TESTRAIN

    ntot_lyr   = fstrSOLID%max_lyr
    is_33shell = fstrSOLID%is_33shell
    is_33beam  = fstrSOLID%is_33beam

    mm = hecMESH%n_node
    if( hecMESH%n_elem>hecMESH%n_node ) mm = hecMESH%n_elem

    idx = 1
    if( is_dynamic ) then
      if( fstrDYNAMIC%idx_eqa/=11 .and. istep>0 ) idx = 2
    endif

    ndof = hecMESH%n_dof
    if( ndof==2 ) mdof = 3
    if( ndof==3 ) mdof = 6
    if( ndof==4 ) mdof = 6
    if( ndof==6 ) mdof = 6

    if(is_33shell == 1 .and. fstrSOLID%output_ctrl(4)%outinfo%on(27) )then
      coef33 = 1 + 2*ntot_lyr
    else
      coef33 = 1
    endif

    call hecmw_nullify_result_data( fstrRESULT )
    gcomp = 0
    gitem = 0
    ncomp = 0
    nitem = 0
    ecomp = 0
    eitem = 0

    ! --- COUNT SUM OF ALL NITEM
    ! --- TIME
    gcomp = gcomp + 1
    gitem = gitem + 1
    ! --- DISPLACEMENT
    if( fstrSOLID%output_ctrl(4)%outinfo%on(1) ) then
      if(ndof == 4) then
        ncomp = ncomp + 1
        nitem = nitem + n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(1), 3 )
        ncomp = ncomp + 1
        nitem = nitem + n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(1), 1 )
      else if(ndof == 6) then
        ncomp = ncomp + 1
        nitem = nitem + n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(1), 3 )
      else
        ncomp = ncomp + 1
        nitem = nitem + n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(1), ndof )
      endif
    endif
    ! --- VELOCITY
    if( is_dynamic .and. fstrSOLID%output_ctrl(4)%outinfo%on(15) ) then
      ncomp = ncomp + 1
      nitem = nitem + n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(15), ndof )
    endif
    ! --- ACCELERATION
    if( is_dynamic .and. fstrSOLID%output_ctrl(4)%outinfo%on(16) ) then
      ncomp = ncomp + 1
      nitem = nitem + n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(16), ndof )
    endif
    ! --- TEMPERATURE @node
    if( fstrSOLID%output_ctrl(4)%outinfo%on(17) .and. associated(fstrSOLID%temperature) ) then
     ncomp = ncomp + 1
     nitem = nitem + n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(17), ndof )
    endif
    ! --- ROTATION (6-DOF nodes, or the rotation nodes of 761/781 shells and 641 beams)
    if( fstrSOLID%output_ctrl(4)%outinfo%on(18) ) then
      if(ndof == 6) then
        ncomp = ncomp + 1
        nitem = nitem + n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(18), 3 )
      else
        if( is_33shell == 1 .or. is_33beam == 1 ) then
          ncomp = ncomp + 1
          nitem = nitem + n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(18), ndof )
        endif
      endif
    endif
    ! --- REACTION FORCE
    if( fstrSOLID%output_ctrl(4)%outinfo%on(2) ) then
      ncomp = ncomp + 1
      nitem = nitem + n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(2), ndof )
    endif
    ! --- STRAIN @node
    if( fstrSOLID%output_ctrl(4)%outinfo%on(3) ) then
      ncomp = ncomp + 1*coef33
      nitem = nitem + n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(3), ndof )*coef33
    endif
    ! --- STRESS @node
    if( fstrSOLID%output_ctrl(4)%outinfo%on(4) ) then
      ncomp = ncomp + 1*coef33
      nitem = nitem + n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(4), ndof )*coef33
    endif
    ! --- MISES @node
    if( fstrSOLID%output_ctrl(4)%outinfo%on(5) ) then
      ncomp = ncomp + 1*coef33
      nitem = nitem + n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(5), ndof )*coef33
    endif
    ! --- Principal Stress @node
    if( fstrSOLID%output_ctrl(4)%outinfo%on(19) ) then
      ncomp = ncomp + 1*coef33
      nitem = nitem + n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(19), ndof )*coef33
    endif
    ! --- Principal Strain @node
    if( fstrSOLID%output_ctrl(4)%outinfo%on(21) ) then
      ncomp = ncomp + 1*coef33
      nitem = nitem + n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(21), ndof )*coef33
    endif
    ! --- Principal Stress Vector @node
    if( fstrSOLID%output_ctrl(4)%outinfo%on(23) ) then
      ncomp = ncomp + 3*coef33
      nitem = nitem + 3*n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(23), ndof )*coef33
    endif
    ! --- Principal Strain Vector @node
    if( fstrSOLID%output_ctrl(4)%outinfo%on(25) ) then
      ncomp = ncomp + 3*coef33
      nitem = nitem + 3*n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(25), ndof )*coef33
    endif
    ! --- THERMAL STRAIN @node
    if( fstrSOLID%output_ctrl(4)%outinfo%on(12) .and. associated(tnstrain) ) then
      ncomp = ncomp + 1
      nitem = nitem + n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(12), ndof )
    endif
    ! --- CONTACT NORMAL FORCE @node
    if( fstrSOLID%output_ctrl(4)%outinfo%on(30) .and. associated(fstrSOLID%CONT_NFORCE) ) then
      ncomp = ncomp + 1
      nitem = nitem + n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(30), ndof )
    endif
    ! --- CONTACT FRICTION FORCE @node
    if( fstrSOLID%output_ctrl(4)%outinfo%on(31) .and. associated(fstrSOLID%CONT_FRIC) ) then
      ncomp = ncomp + 1
      nitem = nitem + n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(31), ndof )
    endif
    ! --- CONTACT RELATIVE VELOCITY @node
    if( fstrSOLID%output_ctrl(4)%outinfo%on(32) .and. associated(fstrSOLID%CONT_RELVEL) ) then
      ncomp = ncomp + 1
      nitem = nitem + n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(32), ndof )
    endif
    ! --- CONTACT STATE @node
    if( fstrSOLID%output_ctrl(4)%outinfo%on(33) .and. associated(fstrSOLID%CONT_STATE) ) then
      ncomp = ncomp + 1
      nitem = nitem + n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(33), ndof )
    endif
    ! --- CONTACT NORMAL TRACTION @node
    if( fstrSOLID%output_ctrl(4)%outinfo%on(36) .and. associated(fstrSOLID%CONT_NTRAC) ) then
      ncomp = ncomp + 1
      nitem = nitem + n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(36), ndof )
    endif
    ! --- CONTACT FRICTION TRACTION @node
    if( fstrSOLID%output_ctrl(4)%outinfo%on(37) .and. associated(fstrSOLID%CONT_FTRAC) ) then
      ncomp = ncomp + 1
      nitem = nitem + n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(37), ndof )
    endif
    ! --- NODE ID @node
    if( fstrSOLID%output_ctrl(4)%outinfo%on(38) ) then
      ncomp = ncomp + 1
      nitem = nitem + n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(38), ndof )
    endif
    ! --- DEGREE OF CURE @node
    if( fstrSOLID%output_ctrl(4)%outinfo%on(45) ) then
      ncomp = ncomp + 1
      nitem = nitem + n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(45), ndof )
    endif
    ! --- TEMPERATURE @node
    !if( fstrSOLID%output_ctrl(4)%outinfo%on(41) .and. associated(fstrSOLID%CONT_FTRAC) ) then
    !  ncomp = ncomp + 1
    !  nitem = nitem + n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(41), ndof )
    !endif

    ! --- STRAIN @element
    if( fstrSOLID%output_ctrl(4)%outinfo%on(6) ) then
      ecomp = ecomp + 1
      eitem = eitem + n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(6), ndof )
    endif
    ! --- STRESS @element
    if( fstrSOLID%output_ctrl(4)%outinfo%on(7) ) then
      ecomp = ecomp + 1
      eitem = eitem + n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(7), ndof )
    endif
    ! --- MISES @element
    if( fstrSOLID%output_ctrl(4)%outinfo%on(8) ) then
      ecomp = ecomp + 1
      eitem = eitem + n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(8), ndof )
    endif
    ! --- Principal Stress @element
    if( fstrSOLID%output_ctrl(4)%outinfo%on(20) ) then
      ecomp = ecomp + 1
      eitem = eitem + n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(20), ndof )
    endif
    ! --- Principal Strain @element
    if( fstrSOLID%output_ctrl(4)%outinfo%on(22) ) then
      ecomp = ecomp + 1
      eitem = eitem + n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(22), ndof )
    endif
    ! --- Principal Stress Vector @element
    if( fstrSOLID%output_ctrl(4)%outinfo%on(24) ) then
      ecomp = ecomp + 3
      eitem = eitem + 3*n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(24), ndof )
    endif
    ! --- Principal Strain Vector @element
    if( fstrSOLID%output_ctrl(4)%outinfo%on(26) ) then
      ecomp = ecomp + 3
      eitem = eitem + 3*n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(26), ndof )
    endif
    ! --- PLASTIC STRAIN @element
    if( fstrSOLID%output_ctrl(4)%outinfo%on(43) ) then
      ecomp = ecomp + 1
      eitem = eitem + n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(43), ndof )
    endif
    ! --- MATERIAL @element
    if( fstrSOLID%output_ctrl(4)%outinfo%on(34) ) then
      ecomp = ecomp + 1
      eitem = eitem + n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(34), ndof )
    endif
    ! --- ORIENTATION @element
    if( fstrSOLID%output_ctrl(4)%outinfo%on(42) ) then
      ecomp = ecomp + 3*coef33
      eitem = eitem + 3*n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(42), ndof )*coef33
    endif
    ! --- ELEM ID @element
    if( fstrSOLID%output_ctrl(4)%outinfo%on(39) ) then
      ecomp = ecomp + 1
      eitem = eitem + n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(39), ndof )
    endif
    ! --- SECTION ID @element
    if( fstrSOLID%output_ctrl(4)%outinfo%on(40) ) then
      ecomp = ecomp + 1
      eitem = eitem + n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(40), ndof )
    endif
    ! --- ELEMACT flag @element
    if( fstrSOLID%output_ctrl(4)%outinfo%on(44) ) then
      ecomp = ecomp + 1
      eitem = eitem + n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(44), ndof )
    endif
    ! --- DEGREE OF CURE @element
    if( fstrSOLID%output_ctrl(4)%outinfo%on(46) ) then
      ecomp = ecomp + 1
      eitem = eitem + n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(46), ndof )
    endif

    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    fstrRESULT%ng_component = gcomp
    fstrRESULT%nn_component = ncomp
    fstrRESULT%ne_component = ecomp
    allocate( fstrRESULT%ng_dof(gcomp) )
    allocate( fstrRESULT%global_label(gcomp) )
    allocate( fstrRESULT%global_val_item(gitem) )
    allocate( fstrRESULT%nn_dof(ncomp) )
    allocate( fstrRESULT%node_label(ncomp) )
    allocate( fstrRESULT%node_val_item(nitem*hecMESH%n_node) )
    allocate( fstrRESULT%ne_dof(ecomp) )
    allocate( fstrRESULT%elem_label(ecomp) )
    allocate( fstrRESULT%elem_val_item(eitem*hecMESH%n_elem) )
    ncomp = 0
    iitem = 0
    ecomp = 0
    jitem = 0

    ! --- TIME
    fstrRESULT%ng_dof(1) = 1
    fstrRESULT%global_label(1) = "TOTALTIME"
    fstrRESULT%global_val_item(1) = time

    ! --- DISPLACEMENT
    if (fstrSOLID%output_ctrl(4)%outinfo%on(1) ) then
      if(ndof == 4) then
        ! DISPLACEMENT
        ncomp = ncomp + 1
        nn = n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(1), 3 )
        fstrRESULT%nn_dof(ncomp) = nn
        fstrRESULT%node_label(ncomp) = 'VELOCITY'
        do i = 1, hecMESH%n_node
          do j = 1, 3
            fstrRESULT%node_val_item(nitem*(i-1)+j+iitem) = fstrDYNAMIC%DISP(4*(i-1)+j,idx)
          enddo
        enddo
        iitem = iitem + nn
        ! PRESSURE
        ncomp = ncomp + 1
        nn = n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(1), 1 )
        fstrRESULT%nn_dof(ncomp) = nn
        fstrRESULT%node_label(ncomp) = 'PRESSURE'
        do i = 1, hecMESH%n_node
          fstrRESULT%node_val_item(nitem*(i-1)+1+iitem) = fstrDYNAMIC%DISP(4*i,idx)
        enddo
        iitem = iitem + nn
      else if(ndof == 6) then
        ncomp = ncomp + 1
        nn = n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(1), 3 )
        fstrRESULT%nn_dof(ncomp) = nn
        fstrRESULT%node_label(ncomp) = 'DISPLACEMENT'
        allocate( unode(3*hecMESH%n_node) )
        unode = 0.0d0
        if( is_dynamic ) then
          do i=1, hecMESH%n_node
            unode((i-1)*3+1:(i-1)*3+3) = fstrDYNAMIC%DISP((i-1)*ndof+1:(i-1)*ndof+3, idx)
          enddo
        else
          do i=1, hecMESH%n_node
            unode((i-1)*3+1:(i-1)*3+3) = fstrSOLID%unode((i-1)*ndof+1:(i-1)*ndof+3)
          enddo
        endif
        do i = 1, hecMESH%n_node
          do j = 1, nn
            fstrRESULT%node_val_item(nitem*(i-1)+j+iitem) = unode(nn*(i-1)+j)
          enddo
        enddo
        deallocate( unode )
        iitem = iitem + nn

      else
        ncomp = ncomp + 1
        nn = n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(1), ndof )
        fstrRESULT%nn_dof(ncomp) = nn
        fstrRESULT%node_label(ncomp) = 'DISPLACEMENT'
        allocate( unode(ndof*hecMESH%n_node) )
        unode = 0.0d0
        if( is_dynamic ) then
          unode(:) = fstrDYNAMIC%DISP(:,idx)
        else
          unode(:) = fstrSOLID%unode(:)
        endif
        if(is_33beam == 1)then
          call fstr_reorder_node_beam(hecMESH, unode)
        endif
        if(is_33shell == 1)then
          call fstr_reorder_node_shell(hecMESH, unode)
        endif
        do i = 1, hecMESH%n_node
          do j = 1, nn
            fstrRESULT%node_val_item(nitem*(i-1)+j+iitem) = unode(nn*(i-1)+j)
          enddo
        enddo
        deallocate( unode )
        iitem = iitem + nn
      endif
    endif

    ! --- VELOCITY
    if( is_dynamic .and. fstrSOLID%output_ctrl(4)%outinfo%on(15) ) then
      ncomp = ncomp + 1
      nn = n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(15), ndof )
      fstrRESULT%nn_dof(ncomp) = nn
      fstrRESULT%node_label(ncomp) = 'VELOCITY'
      do i = 1, hecMESH%n_node
        do j = 1, nn
          fstrRESULT%node_val_item(nitem*(i-1)+j+iitem) = fstrDYNAMIC%VEL(nn*(i-1)+j,idx)
        enddo
      enddo
      iitem = iitem + nn
    endif

    ! --- ACCELERATION
    if( is_dynamic .and. fstrSOLID%output_ctrl(4)%outinfo%on(16) ) then
      ncomp = ncomp + 1
      nn = n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(16), ndof )
      fstrRESULT%nn_dof(ncomp) = nn
      fstrRESULT%node_label(ncomp) = 'ACCELERATION'
      do i = 1, hecMESH%n_node
        do j = 1, nn
          fstrRESULT%node_val_item(nitem*(i-1)+j+iitem) = fstrDYNAMIC%ACC(nn*(i-1)+j,idx)
        enddo
      enddo
      iitem = iitem + nn
    endif

    ! --- TEMPERATURE
    if( fstrSOLID%output_ctrl(4)%outinfo%on(17) .and. associated(fstrSOLID%temperature))then
      ncomp = ncomp + 1
      nn = n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(17), ndof )
      fstrRESULT%nn_dof(ncomp) = nn
      fstrRESULT%node_label(ncomp) = 'TEMPERATURE'
      do i = 1, hecMESH%n_node
        do j = 1, nn
          fstrRESULT%node_val_item(nitem*(i-1)+j+iitem) = fstrSOLID%temperature(nn*(i-1)+j)
        enddo
      enddo
      iitem = iitem + nn
    endif

    ! --- ROTATION
    if( fstrSOLID%output_ctrl(4)%outinfo%on(18) ) then

      if(ndof == 6) then
        ncomp = ncomp + 1
        nn = n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(1), 3 )
        fstrRESULT%nn_dof(ncomp) = nn
        fstrRESULT%node_label(ncomp) = 'ROTATION'
        allocate( unode(3*hecMESH%n_node) )
        unode = 0.0d0
        if( is_dynamic ) then
          do i=1, hecMESH%n_node
            unode((i-1)*3+1:(i-1)*3+3) = fstrDYNAMIC%DISP((i-1)*ndof+4:(i-1)*ndof+6, idx)
          enddo
        else
          do i=1, hecMESH%n_node
            unode((i-1)*3+1:(i-1)*3+3) = fstrSOLID%unode((i-1)*ndof+4:(i-1)*ndof+6)
          enddo
        endif
        do i = 1, hecMESH%n_node
          do j = 1, nn
            fstrRESULT%node_val_item(nitem*(i-1)+j+iitem) = unode(nn*(i-1)+j)
          enddo
        enddo
        deallocate( unode )
        iitem = iitem + nn
      else
        if ( is_33shell == 1 .or. is_33beam == 1 ) then
          ncomp = ncomp + 1
          nn = n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(1), ndof )
          fstrRESULT%nn_dof(ncomp) = nn
          fstrRESULT%node_label(ncomp) = 'ROTATION'
          allocate( unode(ndof*hecMESH%n_node) )
          unode = 0.0d0
          if( is_dynamic ) then
            if( is_33shell == 1 ) call fstr_reorder_rot_shell(fstrDYNAMIC%DISP(:,idx), hecMESH, unode)
            if( is_33beam == 1 ) call fstr_reorder_rot_beam(fstrDYNAMIC%DISP(:,idx), hecMESH, unode)
          else
            if( is_33shell == 1 ) call fstr_reorder_rot_shell(fstrSOLID%unode, hecMESH, unode)
            if( is_33beam == 1 ) call fstr_reorder_rot_beam(fstrSOLID%unode, hecMESH, unode)
          endif
          do i = 1, hecMESH%n_node
            do j = 1, nn
              fstrRESULT%node_val_item(nitem*(i-1)+j+iitem) = unode(nn*(i-1)+j)
            enddo
          enddo
          deallocate( unode )
          iitem = iitem + nn
        end if
      end if
    endif

    ! --- REACTION FORCE
    if( fstrSOLID%output_ctrl(4)%outinfo%on(2) ) then
      ncomp = ncomp + 1
      nn = n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(2), ndof )
      fstrRESULT%nn_dof(ncomp) = nn
      fstrRESULT%node_label(ncomp) = 'REACTION_FORCE'
      do i = 1, hecMESH%n_node
        do j = 1, nn
          fstrRESULT%node_val_item(nitem*(i-1)+j+iitem) = fstrSOLID%REACTION(nn*(i-1)+j)
        enddo
      enddo
      iitem = iitem + nn
    endif
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    if(is_33shell == 1 .or. ndof == 6)then
      call fstr_make_result_main( hecMESH, fstrSOLID, fstrRESULT, &
        & fstrSOLID%SHELL, nitem, iitem, ncomp, eitem, jitem, ecomp, "                " )
    else
      call fstr_make_result_main( hecMESH, fstrSOLID, fstrRESULT, &
        & fstrSOLID%SOLID, nitem, iitem, ncomp, eitem, jitem, ecomp, "                " )
    endif

    !laminated shell
    if( associated(fstrSOLID%SHELL) .and. fstrSOLID%output_ctrl(4)%outinfo%on(27) .and. is_33shell == 1 ) then
      allocate(clyr(2*ntot_lyr))
      do i=1,ntot_lyr
        write(cnum,"(i0)")i
        clyr(2*i-1)="_L"//trim(cnum)//"+"
        clyr(2*i  )="_L"//trim(cnum)//"-"
      enddo
      do i=1,ntot_lyr
        call fstr_make_result_main( hecMESH, fstrSOLID, fstrRESULT, &
          & fstrSOLID%SHELL%LAYER(i)%PLUS,  nitem, iitem, ncomp, eitem, jitem, ecomp, clyr(2*i-1) )
        call fstr_make_result_main( hecMESH, fstrSOLID, fstrRESULT, &
          & fstrSOLID%SHELL%LAYER(i)%MINUS, nitem, iitem, ncomp, eitem, jitem, ecomp, clyr(2*i  ) )
      enddo
      deallocate(clyr)
    endif

    ! --- THERMAL STRAIN @node
    if( fstrSOLID%output_ctrl(4)%outinfo%on(12) .and. associated(tnstrain) ) then
      ncomp = ncomp + 1
      nn = n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(12), ndof )
      fstrRESULT%nn_dof(ncomp) = nn
      fstrRESULT%node_label(ncomp) = 'THERMAL_NodalSTRAIN'
      do i = 1, hecMESH%n_node
        do j = 1, nn
          fstrRESULT%node_val_item(nitem*(i-1)+j+iitem) = tnstrain(nn*(i-1)+j)
        enddo
      enddo
      iitem = iitem + nn
    endif

    ! --- CONTACT NORMAL FORCE @node
    if( fstrSOLID%output_ctrl(4)%outinfo%on(30) .and. associated(fstrSOLID%CONT_NFORCE) ) then
      ncomp = ncomp + 1
      nn = n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(30), ndof )
      fstrRESULT%nn_dof(ncomp) = nn
      fstrRESULT%node_label(ncomp) = 'CONTACT_NFORCE'
      do i = 1, hecMESH%n_node
        do j = 1, nn
          fstrRESULT%node_val_item(nitem*(i-1)+j+iitem) = fstrSOLID%CONT_NFORCE(nn*(i-1)+j)
        enddo
      enddo
      iitem = iitem + nn
    endif

    ! --- CONTACT FRICTION FORCE @node
    if( fstrSOLID%output_ctrl(4)%outinfo%on(31) .and. associated(fstrSOLID%CONT_FRIC) ) then
      ncomp = ncomp + 1
      nn = n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(31), ndof )
      fstrRESULT%nn_dof(ncomp) = nn
      fstrRESULT%node_label(ncomp) = 'CONTACT_FRICTION'
      do i = 1, hecMESH%n_node
        do j = 1, nn
          fstrRESULT%node_val_item(nitem*(i-1)+j+iitem) = fstrSOLID%CONT_FRIC(nn*(i-1)+j)
        enddo
      enddo
      iitem = iitem + nn
    endif

    ! --- CONTACT RELATIVE VELOCITY @node
    if( fstrSOLID%output_ctrl(4)%outinfo%on(32) .and. associated(fstrSOLID%CONT_RELVEL) ) then
      ncomp = ncomp + 1
      nn = n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(32), ndof )
      fstrRESULT%nn_dof(ncomp) = nn
      fstrRESULT%node_label(ncomp) = 'CONTACT_RELVEL'
      do i = 1, hecMESH%n_node
        do j = 1, nn
          fstrRESULT%node_val_item(nitem*(i-1)+j+iitem) = fstrSOLID%CONT_RELVEL(nn*(i-1)+j)
        enddo
      enddo
      iitem = iitem + nn
    endif

    ! --- CONTACT STATE @node
    if( fstrSOLID%output_ctrl(4)%outinfo%on(33) .and. associated(fstrSOLID%CONT_STATE) ) then
      ncomp = ncomp + 1
      nn = n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(33), ndof )
      fstrRESULT%nn_dof(ncomp) = nn
      fstrRESULT%node_label(ncomp) = 'CONTACT_STATE'
      do i = 1, hecMESH%n_node
        do j = 1, nn
          fstrRESULT%node_val_item(nitem*(i-1)+j+iitem) = fstrSOLID%CONT_STATE(nn*(i-1)+j)
        enddo
      enddo
      iitem = iitem + nn
    endif

    ! --- CONTACT NORMAL TRACTION @node
    if( fstrSOLID%output_ctrl(4)%outinfo%on(36) .and. associated(fstrSOLID%CONT_NTRAC) ) then
      ncomp = ncomp + 1
      nn = n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(36), ndof )
      fstrRESULT%nn_dof(ncomp) = nn
      fstrRESULT%node_label(ncomp) = 'CONTACT_NTRACTION'
      do i = 1, hecMESH%n_node
        do j = 1, nn
          fstrRESULT%node_val_item(nitem*(i-1)+j+iitem) = fstrSOLID%CONT_NTRAC(nn*(i-1)+j)
        enddo
      enddo
      iitem = iitem + nn
    endif

    ! --- CONTACT FRICTION TRACTION @node
    if( fstrSOLID%output_ctrl(4)%outinfo%on(37) .and. associated(fstrSOLID%CONT_FTRAC) ) then
      ncomp = ncomp + 1
      nn = n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(37), ndof )
      fstrRESULT%nn_dof(ncomp) = nn
      fstrRESULT%node_label(ncomp) = 'CONTACT_FTRACTION'
      do i = 1, hecMESH%n_node
        do j = 1, nn
          fstrRESULT%node_val_item(nitem*(i-1)+j+iitem) = fstrSOLID%CONT_FTRAC(nn*(i-1)+j)
        enddo
      enddo
      iitem = iitem + nn
    endif

    ! --- NODE ID @node
    if( fstrSOLID%output_ctrl(4)%outinfo%on(38) ) then
      ncomp = ncomp + 1
      nn = n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(38), ndof )
      fstrRESULT%nn_dof(ncomp) = nn
      fstrRESULT%node_label(ncomp) = 'NODE_ID'
      do i = 1, hecMESH%n_node
        fstrRESULT%node_val_item(nitem*(i-1)+1+iitem) = hecMESH%global_node_ID(i)
      enddo
      iitem = iitem + nn
    endif

    ! --- DEGREE OF CURE @node
    if( fstrSOLID%output_ctrl(4)%outinfo%on(45) ) then
      ncomp = ncomp + 1
      nn = n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(45), ndof )
      fstrRESULT%nn_dof(ncomp) = nn
      fstrRESULT%node_label(ncomp) = 'NodalCUREDEGREE'
      allocate( unode(hecMESH%n_node) )
      call fstr_nodal_cure_degree( hecMESH, fstrSOLID, unode )
      do i = 1, hecMESH%n_node
        fstrRESULT%node_val_item(nitem*(i-1)+1+iitem) = unode(i)
      enddo
      deallocate( unode )
      iitem = iitem + nn
    endif

    ! --- TEMPERATURE @node
    !if( fstrSOLID%output_ctrl(4)%outinfo%on(41) .and. associated(fstrSOLID%CONT_FTRAC) ) then
    !  ncomp = ncomp + 1
    !  nn = n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(41), ndof )
    !  fstrRESULT%nn_dof(ncomp) = nn
    !  fstrRESULT%node_label(ncomp) = 'TEMPERATURE'
    !  do i = 1, hecMESH%n_node
    !    fstrRESULT%node_val_item(nitem*(i-1)+1+iitem) = fstrSOLID%global_node_ID(i)
    !  enddo
    !  iitem = iitem + nn
    !endif


    ! --- MATERIAL @elem
    if(fstrSOLID%output_ctrl(4)%outinfo%on(34)) then
      ecomp = ecomp + 1
      nn = n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(34), ndof )
      fstrRESULT%ne_dof(ecomp) = nn
      fstrRESULT%elem_label(ecomp) = 'MATERIAL_ID'
      ! hecMESH%section_ID holds the MPC or contact pair index for the pseudo
      ! elements of HEC-MW, not a section ID
      do i = 1, hecMESH%n_elem
        j = hecMESH%section_ID(i)
        if( j >= 1 .and. j <= hecMESH%section%n_sect ) then
          fstrRESULT%elem_val_item(eitem*(i-1)+1+jitem) = hecMESH%section%sect_mat_ID_item(j)
        else
          fstrRESULT%elem_val_item(eitem*(i-1)+1+jitem) = 0.d0
        endif
      enddo
      jitem = jitem + nn
    endif

    ! --- ELEM ID @elem
    if(fstrSOLID%output_ctrl(4)%outinfo%on(39)) then
      ecomp = ecomp + 1
      nn = n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(39), ndof )
      fstrRESULT%ne_dof(ecomp) = nn
      fstrRESULT%elem_label(ecomp) = 'ELEM_ID'
      do i = 1, hecMESH%n_elem
        fstrRESULT%elem_val_item(eitem*(i-1)+1+jitem) = hecMESH%global_elem_ID(i)
      enddo
      jitem = jitem + nn
    endif

    ! --- SECTION ID @elem
    if(fstrSOLID%output_ctrl(4)%outinfo%on(40)) then
      ecomp = ecomp + 1
      nn = n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(40), ndof )
      fstrRESULT%ne_dof(ecomp) = nn
      fstrRESULT%elem_label(ecomp) = 'SECTION_ID'
      do i = 1, hecMESH%n_elem
        fstrRESULT%elem_val_item(eitem*(i-1)+1+jitem) = hecMESH%section_ID(i)
      enddo
      jitem = jitem + nn
    endif

    ! --- ELEMACT flag @element
    if( fstrSOLID%output_ctrl(4)%outinfo%on(44) ) then
      ecomp = ecomp + 1
      nn = n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(44), ndof )
      fstrRESULT%ne_dof(ecomp) = nn
      fstrRESULT%elem_label(ecomp) = 'ELEMACT'
      do i = 1, hecMESH%n_elem
        if( fstrSOLID%elements(i)%elemact_flag /= kELACT_INACTIVE ) then
          fstrRESULT%elem_val_item(eitem*(i-1)+1+jitem) = 1.d0
        else
          fstrRESULT%elem_val_item(eitem*(i-1)+1+jitem) = 0.d0
        end if
      enddo
      jitem = jitem + nn
    endif

    ! --- DEGREE OF CURE @element
    if( fstrSOLID%output_ctrl(4)%outinfo%on(46) ) then
      ecomp = ecomp + 1
      nn = n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(46), ndof )
      fstrRESULT%ne_dof(ecomp) = nn
      fstrRESULT%elem_label(ecomp) = 'ElementalCUREDEGREE'
      do i = 1, hecMESH%n_elem
        fstrRESULT%elem_val_item(eitem*(i-1)+1+jitem) = cure_element_average( fstrSOLID%elements(i) )
      enddo
      jitem = jitem + nn
    endif

    if( present(label_suffix) ) then
      do i = 1, fstrRESULT%nn_component
        fstrRESULT%node_label(i) = trim(fstrRESULT%node_label(i))//trim(label_suffix)
      enddo
      do i = 1, fstrRESULT%ne_component
        fstrRESULT%elem_label(i) = trim(fstrRESULT%elem_label(i))//trim(label_suffix)
      enddo
    endif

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

  subroutine fstr_make_result_main( hecMESH, fstrSOLID, fstrRESULT, RES, nitem, &
      &                              iitem, ncomp, eitem, jitem, ecomp, clyr )
    use m_fstr
    use m_out
    use m_static_lib
    use mMaterial
    use hecmw_util

    implicit none
    type (hecmwST_local_mesh) :: hecMESH
    type (fstr_solid)         :: fstrSOLID
    type (hecmwST_result_data):: fstrRESULT
    type (fstr_solid_physic_val) :: RES

    character(len=16)                :: clyr
    character(len=12)                :: cnum
    integer(kind=kint) :: i, j, k, ndof, nitem, eitem, nn
    integer(kind=kint) :: iitem, ncomp, jitem, ecomp
    integer(kind=kint) :: isect, cdsys_ID, serr
    real(kind=kreal) :: coords(3,3), coordsys(3, 3)
    ndof = hecMESH%n_dof

    ! --- STRAIN @node
    if( fstrSOLID%output_ctrl(4)%outinfo%on(3)) then
      nn = n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(3), ndof )
      ncomp = ncomp + 1
      fstrRESULT%nn_dof(ncomp) = nn
      fstrRESULT%node_label(ncomp) = 'NodalSTRAIN'//trim(clyr)
      do i = 1, hecMESH%n_node
        do j = 1, nn
          fstrRESULT%node_val_item(nitem*(i-1)+j+iitem) = RES%STRAIN(nn*(i-1)+j)
        enddo
      enddo
      iitem = iitem + nn
    endif

    ! --- STRESS @node
    if(fstrSOLID%output_ctrl(4)%outinfo%on(4)) then
      ncomp = ncomp + 1
      nn = n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(4), ndof )
      fstrRESULT%nn_dof(ncomp) = nn
      fstrRESULT%node_label(ncomp) = 'NodalSTRESS'//trim(clyr)
      do i = 1, hecMESH%n_node
        do j = 1, nn
          fstrRESULT%node_val_item(nitem*(i-1)+j+iitem) = RES%STRESS((nn)*(i-1)+j)
        enddo
      enddo
      iitem = iitem + nn
    endif

    ! --- MISES @node
    if(fstrSOLID%output_ctrl(4)%outinfo%on(5)) then
      ncomp = ncomp + 1
      nn = n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(5), ndof )
      fstrRESULT%nn_dof(ncomp) = nn
      fstrRESULT%node_label(ncomp) = 'NodalMISES'//trim(clyr)
      do i = 1, hecMESH%n_node
        fstrRESULT%node_val_item(nitem*(i-1)+1+iitem) = RES%MISES(i)
      enddo
      iitem = iitem + nn
    endif

    ! --- Princ STRESS @node
    if(fstrSOLID%output_ctrl(4)%outinfo%on(19)) then
      ncomp = ncomp + 1
      nn = n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(19), ndof )
      fstrRESULT%nn_dof(ncomp) = nn
      fstrRESULT%node_label(ncomp) = 'NodalPrincipalSTRESS'//trim(clyr)
      do i = 1, hecMESH%n_node
        do j = 1, nn
          fstrRESULT%node_val_item(nitem*(i-1)+j+iitem) = RES%PSTRESS((nn)*(i-1)+j)
        enddo
      enddo
      iitem = iitem + nn
    endif

    ! --- Princ STRESS Vector @node
    if(fstrSOLID%output_ctrl(4)%outinfo%on(23)) then
      do k=1,3
        write(cnum, '(i0)') k
        ncomp = ncomp + 1
        nn = n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(23), ndof )
        fstrRESULT%nn_dof(ncomp) = nn
        fstrRESULT%node_label(ncomp) = 'NodalPrincipalSTRESSVector'//trim(cnum)//trim(clyr)
        do i = 1, hecMESH%n_node
          do j = 1, nn
            fstrRESULT%node_val_item(nitem*(i-1)+j+iitem) = RES%PSTRESS_VECT((nn)*(i-1)+j,k)
          enddo
        enddo
        iitem = iitem + nn
      end do
    endif

    ! --- Princ STRAIN @node
    if( fstrSOLID%output_ctrl(4)%outinfo%on(21)) then
      nn = n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(21), ndof )
      ncomp = ncomp + 1
      fstrRESULT%nn_dof(ncomp) = nn
      fstrRESULT%node_label(ncomp) = 'NodalPrincipalSTRAIN'//trim(clyr)
      do i = 1, hecMESH%n_node
        do j = 1, nn
          fstrRESULT%node_val_item(nitem*(i-1)+j+iitem) = RES%PSTRAIN(nn*(i-1)+j)
        enddo
      enddo
      iitem = iitem + nn
    endif

    ! --- Princ STRAIN Vector @node
    if( fstrSOLID%output_ctrl(4)%outinfo%on(25)) then
      do k=1,3
        write(cnum, '(i0)') k
        nn = n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(25), ndof )
        ncomp = ncomp + 1
        fstrRESULT%nn_dof(ncomp) = nn
        fstrRESULT%node_label(ncomp) = 'NodalPrincipalSTRAINVector'//trim(cnum)//trim(clyr)
        do i = 1, hecMESH%n_node
          do j = 1, nn
            fstrRESULT%node_val_item(nitem*(i-1)+j+iitem) = RES%PSTRAIN_VECT(nn*(i-1)+j,k)
          enddo
        enddo
        iitem = iitem + nn
      enddo
    endif

    ! --- STRAIN @elem
    if( fstrSOLID%output_ctrl(4)%outinfo%on(6)) then
      nn = n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(6), ndof )
      ecomp = ecomp + 1
      fstrRESULT%ne_dof(ecomp) = nn
      fstrRESULT%elem_label(ecomp) = 'ElementalSTRAIN'
      do i = 1, hecMESH%n_elem
        do j = 1, nn
          fstrRESULT%elem_val_item(eitem*(i-1)+j+jitem) = RES%ESTRAIN(nn*(i-1)+j)
        enddo
      enddo
      jitem = jitem + nn
    endif

    ! --- STRESS @elem
    if(fstrSOLID%output_ctrl(4)%outinfo%on(7)) then
      ecomp = ecomp + 1
      nn = n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(7), ndof )
      fstrRESULT%ne_dof(ecomp) = nn
      fstrRESULT%elem_label(ecomp) = 'ElementalSTRESS'
      do i = 1, hecMESH%n_elem
        do j = 1, nn
          fstrRESULT%elem_val_item(eitem*(i-1)+j+jitem) = RES%ESTRESS((nn)*(i-1)+j)
        enddo
      enddo
      jitem = jitem + nn
    endif

    ! --- MISES @elem
    if(fstrSOLID%output_ctrl(4)%outinfo%on(8)) then
      ecomp = ecomp + 1
      nn = n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(8), ndof )
      fstrRESULT%ne_dof(ecomp) = nn
      fstrRESULT%elem_label(ecomp) = 'ElementalMISES'
      do i = 1, hecMESH%n_elem
        fstrRESULT%elem_val_item(eitem*(i-1)+1+jitem) = RES%EMISES(i)
      enddo
      jitem = jitem + nn
    endif

    ! --- Principal_STRESS @element
    if(fstrSOLID%output_ctrl(4)%outinfo%on(20)) then
      ecomp = ecomp + 1
      nn = n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(20), ndof )
      fstrRESULT%ne_dof(ecomp) = nn
      fstrRESULT%elem_label(ecomp) = 'ElementalPrincipalSTRESS'
      do i = 1, hecMESH%n_elem
        do j = 1, nn
          fstrRESULT%elem_val_item(eitem*(i-1)+j+jitem) = RES%EPSTRESS((nn)*(i-1)+j)
        enddo
      enddo
      jitem = jitem + nn
    endif

    ! --- Principal_STRAIN @element
    if(fstrSOLID%output_ctrl(4)%outinfo%on(22)) then
      ecomp = ecomp + 1
      nn = n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(22), ndof )
      fstrRESULT%ne_dof(ecomp) = nn
      fstrRESULT%elem_label(ecomp) = 'ElementalPrincipalSTRAIN'
      do i = 1, hecMESH%n_elem
        do j = 1, nn
          fstrRESULT%elem_val_item(eitem*(i-1)+j+jitem) = RES%EPSTRAIN((nn)*(i-1)+j)
        enddo
      enddo
      jitem = jitem + nn
    endif

    ! --- ELEM PRINC STRESS VECTOR
    if(fstrSOLID%output_ctrl(4)%outinfo%on(24)) then
      do k = 1, 3
        write(cnum,'(i0)')k
        ecomp = ecomp + 1
        nn = n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(24), ndof )
        fstrRESULT%ne_dof(ecomp) = nn
        fstrRESULT%elem_label(ecomp) = 'ElementalPrincipalSTRESSVector'//trim(cnum)
        do i = 1, hecMESH%n_elem
          do j = 1, nn
            fstrRESULT%elem_val_item(eitem*(i-1)+j+jitem) = RES%EPSTRESS_VECT((nn)*(i-1)+j,k)
          enddo
        enddo
        jitem = jitem + nn
      enddo
    endif

    ! --- ELEM PRINC STRAIN VECTOR
    if(fstrSOLID%output_ctrl(4)%outinfo%on(26)) then
      do k = 1, 3
        write(cnum,'(i0)')k
        ecomp = ecomp + 1
        nn = n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(26), ndof )
        fstrRESULT%ne_dof(ecomp) = nn
        fstrRESULT%elem_label(ecomp) = 'ElementalPrincipalSTRAINVector'//trim(cnum)
        do i = 1, hecMESH%n_elem
          do j = 1, nn
            fstrRESULT%elem_val_item(eitem*(i-1)+j+jitem) = RES%EPSTRAIN_VECT((nn)*(i-1)+j,k)
          enddo
        enddo
        jitem = jitem + nn
      enddo
    endif

    ! --- PLSTRAIN @elem
    if(fstrSOLID%output_ctrl(4)%outinfo%on(43)) then
      ecomp = ecomp + 1
      nn = n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(43), ndof )
      fstrRESULT%ne_dof(ecomp) = nn
      fstrRESULT%elem_label(ecomp) = 'ElementalPLSTRAIN'
      do i = 1, hecMESH%n_elem
        if( len_trim(clyr) == 0 ) then
          if( associated(fstrSOLID%elements(i)%shell_layer_gausses) ) then
            RES%EPLSTRAIN(i) = fstrSOLID%EPLSTRAIN(i)
          else
            RES%EPLSTRAIN(i) = getAveragePlstrain(fstrSOLID%elements(i))
          endif
        endif
        fstrRESULT%elem_val_item(eitem*(i-1)+1+jitem) = RES%EPLSTRAIN(i)
      enddo
      jitem = jitem + nn
    endif

    ! --- ORIENTATION @elem
    if(fstrSOLID%output_ctrl(4)%outinfo%on(42)) then
      do i = 1, 3
        write(cnum,'(i0)')i
        ecomp = ecomp + 1
        nn = n_comp_valtype( fstrSOLID%output_ctrl(4)%outinfo%vtype(42), ndof )
        fstrRESULT%ne_dof(ecomp) = nn
        fstrRESULT%elem_label(ecomp) = 'ORIENTATION'//trim(cnum)
      enddo
      ! hecMESH%section_ID holds the MPC or contact pair index for the pseudo
      ! elements of HEC-MW, not a section ID
      do i = 1, hecMESH%n_elem
        isect = hecMESH%section_ID(i)
        if( isect >= 1 .and. isect <= hecMESH%section%n_sect ) then
          cdsys_ID = hecMESH%section%sect_orien_ID(isect)
        else
          cdsys_ID = -1
        endif
        if(cdsys_ID == -1) then
          coordsys(:,:) = 0.0d0
        else
          call get_coordsys(cdsys_ID, hecMESH, fstrSOLID, coords, i)
          call set_localcoordsys( coords, g_LocalCoordSys(cdsys_ID), coordsys(:, :), serr )
        endif
        do j = 1, 3
          do k = 1, 3
            fstrRESULT%elem_val_item(eitem*(i-1)+jitem+nn*(j-1)+k) = coordsys(j,k)
          enddo
        enddo
      enddo
      jitem = jitem + 3*nn
    endif

  end subroutine fstr_make_result_main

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

  subroutine fstr_reorder_rot_shell(disp, hecMESH, rot)
    use m_fstr
    use m_out
    use m_static_lib

    implicit none
    real(kind=kreal), intent(in) :: disp(:)
    type (hecmwST_local_mesh) :: hecMESH
    integer(kind=kint) :: j, itype, is, iE, ic_type, jS, icel
    integer(kind=kint) :: n1, n2
    real(kind=kreal)          :: rot(:)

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
            rot(3*n1-2) = disp(3*n2-2)
            rot(3*n1-1) = disp(3*n2-1)
            rot(3*n1  ) = disp(3*n2  )
            rot(3*n2-2) = disp(3*n2-2)
            rot(3*n2-1) = disp(3*n2-1)
            rot(3*n2  ) = disp(3*n2  )
          enddo
        enddo
      elseif(ic_type == 761)then
        do icel = is, iE
          jS = hecMESH%elem_node_index(icel-1)
          do j = 1, 3
            n1 = hecMESH%elem_node_item(jS+j)
            n2 = hecMESH%elem_node_item(jS+j+3)

            rot(3*n1-2) = disp(3*n2-2)
            rot(3*n1-1) = disp(3*n2-1)
            rot(3*n1  ) = disp(3*n2  )
            rot(3*n2-2) = disp(3*n2-2)
            rot(3*n2-1) = disp(3*n2-1)
            rot(3*n2  ) = disp(3*n2  )
          enddo
        enddo
      endif
    enddo

  end subroutine fstr_reorder_rot_shell

  !> Rotation of 641 beams: nodes 3 and 4 carry the rotations of nodes 1 and 2 as their
  !> displacements. Each pair gets that rotation, as fstr_reorder_rot_shell does for shells.
  subroutine fstr_reorder_rot_beam(disp, hecMESH, rot)
    use m_fstr

    implicit none
    real(kind=kreal), intent(in) :: disp(:)
    type (hecmwST_local_mesh) :: hecMESH
    real(kind=kreal)          :: rot(:)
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
          rot(3*n1-2:3*n1) = disp(3*n2-2:3*n2)
          rot(3*n2-2:3*n2) = disp(3*n2-2:3*n2)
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
    integer(kind=kint) :: ndof, ic, is, jn, slave
    real(kind=kreal) :: dt_use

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
    ! scanned state (FREE right after separation). Limited to the mortar slave nodes that hold a
    ! multiplier (the corner nodes): the midside nodes of a second-order face have no friction
    ! state and take that of their corner nodes after the parallel assembly, and CONT_NFORCE is
    ! also written on master nodes and by the NODE-SURF path. Runs before the parallel
    ! contact-value assembly so that rank-local force and state are compared in the same index
    ! space; the existing max-assembly of CONT_STATE then heals boundary nodes.
    if( associated(fstrSOLID%CONT_STATE) .and. associated(fstrSOLID%CONT_NFORCE) ) then
      do ic = 1, fstrSOLID%n_contacts
        if( fstrSOLID%contacts(ic)%method /= CONTACTS2S ) cycle
        if( .not. associated(fstrSOLID%contacts(ic)%slave_surf) ) cycle
        do is = 1, size(fstrSOLID%contacts(ic)%slave_surf)
          do jn = 1, fstrSOLID%contacts(ic)%slave_surf(is)%n_lam_node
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
      call update_midside_contact_state( hecMESH, fstrSOLID )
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
      call calc_contact_traction( hecMESH, fstrSOLID, fstrSOLID%CONT_NFORCE, fstrSOLID%CONT_NTRAC )
      if( paraContactFlag ) call fstr_setup_parancon_contactvalue(hecMESH,ndof,fstrSOLID%CONT_NTRAC,1)
      updated(6) = .true.
    endif

    ! --- CONTACT FRICTION TRACTION @node
    if( fstrSOLID%output_ctrl(phase)%outinfo%on(37) .and. associated(fstrSOLID%CONT_FTRAC) ) then
      if( paraContactFlag .and. .not. updated(7)) then
        if( .not. updated(1)) call fstr_setup_parancon_contactvalue(hecMESH,ndof,fstrSOLID%CONT_FRIC,1)
      end if
      call calc_contact_traction( hecMESH, fstrSOLID, fstrSOLID%CONT_FRIC, fstrSOLID%CONT_FTRAC )
      if( paraContactFlag ) call fstr_setup_parancon_contactvalue(hecMESH,ndof,fstrSOLID%CONT_FTRAC,1)
      updated(7) = .true.
    endif

  end subroutine

end module m_make_result
