!-------------------------------------------------------------------------------
! Copyright (c) 2026 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
module m_fstr_fe2_input
  use m_fstr
  use mMaterial
  use mEvpPower
  use m_fstr_fe2_micro
  use fstr_setup_util, only: fstr_param_pack
  use fstr_ctrl_util_f
  use m_step, only: stepVisco
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: fstr_setup_MICRO_MODEL, fstr_setup_HOMOGENIZATION, fstr_setup_MICRO_OUTPUT
  public :: fstr_fe2_setup_inputs
  integer, parameter :: line_length=1024
contains
  subroutine fail(message)
    character(*), intent(in) :: message
    write(*,'(a)') 'ERROR FE2 input: '//trim(message)
    call fstr_abort(HECMW_EXIT_INPUT)
  end subroutine

  subroutine require_param(ctrl,key,value)
    integer(kint), intent(in) :: ctrl
    character(*), intent(in) :: key
    character(*), intent(out) :: value
    character(line_length) :: buffer
    integer :: k
    value=''
    buffer=''
    ! F preserves file-name case; the S reader uppercases and pads only NAME_LEN bytes.
    if(fstr_ctrl_get_param_ex(ctrl,key//' ','# ',1,'F',buffer)/=0) call fail('missing '//key)
    k=index(buffer,achar(0))
    if(k>0) buffer(k:)=''
    if(len_trim(buffer)>len(value)) call fail(key//' is too long')
    value=buffer
    if(len_trim(value)==0) call fail('empty '//key)
  end subroutine

  subroutine fstr_setup_MICRO_MODEL(ctrl,P)
    integer(kint) :: ctrl
    type(fstr_param_pack) :: P
    character(HECMW_NAME_LEN) :: name,kind
    character(HECMW_FILENAME_LEN) :: mesh,control,periodic
    integer :: i
    call require_param(ctrl,'NAME',name)
    call require_param(ctrl,'TYPE',kind)
    if(upper(kind)/='GPS_Q4') call fail('MICRO_MODEL only supports TYPE=GPS_Q4')
    call require_param(ctrl,'MESH',mesh)
    call require_param(ctrl,'CONTROL',control)
    call require_param(ctrl,'PERIODIC',periodic)
    do i=1,P%SOLID%fe2%nmodel
      if(upper(P%SOLID%fe2%model_name(i))==upper(name)) call fail('duplicate MICRO_MODEL '//trim(name))
    enddo
    if(.not.allocated(P%SOLID%fe2%model_name)) then
      allocate(P%SOLID%fe2%model_name(0),P%SOLID%fe2%mesh_path(0), &
        P%SOLID%fe2%control_path(0),P%SOLID%fe2%periodic_path(0))
    endif
    P%SOLID%fe2%model_name=[P%SOLID%fe2%model_name,name]
    P%SOLID%fe2%mesh_path=[P%SOLID%fe2%mesh_path,mesh]
    P%SOLID%fe2%control_path=[P%SOLID%fe2%control_path,control]
    P%SOLID%fe2%periodic_path=[P%SOLID%fe2%periodic_path,periodic]
    P%SOLID%fe2%nmodel=P%SOLID%fe2%nmodel+1
  end subroutine

  subroutine fstr_setup_HOMOGENIZATION(ctrl,P)
    integer(kint) :: ctrl
    type(fstr_param_pack) :: P
    character(HECMW_NAME_LEN) :: name,kind,kinematics
    integer :: cid,rc
    cid=P%STATE%cid
    if(cid<1) call fail('HOMOGENIZATION must follow MATERIAL')
    call require_param(ctrl,'TYPE',kind)
    if(upper(kind)/='FE2_EVP') call fail('HOMOGENIZATION only supports TYPE=FE2_EVP')
    call require_param(ctrl,'MODEL',name)
    kinematics='SMALL_STRAIN'
    rc=fstr_ctrl_get_param_ex(ctrl,'KINEMATICS ','# ',0,'S',kinematics)
    if(rc/=0.or.upper(kinematics)/='SMALL_STRAIN') call fail('FE2 requires KINEMATICS=SMALL_STRAIN')
    if(len_trim(P%SOLID%materials(cid)%fe2_model_name)>0) call fail('duplicate HOMOGENIZATION')
    P%SOLID%materials(cid)%fe2_model_name=name
    P%SOLID%materials(cid)%mtype=ELASTIC
    P%SOLID%materials(cid)%nlgeom_flag=INFINITESIMAL
    ! Only initialize the ordinary Gauss container; the FE2 element path supplies its response.
    P%SOLID%materials(cid)%variables(M_YOUNGS)=1.0_kreal
    P%SOLID%materials(cid)%variables(M_POISSON)=0.3_kreal
  end subroutine

  subroutine fstr_setup_MICRO_OUTPUT(ctrl,P)
    integer(kint) :: ctrl
    type(fstr_param_pack) :: P
    integer(kint) :: element,gauss
    integer :: i
    if(fstr_ctrl_get_param_ex(ctrl,'ELEMENT ','# ',1,'I',element)/=0) call fail('MICRO_OUTPUT requires ELEMENT')
    if(fstr_ctrl_get_param_ex(ctrl,'GAUSS ','# ',1,'I',gauss)/=0) call fail('MICRO_OUTPUT requires GAUSS')
    if(element<1.or.gauss<1.or.gauss>8) call fail('invalid MICRO_OUTPUT element or Gauss point')
    if(.not.allocated(P%SOLID%fe2%output_elem)) then
      allocate(P%SOLID%fe2%output_elem(0),P%SOLID%fe2%output_gauss(0))
    endif
    do i=1,size(P%SOLID%fe2%output_elem)
      if(element==P%SOLID%fe2%output_elem(i).and.gauss==P%SOLID%fe2%output_gauss(i)) return
    enddo
    P%SOLID%fe2%output_elem=[P%SOLID%fe2%output_elem,element]
    P%SOLID%fe2%output_gauss=[P%SOLID%fe2%output_gauss,gauss]
  end subroutine

  subroutine fstr_fe2_setup_inputs(mesh,solid,param,filename)
    type(hecmwST_local_mesh), intent(in) :: mesh
    type(fstr_solid), intent(inout) :: solid
    type(fstr_param), intent(in) :: param
    character(*), intent(in) :: filename
    integer :: i,j,cid,sect,im,ierr
    character(512) :: message
    logical :: active,found,ok
    active=.false.
    do cid=1,size(solid%materials)
      if(len_trim(solid%materials(cid)%fe2_model_name)>0) active=.true.
      if(solid%materials(cid)%mtype==EVP_POWER) then
        active=.true.
        call evp_validate(solid%materials(cid)%evp,ok)
        if(.not.ok) call fail('invalid EVP_POWER_LAW parameters')
        if(solid%materials(cid)%nlgeom_flag/=INFINITESIMAL) call fail('EVP_POWER_LAW requires small strain')
      endif
    enddo
    if(.not.active.and.solid%fe2%nmodel==0) then
      if(allocated(solid%fe2%output_elem)) call fail('MICRO_OUTPUT requires an FE2 material')
      return
    endif
    if(param%solution_type/=kstSTATIC.or..not.param%nlgeom) call fail('FE2/EVP requires SOLUTION TYPE=NLSTATIC')
    if(param%nlsolver_method/=knsmNEWTON) call fail('FE2/EVP requires Newton iterations')
    if(solid%TEMP_ngrp_tot>0.or.solid%TEMP_irres>0) call fail('FE2/EVP thermal loads are unsupported')
    if(solid%elemact%ELEMACT_egrp_tot>0) call fail('FE2/EVP element activation is unsupported')
    do i=1,solid%nstep_tot
      if(solid%step_ctrl(i)%solution/=stepVisco) call fail('FE2/EVP requires STEP TYPE=VISCO (physical time)')
    enddo
    do i=1,mesh%n_elem
      if(hecmw_is_etype_patch(mesh%elem_type(i)).or.hecmw_is_etype_link(mesh%elem_type(i))) cycle
      sect=mesh%section_ID(i)
      if(sect<1) cycle
      cid=mesh%section%sect_mat_ID_item(mesh%section%sect_mat_ID_index(sect-1)+1)
      if(len_trim(solid%materials(cid)%fe2_model_name)==0.and.solid%materials(cid)%mtype/=EVP_POWER) cycle
      if(mesh%elem_type(i)/=351.and.mesh%elem_type(i)/=361) &
        call fail('FE2/EVP supports only 351 or 361 with FORM361=FI')
      if(mesh%elem_type(i)==361) then
        if(solid%sections(sect)%elemopt361/=kel361FI) call fail('FE2/EVP supports only 361 with FORM361=FI')
      endif
      if(solid%materials(cid)%nlgeom_flag/=INFINITESIMAL) call fail('FE2/EVP supports only small strain')
    enddo
    do cid=1,size(solid%materials)
      if(len_trim(solid%materials(cid)%fe2_model_name)==0) cycle
      found=.false.
      do im=1,solid%fe2%nmodel
        if(upper(solid%materials(cid)%fe2_model_name)==upper(solid%fe2%model_name(im))) then
          found=.true.
          solid%materials(cid)%fe2_model_name=solid%fe2%model_name(im)
        endif
      enddo
      if(.not.found) call fail('undefined micro model '//trim(solid%materials(cid)%fe2_model_name))
    enddo
    allocate(solid%fe2%model(solid%fe2%nmodel))
    do im=1,solid%fe2%nmodel
      solid%fe2%mesh_path(im)=resolve(filename,solid%fe2%mesh_path(im))
      solid%fe2%control_path(im)=resolve(filename,solid%fe2%control_path(im))
      solid%fe2%periodic_path(im)=resolve(filename,solid%fe2%periodic_path(im))
      call read_micro(solid%fe2%mesh_path(im),solid%fe2%control_path(im), &
        solid%fe2%periodic_path(im),solid%fe2%model(im))
      call fe2_micro_init(solid%fe2%model(im),ierr,message)
      if(ierr/=0) call fail(trim(solid%fe2%model_name(im))//': '//trim(message))
    enddo
  end subroutine

  function resolve(parent,child) result(path)
    character(*),intent(in) :: parent,child
    character(HECMW_FILENAME_LEN) :: path
    integer :: k
    path=child
    if(len_trim(child)==0) return
    if(child(1:1)=='/') return
    k=index(trim(parent),'/',back=.true.)
    if(k>0) then
      if(k+len_trim(child)>len(path)) call fail('path too long')
      path=parent(:k)//trim(child)
    endif
  end function

  function upper(value) result(out)
    character(*),intent(in) :: value
    character(len(value)) :: out
    integer :: i,k
    out=value
    do i=1,len(value)
      k=iachar(value(i:i))
      if(k>=iachar('a').and.k<=iachar('z')) out(i:i)=achar(k-32)
    enddo
  end function

  subroutine read_lines(path,lines)
    character(*),intent(in) :: path
    character(line_length),allocatable,intent(out) :: lines(:)
    character(line_length) :: line
    integer :: unit,ios,n,i,k
    open(newunit=unit,file=trim(path),status='old',action='read',iostat=ios)
    if(ios/=0) call fail('cannot open '//trim(path))
    n=0
    do
      read(unit,'(a)',iostat=ios) line
      if(ios<0) exit
      if(ios/=0) call fail('cannot read '//trim(path))
      if(len_trim(line)==line_length) call fail('line too long in '//trim(path))
      n=n+1
    enddo
    rewind(unit)
    allocate(lines(n))
    do i=1,n
      read(unit,'(a)',iostat=ios) line
      k=index(line,'#')
      if(k>0) line(k:)=''
      line=adjustl(line)
      if(line(1:2)=='!!') line=''
      lines(i)=line
    enddo
    close(unit)
  end subroutine

  function header(line) result(name)
    character(*),intent(in) :: line
    character(64) :: name
    integer :: k
    k=index(line,',')
    if(k==0) k=len_trim(line)+1
    name=upper(trim(line(:k-1)))
  end function

  function field(line,key) result(value)
    character(*),intent(in) :: line,key
    character(HECMW_NAME_LEN) :: value
    character(line_length) :: token
    integer :: i,j,k
    value=''
    i=index(line,',')+1
    if(i==1) return
    do while(i<=len_trim(line))
      j=index(line(i:),',')
      if(j==0) then
        j=len_trim(line)+1
      else
        j=i+j-1
      endif
      token=adjustl(line(i:j-1))
      k=index(token,'=')
      if(k>0) then
        if(upper(trim(token(:k-1)))==key) then
          if(len_trim(token(k+1:))>len(value)) call fail('identifier too long')
          value=adjustl(token(k+1:))
          return
        endif
      endif
      i=j+1
    enddo
  end function

  subroutine check_header(line,allowed)
    character(*),intent(in) :: line,allowed
    character(line_length) :: token
    integer :: i,j,k
    i=index(line,',')+1
    if(i==1) return
    do while(i<=len_trim(line))
      j=index(line(i:),',')
      if(j==0) then
        j=len_trim(line)+1
      else
        j=i+j-1
      endif
      token=upper(adjustl(line(i:j-1)))
      k=index(token,'=')
      if(k>0) token=trim(token(:k-1))
      if(index(allowed,'|'//trim(token)//'|')==0) call fail('unsupported micro option '//trim(token))
      i=j+1
    enddo
  end subroutine

  integer function int_value(token)
    character(*),intent(in) :: token
    integer :: ios
    read(token,*,iostat=ios) int_value
    if(ios/=0) call fail('invalid integer '//trim(token))
  end function

  real(kreal) function real_value(token)
    character(*),intent(in) :: token
    integer :: ios
    read(token,*,iostat=ios) real_value
    if(ios/=0) call fail('invalid real '//trim(token))
    if(.not.ieee_is_finite(real_value)) call fail('nonfinite real '//trim(token))
  end function

  subroutine columns(line,tokens,n)
    character(*),intent(in) :: line
    character(256),intent(out) :: tokens(:)
    integer,intent(out) :: n
    integer :: i,j
    tokens=''
    i=1
    n=0
    do
      j=index(line(i:),',')
      if(j==0) then
        j=len_trim(line)+1
      else
        j=i+j-1
      endif
      n=n+1
      if(n>size(tokens)) call fail('too many columns: '//trim(line))
      tokens(n)=adjustl(line(i:j-1))
      if(len_trim(tokens(n))==0) call fail('empty column: '//trim(line))
      i=j+1
      if(j>len_trim(line)) exit
    enddo
  end subroutine

  integer function id_index(ids,id) result(idx)
    integer,intent(in) :: ids(:),id
    integer :: i
    idx=0
    do i=1,size(ids)
      if(ids(i)==id) then
        idx=i
        return
      endif
    enddo
  end function

  subroutine read_materials(path,model,names)
    character(*),intent(in) :: path
    type(fe2_micro_model),intent(inout) :: model
    character(HECMW_NAME_LEN),allocatable,intent(out) :: names(:)
    character(line_length),allocatable :: lines(:)
    character(64) :: mode
    character(256) :: tokens(9)
    character(HECMW_NAME_LEN) :: name
    integer :: i,n,cid,count,j
    logical,allocatable :: has_elastic(:),has_evp(:)
    logical :: ok, orthotropic
    real(kind=kreal) :: stiffness(6,6)
    call read_lines(path,lines)
    count=0
    do i=1,size(lines)
      if(header(lines(i))=='!MATERIAL') count=count+1
    enddo
    if(count<1) call fail('no micro materials in '//trim(path))
    allocate(model%material(count),names(count),has_elastic(count),has_evp(count))
    names='';has_elastic=.false.;has_evp=.false.;cid=0;mode='';orthotropic=.false.
    do i=1,size(lines)
      if(len_trim(lines(i))==0) cycle
      if(lines(i)(1:1)=='!') then
        if(mode=='!ELASTIC'.or.mode=='!EVP_POWER_LAW') call fail('missing material data in '//trim(path))
        mode=header(lines(i))
        select case(mode)
        case('!MATERIAL')
          call check_header(lines(i),'|NAME|')
          cid=cid+1
          name=field(lines(i),'NAME')
          if(len_trim(name)==0) call fail('micro MATERIAL missing NAME')
          do j=1,cid-1
            if(upper(names(j))==upper(name)) call fail('duplicate micro material '//trim(name))
          enddo
          names(cid)=name
        case('!ELASTIC')
          call check_header(lines(i),'|TYPE|INFINITESIMAL|')
          if(cid<1) call fail('micro ELASTIC before MATERIAL')
          if(has_elastic(cid)) call fail('duplicate micro ELASTIC')
          name=field(lines(i),'TYPE')
          orthotropic=upper(name)=='ORTHOTROPIC'
          if(len_trim(name)>0.and.upper(name)/='ISOTROPIC'.and..not.orthotropic) &
            call fail('micro ELASTIC TYPE must be ISOTROPIC or ORTHOTROPIC')
          if(orthotropic.and..not.allocated(model%orthotropic)) then
            allocate(model%orthotropic(9,count))
            model%orthotropic=0.0_kreal
          endif
          name=field(lines(i),'DEPENDENCIES')
          if(len_trim(name)>0) call fail('temperature dependent micro ELASTIC is unsupported')
        case('!EVP_POWER_LAW')
          call check_header(lines(i),'|')
          if(cid<1) call fail('micro EVP_POWER_LAW before MATERIAL')
          if(has_evp(cid)) call fail('duplicate micro EVP_POWER_LAW')
        case('!END')
          exit
        case default
          call fail('unsupported micro material card '//trim(mode))
        end select
      else
        call columns(lines(i),tokens,n)
        select case(mode)
        case('!ELASTIC')
          if(orthotropic) then
            if(n/=9) call fail('micro orthotropic ELASTIC needs E1,E2,E3,nu12,nu13,nu23,G12,G13,G23')
            do j=1,9
              model%orthotropic(j,cid)=real_value(tokens(j))
            enddo
            call fe2_orthotropic_elastic(model%orthotropic(:,cid),stiffness,ok)
            if(.not.ok) call fail('invalid micro orthotropic elastic material '//trim(names(cid)))
          else
            if(n/=2) call fail('micro ELASTIC needs E,nu')
            model%material(cid)%E=real_value(tokens(1));model%material(cid)%nu=real_value(tokens(2))
          endif
          has_elastic(cid)=.true.
        case('!EVP_POWER_LAW')
          if(n/=5) call fail('micro EVP_POWER_LAW needs rate,n,a,b,c')
          model%material(cid)%rate=real_value(tokens(1));model%material(cid)%exponent=real_value(tokens(2))
          model%material(cid)%a=real_value(tokens(3));model%material(cid)%b=real_value(tokens(4))
          model%material(cid)%c=real_value(tokens(5))
          has_evp(cid)=.true.
        case default
          call fail('unexpected micro material data: '//trim(lines(i)))
        end select
        mode=''
      endif
    enddo
    if(mode=='!ELASTIC'.or.mode=='!EVP_POWER_LAW') call fail('missing micro material data')
    do cid=1,count
      if(.not.has_elastic(cid)) call fail('micro material missing ELASTIC '//trim(names(cid)))
      if(.not.has_evp(cid)) model%material(cid)%rate=0.0_kreal
      orthotropic=.false.
      if(allocated(model%orthotropic)) orthotropic=any(model%orthotropic(:,cid)/=0.0_kreal)
      if(orthotropic) then
        if(has_evp(cid)) call fail('micro ORTHOTROPIC material cannot use EVP_POWER_LAW')
        call fe2_orthotropic_elastic(model%orthotropic(:,cid),stiffness,ok)
      else
        call evp_validate(model%material(cid),ok)
      endif
      if(.not.ok) call fail('invalid micro material '//trim(names(cid)))
    enddo
  end subroutine

  subroutine read_micro(meshpath,controlpath,periodicpath,model)
    character(*),intent(in) :: meshpath,controlpath,periodicpath
    type(fe2_micro_model),intent(inout) :: model
    character(line_length),allocatable :: lines(:)
    character(HECMW_NAME_LEN),allocatable :: names(:),groups(:),section_group(:),section_material(:)
    character(HECMW_NAME_LEN) :: group,name,kind
    character(64) :: mode
    character(256) :: tokens(8)
    integer,allocatable :: ids(:),eids(:)
    integer :: i,j,k,n,nn,ne,ns,ip,inode,ie,is,id,phase
    call read_materials(controlpath,model,names)
    call read_lines(meshpath,lines)
    nn=0;ne=0;ns=0;mode=''
    do i=1,size(lines)
      if(len_trim(lines(i))==0) cycle
      if(lines(i)(1:1)=='!') then
        mode=header(lines(i))
        if(mode=='!SECTION') ns=ns+1
      else
        if(mode=='!NODE') nn=nn+1
        if(mode=='!ELEMENT') ne=ne+1
      endif
    enddo
    if(nn<4.or.ne<1.or.ns<1) call fail('micro mesh needs nodes, elements and sections')
    allocate(model%coord(2,nn),model%conn(4,ne),model%phase(ne),ids(nn),eids(ne),groups(ne), &
      section_group(ns),section_material(ns))
    ids=0;eids=0;inode=0;ie=0;is=0;mode=''
    do i=1,size(lines)
      if(len_trim(lines(i))==0) cycle
      if(lines(i)(1:1)=='!') then
        mode=header(lines(i))
        select case(mode)
        case('!HEADER','!NODE')
          call check_header(lines(i),'|')
        case('!ELEMENT')
          call check_header(lines(i),'|TYPE|EGRP|')
          kind=field(lines(i),'TYPE')
          if(kind/='241') call fail('micro ELEMENT requires TYPE=241 (GPS interpretation)')
          group=field(lines(i),'EGRP')
          if(len_trim(group)==0) call fail('micro ELEMENT requires EGRP')
        case('!SECTION')
          call check_header(lines(i),'|TYPE|EGRP|MATERIAL|')
          is=is+1
          kind=field(lines(i),'TYPE')
          if(upper(kind)/='SOLID') call fail('micro SECTION requires TYPE=SOLID')
          section_group(is)=field(lines(i),'EGRP')
          section_material(is)=field(lines(i),'MATERIAL')
          if(len_trim(section_group(is))==0.or.len_trim(section_material(is))==0) &
            call fail('micro SECTION needs EGRP and MATERIAL')
          do j=1,is-1
            if(upper(section_group(j))==upper(section_group(is))) call fail('duplicate micro section group')
          enddo
        case('!END')
          exit
        case default
          call fail('unsupported micro mesh card '//trim(mode))
        end select
      else
        if(mode=='!HEADER') cycle
        call columns(lines(i),tokens,n)
        select case(mode)
        case('!NODE')
          if(n/=3.and.n/=4) call fail('micro NODE needs id,x,y[,z=0]')
          inode=inode+1
          id=int_value(tokens(1))
          if(id<1.or.id_index(ids(:inode-1),id)/=0) call fail('invalid/duplicate micro node id')
          ids(inode)=id
          model%coord(:,inode)=[real_value(tokens(2)),real_value(tokens(3))]
          if(n==4) then
            if(real_value(tokens(4))/=0.0_kreal) call fail('GPS micro mesh must lie in local z=0 plane')
          endif
        case('!ELEMENT')
          if(n/=5) call fail('micro ELEMENT needs id,n1,n2,n3,n4')
          ie=ie+1;id=int_value(tokens(1))
          if(id<1.or.id_index(eids(:ie-1),id)/=0) call fail('invalid/duplicate micro element id')
          eids(ie)=id
          do j=1,4
            model%conn(j,ie)=int_value(tokens(j+1))
          enddo
          groups(ie)=group
        case('!SECTION')
          if(n/=1) call fail('micro SECTION accepts only unit thickness')
          if(real_value(tokens(1))/=1.0_kreal) call fail('micro SECTION requires unit thickness')
          mode=''
        case default
          call fail('unexpected micro mesh data: '//trim(lines(i)))
        end select
      endif
    enddo
    if(inode/=nn.or.ie/=ne.or.is/=ns) call fail('data after micro END is unsupported')
    model%element_id=eids
    do is=1,ns
      if(.not.any(upper_array(groups)==upper(section_group(is)))) call fail('micro SECTION references unknown EGRP')
    enddo
    do ie=1,ne
      do j=1,4
        id=id_index(ids,model%conn(j,ie))
        if(id==0) call fail('micro element references unknown node')
        model%conn(j,ie)=id
      enddo
      phase=0
      do is=1,ns
        if(upper(groups(ie))/=upper(section_group(is))) cycle
        do j=1,size(names)
          if(upper(names(j))==upper(section_material(is))) phase=j
        enddo
        if(phase==0) call fail('micro SECTION references unknown material')
      enddo
      if(phase==0) call fail('micro element group has no SECTION')
      model%phase(ie)=phase
    enddo
    deallocate(lines)
    call read_lines(periodicpath,lines)
    n=0;mode=''
    do i=1,size(lines)
      if(len_trim(lines(i))==0) cycle
      if(lines(i)(1:1)=='!') then
        mode=header(lines(i))
        call check_header(lines(i),'|')
      else if(mode=='!PAIR') then
        n=n+1
      endif
    enddo
    if(n<1) call fail('periodic file needs PAIR records')
    allocate(model%pairs(2,n))
    ip=0;model%anchor=0;mode=''
    do i=1,size(lines)
      if(len_trim(lines(i))==0) cycle
      if(lines(i)(1:1)=='!') then
        mode=header(lines(i))
        if(mode=='!END') exit
        if(mode/='!PAIR'.and.mode/='!ANCHOR') call fail('unsupported periodic card '//trim(mode))
      else
        call columns(lines(i),tokens,n)
        select case(mode)
        case('!PAIR')
          if(n/=2) call fail('PAIR needs two node ids')
          ip=ip+1
          do j=1,2
            id=id_index(ids,int_value(tokens(j)))
            if(id==0) call fail('PAIR references unknown node')
            model%pairs(j,ip)=id
          enddo
        case('!ANCHOR')
          if(n/=1.or.model%anchor/=0) call fail('one ANCHOR node required')
          model%anchor=id_index(ids,int_value(tokens(1)))
          if(model%anchor==0) call fail('ANCHOR references unknown node')
          mode=''
        case default
          call fail('unexpected periodic data')
        end select
      endif
    enddo
    if(model%anchor==0) call fail('periodic file missing ANCHOR')
    if(ip/=size(model%pairs,2)) call fail('data after periodic END is unsupported')
  end subroutine

  function upper_array(values) result(out)
    character(*),intent(in) :: values(:)
    character(len(values)),allocatable :: out(:)
    integer :: i
    allocate(out(size(values)))
    do i=1,size(values)
      out(i)=upper(values(i))
    enddo
  end function
end module m_fstr_fe2_input
