!-------------------------------------------------------------------------------
! Copyright (c) 2026 FrontISTR Commons
! This software is released under the MIT License, see License.txt
!-------------------------------------------------------------------------------
!> Small-strain FE2 constitutive integration for the existing static/contact drivers.
!> Micro evaluations happen outside the OpenMP element loops.  Their irreversible
!> state is immutable until the complete macro/contact increment is accepted.
module m_fstr_fe2
  use m_fstr
  use elementInfo
  use m_utilities, only: transformation
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: fstr_fe2_prepare, fstr_fe2_evaluate, fstr_fe2_element, fstr_fe2_is_element
  public :: fstr_fe2_commit, fstr_fe2_rollback, fstr_fe2_failed, fstr_fe2_has_rate_material
  public :: fstr_fe2_output

contains

  logical function fstr_fe2_has_rate_material(solid) result(has)
    type(fstr_solid), intent(in) :: solid
    integer :: i
    has=solid%fe2%enabled
    if (.not.associated(solid%materials)) return
    do i=1,size(solid%materials)
      if (solid%materials(i)%mtype==EVP_POWER) has=.true.
    enddo
  end function

  logical function fstr_fe2_is_element(solid,element) result(is_fe2)
    type(fstr_solid), intent(in) :: solid
    integer, intent(in) :: element
    is_fe2=.false.
    if (.not.solid%fe2%prepared) return
    if (.not.allocated(solid%fe2%lookup)) return
    is_fe2=solid%fe2%lookup(1,element)>0
  end function

  subroutine fe2_input_error(message)
    character(len=*), intent(in) :: message
    write(*,'(a)') 'FE2 input error: '//trim(message)
    call fstr_abort(HECMW_EXIT_INPUT)
  end subroutine

  subroutine fstr_fe2_prepare(mesh,solid,param)
    type(hecmwST_local_mesh), intent(inout) :: mesh
    type(fstr_solid), intent(inout) :: solid
    type(fstr_param), intent(in) :: param
    integer :: i,j,k,m,np,isect,cdsys,serr,nbase,node,found,etype,nn,ng
    integer, allocatable :: models(:)
    logical, allocatable :: owner(:)
    real(kind=kreal) :: coords(3,3),rot(3,3),te(6,6),x(3,8),b(6,24),weight
    real(kind=kreal) :: memory_mb
    if (solid%fe2%prepared) return
    allocate(models(mesh%n_elem),owner(mesh%n_elem))
    models=0; owner=.false.; np=0
    do i=1,mesh%ne_internal
      owner(mesh%elem_internal_list(i))=.true.
    enddo
    do i=1,mesh%n_elem
      if (hecmw_is_etype_patch(mesh%elem_type(i))) cycle
      if (hecmw_is_etype_link(mesh%elem_type(i))) cycle
      if (.not.associated(solid%elements(i)%gausses)) cycle
      if (size(solid%elements(i)%gausses)==0) cycle
      if (len_trim(solid%elements(i)%gausses(1)%pMaterial%fe2_model_name)==0) cycle
      m=0
      do j=1,solid%fe2%nmodel
        if (same_name(solid%elements(i)%gausses(1)%pMaterial%fe2_model_name,solid%fe2%model_name(j))) m=j
      enddo
      if (m==0) call fe2_input_error('unknown micro model on macro material')
      etype=solid%elements(i)%etype
      if (etype/=351 .and. etype/=361) call fe2_input_error('only macro elements 351 and 361 are supported')
      isect=mesh%section_ID(i)
      if (etype==361) then
        if (solid%sections(isect)%elemopt361/=kel361FI) call fe2_input_error('361 requires full integration')
      endif
      if (solid%elements(i)%gausses(1)%pMaterial%nlgeom_flag/=INFINITESIMAL) &
        call fe2_input_error('finite-strain FE2 is not supported')
      ng=NumOfQuadPoints(etype)
      if (size(solid%elements(i)%gausses)/=ng) call fe2_input_error('unexpected macro quadrature point count')
      models(i)=m; np=np+ng
    enddo
    solid%fe2%enabled=(solid%fe2%nmodel>0)
    if (.not.solid%fe2%enabled) return
    if (mesh%n_dof/=3) call fe2_input_error('FE2 requires three macro displacement degrees of freedom')
    if (param%solution_type/=kstSTATIC .or. .not.param%nlgeom) &
      call fe2_input_error('FE2 requires nonlinear static analysis')
    if (param%nlsolver_method/=knsmNEWTON) call fe2_input_error('FE2 requires Newton iteration')
    if (solid%TEMP_ngrp_tot>0 .or. solid%TEMP_irres>0) call fe2_input_error('thermal FE2 is not supported')
    if (solid%elemact%ELEMACT_egrp_tot>0) call fe2_input_error('FE2 element activation is not supported')
    do i=1,solid%nstep_tot
      if (solid%step_ctrl(i)%solution/=stepVisco) call fe2_input_error('FE2 requires !STEP, TYPE=VISCO')
    enddo
    if (solid%restart_nout/=0 .and. param%restart_version<5) &
      call fe2_input_error('FE2 restart requires VERSION=5 or later')
    allocate(solid%fe2%lookup(8,mesh%n_elem),solid%fe2%point(np))
    solid%fe2%lookup=0; k=0; memory_mb=0.d0
    do i=1,mesh%n_elem
      m=models(i)
      if (m==0) cycle
      etype=solid%elements(i)%etype
      nn=getNumberOfNodes(etype); ng=NumOfQuadPoints(etype)
      rot=0.d0
      do j=1,3
        rot(j,j)=1.d0
      enddo
      isect=mesh%section_ID(i); cdsys=mesh%section%sect_orien_ID(isect)
      if (cdsys>0) then
        call get_coordsys(cdsys,mesh,solid,coords,i)
        call set_localcoordsys(coords,g_LocalCoordSys(cdsys),rot,serr)
        if (serr/=0 .or. .not.all(ieee_is_finite(rot))) call fe2_input_error('invalid material orientation')
      endif
      call transformation(rot,te)
      nbase=mesh%elem_node_index(i-1)
      do j=1,nn
        node=mesh%elem_node_item(nbase+j)
        x(:,j)=mesh%node(3*node-2:3*node)
      enddo
      do j=1,ng
        call macro_b(etype,x(:,1:nn),j,b(:,1:3*nn),weight)
        if (.not.ieee_is_finite(weight) .or. weight<=0.d0) call fe2_input_error('nonpositive macro Jacobian')
        k=k+1; solid%fe2%lookup(j,i)=k
        solid%fe2%point(k)%model=m
        solid%fe2%point(k)%element=i
        solid%fe2%point(k)%gauss=j
        solid%fe2%point(k)%global_element=mesh%global_elem_ID(i)
        solid%fe2%point(k)%owner=owner(i)
        solid%fe2%point(k)%transform=te
        call fe2_micro_state_init(solid%fe2%model(m),solid%fe2%point(k)%committed,fields=.false.,compact=.true.)
        solid%fe2%point(k)%trial=solid%fe2%point(k)%committed
        memory_mb=memory_mb+(16.d0*(8.d0*size(solid%fe2%point(k)%committed%p) &
          +size(solid%fe2%point(k)%committed%z))+storage_size(solid%fe2%point(k))/8)/1048576.d0
      enddo
    enddo
    if (allocated(solid%fe2%output_elem)) then
      do i=1,size(solid%fe2%output_elem)
        found=0
        do j=1,np
          if (.not.solid%fe2%point(j)%owner) cycle
          if (solid%fe2%point(j)%global_element/=solid%fe2%output_elem(i)) cycle
          if (solid%fe2%point(j)%gauss==solid%fe2%output_gauss(i)) found=found+1
        enddo
        call hecmw_allreduce_I1(mesh,found,HECMW_SUM)
        if (found/=1) call fe2_input_error('MICRO_OUTPUT must identify an owned FE2 integration point')
      enddo
    endif
    solid%fe2%prepared=.true.
    write(IMSG,'(a,i0,a,i0,a,f12.3,a)') 'FE2 rank ',mesh%my_rank,': ',np, &
      ' local points; estimated state memory ',memory_mb,' MiB (including trial/ghost states)'
  end subroutine

  logical function same_name(a,b) result(same)
    character(len=*), intent(in) :: a,b
    integer :: i,ca,cb
    same=.false.
    if (len_trim(a)/=len_trim(b)) return
    do i=1,len_trim(a)
      ca=iachar(a(i:i)); cb=iachar(b(i:i))
      if (ca>=97 .and. ca<=122) ca=ca-32
      if (cb>=97 .and. cb<=122) cb=cb-32
      if (ca/=cb) return
    enddo
    same=.true.
  end function

  subroutine macro_b(etype,x,g,b,weight)
    integer, intent(in) :: etype,g
    real(kind=kreal), intent(in) :: x(:,:)
    real(kind=kreal), intent(out) :: b(6,3*size(x,2)),weight
    real(kind=kreal) :: xi(3),deriv(size(x,2),3),det
    integer :: j
    call getQuadPoint(etype,g,xi)
    call getGlobalDeriv(etype,size(x,2),xi,x,det,deriv)
    weight=det*getWeight(etype,g)
    b=0.d0
    do j=1,size(x,2)
      b(1,3*j-2)=deriv(j,1); b(2,3*j-1)=deriv(j,2); b(3,3*j)=deriv(j,3)
      b(4,3*j-2)=deriv(j,2); b(4,3*j-1)=deriv(j,1)
      b(5,3*j-1)=deriv(j,3); b(5,3*j)=deriv(j,2)
      b(6,3*j-2)=deriv(j,3); b(6,3*j)=deriv(j,1)
    enddo
  end subroutine

  subroutine fstr_fe2_evaluate(mesh,solid,time,dt)
    type(hecmwST_local_mesh), intent(in) :: mesh
    type(fstr_solid), intent(inout) :: solid
    real(kind=kreal), intent(in) :: time,dt
    integer :: i,j,g,k,m,base,node,ierr,q,etype,nn,ng
    real(kind=kreal) :: x(3,8),u(24),b(6,24),weight,e(6),el(6),sig(6),c(6,6)
    if (.not.solid%fe2%prepared) return
    solid%fe2%error=0; solid%fe2%error_point=0
    do i=1,mesh%n_elem
      if (.not.fstr_fe2_is_element(solid,i)) cycle
      etype=solid%elements(i)%etype
      nn=getNumberOfNodes(etype); ng=NumOfQuadPoints(etype)
      base=mesh%elem_node_index(i-1)
      do j=1,nn
        node=mesh%elem_node_item(base+j)
        x(:,j)=mesh%node(3*node-2:3*node)
        u(3*j-2:3*j)=solid%unode(3*node-2:3*node)+solid%dunode(3*node-2:3*node)
      enddo
      do g=1,ng
        k=solid%fe2%lookup(g,i); m=solid%fe2%point(k)%model
        call macro_b(etype,x(:,1:nn),g,b(:,1:3*nn),weight)
        e=matmul(b(:,1:3*nn),u(1:3*nn))
        associate(pt=>solid%fe2%point(k))
          if (pt%valid) then
            if (pt%time==time .and. pt%dt==dt .and. all(pt%strain==e)) cycle
          endif
          pt%valid=.false.
          el=matmul(pt%transform,e)
          call fe2_micro_evaluate(solid%fe2%model(m),pt%committed,el,dt,pt%trial,sig,c,ierr)
          if (ierr/=0) then
            solid%fe2%error=ierr; solid%fe2%error_point=k
            return
          endif
          pt%strain=e; pt%stress=matmul(transpose(pt%transform),sig)
          pt%tangent=matmul(transpose(pt%transform),matmul(c,pt%transform))
          pt%time=time; pt%dt=dt; pt%valid=.true.
          solid%elements(i)%gausses(g)%strain=e
          solid%elements(i)%gausses(g)%stress=pt%stress
          solid%elements(i)%gausses(g)%strain_out=e
          solid%elements(i)%gausses(g)%stress_out=pt%stress
          solid%elements(i)%gausses(g)%strain_energy=0.d0
          do q=1,size(pt%trial%p)
            solid%elements(i)%gausses(g)%strain_energy=solid%elements(i)%gausses(g)%strain_energy &
              +0.5d0*solid%fe2%model(m)%weight(q)*dot_product(pt%trial%stress(:,q), &
                pt%trial%strain(:,q)-pt%trial%ep(:,q))/solid%fe2%model(m)%volume
          enddo
          call fe2_micro_discard_fields(pt%trial)
          call fe2_micro_pack_history(solid%fe2%model(m),pt%trial,ierr)
          if (ierr/=0) then
            pt%valid=.false.
            solid%fe2%error=ierr; solid%fe2%error_point=k
            return
          endif
        end associate
      enddo
    enddo
  end subroutine

  subroutine fstr_fe2_element(solid,element,x,stiff,force)
    type(fstr_solid), intent(in) :: solid
    integer, intent(in) :: element
    real(kind=kreal), intent(in) :: x(:,:)
    real(kind=kreal), optional, intent(out) :: stiff(:,:),force(:)
    integer :: g,k,etype,ndof
    real(kind=kreal) :: b(6,3*size(x,2)),weight
    etype=solid%elements(element)%etype; ndof=3*size(x,2)
    if (present(stiff)) stiff=0.d0
    if (present(force)) force=0.d0
    do g=1,NumOfQuadPoints(etype)
      k=solid%fe2%lookup(g,element)
      call macro_b(etype,x,g,b,weight)
      if (present(stiff)) stiff(1:ndof,1:ndof)=stiff(1:ndof,1:ndof) &
        +matmul(transpose(b),matmul(solid%fe2%point(k)%tangent,b))*weight
      if (present(force)) force(1:ndof)=force(1:ndof)+matmul(transpose(b),solid%fe2%point(k)%stress)*weight
    enddo
  end subroutine

  !> All ranks call at the same driver boundary, never from an element loop.
  logical function fstr_fe2_failed(mesh,solid) result(failed)
    type(hecmwST_local_mesh), intent(in) :: mesh
    type(fstr_solid), intent(inout) :: solid
    integer :: ierr,i,j,k
    ierr=solid%fe2%error
    do i=1,mesh%n_elem
      if (.not.associated(solid%elements(i)%gausses)) cycle
      do j=1,size(solid%elements(i)%gausses)
        if (solid%elements(i)%gausses(j)%pMaterial%mtype/=EVP_POWER) cycle
        if (.not.associated(solid%elements(i)%gausses(j)%istatus)) cycle
        ierr=max(ierr,solid%elements(i)%gausses(j)%istatus(1))
      enddo
    enddo
    if (solid%fe2%error/=0) then
      k=solid%fe2%error_point
      if (k>0) write(IMSG,'(a,i0,a,i0,a,i0)') 'FE2 failed: element ', &
        solid%fe2%point(k)%global_element,', point ',solid%fe2%point(k)%gauss,', status ',ierr
    endif
    call hecmw_allreduce_I1(mesh,ierr,HECMW_MAX)
    failed=ierr/=0
    if (.not.failed) return
    solid%CutBack_stat=solid%CutBack_stat+1
    solid%NRstat_i(knstDRESN)=2
    if (mesh%my_rank==0) write(*,'(a,i0)') 'FE2/EVP material evaluation failed; cutback requested, status=',ierr
  end function

  subroutine fstr_fe2_commit(solid,dt)
    type(fstr_solid), intent(inout) :: solid
    real(kind=kreal), intent(in) :: dt
    integer :: i
    if (.not.solid%fe2%prepared .or. dt<=0.d0) return
    do i=1,size(solid%fe2%point)
      if (.not.solid%fe2%point(i)%valid) then
        write(*,'(a)') 'FE2 internal error: attempt to commit an unevaluated point'
        call fstr_abort(HECMW_EXIT_NOCONV)
      endif
      associate(pt=>solid%fe2%point(i))
        pt%committed=pt%trial
        pt%committed_strain=pt%strain; pt%committed_stress=pt%stress
        pt%valid=.false.
      end associate
    enddo
    ! Advance metadata also on ranks with no local FE2 points.
    solid%fe2%committed_time=solid%fe2%committed_time+dt
    solid%fe2%revision=solid%fe2%revision+1
  end subroutine

  subroutine fstr_fe2_rollback(solid)
    type(fstr_solid), intent(inout) :: solid
    integer :: i
    if (.not.solid%fe2%prepared) return
    ! No committed state was modified by a failed trial.  No extra full micro
    ! checkpoint is necessary; the ordinary macro/contact backup restores U_n.
    do i=1,size(solid%fe2%point)
      associate(pt=>solid%fe2%point(i))
        pt%trial=pt%committed
        pt%strain=pt%committed_strain; pt%stress=pt%committed_stress
        pt%valid=.false.
      end associate
    enddo
    solid%fe2%error=0; solid%fe2%error_point=0
  end subroutine

  subroutine fstr_fe2_output(mesh,solid,step,time)
    type(hecmwST_local_mesh), intent(in) :: mesh
    type(fstr_solid), intent(in) :: solid
    integer, intent(in) :: step
    real(kind=kreal), intent(in) :: time
    integer :: i,j,m,unit,ios,q,micro_element,ierr,nq
    logical :: selected,history_exists,write_header
    integer(kind=8) :: history_size
    character(len=HECMW_FILENAME_LEN) :: filename
    real(kind=kreal) :: avgp,maxp,diss
    real(kind=kreal), allocatable :: micro_strain(:,:),micro_stress(:,:),micro_p(:),micro_work(:)
    if (.not.solid%fe2%prepared) return
    write(filename,'(a,i0,a)') 'fe2_history.',mesh%my_rank,'.csv'
    history_size=0
    inquire(file=trim(filename),exist=history_exists,size=history_size,iostat=ios)
    if(ios/=0) call fe2_input_error('cannot inspect FE2 history')
    write_header=step==0.or..not.history_exists.or.history_size==0
    if (step==0) then
      open(newunit=unit,file=trim(filename),status='replace',action='write',iostat=ios)
    else
      open(newunit=unit,file=trim(filename),status='unknown',position='append',action='write',iostat=ios)
    endif
    if (ios/=0) call fe2_input_error('cannot write FE2 history')
    if (write_header) write(unit,'(a)') 'step,time,element,gauss,mean_p,max_p,plastic_work,micro_iterations'
    do i=1,size(solid%fe2%point)
      if (.not.solid%fe2%point(i)%owner) cycle
      m=solid%fe2%point(i)%model
      associate(st=>solid%fe2%point(i)%committed,model=>solid%fe2%model(m))
        call fe2_micro_history_summary(model,st,avgp,maxp,diss)
        write(unit,'(i0,a,es25.16e3,a,i0,a,i0,3(a,es25.16e3),a,i0)') step,',',time,',', &
          solid%fe2%point(i)%global_element,',',solid%fe2%point(i)%gauss,',',avgp,',',maxp,',',diss,',',st%iterations
      end associate
    enddo
    close(unit)
    if (.not.allocated(solid%fe2%output_elem)) return
    do i=1,size(solid%fe2%point)
      if (.not.solid%fe2%point(i)%owner) cycle
      selected=.false.
      do j=1,size(solid%fe2%output_elem)
        if (solid%fe2%output_elem(j)/=solid%fe2%point(i)%global_element) cycle
        if (solid%fe2%output_gauss(j)==solid%fe2%point(i)%gauss) selected=.true.
      enddo
      if (.not.selected) cycle
      m=solid%fe2%point(i)%model
      nq=size(solid%fe2%model(m)%weight)
      allocate(micro_strain(6,nq),micro_stress(6,nq),micro_p(nq),micro_work(nq))
      call fe2_micro_recover_fields(solid%fe2%model(m),solid%fe2%point(i)%committed, &
        matmul(solid%fe2%point(i)%transform,solid%fe2%point(i)%committed_strain), &
        micro_strain,micro_stress,ierr,micro_p,micro_work)
      if (ierr/=0) call fe2_input_error('cannot reconstruct selected micro field')
      write(filename,'(a,i0,a,i0,a,i0,a)') 'fe2_micro.e',solid%fe2%point(i)%global_element, &
        '.g',solid%fe2%point(i)%gauss,'.s',step,'.csv'
      open(newunit=unit,file=trim(filename),status='replace',action='write',iostat=ios)
      if (ios/=0) call fe2_input_error('cannot write selected micro field')
      write(unit,'(a)') 'element,gauss,e11,e22,e33,g12,g23,g31,s11,s22,s33,s12,s23,s31,p,plastic_work'
      associate(st=>solid%fe2%point(i)%committed)
        do q=1,nq
          micro_element=(q-1)/4+1
          if(allocated(solid%fe2%model(m)%element_id)) micro_element=solid%fe2%model(m)%element_id(micro_element)
          write(unit,'(i0,a,i0,14(a,es25.16e3))') micro_element,',',mod(q-1,4)+1, &
            (',',micro_strain(j,q),j=1,6),(',',micro_stress(j,q),j=1,6),',',micro_p(q),',',micro_work(q)
        enddo
      end associate
      close(unit)
      deallocate(micro_strain,micro_stress,micro_p,micro_work)
    enddo
  end subroutine
end module m_fstr_fe2
