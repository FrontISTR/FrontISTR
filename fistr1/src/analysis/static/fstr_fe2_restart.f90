!-------------------------------------------------------------------------------
! Copyright (c) 2026 FrontISTR Commons
! This software is released under the MIT License, see License.txt
!-------------------------------------------------------------------------------
!> Versioned extension of the static restart stream.  Definitions are compared
!> exactly, so changing a material, periodic pairing or partition cannot silently
!> attach an old irreversible state to a different microproblem.
module m_fstr_fe2_restart
  use m_fstr
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: fstr_fe2_restart_io, fstr_fe2_restart_element_tag
  integer(kind=kint), parameter :: FE2_ELEMENT_TAG = -726021
contains
  subroutine restart_error(message)
    character(len=*), intent(in) :: message
    write(*,'(a)') 'FE2 restart error: '//trim(message)
    call fstr_abort(HECMW_EXIT_INPUT)
  end subroutine

  !> The existing static stream always contains an auxiliary-array shape after
  !> each element. A 361FI FE2 element has no auxiliary array, so its zero-column
  !> shape can carry a feature tag without adding a record or changing ordinary
  !> restart files. Check this even when all FE2 declarations have been removed:
  !> the optional trailing FE2 block would otherwise be silently left unread.
  subroutine fstr_fe2_restart_element_tag(solid,element,naux,writing)
    type(fstr_solid), intent(in) :: solid
    integer(kind=kint), intent(in) :: element
    integer(kind=kint), intent(inout) :: naux(2)
    logical, intent(in) :: writing
    logical :: is_fe2, tagged
    is_fe2 = .false.
    if (associated(solid%elements(element)%gausses)) then
      if (size(solid%elements(element)%gausses)>0) then
        is_fe2 = len_trim(solid%elements(element)%gausses(1)%pMaterial%fe2_model_name)>0
      endif
    endif
    if (writing) then
      if (.not.is_fe2) return
      if (any(naux/=0)) call restart_error('FE2 element has unsupported auxiliary state')
      naux(1) = FE2_ELEMENT_TAG
    else
      tagged = naux(1)==FE2_ELEMENT_TAG
      if (tagged .neqv. is_fe2) call restart_error('FE2 declaration differs from the saved macro element')
      if (tagged) then
        if (naux(2)/=0) call restart_error('invalid FE2 element feature tag')
        naux(1) = 0
      endif
    endif
  end subroutine

  subroutine fstr_fe2_restart_io(mesh,solid,writing)
    type(hecmwST_local_mesh), intent(in) :: mesh
    type(fstr_solid), intent(inout) :: solid
    logical, intent(in) :: writing
    integer :: i,j,m,meta(8),point_meta(5),nq,nz,revision(1)
    real(kind=kreal) :: clock(1),macro(12),properties(7),orthotropic(9)
    if (.not.solid%fe2%prepared) return
    meta=(/726021,3,solid%fe2%nmodel,size(solid%fe2%point),mesh%n_node,mesh%n_elem, &
      mesh%my_rank,hecmw_comm_get_size()/)
    call check_int(meta,writing,'format, point counts or partition differs')
    call check_int(mesh%global_node_ID,writing,'macro node IDs differ')
    call check_int(mesh%global_elem_ID,writing,'macro element IDs differ')
    call check_int(mesh%elem_node_index,writing,'macro connectivity differs')
    call check_int(mesh%elem_node_item,writing,'macro connectivity differs')
    call check_real(mesh%node,writing,'macro coordinates differ')
    do m=1,solid%fe2%nmodel
      associate(model=>solid%fe2%model(m))
        call check_string(solid%fe2%model_name(m),writing)
        call check_int((/size(model%coord,2),size(model%conn,2),size(model%pairs,2), &
          size(model%material),model%anchor,model%ndof/),writing,'micro model sizes differ')
        call check_real(reshape(model%coord,(/size(model%coord)/)),writing,'micro coordinates differ')
        call check_int(reshape(model%conn,(/size(model%conn)/)),writing,'micro connectivity differs')
        if (allocated(model%element_id)) then
          call check_int(model%element_id,writing,'micro element IDs differ')
        else
          call check_int([(j,j=1,size(model%conn,2))],writing,'micro element IDs differ')
        endif
        call check_int(model%phase,writing,'micro phases differ')
        call check_int(reshape(model%pairs,(/size(model%pairs)/)),writing,'periodic conditions differ')
        do j=1,size(model%material)
          associate(mat=>model%material(j))
            properties=(/mat%E,mat%nu,mat%rate,mat%exponent,mat%a,mat%b,mat%c/)
          end associate
          call check_real(properties,writing,'micro material properties differ')
          orthotropic=0.d0
          if (allocated(model%orthotropic)) orthotropic=model%orthotropic(:,j)
          call check_real(orthotropic,writing,'micro orthotropic material properties differ')
        enddo
      end associate
    enddo
    revision(1)=solid%fe2%revision; clock(1)=solid%fe2%committed_time
    if (writing) then
      call hecmw_restart_add_int(revision,1)
      call hecmw_restart_add_real(clock,1)
    else
      call hecmw_restart_read_int(revision)
      call hecmw_restart_read_real(clock)
      if (.not.all(ieee_is_finite(clock))) call restart_error('invalid time')
      solid%fe2%revision=revision(1); solid%fe2%committed_time=clock(1)
    endif
    do i=1,size(solid%fe2%point)
      associate(pt=>solid%fe2%point(i),st=>solid%fe2%point(i)%committed)
        nq=size(st%p); nz=size(st%z)
        point_meta=(/pt%global_element,pt%gauss,pt%model,nq,nz/)
        call check_int(point_meta,writing,'macro integration point mapping differs')
        call check_real(reshape(pt%transform,(/36/)),writing,'material orientation differs')
        macro(1:6)=pt%committed_strain; macro(7:12)=pt%committed_stress
        call state_real(macro,writing)
        if (.not.writing) then
          pt%committed_strain=macro(1:6); pt%committed_stress=macro(7:12)
          pt%strain=macro(1:6); pt%stress=macro(7:12)
        endif
        call state_matrix(st%ep,writing)
        call state_real(st%p,writing)
        call state_real(st%z,writing)
        call state_real(st%dissipation,writing)
        if (any(st%p<0.d0)) call restart_error('negative equivalent plastic strain')
        if (any(st%dissipation<0.d0)) call restart_error('negative cumulative viscoplastic work')
        if (.not.writing) then
          pt%trial=st
          pt%valid=.false.
        endif
      end associate
    enddo
    solid%fe2%error=0; solid%fe2%error_point=0
  end subroutine

  subroutine check_string(value,writing)
    character(len=*), intent(in) :: value
    logical, intent(in) :: writing
    integer :: data(len(value)),i
    do i=1,len(value)
      data(i)=iachar(value(i:i))
    enddo
    call check_int(data,writing,'model name differs')
  end subroutine

  subroutine check_int(expected,writing,message)
    integer(kind=kint), intent(in) :: expected(:)
    logical, intent(in) :: writing
    character(len=*), intent(in) :: message
    integer(kind=kint) :: actual(size(expected))
    if (size(expected)==0) return
    if (writing) then
      call hecmw_restart_add_int(expected,size(expected))
    else
      call hecmw_restart_read_int(actual)
      if (any(actual/=expected)) call restart_error(message)
    endif
  end subroutine

  subroutine check_real(expected,writing,message)
    real(kind=kreal), intent(in) :: expected(:)
    logical, intent(in) :: writing
    character(len=*), intent(in) :: message
    real(kind=kreal) :: actual(size(expected))
    if (size(expected)==0) return
    if (writing) then
      call hecmw_restart_add_real(expected,size(expected))
    else
      call hecmw_restart_read_real(actual)
      if (.not.all(ieee_is_finite(actual))) call restart_error(message)
      if (any(actual/=expected)) call restart_error(message)
    endif
  end subroutine

  subroutine state_real(data,writing)
    real(kind=kreal), intent(inout) :: data(:)
    logical, intent(in) :: writing
    if (size(data)==0) return
    if (writing) then
      call hecmw_restart_add_real(data,size(data))
    else
      call hecmw_restart_read_real(data)
      if (.not.all(ieee_is_finite(data))) call restart_error('nonfinite material state')
    endif
  end subroutine

  subroutine state_matrix(data,writing)
    real(kind=kreal), intent(inout) :: data(:,:)
    logical, intent(in) :: writing
    real(kind=kreal), allocatable :: flat(:)
    flat=reshape(data,(/size(data)/))
    call state_real(flat,writing)
    if (.not.writing) data=reshape(flat,shape(data))
  end subroutine
end module m_fstr_fe2_restart
