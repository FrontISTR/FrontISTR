!-------------------------------------------------------------------------------
! Copyright (c) 2026 FrontISTR Commons
! This software is released under the MIT License, see License.txt
!-------------------------------------------------------------------------------
!> Model data are shared; irreversible states belong to individual macro points.
module m_fstr_fe2_types
  use hecmw_util
  use m_fstr_fe2_micro
  implicit none

  type fe2_point
    integer(kind=kint) :: model=0, element=0, gauss=0, global_element=0
    type(fe2_micro_state) :: committed, trial
    real(kind=kreal) :: strain(6)=0.d0, stress(6)=0.d0, tangent(6,6)=0.d0
    real(kind=kreal) :: committed_strain(6)=0.d0, committed_stress(6)=0.d0
    real(kind=kreal) :: transform(6,6)=0.d0
    real(kind=kreal) :: time=-huge(1.d0), dt=-1.d0
    logical :: valid=.false., owner=.false.
  end type

  type fe2_system
    integer(kind=kint) :: nmodel=0, error=0, error_point=0, revision=0
    logical :: enabled=.false., prepared=.false.
    real(kind=kreal) :: committed_time=0.d0
    type(fe2_micro_model), allocatable :: model(:)
    character(len=HECMW_NAME_LEN), allocatable :: model_name(:)
    character(len=HECMW_FILENAME_LEN), allocatable :: mesh_path(:), control_path(:), periodic_path(:)
    integer(kind=kint), allocatable :: output_elem(:), output_gauss(:)
    type(fe2_point), allocatable :: point(:)
    integer(kind=kint), allocatable :: lookup(:,:)
  end type

contains
  subroutine fe2_system_finalize(system)
    type(fe2_system), intent(inout) :: system
    integer :: i
    if (allocated(system%model)) then
      do i=1,size(system%model)
        call fe2_micro_finalize(system%model(i))
      enddo
      deallocate(system%model)
    endif
    if (allocated(system%model_name)) deallocate(system%model_name)
    if (allocated(system%mesh_path)) deallocate(system%mesh_path)
    if (allocated(system%control_path)) deallocate(system%control_path)
    if (allocated(system%periodic_path)) deallocate(system%periodic_path)
    if (allocated(system%output_elem)) deallocate(system%output_elem)
    if (allocated(system%output_gauss)) deallocate(system%output_gauss)
    if (allocated(system%point)) deallocate(system%point)
    if (allocated(system%lookup)) deallocate(system%lookup)
    system%nmodel=0; system%error=0; system%error_point=0
    system%revision=0; system%committed_time=0.d0
    system%enabled=.false.; system%prepared=.false.
  end subroutine
end module m_fstr_fe2_types
