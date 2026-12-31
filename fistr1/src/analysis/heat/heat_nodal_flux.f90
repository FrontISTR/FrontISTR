!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> This module provides functions to calculate the heat flux of nodes and elements
module m_heat_nodal_flux
contains

  !> Whether the heat flux of the element type is calculated
  logical function heat_has_flux(etype)
    use hecmw
    implicit none
    integer(kind=kint), intent(in) :: etype !< element type

    select case( etype )
    case( 231, 232, 241, 242, 341, 342, 351, 352, 361, 362 )
      heat_has_flux = .true.
    case default
      heat_has_flux = .false.
    end select
  end function heat_has_flux

  !> Heat flux of the current temperature. The value of an element is the average over its quadrature
  !> points, and the value of a node is the average over the elements that share it. Both are 0
  !> where no active element has the heat flux.
  subroutine heat_nodal_flux(hecMESH, fstrSOLID, fstrHEAT, ndflux, elflux)
    use m_fstr
    use m_heat_lib_conductivity
    use m_fstr_NodalStress, only : fstr_extrapolate_vector
    implicit none
    type(hecmwST_local_mesh), intent(in) :: hecMESH
    type(fstr_solid), intent(in)         :: fstrSOLID
    type(fstr_heat), intent(in)          :: fstrHEAT
    real(kind=kreal), intent(out)        :: ndflux(:) !< heat flux of nodes, 3 components each
    real(kind=kreal), intent(out)        :: elflux(:) !< heat flux of elements, 3 components each
    integer(kind=kint) :: itype, ic_type, icel, i, in, in0, nn, nq, IMAT, nodLOCAL(20)
    integer(kind=kint), allocatable :: nnumber(:)
    real(kind=kreal) :: TT(20), ecoord(3,20), flux(3,27), flux_node(3,20)

    allocate(nnumber(hecMESH%n_node))
    nnumber = 0
    ndflux = 0.0d0
    elflux = 0.0d0

    do itype = 1, hecMESH%n_elem_type
      ic_type = hecMESH%elem_type_item(itype)
      if( .not. heat_has_flux(ic_type) ) cycle
      nn = hecmw_get_max_node(ic_type)
      nq = NumOfQuadPoints(ic_type)

      do icel = hecMESH%elem_type_index(itype-1) + 1, hecMESH%elem_type_index(itype)
        if( fstrSOLID%elements(icel)%elemact_flag == kELACT_INACTIVE ) cycle
        IMAT = hecMESH%section%sect_mat_ID_item(hecMESH%section_ID(icel))

        in0 = hecMESH%elem_node_index(icel-1)
        do i = 1, nn
          nodLOCAL(i) = hecMESH%elem_node_item(in0+i)
          TT(i) = fstrHEAT%TEMP(nodLOCAL(i))
          ecoord(1:3,i) = hecMESH%node(3*nodLOCAL(i)-2:3*nodLOCAL(i))
        enddo

        if( getSpaceDimension(ic_type) == 2 ) then
          call heat_flux_C2(ic_type, nn, ecoord(1:2,1:nn), TT(1:nn), flux(:,1:nq), fstrHEAT%materials(IMAT))
        else
          call heat_flux_C3(ic_type, nn, ecoord(1:3,1:nn), TT(1:nn), flux(:,1:nq), fstrHEAT%materials(IMAT))
        endif

        elflux(3*icel-2:3*icel) = sum(flux(1:3,1:nq), dim=2)/nq

        call fstr_extrapolate_vector(ic_type, nn, flux(:,1:nq), flux_node)
        do i = 1, nn
          in = nodLOCAL(i)
          ndflux(3*in-2:3*in) = ndflux(3*in-2:3*in) + flux_node(1:3,i)
          nnumber(in) = nnumber(in) + 1
        enddo
      enddo
    enddo

    do i = 1, hecMESH%n_node
      if( nnumber(i) == 0 ) cycle
      ndflux(3*i-2:3*i) = ndflux(3*i-2:3*i)/nnumber(i)
    enddo
    ! an external node does not have all of its elements in this domain
    call hecmw_update_R(hecMESH, ndflux, hecMESH%n_node, 3)

    deallocate(nnumber)
  end subroutine heat_nodal_flux

  !> Warn if the heat flux is output for a model that has elements without it
  subroutine heat_check_flux_output(hecMESH, fstrSOLID, fstrPARAM)
    use m_fstr
    implicit none
    type(hecmwST_local_mesh), intent(in) :: hecMESH
    type(fstr_solid), intent(in)         :: fstrSOLID
    type(fstr_param), intent(in)         :: fstrPARAM
    integer(kind=kint) :: itype, ic_type, nelem
    logical :: is_output
    character(len=160) :: msg(3)

    is_output = .false.
    if( fstrPARAM%fg_result == 1 ) is_output = any(fstrSOLID%output_ctrl(3)%outinfo%on(47:48))
    if( fstrPARAM%fg_visual == 1 ) is_output = is_output .or. any(fstrSOLID%output_ctrl(4)%outinfo%on(47:48))
    if( .not. is_output ) return

    nelem = 0
    do itype = 1, hecMESH%n_elem_type
      ic_type = hecMESH%elem_type_item(itype)
      if( heat_has_flux(ic_type) ) cycle
      if( hecmw_is_etype_link(ic_type) .or. hecmw_is_etype_patch(ic_type) ) cycle
      nelem = nelem + hecMESH%elem_type_index(itype) - hecMESH%elem_type_index(itype-1)
    enddo
    call hecmw_allreduce_I1(hecMESH, nelem, hecmw_max)
    if( nelem == 0 .or. hecMESH%my_rank /= 0 ) return

    write(msg(1),'(a)') ' ### Warning: NHEATFLUX, EHEATFLUX : the model has elements without the heat flux output'
    write(msg(2),'(a)') '   Only 231, 232, 241, 242, 341, 342, 351, 352, 361 and 362 have it.'
    write(msg(3),'(a)') '   It is 0 in the other elements, and they are left out of the nodal averages.'
    write(*,'(/a/a/a/)') trim(msg(1)), trim(msg(2)), trim(msg(3))
    write(ILOG,'(/a/a/a/)') trim(msg(1)), trim(msg(2)), trim(msg(3))
  end subroutine heat_check_flux_output

end module m_heat_nodal_flux
