!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> \brief I/O and Utility

module  hecmw_visualizer

  use hecmw_util
  use hecmw_result
  use hecmw_dist_copy_f2c_f

  implicit none

  public  :: hecmw_visualize
  public  :: hecmw_visualize_by_addfname
  public  :: hecmw_visualize_init
  public  :: hecmw_visualize_finalize

contains

  !> node_grp and elem_grp restrict the output of the types writing the whole mesh to those local IDs
  subroutine  hecmw_visualize( mesh, result_data, step, node_grp, elem_grp )
    implicit none
    type(hecmwST_local_mesh),  intent(in) :: mesh
    type(hecmwST_result_data), intent(in) :: result_data
    integer(kind=kint),        intent(in) :: step
    integer(kind=kint), optional, intent(in) :: node_grp(:), elem_grp(:)
    integer(kind=kint)                    :: ierr

    call  hecmw_visualize_init_if( mesh%n_node, mesh%n_elem, ierr )
    if( ierr /= 0 )  then
      call  hecmw_abort( hecmw_comm_get_comm( ) )
    endif

    call  hecmw_dist_copy_f2c( mesh, ierr )
    if( ierr /= 0 )  then
      call  hecmw_abort( hecmw_comm_get_comm( ) )
    endif

    call  hecmw_result_copy_f2c( result_data, ierr )
    if( ierr /= 0 )  then
      call  hecmw_abort( hecmw_comm_get_comm( ) )
    endif

    if( present(node_grp) .and. present(elem_grp) ) then
      call  hecmw_visualize_set_group_if( size(node_grp), node_grp, size(elem_grp), elem_grp )
    endif

    call  hecmw_visualize_if( step, ierr )
    if( ierr /= 0 )  then
      call  hecmw_abort( hecmw_comm_get_comm( ) )
    endif

    call  hecmw_visualize_finalize_if( ierr )
    if( ierr /= 0 )  then
      call  hecmw_abort( hecmw_comm_get_comm( ) )
    endif
  end subroutine  hecmw_visualize


  subroutine  hecmw_visualize_by_addfname( mesh, result_data, step, addfname )
    implicit none
    type(hecmwST_local_mesh),  intent(in) :: mesh
    type(hecmwST_result_data), intent(in) :: result_data
    integer(kind=kint),        intent(in) :: step
    character(len=*),          intent(in) :: addfname
    integer(kind=kint)                    :: ierr

    call  hecmw_visualize_init_if( mesh%n_node, mesh%n_elem, ierr )
    if( ierr /= 0 )  then
      call  hecmw_abort( hecmw_comm_get_comm( ) )
    endif

    call  hecmw_dist_copy_f2c( mesh, ierr )
    if( ierr /= 0 )  then
      call  hecmw_abort( hecmw_comm_get_comm( ) )
    endif

    call  hecmw_result_copy_f2c( result_data, ierr )
    if( ierr /= 0 )  then
      call  hecmw_abort( hecmw_comm_get_comm( ) )
    endif

    call  hecmw_visualize_by_addfname_if( step, addfname, ierr )
    if( ierr /= 0 )  then
      call  hecmw_abort( hecmw_comm_get_comm( ) )
    endif

    call  hecmw_visualize_finalize_if( ierr )
    if( ierr /= 0 )  then
      call  hecmw_abort( hecmw_comm_get_comm( ) )
    endif
  end subroutine  hecmw_visualize_by_addfname


  subroutine  hecmw_visualize_init( )
    implicit none
    integer(kind=kint) :: ierr

    call  hecmw_init_for_visual_if( ierr )
    if( ierr /= 0 )  then
      call  hecmw_abort( hecmw_comm_get_comm( ) )
    endif
  end subroutine  hecmw_visualize_init


  subroutine hecmw_visualize_finalize( )
    implicit none
    integer(kind=kint) :: ierr

    call  hecmw_finalize_for_visual_if( ierr )
    if( ierr /= 0 )  then
      call  hecmw_abort( hecmw_comm_get_comm( ) )
    endif
  end subroutine hecmw_visualize_finalize

end module  hecmw_visualizer
