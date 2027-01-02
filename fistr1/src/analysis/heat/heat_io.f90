!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> This module provides a function to control heat analysis
module m_heat_io

contains

  subroutine heat_input_restart(fstrHEAT, hecMESH, istep, tstep, tt)
    use m_fstr
    implicit none
    type(hecmwST_local_mesh)  :: hecMESH
    type(fstr_heat)           :: fstrHEAT
    integer(kind=kint) :: restart_istep(1)
    integer(kind=kint) :: restart_step(1)
    real(kind=kreal)   :: restart_time(1)
    integer(kind=kint) :: i, istep, tstep
    real(kind=kreal)   :: tt

    if(fstrHEAT%restart_nout < 0)then
      fstrHEAT%restart_nout = -fstrHEAT%restart_nout
      call hecmw_restart_open()
      call hecmw_restart_read_int(restart_istep)
      call hecmw_restart_read_int(restart_step)
      call hecmw_restart_read_real(restart_time)
      call hecmw_restart_read_real(fstrHEAT%TEMP0)
      call hecmw_restart_close()
      istep = restart_istep(1)
      tstep = restart_step(1) + 1
      tt = restart_time(1)

      do i = 1, hecMESH%n_node
        fstrHEAT%TEMPC(i)= fstrHEAT%TEMP0(i)
        fstrHEAT%TEMP (i)= fstrHEAT%TEMP0(i)
      enddo
      write(ILOG,*) ' Restart read of temperatures: OK'
    endif
  end subroutine heat_input_restart

  subroutine heat_output_log(hecMESH, fstrPARAM, fstrHEAT, tstep, ctime)
    use m_fstr
    implicit none
    type(hecmwST_local_mesh)  :: hecMESH
    type(fstr_heat)           :: fstrHEAT
    type(fstr_param)          :: fstrPARAM
    integer(kind=kint) :: i, in, inod, tstep, nmax, nmin
    real(kind=kreal)   :: temp, ctime, tmax, tmin

    tmax = -1.0d10
    tmin =  1.0d10
    nmax = -1
    nmin = -1

    write(ILOG,*)
    write(ILOG,'(a,i6)')    ' ISTEP =', tstep
    write(ILOG,'(a,f10.3)') ' Time  =', ctime

    do i = 1, hecMESH%nn_internal
      inod = fstrPARAM%global_local_id(1,i)
      in = fstrPARAM%global_local_id(2,i)
      if( fstrHEAT%is_dummy_node(in) ) cycle
      temp = fstrHEAT%TEMP(in)
      if(tmax < temp)then
        tmax = temp
        nmax = inod
      endif
      if(temp < tmin)then
        tmin = temp
        nmin = inod
      endif
    enddo

    write(ILOG,'(a,f10.3,i10)') ' Maximum Temperature :', tmax
    write(ILOG,'(a,i10)')       ' Maximum Node No.    :', nmax
    write(ILOG,'(a,f10.3,i10)') ' Minimum Temperature :', tmin
    write(ILOG,'(a,i10)')       ' Minimum Node No.    :', nmin

    !global temperature
    call hecmw_allreduce_R1 (hecMESH, tmax, hecmw_max)
    call hecmw_allreduce_R1 (hecMESH, tmin, hecmw_min)
    if( myrank == 0 ) then
      write(ILOG,'(a,f10.3,i10)') ' Maximum Temperature(global) :', tmax
      write(ILOG,'(a,f10.3,i10)') ' Minimum Temperature(global) :', tmin
    end if


  end subroutine heat_output_log

  subroutine fstr_heat_make_result_step(hecMESH, fstrHEAT, fstrSOLID, fstrRESULT, ctime)
    use m_fstr
    use m_fstr_elemact
    use m_heat_nodal_flux
    implicit none
    type(hecmwST_local_mesh)  :: hecMESH
    type(fstr_heat)           :: fstrHEAT
    type(fstr_solid)          :: fstrSOLID
    type(hecmwST_result_data) :: fstrRESULT
    real(kind=kreal)   :: ctime

    integer(kind=kint) :: i, ncomp, nitem
    logical :: out_elemact, out_ndflux, out_elflux
    real(kind=kreal), pointer  :: work(:)
    real(kind=kreal), allocatable :: ndflux(:), elflux(:)

    out_elemact = fstrHEAT%elemact%ELEMACT_egrp_tot > 0
    out_ndflux = fstrSOLID%output_ctrl(4)%outinfo%on(47)
    out_elflux = fstrSOLID%output_ctrl(4)%outinfo%on(48)
    if( out_ndflux .or. out_elflux ) then
      allocate(ndflux(3*hecMESH%n_node), elflux(3*hecMESH%n_elem))
      call heat_nodal_flux(hecMESH, fstrSOLID, fstrHEAT, ndflux, elflux)
    endif

    fstrRESULT%ng_component = 1
    fstrRESULT%nn_component = 1
    if( out_ndflux ) fstrRESULT%nn_component = 2
    fstrRESULT%ne_component = count((/ out_elemact, out_elflux /))
    allocate(fstrRESULT%ng_dof(1))
    allocate(fstrRESULT%global_label(1))
    allocate(fstrRESULT%global_val_item(1))
    fstrRESULT%ng_dof(1) = 1
    fstrRESULT%global_label(1) = 'TOTALTIME'
    fstrRESULT%global_val_item(1) = ctime
    ncomp = 1
    if( out_ndflux ) ncomp = 4
    allocate(fstrRESULT%nn_dof(fstrRESULT%nn_component))
    allocate(fstrRESULT%node_label(fstrRESULT%nn_component))
    allocate(fstrRESULT%node_val_item(ncomp*hecMESH%n_node))
    fstrRESULT%nn_dof(1) = 1
    fstrRESULT%node_label(1) = 'TEMPERATURE'
    do i = 1, hecMESH%n_node
      fstrRESULT%node_val_item(ncomp*(i-1)+1) = fstrHEAT%TEMP(i)
    enddo
    if( out_ndflux ) then
      fstrRESULT%nn_dof(2) = 3
      fstrRESULT%node_label(2) = 'NodalHEATFLUX'
      do i = 1, hecMESH%n_node
        fstrRESULT%node_val_item(ncomp*(i-1)+2:ncomp*i) = ndflux(3*i-2:3*i)
      enddo
    endif

    if( fstrRESULT%ne_component == 0 ) return
    ncomp = 0
    if( out_elemact ) ncomp = ncomp + 1
    if( out_elflux ) ncomp = ncomp + 3
    nitem = 0
    allocate(fstrRESULT%ne_dof(fstrRESULT%ne_component))
    allocate(fstrRESULT%elem_label(fstrRESULT%ne_component))
    allocate(fstrRESULT%elem_val_item(ncomp*hecMESH%n_elem))

    !elemact state
    if( out_elemact ) then
      allocate(work(hecMESH%n_elem))
      call output_elemact_flag( hecMESH, fstrSOLID%elements, work )

      nitem = nitem + 1
      fstrRESULT%ne_dof(nitem) = 1
      fstrRESULT%elem_label(nitem) = 'ELEMACT'
      do i = 1, hecMESH%n_elem
        fstrRESULT%elem_val_item(ncomp*(i-1)+1) = work(i)
      enddo
      deallocate(work)
    end if

    if( out_elflux ) then
      nitem = nitem + 1
      fstrRESULT%ne_dof(nitem) = 3
      fstrRESULT%elem_label(nitem) = 'ElementalHEATFLUX'
      do i = 1, hecMESH%n_elem
        fstrRESULT%elem_val_item(ncomp*i-2:ncomp*i) = elflux(3*i-2:3*i)
      enddo
    endif

  end subroutine

  subroutine heat_output_result(hecMESH, fstrHEAT, fstrSOLID, tstep, ctime)
    use m_fstr
    use m_fstr_elemact
    use m_heat_nodal_flux
    implicit none
    type(hecmwST_local_mesh)  :: hecMESH
    type(fstr_heat)           :: fstrHEAT
    type(fstr_solid)          :: fstrSOLID
    integer(kind=kint) :: tstep
    real(kind=kreal)   :: ctime, work_time(1)
    character(len=HECMW_HEADER_LEN) :: header
    character(len=HECMW_MSG_LEN)    :: comment
    character(len=HECMW_NAME_LEN)   :: label
    character(len=HECMW_NAME_LEN)   :: nameID
    real(kind=kreal), pointer  :: work(:)
    real(kind=kreal), allocatable :: ndflux(:), elflux(:)

    header = '*fstrresult'
    comment = 'nonsteady_heat_result'
    call hecmw_result_init(hecMESH, tstep, header, comment)
    work_time(1) = ctime
    label = 'TOTALTIME'
    call hecmw_result_add(HECMW_RESULT_DTYPE_GLOBAL, 1, label, work_time)
    label = 'TEMPERATURE'
    call hecmw_result_add(HECMW_RESULT_DTYPE_NODE, 1, label, fstrHEAT%TEMP)

    !elemact state
    if( fstrHEAT%elemact%ELEMACT_egrp_tot > 0 ) then
      allocate(work(hecMESH%n_elem))
      call output_elemact_flag( hecMESH, fstrSOLID%elements, work )
      label = 'ELEMACT'
      call hecmw_result_add(HECMW_RESULT_DTYPE_ELEM, 1, label, work)
      deallocate(work)
    end if

    if( any(fstrSOLID%output_ctrl(3)%outinfo%on(47:48)) ) then
      allocate(ndflux(3*hecMESH%n_node), elflux(3*hecMESH%n_elem))
      call heat_nodal_flux(hecMESH, fstrSOLID, fstrHEAT, ndflux, elflux)
      if( fstrSOLID%output_ctrl(3)%outinfo%on(47) ) then
        label = 'NodalHEATFLUX'
        call hecmw_result_add(HECMW_RESULT_DTYPE_NODE, 3, label, ndflux)
      endif
      if( fstrSOLID%output_ctrl(3)%outinfo%on(48) ) then
        label = 'ElementalHEATFLUX'
        call hecmw_result_add(HECMW_RESULT_DTYPE_ELEM, 3, label, elflux)
      endif
    endif

    nameID = 'fstrRES'
    call hecmw_result_write_by_name(nameID)
    call hecmw_result_finalize
  end subroutine heat_output_result

  subroutine heat_output_visual(hecMESH, fstrRESULT, fstrHEAT, fstrSOLID, tstep, ctime)
    use m_fstr
    use m_fstr_elemact
    use m_hecmw2fstr_mesh_conv
    implicit none
    type(hecmwST_local_mesh)  :: hecMESH
    type(fstr_heat)           :: fstrHEAT
    type(hecmwST_result_data) :: fstrRESULT
    type(fstr_solid)          :: fstrSOLID
    integer(kind=kint) :: tstep
    real(kind=kreal)   :: ctime

    call hecmw_nullify_result_data(fstrRESULT)
    call fstr_heat_make_result_step(hecMESH, fstrHEAT, fstrSOLID, fstrRESULT, ctime)
    call fstr2hecmw_mesh_conv(hecMESH)
    call hecmw_visualize_init
    call hecmw_visualize( hecMESH, fstrRESULT, tstep )
    call hecmw_visualize_finalize
    call hecmw2fstr_mesh_conv(hecMESH)
    call hecmw_result_free(fstrRESULT)
  end subroutine heat_output_visual

  subroutine heat_output_restart(hecMESH, fstrHEAT, istep, tstep, current_time)
    use m_fstr
    implicit none
    type(hecmwST_local_mesh)  :: hecMESH
    type(fstr_heat)           :: fstrHEAT
    integer(kind=kint) :: restart_istep(1)
    integer(kind=kint) :: restart_step(1)
    real(kind=kreal)   :: restart_time(1)
    integer(kind=kint) :: restrt_data_size
    integer(kind=kint) :: istep, tstep
    real(kind=kreal)   :: current_time

    if( fstrHEAT%restart_nout <= 0 ) return

    restart_istep(1) = istep
    restart_step(1) = tstep
    restart_time(1) = current_time
    restrt_data_size = size(restart_istep)
    call hecmw_restart_add_int(restart_istep, restrt_data_size)
    restrt_data_size = size(restart_step)
    call hecmw_restart_add_int(restart_step, restrt_data_size)
    restrt_data_size = size(restart_time)
    call hecmw_restart_add_real(restart_time, restrt_data_size)
    restrt_data_size = size(fstrHEAT%TEMP)
    call hecmw_restart_add_real(fstrHEAT%TEMP, restrt_data_size)
    call hecmw_restart_write()
    if( hecMESH%my_rank.eq.0 ) then
      write(IMSG,*) '### FSTR output Restart_File.'
      call flush(IMSG)
    endif
  end subroutine heat_output_restart
end module m_heat_io
