!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> \brief This module contains subroutines controlling dynamic calculation

module fstr_solver_dynamic

  use m_fstr
  use fstr_dynamic_nlexplicit
  use fstr_dynamic_nlimplicit
  use fstr_frequency_analysis  !Frequency analysis module
  use m_fstr_TimeInc

contains

  !C================================================================C
  !> Master subroutine for dynamic analysis
  !C================================================================C
  subroutine fstr_solve_DYNAMIC(hecMESH,hecMAT,fstrSOLID,fstrEIG   &
      ,fstrDYNAMIC,fstrPARAM &
      ,fstrCPL,fstrFREQ )
    use m_fstr_setup
    implicit none
    type(hecmwST_local_mesh)             :: hecMESH
    type(hecmwST_matrix)                 :: hecMAT
    type(fstr_eigen)                     :: fstrEIG
    type(fstr_solid)                     :: fstrSOLID
    type(fstr_param)                     :: fstrPARAM
    type(fstr_dynamic)                   :: fstrDYNAMIC
    type(fstr_couple)                    :: fstrCPL !for COUPLE
    type(fstr_freqanalysis)              :: fstrFREQ
    type(fstr_info_contactChange)        :: infoCTChange !< type fstr_info_contactChange
    integer(kind=kint) :: i, j, num_monit, ig, is, iE, ik, in, ing, iunitS, iunit, ierror, flag, limit
    character(len=HECMW_FILENAME_LEN) :: fname, header
    integer(kind=kint) :: restart_step_num, restart_substep_num, restart_step_count, ndof
    logical :: write_energy, is_continued

    num_monit = 0
    write_energy = .false.

    if(dabs(fstrDYNAMIC%t_delta) < 1.0e-20) then
      if( hecMESH%my_rank == 0 ) then
        write(*,*) 'stop due to fstrDYNAMIC%t_delta = 0'
        write(imsg,*) 'stop due to fstrDYNAMIC%t_delta = 0'
      end if
      call fstr_abort( HECMW_EXIT_MODEL )
    end if
    call fstr_dynamic_alloc( hecMESH, fstrDYNAMIC )

    !C-- file open for local use
    !C  ngrp_monit is 0 without a monitor node group, as in an inp file
    if(fstrDYNAMIC%idx_resp == 1 .and. fstrDYNAMIC%ngrp_monit > 0) then   ! time history analysis
      call hecmw_ctrl_is_subdir( flag, limit )
      if( flag == 0)then
        header = ""
      else
        header = adjustl("MONITOR/")
        call hecmw_ctrl_make_subdir( adjustl("MONITOR/test.txt"), limit )
      endif
      ig = fstrDYNAMIC%ngrp_monit
      is = hecMESH%node_group%grp_index(ig-1)+1
      iE = hecMESH%node_group%grp_index(ig)
      do ik=is,iE
        in = hecMESH%node_group%grp_item(ik)
        if (in > hecMESH%nn_internal) cycle
        num_monit = num_monit+1
        ing = hecMESH%global_node_id(in)
        iunitS = 10*(num_monit-1)

        iunit = iunitS + fstrDYNAMIC%dynamic_IW4
        write(fname,'(a,i0,a)') trim(header)//'dyna_disp_',ing,'.txt'
        if(fstrDYNAMIC%restart_nout < 0 ) then
          open(iunit,file=fname, position = 'append', iostat=ierror)
        else
          open(iunit,file=fname, status = 'replace', iostat=ierror)
        endif
        if( ierror /= 0 ) then
          write(*,*) 'stop due to file opening error:',trim(fname)
          call hecmw_abort( hecmw_comm_get_comm())
        end if

        iunit = iunitS + fstrDYNAMIC%dynamic_IW5
        write(fname,'(a,i0,a)') trim(header)//'dyna_velo_',ing,'.txt'
        if(fstrDYNAMIC%restart_nout < 0 ) then
          open(iunit,file=fname, position = 'append', iostat=ierror)
        else
          open(iunit,file=fname, status = 'replace', iostat=ierror)
        endif
        if( ierror /= 0 ) then
          write(*,*) 'stop due to file opening error',trim(fname)
          call hecmw_abort( hecmw_comm_get_comm())
        end if

        iunit = iunitS + fstrDYNAMIC%dynamic_IW6
        write(fname,'(a,i0,a)') trim(header)//'dyna_acce_',ing,'.txt'
        if(fstrDYNAMIC%restart_nout < 0 ) then
          open(iunit,file=fname, position = 'append', iostat=ierror)
        else
          open(iunit,file=fname, status = 'replace', iostat=ierror)
        endif
        if( ierror /= 0 ) then
          write(*,*) 'stop due to file opening error',trim(fname)
          call hecmw_abort( hecmw_comm_get_comm())
        end if

        iunit = iunitS + fstrDYNAMIC%dynamic_IW7
        write(fname,'(a,i0,a)') trim(header)//'dyna_force_',ing,'.txt'
        if(fstrDYNAMIC%restart_nout < 0 ) then
          open(iunit,file=fname, position = 'append', iostat=ierror)
        else
          open(iunit,file=fname, status = 'replace', iostat=ierror)
        endif
        if( ierror /= 0 ) then
          write(*,*) 'stop due to file opening error',trim(fname)
          call hecmw_abort( hecmw_comm_get_comm())
        end if
        iunit = iunitS + fstrDYNAMIC%dynamic_IW8
        write(fname,'(a,i0,a)') trim(header)//'dyna_strain_',ing,'.txt'
        if(fstrDYNAMIC%restart_nout < 0 ) then
          open(iunit,file=fname, position = 'append', iostat=ierror)
        else
          open(iunit,file=fname, status = 'replace', iostat=ierror)
        endif
        if( ierror /= 0 ) then
          write(*,*) 'stop due to file opening error',trim(fname)
          call hecmw_abort( hecmw_comm_get_comm())
        end if

        iunit = iunitS + fstrDYNAMIC%dynamic_IW9
        write(fname,'(a,i0,a)') trim(header)//'dyna_stress_',ing,'.txt'
        if(fstrDYNAMIC%restart_nout < 0 ) then
          open(iunit,file=fname, position = 'append', iostat=ierror)
        else
          open(iunit,file=fname, status = 'replace', iostat=ierror)
        endif
        if( ierror /= 0 ) then
          write(*,*) 'stop due to file opening error',trim(fname)
          call hecmw_abort( hecmw_comm_get_comm())
        end if
      enddo

      ! the energies are those of the whole model, written by one process
      write_energy = ( hecMESH%my_rank == 0 .and. any(fstrDYNAMIC%iout_list(1:3) == 1) )
      if( write_energy ) then
        inquire(file='dyna_energy.txt', exist=is_continued)
        is_continued = ( is_continued .and. fstrDYNAMIC%restart_nout < 0 )
        if( is_continued ) then
          open(fstrDYNAMIC%dynamic_IW10, file='dyna_energy.txt', position = 'append', iostat=ierror)
        else
          open(fstrDYNAMIC%dynamic_IW10, file='dyna_energy.txt', status = 'replace', iostat=ierror)
        endif
        if( ierror /= 0 ) then
          write(*,*) 'stop due to file opening error <dyna_energy.txt>'
          call hecmw_abort( hecmw_comm_get_comm())
        end if
        if( .not. is_continued ) write(fstrDYNAMIC%dynamic_IW10,*) &
          ' time step', '     time    ', '  kinetic energy', '   strain energy', '   total energy'
      endif

      ! An analysis stopped by fstr_abort must keep the lines written so far: the units are
      ! handed to it. A unit that is not open is listed too, and fstr_abort skips it.
      allocate( monit_units(6*num_monit+1) )
      do i=1,num_monit
        iunitS = 10*(i-1)
        monit_units(6*i-5:6*i) = iunitS + (/ fstrDYNAMIC%dynamic_IW4, fstrDYNAMIC%dynamic_IW5, &
          fstrDYNAMIC%dynamic_IW6, fstrDYNAMIC%dynamic_IW7, fstrDYNAMIC%dynamic_IW8, fstrDYNAMIC%dynamic_IW9 /)
      enddo
      monit_units(6*num_monit+1) = fstrDYNAMIC%dynamic_IW10
    endif

    !C
    !C-- initial condition
    !C
    fstrDYNAMIC%DISP = 0.d0
    fstrDYNAMIC%VEL  = 0.d0
    fstrDYNAMIC%ACC  = 0.d0
    fstrSOLID%unode(:)  =0.d0
    fstrSOLID%QFORCE(:) =0.d0
    fstrDYNAMIC%kineticEnergy=0.d0
    fstrDYNAMIC%strainEnergy=0.d0
    fstrDYNAMIC%totalEnergy=0.d0
    call fstr_UpdateState( hecMESH, fstrSOLID, 0.d0 )

    ! ---- restart

    restart_step_num = 1
    restart_substep_num = 1
    restart_step_count = 0
    infoCTChange%contactNode_previous = 0

    if(associated(g_InitialCnd))then
      ndof = HECMAT%NDOF
      do j = 1, size(g_InitialCnd)
        if(g_InitialCnd(j)%cond_name == "velocity")then
          do i= 1, hecMESH%n_node
            ing = g_InitialCnd(j)%intval(i)
            if(ing <= 0) cycle
            fstrDYNAMIC%VEL(ndof*i-(ndof-ing),1) = g_InitialCnd(j)%realval(i)
          end do
        elseif(g_InitialCnd(j)%cond_name == "acceleration")then
          do i = 1, hecMESH%n_node
            ing = g_InitialCnd(j)%intval(i)
            if(ing <= 0) cycle
            fstrDYNAMIC%ACC(ndof*i-(ndof-ing),1) = g_InitialCnd(j)%realval(i)
          enddo
        endif
      enddo
    endif

    if(fstrDYNAMIC%restart_nout >= 0 ) then
      call dynamic_bc_init   (hecMESH, hecMAT, fstrSOLID, fstrDYNAMIC, fstrDYNAMIC%t_curr)
      call dynamic_bc_init_vl(hecMESH, hecMAT, fstrSOLID, fstrDYNAMIC, fstrDYNAMIC%t_curr)
      call dynamic_bc_init_ac(hecMESH, hecMAT, fstrSOLID, fstrDYNAMIC, fstrDYNAMIC%t_curr)
    endif

    !restart
    if(fstrDYNAMIC%restart_nout < 0 ) then
      if( fstrDYNAMIC%idx_eqa /= 11 ) then
        call fstr_read_restart_dyna_nl(restart_step_num,restart_substep_num,hecMESH,fstrSOLID,fstrDYNAMIC,fstrPARAM,&
          infoCTChange%contactNode_previous,restart_step_count)
        call fstr_rebuild_state_after_restart(hecMESH,fstrSOLID,fstrPARAM)
      elseif(fstrDYNAMIC%idx_eqa == 11) then   ! the contact scan also runs on restart and sets the state
        call fstr_read_restart_dyna_nl(restart_step_num,restart_substep_num,hecMESH,fstrSOLID,fstrDYNAMIC,fstrPARAM,&
          infoCTChange%contactNode_previous,restart_step_count)
      endif
      fstrDYNAMIC%restart_nout = - fstrDYNAMIC%restart_nout
      hecMAT%Iarray(98) = 1
      call fstr_set_time(fstrDYNAMIC%t_curr)
      call fstr_set_timeinc_base(fstrDYNAMIC%t_delta)
    end if

    if(fstrDYNAMIC%idx_resp == 1) then   ! time history analysis

      if(fstrDYNAMIC%idx_eqa /= 11) then     ! implicit dynamic analysis
        call FSTR_SOLVE_NLGEOM_DYNAMIC_IMPLICIT_CONTACTSLAG(hecMESH,hecMAT,fstrSOLID,fstrEIG   &
          ,fstrDYNAMIC,fstrPARAM &
          ,fstrCPL,restart_step_num,restart_substep_num,infoCTChange   &
          ,restart_step_count )

      else if(fstrDYNAMIC%idx_eqa == 11) then  ! explicit dynamic analysis
        call fstr_solve_dynamic_nlexplicit(hecMESH,hecMAT,fstrSOLID,fstrEIG   &
          ,fstrDYNAMIC,fstrPARAM,infoCTChange &
          ,fstrCPL, restart_substep_num, restart_step_count )
      endif

    else if(fstrDYNAMIC%idx_resp == 2) then  ! frequency response analysis

      if( fstrPARAM%nlgeom ) then
        if( hecMESH%my_rank .eq. 0 ) then
          write(*,*) 'stop: frequency response analysis is not available with NONLINEAR !'
          write(imsg,*) 'stop: frequency response analysis is not available with NONLINEAR !'
        end if
        call fstr_abort( HECMW_EXIT_MODEL )
      end if

      call fstr_solve_frequency_analysis(hecMESH, hecMAT, fstrSOLID, fstrEIG, fstrDYNAMIC, &
        fstrPARAM, fstrFREQ)
    end if

    !C-- file close for local use
    if(fstrDYNAMIC%idx_resp == 1) then   ! time history analysis
      do i=1,num_monit
        iunitS = 10*(i-1)
        close(iunitS + fstrDYNAMIC%dynamic_IW4)
        close(iunitS + fstrDYNAMIC%dynamic_IW5)
        close(iunitS + fstrDYNAMIC%dynamic_IW6)
        close(iunitS + fstrDYNAMIC%dynamic_IW7)
        close(iunitS + fstrDYNAMIC%dynamic_IW8)
        close(iunitS + fstrDYNAMIC%dynamic_IW9)
      enddo
      if( write_energy ) close(fstrDYNAMIC%dynamic_IW10)
      if( allocated(monit_units) ) deallocate(monit_units)
    endif
    !C-- end of finalization

    call fstr_dynamic_finalize( fstrDYNAMIC )
    call hecMAT_finalize( hecMAT )

    deallocate( fstrEIG%mass )

  end subroutine fstr_solve_DYNAMIC

end module fstr_solver_dynamic
