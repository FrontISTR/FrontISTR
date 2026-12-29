!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
module m_fstr_main

  use hecmw
  use m_fstr
  use m_hecmw2fstr_mesh_conv
  use m_fstr_setup
  use m_fstr_setup_inp
  use m_fstr_solve_heat
  use m_fstr_solve_nlgeom
  use m_fstr_solve_eigen
  use m_static_echo
  use m_heat_echo
  use m_fstr_precheck
  use m_fstr_rcap_io
  use fstr_solver_dynamic

  type(hecmwST_local_mesh), save             :: hecMESH
  type(hecmwST_matrix), save                 :: hecMAT
  type(fstr_param), target, save             :: fstrPARAM
  type(fstr_solid), save                     :: fstrSOLID
  type(fstr_heat), save                      :: fstrHEAT
  type(fstr_eigen), save                     :: fstrEIG
  type(fstr_dynamic), save                   :: fstrDYNAMIC
  type(hecmwST_result_data), save            :: fstrRESULT
  type(fstr_couple), save                    :: fstrCPL
  type(fstr_freqanalysis), save              :: fstrFREQ
  character(len=HECMW_NAME_LEN)              :: name_ID

contains

  subroutine fstr_main() bind(C,NAME='fstr_main')
    implicit none
    real(kind=kreal) :: T1, T2, T3

    T1=0.0d0; T2=0.0d0; T3=0.0d0

    ! =============== INITIALIZE ===================

    call hecmw_init
    myrank = hecmw_comm_get_rank()
    nprocs = hecmw_comm_get_size()

    T1 = hecmw_Wtime()

    name_ID = 'fstrMSH'
    call hecmw_get_mesh( name_ID , hecMESH )

    if( hecMESH%contact_pair%n_pair > 0 ) then
      paraContactFlag = .true.
      if( myrank == 0 ) then
        print *,'paraContactFlag',paraContactFlag
      endif
    endif

    call hecmw2fstr_mesh_conv( hecMESH )

    call fstr_init

    call fstr_rcap_initialize( hecMESH, fstrPARAM, fstrCPL )

    T2 = hecmw_Wtime()

    ! =============== ANALYSIS =====================

    select case( fstrPARAM%solution_type )
      case( kstSTATIC )
        call fstr_static_analysis
      case( kstDYNAMIC )
        call fstr_dynamic_analysis
      case( kstEIGEN )
        call fstr_eigen_analysis
      case( kstHEAT )
        call fstr_heat_analysis
      case( kstSTATICEIGEN )
        call fstr_static_eigen_analysis
    end select

    T3 = hecmw_Wtime()

    if(hecMESH%my_rank==0) then
      write(*,*)
      write(*,*)           '===================================='
      write(*,'(a,f10.2)') '    TOTAL TIME (sec) :', T3 - T1
      write(*,'(a,f10.2)') '           pre (sec) :', T2 - T1
      write(*,'(a,f10.2)') '         solve (sec) :', T3 - T2
      write(*,*)           '===================================='

      write(IMSG,*)           '===================================='
      write(IMSG,'(a,f10.2)') '    TOTAL TIME (sec) :', T3 - T1
      write(IMSG,'(a,f10.2)') '           pre (sec) :', T2 - T1
      write(IMSG,'(a,f10.2)') '         solve (sec) :', T3 - T2
      write(IMSG,*)           '===================================='
    endif

    ! =============== FINALIZE =====================

    call fstr_rcap_finalize( fstrPARAM, fstrCPL )
    call fstr_finalize()
    call hecmw_dist_free(hecMESH)
    call hecmw_finalize
    if(hecMESH%my_rank==0) write(*,*) 'FrontISTR Completed !!'

  end subroutine fstr_main

  !=============================================================================!
  !> Initializer                                                                !
  !=============================================================================!

  subroutine fstr_init
    implicit none

    ! set pointer to null
    call hecmw_nullify_matrix     ( hecMAT      )
    call hecmw_nullify_result_data( fstrRESULT  )
    call fstr_init_file

    ! ------- initial value setting -------------
    call hecmw_mat_init_param( hecMAT )
    ! -1 = not given; fstr_mat_resolve_recyclepre sets the default
    call hecmw_mat_set_maxrecycle_precond( hecMAT, -1 )
    call fstr_param_init( fstrPARAM, hecMESH )

    call fstr_solid_init( fstrSOLID )
    call fstr_eigen_init( fstrEIG )
    call fstr_heat_init ( fstrHEAT  )
    call fstr_dynamic_init( fstrDYNAMIC  )

    ! ------- scan cnt file -------------
    call fstr_init_condition

    ! ------- hecMAT setting -------------
    call hecmw_mat_con(hecMESH, hecMAT, kstHEAT == fstrPARAM%solution_type)
    if( kstHEAT == fstrPARAM%solution_type ) then
      hecMAT%NDOF = 1
    else
      hecMAT%NDOF = hecMESH%n_dof
    end if

    call hecMAT_init( hecMAT )
  end subroutine fstr_init

  !------------------------------------------------------------------------------
  !> Open all files preparing calculation
  subroutine fstr_init_file
    implicit none
    character(len=HECMW_FILENAME_LEN) :: s, r
    character(len=HECMW_FILENAME_LEN) :: stafileNAME
    character(len=HECMW_FILENAME_LEN) :: logfileNAME
    character(len=HECMW_FILENAME_LEN) :: msgfileNAME
    character(len=HECMW_FILENAME_LEN) :: dbgfileNAME
    integer :: stat, flag, limit, irank

    ! set file name --------------------------------
    call hecmw_ctrl_is_subdir( flag, limit )
    write(s,*) myrank
    if( flag == 0 ) then
      write( logfileNAME, '(a,a)') trim(adjustl(s)), '.log'
      logfileNAME = adjustl(logfileNAME)
      write( dbgfileNAME, '(a,a)') 'FSTR.dbg.', trim(adjustl(s))
      dbgfileNAME = adjustl(dbgfileNAME)
    else
      if( nprocs > limit ) then
        irank = myrank / limit
        write(r,*) irank
        write( logfileNAME, '(a,a,a,a,a)') 'LOG/TRUNK', trim(adjustl(r)), '/', trim(adjustl(s)), '.log'
        logfileNAME = adjustl(logfileNAME)
        call hecmw_ctrl_make_subdir( logfileNAME, stat )
        if( stat /= 0 ) call fstr_setup_util_err_stop( '### Cannot create directory' )
        write( dbgfileNAME, '(a,a,a,a,a)') 'DBG/TRUNK', trim(adjustl(r)), '/', 'FSTR.dbg.', trim(adjustl(s))
        dbgfileNAME = adjustl(dbgfileNAME)
        call hecmw_ctrl_make_subdir( dbgfileNAME, stat )
        if( stat /= 0 ) call fstr_setup_util_err_stop( '### Cannot create directory' )
      else
        write( logfileNAME, '(a,a,a)') 'LOG/', trim(adjustl(s)), '.log'
        logfileNAME = adjustl(logfileNAME)
        call hecmw_ctrl_make_subdir( logfileNAME, stat )
        if( stat /= 0 ) call fstr_setup_util_err_stop( '### Cannot create directory' )
        write( dbgfileNAME, '(a,a,a)') 'DBG/', 'FSTR.dbg.', trim(adjustl(s))
        dbgfileNAME = adjustl(dbgfileNAME)
        call hecmw_ctrl_make_subdir( dbgfileNAME, stat )
        if( stat /= 0 ) call fstr_setup_util_err_stop( '### Cannot create directory' )
      endif
    endif
    stafileNAME = 'FSTR.sta'
    msgfileNAME = 'FSTR.msg'

    ! open & opening message out -------------------
    ! MSGFILE
    if( myrank == 0) then
      open(IMSG, file=msgfileNAME, status='replace', iostat=stat)
      if( stat /= 0 ) then
        call fstr_setup_util_err_stop( '### Cannot open message file :'//msgfileNAME )
      endif
      write(IMSG,*) ':========================================:'
      write(IMSG,*) ':**   BEGIN FSTR Structural Analysis   **:'
      write(IMSG,*) ':========================================:'
      write(IMSG,*) '        Total no. of processors: ',nprocs
      write(IMSG,*)
      write(IMSG,*)
      write(IMSG,*)
      write(IMSG,*) ' *    STAGE Initialization and input   **'
    endif

    ! LOGFILE & STAFILE
    open (ILOG, file = logfileNAME, status = 'replace', iostat=stat )
    if( stat /= 0 ) then
      call fstr_setup_util_err_stop( '### Cannot open log file :'//logfileNAME )
    endif

    if( myrank == 0 ) then
      open (ISTA,file = stafileNAME, status = 'replace', iostat=stat )
      write(ISTA,'(''####'',a80)') stafileNAME
      if( stat /= 0 ) then
        call fstr_setup_util_err_stop( '### Cannot open status file :'//stafileNAME )
      endif
    endif

    open (IDBG,file = dbgfileNAME, status = 'replace', iostat=stat)
    write(IDBG,'(''####'',a80)') dbgfileNAME
    if( stat /= 0 ) then
      call fstr_setup_util_err_stop( '### Cannot open debug file :'//dbgfileNAME )
    endif
  end subroutine fstr_init_file

  !------------------------------------------------------------------------------
  !> Read in control file and do all preparation
  subroutine fstr_init_condition
    implicit none
    character(len=HECMW_FILENAME_LEN) :: cntfileNAME

    name_ID='fstrCNT'
    call hecmw_ctrl_get_control_file( name_ID, cntfileNAME )

    ! loading boundary conditions etc. from fstr control file or nastran mesh file
    ! and setup parameters ...
    if( fstr_ctrl_is_inp_file( cntfileNAME ) ) then
      call fstr_setup_inp( cntfileNAME, hecMESH, hecMAT, fstrPARAM, fstrSOLID, fstrEIG, fstrHEAT, fstrDYNAMIC, fstrCPL, &
        fstrFREQ )
    else
      call fstr_setup( cntfileNAME, hecMESH, hecMAT, fstrPARAM, fstrSOLID, fstrEIG, fstrHEAT, fstrDYNAMIC, fstrCPL, fstrFREQ )
    endif

    call fstr_input_precheck( hecMESH, hecMAT, fstrSOLID, fstrPARAM )

    if( myrank == 0) write(*,*) 'fstr_setup: OK'
    write(ILOG,*) 'fstr_setup: OK'
    call flush(6)

  end subroutine fstr_init_condition

  !=============================================================================!
  !> Master subroutine of linear/nonlinear static analysis                      !
  !=============================================================================!

  subroutine fstr_static_analysis
    implicit none

    if( fstrPARAM%fg_echo.eq.1 ) call fstr_echo(hecMESH)

    if(myrank .EQ. 0) then
      write(IMSG,*)
      write(IMSG,*)
      write(IMSG,*)
    endif

    if( fstrPARAM%nlgeom ) then
      if( myrank == 0)  write(IMSG,*) ' ***   STAGE Non Linear static analysis   **'
    else
      if( myrank == 0 ) write(IMSG,*) ' ***   STAGE Linear static analysis   **'
    endif

    call fstr_solve_NLGEOM( hecMESH, hecMAT, fstrSOLID, fstrPARAM )

    call fstr_solid_finalize( fstrSOLID )

  end subroutine fstr_static_analysis

  !=============================================================================!
  !> Master subroutine of eigen analysis                                        !
  !=============================================================================!

  subroutine fstr_eigen_analysis
    use hecmw
    use m_fstr
    implicit none

    if( fstrPARAM%fg_echo.eq.1 ) call fstr_echo(hecMESH)
    if(myrank .EQ. 0) then
      write(IMSG,*)
      write(IMSG,*)
      write(IMSG,*)
      write(IMSG,*) ' ***   STAGE Eigenvalue analysis     **'
    endif

    call fstr_solve_EIGEN( hecMESH, hecMAT, fstrEIG, fstrSOLID, fstrRESULT, fstrPARAM )

  end subroutine fstr_eigen_analysis

  !=============================================================================!
  !> Master subroutine of heat analysis                                         !
  !=============================================================================!

  subroutine fstr_heat_analysis
    implicit none

    if( fstrPARAM%fg_echo.eq.1 ) call heat_echo(fstrPARAM,hecMESH,fstrHEAT)
    if(myrank .EQ. 0) then
      write(IMSG,*)
      write(IMSG,*)
      write(IMSG,*)
      write(IMSG,*) ' ***   STAGE Heat analysis    **'
    endif

    call fstr_solve_HEAT( hecMESH, hecMAT, fstrSOLID, fstrRESULT, fstrPARAM, fstrHEAT )

  end subroutine fstr_heat_analysis

  !=============================================================================!
  !> Master subroutine of dynamic analysis                                      !
  !=============================================================================!

  subroutine fstr_dynamic_analysis
    implicit none

    if( fstrPARAM%fg_echo.eq.1 ) call fstr_echo(hecMESH)

    if(myrank == 0) then
      write(IMSG,*)
      write(IMSG,*)
      write(IMSG,*)
      if( fstrPARAM%nlgeom ) then
        write(IMSG,*) ' ***   STAGE Nonlinear dynamic analysis   **'
      else
        write(IMSG,*) ' ***   STAGE Linear dynamic analysis   **'
      endif
    endif

    if( fstrFREQ%solves_modes ) call fstr_frequency_modes
    call fstr_solve_dynamic( hecMESH, hecMAT, fstrSOLID, fstrEIG, &
      fstrDYNAMIC, fstrPARAM, fstrCPL, fstrFREQ )

  end subroutine fstr_dynamic_analysis

  !> Eigen analysis whose modes the frequency response analysis of the same run superposes. The mode shapes are not
  !> written, since the numbers of their files are those of the sampling points of the response.
  subroutine fstr_frequency_modes
    implicit none
    integer(kind=kint) :: fg_result, fg_visual

    if(myrank == 0) then
      write(IMSG,*) ' ***   Eigenvalue analysis before the frequency response analysis  **'
      write(*,*) ' ***   Eigenvalue analysis before the frequency response analysis  **'
      write(*,*) 'The mode shapes are not written to the result files.'
    endif
    fg_result = fstrPARAM%fg_result
    fg_visual = fstrPARAM%fg_visual
    fstrPARAM%fg_result = kOFF
    fstrPARAM%fg_visual = kOFF
    call fstr_solve_EIGEN( hecMESH, hecMAT, fstrEIG, fstrSOLID, fstrRESULT, fstrPARAM )
    fstrPARAM%fg_result = fg_result
    fstrPARAM%fg_visual = fg_visual

  end subroutine fstr_frequency_modes

  !=============================================================================!
  !> Master subroutine of static -> eigen analysis                              !
  !=============================================================================!

  subroutine fstr_static_eigen_analysis
    implicit none

    if( fstrPARAM%fg_echo==1 ) call fstr_echo(hecMESH)

    if(myrank == 0) then
      write(IMSG,*)
      write(IMSG,*)
      write(IMSG,*)
      write(IMSG,*) ' ***   STAGE Static -> Eigen analysis   **'
      write(*,*) ' ***   STAGE Static -> Eigen analysis   **'
      write(IMSG,*)
      write(IMSG,*) ' ***   Stage 1: Nonlinear static analysis  **'
      write(*,*) ' ***   Stage 1: Nonlinear static analysis   **'
    endif

    call fstr_check_eigen_contact( hecMESH, fstrSOLID, fstrPARAM )
    call fstr_solve_NLGEOM( hecMESH, hecMAT, fstrSOLID, fstrPARAM )

    if(myrank == 0) then
      write(IMSG,*)
      write(IMSG,*) ' ***   Stage 2: Eigenvalue analysis  **'
      write(*,*)
      write(*,*) ' ***   Stage 2: Eigenvalue analysis   **'
    endif

    if( .not. fstrPARAM%nlgeom ) call fstr_set_eigen_preload( fstrSOLID, fstrEIG )
    call fstr_solve_EIGEN( hecMESH, hecMAT, fstrEIG, fstrSOLID, fstrRESULT, fstrPARAM )

    call fstr_solid_finalize( fstrSOLID )

  end subroutine fstr_static_eigen_analysis

  !=============================================================================!
  !> Finalizer                                                                  !
  !=============================================================================!

  subroutine fstr_finalize
    implicit none

    if( myrank == 0 ) then
      write(IMSG,*)
      write(IMSG,*)
      write(IMSG,*)
      write(IMSG,*) ':========================================:'
      write(IMSG,*) ':**            END of FSTR             **:'
      write(IMSG,*) ':========================================:'
      close(IMSG)
      close(ISTA)
    endif

    call fstr_solid_finalize( fstrSOLID )
    call hecMAT_finalize( hecMAT )

    close(ILOG)
    close(IDBG)
  end subroutine fstr_finalize

end module m_fstr_main
