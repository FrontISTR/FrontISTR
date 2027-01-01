!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> \brief This module contains steady state frequency analysis
module fstr_frequency_analysis

  use m_fstr
  use m_fstr_CreateMatrix_and_DampingForce
  use m_fstr_AddBC
  use m_fstr_spring
  use m_fstr_EIG_setMASS
  use m_fstr_NodalKinematics
  use m_fstr_Update
  use m_fstr_Residual, only: fstr_Update_REACTION_SPC
  use m_fstr_NodalStress
  use m_make_result
  use m_hecmw2fstr_mesh_conv
  use hecmw_setup_util, only: node_global_to_local
  use hecmw_ebc_defer
  use m_solve_LINEQ !for the quasi-static displacement of !FACCELERATION

  implicit none

contains

  subroutine fstr_solve_frequency_analysis(hecMESH, hecMAT, fstrSOLID, fstrEIG,  &
      fstrDYNAMIC, fstrPARAM, fstrFREQ)
    !C
    !C-- global variable
    !C
    type(hecmwST_local_mesh)             :: hecMESH
    type(hecmwST_matrix)                 :: hecMAT
    type(fstr_eigen)                     :: fstrEIG
    type(fstr_solid)                     :: fstrSOLID
    type(fstr_param)                     :: fstrPARAM
    type(fstr_dynamic)                   :: fstrDYNAMIC
    type(fstr_freqanalysis)              :: fstrFREQ

    !C
    !C-- local variable
    !C
    integer(kind=kint)            :: numnode, numelm, startmode, endmode, nummode, ndof, im, vistype
    integer(kind=kint)            :: numfreq, idnode, numdisp, imonit, nmonit, monitnode(1)
    integer(kind=kint)            :: freqiout(3)
    integer(kind=kint)            :: ierr
    integer(kind=kint), parameter :: ilogin = 9056
    real(kind=kreal), allocatable :: eigenvalue(:), loadvecRe(:), loadvecIm(:)
    real(kind=kreal), allocatable :: bjre(:), bjim(:)
    real(kind=kreal), allocatable :: dispRe(:), dispIm(:), velRe(:), velIm(:), accRe(:), accIm(:)
    real(kind=kreal), allocatable :: usRe(:), usIm(:)           !quasi-static displacement of !FACCELERATION
    real(kind=kreal), allocatable :: totloadRe(:), totloadIm(:) !!FLOAD plus the load of !FACCELERATION
    real(kind=kreal), allocatable :: points(:)                  !frequency of each sampling point
    real(kind=kreal)              :: freq, omega, val, dx, dy, dz, f_start, f_end
    real(kind=kreal)              :: t_start, t_end, time, dxi, dyi, dzi
    complex(kind=kreal)           :: eiwt  !exp(i*omega*time)
    logical                       :: isacc !.true. if !FACCELERATION is given
    type(fstr_freqanalysis_data)  :: freqData

    numnode   = hecMESH%n_node
    numelm    = hecMESH%n_elem
    ndof      = hecMESH%n_dof
    startmode = fstrFREQ%start_mode
    endmode   = fstrFREQ%end_mode
    if( fstrFREQ%solves_modes ) then
      call checkSolvedModes(fstrEIG, fstrFREQ)
      startmode = 1
      endmode   = fstrEIG%nget
    end if
    nummode   = endmode - startmode +1

    freqData%numMode    = nummode
    freqData%numNodeDOF = numnode*ndof
    allocate(freqData%eigOmega(nummode))
    allocate(freqData%eigVector(numnode*ndof, nummode))
    allocate(freqData%dampRatio(nummode))

    call setupFREQParam(fstrDYNAMIC, f_start, f_end, numfreq, freqData%rayAlpha, freqData%rayBeta, idnode, vistype, freqiout)
    call setupOutputItem(fstrSOLID, freqiout)

    monitnode(1) = idnode
    imonit       = 0
    if( node_global_to_local(hecMESH, monitnode, 1) == 1 ) then
      if( monitnode(1) <= hecMESH%nn_internal ) imonit = monitnode(1)  !monitor is reported by the rank owning it
    end if
    nmonit = 0
    if( imonit > 0 ) nmonit = 1
    call hecmw_allreduce_I1(hecMESH, nmonit, hecmw_sum)
    if( nmonit == 0 ) then
      if( myrank == 0 ) then
        write(*,   *) "Error: monitor node not found:", idnode
        write(ilog,*) "Error: monitor node not found:", idnode
      end if
      call hecmw_abort( hecmw_comm_get_comm() )
    end if

    if( myrank == 0 ) then
      write(*,*) "Rayleigh alpha:", freqData%rayAlpha
      write(*,*) "Rayleigh beta:", freqData%rayBeta
      write(ilog,*) "Rayleigh alpha:", freqData%rayAlpha
      write(ilog,*) "Rayleigh beta:", freqData%rayBeta
    end if


    allocate(eigenvalue(nummode))
    allocate(loadvecRe(numnode*ndof))
    allocate(loadvecIm(numnode*ndof))
    allocate(bjre(nummode))
    allocate(bjim(nummode))
    allocate(dispRe(numnode*ndof))
    allocate(dispIm(numnode*ndof))
    allocate(velRe(numnode*ndof))
    allocate(velIm(numnode*ndof))
    allocate(accRe(numnode*ndof))
    allocate(accIm(numnode*ndof))
    allocate(usRe(numnode*ndof))
    allocate(usIm(numnode*ndof))
    allocate(totloadRe(numnode*ndof))
    allocate(totloadIm(numnode*ndof))

    loadvecRe(:) = 0.0D0
    loadvecIm(:) = 0.0D0
    usRe(:)      = 0.0D0
    usIm(:)      = 0.0D0

    if( myrank == 0 ) then
      write(*,*) "--frequency analysis--"
      if( .not. fstrFREQ%solves_modes ) then
        write(*,   *) "read from=", trim(fstrFREQ%eigenlog_filename)
        write(ilog,*) "read from=", trim(fstrFREQ%eigenlog_filename)
      end if
      write(*,   *) "start mode=", startmode
      write(ilog,*) "start mode=", startmode
      write(*,   *) "end mode=", endmode
      write(ilog,*) "end mode=", endmode
    end if
    if( fstrFREQ%solves_modes ) then
      freqData%eigOmega(:)    = sqrt(max(fstrEIG%eigval(startmode:endmode), 0.0D0))
      freqData%eigVector(:,:) = fstrEIG%eigvec(1:numnode*ndof, startmode:endmode)
      do im=1, nummode
        call hecmw_update_R(hecMESH, freqData%eigVector(:,im), numnode, ndof)  !the external nodes are not set
      end do
    else
      open(unit=ilogin, file=trim(fstrFREQ%eigenlog_filename), status="OLD", action="READ", iostat=ierr)
      if( ierr /= 0 ) then
        if( myrank == 0 ) write(*,*) "Error: cannot open eigenlog file: ", trim(fstrFREQ%eigenlog_filename)
        call hecmw_abort( hecmw_comm_get_comm() )
      endif
      call read_eigen_values(ilogin, startmode, endmode, eigenvalue, freqData%eigOmega)
      !call read_eigen_vector(ilogin, startmode, endmode, ndof, numnode, freqData%eigVector)
      close(ilogin)

      call read_eigen_vector_res(hecMESH, startmode, endmode, ndof, numnode, freqData%eigVector)
    end if

    call setupModalDamping(fstrFREQ, startmode, endmode, freqData)

    call extract_surf2node(hecMESH, fstrFREQ, loadvecRe, loadvecIm)
    call assemble_nodeload(hecMESH, fstrFREQ, ndof, loadvecRe, loadvecIm)

    !acceleration input (relative motion method)
    !  the displacement is u = -us/omega^2 + (relative response by the modes), where us is
    !  the quasi-static displacement with the acceleration amplitude given as the displacement
    !  of the excited DOFs.
    !  without !FACCELERATION, the analysis follows the same path as before.
    isacc = fstrFREQ%FACC_ngrp_tot > 0
    if( isacc ) then
      !the modes must be fixed at the excited DOFs
      call checkAccelerationDOF(hecMESH, fstrFREQ, freqData)
      if( myrank == 0 ) write(*,*) "calc quasi-static displacement of acceleration input"
      !us for the real part (LOAD CASE=1) and the imaginary part (LOAD CASE=2) of the amplitude
      call calcQuasiStaticDisp(hecMESH, hecMAT, fstrSOLID, fstrPARAM, fstrFREQ, kFLOADCASE_RE, usRe)
      call calcQuasiStaticDisp(hecMESH, hecMAT, fstrSOLID, fstrPARAM, fstrFREQ, kFLOADCASE_IM, usIm)
    end if

    if( myrank == 0 ) write(*,*) "calc mass matrix"
    call calcMassMatrix(fstrPARAM, hecMESH, hecMAT, fstrSOLID, fstrEIG)
    if( myrank == 0 ) write(*,*) "scale eigenvector"
    call scaleEigenVector(hecMESH, fstrEIG, ndof*numnode, nummode, freqData%eigVector)

    if( fstrFREQ%bias > 0.0D0 ) then
      call setupBiasedPoints(fstrEIG%is_free, freqData, f_start, f_end, fstrFREQ%bias, numfreq, points)
    else
      allocate(points(numfreq))
      do im=1, numfreq
        points(im) = (f_end-f_start)/dble(numfreq)*dble(im) + f_start
      end do
    end if

    if( myrank == 0 ) then
      write(*,   *) "start frequency:", f_start
      write(ilog,*) "start frequency:", f_start
      write(*,   *) "end frequency:", f_end
      write(ilog,*) "end frequency:", f_end
      write(*   ,*) "number of the sampling points", numfreq
      write(ilog,*) "number of the sampling points", numfreq
      write(*   ,*) "monitor nodeid=", idnode
      write(ilog,*) "monitor nodeid=", idnode
    end if

    do im=1, numfreq
      freq  = points(im)
      omega = 2.0D0 * 3.14159265358979D0 * freq

      !load of the relative response: !FLOAD plus the load of !FACCELERATION, which depends on omega
      totloadRe(:) = loadvecRe(:)
      totloadIm(:) = loadvecIm(:)
      if( isacc ) call addAccelerationLoad(fstrEIG, freqData, omega, usRe, usIm, totloadRe, totloadIm)
      call calcFreqCoeff(hecMESH, freqData, totloadRe, totloadIm, omega, bjRe, bjIm)
      call calcDispVector(freqData, bjRe, bjIm, dispRe, dispIm)
      call calcVelVector(freqData, omega, bjRe, bjIm, velRe, velIm)
      call calcAccVector(freqData, omega, bjRe, bjIm, accRe, accIm)
      !absolute response: add the quasi-static part
      !  disp: -us/omega^2, vel: -i*us/omega, acc: us
      if( isacc ) then
        call addQuasiStaticVector(dcmplx(-1.0D0/omega**2, 0.0D0), usRe, usIm, dispRe, dispIm)
        call addQuasiStaticVector(dcmplx(0.0D0, -1.0D0/omega), usRe, usIm, velRe, velIm)
        call addQuasiStaticVector(dcmplx(1.0D0, 0.0D0), usRe, usIm, accRe, accIm)
      end if

      if( imonit > 0 ) then
        dx  = sqrt(dispRe(3*(imonit-1)+1)**2 + dispIm(3*(imonit-1)+1)**2)
        dy  = sqrt(dispRe(3*(imonit-1)+2)**2 + dispIm(3*(imonit-1)+2)**2)
        dz  = sqrt(dispRe(3*(imonit-1)+3)**2 + dispIm(3*(imonit-1)+3)**2)
        val = sqrt(dx**2 + dy**2 + dz**2)
        write(*,    *) freq, "[Hz] : ", val
        write(ilog, *) freq, "[Hz] : ", val
      end if

      if( myrank == 0 ) then
        if(fstrPARAM%fg_result==1) then
          write(*,   *) freq, "[Hz] : ", im, ".res"
          write(ilog,*) freq, "[Hz] : ", im, ".res"
        end if
        if(fstrPARAM%fg_visual==1 .and. vistype==1) then
          write(*,   *) freq, "[Hz] : ", im, ".vis"
          write(ilog,*) freq, "[Hz] : ", im, ".vis"
        end if
      end if
      call output_result(hecMESH, hecMAT, fstrSOLID, fstrDYNAMIC, fstrPARAM, &
        'fstrRES', 'frequency', freq, im, &
        fstrPARAM%fg_result==1, fstrPARAM%fg_visual==1 .and. vistype==1, &
        dispRe, dispIm, velRe, velIm, accRe, accIm)
    end do

    call setupDYNAParam(fstrDYNAMIC, t_start, t_end, freq, numdisp)
    if( myrank == 0 ) then
      write(*,   *) "start time:", t_start
      write(ilog,*) "start time:", t_start
      write(*,   *) "end time:", t_end
      write(ilog,*) "end time:", t_end
      write(*,   *) "frequency:", freq
      write(ilog,*) "frequency:", freq
      write(*,   *) "node id:", idnode
      write(ilog,*) "node id:", idnode
      write(*,   *) "num disp:", numdisp
      write(ilog,*) "num disp:", numdisp
    end if

    !the quasi-static part of the displacement and the velocity is divided by omega
    if( isacc .and. freq <= 0.0D0 ) then
      if( myrank == 0 ) then
        write(*,   *) "Error: !FACCELERATION requires a positive frequency for the time history output"
        write(ilog,*) "Error: !FACCELERATION requires a positive frequency for the time history output"
      end if
      call hecmw_abort( hecmw_comm_get_comm() )
    end if

    omega = 2.0D0 * 3.14159265358979D0 * freq
    !load of the relative response at the frequency of the time history output
    totloadRe(:) = loadvecRe(:)
    totloadIm(:) = loadvecIm(:)
    if( isacc ) call addAccelerationLoad(fstrEIG, freqData, omega, usRe, usIm, totloadRe, totloadIm)
    call calcFreqCoeff(hecMESH, freqData, totloadRe, totloadIm, omega, bjRe, bjIm)

    do im=1, numdisp
      time = (t_end-t_start)/dble(numdisp)*dble(im-1) + t_start
      call calcDispVectorTime(freqData, time, omega, bjRe, bjIm, dispRe, dispIm)
      call calcVelVectorTime(freqData, time, omega, bjRe, bjIm, velRe, velIm)
      call calcAccVectorTime(freqData, time, omega, bjRe, bjIm, accRe, accIm)
      !absolute response: add the quasi-static part multiplied by exp(i*omega*time)
      if( isacc ) then
        eiwt = exp(dcmplx(0.0D0, omega*time))
        call addQuasiStaticVector(eiwt*dcmplx(-1.0D0/omega**2, 0.0D0), usRe, usIm, dispRe, dispIm)
        call addQuasiStaticVector(eiwt*dcmplx(0.0D0, -1.0D0/omega), usRe, usIm, velRe, velIm)
        call addQuasiStaticVector(eiwt, usRe, usIm, accRe, accIm)
      end if
      if( imonit > 0 ) then
        dx  = dispRe(3*(imonit-1)+1)
        dy  = dispRe(3*(imonit-1)+2)
        dz  = dispRe(3*(imonit-1)+3)
        dxi = dispIm(3*(imonit-1)+1)
        dyi = dispIm(3*(imonit-1)+2)
        dzi = dispIm(3*(imonit-1)+3)
      end if

      if( myrank == 0 ) then
        if(fstrPARAM%fg_result==1) then
          write(*,   *) "time=", time, " : ", im, ".res"
          write(ilog,*) "time=", time, " : ", im, ".res"
        end if
        if(fstrPARAM%fg_visual==1 .and. vistype==2) then
          write(*,   *) "time=", time, " : ", im, ".vis"
          write(ilog,*) "time=", time, " : ", im, ".vis"
        end if
      end if
      call output_result(hecMESH, hecMAT, fstrSOLID, fstrDYNAMIC, fstrPARAM, &
        'fstrDYNA', 'TOTALTIME', time, im, &
        fstrPARAM%fg_result==1, fstrPARAM%fg_visual==1 .and. vistype==2, &
        dispRe, dispIm, velRe, velIm, accRe, accIm)
    end do

    deallocate(freqData%eigOmega)
    deallocate(freqData%eigVector)
    deallocate(freqData%dampRatio)
    deallocate(eigenvalue)
    deallocate(loadvecRe)
    deallocate(loadvecIm)
    deallocate(bjre)
    deallocate(bjim)
    deallocate(dispRe)
    deallocate(dispIm)
    deallocate(velRe)
    deallocate(velIm)
    deallocate(accRe)
    deallocate(accIm)
    deallocate(usRe)
    deallocate(usIm)
    deallocate(totloadRe)
    deallocate(totloadIm)
    deallocate(points)

  end subroutine

  !
  ! All the modes of the eigen analysis of the same run are superposed, so all of them must have converged
  ! and be in the range f_min to f_max.
  !
  subroutine checkSolvedModes(fstrEIG, fstrFREQ)
    !---- args
    type(fstr_eigen), intent(in)        :: fstrEIG
    type(fstr_freqanalysis), intent(in) :: fstrFREQ
    !---- vals
    real(kind=kreal), parameter  :: pi  = 3.14159265358979D0
    real(kind=kreal), parameter  :: tol = 1.0D-6 !relative difference of a mode taken as at the bound
    real(kind=kreal)             :: freq
    integer(kind=kint)           :: imode, exit_code
    character(len=HECMW_MSG_LEN) :: msg
    !---- body

    msg = ""
    if( fstrEIG%nconv < fstrEIG%nget ) then
      write(msg,'(a,i0,a,i0,a)') "only the lowest ", fstrEIG%nconv, " of the ", fstrEIG%nget, &
        " modes converged in the eigen analysis"
      exit_code = HECMW_EXIT_NOCONV
    else
      do imode=1, fstrEIG%nget
        freq = sqrt(max(fstrEIG%eigval(imode), 0.0D0))/(2.0D0*pi)
        if( freq >= fstrFREQ%f_min*(1.0D0-tol) .and. freq*(1.0D0-tol) <= fstrFREQ%f_max ) cycle
        write(msg,'(a,i0,a,1pe12.5,a)') "the mode ", imode, " of", freq, &
          " Hz is outside the range of *FREQUENCY, and leaving out a mode is not supported yet"
        exit_code = HECMW_EXIT_INPUT
        exit
      end do
    end if
    if( msg == "" ) return
    if( myrank == 0 ) then
      write(*,   *) "Error: the frequency response is not computed, since "//trim(msg)
      write(ilog,*) "Error: the frequency response is not computed, since "//trim(msg)
    end if
    call fstr_abort( exit_code )
  end subroutine

  !
  ! Sampling points that include f_start, f_end and the natural frequencies between them.
  ! Each interval of them has numfreq points with both ends, concentrated about the ends by bias
  ! (1: equally spaced). numfreq is replaced by the number of all the points.
  !
  subroutine setupBiasedPoints(is_free, freqData, f_start, f_end, bias, numfreq, points)
    !---- args
    logical, intent(in)                        :: is_free !.true. if the model has rigid body modes
    type(fstr_freqanalysis_data), intent(in)   :: freqData
    real(kind=kreal), intent(in)               :: f_start
    real(kind=kreal), intent(in)               :: f_end
    real(kind=kreal), intent(in)               :: bias
    integer(kind=kint), intent(inout)          :: numfreq
    real(kind=kreal), allocatable, intent(out) :: points(:)
    !---- vals
    real(kind=kreal), parameter  :: pi  = 3.14159265358979D0
    real(kind=kreal), parameter  :: tol = 1.0D-6 !relative difference of the frequencies taken as the same
    real(kind=kreal)             :: ends(freqData%numMode+2), omega, c, x
    integer(kind=kint)           :: n, nend, imode, i, j
    character(len=HECMW_MSG_LEN) :: msg
    !---- body

    !ends of the intervals. repeated natural frequencies are taken once
    nend    = 1
    ends(1) = f_start
    do imode=1, freqData%numMode
      x = freqData%eigOmega(imode)/(2.0D0*pi)
      if( x <= ends(nend)*(1.0D0+tol) .or. x >= f_end*(1.0D0-tol) ) cycle
      nend = nend + 1
      ends(nend) = x
    end do
    if( f_end > ends(nend)*(1.0D0+tol) ) then
      nend = nend + 1
      ends(nend) = f_end
    end if

    n = numfreq
    numfreq = (nend-1)*(n-1) + 1
    allocate(points(numfreq))
    points(1) = ends(1)
    do i=1, nend-1
      do j=1, n-1
        x = 2.0D0*dble(j)/dble(n-1) - 1.0D0
        points((i-1)*(n-1)+j+1) = 0.5D0*(ends(i)+ends(i+1)) &
          + 0.5D0*(ends(i+1)-ends(i))*sign(abs(x)**(1.0D0/bias), x)
      end do
      points(i*(n-1)+1) = ends(i+1)
    end do

    !the response is infinite at the natural frequency of a mode without damping, and at 0 Hz of the rigid body modes
    msg = ""
    if( is_free .and. f_start <= 0.0D0 ) &
      msg = "Error: the response at 0 Hz is infinite, since the model is not fixed. Start the frequency range above 0"
    do imode=1, freqData%numMode
      if( msg /= "" ) exit
      omega = freqData%eigOmega(imode)
      c = freqData%rayAlpha + freqData%rayBeta*omega**2 + 2.0D0*freqData%dampRatio(imode)*omega
      if( c > 0.0D0 .or. .not. any(abs(2.0D0*pi*points(:) - omega) <= tol*omega) ) cycle
      write(msg,'(a,1pe12.5,a)') "Error: the response at the natural frequency", omega/(2.0D0*pi), &
        " Hz is infinite, since the mode has no damping"
    end do
    if( msg /= "" ) then
      if( myrank == 0 ) then
        write(*,   *) trim(msg)
        write(ilog,*) trim(msg)
      end if
      call fstr_abort( HECMW_EXIT_MODEL )
    end if
  end subroutine

  subroutine read_eigen_values(logfile, startmode, endmode, eigenvalue, anglfreq)
    !---- args
    integer(kind=kint), intent(in)  :: logfile
    integer(kind=kint), intent(in)  :: startmode
    integer(kind=kint), intent(in)  :: endmode
    real(kind=kreal), intent(inout) :: eigenvalue(:) !intend(endmode-startmode+1)
    real(kind=kreal), intent(inout) :: anglfreq(:)
    !---- vals
    integer(kind=kint)           :: im, endflag, id
    character(len=HECMW_MSG_LEN) :: line
    real(kind=kreal)             :: freq
    !---- body

    rewind(logfile)
    endflag = 0
    !Find eigenvalue header.
    do
      read(logfile, '(A80)', err=119) line
      if(trim(adjustl(line)) == "NO.  EIGENVALUE  FREQUENCY   (HZ)        X           Y           Z           X") then
        endflag = 1
        exit
      end if
    end do
    read(logfile, '(A80)') line
    !read eigenvalue
    do im=1, startmode-1
      read(logfile, '(A80)') line
    end do
    do im=1, (endmode-startmode+1)
      read(logfile, '(i5,3e12.4,a)', err=119) id, eigenvalue(im), anglfreq(im), freq, line
    end do
    return

    !error handling
    119 write(*,*) "Error to find eigenvalue information from logfile"
    write(ilog,*) "Error to find eigenvalue information from logfile"
    stop
  end subroutine

  subroutine read_eigen_vector(logfile, startmode, endmode, numdof, numnode, eigenvector)
    !---- args
    integer(kind=kint), intent(in)  :: logfile
    integer(kind=kint), intent(in)  :: startmode
    integer(kind=kint), intent(in)  :: endmode
    integer(kind=kint), intent(in)  :: numdof
    integer(kind=kint), intent(in)  :: numnode
    real(kind=kreal), intent(inout) :: eigenvector(:, :) !intend (numdof*NN,nmode)
    !---- vals
    integer(kind=kint)           :: im, in, gblid, j, idx
    real(kind=kreal)             :: vec(6)
    character(len=HECMW_MSG_LEN) :: line
    !---- body

    rewind(logfile)
    !Find first eigenvector header
    do im=1, startmode-1
      do
        read(logfile, '(a80)', err=119, end=119) line
        if(line(1:9) == " Mode No.") then
          exit ! goto next mode
        end if
      end do
    end do

    !read eigenvector
    do im=1, (endmode-startmode+1)
      !find header
      do
        read(logfile, '(a80)', err=119, end=119) line
        if(line(1:9) == " Mode No.") then
          exit !find eigenmode
        end if
      end do

      read(logfile, '(a80)', err=119) line
      read(logfile, '(a80)', err=119) line
      read(logfile, '(a80)', err=119) line
      read(logfile, '(a80)', err=119) line
      !read eigenvector component
      do in=1, numnode
        select case(numdof)
          case(2)
            read(logfile, '(i10,2e12.4)', err=119) gblid, (vec(j), j=1,2)

          case(3)
            !read(logfile, '(i10,3e12.4)', ERR=119) gblid, (vec(j), j=1,3)
            read(logfile, '(i10,3e16.8)', err=119) gblid, (vec(j), j=1,3)

          case(6)
            read(logfile, '(i10,6e12.4)', err=119) gblid, (vec(j), j=1,6)
          case default
            !error
            goto 119
        end select

        do j=1, numdof
          idx = (in-1)*numdof + j
          eigenvector(idx,im) = vec(j)
        end do
      end do
    end do
    return

    !error handling
    119 write(*,*) "Error to find eigenvector from logfile"
    write(ilog,*) "Error to find eigenvector from logfile"
    stop

  end subroutine

  subroutine read_eigen_vector_res(hecMESH, startmode, endmode, numdof, numnode, eigenvector)
    !---- args
    type(hecmwST_local_mesh), intent(in) :: hecMESH
    integer(kind=kint), intent(in)       :: startmode
    integer(kind=kint), intent(in)       :: endmode
    integer(kind=kint), intent(in)       :: numdof
    integer(kind=kint), intent(in)       :: numnode
    real(kind=kreal), intent(inout)      :: eigenvector(:, :) !intend (numdof*NN,nmode)
    !---- vals
    integer(kind=kint)            :: imode, idx, ind, a, b, nallcomp, j
    type(hecmwST_result_data)     :: eigenres
    character(len=HECMW_NAME_LEN) :: name
    !---- body

    name = 'result-in'
    do imode=startmode, endmode
      call nullify_result_data(eigenres)
      call hecmw_result_read_by_name(hecMESH, name, imode, eigenres)

      nallcomp = 0
      do ind=1,eigenres%nn_component
        nallcomp = nallcomp + eigenres%nn_dof(ind)
      end do

      idx = imode - startmode + 1
      do ind=1, numnode
        do j=1, numdof
          a = (ind-1)*nallcomp + j  !src vector index
          b = (ind-1)*numdof   + j
          eigenvector(b,idx) = eigenres%node_val_item(a)
        end do
      end do
      call free_result_data(eigenres)
    end do

  contains

    subroutine free_result_data(res)
      !---- args
      type(hecmwST_result_data) :: res
      !---- vals
      !---- body
      if(associated(res%nn_dof))        deallocate(res%nn_dof)
      if(associated(res%ne_dof))        deallocate(res%ne_dof)
      if(associated(res%node_label))    deallocate(res%node_label)
      if(associated(res%elem_label))    deallocate(res%elem_label)
      if(associated(res%node_val_item)) deallocate(res%node_val_item)
      if(associated(res%elem_val_item))  deallocate(res%elem_val_item)
    end subroutine

    subroutine nullify_result_data(res)
      !---- args
      type(hecmwST_result_data) :: res
      !---- vals
      !---- body
      nullify(res%nn_dof)
      nullify(res%ne_dof)
      nullify(res%node_label)
      nullify(res%elem_label)
      nullify(res%node_val_item)
      nullify(res%elem_val_item)
    end subroutine


  end subroutine

  !
  ! The displacement, the velocity and the acceleration of the frequency response
  ! analysis are selected by iout_list of !DYNAMIC, and the other items follow
  ! !OUTPUT_RES as in the static and the transient dynamic analysis
  !
  subroutine setupOutputItem(fstrSOLID, iout)
    !---- args
    type(fstr_solid), intent(inout) :: fstrSOLID
    integer(kind=kint), intent(in)  :: iout(3)
    !---- vals
    integer(kind=kint) :: i
    !---- body

    do i=3, 4
      fstrSOLID%output_ctrl(i)%outinfo%on(1)  = (iout(1) == 1)
      fstrSOLID%output_ctrl(i)%outinfo%on(15) = (iout(2) == 1)
      fstrSOLID%output_ctrl(i)%outinfo%on(16) = (iout(3) == 1)
    end do
  end subroutine

  !
  ! Set one phase of the response to fstrSOLID and fstrDYNAMIC, and recover the
  ! strain and the stress of it with the routines of the static analysis.
  ! The incremental form keeps the incompatible mode of the 361 element consistent
  ! with the displacement, as the material is linear elastic here.
  !
  subroutine updateSolidResult(hecMESH, hecMAT, fstrSOLID, fstrDYNAMIC, fstrPARAM, istp, disp, vel, acc)
    !---- args
    type(hecmwST_local_mesh)       :: hecMESH
    type(hecmwST_matrix)           :: hecMAT
    type(fstr_solid)               :: fstrSOLID
    type(fstr_dynamic)             :: fstrDYNAMIC
    type(fstr_param)               :: fstrPARAM
    integer(kind=kint), intent(in) :: istp
    real(kind=kreal), intent(in)   :: disp(:) !intend (numnodeDOF)
    real(kind=kreal), intent(in)   :: vel(:) !intend (numnodeDOF)
    real(kind=kreal), intent(in)   :: acc(:) !intend (numnodeDOF)
    !---- vals
    integer(kind=kint) :: ndof, ntotal, idx
    !---- body

    ndof   = hecMESH%n_dof
    ntotal = ndof*hecMESH%n_node

    idx = 1
    if( fstrDYNAMIC%idx_eqa == 1 .and. istp > 0 ) idx = 2
    fstrDYNAMIC%DISP(1:ntotal,idx) = disp(1:ntotal)
    fstrDYNAMIC%VEL (1:ntotal,idx) = vel(1:ntotal)
    fstrDYNAMIC%ACC (1:ntotal,idx) = acc(1:ntotal)

    hecMAT%X(1:ntotal) = disp(1:ntotal) - fstrSOLID%unode(1:ntotal) - fstrSOLID%dunode(1:ntotal)
    call fstr_apply_solution_increment( hecMESH, fstrSOLID, ndof, hecMAT%X )
    call fstr_UpdateNewton( hecMESH, hecMAT, fstrSOLID, fstrPARAM, 0.0D0, 0.0D0, 1 )
    call fstr_Update_REACTION_SPC( 1, hecMESH, fstrSOLID, fstrDYNAMIC )

    if( ndof == 2 ) then
      call fstr_NodalStress2D( hecMESH, fstrSOLID )
    else if( ndof == 6 ) then
      call fstr_NodalStress6D( hecMESH, fstrSOLID )
    else
      call fstr_NodalStress3D( hecMESH, fstrSOLID )
    end if
  end subroutine

  !
  ! The response is complex, so the real part and the imaginary part are written as
  ! two sets of the same items, distinguished by the label suffix. Both are recovered
  ! once and shared by the result file and the visualization data.
  !
  subroutine output_result(hecMESH, hecMAT, fstrSOLID, fstrDYNAMIC, fstrPARAM, nameid, glabel, gvalue, &
      istp, wres, wvis, dispRe, dispIm, velRe, velIm, accRe, accIm)
    !---- args
    type(hecmwST_local_mesh)       :: hecMESH
    type(hecmwST_matrix)           :: hecMAT
    type(fstr_solid)               :: fstrSOLID
    type(fstr_dynamic)             :: fstrDYNAMIC
    type(fstr_param)               :: fstrPARAM
    character(len=*), intent(in)   :: nameid
    character(len=*), intent(in)   :: glabel
    real(kind=kreal), intent(in)   :: gvalue
    integer(kind=kint), intent(in) :: istp
    logical, intent(in)            :: wres, wvis
    real(kind=kreal), intent(in)   :: dispRe(:), dispIm(:) !intend (numnodeDOF)
    real(kind=kreal), intent(in)   :: velRe(:), velIm(:) !intend (numnodeDOF)
    real(kind=kreal), intent(in)   :: accRe(:), accIm(:) !intend (numnodeDOF)
    !---- vals
    type(hecmwST_result_data)       :: visRe, visIm
    character(len=HECMW_HEADER_LEN) :: header
    character(len=HECMW_MSG_LEN)    :: comment
    character(len=HECMW_NAME_LEN)   :: label, resid
    real(kind=kreal)                :: gval(1)
    integer(kind=kint), allocatable :: node_grp(:), elem_grp(:)
    !---- body

    if( .not. (wres .or. wvis) ) return

    if( wres ) then
      header='*fstrresult'
      comment='frequency_result'
      if( fstrSOLID%output_ctrl(3)%outinfo%grp_id > 0 ) then
        call fstr_get_output_group( hecMESH, fstrSOLID%output_ctrl(3)%outinfo, node_grp, elem_grp )
        call hecmw_result_init(hecMESH, istp, header, comment, node_grp, elem_grp)
      else
        call hecmw_result_init(hecMESH, istp, header, comment)
      endif

      label   = glabel
      gval(1) = gvalue
      call hecmw_result_add(HECMW_RESULT_DTYPE_GLOBAL, 1, label, gval)
    end if

    call updateSolidResult(hecMESH, hecMAT, fstrSOLID, fstrDYNAMIC, fstrPARAM, istp, dispRe, velRe, accRe)
    if( wres ) call fstr_write_result_add(hecMESH, fstrSOLID, istp, '_real', fstrDYNAMIC)
    if( wvis ) call fstr_make_result(hecMESH, fstrSOLID, visRe, istp, gvalue, fstrDYNAMIC, '_real')

    call updateSolidResult(hecMESH, hecMAT, fstrSOLID, fstrDYNAMIC, fstrPARAM, istp, dispIm, velIm, accIm)
    if( wres ) call fstr_write_result_add(hecMESH, fstrSOLID, istp, '_imag', fstrDYNAMIC)
    if( wvis ) call fstr_make_result(hecMESH, fstrSOLID, visIm, istp, gvalue, fstrDYNAMIC, '_imag')

    if( wres ) then
      resid = nameid
      call hecmw_result_write_by_name(resid)
      call hecmw_result_finalize()
    end if

    if( wvis ) then
      call fstr_merge_result(hecMESH, visRe, visIm)
      call hecmw_result_free(visIm)
      call fstr2hecmw_mesh_conv(hecMESH)
      call hecmw_visualize_init
      if( fstrSOLID%output_ctrl(4)%outinfo%grp_id > 0 ) then
        call fstr_get_output_group( hecMESH, fstrSOLID%output_ctrl(4)%outinfo, node_grp, elem_grp )
        call hecmw_visualize( hecMESH, visRe, istp, node_grp, elem_grp )
      else
        call hecmw_visualize( hecMESH, visRe, istp )
      endif
      call hecmw2fstr_mesh_conv(hecMESH)
      call hecmw_result_free(visRe)
    end if
    return
  end subroutine

  subroutine extract_surf2node(hecMESH, freqData, loadvecRe, loadvecIm)
    !---- args
    type(hecmwST_local_mesh), intent(in) :: hecMESH
    type(fstr_freqanalysis), intent(in)  :: freqData
    real(kind=kreal), intent(inout)      :: loadvecRe(:) !intend(numnode*ndof)
    real(kind=kreal), intent(inout)      :: loadvecIm(:) !intend(numnode*ndof)
    !---- vals
    integer(kind=kint)              :: sgrpID, is, ie, ic, nsurf, ic_type
    integer(kind=kint)              :: nn, dof_index, ndof
    integer(kind=kint)              :: i, j, k, l, isn, nsize
    integer(kind=kint)              :: iwk(60), nodLOCAL(20)
    real(kind=kreal)                :: vect(60), xx(20), yy(20), zz(20), forcere(3), forceim(3)
    !---- body

    ndof = 3
    do i=1,freqData%FLOAD_ngrp_tot
      if(freqData%FLOAD_ngrp_TYPE(i) == kFLOADTYPE_SURF) then  !FLOAD type=surface
        sgrpID     = freqData%FLOAD_ngrp_ID(i)
        dof_index  = freqData%FLOAD_ngrp_DOF(i)
        if(dof_index > ndof) cycle
        forcere(:) = 0.0D0
        forceim(:) = 0.0D0
        forcere(dof_index) = freqData%FLOAD_ngrp_valre(i)
        forceim(dof_index) = freqData%FLOAD_ngrp_valim(i)

        is = hecMESH%surf_group%grp_index(sgrpID-1) + 1
        ie = hecMESH%surf_group%grp_index(sgrpID)
        do j=is, ie
          ic      = hecMESH%surf_group%grp_item(2*j-1)
          nsurf   = hecMESH%surf_group%grp_item(2*j)
          ic_type = hecMESH%elem_type(ic)
          nn  = hecmw_get_max_node(ic_type)
          isn = hecMESH%elem_node_index(ic-1)
          do k=1, nn
            nodLOCAL(k) = hecMESH%elem_node_item(isn+k)
            xx(k) = hecMESH%node(3*nodLOCAL(k)-2)
            yy(k) = hecMESH%node(3*nodLOCAL(k)-1)
            zz(k) = hecMESH%node(3*nodLOCAL(k)  )
            do l=1, ndof
              iwk(ndof*(k-1)+l) = ndof*(nodLOCAL(k)-1)+l
            end do
          end do

          call DL_C3_freq(ic_type, nn, xx, yy, zz, nsurf, forcere, vect, nsize)
          do k=1,nsize
            loadvecRe(iwk(k)) = loadvecRe(iwk(k)) + vect(k)
          end do

          call DL_C3_freq(ic_type, nn, xx, yy, zz, nsurf, forceim, vect, nsize)
          do k=1,nsize
            loadvecIm(iwk(k)) = loadvecIm(iwk(k)) + vect(k)
          end do
        end do
      end if
    end do

    return
  end subroutine

  subroutine DL_C3_freq(ETYPE, NN, XX, YY, ZZ, LTYPE, force, VECT, nsize)
    !---- args
    integer(kind=kint), intent(in)    :: ETYPE !--solid element type
    integer(kind=kint), intent(in)    :: NN !--node num
    integer(kind=kint), intent(in)    :: LTYPE !--solid element face
    real(kind=kreal), intent(in)      :: XX(:) !--node x pos
    real(kind=kreal), intent(in)      :: YY(:) !--node y pos
    real(kind=kreal), intent(in)      :: ZZ(:) !--node z pos
    real(kind=kreal), intent(in)      :: force(3) !--node surfforce
    real(kind=kreal), intent(inout)   :: VECT(:)
    integer(kind=kint), intent(inout) :: nsize
    !---- vals
    integer(kind=kint), parameter :: NDOF = 3
    real(kind=kreal)              :: WG, AREA
    integer(kind=kint)            :: NOD(NN)
    real(kind=kreal)              :: elecoord(3, NN), localcoord(3), normal(3)
    real(kind=kreal)              :: H(NN)
    integer(kind=kint)            :: I, IG2, NSUR, SURTYPE
    !---- body

    call getSubFace( ETYPE, LTYPE, SURTYPE, NOD )
    NSUR = getNumberOfNodes( SURTYPE )

    do I=1,NSUR
      elecoord(1,i)=XX(NOD(I))
      elecoord(2,i)=YY(NOD(i))
      elecoord(3,i)=ZZ(NOD(i))
    end do
    nsize         = NN*NDOF
    VECT(1:NSIZE) = 0.0D0
    do IG2=1,NumOfQuadPoints( SURTYPE )
      call getQuadPoint( SURTYPE, IG2, localcoord(1:2) )
      call getShapeFunc( SURTYPE, localcoord(1:2), H(1:NSUR) )

      WG=getWeight( SURTYPE, IG2 )
      normal=SurfaceNormal( SURTYPE, NSUR, localcoord(1:2), elecoord(:,1:NSUR) )
      AREA=dsqrt( dot_product(normal, normal) )
      do I=1,NSUR
        VECT(3*NOD(I)-2)=VECT(3*NOD(I)-2)+AREA*WG*H(I)*force(1)
        VECT(3*NOD(I)-1)=VECT(3*NOD(I)-1)+AREA*WG*H(I)*force(2)
        VECT(3*NOD(I)  )=VECT(3*NOD(I)  )+AREA*WG*H(I)*force(3)
      end do
    end do
  end subroutine

  subroutine assemble_nodeload(hecMESH, freqData, numdof, loadvecRe, loadvecIm)
    !---- args
    type(hecmwST_local_mesh), intent(in) :: hecMESH
    type(fstr_freqanalysis), intent(in)  :: freqData
    integer(kind=kint), intent(in)       :: numdof
    real(kind=kreal), intent(inout)      :: loadvecRe(:)
    real(kind=kreal), intent(inout)      :: loadvecIm(:)
    !---- vals
    integer(kind=kint) :: i, ig, is, ie, in, nodeid, dof_index

    !---- body

    do i=1, freqData%FLOAD_ngrp_tot
      if(freqData%FLOAD_ngrp_TYPE(i) == kFLOADTYPE_NODE) then
        dof_index = freqData%FLOAD_ngrp_DOF(i)
        if(dof_index > numdof) cycle
        ig = freqData%FLOAD_ngrp_ID(i)
        is = hecMESH%node_group%grp_index(ig-1) + 1
        ie = hecMESH%node_group%grp_index(ig)
        do in=is, ie
          nodeid    = hecMESH%node_group%grp_item(in)
          loadvecRe((nodeid-1)*numdof + dof_index) = loadvecRe((nodeid-1)*numdof + dof_index) + freqData%FLOAD_ngrp_valre(i)
          loadvecIm((nodeid-1)*numdof + dof_index) = loadvecIm((nodeid-1)*numdof + dof_index) + freqData%FLOAD_ngrp_valim(i)
        end do
      end if
    end do
    return
  end subroutine

  subroutine calcMassMatrix(fstrPARAM, hecMESH, hecMAT, fstrSOLID, fstrEIG)
    !---- args
    type(fstr_param), intent(in)         :: fstrPARAM
    type(hecmwST_local_mesh), intent(in) :: hecMESH
    type(hecmwST_matrix), intent(inout)  :: hecMAT
    type(fstr_solid), intent(inout)      :: fstrSOLID
    type(fstr_eigen), intent(inout)      :: fstrEIG
    !---- vals
    type(hecmwST_ebc) :: hecEBC
    !---- body


    fstrSOLID%dunode = 0.d0
    call fstr_CreateMatrix_and_DampingForce( hecMESH, hecMAT, fstrSOLID, 0.d0, 0.d0 )
    call hecmw_ebc_init(hecMAT, hecEBC)
    call fstr_AddBC(1, hecMESH, hecMAT, fstrSOLID, fstrPARAM, 2, hecEBC)
    call hecmw_ebc_apply(hecMESH, hecMAT, hecEBC)
    call hecmw_ebc_finalize(hecEBC)

    call setMASS(fstrSOLID, hecMESH, hecMAT, fstrEIG)

  end subroutine

  !
  ! The response to the acceleration input is the quasi-static displacement us, which
  ! satisfies K us = 0 with the input amplitude on the excited DOFs and zero on the other
  ! constrained DOFs, plus the relative response expanded by the modes fixed at the
  ! excited DOFs. us is computed for the part of the amplitude selected by loadcase.
  !
  subroutine calcQuasiStaticDisp(hecMESH, hecMAT, fstrSOLID, fstrPARAM, fstrFREQ, loadcase, us)
    !---- args
    type(hecmwST_local_mesh)             :: hecMESH
    type(hecmwST_matrix)                 :: hecMAT
    type(fstr_solid)                     :: fstrSOLID
    type(fstr_param)                     :: fstrPARAM
    type(fstr_freqanalysis), intent(in)  :: fstrFREQ
    integer(kind=kint), intent(in)       :: loadcase
    real(kind=kreal), intent(inout)      :: us(:) !intend (numnodeDOF)
    !---- vals
    type(hecmwST_local_mesh), pointer :: hecMESHmpc
    type(hecmwST_matrix), pointer     :: hecMATmpc
    type(hecmwST_ebc)                 :: hecEBC
    integer(kind=kint)                :: ndof, ntotal, i, ig, ik, in, idof, idofS, idofE
    real(kind=kreal)                  :: val(fstrFREQ%FACC_ngrp_tot) !amplitude of each entry
    integer(kind=kint), allocatable   :: excase(:) !0: not excited, 1: excited only by the other LOAD CASE, 2: by this
    !---- body

    ndof   = hecMESH%n_dof
    ntotal = ndof*hecMESH%n_node
    us(:)  = 0.0D0

    !amplitude of each entry for the part selected by loadcase
    if( loadcase == kFLOADCASE_RE ) then
      val(:) = fstrFREQ%FACC_ngrp_valre(1:fstrFREQ%FACC_ngrp_tot)
    else
      val(:) = fstrFREQ%FACC_ngrp_valim(1:fstrFREQ%FACC_ngrp_tot)
    end if
    !us = 0 without solving if this part of the amplitude is zero
    if( maxval(abs(val)) <= 0.0D0 ) return

    !the following steps are the same as those of the linear static analysis (fstr_Newton)
    call hecmw_mpc_mat_init(hecMESH, hecMAT, hecMESHmpc, hecMATmpc)

    !stiffness matrix at the initial state
    fstrSOLID%dunode = 0.d0
    call fstr_CreateMatrix_and_DampingForce( hecMESH, hecMAT, fstrSOLID, 0.d0, 0.d0 )
    !!SPRING: the same stiffness as the eigen analysis (fstr_solve_eigen)
    call fstr_AddSPRING(1, hecMESH, hecMAT, fstrSOLID)
    !no external force
    call hecmw_mat_clear_b(hecMAT)
    !!BOUNDARY: iter=2 gives the constrained DOFs with zero displacement
    call hecmw_ebc_init(hecMAT, hecEBC)
    call fstr_AddBC(1, hecMESH, hecMAT, fstrSOLID, fstrPARAM, 2, hecEBC)
    !!FACCELERATION: the amplitude is given as the displacement of the excited DOFs.
    !it overwrites the value of !BOUNDARY on the same DOF.
    !an entry of the other LOAD CASE excites its DOFs with zero in this part, so it must not
    !replace the value given to the same DOF by an entry of this LOAD CASE.
    allocate( excase(ntotal) )
    excase(:) = 0
    do i=1, fstrFREQ%FACC_ngrp_tot
      ig    = fstrFREQ%FACC_ngrp_ID(i)
      !decode 10*dof_start + dof_end (DOFs beyond ndof are not constrained)
      idofS = fstrFREQ%FACC_ngrp_type(i)/10
      idofE = min(fstrFREQ%FACC_ngrp_type(i) - idofS*10, ndof)
      !all nodes of the group, including the external nodes
      do ik=hecMESH%node_group%grp_index(ig-1)+1, hecMESH%node_group%grp_index(ig)
        in = hecMESH%node_group%grp_item(ik)
        do idof=idofS, idofE
          if( fstrFREQ%FACC_ngrp_loadcase(i) == loadcase ) then
            call hecmw_ebc_set(hecEBC, in, idof, val(i))
            excase(ndof*(in-1)+idof) = 2
          else
            excase(ndof*(in-1)+idof) = max(excase(ndof*(in-1)+idof), 1)
          end if
        end do
      end do
    end do
    do in=1, hecMESH%n_node
      do idof=1, ndof
        if( excase(ndof*(in-1)+idof) == 1 ) call hecmw_ebc_set(hecEBC, in, idof, 0.0D0)
      end do
    end do
    deallocate( excase )
    !apply the MPC and the prescribed displacements to the matrix and the right hand side
    call hecmw_mpc_mat_ass(hecMESH, hecMAT, hecMESHmpc, hecMATmpc)
    call hecmw_mpc_trans_rhs(hecMESH, hecMAT, hecMATmpc)
    call hecmw_ebc_apply(hecMESHmpc, hecMATmpc, hecEBC)

    !solve K us = 0
    hecMATmpc%Iarray(98) = 1 !need symbolic setup of the solver
    hecMATmpc%Iarray(97) = 1 !need numerical setup of the solver
    hecMATmpc%X = 0.0D0
    call solve_LINEQ(hecMESHmpc, hecMATmpc)
    if( hecmw_solve_failed(hecMATmpc) ) then
      if( myrank == 0 ) then
        write(*,   *) "Error: the linear solver failed for the quasi-static displacement of !FACCELERATION"
        write(ilog,*) "Error: the linear solver failed for the quasi-static displacement of !FACCELERATION"
      end if
      call fstr_abort( HECMW_EXIT_NOCONV )
    end if
    call hecmw_mpc_tback_sol(hecMESH, hecMAT, hecMATmpc)
    !values of the external nodes
    call hecmw_update_R(hecMESH, hecMAT%X, hecMAT%NP, ndof)
    us(1:ntotal) = hecMAT%X(1:ntotal)

    call hecmw_ebc_finalize(hecEBC)
    call hecmw_mpc_mat_finalize(hecMESH, hecMAT, hecMESHmpc, hecMATmpc)
  end subroutine

  !
  ! The modes must vanish on the excited DOFs, i.e. the eigen analysis must constrain them.
  ! Otherwise the relative response would move the excited DOFs and their acceleration
  ! would differ from the input. Stop with an error in that case.
  !
  subroutine checkAccelerationDOF(hecMESH, fstrFREQ, freqData)
    !---- args
    type(hecmwST_local_mesh), intent(in)     :: hecMESH
    type(fstr_freqanalysis), intent(in)      :: fstrFREQ
    type(fstr_freqanalysis_data), intent(in) :: freqData
    !---- vals
    real(kind=kreal), parameter :: tol = 1.0D-8 !relative to the largest component of the mode
    integer(kind=kint)          :: ndof, i, ig, ik, in, idof, idofS, idofE, imode, nerr
    real(kind=kreal)            :: vmax
    !---- body

    ndof = hecMESH%n_dof
    nerr = 0
    do imode=1, freqData%numMode
      !largest component of the mode over all ranks, used as the scale of the tolerance
      vmax = maxval(abs(freqData%eigVector(1:hecMESH%nn_internal*ndof, imode)))
      call hecmw_allreduce_R1(hecMESH, vmax, hecmw_max)
      do i=1, fstrFREQ%FACC_ngrp_tot
        ig    = fstrFREQ%FACC_ngrp_ID(i)
        !decode 10*dof_start + dof_end (DOFs beyond ndof are not checked)
        idofS = fstrFREQ%FACC_ngrp_type(i)/10
        idofE = min(fstrFREQ%FACC_ngrp_type(i) - idofS*10, ndof)
        do ik=hecMESH%node_group%grp_index(ig-1)+1, hecMESH%node_group%grp_index(ig)
          in = hecMESH%node_group%grp_item(ik)
          !each node is checked by the rank that owns it
          if( in > hecMESH%nn_internal ) cycle
          do idof=idofS, idofE
            !count the excited DOFs where the mode does not vanish
            if( abs(freqData%eigVector(ndof*(in-1)+idof, imode)) > tol*vmax ) nerr = nerr + 1
          end do
        end do
      end do
    end do
    !stop on all ranks if any rank has found an error
    call hecmw_allreduce_I1(hecMESH, nerr, hecmw_sum)
    if( nerr > 0 ) then
      if( myrank == 0 ) then
        write(*,   *) "Error: the DOFs of !FACCELERATION must be constrained in the eigen analysis"
        write(ilog,*) "Error: the DOFs of !FACCELERATION must be constrained in the eigen analysis"
      end if
      call hecmw_abort( hecmw_comm_get_comm() )
    end if
  end subroutine

  subroutine scaleEigenVector(hecMESH, fstrEIG, ntotaldof, nmode, eigenvector)
    !---- args
    type(hecmwST_local_mesh), intent(in) :: hecMESH
    type(fstr_eigen), intent(in)    :: fstrEIG
    integer(kind=kint), intent(in)  :: ntotaldof
    integer(kind=kint), intent(in)  :: nmode
    real(kind=kreal), intent(inout) :: eigenvector(:, :)
    !---- vals
    integer(kind=kint) :: imode, idof, nintdof
    real(kind=kreal)   :: mas
    !---- body

    nintdof = hecMESH%nn_internal*hecMESH%n_dof

    do imode=1,nmode
      mas = 0.0D0
      do idof=1,nintdof
        mas = mas + fstrEIG%mass(idof)*eigenvector(idof,imode)**2
      end do
      call hecmw_allreduce_R1(hecMESH, mas, hecmw_sum)
      do idof=1,ntotaldof
        eigenvector(idof,imode) =  eigenvector(idof,imode) / sqrt(mas)
      end do
    end do
  end subroutine

  subroutine checkOrthVector(fstrEIG, eigenvector, imode, jmode, prod)
    !---- args
    type(fstr_eigen), intent(in)    :: fstrEIG
    real(kind=kreal), intent(in)    :: eigenvector(:, :)
    integer(kind=kint), intent(in)  :: imode
    integer(kind=kint), intent(in)  :: jmode
    real(kind=kreal), intent(inout) :: prod
    !---- vals
    integer(kind=kint) :: idof, s
    !---- body
    s = size(eigenvector(:,1))
    prod = 0.0D0

    do idof=1, s
      prod = prod + eigenvector(idof,imode)*fstrEIG%mass(idof)*eigenvector(idof,jmode)
    end do
    return
  end subroutine

  subroutine writeOutvector(im, vector)
    !---- args
    integer(kind=kint), intent(in) :: im
    real(kind=kreal), intent(in)   :: vector(:)
    !---- vals
    integer(kind=kint) :: i, s
    !---- body
    s = size(vector)
    do i=1, s
      if(i == 1) then
        write(*,'("eigenvec",i2.2,":[",e12.5,", ")') im, vector(i)
      else if(i /= s) then
        write(*,'(e12.5,", ")') vector(i)
      else
        write(*,'(e12.5,"];")') vector(i)
      end if
    end do
    write(*,*)
    return
  end subroutine

  subroutine calcDotProduct(hecMESH, a, b, c)
    !---- args
    type(hecmwST_local_mesh), intent(in) :: hecMESH
    real(kind=kreal), intent(in)    :: a(:)
    real(kind=kreal), intent(in)    :: b(:)
    real(kind=kreal), intent(inout) :: c
    !---- vals
    integer(kind=kint) :: nintdof
    !---- body
    nintdof = hecMESH%nn_internal*hecMESH%n_dof  !external nodes are owned by another rank
    c = dot_product(a(1:nintdof), b(1:nintdof))
    call hecmw_allreduce_R1(hecMESH, c, hecmw_sum)
    return
  end subroutine

  !
  ! Damping ratio of each mode from startmode to endmode given by !MODAL_DAMPING,
  ! 0 for a mode that no entry gives.
  !
  subroutine setupModalDamping(fstrFREQ, startmode, endmode, freqData)
    !---- args
    type(fstr_freqanalysis), intent(in)         :: fstrFREQ
    integer(kind=kint), intent(in)              :: startmode
    integer(kind=kint), intent(in)              :: endmode
    type(fstr_freqanalysis_data), intent(inout) :: freqData
    !---- vals
    integer(kind=kint) :: i, imode
    !---- body

    freqData%dampRatio(:) = 0.0D0
    do i=1, fstrFREQ%MDAMP_tot
      do imode=max(fstrFREQ%MDAMP_start(i), startmode), min(fstrFREQ%MDAMP_end(i), endmode)
        freqData%dampRatio(imode-startmode+1) = fstrFREQ%MDAMP_ratio(i)
      end do
    end do

    if( fstrFREQ%MDAMP_tot > 0 .and. myrank == 0 ) then
      do imode=startmode, endmode
        write(*,   *) "modal damping ratio of mode", imode, ":", freqData%dampRatio(imode-startmode+1)
        write(ilog,*) "modal damping ratio of mode", imode, ":", freqData%dampRatio(imode-startmode+1)
      end do
    end if
  end subroutine

  !
  ! The damping of mode j is c_j = alpha + beta*omega_j^2 + 2*zeta_j*omega_j, i.e. the Rayleigh
  ! damping plus the modal damping.
  !
  subroutine calcFreqCoeff(hecMESH, freqData, loadRe, loadIm, inpOmega, bjRe, bjIm)
    !---- args
    type(hecmwST_local_mesh), intent(in)     :: hecMESH
    type(fstr_freqanalysis_data), intent(in) :: freqData
    real(kind=kreal), intent(in)             :: loadRe(:) !intend (numNodeDOF)
    real(kind=kreal), intent(in)             :: loadIm(:) !intend (numNodeDOF)
    real(kind=kreal), intent(in)             :: inpOmega
    real(kind=kreal), intent(inout)          :: bjRe(:) !intend (numMode)
    real(kind=kreal), intent(inout)          :: bjIm(:) !intend (numMode)
    !---- vals
    integer(kind=kint) :: imode
    real(kind=kreal)   :: ujfr, ujfi, a, b, alp, beta, c
    !---- body

    alp  = freqData%rayAlpha
    beta = freqData%rayBeta

    do imode=1, freqData%numMode
      call calcDotProduct(hecMESH, freqData%eigVector(:,imode), loadRe, ujfr)
      call calcDotProduct(hecMESH, freqData%eigVector(:,imode), loadIm, ujfi)

      c = alp + beta*freqData%eigOmega(imode)**2 + 2.0D0*freqData%dampRatio(imode)*freqData%eigOmega(imode)

      a = ujfr*(freqData%eigOmega(imode)**2 - inpOmega**2) + ujfi*c*inpOmega
      b = (freqData%eigOmega(imode)**2 - inpOmega**2)**2 + (c*inpOmega)**2
      bjRe(imode) = a / b

      a = ujfi*(freqData%eigOmega(imode)**2 -inpOmega**2) - ujfr*c*inpOmega
      b = (freqData%eigOmega(imode)**2 - inpOmega**2)**2 + (c*inpOmega)**2
      bjIm(imode) = a / b
    end do
    return
  end subroutine

  !
  ! The inertia and the mass proportional damping of the quasi-static motion load the
  ! relative response as -M us (1 - i alpha/omega). The stiffness proportional part
  ! vanishes on the free DOFs since K us = 0 there.
  !
  subroutine addAccelerationLoad(fstrEIG, freqData, omega, usRe, usIm, loadRe, loadIm)
    !---- args
    type(fstr_eigen), intent(in)             :: fstrEIG
    type(fstr_freqanalysis_data), intent(in) :: freqData
    real(kind=kreal), intent(in)             :: omega
    real(kind=kreal), intent(in)             :: usRe(:) !intend (numNodeDOF)
    real(kind=kreal), intent(in)             :: usIm(:) !intend (numNodeDOF)
    real(kind=kreal), intent(inout)          :: loadRe(:) !intend (numNodeDOF)
    real(kind=kreal), intent(inout)          :: loadIm(:) !intend (numNodeDOF)
    !---- vals
    integer(kind=kint) :: n
    real(kind=kreal)   :: c
    !---- body

    n = freqData%numNodeDOF
    c = freqData%rayAlpha / omega
    !fstrEIG%mass is the lumped mass (diagonal) computed by calcMassMatrix
    !real and imaginary parts of -M (usRe + i usIm) (1 - i c)
    loadRe(1:n) = loadRe(1:n) - fstrEIG%mass(1:n)*(usRe(1:n) + c*usIm(1:n))
    loadIm(1:n) = loadIm(1:n) - fstrEIG%mass(1:n)*(usIm(1:n) - c*usRe(1:n))
  end subroutine

  !
  ! Add coef*us (complex) to the vector vec (complex), i.e. the quasi-static part of
  ! the displacement, the velocity or the acceleration.
  !
  subroutine addQuasiStaticVector(coef, usRe, usIm, vecRe, vecIm)
    !---- args
    complex(kind=kreal), intent(in) :: coef
    real(kind=kreal), intent(in)    :: usRe(:) !intend (numNodeDOF)
    real(kind=kreal), intent(in)    :: usIm(:) !intend (numNodeDOF)
    real(kind=kreal), intent(inout) :: vecRe(:) !intend (numNodeDOF)
    real(kind=kreal), intent(inout) :: vecIm(:) !intend (numNodeDOF)
    !---- body

    !(coefRe + i coefIm) (usRe + i usIm)
    vecRe(:) = vecRe(:) + dble(coef)*usRe(:) - aimag(coef)*usIm(:)
    vecIm(:) = vecIm(:) + dble(coef)*usIm(:) + aimag(coef)*usRe(:)
  end subroutine

  subroutine calcDispVector(freqData, bjRe, bjIm, dispRe, dispIm)
    !---- args
    type(fstr_freqanalysis_data), intent(in) :: freqData
    real(kind=kreal), intent(in)             :: bjRe(:) !intend (numMode)
    real(kind=kreal), intent(in)             :: bjIm(:) !intend (numMode)
    real(kind=kreal), intent(inout)          :: dispRe(:) !intend (numNodeDOF)
    real(kind=kreal), intent(inout)          :: dispIm(:) !intend (numNodeDOF)
    !---- vals
    integer(kind=kint) :: imode
    !---- body

    dispRe(:) = 0.0D0
    dispIm(:) = 0.0D0

    do imode=1, freqData%numMode
      dispRe(:) = dispRe(:) + bjRe(imode)*freqData%eigVector(:,imode)
      dispIm(:) = dispIm(:) + bjIm(imode)*freqData%eigVector(:,imode)
    end do
    return
  end subroutine

  subroutine calcVelVector(freqData, omega, bjRe, bjIm, velRe, velIm)
    !---- args
    type(fstr_freqanalysis_data), intent(in) :: freqData
    real(kind=kreal), intent(in)             :: omega
    real(kind=kreal), intent(in)             :: bjRe(:) !intend (numMode)
    real(kind=kreal), intent(in)             :: bjIm(:) !intend (numMode)
    real(kind=kreal), intent(inout)          :: velRe(:) !intend (numNodeDOF)
    real(kind=kreal), intent(inout)          :: velIm(:) !intend (numNodeDOF)
    !---- vals
    integer(kind=kint) :: imode
    !---- body

    velRe(:) = 0.0D0
    velIm(:) = 0.0D0

    do imode=1, freqData%numMode
      velRe(:) = velRe(:) - omega * bjIm(imode) * freqData%eigVector(:,imode)
      velIm(:) = velIm(:) + omega * bjRe(imode) * freqData%eigVector(:,imode)
    end do
  end subroutine

  subroutine calcAccVector(freqData, omega, bjRe, bjIm, accRe, accIm)
    !---- args
    type(fstr_freqanalysis_data), intent(in) :: freqData
    real(kind=kreal), intent(in)             :: omega
    real(kind=kreal), intent(in)             :: bjRe(:) !intend (numMode)
    real(kind=kreal), intent(in)             :: bjIm(:) !intend (numMode)
    real(kind=kreal), intent(inout)          :: accRe(:) !intend (numNodeDOF)
    real(kind=kreal), intent(inout)          :: accIm(:) !intend (numNodeDOF)
    !---- vals
    integer(kind=kint) :: imode
    !---- body

    accRe(:) = 0.0D0
    accIm(:) = 0.0D0

    do imode=1, freqData%numMode
      accRe(:) = accRe(:) - omega**2 * bjRe(imode) * freqData%eigVector(:,imode)
      accIm(:) = accIm(:) - omega**2 * bjIm(imode) * freqData%eigVector(:,imode)
    end do

  end subroutine

  subroutine setupFREQParam(fstrDYNAMIC, f_start, f_end, numfreq, raym, rayk, idnode, vistype, ioutl)
    !---- args
    type(fstr_dynamic), intent(in)    :: fstrDYNAMIC
    real(kind=kreal), intent(inout)   :: f_start
    real(kind=kreal), intent(inout)   :: f_end
    integer(kind=kint), intent(inout) :: numfreq
    real(kind=kreal), intent(inout)   :: raym
    real(kind=kreal), intent(inout)   :: rayk
    integer(kind=kint), intent(inout) :: idnode
    integer(kind=kint), intent(inout) :: vistype
    integer(kind=kint), intent(inout) :: ioutl(3)
    !---- vals

    !---- body
    f_start    = fstrDYNAMIC%t_start
    f_end      = fstrDYNAMIC%t_end
    numfreq    = fstrDYNAMIC%n_step
    raym       = fstrDYNAMIC%ray_m
    rayk       = fstrDYNAMIC%ray_k
    idnode     = fstrDYNAMIC%nout_monit
    vistype    = fstrDYNAMIC%ngrp_monit
    ioutl(1:3) = fstrDYNAMIC%iout_list(1:3)
    return
  end subroutine

  subroutine calcDispVectorTime(freqData, time, omega, bjRe, bjIm, dispRe, dispIm)
    !---- args
    type(fstr_freqanalysis_data), intent(in) :: freqData
    real(kind=kreal), intent(in)             :: time
    real(kind=kreal), intent(in)             :: omega
    real(kind=kreal), intent(in)             :: bjRe(:) !intend (numMode)
    real(kind=kreal), intent(in)             :: bjIm(:) !intend (numMode)
    real(kind=kreal), intent(inout)          :: dispRe(:) !intend (numNodeDOF)
    real(kind=kreal), intent(inout)          :: dispIm(:) !intend (numNodeDOF)
    !---- vals
    integer(kind=kint)  :: imode, idf, s
    complex(kind=kreal) :: a, b, c
    !---- body

    dispRe(:) = 0.0D0
    dispIm(:) = 0.0D0
    a = exp(dcmplx(0.0D0, omega*time))

    do imode=1, freqData%numMode
      s = size(freqData%eigvector(:,imode))
      b = dcmplx(bjRe(imode), bjIm(imode)) * a
      do idf=1, s
        c = b*dcmplx(freqData%eigVector(idf,imode), 0.0D0)
        dispRe(idf) = dispRe(idf) + dble(c)
        dispIm(idf) = dispIm(idf) + imag(c)
      end do
    end do
    return
  end subroutine

  subroutine calcVelVectorTime(freqData, time, omega, bjRe, bjIm, velRe, velIm)
    !---- args
    type(fstr_freqanalysis_data), intent(in) :: freqData
    real(kind=kreal), intent(in)             :: time
    real(kind=kreal), intent(in)             :: omega
    real(kind=kreal), intent(in)             :: bjRe(:) !intend (numMode)
    real(kind=kreal), intent(in)             :: bjIm(:) !intend (numMode)
    real(kind=kreal), intent(inout)          :: velRe(:) !intend (numNodeDOF)
    real(kind=kreal), intent(inout)          :: velIm(:) !intend (numNodeDOF)
    !---- vals
    integer(kind=kint)  :: imode, idf, s
    complex(kind=kreal) :: a, b, c
    !---- body

    velRe(:) = 0.0D0
    velIm(:) = 0.0D0
    a = dcmplx(0.0D0, 1.0D0)*dcmplx(omega, 0.0D0)*exp(dcmplx(0.0D0, omega*time))

    do imode=1, freqData%numMode
      s = size(freqData%eigvector(:,imode))
      b = dcmplx(bjRe(imode), bjIm(imode)) * a
      do idf=1, s
        c = b*dcmplx(freqData%eigVector(idf,imode), 0.0D0)
        velRe(idf) = velRe(idf) + dble(c)
        velIm(idf) = velIm(idf) + imag(c)
      end do
    end do
    return
  end subroutine

  subroutine calcAccVectorTime(freqData, time, omega, bjRe, bjIm, accRe, accIm)
    !---- args
    type(fstr_freqanalysis_data), intent(in) :: freqData
    real(kind=kreal), intent(in)             :: time
    real(kind=kreal), intent(in)             :: omega
    real(kind=kreal), intent(in)             :: bjRe(:) !intend (numMode)
    real(kind=kreal), intent(in)             :: bjIm(:) !intend (numMode)
    real(kind=kreal), intent(inout)          :: accRe(:) !intend (numNodeDOF)
    real(kind=kreal), intent(inout)          :: accIm(:) !intend (numNodeDOF)
    !---- vals
    integer(kind=kint)  :: imode, idf, s
    complex(kind=kreal) :: a, b, c
    !---- body

    accRe(:) = 0.0D0
    accIm(:) = 0.0D0
    a = dcmplx(-1.0D0, 0.0D0)*dcmplx(omega**2, 0.0D0)*exp(dcmplx(0.0D0, omega*time))

    do imode=1, freqData%numMode
      s = size(freqData%eigvector(:,imode))
      b = dcmplx(bjRe(imode), bjIm(imode)) * a
      do idf=1, s
        c = b*dcmplx(freqData%eigVector(idf,imode), 0.0D0)
        accRe(idf) = accRe(idf) + dble(c)
        accIm(idf) = accIm(idf) + imag(c)
      end do
    end do
    return
  end subroutine

  subroutine setupDYNAParam(fstrDYNAMIC, t_start, t_end, dynafreq, numdisp)
    !---- args
    type(fstr_dynamic), intent(in)    :: fstrDYNAMIC
    real(kind=kreal), intent(inout)   :: t_start
    real(kind=kreal), intent(inout)   :: t_end
    real(kind=kreal), intent(inout)   :: dynafreq
    integer(kind=kint), intent(inout) :: numdisp
    !---- vals
    !---- body
    t_start  = fstrDYNAMIC%gamma
    t_end    = fstrDYNAMIC%beta
    dynafreq = fstrDYNAMIC%t_delta
    numdisp  = fstrDYNAMIC%nout
    return
  end subroutine

end module
