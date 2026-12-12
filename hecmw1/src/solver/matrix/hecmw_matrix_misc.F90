!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------

module hecmw_matrix_misc
  use hecmw_util
  use m_hecmw_comm_f
  implicit none

  private
  public :: hecmw_mat_clear
  public :: hecmw_mat_clear_b
  public :: hecmw_mat_clear_external
  public :: hecmw_mat_clear_b_external
  public :: hecmw_mat_init
  public :: hecmw_mat_finalize
  public :: hecmw_mat_copy_val

  public :: fstr_mat_init
  public :: hecMAT_init

  public :: hecmw_mat_set_iter
  public :: hecmw_mat_get_iter
  public :: hecmw_mat_set_method
  public :: hecmw_mat_get_method
  public :: hecmw_mat_set_precond
  public :: hecmw_mat_get_precond
  public :: hecmw_mat_set_nset
  public :: hecmw_mat_get_nset
  public :: hecmw_mat_set_iterpremax
  public :: hecmw_mat_get_iterpremax
  public :: hecmw_mat_set_nrest
  public :: hecmw_mat_get_nrest
  public :: hecmw_mat_set_nbfgs
  public :: hecmw_mat_get_nbfgs
  public :: hecmw_mat_set_scaling
  public :: hecmw_mat_get_scaling
  public :: hecmw_mat_set_penalized
  public :: hecmw_mat_get_penalized
  public :: hecmw_mat_set_penalized_b
  public :: hecmw_mat_get_penalized_b
  public :: hecmw_mat_set_mpc_method
  public :: hecmw_mat_get_mpc_method
  public :: hecmw_mat_set_estcond
  public :: hecmw_mat_get_estcond
  public :: hecmw_mat_set_recompute_residual
  public :: hecmw_mat_get_recompute_residual
  public :: hecmw_mat_set_contact_elim
  public :: hecmw_mat_get_contact_elim
  public :: hecmw_mat_set_iterlog
  public :: hecmw_mat_get_iterlog
  public :: hecmw_mat_set_timelog
  public :: hecmw_mat_get_timelog
  public :: hecmw_mat_set_loglevel
  public :: hecmw_mat_get_loglevel
  public :: hecmw_mat_set_dump
  public :: hecmw_mat_get_dump
  public :: hecmw_mat_set_dump_exit
  public :: hecmw_mat_get_dump_exit
  public :: hecmw_mat_set_usejad
  public :: hecmw_mat_get_usejad
  public :: hecmw_mat_set_matvec_impl
  public :: hecmw_mat_get_matvec_impl
  public :: hecmw_mat_set_precond_impl
  public :: hecmw_mat_get_precond_impl
  public :: hecmw_mat_set_ncolor_in
  public :: hecmw_mat_get_ncolor_in
  public :: hecmw_mat_set_maxrecycle_precond
  public :: hecmw_mat_get_maxrecycle_precond
  public :: hecmw_mat_get_nrecycle_precond
  public :: hecmw_mat_reset_nrecycle_precond
  public :: hecmw_mat_incr_nrecycle_precond
  public :: hecmw_mat_set_niter_precond_setup
  public :: hecmw_mat_get_niter_precond_setup
  public :: hecmw_mat_set_flag_numfact
  public :: hecmw_mat_get_flag_numfact
  public :: hecmw_mat_set_flag_symbfact
  public :: hecmw_mat_get_flag_symbfact
  public :: hecmw_mat_clear_flag_symbfact
  public :: hecmw_mat_set_solver_type
  public :: hecmw_mat_get_solver_type

  public :: hecmw_mat_set_method2
  public :: hecmw_mat_get_method2
  public :: hecmw_mat_set_flag_converged
  public :: hecmw_mat_get_flag_converged
  public :: hecmw_mat_set_flag_diverged
  public :: hecmw_mat_get_flag_diverged

  public :: hecmw_mat_set_solver_opt
  public :: hecmw_mat_get_solver_opt
  public :: hecmw_mat_set_solver_ropt
  public :: hecmw_mat_get_solver_ropt

  public :: hecmw_mat_set_resid
  public :: hecmw_mat_get_resid
  public :: hecmw_mat_set_sigma_diag
  public :: hecmw_mat_get_sigma_diag
  public :: hecmw_mat_set_omega
  public :: hecmw_mat_get_omega
  public :: hecmw_mat_set_thresh
  public :: hecmw_mat_get_thresh
  public :: hecmw_mat_set_filter
  public :: hecmw_mat_get_filter
  public :: hecmw_mat_set_penalty
  public :: hecmw_mat_get_penalty
  public :: hecmw_mat_set_penalty_alpha
  public :: hecmw_mat_get_penalty_alpha

  public :: HECMW_MATVEC_IMPL_BSR
  public :: HECMW_MATVEC_IMPL_CSR
  public :: HECMW_MATVEC_IMPL_SBLAS
  public :: HECMW_PRECOND_IMPL_BSR
  public :: HECMW_PRECOND_IMPL_CSR
  public :: HECMW_PRECOND_IMPL_SBLAS
  public :: HECMW_MATVEC_IMPL_DEFAULT
  public :: HECMW_PRECOND_IMPL_DEFAULT

  public :: hecmw_mat_diag_max
  public :: hecmw_mat_diag
  public :: hecmw_mat_recycle_precond_setting
  public :: hecmw_mat_substitute
  public :: hecmw_mat_integrate

  public :: hecmw_mat_block_transpose_33

  integer, parameter :: IDX_I_ITER               = 1
  integer, parameter :: IDX_I_METHOD             = 2
  integer, parameter :: IDX_I_PRECOND            = 3
  integer, parameter :: IDX_I_NSET               = 4
  integer, parameter :: IDX_I_ITERPREMAX         = 5
  integer, parameter :: IDX_I_NREST              = 6
  integer, parameter :: IDX_I_NBFGS              = 60
  integer, parameter :: IDX_I_SCALING            = 7
  integer, parameter :: IDX_I_PENALIZED          = 11
  integer, parameter :: IDX_I_PENALIZED_B        = 12
  integer, parameter :: IDX_I_MPC_METHOD         = 13
  integer, parameter :: IDX_I_ESTCOND            = 14
  integer, parameter :: IDX_I_CONTACT_ELIM       = 15
  integer, parameter :: IDX_I_RECOMPUTE_RESIDUAL = 16
  integer, parameter :: IDX_I_ITERLOG            = 21
  integer, parameter :: IDX_I_TIMELOG            = 22
  integer, parameter :: IDX_I_LOGLEVEL           = 24   ! 23 is steplog (svIarray)
  integer, parameter :: IDX_I_DUMP               = 31
  integer, parameter :: IDX_I_DUMP_EXIT          = 32
  integer, parameter :: IDX_I_USEJAD             = 33
  integer, parameter :: IDX_I_NCOLOR_IN          = 34
  integer, parameter :: IDX_I_MAXRECYCLE_PRECOND = 35
  integer, parameter :: IDX_I_MATVEC_IMPL        = 36
  integer, parameter :: IDX_I_PRECOND_IMPL       = 37
  integer, parameter :: IDX_I_NITER_PRECOND_SETUP = 95  ! iterations of the solve that set up the preconditioner
  integer, parameter :: IDX_I_NRECYCLE_PRECOND   = 96
  integer, parameter :: IDX_I_FLAG_NUMFACT       = 97
  integer, parameter :: IDX_I_FLAG_SYMBFACT      = 98
  integer, parameter :: IDX_I_SOLVER_TYPE        = 99

  integer, parameter :: IDX_I_METHOD2            = 8
  integer, parameter :: IDX_I_FLAG_CONVERGED     = 81
  integer, parameter :: IDX_I_FLAG_DIVERGED      = 82

  integer, parameter :: IDX_I_SOLVER_OPT_S       = 41
  integer, parameter :: IDX_I_SOLVER_OPT_E       = 50

  integer, parameter :: IDX_R_RESID         = 1
  integer, parameter :: IDX_R_SIGMA_DIAG    = 2
  integer, parameter :: IDX_R_OMEGA         = 3
  integer, parameter :: IDX_R_THRESH        = 4
  integer, parameter :: IDX_R_FILTER        = 5
  integer, parameter :: IDX_R_PENALTY       = 11
  integer, parameter :: IDX_R_PENALTY_ALPHA = 12
  ! real-valued solver options, mirroring the integer SOLVER_OPT block (41:50)
  integer, parameter :: IDX_R_SOLVER_OPT_S  = 41
  integer, parameter :: IDX_R_SOLVER_OPT_E  = 50

  ! storage format the matvec and the preconditioner work in, selected by
  ! IDX_I_MATVEC_IMPL / IDX_I_PRECOND_IMPL.  BSR is hecmwST_matrix's own format and is
  ! the only one every build carries; the others keep a private copy in their own layout
  ! and are built only for the architecture cmake -DARCH= names, so the dispatchers fall
  ! back to BSR for a format this build does not have.  The names match the MATRIXFORMAT
  ! values accepted by the cnt file.
  integer(kind=kint), parameter :: HECMW_MATVEC_IMPL_BSR    = 0
  integer(kind=kint), parameter :: HECMW_MATVEC_IMPL_CSR    = 1
  integer(kind=kint), parameter :: HECMW_MATVEC_IMPL_SBLAS  = 2
  integer(kind=kint), parameter :: HECMW_PRECOND_IMPL_BSR   = 0
  integer(kind=kint), parameter :: HECMW_PRECOND_IMPL_CSR   = 1
  integer(kind=kint), parameter :: HECMW_PRECOND_IMPL_SBLAS = 2

  ! cmake -DARCH= names the constants above through the format it defaults to; without
  ! it the build defaults to BSR.  Both initializers of hecmwST_matrix read these, so
  ! the fallback stays in one place.
#ifndef HECMW_ARCH_DEFAULT_MATVEC_IMPL
#define HECMW_ARCH_DEFAULT_MATVEC_IMPL HECMW_MATVEC_IMPL_BSR
#endif
#ifndef HECMW_ARCH_DEFAULT_PRECOND_IMPL
#define HECMW_ARCH_DEFAULT_PRECOND_IMPL HECMW_PRECOND_IMPL_BSR
#endif
  integer(kind=kint), parameter :: HECMW_MATVEC_IMPL_DEFAULT  = HECMW_ARCH_DEFAULT_MATVEC_IMPL
  integer(kind=kint), parameter :: HECMW_PRECOND_IMPL_DEFAULT = HECMW_ARCH_DEFAULT_PRECOND_IMPL

contains

  subroutine hecmw_mat_clear( hecMAT )
    type(hecmwST_matrix) :: hecMAT

    hecMAT%D = 0.0d0
    hecMAT%AL = 0.0d0
    hecMAT%AU = 0.0d0
    call hecmw_mat_set_penalized( hecMAT, 0 )
    call hecmw_mat_set_penalty_alpha( hecMAT, 0.d0 )
  end subroutine hecmw_mat_clear

  subroutine hecmw_mat_clear_b( hecMAT )
    type(hecmwST_matrix) :: hecMAT

    hecMAT%B = 0.0d0
    call hecmw_mat_set_penalized_b( hecMAT, 0 )
  end subroutine hecmw_mat_clear_b

  !> Clear the rows of external nodes, which then hold only what is to be added to the owner rank
  subroutine hecmw_mat_clear_external( hecMAT )
    type(hecmwST_matrix) :: hecMAT
    integer(kind=kint) :: ndof2

    ndof2 = hecMAT%NDOF * hecMAT%NDOF
    hecMAT%D(ndof2*hecMAT%N+1:ndof2*hecMAT%NP) = 0.0d0
    hecMAT%AL(ndof2*hecMAT%indexL(hecMAT%N)+1:ndof2*hecMAT%indexL(hecMAT%NP)) = 0.0d0
    hecMAT%AU(ndof2*hecMAT%indexU(hecMAT%N)+1:ndof2*hecMAT%indexU(hecMAT%NP)) = 0.0d0
  end subroutine hecmw_mat_clear_external

  !> Clear the right-hand side of the rows of external nodes (see hecmw_mat_clear_external)
  subroutine hecmw_mat_clear_b_external( hecMAT )
    type(hecmwST_matrix) :: hecMAT

    hecMAT%B(hecMAT%NDOF*hecMAT%N+1:hecMAT%NDOF*hecMAT%NP) = 0.0d0
  end subroutine hecmw_mat_clear_b_external

  !> Initializer of structure hecmwST_matrix
  subroutine fstr_mat_init( hecMAT )
    implicit none
    type(hecmwST_matrix) :: hecMAT

    hecMAT%Iarray(1) =  100    ! = nier
    hecMAT%Iarray(2) =    1    ! = method
    hecMAT%Iarray(3) =    1    ! = precond
    hecMAT%Iarray(4) =    0    ! = nset
    hecMAT%Iarray(5) =    1    ! = iterpremax
    hecMAT%Iarray(6) =   10    ! = nrest
    hecMAT%Iarray(7) =    0    ! = scaling
    hecMAT%Iarray(21)=    0    ! = iterlog kNO
    hecMAT%Iarray(22)=    0    ! = timelog kNO
    hecMAT%Iarray(31)=    0    ! = dumptype
    hecMAT%Iarray(32)=    0    ! = dumpexit
    hecMAT%Iarray(33)=    0    ! = usejad
    hecMAT%Iarray(34)=   10    ! = ncolor_in
    hecMAT%Iarray(13)=    0    ! = mpc_method
    hecMAT%Iarray(14)=    0    ! = estcond
    hecMAT%Iarray(16)=    0    ! = recompute_residual
    hecMAT%Iarray(35)=   -1    ! = maxrecycle_precond, not given; fstr_mat_resolve_recyclepre sets the default
    hecMAT%Iarray(36)= HECMW_MATVEC_IMPL_DEFAULT   ! = matvec_impl
    hecMAT%Iarray(37)= HECMW_PRECOND_IMPL_DEFAULT  ! = precond_impl
    hecMAT%Iarray(41)=    0    ! = solver_opt1
    hecMAT%Iarray(42)=    0    ! = solver_opt2
    hecMAT%Iarray(43)=    0    ! = solver_opt3
    hecMAT%Iarray(44)=    0    ! = solver_opt4
    hecMAT%Iarray(45)=    0    ! = solver_opt5
    hecMAT%Iarray(46)=    0    ! = solver_opt6

    hecMAT%Rarray(1) =  1.0e-8 ! = resid
    hecMAT%Rarray(2) =  1.0    ! = sigma_diag
    hecMAT%Rarray(3) =  1.0    ! = omega
    hecMAT%Rarray(4) =  0.1    ! = thresh
    hecMAT%Rarray(5) =  0.1    ! = filter
    hecMAT%Rarray(11)=  1.0e+4 ! = penalty

    hecMAT%Iarray(96) =   0    ! nrecycle_precond
    hecMAT%Iarray(97) =   1    ! flag_numfact kYES
    hecMAT%Iarray(98) =   1    ! flag_symbfact kYES
    hecMAT%Iarray(99) =   1    ! indirect method kYES
  end subroutine fstr_mat_init

  subroutine hecMAT_init( hecMAT )
    implicit none
    type( hecmwST_matrix ) :: hecMAT
    integer ::  ndof, nn, ierror
    ndof = hecMAT%NDOF
    nn = ndof*ndof
    allocate (hecMAT%AL(nn*hecMAT%NPL)        ,stat=ierror )
    if( ierror /= 0 ) then
      write(*,*) "##ERROR : not enough memory"
!      write(idbg,*) 'stop due to allocation error'
!      call flush(idbg)
      call hecmw_abort( hecmw_comm_get_comm() )
    end if
    allocate (hecMAT%AU(nn*hecMAT%NPU)        ,stat=ierror )
    if( ierror /= 0 ) then
      write(*,*) "##ERROR : not enough memory"
!      write(idbg,*) 'stop due to allocation error'
!      call flush(idbg)
      call hecmw_abort( hecmw_comm_get_comm() )
    end if
    allocate (hecMAT%B(ndof*hecMAT%NP)          ,stat=ierror )
    if( ierror /= 0 ) then
      write(*,*) "##ERROR : not enough memory"
!      write(idbg,*) 'stop due to allocation error'
!      call flush(idbg)
      call hecmw_abort( hecmw_comm_get_comm() )
    end if
    hecMAT%B(:)=0.d0
    allocate (hecMAT%D(nn*hecMAT%NP)          ,stat=ierror )
    if( ierror /= 0 ) then
      write(*,*) "##ERROR : not enough memory"
!      write(idbg,*) 'stop due to allocation error'
!      call flush(idbg)
      call hecmw_abort( hecmw_comm_get_comm() )
    end if
    allocate (hecMAT%X(ndof*hecMAT%NP)          ,stat=ierror )
    if( ierror /= 0 ) then
      write(*,*) "##ERROR : not enough memory"
!      write(idbg,*) 'stop due to allocation error'
!      call flush(idbg)
      call hecmw_abort( hecmw_comm_get_comm() )
    end if
    hecMAT%D  = 0.0d0
    hecMAT%AL = 0.0d0
    hecMAT%AU = 0.0d0
    hecMAT%B  = 0.0d0
    hecMAT%X  = 0.0d0
  end subroutine hecMAT_init

  subroutine hecmw_mat_init( hecMAT )
    type(hecmwST_matrix) :: hecMAT

    call hecmw_nullify_matrix( hecMAT )

    hecMAT%Iarray = 0
    hecMAT%Rarray = 0.d0

    call hecmw_mat_set_iter( hecMAT, 100 )
    call hecmw_mat_set_method( hecMAT, 1 )
    call hecmw_mat_set_precond( hecMAT, 1 )
    call hecmw_mat_set_nset( hecMAT, 0 )
    call hecmw_mat_set_iterpremax( hecMAT, 1 )
    call hecmw_mat_set_nrest( hecMAT, 10 )
    call hecmw_mat_set_nbfgs( hecMAT, 0 )
    call hecmw_mat_set_scaling( hecMAT, 0 )
    call hecmw_mat_set_iterlog( hecMAT, 0 )
    call hecmw_mat_set_timelog( hecMAT, 0 )
    call hecmw_mat_set_loglevel( hecMAT, -1 )   ! -1 = unset: consumers fall back to their default
    call hecmw_mat_set_dump( hecMAT, 0 )
    call hecmw_mat_set_dump_exit( hecMAT, 0 )
    call hecmw_mat_set_usejad( hecMAT, 0 )
    call hecmw_mat_set_matvec_impl( hecMAT, HECMW_MATVEC_IMPL_DEFAULT )
    call hecmw_mat_set_precond_impl( hecMAT, HECMW_PRECOND_IMPL_DEFAULT )
    call hecmw_mat_set_ncolor_in( hecMAT, 10 )
    call hecmw_mat_set_estcond( hecMAT, 0 )
    call hecmw_mat_set_recompute_residual( hecMAT, 0 )   ! 0 = unset: each iterative solver falls back to its own period
    call hecmw_mat_set_maxrecycle_precond( hecMAT, 3 )

    call hecmw_mat_set_resid( hecMAT, 1.d-8 )
    call hecmw_mat_set_sigma_diag( hecMAT, 1.d0 )
    call hecmw_mat_set_omega( hecMAT, 1.d0 )
    call hecmw_mat_set_thresh( hecMAT, 0.10d0 )
    call hecmw_mat_set_filter( hecMAT, 0.10d0 )

    call hecmw_mat_set_penalized( hecMAT, 0 )
    call hecmw_mat_set_penalty( hecMAT, 1.d+4 )
    call hecmw_mat_set_penalty_alpha( hecMAT, 0.d0 )
    call hecmw_mat_set_mpc_method( hecMAT, 0 )

    call hecmw_mat_reset_nrecycle_precond( hecMAT )
    call hecmw_mat_set_flag_numfact( hecMAT, 1 )
    call hecmw_mat_set_flag_symbfact( hecMAT, 1 )
    call hecmw_mat_set_solver_type( hecMAT, 1 )
  end subroutine hecmw_mat_init

  subroutine hecmw_mat_finalize( hecMAT )
    type(hecmwST_matrix) :: hecMAT
    if (associated(hecMAT%D)) deallocate(hecMAT%D)
    if (associated(hecMAT%B)) deallocate(hecMAT%B)
    if (associated(hecMAT%X)) deallocate(hecMAT%X)
    if (associated(hecMAT%AL)) deallocate(hecMAT%AL)
    if (associated(hecMAT%AU)) deallocate(hecMAT%AU)
    if (associated(hecMAT%indexL)) deallocate(hecMAT%indexL)
    if (associated(hecMAT%indexU)) deallocate(hecMAT%indexU)
    if (associated(hecMAT%itemL)) deallocate(hecMAT%itemL)
    if (associated(hecMAT%itemU)) deallocate(hecMAT%itemU)
#ifdef _OPENACC
    if (associated(hecMAT%A)) deallocate(hecMAT%A)
    if (associated(hecMAT%indexA)) deallocate(hecMAT%indexA)
    if (associated(hecMAT%itemA)) deallocate(hecMAT%itemA)
#endif
    if (associated(hecMAT%lagmat%indexL_lagrange)) deallocate(hecMAT%lagmat%indexL_lagrange)
    if (associated(hecMAT%lagmat%indexU_lagrange)) deallocate(hecMAT%lagmat%indexU_lagrange)
    if (associated(hecMAT%lagmat%itemL_lagrange)) deallocate(hecMAT%lagmat%itemL_lagrange)
    if (associated(hecMAT%lagmat%itemU_lagrange)) deallocate(hecMAT%lagmat%itemU_lagrange)
    if (associated(hecMAT%lagmat%AL_lagrange)) deallocate(hecMAT%lagmat%AL_lagrange)
    if (associated(hecMAT%lagmat%AU_lagrange)) deallocate(hecMAT%lagmat%AU_lagrange)
    if (associated(hecMAT%lagmat%D_lagrange)) deallocate(hecMAT%lagmat%D_lagrange)
    if (associated(hecMAT%lagmat%B_lagrange)) deallocate(hecMAT%lagmat%B_lagrange)
    if (associated(hecMAT%lagmat%X_lagrange)) deallocate(hecMAT%lagmat%X_lagrange)
    if (associated(hecMAT%lagmat%Lagrange)) deallocate(hecMAT%lagmat%Lagrange)
  end subroutine hecmw_mat_finalize

  subroutine hecmw_mat_copy_val( hecMATorg, hecMAT )
    type(hecmwST_matrix), intent(in) :: hecMATorg
    type(hecmwST_matrix), intent(inout) :: hecMAT
    integer(kind=kint) :: ierr
    integer(kind=kint) :: i
    ierr = 0
    if (hecMAT%N    /= hecMATorg%N) ierr = 1
    if (hecMAT%NP   /= hecMATorg%NP) ierr = 1
    if (hecMAT%NDOF /= hecMATorg%NDOF) ierr = 1
    if (hecMAT%NPL  /= hecMATorg%NPL) ierr = 1
    if (hecMAT%NPU  /= hecMATorg%NPU) ierr = 1
    if (ierr /= 0) then
      write(0,*) 'ERROR: hecmw_mat_copy_val: different profile'
      stop
    endif
    do i = 1, size(hecMAT%D)
      hecMAT%D(i)  = hecMATorg%D(i)
    enddo
    do i = 1, size(hecMAT%AL)
      hecMAT%AL(i) = hecMATorg%AL(i)
    enddo
    do i = 1, size(hecMAT%AU)
      hecMAT%AU(i) = hecMATorg%AU(i)
    enddo
  end subroutine hecmw_mat_copy_val

  subroutine hecmw_mat_set_iter( hecMAT, iter )
    type(hecmwST_matrix) :: hecMAT
    integer(kind=kint) :: iter

    hecMAT%Iarray(IDX_I_ITER) = iter
  end subroutine hecmw_mat_set_iter

  function hecmw_mat_get_iter( hecMAT )
    integer(kind=kint) :: hecmw_mat_get_iter
    type(hecmwST_matrix) :: hecMAT

    hecmw_mat_get_iter = hecMAT%Iarray(IDX_I_ITER)
  end function hecmw_mat_get_iter

  subroutine hecmw_mat_set_method( hecMAT, method )
    type(hecmwST_matrix) :: hecMAT
    integer(kind=kint) :: method

    hecMAT%Iarray(IDX_I_METHOD) = method
  end subroutine hecmw_mat_set_method

  function hecmw_mat_get_method( hecMAT )
    integer(kind=kint) :: hecmw_mat_get_method
    type(hecmwST_matrix) :: hecMAT

    hecmw_mat_get_method = hecMAT%Iarray(IDX_I_METHOD)
  end function hecmw_mat_get_method

  subroutine hecmw_mat_set_method2( hecMAT, method2 )
    type(hecmwST_matrix) :: hecMAT
    integer(kind=kint) :: method2

    hecMAT%Iarray(IDX_I_METHOD2) = method2
  end subroutine hecmw_mat_set_method2

  function hecmw_mat_get_method2( hecMAT )
    integer(kind=kint) :: hecmw_mat_get_method2
    type(hecmwST_matrix) :: hecMAT

    hecmw_mat_get_method2 = hecMAT%Iarray(IDX_I_METHOD2)
  end function hecmw_mat_get_method2

  subroutine hecmw_mat_set_precond( hecMAT, precond )
    type(hecmwST_matrix) :: hecMAT
    integer(kind=kint) :: precond

    hecMAT%Iarray(IDX_I_PRECOND) = precond
  end subroutine hecmw_mat_set_precond

  function hecmw_mat_get_precond( hecMAT )
    integer(kind=kint) :: hecmw_mat_get_precond
    type(hecmwST_matrix) :: hecMAT

    hecmw_mat_get_precond = hecMAT%Iarray(IDX_I_PRECOND)
  end function hecmw_mat_get_precond

  subroutine hecmw_mat_set_nset( hecMAT, nset )
    type(hecmwST_matrix) :: hecMAT
    integer(kind=kint) :: nset

    hecMAT%Iarray(IDX_I_NSET) = nset
  end subroutine hecmw_mat_set_nset

  function hecmw_mat_get_nset( hecMAT )
    integer(kind=kint) :: hecmw_mat_get_nset
    type(hecmwST_matrix) :: hecMAT

    hecmw_mat_get_nset = hecMAT%Iarray(IDX_I_NSET)
  end function hecmw_mat_get_nset

  subroutine hecmw_mat_set_iterpremax( hecMAT, iterpremax )
    type(hecmwST_matrix) :: hecMAT
    integer(kind=kint) :: iterpremax

    if (iterpremax.lt.0) iterpremax= 0
    if (iterpremax.gt.4) iterpremax= 4

    hecMAT%Iarray(IDX_I_ITERPREMAX) = iterpremax
  end subroutine hecmw_mat_set_iterpremax

  function hecmw_mat_get_iterPREmax( hecMAT )
    integer(kind=kint) :: hecmw_mat_get_iterPREmax
    type(hecmwST_matrix) :: hecMAT

    hecmw_mat_get_iterPREmax = hecMAT%Iarray(IDX_I_ITERPREMAX)
  end function hecmw_mat_get_iterPREmax

  subroutine hecmw_mat_set_nrest( hecMAT, nrest )
    type(hecmwST_matrix) :: hecMAT
    integer(kind=kint) :: nrest

    hecMAT%Iarray(IDX_I_NREST) = nrest
  end subroutine hecmw_mat_set_nrest

  function hecmw_mat_get_nrest( hecMAT )
    integer(kind=kint) :: hecmw_mat_get_nrest
    type(hecmwST_matrix) :: hecMAT

    hecmw_mat_get_nrest = hecMAT%Iarray(IDX_I_NREST)
  end function hecmw_mat_get_nrest

  subroutine hecmw_mat_set_nbfgs( hecMAT, nbfgs )
    type(hecmwST_matrix) :: hecMAT
    integer(kind=kint) :: nbfgs

    hecMAT%Iarray(IDX_I_NBFGS) = nbfgs
  end subroutine hecmw_mat_set_nbfgs

  function hecmw_mat_get_nbfgs( hecMAT )
    integer(kind=kint) :: hecmw_mat_get_nbfgs
    type(hecmwST_matrix) :: hecMAT

    hecmw_mat_get_nbfgs = hecMAT%Iarray(IDX_I_NBFGS)
  end function hecmw_mat_get_nbfgs

  subroutine hecmw_mat_set_scaling( hecMAT, scaling )
    type(hecmwST_matrix) :: hecMAT
    integer(kind=kint) :: scaling

    hecMAT%Iarray(IDX_I_SCALING) = scaling
  end subroutine hecmw_mat_set_scaling

  function hecmw_mat_get_scaling( hecMAT )
    integer(kind=kint) :: hecmw_mat_get_scaling
    type(hecmwST_matrix) :: hecMAT

    hecmw_mat_get_scaling = hecMAT%Iarray(IDX_I_SCALING)
  end function hecmw_mat_get_scaling

  subroutine hecmw_mat_set_penalized( hecMAT, penalized )
    type(hecmwST_matrix) :: hecMAT
    integer(kind=kint) :: penalized

    hecMAT%Iarray(IDX_I_PENALIZED) = penalized
  end subroutine hecmw_mat_set_penalized

  function hecmw_mat_get_penalized( hecMAT )
    integer(kind=kint) :: hecmw_mat_get_penalized
    type(hecmwST_matrix) :: hecMAT

    hecmw_mat_get_penalized = hecMAT%Iarray(IDX_I_PENALIZED)
  end function hecmw_mat_get_penalized

  subroutine hecmw_mat_set_penalized_b( hecMAT, penalized_b )
    type(hecmwST_matrix) :: hecMAT
    integer(kind=kint) :: penalized_b

    hecMAT%Iarray(IDX_I_PENALIZED_B) = penalized_b
  end subroutine hecmw_mat_set_penalized_b

  function hecmw_mat_get_penalized_b( hecMAT )
    integer(kind=kint) :: hecmw_mat_get_penalized_b
    type(hecmwST_matrix) :: hecMAT

    hecmw_mat_get_penalized_b = hecMAT%Iarray(IDX_I_PENALIZED_B)
  end function hecmw_mat_get_penalized_b

  subroutine hecmw_mat_set_mpc_method( hecMAT, mpc_method )
    type(hecmwST_matrix) :: hecMAT
    integer(kind=kint) :: mpc_method

    hecMAT%Iarray(IDX_I_MPC_METHOD) = mpc_method
  end subroutine hecmw_mat_set_mpc_method

  function hecmw_mat_get_mpc_method( hecMAT )
    integer(kind=kint) :: hecmw_mat_get_mpc_method
    type(hecmwST_matrix) :: hecMAT

    hecmw_mat_get_mpc_method = hecMAT%Iarray(IDX_I_MPC_METHOD)
  end function hecmw_mat_get_mpc_method

  function hecmw_mat_get_estcond( hecMAT )
    integer(kind=kint) :: hecmw_mat_get_estcond
    type(hecmwST_matrix) :: hecMAT
    hecmw_mat_get_estcond = hecMAT%Iarray(IDX_I_ESTCOND)
  end function hecmw_mat_get_estcond

  subroutine hecmw_mat_set_estcond( hecMAT, estcond )
    type(hecmwST_matrix) :: hecMAT
    integer(kind=kint) :: estcond
    hecMAT%Iarray(IDX_I_ESTCOND) = estcond
  end subroutine hecmw_mat_set_estcond

  function hecmw_mat_get_recompute_residual( hecMAT )
    integer(kind=kint) :: hecmw_mat_get_recompute_residual
    type(hecmwST_matrix) :: hecMAT
    hecmw_mat_get_recompute_residual = hecMAT%Iarray(IDX_I_RECOMPUTE_RESIDUAL)
  end function hecmw_mat_get_recompute_residual

  subroutine hecmw_mat_set_recompute_residual( hecMAT, recompute_residual )
    type(hecmwST_matrix) :: hecMAT
    integer(kind=kint) :: recompute_residual
    hecMAT%Iarray(IDX_I_RECOMPUTE_RESIDUAL) = recompute_residual
  end subroutine hecmw_mat_set_recompute_residual

  function hecmw_mat_get_contact_elim( hecMAT )
    integer(kind=kint) :: hecmw_mat_get_contact_elim
    type(hecmwST_matrix) :: hecMAT
    hecmw_mat_get_contact_elim = hecMAT%Iarray(IDX_I_CONTACT_ELIM)
  end function hecmw_mat_get_contact_elim

  subroutine hecmw_mat_set_contact_elim( hecMAT, contact_elim )
    type(hecmwST_matrix) :: hecMAT
    integer(kind=kint) :: contact_elim
    hecMAT%Iarray(IDX_I_CONTACT_ELIM) = contact_elim
  end subroutine hecmw_mat_set_contact_elim

  subroutine hecmw_mat_set_iterlog( hecMAT, iterlog )
    type(hecmwST_matrix) :: hecMAT
    integer(kind=kint) :: iterlog

    hecMAT%Iarray(IDX_I_ITERLOG) = iterlog
  end subroutine hecmw_mat_set_iterlog

  function hecmw_mat_get_iterlog( hecMAT )
    integer(kind=kint) :: hecmw_mat_get_iterlog
    type(hecmwST_matrix) :: hecMAT

    hecmw_mat_get_iterlog = hecMAT%Iarray(IDX_I_ITERLOG)
  end function hecmw_mat_get_iterlog

  subroutine hecmw_mat_set_timelog( hecMAT, timelog )
    type(hecmwST_matrix) :: hecMAT
    integer(kind=kint) :: timelog

    hecMAT%Iarray(IDX_I_TIMELOG) = timelog
  end subroutine hecmw_mat_set_timelog

  function hecmw_mat_get_timelog( hecMAT )
    integer(kind=kint) :: hecmw_mat_get_timelog
    type(hecmwST_matrix) :: hecMAT

    hecmw_mat_get_timelog = hecMAT%Iarray(IDX_I_TIMELOG)
  end function hecmw_mat_get_timelog

  !> Diagnostic verbosity level, set independently of TIMELOG via the !SOLVER
  !! LOGLEVEL keyword (defaults to TIMELOG when LOGLEVEL is omitted).  Used by the
  !! preconditioners (ML, SA-AMG) to control their setup/solve log verbosity.
  subroutine hecmw_mat_set_loglevel( hecMAT, loglevel )
    type(hecmwST_matrix) :: hecMAT
    integer(kind=kint) :: loglevel

    hecMAT%Iarray(IDX_I_LOGLEVEL) = loglevel
  end subroutine hecmw_mat_set_loglevel

  function hecmw_mat_get_loglevel( hecMAT )
    integer(kind=kint) :: hecmw_mat_get_loglevel
    type(hecmwST_matrix) :: hecMAT

    hecmw_mat_get_loglevel = hecMAT%Iarray(IDX_I_LOGLEVEL)
  end function hecmw_mat_get_loglevel

  function hecmw_mat_get_dump( hecMAT )
    integer(kind=kint) :: hecmw_mat_get_dump
    type(hecmwST_matrix) :: hecMAT
    hecmw_mat_get_dump = hecMAT%Iarray(IDX_I_DUMP)
  end function hecmw_mat_get_dump

  subroutine hecmw_mat_set_dump( hecMAT, dump_type )
    type(hecmwST_matrix) :: hecMAT
    integer(kind=kint) :: dump_type
    hecMAT%Iarray(IDX_I_DUMP) = dump_type
  end subroutine hecmw_mat_set_dump

  function hecmw_mat_get_dump_exit( hecMAT )
    integer(kind=kint) :: hecmw_mat_get_dump_exit
    type(hecmwST_matrix) :: hecMAT
    hecmw_mat_get_dump_exit = hecMAT%Iarray(IDX_I_DUMP_EXIT)
  end function hecmw_mat_get_dump_exit

  subroutine hecmw_mat_set_dump_exit( hecMAT, dump_exit )
    type(hecmwST_matrix) :: hecMAT
    integer(kind=kint) :: dump_exit
    hecMAT%Iarray(IDX_I_DUMP_EXIT) = dump_exit
  end subroutine hecmw_mat_set_dump_exit

  function hecmw_mat_get_usejad( hecMAT )
    integer(kind=kint) :: hecmw_mat_get_usejad
    type(hecmwST_matrix) :: hecMAT
    hecmw_mat_get_usejad = hecMAT%Iarray(IDX_I_USEJAD)
  end function hecmw_mat_get_usejad

  subroutine hecmw_mat_set_usejad( hecMAT, usejad )
    type(hecmwST_matrix) :: hecMAT
    integer(kind=kint) :: usejad
    hecMAT%Iarray(IDX_I_USEJAD) = usejad
  end subroutine hecmw_mat_set_usejad

  function hecmw_mat_get_matvec_impl( hecMAT )
    integer(kind=kint) :: hecmw_mat_get_matvec_impl
    type(hecmwST_matrix) :: hecMAT
    hecmw_mat_get_matvec_impl = hecMAT%Iarray(IDX_I_MATVEC_IMPL)
  end function hecmw_mat_get_matvec_impl

  subroutine hecmw_mat_set_matvec_impl( hecMAT, matvec_impl )
    type(hecmwST_matrix) :: hecMAT
    integer(kind=kint) :: matvec_impl
    hecMAT%Iarray(IDX_I_MATVEC_IMPL) = matvec_impl
  end subroutine hecmw_mat_set_matvec_impl

  function hecmw_mat_get_precond_impl( hecMAT )
    integer(kind=kint) :: hecmw_mat_get_precond_impl
    type(hecmwST_matrix) :: hecMAT
    hecmw_mat_get_precond_impl = hecMAT%Iarray(IDX_I_PRECOND_IMPL)
  end function hecmw_mat_get_precond_impl

  subroutine hecmw_mat_set_precond_impl( hecMAT, precond_impl )
    type(hecmwST_matrix) :: hecMAT
    integer(kind=kint) :: precond_impl
    hecMAT%Iarray(IDX_I_PRECOND_IMPL) = precond_impl
  end subroutine hecmw_mat_set_precond_impl

  function hecmw_mat_get_ncolor_in( hecMAT )
    integer(kind=kint) :: hecmw_mat_get_ncolor_in
    type(hecmwST_matrix) :: hecMAT
    hecmw_mat_get_ncolor_in = hecMAT%Iarray(IDX_I_NCOLOR_IN)
  end function hecmw_mat_get_ncolor_in

  subroutine hecmw_mat_set_ncolor_in( hecMAT, ncolor_in )
    type(hecmwST_matrix) :: hecMAT
    integer(kind=kint) :: ncolor_in
    hecMAT%Iarray(IDX_I_NCOLOR_IN) = ncolor_in
  end subroutine hecmw_mat_set_ncolor_in

  function hecmw_mat_get_maxrecycle_precond( hecMAT )
    integer(kind=kint) :: hecmw_mat_get_maxrecycle_precond
    type(hecmwST_matrix) :: hecMAT
    hecmw_mat_get_maxrecycle_precond = hecMAT%Iarray(IDX_I_MAXRECYCLE_PRECOND)
  end function hecmw_mat_get_maxrecycle_precond

  subroutine hecmw_mat_set_maxrecycle_precond( hecMAT, maxrecycle_precond )
    type(hecmwST_matrix) :: hecMAT
    integer(kind=kint) :: maxrecycle_precond
    if (maxrecycle_precond > 100) maxrecycle_precond = 100
    hecMAT%Iarray(IDX_I_MAXRECYCLE_PRECOND) = maxrecycle_precond
  end subroutine hecmw_mat_set_maxrecycle_precond

  function hecmw_mat_get_nrecycle_precond( hecMAT )
    integer(kind=kint) :: hecmw_mat_get_nrecycle_precond
    type(hecmwST_matrix) :: hecMAT
    hecmw_mat_get_nrecycle_precond = hecMAT%Iarray(IDX_I_NRECYCLE_PRECOND)
  end function hecmw_mat_get_nrecycle_precond

  subroutine hecmw_mat_reset_nrecycle_precond( hecMAT )
    type(hecmwST_matrix) :: hecMAT
    hecMAT%Iarray(IDX_I_NRECYCLE_PRECOND) = 0
  end subroutine hecmw_mat_reset_nrecycle_precond

  subroutine hecmw_mat_incr_nrecycle_precond( hecMAT )
    type(hecmwST_matrix) :: hecMAT
    hecMAT%Iarray(IDX_I_NRECYCLE_PRECOND) = hecMAT%Iarray(IDX_I_NRECYCLE_PRECOND) + 1
  end subroutine hecmw_mat_incr_nrecycle_precond

  function hecmw_mat_get_niter_precond_setup( hecMAT )
    integer(kind=kint) :: hecmw_mat_get_niter_precond_setup
    type(hecmwST_matrix) :: hecMAT
    hecmw_mat_get_niter_precond_setup = hecMAT%Iarray(IDX_I_NITER_PRECOND_SETUP)
  end function hecmw_mat_get_niter_precond_setup

  subroutine hecmw_mat_set_niter_precond_setup( hecMAT, niter )
    type(hecmwST_matrix) :: hecMAT
    integer(kind=kint) :: niter
    hecMAT%Iarray(IDX_I_NITER_PRECOND_SETUP) = niter
  end subroutine hecmw_mat_set_niter_precond_setup

  function hecmw_mat_get_flag_numfact( hecMAT )
    integer(kind=kint) :: hecmw_mat_get_flag_numfact
    type(hecmwST_matrix) :: hecMAT
    hecmw_mat_get_flag_numfact = hecMAT%Iarray(IDX_I_FLAG_NUMFACT)
  end function hecmw_mat_get_flag_numfact

  subroutine hecmw_mat_set_flag_numfact( hecMAT, flag_numfact )
    type(hecmwST_matrix) :: hecMAT
    integer(kind=kint) :: flag_numfact
    hecMAT%Iarray(IDX_I_FLAG_NUMFACT) = flag_numfact
  end subroutine hecmw_mat_set_flag_numfact

  function hecmw_mat_get_flag_symbfact( hecMAT )
    integer(kind=kint) :: hecmw_mat_get_flag_symbfact
    type(hecmwST_matrix) :: hecMAT
    hecmw_mat_get_flag_symbfact = hecMAT%Iarray(IDX_I_FLAG_SYMBFACT)
  end function hecmw_mat_get_flag_symbfact

  subroutine hecmw_mat_set_flag_symbfact( hecMAT, flag_symbfact )
    type(hecmwST_matrix) :: hecMAT
    integer(kind=kint) :: flag_symbfact
    hecMAT%Iarray(IDX_I_FLAG_SYMBFACT) = flag_symbfact
  end subroutine hecmw_mat_set_flag_symbfact

  subroutine hecmw_mat_clear_flag_symbfact( hecMAT )
    type(hecmwST_matrix) :: hecMAT
    hecMAT%Iarray(IDX_I_FLAG_SYMBFACT) = 0
  end subroutine hecmw_mat_clear_flag_symbfact

  function hecmw_mat_get_solver_type( hecMAT )
    integer(kind=kint) :: hecmw_mat_get_solver_type
    type(hecmwST_matrix) :: hecMAT
    hecmw_mat_get_solver_type = hecMAT%Iarray(IDX_I_SOLVER_TYPE)
  end function hecmw_mat_get_solver_type

  subroutine hecmw_mat_set_solver_type( hecMAT, solver_type )
    type(hecmwST_matrix) :: hecMAT
    integer(kind=kint) :: solver_type
    hecMAT%Iarray(IDX_I_SOLVER_TYPE) = solver_type
  end subroutine hecmw_mat_set_solver_type

  subroutine hecmw_mat_set_flag_converged( hecMAT, flag_converged )
    type(hecmwST_matrix) :: hecMAT
    integer(kind=kint) :: flag_converged
    hecMAT%Iarray(IDX_I_FLAG_CONVERGED) = flag_converged
  end subroutine hecmw_mat_set_flag_converged

  function hecmw_mat_get_flag_converged( hecMAT )
    integer(kind=kint) :: hecmw_mat_get_flag_converged
    type(hecmwST_matrix) :: hecMAT
    hecmw_mat_get_flag_converged = hecMAT%Iarray(IDX_I_FLAG_CONVERGED)
  end function hecmw_mat_get_flag_converged

  subroutine hecmw_mat_set_flag_diverged( hecMAT, flag_diverged )
    type(hecmwST_matrix) :: hecMAT
    integer(kind=kint) :: flag_diverged
    hecMAT%Iarray(IDX_I_FLAG_DIVERGED) = flag_diverged
  end subroutine hecmw_mat_set_flag_diverged

  function hecmw_mat_get_flag_diverged( hecMAT )
    integer(kind=kint) :: hecmw_mat_get_flag_diverged
    type(hecmwST_matrix) :: hecMAT
    hecmw_mat_get_flag_diverged = hecMAT%Iarray(IDX_I_FLAG_DIVERGED)
  end function hecmw_mat_get_flag_diverged

  subroutine hecmw_mat_set_solver_opt( hecMAT, solver_opt )
    type(hecmwST_matrix) :: hecMAT
    integer(kind=kint) :: solver_opt(:)
    integer(kind=kint) :: nopt
    nopt = IDX_I_SOLVER_OPT_E - IDX_I_SOLVER_OPT_S + 1
    hecMAT%Iarray(IDX_I_SOLVER_OPT_S:IDX_I_SOLVER_OPT_E) = solver_opt(1:nopt)
  end subroutine hecmw_mat_set_solver_opt

  subroutine hecmw_mat_get_solver_opt( hecMAT, solver_opt )
    type(hecmwST_matrix) :: hecMAT
    integer(kind=kint) :: solver_opt(:)
    integer(kind=kint) :: nopt
    nopt = IDX_I_SOLVER_OPT_E - IDX_I_SOLVER_OPT_S + 1
    solver_opt(1:nopt) = hecMAT%Iarray(IDX_I_SOLVER_OPT_S:IDX_I_SOLVER_OPT_E)
  end subroutine hecmw_mat_get_solver_opt

  subroutine hecmw_mat_set_solver_ropt( hecMAT, solver_ropt )
    type(hecmwST_matrix) :: hecMAT
    real(kind=kreal) :: solver_ropt(:)
    integer(kind=kint) :: nopt
    nopt = IDX_R_SOLVER_OPT_E - IDX_R_SOLVER_OPT_S + 1
    hecMAT%Rarray(IDX_R_SOLVER_OPT_S:IDX_R_SOLVER_OPT_E) = solver_ropt(1:nopt)
  end subroutine hecmw_mat_set_solver_ropt

  subroutine hecmw_mat_get_solver_ropt( hecMAT, solver_ropt )
    type(hecmwST_matrix) :: hecMAT
    real(kind=kreal) :: solver_ropt(:)
    integer(kind=kint) :: nopt
    nopt = IDX_R_SOLVER_OPT_E - IDX_R_SOLVER_OPT_S + 1
    solver_ropt(1:nopt) = hecMAT%Rarray(IDX_R_SOLVER_OPT_S:IDX_R_SOLVER_OPT_E)
  end subroutine hecmw_mat_get_solver_ropt

  subroutine hecmw_mat_set_resid( hecMAT, resid )
    type(hecmwST_matrix) :: hecMAT
    real(kind=kreal) :: resid

    hecMAT%Rarray(IDX_R_RESID) = resid
  end subroutine hecmw_mat_set_resid

  function hecmw_mat_get_resid( hecMAT )
    real(kind=kreal) :: hecmw_mat_get_resid
    type(hecmwST_matrix) :: hecMAT

    hecmw_mat_get_resid = hecMAT%Rarray(IDX_R_RESID)
  end function hecmw_mat_get_resid

  subroutine hecmw_mat_set_sigma_diag( hecMAT, sigma_diag )
    type(hecmwST_matrix) :: hecMAT
    real(kind=kreal) :: sigma_diag

    if( sigma_diag < 0.d0 ) then
      hecMAT%Rarray(IDX_R_SIGMA_DIAG) = -1.d0
    elseif( sigma_diag < 1.d0 ) then
      hecMAT%Rarray(IDX_R_SIGMA_DIAG) = 1.d0
    elseif( sigma_diag > 2.d0 ) then
      hecMAT%Rarray(IDX_R_SIGMA_DIAG) = 2.d0
    else
      hecMAT%Rarray(IDX_R_SIGMA_DIAG) = sigma_diag
    endif
  end subroutine hecmw_mat_set_sigma_diag

  function hecmw_mat_get_sigma_diag( hecMAT )
    real(kind=kreal) :: hecmw_mat_get_sigma_diag
    type(hecmwST_matrix) :: hecMAT

    hecmw_mat_get_sigma_diag = hecMAT%Rarray(IDX_R_SIGMA_DIAG)
  end function hecmw_mat_get_sigma_diag

  subroutine hecmw_mat_set_omega( hecMAT, omega )
    type(hecmwST_matrix) :: hecMAT
    real(kind=kreal) :: omega

    ! the preconditioner is defined only for 0 < omega < 2; anything else, including
    ! values within machine epsilon of 0 or 2, falls back to plain SSOR
    if (omega < 0.d0 .or. omega > 2.d0 .or. abs(omega) < epsilon(1.d0) &
        .or. abs(omega - 2.d0) < epsilon(1.d0)) then
      hecMAT%Rarray(IDX_R_OMEGA) = 1.d0
    else
      hecMAT%Rarray(IDX_R_OMEGA) = omega
    endif
  end subroutine hecmw_mat_set_omega

  function hecmw_mat_get_omega( hecMAT )
    real(kind=kreal) :: hecmw_mat_get_omega
    type(hecmwST_matrix) :: hecMAT

    hecmw_mat_get_omega = hecMAT%Rarray(IDX_R_OMEGA)
  end function hecmw_mat_get_omega

  subroutine hecmw_mat_set_thresh( hecMAT, thresh )
    type(hecmwST_matrix) :: hecMAT
    real(kind=kreal) :: thresh

    hecMAT%Rarray(IDX_R_THRESH) = thresh
  end subroutine hecmw_mat_set_thresh

  function hecmw_mat_get_thresh( hecMAT )
    real(kind=kreal) :: hecmw_mat_get_thresh
    type(hecmwST_matrix) :: hecMAT

    hecmw_mat_get_thresh = hecMAT%Rarray(IDX_R_THRESH)
  end function hecmw_mat_get_thresh

  subroutine hecmw_mat_set_filter( hecMAT, filter )
    type(hecmwST_matrix) :: hecMAT
    real(kind=kreal) :: filter

    hecMAT%Rarray(IDX_R_FILTER) = filter
  end subroutine hecmw_mat_set_filter

  function hecmw_mat_get_filter( hecMAT )
    real(kind=kreal) :: hecmw_mat_get_filter
    type(hecmwST_matrix) :: hecMAT

    hecmw_mat_get_filter = hecMAT%Rarray(IDX_R_FILTER)
  end function hecmw_mat_get_filter

  subroutine hecmw_mat_set_penalty( hecMAT, penalty )
    type(hecmwST_matrix) :: hecMAT
    real(kind=kreal) :: penalty

    hecMAT%Rarray(IDX_R_PENALTY) = penalty
  end subroutine hecmw_mat_set_penalty

  function hecmw_mat_get_penalty( hecMAT )
    real(kind=kreal) :: hecmw_mat_get_penalty
    type(hecmwST_matrix) :: hecMAT

    hecmw_mat_get_penalty = hecMAT%Rarray(IDX_R_PENALTY)
  end function hecmw_mat_get_penalty

  subroutine hecmw_mat_set_penalty_alpha( hecMAT, alpha )
    type(hecmwST_matrix) :: hecMAT
    real(kind=kreal) :: alpha

    hecMAT%Rarray(IDX_R_PENALTY_ALPHA) = alpha
  end subroutine hecmw_mat_set_penalty_alpha

  function hecmw_mat_get_penalty_alpha( hecMAT )
    real(kind=kreal) :: hecmw_mat_get_penalty_alpha
    type(hecmwST_matrix) :: hecMAT

    hecmw_mat_get_penalty_alpha = hecMAT%Rarray(IDX_R_PENALTY_ALPHA)
  end function hecmw_mat_get_penalty_alpha

  function hecmw_mat_diag_max(hecMAT, hecMESH)
    real(kind=kreal) :: hecmw_mat_diag_max
    type (hecmwST_matrix) :: hecMAT
    type (hecmwST_local_mesh) :: hecMESH
    integer(kind=kint) :: ndiag, i

    hecmw_mat_diag_max = -1.0e20
    ndiag = hecMAT%NDOF**2 * hecMAT%NP
    do i = 1, ndiag
      if( hecMAT%D(i) > hecmw_mat_diag_max ) hecmw_mat_diag_max = hecMAT%D(i)
    enddo
    call hecmw_allREDUCE_R1(hecMESH, hecmw_mat_diag_max, hecmw_max)
  end function hecmw_mat_diag_max

  !> Extract diagonal components from matrix D into a 1D vector
  !> Returns: diag(i) = D(ndof*ndof*(node-1) + (dof-1)*ndof + dof) for node i, dof component
  !> Size of returned vector = NDOF * NP
  function hecmw_mat_diag(hecMAT) result(diag)
    type(hecmwST_matrix), intent(in), target :: hecMAT
    real(kind=kreal), pointer :: diag(:)
    integer(kind=kint) :: i, k, idx, ndof, np
    
    ndof = hecMAT%NDOF
    np = hecMAT%NP
    allocate(diag(ndof * np))
    
    do i = 1, np
      do k = 1, ndof
        idx = ndof * ndof * (i - 1) + (k-1) * ndof + k
        diag(ndof * (i - 1) + k) = hecMAT%D(idx)
      enddo
    enddo
  end function hecmw_mat_diag

  subroutine hecmw_mat_recycle_precond_setting( hecMAT )
    type (hecmwST_matrix) :: hecMAT
    integer(kind=kint) :: nrecycle, maxrecycle
    if (hecMAT%Iarray(IDX_I_FLAG_SYMBFACT) >= 1) then
      hecMAT%Iarray(IDX_I_FLAG_NUMFACT)=1
      call hecmw_mat_reset_nrecycle_precond(hecMAT)
    elseif (hecMAT%Iarray(IDX_I_FLAG_NUMFACT) > 1) then
      call hecmw_mat_reset_nrecycle_precond(hecMAT)
      hecMAT%Iarray(IDX_I_FLAG_NUMFACT) = 1
    elseif (hecMAT%Iarray(IDX_I_FLAG_NUMFACT) == 1) then
      nrecycle = hecmw_mat_get_nrecycle_precond(hecMAT)
      maxrecycle = hecmw_mat_get_maxrecycle_precond(hecMAT)
      if ( nrecycle < maxrecycle ) then
        hecMAT%Iarray(IDX_I_FLAG_NUMFACT) = 0
        call hecmw_mat_incr_nrecycle_precond(hecMAT)
      else
        call hecmw_mat_reset_nrecycle_precond(hecMAT)
      endif
    endif
  end subroutine hecmw_mat_recycle_precond_setting

  subroutine hecmw_mat_substitute( dest, src )
    type (hecmwST_matrix), intent(inout) :: dest
    type (hecmwST_matrix), intent(inout) :: src
    dest%N = src%N
    dest%NP = src%NP
    dest%NPL = src%NPL
    dest%NPU = src%NPU
    dest%NDOF = src%NDOF
    if (associated(src%D)) dest%D => src%D
    if (associated(src%B)) dest%B => src%B
    if (associated(src%X)) dest%X => src%X
    if (associated(src%AL)) dest%AL => src%AL
    if (associated(src%AU)) dest%AU => src%AU
    if (associated(src%indexL)) dest%indexL => src%indexL
    if (associated(src%indexU)) dest%indexU => src%indexU
    if (associated(src%itemL)) dest%itemL => src%itemL
    if (associated(src%itemU)) dest%itemU => src%itemU
    dest%Iarray(:) = src%Iarray(:)
    dest%Rarray(:) = src%Rarray(:)
  end subroutine hecmw_mat_substitute

  !> Integrate matrix components into a single array for efficient access
  !>
  !> This subroutine combines the lower (AL), diagonal (D), and upper (AU) 
  !> components of the matrix into a single array (A) for each non-zero entry. 
  !> The indexA and itemA arrays are also constructed to map the original 
  !> matrix structure to the integrated format. This is particularly useful for 
  !> GPU computations where coalesced memory access is important.
  !>
  !> @note This subroutine is a no-op on CPU-only builds.
  !>
  !> @note This subroutine is only compiled when _OPENACC is defined, 
  !> indicating that it is intended for use in an OpenACC parallel environment.
  subroutine hecmw_mat_integrate( hecMAT )
    type (hecmwST_matrix), intent(inout) :: hecMAT
#ifdef _OPENACC
    integer(kind=kint) :: i, j, k, nn, pre, pp, jS, jE

    nn = hecMAT%NDOF * hecMAT%NDOF
    hecMAT%NPA = hecMAT%NP + hecMAT%NPL + hecMAT%NPU
    if (associated(hecMAT%A))      deallocate(hecMAT%A)
    if (associated(hecMAT%indexA)) deallocate(hecMAT%indexA)
    if (associated(hecMAT%itemA))  deallocate(hecMAT%itemA)
    allocate (hecMAT%A(nn * hecMAT%NPA))
    allocate (hecMAT%indexA(0:hecMAT%NP))
    allocate (hecMAT%itemA(hecMAT%NPA))
    hecMAT%indexA(0) = 0

    pre = 0
    pp = 0
    !$acc parallel loop private(i, j, k, pre, pp, jS, jE)
    do i = 1, hecMAT%NP
      hecMAT%indexA(i) = i + hecMAT%indexL(i) + hecMAT%indexU(i)

      pre = i - 1 + hecMAT%indexU(i - 1)
      jS= hecMAT%indexL(i - 1) + 1
      jE= hecMAT%indexL(i  )
      do j = jS, jE
        pp = pre + j
        hecMAT%itemA(pp) = hecMAT%itemL(j)
        do k = -nn+1, 0
          hecMAT%A(nn * pp + k) = hecMAT%AL(nn * j + k)
        enddo
      enddo

      pp = i + hecMAT%indexU(i - 1) + hecMAT%indexL(i)
      hecMAT%itemA(pp) = i
      do k = -nn+1, 0
        hecMAT%A(nn * pp + k) = hecMAT%D(nn * i + k)
      enddo

      pre = i + hecMAT%indexL(i)
      jS= hecMAT%indexU(i - 1) + 1
      jE= hecMAT%indexU(i  )
      do j = jS, jE
        pp = pre + j
        hecMAT%itemA(pp) = hecMAT%itemU(j)
        do k = -nn+1, 0
          hecMAT%A(nn * pp + k) = hecMAT%AU(nn * j + k)
        enddo
      enddo
    enddo
    !$acc end parallel
#endif
  end subroutine hecmw_mat_integrate

  subroutine hecmw_mat_block_transpose_33(mat)
    real(kind=kreal), intent(inout) :: mat(9)
#ifdef HECMW_ARCH_FX64

    real(kind=kreal) :: tmp

    tmp = mat(2)
    mat(2) = mat(4)
    mat(4) = tmp

    tmp = mat(3)
    mat(3) = mat(7)
    mat(7) = tmp

    tmp = mat(6)
    mat(6) = mat(8)
    mat(8) = tmp
#endif
  end subroutine

end module hecmw_matrix_misc
