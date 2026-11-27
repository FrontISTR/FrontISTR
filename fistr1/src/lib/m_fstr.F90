!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
! If new header is supported, change according to following method.    !
!  1) Increase FSTR_CTRL_HEADER_NUMBER                                 !
!  2) Add new header name to fstr_ctrl_header_names                    !
!  3) Describe new function to get parameters from control file        !
!     in fstr_ctrl.f90                                                 !
!  4) Describe new subroutine to set values of the parameter           !
!     in fstr_setup.f90                                                !
!  5) If initial values are necessary, set the value                   !
!     in subroutine fstr_setup_init in fstr_setup.f90                  !
!> \brief  This module defines common data and basic structures for analysis
module m_fstr
  use hecmw
  use m_common_struct
  use m_step
  use m_out
  use m_timepoint
  use m_elemact
  use mMechGauss
  use mContactDef

  implicit none

  public

  !> CONSTANTS
  !> general
  integer(kind=kint), parameter :: kYES = 1
  integer(kind=kint), parameter :: kNO  = 0
  integer(kind=kint), parameter :: kON  = 1
  integer(kind=kint), parameter :: kOFF = 0

  !> solution type (st)
  integer(kind=kint), parameter :: kstPRECHECK = 0
  integer(kind=kint), parameter :: kstSTATIC   = 1
  integer(kind=kint), parameter :: kstEIGEN    = 2
  integer(kind=kint), parameter :: kstHEAT     = 3
  integer(kind=kint), parameter :: kstDYNAMIC  = 4
  !integer(kind=kint), parameter :: kstNLSTATIC  = 5
  integer(kind=kint), parameter :: kstSTATICEIGEN = 6
  integer(kind=kint), parameter :: kstNZPROF      = 7

  !> solver method (sm)    !CAUTION : (<=100):indirect, (>100):direct
  integer(kind=kint), parameter :: ksmCG       = 1
  integer(kind=kint), parameter :: ksmBiCGSTAB = 2
  integer(kind=kint), parameter :: ksmGMRES    = 3
  integer(kind=kint), parameter :: ksmGPBiCG   = 4
  integer(kind=kint), parameter :: ksmGMRESR   = 5
  integer(kind=kint), parameter :: ksmGMRESREN = 6
  integer(kind=kint), parameter :: ksmPipeCG   = 8
  integer(kind=kint), parameter :: ksmGroppCG  = 9
  integer(kind=kint), parameter :: ksmDIRECT   = 101

  !> nonlinear solver method (nsm)
  integer(kind=kint), parameter :: knsmNEWTON      = 1
  integer(kind=kint), parameter :: knsmQUASINEWTON = 2

  !> contact analysis algorithm
  integer(kind=kint), parameter :: kcaSLagrange = 1
  integer(kind=kint), parameter :: kcaALagrange = 2

  !> boundary condition file type (bcf)
  integer(kind=kint), parameter :: kbcfFSTR     =  0  ! BC described in fstr control file (default)
  integer(kind=kint), parameter :: kbcfNASTRAN  =  1  ! nastran file

  integer(kind=kint), parameter :: kbcInitial   =  1
  integer(kind=kint), parameter :: kbcTransit   =  2

  !> mass matrix type
  integer(kind=kint), parameter :: kMassLumped     = 1
  integer(kind=kint), parameter :: kMassConsistent = 2

  !> restart type
  integer(kind=kint), parameter :: restart_outLast = 1
  integer(kind=kint), parameter :: restart_outAll  = 2

  !> section control
  integer(kind=kint), parameter :: kel241FI     =  1
  integer(kind=kint), parameter :: kel241RI     =  2

  integer(kind=kint), parameter :: kel242FI     =  1
  integer(kind=kint), parameter :: kel242RI     =  2

  integer(kind=kint), parameter :: kel341FI     =  1
  integer(kind=kint), parameter :: kel341SESNS  =  2

  integer(kind=kint), parameter :: kel361FI     =  1
  integer(kind=kint), parameter :: kel361BBAR   =  2
  integer(kind=kint), parameter :: kel361IC     =  3
  integer(kind=kint), parameter :: kel361FBAR   =  4
  integer(kind=kint), parameter :: kel361UP     =  5
  integer(kind=kint), parameter :: kel361RI     =  6

  integer(kind=kint), parameter :: kel362FI     =  1
  integer(kind=kint), parameter :: kel362RI     =  2

  integer(kind=kint), parameter :: kel611EULER      =  1
  integer(kind=kint), parameter :: kel611TIMOSHENKO =  2

  integer(kind=kint), parameter :: kFLOADTYPE_NODE = 1
  integer(kind=kint), parameter :: kFLOADTYPE_SURF = 2

  integer(kind=kint), parameter :: kFLOADCASE_RE = 1
  integer(kind=kint), parameter :: kFLOADCASE_IM = 2

  !> iteration control
  integer(kind=kint), parameter :: kitrContinue = 0
  integer(kind=kint), parameter :: kitrConverged = 1
  integer(kind=kint), parameter :: kitrDiverged = 2
  integer(kind=kint), parameter :: kitrFloatingError = 3


  !> PARALLEL EXECUTION
  integer(kind = kint) :: myrank
  integer(kind = kint) :: nprocs

  !> PARALLEL CONTACT FLAG
  logical :: paraContactFlag = .false.

  !> FILE NAME
  character(len=HECMW_FILENAME_LEN) :: cntfilNAME
  character(len=HECMW_FILENAME_LEN) :: restartfilNAME

  !> FILE HANDLER
  integer(kind=kint), parameter :: ILOG = 16 ! log
  integer(kind=kint), parameter :: ISTA = 17 ! status
  integer(kind=kint), parameter :: IUTB = 18 ! utable
  integer(kind=kint), parameter :: IMSG = 51 ! message (myrank == 0 only)
  integer(kind=kint), parameter :: IDBG = 52 ! debug
  integer(kind=kint), parameter :: IFVS = 53 ! visual.ini file
  integer(kind=kint), parameter :: IRESOUT = 100 ! ~110, keeping for result output file

  !> OUTPUT STRESS/STRAIN TYPE
  integer(kind=kint), parameter :: kOPSS_SOLUTION = 1
  integer(kind=kint), parameter :: kOPSS_MATERIAL = 2
  integer(kind=kint)            :: OPSSTYPE = kOPSS_SOLUTION ! output stress/strain type

  type tInitialCondition
     character(len=HECMW_FILENAME_LEN)          :: cond_name
     integer                    :: node_elem = 0                !< node =0;  element =1
     integer                    :: grpid = 0
     integer, pointer           :: intval(:)     => null()      !< if -1, not initialized, otherwise dof number
     real(kind=kreal), pointer  :: realval(:)    => null()      !< initial value
  end type
  type( tInitialCondition ), pointer, save :: g_InitialCnd(:) => null()

  !>  FSTR INNER CONTROL PARAMETERS  (fstrPARAM)
  type fstr_param
    integer(kind=kint) :: solution_type=0            !< solution type number
    integer(kind=kint) :: solver_method=0            !< solver method number
    integer(kind=kint) :: nlsolver_method=0          !< solver method number for nonlinear equation
    logical            :: nlgeom=.false.             !< is geometrical nonlinearity considered

    !> STATIC !HEAT
    integer(kind=kint) :: analysis_n=0             !< Number of analysis
    real(kind=kreal), pointer  :: dtime(:)=>null() !< STEP_DLTIME
    real(kind=kreal), pointer  :: etime(:)=>null() !< STEP_EETIME
    real(kind=kreal), pointer  :: dtmin(:)=>null() !< STEP_DELMIN
    real(kind=kreal), pointer  :: delmax(:)=>null()!< STEP_DELMAX
    integer(kind=kint), pointer:: itmax(:)=>null() !< 
    real(kind=kreal), pointer  :: eps(:)=>null()   !< 
    real(kind=kreal)           :: ref_temp=0.d0    !< 
    integer(kind=kint)         :: timepoint_id=0   !< time point ID for heat analysis

    !> output control
    integer(kind=kint) :: fg_echo=kOFF       !< output echo   (kYES/kNO) (=IECHO)
    integer(kind=kint) :: fg_result=kOFF     !< output result (kYES/kNO) (=IRESULT)
    integer(kind=kint) :: fg_visual=kOFF     !< visualization (kYES/kNO) (=IVISUAL)

    !> for heat ...
    integer(kind=kint) :: fg_irres=kNO      !< restart read     (=IRRES)
    integer(kind=kint) :: fg_iwres=kNO      !< restart write    (=IWRES)
    integer(kind=kint) :: nrres=0           !< NRRES
    integer(kind=kint) :: nprint=0          !< NPRINT

    !> index table for global node ID sorting
    integer(kind=kint) :: n_node=0        !< hecMESH%n_node
    integer(kind=kint) :: nn_internal=0   !< hecMESH%nn_internal
    integer(kind=kint), pointer :: global_local_ID(:,:)=>null()  !> (2:nn_internal) (1,:):global, (2,:):local

    !> for couple analysis
    integer( kind=kint ) :: fg_couple=0          !< (default:0)
    integer( kind=kint ) :: fg_couple_type=0     !< (default:0)
    integer( kind=kint ) :: fg_couple_first=0    !< (default:0)
    integer( kind=kint ) :: fg_couple_window=0   !< (default:0)

    !> for restart control
    integer( kind=kint ) :: restart_out_type=0   !< output type of restart file
    integer( kind=kint ) :: restart_version=0    !< version of restart file

    !> for contact analysis
    integer( kind=kint ) :: contact_algo=0            !< contact analysis algorithm number(SLagrange or Alagrange)
    integer( kind=kint ) :: augiter=0                 !< augmentation iteration for ALagrange algorithm
    logical              :: fric_cone_follow=.false.  !< if the ALagrange friction cone follows the applied normal force
    real( kind=kreal )   :: eps_fric_band=0.d0        !< hysteresis half-band of the stick/slip switch (0 = no band)
    type(tContactParam), pointer :: contactparam(:)=>null()  !< parameter sets for contact scan
    type(tContactInterference), pointer :: contact_if(:)=>null()  !< parameter sets for contact scan
    type(tInteractionProperty), pointer :: intprop(:)=>null()     !< interaction properties of contact pairs

    !> for auto increment and cutback
    type(tParamAutoInc), pointer :: ainc(:)=>null()      !< auto increment control
    type(time_points), pointer :: timepoints(:)=>null()  !< time points data

    !> for convergence check
    type(tParamConverg), pointer :: cnvparam(:)=>null()    !< convergence criteria
  end type fstr_param

  !> Data for STATIC ANSLYSIS  (fstrSOLID)
  type fstr_solid_physic_val
    real(kind=kreal), pointer :: STRESS(:) => null()   !< nodal stress
    real(kind=kreal), pointer :: STRAIN(:) => null()   !< nodal strain
    real(kind=kreal), pointer :: MISES(:) => null()    !< nodal MISES

    real(kind=kreal), pointer :: PSTRESS(:) => null()   !< nodal principal stress
    real(kind=kreal), pointer :: PSTRAIN(:) => null()   !< nodal principal strain
    real(kind=kreal), pointer :: PSTRESS_VECT(:,:) => null()  !< nodal principal stress vector
    real(kind=kreal), pointer :: PSTRAIN_VECT(:,:) => null()  !< nodal principal strain vector

    real(kind=kreal), pointer :: ESTRESS(:) => null()  !< elemental stress
    real(kind=kreal), pointer :: ESTRAIN(:) => null()  !< elemental strain
    real(kind=kreal), pointer :: EMISES(:) => null()   !< elemental MISES
    real(kind=kreal), pointer :: EPLSTRAIN(:) => null()   !< elemental plastic strain

    real(kind=kreal), pointer :: EPSTRESS(:) => null()  !< elemental principal stress
    real(kind=kreal), pointer :: EPSTRAIN(:) => null()  !< elemental principal strain
    real(kind=kreal), pointer :: EPSTRESS_VECT(:,:) => null()  !< elemental principal stress vector
    real(kind=kreal), pointer :: EPSTRAIN_VECT(:,:) => null()  !< elemental principal strain vector
    real(kind=kreal), pointer :: ENQM(:) => null()     !< elemental NQM


    type(fstr_solid_physic_val), pointer :: LAYER(:) => null()   !< Laminated Shell's layer (1,2,3,4,5,...)
    type(fstr_solid_physic_val), pointer :: PLUS => null()   !< for SHELL PLUS
    type(fstr_solid_physic_val), pointer :: MINUS => null()  !< for SHELL MINUS
  end type fstr_solid_physic_val

  type fstr_solid
    integer(kind=kint) :: file_type=0         ! kbcfFSTR or kbcfNASTRAN
    integer(kind=kint) :: nstep_tot=0

    type(step_info), pointer       :: step_ctrl(:)  =>null()   !< step information
    type(t_output_ctrl),  pointer  :: output_ctrl(:)=>null()   !< output  information

    !> BOUNDARY
    integer(kind=kint) :: BOUNDARY_ngrp_tot=0                  !< Following boundary conditions
    integer(kind=kint), pointer :: BOUNDARY_ngrp_GRPID  (:)  =>null()
    integer(kind=kint), pointer :: BOUNDARY_ngrp_ID     (:)  =>null()
    integer(kind=kint), pointer :: BOUNDARY_ngrp_type   (:)  =>null()
    integer(kind=kint), pointer :: BOUNDARY_ngrp_amp    (:)  =>null()
    real(kind=kreal), pointer   :: BOUNDARY_ngrp_val    (:)  =>null()
    integer(kind=kint), pointer :: BOUNDARY_ngrp_istot  (:)  =>null()
    integer(kind=kint) :: BOUNDARY_ngrp_rot=0                 !< number of rotational boundary conditions
    integer(kind=kint), pointer :: BOUNDARY_ngrp_rotID     (:) =>null()
    integer(kind=kint), pointer :: BOUNDARY_ngrp_centerID  (:) =>null()

    !> VELOCITY
    integer(kind=kint) :: VELOCITY_type=0
    integer(kind=kint) :: VELOCITY_ngrp_tot=0                 !< Following velocity boundary condition
    integer(kind=kint), pointer :: VELOCITY_ngrp_GRPID  (:)  =>null()
    integer(kind=kint), pointer :: VELOCITY_ngrp_ID     (:)  =>null()
    integer(kind=kint), pointer :: VELOCITY_ngrp_type   (:)  =>null()
    integer(kind=kint), pointer :: VELOCITY_ngrp_amp    (:)  =>null()
    real(kind=kreal), pointer   :: VELOCITY_ngrp_val    (:)  =>null()
    integer(kind=kint) :: VELOCITY_ngrp_rot=0                 !< number of rotational velocity boundary conditions
    integer(kind=kint), pointer :: VELOCITY_ngrp_rotID    (:) =>null()
    integer(kind=kint), pointer :: VELOCITY_ngrp_centerID (:) =>null()

    !> ACCELERATION
    integer(kind=kint) :: ACCELERATION_type=0
    integer(kind=kint) :: ACCELERATION_ngrp_tot=0              !< Following accelerate boundary condition
    integer(kind=kint), pointer :: ACCELERATION_ngrp_GRPID  (:)  =>null()
    integer(kind=kint), pointer :: ACCELERATION_ngrp_ID     (:)  =>null()
    integer(kind=kint), pointer :: ACCELERATION_ngrp_type   (:)  =>null()
    integer(kind=kint), pointer :: ACCELERATION_ngrp_amp    (:)  =>null()
    real(kind=kreal), pointer   :: ACCELERATION_ngrp_val    (:)  =>null()

    !> CLOAD
    integer(kind=kint) :: CLOAD_ngrp_tot=0                     !< Following concetrated external load
    integer(kind=kint), pointer :: CLOAD_ngrp_GRPID     (:) =>null()
    integer(kind=kint), pointer :: CLOAD_ngrp_ID        (:) =>null()
    integer(kind=kint), pointer :: CLOAD_ngrp_DOF       (:) =>null()
    integer(kind=kint), pointer :: CLOAD_ngrp_amp       (:) =>null()
    real(kind=kreal), pointer   :: CLOAD_ngrp_val       (:) =>null()
    integer(kind=kint) :: CLOAD_ngrp_rot=0                   !< number of torque load conditions
    integer(kind=kint), pointer :: CLOAD_ngrp_rotID     (:) =>null()
    integer(kind=kint), pointer :: CLOAD_ngrp_centerID  (:) =>null()

    !> DLOAD
    integer(kind=kint) :: DLOAD_ngrp_tot=0                       !< Following distributed external load
    integer(kind=kint) :: DLOAD_follow=0
    integer(kind=kint), pointer :: DLOAD_ngrp_GRPID     (:) =>null()
    integer(kind=kint), pointer :: DLOAD_ngrp_ID        (:) =>null()
    integer(kind=kint), pointer :: DLOAD_ngrp_LID       (:) =>null()
    integer(kind=kint), pointer :: DLOAD_ngrp_amp       (:) =>null()
    real(kind=kreal), pointer   :: DLOAD_ngrp_params    (:,:) =>null()

    !> TEMPERATURE
    integer(kind=kint) :: TEMP_ngrp_tot=0                        !< Following temperature conditions
    integer(kind=kint) :: TEMP_irres=0
    integer(kind=kint) :: TEMP_tstep=0
    integer(kind=kint) :: TEMP_interval=0
    integer(kind=kint) :: TEMP_rtype=0      ! type of reading result; 1: step-based; 2: time-based
    real(kind=kreal)   :: TEMP_FACTOR=0.d0
    integer(kind=kint), pointer :: TEMP_ngrp_GRPID     (:) =>null()
    integer(kind=kint), pointer :: TEMP_ngrp_ID        (:) =>null()
    real(kind=kreal), pointer   :: TEMP_ngrp_val       (:) =>null()

    !> SPRING
    integer(kind=kint) :: SPRING_ngrp_tot=0                      !< Following spring boundary conditions
    integer(kind=kint), pointer :: SPRING_ngrp_GRPID    (:) =>null()
    integer(kind=kint), pointer :: SPRING_ngrp_ID       (:) =>null()
    integer(kind=kint), pointer :: SPRING_ngrp_DOF      (:) =>null()
    integer(kind=kint), pointer :: SPRING_ngrp_amp      (:) =>null()
    real(kind=kreal), pointer   :: SPRING_ngrp_val      (:) =>null()
    integer(kind=kint), pointer :: SPRING_incremental   (:) =>null()    !< resist only the current increment or not

    !> ELEMACT
    type(tElemact) :: elemact

    !> for couple analysis
    integer( kind=kint ) :: COUPLE_ngrp_tot=0                   !< Following for coupling analysis
    integer( kind=kint ),pointer :: COUPLE_ngrp_ID(:) =>null()

    !> VALUE
    integer(kind=kint) :: maxn_gauss=0

    real(kind=kreal), pointer :: STRESS(:) =>null()    !< nodal stress
    real(kind=kreal), pointer :: STRAIN(:) =>null()    !< nodal strain
    real(kind=kreal), pointer :: MISES(:) =>null()     !< nodal MISES

    real(kind=kreal), pointer :: PSTRESS(:) =>null()   !< nodal principal stress
    real(kind=kreal), pointer :: PSTRAIN(:) =>null()   !< nodal principal strain
    real(kind=kreal), pointer :: PSTRESS_VECT(:,:) =>null()   !< nodal principal stress vector
    real(kind=kreal), pointer :: PSTRAIN_VECT(:,:) =>null()   !< nodal principal strain vector

    real(kind=kreal), pointer :: ESTRESS(:) =>null()   !< elemental stress
    real(kind=kreal), pointer :: ESTRAIN(:) =>null()   !< elemental strain
    real(kind=kreal), pointer :: EMISES(:) =>null()    !< elemental MISES
    real(kind=kreal), pointer :: EPLSTRAIN(:) =>null()    !< elemental plastic strain

    real(kind=kreal), pointer :: EPSTRESS(:) =>null()   !< elemental principal stress
    real(kind=kreal), pointer :: EPSTRAIN(:) =>null()   !< elemental principal strain
    real(kind=kreal), pointer :: EPSTRESS_VECT(:,:) =>null()   !< elemental principal stress vector
    real(kind=kreal), pointer :: EPSTRAIN_VECT(:,:) =>null()   !< elemental principal strain vector

    real(kind=kreal), pointer :: TNSTRAIN(:) =>null()   !< thermal nodal strain
    real(kind=kreal), pointer :: TESTRAIN(:) =>null()   !< thermal elemental strain

    real(kind=kreal), pointer :: YIELD_RATIO(:) =>null()    !< yield ratio

    real(kind=kreal), pointer :: ENQM(:) =>null()      !< elemental NQM
    real(kind=kreal), pointer :: REACTION(:) =>null()    !< reaction_force

    real(kind=kreal), pointer :: CONT_NFORCE(:) =>null()  !< contact normal force for output
    real(kind=kreal), pointer :: CONT_FRIC(:) =>null()    !< contact friction force for output
    real(kind=kreal), pointer :: CONT_RELVEL(:) =>null()  !< contact ralative velocity for output
    real(kind=kreal), pointer :: CONT_STATE(:) =>null()   !< contact state for output
    integer(kind=kint), pointer :: CONT_SGRP_ID(:) =>null() !< contact element surf ids for output
    real(kind=kreal), pointer :: CONT_AREA(:) =>null()    !< contact area
    real(kind=kreal), pointer :: CONT_NTRAC(:) =>null()   !< contact normal traction force for output
    real(kind=kreal), pointer :: CONT_FTRAC(:) =>null()   !< contact friction traction force for output
    real(kind=kreal), pointer :: EMBED_NFORCE(:) =>null()  !< embed force for output

    type(fstr_solid_physic_val), pointer :: SOLID=>null()     !< for solid physical value stracture
    type(fstr_solid_physic_val), pointer :: SHELL=>null()     !< for shell physical value stracture
    type(fstr_solid_physic_val), pointer :: BEAM =>null()     !< for beam physical value stracture

    !> ANALYSIS CONTROL for NLGEOM
    integer(kind=kint) :: restart_nout=0   !< output interval of restart file
    !< (if  .gt.0) restart file write
    !< (if  .lt.0) restart file read and write
    integer(kind=kint) :: restart_nin=0    !< input number of restart
    type(step_info)    :: step_ctrl_restart  !< step information for restart

    integer(kind=kint) :: max_lyr=0          !< maximum num of layer
    integer(kind=kint) :: is_33shell=0
    integer(kind=kint) :: is_33beam=0
    integer(kind=kint) :: is_heat=0
    integer(kind=kint) :: max_ncon_stf=0     !< maximum num of stiffness matrix size
    integer(kind=kint) :: max_ncon=0         !< maximum num of element connectivity
    integer(kind=kint), pointer :: is_rot(:) => null()
    integer(kind=kint) :: elemopt361=0
    logical            :: is_smoothing_active=.false.
    real(kind=kreal)   :: FACTOR     (2)=0.d0      !< factor of incrementation
    !< 1:time t  2: time t+dt
    !> for increment control
    integer(kind=kint) :: NRstat_i(10)=0     !< statistics of newton iteration (integer)
    real(kind=kreal)   :: NRstat_r(10)=0.d0  !< statistics of newton iteration (real)
    integer(kind=kint) :: AutoINC_stat=0     !< status of auto-increment control
    integer(kind=kint) :: CutBack_stat=0     !< status of cutback control

    real(kind=kreal), pointer :: GL          (:) => null()          !< external force
    real(kind=kreal), pointer :: GL0         (:) => null()           !< external force
    real(kind=kreal), pointer :: EFORCE      (:) => null()           !< external force
    real(kind=kreal), pointer :: QFORCE      (:) => null()           !< equivalent nodal force
    real(kind=kreal), pointer :: QFORCE_bak  (:) => null()           !< equivalent nodal force at the beginning of curr step
    real(kind=kreal), pointer :: DFORCE      (:) => null()           !< force on dynamic analysis
    real(kind=kreal), pointer :: unode(:)      => null()   !< disp at the beginning of curr step
    real(kind=kreal), pointer :: unode_bak(:)  => null()   !< disp at the beginning of curr step
    real(kind=kreal), pointer :: dunode(:)     => null()   !< curr total disp
    real(kind=kreal), pointer :: ddunode(:)    => null()   !< =hecMESH%X, disp increment
    logical :: has_finite_rotation_kinematics=.false.
    logical :: finite_rotation_state_ready=.false.
    integer(kind=kint), pointer :: shell_node_mode(:) => null() !< 0:inactive, 1:finite-rotation shell node
    integer(kind=kint), pointer :: shell_rot_state(:) => null() !< 0:inactive, 1:initialized finite-rotation shell node
    real(kind=kreal), pointer :: shell_ref_triad(:) => null()   !< reference shell nodal triads, fixed after initialization
    real(kind=kreal), pointer :: shell_triad(:)     => null()   !< converged shell nodal triads, 9 values/node
    real(kind=kreal), pointer :: shell_triad_bak(:) => null()   !< shell nodal triads at the beginning of curr step
    real(kind=kreal), pointer :: shell_dtriad(:)    => null()   !< current Newton trial shell nodal triads
    real(kind=kreal), pointer :: shell_drill(:)     => null()   !< converged drilling scalar per node
    real(kind=kreal), pointer :: shell_drill_bak(:) => null()   !< drilling scalar at the beginning of curr step
    real(kind=kreal), pointer :: shell_ddrill(:)    => null()   !< current Newton trial drilling scalar per node
    real(kind=kreal), pointer :: temperature(:)=> null()   !< =temperature
    real(kind=kreal), pointer :: temp_bak(:)   => null()
    real(kind=kreal), pointer :: last_temp(:)  => null()

    type( tElement ), pointer :: elements(:)   =>null()  !< elements information
    type( tMaterial ),pointer :: materials(:)  =>null()  !< material properties
    integer                   :: n_contacts=0            !< number of contact conditions
    type( tContact ), pointer :: contacts(:)   =>null()  !< contact information
    integer                   :: n_embeds=0              !< number of embed conditions
    type( tContact ), pointer :: embeds(:)     =>null()  !< contact information
    integer                   :: n_fix_mpc=0             !< number mpc conditions user defined
    real(kind=kreal), pointer :: mpc_const(:)  =>null()  !< bakeup of hecmwST_mpc%mpc_const
    type(tSection), pointer   :: sections(:)   =>null()  !< definition of section referred by elements(i)%sectionID

    ! for cutback
    ! ####################### Notice #######################
    ! # If you add new variables to store analysis status, #
    ! # - backup variables with postfix "_bkup" here       #
    ! # - backup process to module m_fstr_Cutback          #
    ! # must be added if necessary.                        #
    ! ######################################################
    real(kind=kreal), pointer :: unode_bkup(:)     => null() !< disp at the beginning of curr step (backup)
    real(kind=kreal), pointer :: QFORCE_bkup(:)    => null() !< equivalent nodal force (backup)
    real(kind=kreal), pointer :: DFORCE_bkup(:)    => null() !< equivalent nodal force (backup)
    real(kind=kreal), pointer :: last_temp_bkup(:) => null()
    real(kind=kreal), pointer :: shell_triad_bkup(:) => null()
    real(kind=kreal), pointer :: shell_drill_bkup(:) => null()
    type( tElement ), pointer :: elements_bkup(:)  =>null()  !< elements information (backup)
    type( tContact ), pointer :: contacts_bkup(:)  =>null()  !< contact information (backup)
    type( tContact ), pointer :: embeds_bkup(:)  =>null()  !< contact information (backup)
  end type fstr_solid

  !> Data for HEAT ANSLYSIS  (fstrHEAT)
  type fstr_heat
    !> Crank-Nicolson parameter
    integer(kind=kint) :: is_steady=0
    real(kind=kreal)   :: beta=0.d0
    logical :: is_iter_max_limit=.false.

    !> TIME CONTROL
    integer(kind=kint) :: STEPtot=0
    integer(kind=kint) :: restart_nout=0
    real(kind=kreal), pointer :: STEP_DLTIME(:)=>null(), STEP_EETIME(:)=>null()
    real(kind=kreal), pointer :: STEP_DELMIN(:)=>null(), STEP_DELMAX(:)=>null()
    integer(kind=kint) :: timepoint_id=0

    !> MATERIAL
    integer(kind=kint) :: MATERIALtot=0
    character(len=HECMW_NAME_LEN), pointer :: mat_name(:)=>null() !< material names (same order as hecMESH%material)
    integer(kind=kint), pointer :: RHOtab(:)=>null(), CPtab(:)=>null(), CONDtab(:)=>null()
    real(kind=kreal), pointer :: RHO(:,:)=>null(), RHOtemp(:,:)=>null()
    real(kind=kreal), pointer :: CP(:,:)=>null(),  CPtemp(:,:)=>null()
    real(kind=kreal), pointer :: COND(:,:)=>null(), CONDtemp(:,:)=>null()

    real(kind=kreal), pointer :: RHOfuncA(:,:)=>null(), RHOfuncB(:,:)=>null()
    real(kind=kreal), pointer :: CPfuncA(:,:)=>null(), CPfuncB(:,:)=>null()
    real(kind=kreal), pointer :: CONDfuncA(:,:)=>null(), CONDfuncB(:,:)=>null()

    !> AMPLITUDE
    integer(kind=kint) :: AMPLITUDEtot=0
    integer(kind=kint), pointer :: AMPLtab(:)=>null()
    real(kind=kreal), pointer :: AMPL(:,:)=>null(), AMPLtime (:,:)=>null()
    real(kind=kreal), pointer :: AMPLfuncA(:,:)=>null(),  AMPLfuncB(:,:)=>null()

    !> VALUE
    real(kind=kreal), pointer :: TEMP0(:)=>null()
    real(kind=kreal), pointer :: TEMPC(:)=>null()
    real(kind=kreal), pointer :: TEMP(:)=>null()

    !> ROTATIONAL DUMMY NODE OF 641/761/781, which carries no temperature
    logical, pointer :: is_dummy_node(:)=>null()

    !> FIXTEMP
    integer(kind=kint) :: T_FIX_tot=0
    integer(kind=kint), pointer :: T_FIX_node(:)=>null()
    integer(kind=kint), pointer :: T_FIX_ampl(:)=>null()
    real(kind=kreal), pointer :: T_FIX_val(:)=>null()

    !> CFLUX
    integer(kind=kint) :: Q_NOD_tot=0
    integer(kind=kint), pointer :: Q_NOD_node(:)=>null()
    integer(kind=kint), pointer :: Q_NOD_ampl(:)=>null()
    real(kind=kreal), pointer :: Q_NOD_val(:)=>null()

    !> DFLUX (not used)
    integer(kind=kint) :: Q_VOL_tot=0
    integer(kind=kint), pointer :: Q_VOL_elem(:)=>null()
    integer(kind=kint), pointer :: Q_VOL_ampl(:)=>null()
    real(kind=kreal), pointer :: Q_VOL_val(:)=>null()

    !> DFLUX, !SFLUX
    integer(kind=kint) :: Q_SUF_tot=0
    integer(kind=kint), pointer :: Q_SUF_elem(:)=>null()
    integer(kind=kint), pointer :: Q_SUF_ampl(:)=>null()
    integer(kind=kint), pointer :: Q_SUF_surf(:)=>null()
    real(kind=kreal), pointer :: Q_SUF_val(:)=>null()

    !> RADIATE, !SRADIATE
    integer(kind=kint) :: R_SUF_tot=0
    integer(kind=kint), pointer :: R_SUF_elem(:)=>null()
    integer(kind=kint), pointer :: R_SUF_ampl(:,:)=>null()
    integer(kind=kint), pointer :: R_SUF_surf(:)=>null()
    real(kind=kreal), pointer :: R_SUF_val(:,:)=>null()

    !> FILM, SFILM
    integer(kind=kint) :: H_SUF_tot=0
    integer(kind=kint), pointer :: H_SUF_elem(:)=>null()
    integer(kind=kint), pointer :: H_SUF_ampl(:,:)=>null()
    integer(kind=kint), pointer :: H_SUF_surf(:)=>null()
    real(kind=kreal), pointer :: H_SUF_val(:,:)=>null()

    integer(kind=kint)  :: WL_tot=0
    type(tWeldLine), pointer :: weldline(:) => null()

    !> ELEMACT
    type(tElemact) :: elemact
  end type fstr_heat

  !> Data for DYNAMIC ANSLYSIS  (fstrDYNAMIC)
  type fstr_dynamic
    !> ANALYSIS TYPE CONTROL
    integer(kind=kint) :: idx_eqa=0     ! implicit or explicit
    integer(kind=kint) :: idx_resp=0    ! time history or steady-state harmonic response analysis

    !> TIME CONTROL
    integer(kind=kint) :: n_step=0      ! total step number of analysis
    real(kind=kreal)   :: t_start=0.d0  ! start time of analysis
    real(kind=kreal)   :: t_curr=0.d0   ! current time of analysis
    real(kind=kreal)   :: t_end=0.d0    ! end time of analysis
    real(kind=kreal)   :: t_delta=0.d0  ! time increment
    integer(kind=kint) :: restart_nout=0! output interval of restart file
    ! (if  .gt.0) restart file write
    ! (if  .lt.0) restart file read and write
    integer(kind=kint) :: restart_nin=0 !input number of restart file

    !> Newmark-beta parameter
    real(kind=kreal)   :: gamma=0.d0    ! Newmark-beta parameter gamma
    real(kind=kreal)   :: beta=0.d0     ! Newmark-beta parameter beta

    !> HHT parameter
    real(kind=kreal)   :: alpha=0.d0    ! HHT parameter alpha

    !> mass matrix control
    integer(kind=kint) :: idx_mas=0     ! kMassLumped or kMassConsistent

    !> damping control
    integer(kind=kint) :: idx_dmp=0     ! damping type
    real(kind=kreal)   :: ray_m=0.d0    ! Rayleigh damping parameter Rm
    real(kind=kreal)   :: ray_k=0.d0    ! Rayleigh damping parameter Rk

    !> initialization control
    logical           :: VarInitialize=.false. ! initialization flag

    !> OUTPUT CONTROL
    integer(kind=kint) :: nout=0         ! output interval of result
    integer(kind=kint) :: ngrp_monit=0   ! node of monitoring result
    integer(kind=kint) :: nout_monit=0   ! output interval of result monitoring
    integer(kind=kint) :: iout_list(6)=0 ! 0:not output  1:output
    ! iout_list(1): displacement
    ! iout_list(2): velocity
    ! iout_list(3): acceleration
    ! iout_list(4): reaction force
    ! iout_list(5): strain
    ! iout_list(6): stress

    !> VALUE
    real(kind=kreal), pointer :: DISP  (:,:) => null()  !> Displacement, U(t+dt), U(t), U(t-dt)
    real(kind=kreal), pointer :: VEL   (:,:) => null()  !> Velocity
    real(kind=kreal), pointer :: ACC   (:,:) => null()  !> Acceleration
    real(kind=kreal), pointer :: HHT_FORCE(:) => null() !> HHT: force except inertia at t_n

    real(kind=kreal) :: kineticEnergy=0.d0
    real(kind=kreal) :: strainEnergy=0.d0
    real(kind=kreal) :: totalEnergy=0.d0

    !> temporary quantity
    real(kind=kreal), pointer :: VEC1  (:) => null()
    real(kind=kreal), pointer :: VEC2  (:) => null()
    real(kind=kreal), pointer :: VEC3  (:) => null()

    integer(kind=kint) :: dynamic_IW4        =   204
    integer(kind=kint) :: dynamic_IW5        =   205
    integer(kind=kint) :: dynamic_IW6        =   206
    integer(kind=kint) :: dynamic_IW7        =   207
    integer(kind=kint) :: dynamic_IW8        =   208
    integer(kind=kint) :: dynamic_IW9        =   209
    integer(kind=kint) :: dynamic_IW10       =   210
  end type fstr_dynamic

  type fstr_freqanalysis
    integer(kind=kint)                :: FLOAD_ngrp_tot=0
    integer(kind=kint), pointer       :: FLOAD_ngrp_GRPID(:) => null()
    integer(kind=kint), pointer       :: FLOAD_ngrp_ID(:)    => null()
    integer(kind=kint), pointer       :: FLOAD_ngrp_TYPE(:)  => null()
    integer(kind=kint), pointer       :: FLOAD_ngrp_DOF(:)   => null()
    real(kind=kreal), pointer         :: FLOAD_ngrp_valre(:) => null()
    real(kind=kreal), pointer         :: FLOAD_ngrp_valim(:) => null()
    !acceleration input given by !FACCELERATION (one entry per data line)
    integer(kind=kint)                :: FACC_ngrp_tot=0                 !< number of entries
    integer(kind=kint), pointer       :: FACC_ngrp_ID(:)     => null() !< node group ID
    integer(kind=kint), pointer       :: FACC_ngrp_type(:)   => null() !< 10*dof_start + dof_end (same as !ACCELERATION)
    real(kind=kreal), pointer         :: FACC_ngrp_valre(:)  => null() !< real part of the acceleration amplitude (LOAD CASE=1)
    real(kind=kreal), pointer         :: FACC_ngrp_valim(:)  => null() !< imaginary part of the acceleration amplitude (LOAD CASE=2)
    character(len=HECMW_FILENAME_LEN) :: eigenlog_filename = ""
    integer(kind=kint)                :: start_mode=0
    integer(kind=kint)                :: end_mode=0
  end type fstr_freqanalysis

  type fstr_freqanalysis_data
    integer(kind=kint)        :: numMode=0
    integer(kind=kint)        :: numNodeDOF=0
    real(kind=kreal), pointer :: eigOmega(:)    => null()
    real(kind=kreal), pointer :: eigVector(:,:) => null()
    real(kind=kreal)           :: rayAlpha=0.d0, rayBeta=0.d0
  end type fstr_freqanalysis_data

  !> Package of data used by Lanczos eigenvalue solver
  type fstr_eigen
    !> Allocatable array, used or Lanczos eigenvalue analysis
    integer(kind=kint)  :: nget=0    ! Solved eigen value number (default:5)
    integer(kind=kint)  :: maxiter=0 ! Max. Lcz iterations (default:60)
    integer(kind=kint)  :: iter=0    ! Max. Lcz iterations (default:60)
    real   (kind=kreal) :: sigma=0.d0     ! 0.0
    real   (kind=kreal) :: tolerance=0.d0 ! Lcz tolerance (default:1.0e-8)
    real   (kind=kreal) :: totalmass=0.d0
    real   (kind=kreal), pointer :: eigval(:) => null()
    real   (kind=kreal), pointer :: eigvec(:,:) => null()
    real   (kind=kreal), pointer :: resid(:) => null()
    real   (kind=kreal), pointer :: filter(:) => null()
    real   (kind=kreal), pointer :: mass(:) => null()
    real   (kind=kreal), pointer :: effmass(:) => null()
    real   (kind=kreal), pointer :: partfactor(:) => null()
    logical :: is_free = .false.
  end type fstr_eigen

  !> Data for coupling analysis
  type fstr_couple
    !> for revocap
    integer( kind=kint )   :: dof=0            ! == 3
    integer( kind=kint )   :: ndof=0           ! total dof (coupled_node_n*dof)
    integer( kind=kint )   :: coupled_node_n=0
    !> note) following types depend on revocap
    integer, pointer       :: coupled_node(:) => null()  ! local node id sent from revocap
    real( kind=8 ),pointer :: trac(:) => null()          ! input  (x,y,z,x,y,z ... )
    real( kind=8 ),pointer :: disp(:) => null()          ! output (x,y,z,x,y,z ... )
    real( kind=8 ),pointer :: velo(:) => null()          ! output (x,y,z,x,y,z ... )
    real( kind=8 ),pointer :: accel(:) => null()         ! output (x,y,z,x,y,z ... )
    !> for inner use
    integer( kind=kint ),pointer :: index(:) => null()   ! size:total node num.
    !>  -1:not relation, >1:index of coupled_node
  end type fstr_couple

  !> Data for weld line
  type tWeldLine
    integer(kind=kint) :: egrpid=0
    real( kind=kreal ) :: I=0.d0
    real( kind=kreal ) :: U=0.d0
    real( kind=kreal ) :: coe=0.d0
    real( kind=kreal ) :: v=0.d0
    integer(kind=kint) :: xyz=0
    real(kind=kreal)   :: n1=0.d0, n2=0.d0
    real(kind=kreal)   :: distol=0.d0
    real(kind=kreal)   :: tstart=0.d0
  end type tWeldLine

  !> Data for section control
  type tSection
    !integer              :: mat_ID=0
    !integer              :: iset=0
    !integer              :: orien_ID=0
    real(kind=kreal)     :: thickness=0.d0
    integer              :: elemopt241=kel241FI
    integer              :: elemopt242=kel242FI
    integer              :: elemopt341=0
    !integer              :: elemopt342=0
    !integer              :: elemopt351=0
    !integer              :: elemopt352=0
    integer              :: elemopt361=0
    integer              :: elemopt362=kel362FI
    integer              :: elemopt611=0
  end type tSection

  !> Integration points of the material state of a plane or solid element:
  !> gausses(i) of the element is the state at points(:,i).
  type tSolidQuad
    integer(kind=kint) :: npoints = 0
    real(kind=kreal)   :: points(3,27)
    real(kind=kreal)   :: weights(27)
  end type tSolidQuad

contains

  !> Terminate the analysis with a classified exit status.
  !> MPI_ABORT does not perform the Fortran I/O finalization, so the log
  !> units opened by FrontISTR itself are flushed here before the abort.
  subroutine fstr_abort( code )
    integer(kind=kint), intent(in) :: code
    integer(kind=kint) :: ios

    flush( ILOG, iostat=ios )
    if( myrank == 0 ) then
      flush( ISTA, iostat=ios )
      flush( IMSG, iostat=ios )
    endif
    call hecmw_abort( hecmw_comm_get_comm(), code )
  end subroutine fstr_abort

  !> Whether the section selects the reduced integration of the element type.
  !> The section is read only here and when gausses(:) is allocated: afterwards the
  !> size of gausses(:) tells the rule of the element.
  logical function fstr_section_is_reduced( etype, section )
    use elementInfo, only: fe_quad4n, fe_quad8n, fe_hex8n, fe_hex20n
    integer(kind=kint), intent(in) :: etype
    type(tSection), intent(in)     :: section

    select case( etype )
    case( fe_quad4n )
      fstr_section_is_reduced = section%elemopt241 == kel241RI
    case( fe_quad8n )
      fstr_section_is_reduced = section%elemopt242 == kel242RI
    case( fe_hex8n )
      fstr_section_is_reduced = section%elemopt361 == kel361RI
    case( fe_hex20n )
      fstr_section_is_reduced = section%elemopt362 == kel362RI
    case default
      fstr_section_is_reduced = .false.
    end select
  end function fstr_section_is_reduced

  !> Number of material states of an element, which is the size of its gausses(:).
  integer(kind=kint) function fstr_material_point_count( etype, reduced )
    use elementInfo, only: fe_quad4n, fe_quad8n, fe_hex8n, fe_hex20n, NumOfQuadPoints
    integer(kind=kint), intent(in) :: etype
    logical, intent(in)            :: reduced

    fstr_material_point_count = NumOfQuadPoints( etype )
    if( .not. reduced ) return
    select case( etype )
    case( fe_quad4n, fe_hex8n )
      fstr_material_point_count = 1
    case( fe_quad8n )
      fstr_material_point_count = 4
    case( fe_hex20n )
      fstr_material_point_count = 8
    end select
  end function fstr_material_point_count

  !> Whether the element holds the material states of a reduced rule.
  logical function fstr_element_is_reduced( element )
    use elementInfo, only: NumOfQuadPoints
    type(tElement), intent(in) :: element

    fstr_element_is_reduced = .false.
    if( associated(element%gausses) ) &
      fstr_element_is_reduced = size(element%gausses) < NumOfQuadPoints( element%etype )
  end function fstr_element_is_reduced

  !> Points and weights of the material states of an element, chosen by their number.
  !> The rule changes only the points: the shape functions remain those of etype.
  subroutine fstr_get_solid_quad( etype, nstate, quad )
    use elementInfo, only: fe_quad4n, fe_quad8n, fe_hex8n, fe_hex20n, NumOfQuadPoints, getQuadPoint, getWeight
    use Quadrature, only: gauss2d1, weight2d1, gauss2d2, weight2d2, gauss3d1, weight3d1, gauss3d2, weight3d2
    integer(kind=kint), intent(in) :: etype
    integer(kind=kint), intent(in) :: nstate !< size of gausses(:) of the element
    type(tSolidQuad), intent(out)  :: quad
    integer(kind=kint) :: i

    quad%npoints = nstate
    if( nstate == NumOfQuadPoints( etype ) ) then
      do i = 1, nstate
        call getQuadPoint( etype, i, quad%points(:,i) )
        quad%weights(i) = getWeight( etype, i )
      enddo
      return
    endif

    if( nstate /= fstr_material_point_count( etype, .true. ) ) &
      stop "The material states of the element do not match any integration rule"
    select case( etype )
    case( fe_quad4n )
      quad%points(1:2,1) = gauss2d1(:,1)
      quad%weights(1)    = weight2d1(1)
    case( fe_quad8n )
      quad%points(1:2,1:nstate) = gauss2d2(:,1:nstate)
      quad%weights(1:nstate)    = weight2d2(1:nstate)
    case( fe_hex8n )
      quad%points(:,1) = gauss3d1(:,1)
      quad%weights(1)  = weight3d1(1)
    case( fe_hex20n )
      quad%points(:,1:nstate) = gauss3d2(:,1:nstate)
      quad%weights(1:nstate)  = weight3d2(1:nstate)
    end select
  end subroutine fstr_get_solid_quad

  subroutine fstr_nullify_initial_condition( cond )
    implicit none
    type( tInitialCondition ) :: cond
    nullify( cond%intval )
    nullify( cond%realval )
  end subroutine

  !> NULL POINTER SETTING TO AVOID RUNTIME ERROR
  subroutine fstr_nullify_fstr_param( P )
    implicit none
    type( fstr_param ) :: P

    nullify( P%dtime )
    nullify( P%etime )
    nullify( P%dtmin )
    nullify( P%delmax )
    nullify( P%itmax )
    nullify( P%eps )
    nullify( P%global_local_ID)
    nullify( P%contactparam )
    nullify( P%contact_if )
    nullify( P%intprop )
    nullify( P%ainc )
    nullify( P%timepoints )
    nullify( P%cnvparam )
  end subroutine fstr_nullify_fstr_param

  subroutine fstr_nullify_solid_physic_val( P )
    implicit none
    type( fstr_solid_physic_val ) :: P
    nullify( P%STRESS )
    nullify( P%STRAIN )
    nullify( P%MISES )

    nullify( P%PSTRESS )
    nullify( P%PSTRAIN )
    nullify( P%PSTRESS_VECT )
    nullify( P%PSTRAIN_VECT )

    nullify( P%ESTRESS )
    nullify( P%ESTRAIN )
    nullify( P%EMISES )
    nullify( P%EPLSTRAIN )

    nullify( P%EPSTRESS )
    nullify( P%EPSTRAIN )
    nullify( P%EPSTRESS_VECT )
    nullify( P%EPSTRAIN_VECT )
    nullify( P%ENQM )

    nullify( P%LAYER )
    nullify( P%PLUS )
    nullify( P%MINUS )
  end subroutine fstr_nullify_solid_physic_val

  subroutine fstr_nullify_fstr_solid( S )
    implicit none
    type( fstr_solid ) :: S

    nullify( S%step_ctrl )
    nullify( S%output_ctrl )

    nullify( S%BOUNDARY_ngrp_GRPID )
    nullify( S%BOUNDARY_ngrp_ID )
    nullify( S%BOUNDARY_ngrp_type )
    nullify( S%BOUNDARY_ngrp_amp )
    nullify( S%BOUNDARY_ngrp_val )
    nullify( S%BOUNDARY_ngrp_istot )
    nullify( S%BOUNDARY_ngrp_rotID )
    nullify( S%BOUNDARY_ngrp_centerID )

    nullify( S%VELOCITY_ngrp_GRPID )
    nullify( S%VELOCITY_ngrp_ID )
    nullify( S%VELOCITY_ngrp_type )
    nullify( S%VELOCITY_ngrp_amp )
    nullify( S%VELOCITY_ngrp_val )
    nullify( S%VELOCITY_ngrp_rotID )
    nullify( S%VELOCITY_ngrp_centerID )

    nullify( S%ACCELERATION_ngrp_GRPID )
    nullify( S%ACCELERATION_ngrp_ID )
    nullify( S%ACCELERATION_ngrp_type )
    nullify( S%ACCELERATION_ngrp_amp )
    nullify( S%ACCELERATION_ngrp_val )

    nullify( S%CLOAD_ngrp_GRPID )
    nullify( S%CLOAD_ngrp_ID )
    nullify( S%CLOAD_ngrp_DOF )
    nullify( S%CLOAD_ngrp_amp )
    nullify( S%CLOAD_ngrp_val )
    nullify( S%CLOAD_ngrp_rotID )
    nullify( S%CLOAD_ngrp_centerID )

    nullify( S%DLOAD_ngrp_GRPID )
    nullify( S%DLOAD_ngrp_ID )
    nullify( S%DLOAD_ngrp_LID )
    nullify( S%DLOAD_ngrp_amp )
    nullify( S%DLOAD_ngrp_params )

    nullify( S%TEMP_ngrp_GRPID )
    nullify( S%TEMP_ngrp_ID )
    nullify( S%TEMP_ngrp_val )

    nullify( S%SPRING_ngrp_GRPID )
    nullify( S%SPRING_ngrp_ID )
    nullify( S%SPRING_ngrp_DOF )
    nullify( S%SPRING_ngrp_amp )
    nullify( S%SPRING_ngrp_val )
    nullify( S%SPRING_incremental )

    nullify( S%COUPLE_ngrp_ID )

    nullify( S%STRESS )
    nullify( S%STRAIN )
    nullify( S%MISES )
    nullify( S%PSTRESS )
    nullify( S%PSTRAIN )
    nullify( S%PSTRESS_VECT )
    nullify( S%PSTRAIN_VECT )
    nullify( S%ESTRESS )
    nullify( S%ESTRAIN )
    nullify( S%EMISES )
    nullify( S%EPLSTRAIN )
    nullify( S%EPSTRESS )
    nullify( S%EPSTRAIN )
    nullify( S%EPSTRESS_VECT )
    nullify( S%EPSTRAIN_VECT )
    nullify( S%TNSTRAIN )
    nullify( S%TESTRAIN )
    nullify( S%YIELD_RATIO )
    nullify( S%ENQM )
    nullify( S%REACTION )

    nullify( S%CONT_NFORCE )
    nullify( S%CONT_FRIC )
    nullify( S%CONT_RELVEL )
    nullify( S%CONT_STATE )
    nullify( S%CONT_SGRP_ID )
    nullify( S%CONT_AREA )
    nullify( S%CONT_NTRAC )
    nullify( S%CONT_FTRAC )
    nullify( S%EMBED_NFORCE )

    nullify( S%SOLID )
    nullify( S%SHELL )
    nullify( S%BEAM )

    nullify( S%is_rot )

    nullify( S%GL          )
    nullify( S%GL0         )
    nullify( S%EFORCE      )
    nullify( S%QFORCE      )
    nullify( S%QFORCE_bak  )
    nullify( S%DFORCE      )
    nullify( S%unode       )
    nullify( S%unode_bak   )
    nullify( S%dunode      )
    nullify( S%ddunode     )

    nullify( S%shell_node_mode )
    nullify( S%shell_rot_state )
    nullify( S%shell_ref_triad )
    nullify( S%shell_triad )
    nullify( S%shell_triad_bak )
    nullify( S%shell_dtriad )
    nullify( S%shell_drill )
    nullify( S%shell_drill_bak )
    nullify( S%shell_ddrill )
    nullify( S%temperature )
    nullify( S%temp_bak )
    nullify( S%last_temp )

    nullify( S%elements )
    nullify( S%materials )
    nullify( S%contacts )
    nullify( S%embeds )
    nullify( S%mpc_const )
    nullify( S%sections )

    nullify( S%unode_bkup )
    nullify( S%QFORCE_bkup )
    nullify( S%DFORCE_bkup )
    nullify( S%last_temp_bkup )
    nullify( S%shell_triad_bkup )
    nullify( S%shell_drill_bkup )
    nullify( S%elements_bkup )
    nullify( S%contacts_bkup )
    nullify( S%embeds_bkup )

  end subroutine fstr_nullify_fstr_solid

  subroutine fstr_nullify_fstr_heat( H )
    implicit none
    type( fstr_heat ) :: H

    nullify( H%STEP_DLTIME )
    nullify( H%STEP_EETIME )
    nullify( H%STEP_DELMIN )
    nullify( H%STEP_DELMAX )
    nullify( H%mat_name )
    nullify( H%RHOtab )
    nullify( H%CPtab )
    nullify( H%CONDtab )
    nullify( H%RHO )
    nullify( H%RHOtemp  )
    nullify( H%CP )
    nullify( H%CPtemp  )
    nullify( H%COND )
    nullify( H%CONDtemp  )
    nullify( H%RHOfuncA )
    nullify( H%RHOfuncB )
    nullify( H%CPfuncA  )
    nullify( H%CPfuncB )
    nullify( H%CONDfuncA  )
    nullify( H%CONDfuncB )
    nullify( H%AMPLtab )
    nullify( H%AMPL )
    nullify( H%AMPLtime  )
    nullify( H%AMPLfuncA )
    nullify( H%AMPLfuncB )
    nullify( H%TEMP0 )
    nullify( H%TEMPC )
    nullify( H%TEMP  )
    nullify( H%is_dummy_node )
    nullify( H%T_FIX_node )
    nullify( H%T_FIX_ampl )
    nullify( H%T_FIX_val )
    nullify( H%Q_NOD_node )
    nullify( H%Q_NOD_ampl )
    nullify( H%Q_NOD_val )
    nullify( H%Q_VOL_elem )
    nullify( H%Q_VOL_ampl )
    nullify( H%Q_VOL_val )
    nullify( H%Q_SUF_elem )
    nullify( H%Q_SUF_ampl )
    nullify( H%Q_SUF_surf )
    nullify( H%Q_SUF_val )
    nullify( H%R_SUF_elem )
    nullify( H%R_SUF_ampl )
    nullify( H%R_SUF_surf )
    nullify( H%R_SUF_val )
    nullify( H%H_SUF_elem )
    nullify( H%H_SUF_ampl )
    nullify( H%H_SUF_surf )
    nullify( H%H_SUF_val )
    nullify( H%weldline )
  end subroutine fstr_nullify_fstr_heat

  subroutine fstr_nullify_fstr_dynamic( DY )
    implicit none
    type( fstr_dynamic ) :: DY

    nullify( DY%DISP )
    nullify( DY%VEL  )
    nullify( DY%ACC  )
    nullify( DY%HHT_FORCE  )
    nullify( DY%VEC1 )
    nullify( DY%VEC2 )
    nullify( DY%VEC3 )
  end subroutine fstr_nullify_fstr_dynamic

  subroutine fstr_nullify_fstr_freqanalysis( f )
    implicit none
    type( fstr_freqanalysis ), intent(inout) :: f

    f%FLOAD_ngrp_tot = 0
    nullify( f%FLOAD_ngrp_GRPID )
    nullify( f%FLOAD_ngrp_ID )
    nullify( f%FLOAD_ngrp_TYPE )
    nullify( f%FLOAD_ngrp_DOF )
    nullify( f%FLOAD_ngrp_valre )
    nullify( f%FLOAD_ngrp_valim )
    !no acceleration input unless !FACCELERATION is given
    f%FACC_ngrp_tot = 0
    nullify( f%FACC_ngrp_ID )
    nullify( f%FACC_ngrp_type )
    nullify( f%FACC_ngrp_valre )
    nullify( f%FACC_ngrp_valim )
  end subroutine fstr_nullify_fstr_freqanalysis

  subroutine fstr_nullify_fstr_freqanalysis_data( f )
    implicit none
    type( fstr_freqanalysis_data ), intent(inout) :: f
    nullify( f%eigOmega )
    nullify( f%eigVector )
  end subroutine fstr_nullify_fstr_freqanalysis_data

  subroutine fstr_nullify_fstr_eigen( E )
    implicit none
    type( fstr_eigen ) :: E
    nullify( E%eigval )
    nullify( E%eigvec )
    nullify( E%resid )
    nullify( E%filter )
    nullify( E%mass )
    nullify( E%effmass )
    nullify( E%partfactor )
  end subroutine fstr_nullify_fstr_eigen

  subroutine fstr_nullify_fstr_couple( C )
    implicit none
    type( fstr_couple ) :: C

    nullify( C%coupled_node )
    nullify( C%trac )
    nullify( C%disp )
    nullify( C%velo )
    nullify( C%index )
  end subroutine fstr_nullify_fstr_couple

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
    hecMAT%Iarray(21)=  kNO    ! = iterlog
    hecMAT%Iarray(22)=  kNO    ! = timelog
    hecMAT%Iarray(31)=    0    ! = dumptype
    hecMAT%Iarray(32)=    0    ! = dumpexit
    hecMAT%Iarray(33)=    0    ! = usejad
    hecMAT%Iarray(34)=   10    ! = ncolor_in
    hecMAT%Iarray(13)=    0    ! = mpc_method
    hecMAT%Iarray(14)=    0    ! = estcond
    hecMAT%Iarray(16)=    0    ! = recompute_residual
    hecMAT%Iarray(35)=    3    ! = maxrecycle_precond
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
    hecMAT%Iarray(97) = kYES   ! flag_numfact
    hecMAT%Iarray(98) = kYES   ! flag_symbfact
    hecMAT%Iarray(99) = kYES   ! indirect method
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
      write(idbg,*) 'stop due to allocation error'
      call flush(idbg)
      call hecmw_abort( hecmw_comm_get_comm() )
    end if
    allocate (hecMAT%AU(nn*hecMAT%NPU)        ,stat=ierror )
    if( ierror /= 0 ) then
      write(*,*) "##ERROR : not enough memory"
      write(idbg,*) 'stop due to allocation error'
      call flush(idbg)
      call hecmw_abort( hecmw_comm_get_comm() )
    end if
    allocate (hecMAT%B(ndof*hecMAT%NP)          ,stat=ierror )
    if( ierror /= 0 ) then
      write(*,*) "##ERROR : not enough memory"
      write(idbg,*) 'stop due to allocation error'
      call flush(idbg)
      call hecmw_abort( hecmw_comm_get_comm() )
    end if
    hecMAT%B(:)=0.d0
    allocate (hecMAT%D(nn*hecMAT%NP)          ,stat=ierror )
    if( ierror /= 0 ) then
      write(*,*) "##ERROR : not enough memory"
      write(idbg,*) 'stop due to allocation error'
      call flush(idbg)
      call hecmw_abort( hecmw_comm_get_comm() )
    end if
    allocate (hecMAT%X(ndof*hecMAT%NP)          ,stat=ierror )
    if( ierror /= 0 ) then
      write(*,*) "##ERROR : not enough memory"
      write(idbg,*) 'stop due to allocation error'
      call flush(idbg)
      call hecmw_abort( hecmw_comm_get_comm() )
    end if
    hecMAT%D  = 0.0d0
    hecMAT%AL = 0.0d0
    hecMAT%AU = 0.0d0
    hecMAT%B  = 0.0d0
    hecMAT%X  = 0.0d0
  end subroutine hecMAT_init

  subroutine hecMAT_finalize( hecMAT )
    implicit none
    type( hecmwST_matrix ) :: hecMAT
    integer ::  ndof, nn, ierror
    ndof = hecMAT%NDOF
    nn = ndof*ndof
    if( associated(hecMAT%AL) ) then
      deallocate(hecMAT%AL                  ,stat=ierror)
      if( ierror /= 0 ) then
        write(idbg,*) 'stop due to deallocation error'
        call flush(idbg)
        call hecmw_abort( hecmw_comm_get_comm())
      end if
    endif
    if( associated(hecMAT%AU) ) then
      deallocate(hecMAT%AU                  ,stat=ierror)
      if( ierror /= 0 ) then
        write(idbg,*) 'stop due to deallocation error'
        call flush(idbg)
        call hecmw_abort( hecmw_comm_get_comm())
      end if
    endif
    if( associated(hecMAT%B) ) then
      deallocate(hecMAT%B                   ,stat=ierror)
      if( ierror /= 0 ) then
        write(idbg,*) 'stop due to deallocation error'
        call flush(idbg)
        call hecmw_abort( hecmw_comm_get_comm())
      end if
    endif
    if( associated(hecMAT%D) ) then
      deallocate(hecMAT%D                   ,stat=ierror)
      if( ierror /= 0 ) then
        write(idbg,*) 'stop due to deallocation error'
        call flush(idbg)
        call hecmw_abort( hecmw_comm_get_comm())
      end if
    endif
    if( associated(HECMAT%X) ) then
      deallocate(hecMAT%X                   ,stat=ierror)
      if( ierror /= 0 ) then
        write(idbg,*) 'stop due to deallocation error'
        call flush(idbg)
        call hecmw_abort( hecmw_comm_get_comm())
      end if
    endif
    if( associated(hecMAT%A) ) then
      deallocate(hecMAT%A                   ,stat=ierror)
      if( ierror /= 0 ) then
        write(idbg,*) 'stop due to deallocation error'
        call flush(idbg)
        call hecmw_abort( hecmw_comm_get_comm())
      end if
    endif
  end subroutine hecMAT_finalize

  !> Initializer of structure fstr_param
  subroutine fstr_param_init( fstrPARAM, hecMESH )
    implicit none
    type(fstr_param) :: fstrPARAM
    type(hecmwST_local_mesh) :: hecMESH
    integer(kind=kint) :: i
    external fstr_sort_index

    fstrPARAM%solution_type = kstSTATIC
    fstrPARAM%nlgeom        = .false.
    fstrPARAM%solver_method = ksmCG
    fstrPARAM%nlsolver_method = knsmNEWTON

    !!STATIC !HEAT
    fstrPARAM%analysis_n = 0
    fstrPARAM%ref_temp   = 0

    ! output control
    fstrPARAM%fg_echo       = kOFF
    fstrPARAM%fg_result     = kOFF
    fstrPARAM%fg_visual     = kOFF

    ! for heat ...
    fstrPARAM%fg_irres      = kNO
    fstrPARAM%fg_iwres      = kNO
    fstrPARAM%nrres         = 1
    fstrPARAM%nprint        = 1

    ! for couple
    fstrPARAM%fg_couple      = 0
    fstrPARAM%fg_couple_type = 0
    fstrPARAM%fg_couple_first= 0
    fstrPARAM%fg_couple_window= 0

    ! for restart control
    fstrPARAM%restart_version = 7

    ! for contact analysis
    fstrPARAM%contact_algo = kcaSLagrange  ! default: Standard Lagrange
    fstrPARAM%augiter = 2                  ! default augmentation iteration for ALagrange
    fstrPARAM%fric_cone_follow = .true.    ! default: cone radius follows the applied normal force
    fstrPARAM%eps_fric_band = 0.d0         ! default: no stick/slip hysteresis band

    ! index table for global node ID sorting

    fstrPARAM%n_node = hecMESH%n_node;
    fstrPARAM%nn_internal = hecMESH%nn_internal;
    allocate( fstrPARAM%global_local_ID(2,hecMESH%nn_internal))
    do i = 1, hecMESH%nn_internal
      fstrPARAM%global_local_ID(1,i) = hecMESH%global_node_ID(i)
      fstrPARAM%global_local_ID(2,i) = i
    end do
    call fstr_sort_index( fstrPARAM%global_local_ID, hecMESH%nn_internal )
  end subroutine fstr_param_init

  subroutine fstr_initial_condition_finalize( cond )
    implicit none
    type( tInitialCondition ) :: cond
    if(associated(cond%intval)) deallocate(cond%intval)
    if(associated(cond%realval)) deallocate(cond%realval)
  end subroutine fstr_initial_condition_finalize

  subroutine fstr_param_finalize( fstrPARAM )
    implicit none
    type(fstr_param) :: fstrPARAM
    integer :: i
    if(associated(fstrPARAM%dtime)) deallocate(fstrPARAM%dtime)
    if(associated(fstrPARAM%etime)) deallocate(fstrPARAM%etime)
    if(associated(fstrPARAM%dtmin)) deallocate(fstrPARAM%dtmin)
    if(associated(fstrPARAM%delmax)) deallocate(fstrPARAM%delmax)
    if(associated(fstrPARAM%itmax)) deallocate(fstrPARAM%itmax)
    if(associated(fstrPARAM%eps)) deallocate(fstrPARAM%eps)
    if(associated(fstrPARAM%global_local_ID)) deallocate(fstrPARAM%global_local_ID)

    if(associated(fstrPARAM%contactparam)) deallocate(fstrPARAM%contactparam)
    if(associated(fstrPARAM%contact_if)) deallocate(fstrPARAM%contact_if)
    if(associated(fstrPARAM%intprop)) deallocate(fstrPARAM%intprop)

    if(associated(fstrPARAM%ainc)) deallocate(fstrPARAM%ainc)
    if(associated(fstrPARAM%timepoints)) then
      do i=1, size(fstrPARAM%timepoints)
        if(associated(fstrPARAM%timepoints(i)%points)) &
          deallocate(fstrPARAM%timepoints(i)%points)
      end do
      deallocate(fstrPARAM%timepoints)
    end if

    if(associated(fstrPARAM%cnvparam)) deallocate(fstrPARAM%cnvparam)
  end subroutine fstr_param_finalize

  logical function fstr_isBoundaryActive( fstrSOLID, nbc, cstep )
    type(fstr_solid)    :: fstrSOLID
    integer, intent(in) :: nbc    !< group id of boundary condition
    integer, intent(in) :: cstep  !< current step number
    fstr_isBoundaryActive = .true.
    if( .not. associated(fstrSOLID%step_ctrl) ) return
    if( cstep>fstrSOLID%nstep_tot ) return
    fstr_isBoundaryActive = isBoundaryActive( nbc, fstrSOLID%step_ctrl(cstep) )
  end function

  logical function fstr_isLoadActive( fstrSOLID, nbc, cstep )
    type(fstr_solid)    :: fstrSOLID
    integer, intent(in) :: nbc    !< group id of boundary condition
    integer, intent(in) :: cstep  !< current step number
    fstr_isLoadActive = .true.
    if( cstep > 0 ) then
      if( .not. associated(fstrSOLID%step_ctrl) ) return
      if( cstep>fstrSOLID%nstep_tot ) return
      fstr_isLoadActive = isLoadActive( nbc, fstrSOLID%step_ctrl(cstep) )
    else
      fstr_isLoadActive = isLoadActive( nbc, fstrSOLID%step_ctrl_restart )
    endif
  end function

  logical function fstr_isContactActive( fstrSOLID, nbc, cstep )
    type(fstr_solid)     :: fstrSOLID !< type fstr_solid
    integer, intent(in) :: nbc       !< group id of boundary condition
    integer, intent(in) :: cstep     !< current step number
    fstr_isContactActive = .true.
    if( .not. associated(fstrSOLID%step_ctrl) ) return
    if( cstep>fstrSOLID%nstep_tot ) return
    fstr_isContactActive = isContactActive( nbc, fstrSOLID%step_ctrl(cstep) )
  end function

  logical function fstr_isEmbedActive( fstrSOLID, nbc, cstep )
    type(fstr_solid)     :: fstrSOLID !< type fstr_solid
    integer, intent(in) :: nbc       !< group id of boundary condition
    integer, intent(in) :: cstep     !< current step number
    fstr_isEmbedActive = .true.
    if( .not. associated(fstrSOLID%step_ctrl) ) return
    if( cstep>fstrSOLID%nstep_tot ) return
    fstr_isEmbedActive = isContactActive( nbc, fstrSOLID%step_ctrl(cstep) )
  end function

  logical function fstr_isElemActivationActive( fstrSOLID, nbc, cstep )
    type(fstr_solid)    :: fstrSOLID
    integer, intent(in) :: nbc    !< group id of elemact condition
    integer, intent(in) :: cstep  !< current step number
    fstr_isElemActivationActive = .true.
    if( .not. associated(fstrSOLID%step_ctrl) ) return
    if( cstep>fstrSOLID%nstep_tot ) return
    fstr_isElemActivationActive = isElemActivationActive( nbc, fstrSOLID%step_ctrl(cstep) )
  end function

  !> This subroutine fetch coords defined by local coordinate system
  subroutine get_coordsys( cdsys_ID, hecMESH, fstrSOLID, coords, icel )
    integer, intent(in)             :: cdsys_ID      !< id of local coordinate
    integer, intent(in)             :: icel      !< id of element
    type(hecmwST_local_mesh)       :: hecMESH       !< mesh information
    type(fstr_solid), intent(inout) :: fstrSOLID     !< fstr_solid
    real(kind=kreal), intent(out)   :: coords(3,3)
    integer :: ik, local_nid, iSS

    coords = 0.d0
    if( cdsys_ID>0 ) then
      if( isCoordNeeds(g_LocalCoordSys(cdsys_ID)) ) then
        coords=g_LocalCoordSys(cdsys_ID)%CoordSys
      elseif( g_LocalCoordSys(cdsys_ID)%sys_type == 12 ) then
        iSS = hecMESH%elem_node_index(icel-1)
        !
        local_nid=g_LocalCoordSys(cdsys_ID)%node_ID(1)
        ik = hecMESH%elem_node_item(iSS+local_nid)
        coords(1,:)= hecMESH%node(3*ik-2:3*ik)+fstrSOLID%unode(3*ik-2:3*ik)  &
          + fstrSOLID%dunode(3*ik-2:3*ik)
        local_nid=g_LocalCoordSys(cdsys_ID)%node_ID(2)
        ik = hecMESH%elem_node_item(iSS+local_nid)
        coords(2,:)= hecMESH%node(3*ik-2:3*ik)+fstrSOLID%unode(3*ik-2:3*ik)  &
          + fstrSOLID%dunode(3*ik-2:3*ik)
        local_nid=g_LocalCoordSys(cdsys_ID)%node_ID(3)
        ik = hecMESH%elem_node_item(iSS+local_nid)
        coords(3,:)= hecMESH%node(3*ik-2:3*ik)+fstrSOLID%unode(3*ik-2:3*ik)  &
          + fstrSOLID%dunode(3*ik-2:3*ik)
      else
        ik=g_LocalCoordSys(cdsys_ID)%node_ID(1)
        coords(1,:)= hecMESH%node(3*ik-2:3*ik)+fstrSOLID%unode(3*ik-2:3*ik)  &
          + fstrSOLID%dunode(3*ik-2:3*ik)
        ik=g_LocalCoordSys(cdsys_ID)%node_ID(2)
        coords(2,:)= hecMESH%node(3*ik-2:3*ik)+fstrSOLID%unode(3*ik-2:3*ik)  &
          + fstrSOLID%dunode(3*ik-2:3*ik)
        ik=g_LocalCoordSys(cdsys_ID)%node_ID(3)
        if(ik>0) coords(3,:)= hecMESH%node(3*ik-2:3*ik)+fstrSOLID%unode(3*ik-2:3*ik)  &
          + fstrSOLID%dunode(3*ik-2:3*ik)
      endif
    endif
  end subroutine get_coordsys

  subroutine fstr_set_current_config_to_mesh(hecMESH,fstrSOLID,coord)
    implicit none
    type(hecmwST_local_mesh), intent(inout) :: hecMESH
    type (fstr_solid), intent(in) :: fstrSOLID
    real(kind=kreal), intent(out) :: coord(:)
    integer(kind=kint) :: i, j, ndof
    if(hecMESH%n_dof == 4) return
    ndof = hecMESH%n_dof
    do i = 1, hecMESH%nn_internal
      do j = 1, min(ndof,3)
        coord(ndof*(i-1)+j) = hecMESH%node(3*(i-1)+j)
        hecMESH%node(3*(i-1)+j) = coord(ndof*(i-1)+j)+fstrSOLID%unode(ndof*(i-1)+j)+fstrSOLID%dunode(ndof*(i-1)+j)
      enddo
    enddo
  end subroutine fstr_set_current_config_to_mesh

  subroutine fstr_recover_initial_config_to_mesh(hecMESH,coord)
    implicit none
    type(hecmwST_local_mesh), intent(inout) :: hecMESH
    real(kind=kreal), intent(in) :: coord(:)
    integer(kind=kint) :: i, j, ndof
    if(hecMESH%n_dof == 4) return
    ndof = hecMESH%n_dof
    do i = 1, hecMESH%nn_internal
      do j = 1, min(ndof,3)
        hecMESH%node(3*(i-1)+j) = coord(ndof*(i-1)+j)
      enddo
    enddo
  end subroutine fstr_recover_initial_config_to_mesh

  subroutine fstr_solid_phys_zero(phys)
    implicit none
    type(fstr_solid_physic_val), pointer :: phys
    phys%STRAIN  = 0.0d0
    phys%STRESS  = 0.0d0
    phys%MISES   = 0.0d0
    phys%ESTRAIN = 0.0d0
    phys%ESTRESS = 0.0d0
    phys%EMISES  = 0.0d0
    phys%EPLSTRAIN  = 0.0d0
    phys%ENQM    = 0.0d0
  end subroutine fstr_solid_phys_zero

  subroutine fstr_solid_phys_clear(fstrSOLID)
    implicit none
    type (fstr_solid)         :: fstrSOLID
    integer(kind=kint) :: i

    if (associated(fstrSOLID%SOLID)) then
      call fstr_solid_phys_zero(fstrSOLID%SOLID)
    end if
    if (associated(fstrSOLID%SHELL)) then
      call fstr_solid_phys_zero(fstrSOLID%SHELL)
      do i=1,fstrSOLID%max_lyr
        call fstr_solid_phys_zero(fstrSOLID%SHELL%LAYER(i)%PLUS)
        call fstr_solid_phys_zero(fstrSOLID%SHELL%LAYER(i)%MINUS)
      end do
    end if
    if (associated(fstrSOLID%BEAM)) then
      call fstr_solid_phys_zero(fstrSOLID%BEAM)
    end if
  end subroutine fstr_solid_phys_clear

  !> \brief Evaluate the amplitude-scaled target value a(t) for static analysis.
  !!
  !! On entry `value` holds the nominal card value; on exit it holds the full
  !! target value a(t). The card time is resolved as STEP time by default
  !! (TIME=TOTAL keeps the total time); the actual interpolation, end-point
  !! clamping and RELATIVE/ABSOLUTE handling are delegated to the canonical
  !! evaluator hecmw_get_amplitude_value so that static and dynamic analyses
  !! share a single amplitude evaluator.
  subroutine fstr_get_amplitude(hecMESH, fstrSOLID, cstep, jj_n_amp, time, value)
    type ( hecmwST_local_mesh ), intent(in) :: hecMESH    !< hecmw mesh
    type ( fstr_solid         ), intent(in) :: fstrSOLID  !< fstr_solid
    integer(kind=kint), intent(in)          :: cstep      !< curr loading step
    integer(kind=kint), intent(in)          :: jj_n_amp   !< amplitude id (>0)
    real(kind=kreal), intent(in)            :: time       !< loading time(total time)
    real(kind=kreal), intent(inout)         :: value      !< in:nominal value, out:a(t)

    real(kind=kreal) :: t_eval

    if( jj_n_amp <= 0 ) then  ! Amplitude not defined
      if(myrank == 0) then
        write(imsg,*) 'internal error: amplitude table not defined'
      endif
      call hecmw_abort( hecmw_comm_get_comm() )
    endif

    if( hecMESH%amp%amp_type_time(jj_n_amp) == HECMW_AMP_TYPETIME_TOTAL ) then
      t_eval = time
    else
      t_eval = time - fstrSOLID%step_ctrl(cstep)%starttime
    endif

    call hecmw_get_amplitude_value(hecMESH%amp, jj_n_amp, t_eval, value)

  end subroutine fstr_get_amplitude

end module m_fstr
