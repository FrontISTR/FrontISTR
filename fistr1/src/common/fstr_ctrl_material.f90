!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> \brief  This module manages read in of various material properties
module fstr_ctrl_material
  use hecmw
  use mMaterial
  use m_table
  use fstr_ctrl_util_f
  implicit none

  private :: read_user_matl
  private :: write_store_error

contains


  !----------------------------------------------------------------------
  !> Read in !MATERIAL
  integer function fstr_ctrl_get_MATERIAL( ctrl, matname )
    integer(kind=kint), intent(in) :: ctrl
    character(len=*), intent(out) :: matname

    matname=""
    fstr_ctrl_get_MATERIAL = fstr_ctrl_get_param_ex( ctrl, 'NAME ',  '# ',  0, 'S', matname )
  end function fstr_ctrl_get_MATERIAL

  !----------------------------------------------------------------------
  !> Read in !USER_MATERIAL
  integer function fstr_ctrl_get_USERMATERIAL( ctrl, mattype, nlgeom, nstatus, matval )
    integer(kind=kint), intent(in)    :: ctrl
    integer(kind=kint), intent(inout) :: mattype
    integer(kind=kint), intent(out)   :: nlgeom
    integer(kind=kint), intent(out)   :: nstatus
    real(kind=kreal),intent(inout)    :: matval(:)

    integer(kind=kint) :: ipt

    fstr_ctrl_get_USERMATERIAL = -1
    mattype = USERMATERIAL
    nlgeom = UPDATELAG   !default value
    nstatus = 1
    if( fstr_ctrl_get_param_ex( ctrl, 'NSTATUS ',  '# ',    0,   'I',   nstatus )/= 0) return
    if( fstr_ctrl_get_param_ex( ctrl, 'KIRCHHOFF ',  '# ',    0,   'E',   ipt )/= 0) return
    if( ipt/=0 ) nlgeom = TOTALLAG

    fstr_ctrl_get_USERMATERIAL = read_user_matl( ctrl, matval )
  end function fstr_ctrl_get_USERMATERIAL

  !----------------------------------------------------------------------
  !> Read in !ELASTIC
  integer function fstr_ctrl_get_ELASTICITY( ctrl, mattype, nlgeom, matval, dict )
    integer(kind=kint), intent(in)    :: ctrl
    integer(kind=kint), intent(inout) :: mattype
    integer(kind=kint), intent(out)   :: nlgeom
    real(kind=kreal),intent(inout)    :: matval(:)
    type(DICT_STRUCT), pointer        :: dict

    integer(kind=kint) :: rcode, depends, ipt, n
    real(kind=kreal), allocatable :: fval(:,:)
    character(len=HECMW_NAME_LEN) :: data_fmt
    character(len=256) :: s

    fstr_ctrl_get_ELASTICITY = -1
    depends = 0
    rcode = fstr_ctrl_get_param_ex( ctrl, 'DEPENDENCIES ', '# ',           0,   'I',   depends )
    if( rcode /= 0 ) return
    if( depends>2 ) depends=2   ! temperature, and the degree of cure of isotropic curing materials
    if( depends > 3 ) stop "We cannot read dependencies>3 right now"
    nlgeom = TOTALLAG   !default value

    if( fstr_ctrl_get_param_ex( ctrl, 'CAUCHY ',  '# ',    0,   'E',   ipt )/= 0) return
    if( ipt/=0 ) nlgeom = UPDATELAG
    if( fstr_ctrl_get_param_ex( ctrl, 'INFINITESIMAL ',  '# ',    0,   'E',   ipt )/= 0) return
    if( ipt/=0 ) nlgeom = INFINITESIMAL

    ! for backward compatibility
    if( fstr_ctrl_get_param_ex( ctrl, 'INFINITE ',  '# ',    0,   'E',   ipt )/= 0) return
    if( ipt/=0 ) then
      write(*,*) "Warning : !ELASTIC : parameter 'INFINITE' is deprecated." &
           & //  " Please use the replacement parameter 'INFINITESIMAL'"
      nlgeom = INFINITESIMAL
    endif

    ipt=1
    s = 'ISOTROPIC,ORTHOTROPIC,USER '
    if( fstr_ctrl_get_param_ex( ctrl, 'TYPE ',  s, 0, 'P',   ipt    ) /= 0 ) return
    if( ipt/=1 .and. depends>1 ) depends=1   ! temperature depends only currently

    n = fstr_ctrl_get_data_line_n( ctrl )
    ! ISOTROPIC
    if( ipt==1 ) then
      allocate( fval(2+depends,n) )
      fval =0.0d0
      if( depends==0 ) then
        data_fmt = "RR "
        block
          real(kind=kreal) :: fval1(n), fval2(n)
          fval1 = fval(1,:)
          fval2 = fval(2,:)
          fstr_ctrl_get_ELASTICITY = &
            fstr_ctrl_get_data_array_ex( ctrl, data_fmt, fval1, fval2 )
          fval(1,:) = fval1
          fval(2,:) = fval2
        end block
      endif
      if( depends==1 ) then
        data_fmt = "RRR "
        block
          real(kind=kreal) :: fval1(n), fval2(n), fval3(n)
          fval1 = fval(1,:)
          fval2 = fval(2,:)
          fval3 = fval(3,:)
          fstr_ctrl_get_ELASTICITY = &
            fstr_ctrl_get_data_array_ex( ctrl, data_fmt, fval1, fval2, fval3 )
          fval(1,:) = fval1
          fval(2,:) = fval2
          fval(3,:) = fval3
        end block
      endif
      if( depends==2 ) then
        data_fmt = "RRRR "
        block
          real(kind=kreal) :: fval1(n), fval2(n), fval3(n), fval4(n)
          fval1 = fval(1,:)
          fval2 = fval(2,:)
          fval3 = fval(3,:)
          fval4 = fval(4,:)
          fstr_ctrl_get_ELASTICITY = &
            fstr_ctrl_get_data_array_ex( ctrl, data_fmt, fval1, fval2, fval3, fval4 )
          fval(1,:) = fval1
          fval(2,:) = fval2
          fval(3,:) = fval3
          fval(4,:) = fval4
        end block
      endif

      ! ORTHOTROPIC
    else if( ipt==2 ) then
      allocate( fval(9+depends,n) )
      fval =0.0d0
      if( depends==0 ) then
        data_fmt = "RRRRRRRRR "
        block
          real(kind=kreal) :: fval1(n), fval2(n), fval3(n), fval4(n), fval5(n), &
            fval6(n), fval7(n), fval8(n), fval9(n)
          fval1 = fval(1,:)
          fval2 = fval(2,:)
          fval3 = fval(3,:)
          fval4 = fval(4,:)
          fval5 = fval(5,:)
          fval6 = fval(6,:)
          fval7 = fval(7,:)
          fval8 = fval(8,:)
          fval9 = fval(9,:)
          fstr_ctrl_get_ELASTICITY = &
            fstr_ctrl_get_data_array_ex( ctrl, data_fmt,    &
            fval1, fval2, fval3, fval4, fval5, fval6, fval7, fval8, fval9 )
          fval(1,:) = fval1
          fval(2,:) = fval2
          fval(3,:) = fval3
          fval(4,:) = fval4
          fval(5,:) = fval5
          fval(6,:) = fval6
          fval(7,:) = fval7
          fval(8,:) = fval8
          fval(9,:) = fval9
        end block
      else if( depends==1 ) then
        data_fmt = "RRRRRRRRRR "
        block
          real(kind=kreal) :: fval1(n), fval2(n), fval3(n), fval4(n), fval5(n), &
            fval6(n), fval7(n), fval8(n), fval9(n), fval10(n)
          fval1 = fval(1,:)
          fval2 = fval(2,:)
          fval3 = fval(3,:)
          fval4 = fval(4,:)
          fval5 = fval(5,:)
          fval6 = fval(6,:)
          fval7 = fval(7,:)
          fval8 = fval(8,:)
          fval9 = fval(9,:)
          fval10 = fval(10,:)
          fstr_ctrl_get_ELASTICITY = &
            fstr_ctrl_get_data_array_ex( ctrl, data_fmt,    &
            fval1, fval2, fval3, fval4, fval5, fval6, fval7, fval8, fval9, fval10 )
          fval(1,:) = fval1
          fval(2,:) = fval2
          fval(3,:) = fval3
          fval(4,:) = fval4
          fval(5,:) = fval5
          fval(6,:) = fval6
          fval(7,:) = fval7
          fval(8,:) = fval8
          fval(9,:) = fval9
          fval(10,:) = fval10
        end block
      endif

    else if( ipt==3 ) then
      fstr_ctrl_get_ELASTICITY = read_user_matl( ctrl, matval(101:200))
      mattype = USERELASTIC
      nlgeom = INFINITESIMAL

    else
      stop "ERROR: Material type not supported"

    endif

    if( ipt/=3 .and. fstr_ctrl_get_ELASTICITY==0 ) &
      fstr_ctrl_get_ELASTICITY = fstr_ctrl_set_ELASTICITY( mattype, matval, dict, ipt, depends, fval )
    if( allocated(fval) ) deallocate(fval)
  end function fstr_ctrl_get_ELASTICITY

  !----------------------------------------------------------------------
  !> Store !ELASTIC of TYPE=ISOTROPIC (ipt=1) or ORTHOTROPIC (ipt=2) in the material, or an orthotropic material
  !> given by its stiffness (ipt=4), which a cnt file does not give: D1111, D1122, D2222, D1133, D2233, D3333,
  !> D1212, D1313 and D2323 of the material axes, the last three for the engineering shear strains.
  !> An orthotropic material holds one of the two forms, that of the last one stored.
  !> fval(:,i) holds the i-th data line, ending with the temperature if depends=1,
  !> or with the temperature and the degree of cure if depends=2 (ISOTROPIC only).
  !> Returns 1 if ipt, depends or the shape of fval is out of these. Writes the reason and returns 1
  !> if fval has no line, if E1, E2, E3, G12, G13 or G23 of ORTHOTROPIC is not positive, or if the stiffness of an
  !> orthotropic material is not positive definite.
  integer function fstr_ctrl_set_ELASTICITY( mattype, matval, dict, ipt, depends, fval )
    use m_ElasticLinear, only: isPositiveDefinite_orthoElastic, isPositiveDefinite_orthoStiffness
    integer(kind=kint), intent(inout) :: mattype
    real(kind=kreal),intent(inout)    :: matval(:)
    type(DICT_STRUCT), pointer        :: dict
    integer(kind=kint), intent(in)    :: ipt
    integer(kind=kint), intent(in)    :: depends
    real(kind=kreal), intent(in)      :: fval(:,:)

    integer(kind=kint) :: i, n
    type( tTable )        :: mattable

    fstr_ctrl_set_ELASTICITY = 1
    n = size(fval,2)
    if( depends<0 ) return
    if( ipt==1 ) then
      if( depends>2 .or. size(fval,1)/=2+depends ) return
    else if( ipt==2 .or. ipt==4 ) then
      if( depends>1 .or. size(fval,1)/=9+depends ) return
    else
      return
    endif
    if( n<1 ) then
      call write_store_error( 'ELASTIC : data lines are required.' )
      return
    endif
    fstr_ctrl_set_ELASTICITY = 0

    ! ISOTROPIC
    if( ipt==1 ) then
      matval(M_YOUNGS) = fval(1,1)
      matval(M_POISSON) = fval(2,1)
      call init_table( mattable, depends, 2+depends,n, fval )
      call dict_add_key( dict, MC_ISOELASTIC, mattable )
      !         call print_table( mattable, 6 ); pause
      mattype = ELASTIC

      ! ORTHOTROPIC
    else if( ipt==2 ) then
      do i=1,n
        if( fval(1,i)<=0.d0 .or. fval(2,i)<=0.d0 .or. fval(3,i)<=0.d0  .or.  &
            fval(7,i)<=0.d0 .or. fval(8,i)<=0.d0 .or. fval(9,i)<=0.d0 ) then
          call write_store_error( 'ELASTIC : E1, E2, E3, G12, G13 and G23 of ORTHOTROPIC must be positive.' )
          fstr_ctrl_set_ELASTICITY = 1
          return
        endif
        if( .not. isPositiveDefinite_orthoElastic( fval(1:9,i) ) ) then
          call write_store_error( &
            'ELASTIC : nu12, nu13 and nu23 must give a positive definite orthotropic stiffness.' )
          fstr_ctrl_set_ELASTICITY = 1
          return
        endif
      enddo
      call init_table( mattable, depends, 9+depends,n, fval )
      call dict_add_key( dict, MC_ORTHOELASTIC, mattable )
      call dict_delete_key( dict, MC_ORTHOSTIFFNESS )
      mattype = MN_ORTHOELASTIC

      ! orthotropic stiffness
    else
      do i=1,n
        if( .not. isPositiveDefinite_orthoStiffness( fval(1:9,i) ) ) then
          call write_store_error( 'ELASTIC : the orthotropic stiffness must be positive definite.' )
          fstr_ctrl_set_ELASTICITY = 1
          return
        endif
      enddo
      call init_table( mattable, depends, 9+depends,n, fval )
      call dict_add_key( dict, MC_ORTHOSTIFFNESS, mattable )
      call dict_delete_key( dict, MC_ORTHOELASTIC )
      mattype = MN_ORTHOELASTIC
    endif

    call finalize_table( mattable )
  end function fstr_ctrl_set_ELASTICITY


  !----------------------------------------------------------------------
  !> Read in !HYPERELASTIC
  integer function fstr_ctrl_get_HYPERELASTIC( ctrl, mattype, nlgeom, matval, dict )
    use fstr_setup_util, only: fstr_setup_util_err_stop
    integer(kind=kint), intent(in)    :: ctrl
    integer(kind=kint), intent(inout) :: mattype
    integer(kind=kint), intent(out)   :: nlgeom
    real(kind=kreal),intent(inout)    :: matval(:)
    type(DICT_STRUCT), pointer        :: dict

    integer(kind=kint) :: rcode, depends, ipt
    real(kind=kreal), allocatable :: fval(:,:)
    character(len=HECMW_NAME_LEN) :: data_fmt
    character(len=256) :: s

    fstr_ctrl_get_HYPERELASTIC = -1
    depends = 0
    rcode = fstr_ctrl_get_param_ex( ctrl, 'DEPENDENCIES ', '# ',           0,   'I',   depends )
    if( rcode /= 0 ) return
    if( depends > 3 ) stop "We cannot read dependencies>3 right now"
    nlgeom = TOTALLAG   !default value
    ! the updated Lagrangian formulation has no stress update of hyperelastic materials
    if( fstr_ctrl_get_param_ex( ctrl, 'CAUCHY ',  '# ',    0,   'E',   ipt )/= 0) return
    if( ipt/=0 ) call fstr_setup_util_err_stop( 'fstr control file error : !HYPERELASTIC : CAUCHY is not supported' )

    ipt=1
    s = 'NEOHOOKE,MOONEY-RIVLIN,ARRUDA-BOYCE,USER,MOONEY-RIVLIN-ANISO '
    if( fstr_ctrl_get_param_ex( ctrl, 'TYPE ',  s, 0, 'P',   ipt    ) /= 0 ) return

    ! NEOHOOKE
    if( ipt==1 ) then
      allocate( fval(2,depends+1) )
      fval =0.0d0
      if( depends==0 ) then
        data_fmt = "RR "
        block
          real(kind=kreal) :: fval1(depends+1), fval2(depends+1)
          fval1 = fval(1,:)
          fval2 = fval(2,:)
          fstr_ctrl_get_HYPERELASTIC = &
            fstr_ctrl_get_data_array_ex( ctrl, data_fmt, fval1, fval2 )
          fval(1,:) = fval1
          fval(2,:) = fval2
        end block
      endif

      ! MOONEY
    else if( ipt==2 ) then
      allocate( fval(3,depends+1) )
      fval =0.0d0
      if( depends==0 ) then
        data_fmt = "RRR "
        block
          real(kind=kreal) :: fval1(depends+1), fval2(depends+1), fval3(depends+1)
          fval1 = fval(1,:)
          fval2 = fval(2,:)
          fval3 = fval(3,:)
          fstr_ctrl_get_HYPERELASTIC = &
            fstr_ctrl_get_data_array_ex( ctrl, data_fmt, fval1, fval2, fval3 )
          fval(1,:) = fval1
          fval(2,:) = fval2
          fval(3,:) = fval3
        end block
      endif

      ! ARRUDA
    else if( ipt==3 ) then
      allocate( fval(3,depends+1) )
      fval =0.0d0
      if( depends==0 ) then
        data_fmt = "RRR "
        block
          real(kind=kreal) :: fval1(depends+1), fval2(depends+1), fval3(depends+1)
          fval1 = fval(1,:)
          fval2 = fval(2,:)
          fval3 = fval(3,:)
          fstr_ctrl_get_HYPERELASTIC = &
            fstr_ctrl_get_data_array_ex( ctrl, data_fmt, fval1, fval2, fval3 )
          fval(1,:) = fval1
          fval(2,:) = fval2
          fval(3,:) = fval3
        end block
      endif

    else if( ipt==4 ) then    !User
      fstr_ctrl_get_HYPERELASTIC = read_user_matl( ctrl, matval(101:200))
      mattype = USERHYPERELASTIC

      ! MOONEY-ORTHO
    else if( ipt==5 ) then
      allocate( fval(10,depends+1) )
      fval =0.0d0
      if( depends==0 ) then
        data_fmt = "RRRRRrrrrr "
        block
          real(kind=kreal) :: fval1(depends+1), fval2(depends+1), fval3(depends+1), fval4(depends+1), fval5(depends+1), &
            fval6(depends+1), fval7(depends+1), fval8(depends+1), fval9(depends+1), fval10(depends+1)
          fval1 = fval(1,:)
          fval2 = fval(2,:)
          fval3 = fval(3,:)
          fval4 = fval(4,:)
          fval5 = fval(5,:)
          fval6 = fval(6,:)
          fval7 = fval(7,:)
          fval8 = fval(8,:)
          fval9 = fval(9,:)
          fval10 = fval(10,:)
          fstr_ctrl_get_HYPERELASTIC = &
            fstr_ctrl_get_data_array_ex( ctrl, data_fmt, &
            fval1, fval2, fval3, fval4, fval5, fval6, fval7, fval8, fval9, fval10 )
          fval(1,:) = fval1
          fval(2,:) = fval2
          fval(3,:) = fval3
          fval(4,:) = fval4
          fval(5,:) = fval5
          fval(6,:) = fval6
          fval(7,:) = fval7
          fval(8,:) = fval8
          fval(9,:) = fval9
          fval(10,:) = fval10
        end block
      endif

    endif

    if( ipt/=4 .and. fstr_ctrl_get_HYPERELASTIC==0 ) &
      fstr_ctrl_get_HYPERELASTIC = fstr_ctrl_set_HYPERELASTIC( mattype, dict, ipt, fval )
    if( allocated(fval) ) deallocate(fval)
  end function fstr_ctrl_get_HYPERELASTIC

  !----------------------------------------------------------------------
  !> Store !HYPERELASTIC of TYPE=NEOHOOKE (ipt=1), MOONEY-RIVLIN (ipt=2), ARRUDA-BOYCE (ipt=3)
  !> or MOONEY-RIVLIN-ANISO (ipt=5) in the material. fval(:,1) holds the constants of the data line.
  !> Returns 1 if ipt is out of these, or if fval is not the one line of the constants of ipt.
  !> Writes the reason and returns 1 if D of NEOHOOKE is zero.
  integer function fstr_ctrl_set_HYPERELASTIC( mattype, dict, ipt, fval )
    integer(kind=kint), intent(inout) :: mattype
    type(DICT_STRUCT), pointer        :: dict
    integer(kind=kint), intent(in)    :: ipt
    real(kind=kreal), intent(in)      :: fval(:,:)

    integer(kind=kint) :: ncol
    type( tTable )        :: mattable

    fstr_ctrl_set_HYPERELASTIC = 1
    select case (ipt)
      case (1)
        ncol = 2
      case (2, 3)
        ncol = 3
      case (5)
        ncol = 10
      case default
        return
    end select
    if( size(fval,1)/=ncol .or. size(fval,2)/=1 ) return
    if( ipt==1 .and. fval(2,1)==0.d0 ) then
      call write_store_error( 'HYPERELASTIC : We cannot deal with incompressible material currently' )
      return
    endif
    fstr_ctrl_set_HYPERELASTIC = 0

    ! NEOHOOKE
    if( ipt==1 ) then
      call init_table( mattable, 0, 2, 1, fval )
      call dict_add_key( dict, MC_HYPERELASTIC, mattable )
      mattype = NEOHOOKE

      ! MOONEY
    else if( ipt==2 ) then
      call init_table( mattable, 0, 3, 1, fval )
      call dict_add_key( dict, MC_HYPERELASTIC, mattable )
      mattype = MOONEYRIVLIN

      ! ARRUDA
    else if( ipt==3 ) then
      call init_table( mattable, 0, 3, 1, fval )
      call dict_add_key( dict, MC_HYPERELASTIC, mattable )
      mattype = ARRUDABOYCE

      ! MOONEY-ORTHO
    else if( ipt==5 ) then
      call init_table( mattable, 0, 10, 1, fval )
      call dict_add_key( dict, MC_HYPERELASTIC, mattable )
      mattype = MOONEYRIVLIN_ANISO

    endif

    call finalize_table( mattable )
  end function fstr_ctrl_set_HYPERELASTIC


  !----------------------------------------------------------------------
  !> Read in !VISCOELASTIC
  integer function fstr_ctrl_get_VISCOELASTICITY( ctrl, mattype, nlgeom, dict )
    integer(kind=kint), intent(in)    :: ctrl
    integer(kind=kint), intent(inout) :: mattype
    integer(kind=kint), intent(out)   :: nlgeom
    type(DICT_STRUCT), pointer        :: dict

    integer(kind=kint) :: rcode, depends, ipt, n
    real(kind=kreal), allocatable :: fval(:,:)
    character(len=HECMW_NAME_LEN) :: data_fmt
    character(len=256) :: s

    fstr_ctrl_get_VISCOELASTICITY = -1
    depends = 0
    rcode = fstr_ctrl_get_param_ex( ctrl, 'DEPENDENCIES ', '# ',           0,   'I',   depends )
    if( rcode /= 0 ) return
    if( depends>1 ) depends=1   ! temperature depends only currently
    !depends = 0
    nlgeom = TOTALLAG   !default value
    if( fstr_ctrl_get_param_ex( ctrl, 'INFINITESIMAL ',  '# ',    0,   'E',   ipt )/= 0) return
    if( ipt/=0 ) nlgeom = INFINITESIMAL

    ! for backward compatibility
    if( fstr_ctrl_get_param_ex( ctrl, 'INFINITE ',  '# ',    0,   'E',   ipt )/= 0) return
    if( ipt/=0 ) then
      write(*,*) "Warning : !VISCOELASTIC : parameter 'INFINITE' is deprecated." &
           & //  " Please use the replacement parameter 'INFINITESIMAL'"
      nlgeom = INFINITESIMAL
    endif

    ipt=1
    s = 'ISOTROPIC,USER '
    if( fstr_ctrl_get_param_ex( ctrl, 'TYPE ',  s, 0, 'P',   ipt    ) /= 0 ) return

    ! ISOTROPIC
    if( ipt==1 ) then
      n = fstr_ctrl_get_data_line_n( ctrl )
      allocate( fval(2+depends,n) )
      fval =0.0d0
      if( depends==0 ) then
        data_fmt = "RR "
        block
          real(kind=kreal) :: fval1(n), fval2(n)
          fval1 = fval(1,:)
          fval2 = fval(2,:)
          fstr_ctrl_get_VISCOELASTICITY = &
            fstr_ctrl_get_data_array_ex( ctrl, data_fmt, fval1, fval2 )
          fval(1,:) = fval1
          fval(2,:) = fval2
        end block
        if( fval(2,1)==0.d0 ) stop "Error in defining viscoelasticity: Relaxation time cannot be zero!"
      endif
      if( depends==1 ) then
        data_fmt = "RRR "
        block
          real(kind=kreal) :: fval1(n), fval2(n), fval3(n)
          fval1 = fval(1,:)
          fval2 = fval(2,:)
          fval3 = fval(3,:)
          fstr_ctrl_get_VISCOELASTICITY = &
            fstr_ctrl_get_data_array_ex( ctrl, data_fmt, fval1, fval2, fval3 )
          fval(1,:) = fval1
          fval(2,:) = fval2
          fval(3,:) = fval3
        end block
      endif
      if( fstr_ctrl_get_VISCOELASTICITY ==0 ) &
        fstr_ctrl_get_VISCOELASTICITY = fstr_ctrl_set_VISCOELASTICITY( mattype, dict, depends, fval )

    else
      stop "ERROR: Material type not supported"

    endif

    if( allocated(fval) ) deallocate(fval)
  end function fstr_ctrl_get_VISCOELASTICITY

  !----------------------------------------------------------------------
  !> Store !VISCOELASTIC of TYPE=ISOTROPIC in the material.
  !> fval(:,i) holds the i-th data line, with the temperature in its last column if depends=1.
  !> Returns 1 if depends or the shape of fval is out of these. Writes the reason and returns 1
  !> if fval has no line.
  integer function fstr_ctrl_set_VISCOELASTICITY( mattype, dict, depends, fval )
    integer(kind=kint), intent(inout) :: mattype
    type(DICT_STRUCT), pointer        :: dict
    integer(kind=kint), intent(in)    :: depends
    real(kind=kreal), intent(in)      :: fval(:,:)

    type( tTable )        :: mattable

    fstr_ctrl_set_VISCOELASTICITY = 1
    if( depends<0 .or. depends>1 .or. size(fval,1)/=2+depends ) return
    if( size(fval,2)<1 ) then
      call write_store_error( 'VISCOELASTIC : data lines are required.' )
      return
    endif
    fstr_ctrl_set_VISCOELASTICITY = 0

    call init_table( mattable, 1, 2+depends,size(fval,2), fval )
    call dict_add_key( dict, MC_VISCOELASTIC, mattable )
    !         call print_table( mattable, 6 ); pause
    mattype = VISCOELASTIC

    call finalize_table( mattable )
  end function fstr_ctrl_set_VISCOELASTICITY


  !> Read in !TRS
  integer function fstr_ctrl_get_TRS( ctrl, mattype, matval )
    integer(kind=kint), intent(in)    :: ctrl
    integer(kind=kint), intent(inout) :: mattype
    real(kind=kreal),intent(inout)    :: matval(:)

    integer :: ipt
    character(len=256) :: s
    real(kind=kreal) :: fval(3)

    fstr_ctrl_get_TRS = -1
    ipt=1
    s = 'WLF,ARRHENIUS '
    if( fstr_ctrl_get_param_ex( ctrl, 'DEFINITION ',  s, 0, 'P',   ipt    ) /= 0 ) return

    ! read through a local array: nvfortran 26.5 computes wrong addresses for the elements of the assumed-shape
    ! matval in a procedure that passes them to the assumed-rank values of fstr_ctrl_get_data_ex
    fval(1:3) = matval(1:3)
    fstr_ctrl_get_TRS                                                           &
      = fstr_ctrl_get_data_ex( ctrl, 1, "RRR ", fval(1), fval(2), fval(3) )
    matval(1:3) = fval(1:3)
    if( fstr_ctrl_get_TRS/=0 ) return
    mattype = mattype+ipt

  end function fstr_ctrl_get_TRS


  !----------------------------------------------------------------------
  !> Read in !PLASTIC
  integer function fstr_ctrl_get_PLASTICITY( ctrl, mattype, nlgeom, matval, dict )
    integer(kind=kint), intent(in)    :: ctrl
    integer(kind=kint), intent(inout) :: mattype
    integer(kind=kint), intent(out)   :: nlgeom
    real(kind=kreal),intent(inout)    :: matval(:)
    type(DICT_STRUCT), pointer        :: dict

    integer(kind=kint) :: n, rcode, depends, ipt, hipt
    real(kind=kreal), allocatable :: fval(:,:)
    character(len=HECMW_NAME_LEN) :: data_fmt
    character(len=256)    :: s

    fstr_ctrl_get_PLASTICITY = -1
    ipt = 0; hipt = 0

    depends = 0
    rcode = fstr_ctrl_get_param_ex( ctrl, 'DEPENDENCIES ', '# ',           0,   'I',   depends )
    if( rcode /= 0 ) return
    if( depends>1 ) depends = 1 ! we consider temperature dependence only currently
    if( depends > 3 ) stop "We cannot read dependencies>3 right now"
    nlgeom = UPDATELAG   !default value
    if( fstr_ctrl_get_param_ex( ctrl, 'KIRCHHOFF ',  '# ',    0,   'E',   ipt )/= 0) return
    ! rcode = fstr_ctrl_get_param_ex( ctrl, 'FILE  ', '# ',           0,   'S',   fname )
    if( ipt/=0 ) nlgeom = TOTALLAG
    if( fstr_ctrl_get_param_ex( ctrl, 'INFINITESIMAL ',  '# ',    0,   'E',   ipt )/= 0) return
    if( ipt/=0 ) nlgeom = INFINITESIMAL

    ! for backward compatibility
    if( fstr_ctrl_get_param_ex( ctrl, 'INFINITE ',  '# ',    0,   'E',   ipt )/= 0) return
    if( ipt/=0 ) then
      write(*,*) "Warning : !PLASTIC : parameter 'INFINITE' is deprecated." &
           & //  " Please use the replacement parameter 'INFINITESIMAL'"
      nlgeom = INFINITESIMAL
    endif

    ! hardening
    s = 'BILINEAR,MULTILINEAR,SWIFT,RAMBERG-OSGOOD,KINEMATIC,COMBINED '
    if( fstr_ctrl_get_param_ex( ctrl, 'HARDEN ',  s , 0, 'P',   hipt    ) /= 0 ) return
    if( hipt==0 ) hipt=1  ! default: linear hardening

    ! yield function
    s = 'MISES,MOHR-COULOMB,DRUCKER-PRAGER,USER '
    if( fstr_ctrl_get_param_ex( ctrl, 'YIELD ',  s , 0, 'P',   ipt    ) /= 0 ) return
    if( ipt==0 ) ipt=1  ! default: mises yield function

    n = fstr_ctrl_get_data_line_n( ctrl )

    select case (ipt)
      case (1)  !Mises
        select case (hipt)
          case (1,5)  ! linear hardening, kinematic hardening
            allocate( fval(2,n) )
            fval =0.0d0
            data_fmt = "RR "
            block
              real(kind=kreal) :: fval1(n), fval2(n)
              fval1 = fval(1,:)
              fval2 = fval(2,:)
              fstr_ctrl_get_PLASTICITY = &
                fstr_ctrl_get_data_array_ex( ctrl, data_fmt, fval1, fval2 )
              fval(1,:) = fval1
              fval(2,:) = fval2
            end block
          case (2)  ! multilinear approximation
            allocate( fval(depends+2,n) )
            fval =0.0d0
            if( depends==0 ) then
              data_fmt = "RR "
              block
                real(kind=kreal) :: fval1(n), fval2(n)
                fval1 = fval(1,:)
                fval2 = fval(2,:)
                fstr_ctrl_get_PLASTICITY = &
                  fstr_ctrl_get_data_array_ex( ctrl, data_fmt, fval1, fval2 )
                fval(1,:) = fval1
                fval(2,:) = fval2
              end block
            else  ! depends==1
              data_fmt = "RRR "
              block
                real(kind=kreal) :: fval1(n), fval2(n), fval3(n)
                fval1 = fval(1,:)
                fval2 = fval(2,:)
                fval3 = fval(3,:)
                fstr_ctrl_get_PLASTICITY = &
                  fstr_ctrl_get_data_array_ex( ctrl, data_fmt, fval1, fval2, fval3 )
                fval(1,:) = fval1
                fval(2,:) = fval2
                fval(3,:) = fval3
              end block
            endif
          case (3, 4, 6)  ! swift, Ramberg-Osgood, Combined
            allocate( fval(3,n) )
            fval =0.0d0
            data_fmt = "RRR "
            block
              real(kind=kreal) :: fval1(n), fval2(n), fval3(n)
              fval1 = fval(1,:)
              fval2 = fval(2,:)
              fval3 = fval(3,:)
              fstr_ctrl_get_PLASTICITY = &
                fstr_ctrl_get_data_array_ex( ctrl, data_fmt, fval1, fval2, fval3 )
              fval(1,:) = fval1
              fval(2,:) = fval2
              fval(3,:) = fval3
            end block
          case default
            print *, "Error in hardening definition!"
            stop
        end select
      case (2, 3)  ! Mohr-Coulomb, Drucker-Prager
        select case (hipt)
        case (1, 3:6)  ! linear hardening, also for HARDEN other than MULTILINEAR
          allocate( fval(4,n) )
          fval =0.0d0
          data_fmt = "RRrr "
          fval(4,:) = -1.d0
          block
            real(kind=kreal) :: fval1(n), fval2(n), fval3(n), fval4(n)
            fval1 = fval(1,:)
            fval2 = fval(2,:)
            fval3 = fval(3,:)
            fval4 = fval(4,:)
            fstr_ctrl_get_PLASTICITY &
                = fstr_ctrl_get_data_array_ex( ctrl, data_fmt, fval1, fval2, fval3, fval4 )
            fval(1,:) = fval1
            fval(2,:) = fval2
            fval(3,:) = fval3
            fval(4,:) = fval4
          end block
        case (2)  ! multilinear hardening
          allocate( fval(2,n) )
          fval =0.0d0
          data_fmt = "Rr "
          fval(2,:) = -1.d0
          block
            real(kind=kreal) :: fval1(n), fval2(n)
            fval1 = fval(1,:)
            fval2 = fval(2,:)
            fstr_ctrl_get_PLASTICITY = &
                fstr_ctrl_get_data_array_ex( ctrl, data_fmt, fval1, fval2 )
            fval(1,:) = fval1
            fval(2,:) = fval2
          end block
        case default
          print *, "Error in hardening definition!"
          stop
        end select

      case(4)
        fstr_ctrl_get_PLASTICITY = read_user_matl( ctrl, matval(101:200) )
        allocate( fval(0,n) )

      case default
        stop "Yield function not supported"
    end select

    if( fstr_ctrl_get_PLASTICITY==0 ) &
      fstr_ctrl_get_PLASTICITY = fstr_ctrl_set_PLASTICITY( mattype, matval, dict, ipt, hipt, depends, fval )
    if( allocated(fval) ) deallocate(fval)
  end function fstr_ctrl_get_PLASTICITY

  !----------------------------------------------------------------------
  !> Store !PLASTIC of YIELD=MISES (ipt=1), MOHR-COULOMB, DRUCKER-PRAGER or USER (ipt=4) and HARDEN=BILINEAR (hipt=1),
  !> MULTILINEAR, SWIFT, RAMBERG-OSGOOD, KINEMATIC or COMBINED (hipt=6) in the material.
  !> fval(:,i) holds the i-th data line. The constants of USER are not in fval but in matval(101:200),
  !> and fval of USER has no row and a column for each data line.
  !> MULTILINEAR takes two or more lines, and a table of temperatures (depends=1) only of MISES.
  !> The other HARDEN take the first line, and depends is not used.
  !> Returns 1 if ipt, hipt, depends or the shape of fval is out of these. Writes the reason and returns 1
  !> if fval has too few lines, if MOHR-COULOMB or DRUCKER-PRAGER has a table of temperatures,
  !> or if the plastic strains of MULTILINEAR are not zero first and nonnegative.
  integer function fstr_ctrl_set_PLASTICITY( mattype, matval, dict, ipt, hipt, depends, fval )
    integer(kind=kint), intent(inout) :: mattype
    real(kind=kreal),intent(inout)    :: matval(:)
    type(DICT_STRUCT), pointer        :: dict
    integer(kind=kint), intent(in)    :: ipt
    integer(kind=kint), intent(in)    :: hipt
    integer(kind=kint), intent(in)    :: depends
    real(kind=kreal), intent(in)      :: fval(:,:)

    integer(kind=kint) :: n
    real(kind=kreal) :: phi, psi
    type( tTable )        :: mttable
    real(kind=kreal), parameter :: PI=3.14159265358979d0

    fstr_ctrl_set_PLASTICITY = 1
    n = size(fval,2)
    if( hipt<1 .or. hipt>6 ) return
    select case (ipt)
      case (1)  ! Mises
        if( hipt==2 ) then
          if( depends<0 .or. depends>1 .or. size(fval,1)/=2+depends ) return
        else if( hipt==1 .or. hipt==5 ) then
          if( size(fval,1)/=2 ) return
        else
          if( size(fval,1)/=3 ) return
        endif
      case (2, 3)  ! Mohr-Coulomb, Drucker-Prager
        if( hipt==2 ) then
          if( size(fval,1)/=2 ) return
        else
          if( size(fval,1)/=4 ) return
        endif
      case (4)  ! User
        if( size(fval,1)/=0 ) return
      case default
        return
    end select

    if( n<1 ) then
      call write_store_error( 'PLASTIC : data lines are required.' )
      return
    endif
    if( hipt==2 .and. n<2 ) then
      call write_store_error( 'PLASTIC : HARDEN=MULTILINEAR requires two or more data lines.' )
      return
    endif
    if( hipt==2 .and. ( ipt==2 .or. ipt==3 ) ) then
      if( depends/=0 ) then
        call write_store_error( 'PLASTIC : Mohr-Coulomb and Drucker-Prager do not support temperature dependency' )
        return
      endif
      ! the first line holds the angles, and the plastic strains begin at the second line
      if( fval(2,2)/=0.d0 ) then
        call write_store_error( 'PLASTIC : Multilinear hardening: First plastic strain must be zero' )
        return
      endif
      if( any( fval(2,2:n)<0.d0 ) ) then
        call write_store_error( 'PLASTIC : Multilinear hardening: Error in plastic strain definition' )
        return
      endif
    else if( hipt==2 .and. ipt==1 .and. depends==0 ) then
      if( fval(2,1)/=0.d0 ) then
        call write_store_error( 'PLASTIC : Multilinear hardening: First plastic strain must be zero' )
        return
      endif
      if( any( fval(2,1:n)<0.d0 ) ) then
        call write_store_error( 'PLASTIC : Multilinear hardening: Error in plastic strain definition' )
        return
      endif
    endif
    fstr_ctrl_set_PLASTICITY = 0

    call setDigit( 1, 1, mattype )
    call setDigit( 2, 2, mattype )
    call setDigit( 5, hipt-1, mattype )
    call setDigit( 4, ipt-1, mattype )

    select case (ipt)
      case (1)  !Mises
        select case (hipt)
          case (1,5)  ! linear hardening, kinematic hardening
            matval(M_PLCONST1) = fval(1,1)
            if(hipt==1) then
              matval(M_PLCONST2) = fval(2,1)
            else
              matval(M_PLCONST2) = 0.d0
              matval(M_PLCONST3) = fval(2,1)
            endif
          case (2)  ! multilinear approximation
            if( depends==0 ) then
              call init_table( mttable,1, 2+depends, n, fval )
              call dict_add_key( dict, MC_YIELD, mttable )
            else  ! depends==1
              call init_table( mttable,2, 2+depends,n, fval )
              call dict_add_key( dict, MC_YIELD, mttable )
            endif
          case (3, 4, 6)  ! swift, Ramberg-Osgood, Combined
            matval(M_PLCONST1) = fval(1,1)
            matval(M_PLCONST2) = fval(2,1)
            matval(M_PLCONST3) = fval(3,1)
        end select
      case (2, 3)  ! Mohr-Coulomb, Drucker-Prager
        phi = 0.d0
        psi = 0.d0
        select case (hipt)
        case (1, 3:6)  ! linear hardening, also for HARDEN other than MULTILINEAR
          matval(M_PLCONST1) = fval(1,1)    ! c
          matval(M_PLCONST2) = fval(3,1)    ! H
          phi = fval(2,1)*PI/180.d0
          if( fval(4,1) >= 0.d0 ) then
            psi = fval(4,1)*PI/180.d0
          else
            psi = phi
          endif
        case (2)  ! multilinear hardening
          phi =fval(1,1)*PI/180.d0
          if( fval(2,1) >= 0.d0 ) then
            psi = fval(2,1)*PI/180.d0
          else
            psi = phi
          endif
          call init_table( mttable,1, 2, n-1, fval(1:2,2:n) )
          call dict_add_key( dict, MC_YIELD, mttable )
        end select
        if( ipt==3 ) then     ! Drucker-Prager
          matval(M_PLCONST3) = 6.d0*sin(phi)/ ( sqrt(3.d0)*(3.d0+sin(phi)) ) ! eta
          matval(M_PLCONST4) = 6.d0*cos(phi)/ ( sqrt(3.d0)*(3.d0+sin(phi)) ) ! xi
          matval(M_PLCONST5) = 6.d0*sin(psi)/ ( sqrt(3.d0)*(3.d0+sin(psi)) ) ! etabar
        else                  ! Mohr-Coulomb
          matval(M_PLCONST3) = phi
          matval(M_PLCONST4) = psi
        endif
    end select

    call finalize_table( mttable )
  end function fstr_ctrl_set_PLASTICITY


  !----------------------------------------------------------------------
  !> Read in !CREEP
  integer function fstr_ctrl_get_VISCOPLASTICITY( ctrl, mattype, nlgeom, dict )
    integer(kind=kint), intent(in)    :: ctrl
    integer(kind=kint), intent(inout) :: mattype
    integer(kind=kint), intent(out)   :: nlgeom
    type(DICT_STRUCT), pointer        :: dict

    integer(kind=kint) :: rcode, depends, ipt, n
    real(kind=kreal), allocatable :: fval(:,:)
    character(len=HECMW_NAME_LEN) :: data_fmt
    character(len=256) :: s

    fstr_ctrl_get_VISCOPLASTICITY = -1
    depends = 0
    rcode = fstr_ctrl_get_param_ex( ctrl, 'DEPENDENCIES ', '# ',           0,   'I',   depends )
    if( rcode /= 0 ) return
    if( depends>1 ) depends=1   ! temperature depends only currently
    nlgeom = UPDATELAG   !default value
    if( fstr_ctrl_get_param_ex( ctrl, 'KIRCHHOFF ',  '# ',    0,   'E',   ipt )/= 0) return
    if( ipt/=0 ) nlgeom = TOTALLAG
    if( fstr_ctrl_get_param_ex( ctrl, 'INFINITESIMAL ',  '# ',    0,   'E',   ipt )/= 0) return
    if( ipt/=0 ) nlgeom = INFINITESIMAL

    ipt=1
    s = 'NORTON,USER '
    if( fstr_ctrl_get_param_ex( ctrl, 'TYPE ',  s, 0, 'P',   ipt    ) /= 0 ) return

    ! NORTON
    if( ipt==1 ) then
      n = fstr_ctrl_get_data_line_n( ctrl )
      allocate( fval(3+depends,n) )
      fval =0.0d0
      if( depends==0 ) then
        data_fmt = "RRR "
        block
          real(kind=kreal) :: fval1(n), fval2(n), fval3(n)
          fval1 = fval(1,:)
          fval2 = fval(2,:)
          fval3 = fval(3,:)
          fstr_ctrl_get_VISCOPLASTICITY = &
            fstr_ctrl_get_data_array_ex( ctrl, data_fmt, fval1, fval2, fval3 )
          fval(1,:) = fval1
          fval(2,:) = fval2
          fval(3,:) = fval3
        end block
      endif
      if( depends==1 ) then
        data_fmt = "RRRR "
        block
          real(kind=kreal) :: fval1(n), fval2(n), fval3(n), fval4(n)
          fval1 = fval(1,:)
          fval2 = fval(2,:)
          fval3 = fval(3,:)
          fval4 = fval(4,:)
          fstr_ctrl_get_VISCOPLASTICITY = &
            fstr_ctrl_get_data_array_ex( ctrl, data_fmt, fval1, fval2, fval3, fval4 )
          fval(1,:) = fval1
          fval(2,:) = fval2
          fval(3,:) = fval3
          fval(4,:) = fval4
        end block
      endif
      if( fstr_ctrl_get_VISCOPLASTICITY ==0 ) &
        fstr_ctrl_get_VISCOPLASTICITY = fstr_ctrl_set_VISCOPLASTICITY( mattype, dict, depends, fval )

    else
      stop "ERROR: Material type not supported"

    endif

    if( allocated(fval) ) deallocate(fval)
  end function fstr_ctrl_get_VISCOPLASTICITY

  !----------------------------------------------------------------------
  !> Store !CREEP of TYPE=NORTON in the material.
  !> fval(:,i) holds the i-th data line, with the temperature in its last column if depends=1.
  !> Returns 1 if depends or the shape of fval is out of these. Writes the reason and returns 1
  !> if fval has no line.
  integer function fstr_ctrl_set_VISCOPLASTICITY( mattype, dict, depends, fval )
    integer(kind=kint), intent(inout) :: mattype
    type(DICT_STRUCT), pointer        :: dict
    integer(kind=kint), intent(in)    :: depends
    real(kind=kreal), intent(in)      :: fval(:,:)

    type( tTable )        :: mattable

    fstr_ctrl_set_VISCOPLASTICITY = 1
    if( depends<0 .or. depends>1 .or. size(fval,1)/=3+depends ) return
    if( size(fval,2)<1 ) then
      call write_store_error( 'CREEP : data lines are required.' )
      return
    endif
    fstr_ctrl_set_VISCOPLASTICITY = 0

    call init_table( mattable, depends, 3+depends,size(fval,2), fval )
    call dict_add_key( dict, MC_NORTON, mattable )
    !  call print_table( mattable, 6 ); pause
    mattype = NORTON

    call finalize_table( mattable )
  end function fstr_ctrl_set_VISCOPLASTICITY

  !----------------------------------------------------------------------
  !> Read in !DENSITY
  integer function fstr_ctrl_get_DENSITY( ctrl, matval )
    integer(kind=kint), intent(in) :: ctrl
    real(kind=kreal),intent(inout) :: matval(:)

    integer(kind=kint) :: rcode, depends
    real(kind=kreal), allocatable :: fval(:,:)
    character(len=HECMW_NAME_LEN) :: data_fmt

    data_fmt = "R "

    fstr_ctrl_get_DENSITY = -1

    depends = 0
    rcode = fstr_ctrl_get_param_ex( ctrl, 'DEPENDENCIES ', '# ',           0,   'I',   depends )
    if( rcode /= 0 ) return
    if( depends>1 ) depends = 1 ! we consider temperature dependence only currently

    allocate( fval(1,depends+1) )
    fval =0.0d0
    block
      real(kind=kreal) :: fval1(depends+1)
      fval1 = fval(1,:)
      fstr_ctrl_get_DENSITY &
        = fstr_ctrl_get_data_array_ex( ctrl, data_fmt, fval1 )
      fval(1,:) = fval1
    end block
    if( fstr_ctrl_get_DENSITY==0 ) fstr_ctrl_get_DENSITY = fstr_ctrl_set_DENSITY( matval, fval(1,1) )

    if( allocated(fval) ) deallocate(fval)

  end function fstr_ctrl_get_DENSITY

  !----------------------------------------------------------------------
  !> Store !DENSITY in the material
  integer function fstr_ctrl_set_DENSITY( matval, density )
    real(kind=kreal),intent(inout) :: matval(:)
    real(kind=kreal), intent(in)   :: density

    fstr_ctrl_set_DENSITY = 0
    matval(M_DENSITY) = density
  end function fstr_ctrl_set_DENSITY


  !----------------------------------------------------------------------
  !> Read in !EXPANSION_COEFF
  integer function fstr_ctrl_get_EXPANSION_COEFF( ctrl, matval, dict )
    integer(kind=kint), intent(in) :: ctrl
    real(kind=kreal),intent(inout) :: matval(:)
    type(DICT_STRUCT), pointer     :: dict

    integer(kind=kint) :: i, n, rcode, depends, ipt
    real(kind=kreal), allocatable :: fval(:,:)
    character(len=HECMW_NAME_LEN) :: data_fmt, ss

    data_fmt = "R "

    fstr_ctrl_get_EXPANSION_COEFF = -1
    n = fstr_ctrl_get_data_line_n( ctrl )

    ss = 'ISOTROPIC,ORTHOTROPIC '
    ipt = 1  !default
    if( fstr_ctrl_get_param_ex( ctrl, 'TYPE ',  ss, 0, 'P',   ipt    ) /= 0 ) return

    depends = 0
    rcode = fstr_ctrl_get_param_ex( ctrl, 'DEPENDENCIES ', '# ',           0,   'I',   depends )
    if( rcode /= 0 ) return
    if( depends>1 ) depends = 1 ! we consider temperature dependence only currently

    if( ipt==1 ) then
      allocate( fval(depends+1, n) )
      fval =0.0d0
      if( depends==0 ) then
        block
          real(kind=kreal) :: fval1(n)
          fval1 = fval(1,:)
          fstr_ctrl_get_EXPANSION_COEFF = &
            fstr_ctrl_get_data_array_ex( ctrl, "R ", fval1 )
          fval(1,:) = fval1
        end block
      else
        block
          real(kind=kreal) :: fval1(n), fval2(n)
          fval1 = fval(1,:)
          fval2 = fval(2,:)
          fstr_ctrl_get_EXPANSION_COEFF = &
            fstr_ctrl_get_data_array_ex( ctrl, "RR ", fval1, fval2 )
          fval(1,:) = fval1
          fval(2,:) = fval2
        end block
      endif
    else
      allocate( fval(3+depends,n) )
      fval =0.0d0
      do i=2,3+depends
        data_fmt = trim(data_fmt) //"R "
      enddo
      if( depends==0 ) then
        block
          real(kind=kreal) :: fval1(n), fval2(n), fval3(n)
          fval1 = fval(1,:)
          fval2 = fval(2,:)
          fval3 = fval(3,:)
          fstr_ctrl_get_EXPANSION_COEFF = &
            fstr_ctrl_get_data_array_ex( ctrl, data_fmt, fval1, fval2, fval3 )
          fval(1,:) = fval1
          fval(2,:) = fval2
          fval(3,:) = fval3
        end block
      elseif( depends==1 ) then
        block
          real(kind=kreal) :: fval1(n), fval2(n), fval3(n), fval4(n)
          fval1 = fval(1,:)
          fval2 = fval(2,:)
          fval3 = fval(3,:)
          fval4 = fval(4,:)
          fstr_ctrl_get_EXPANSION_COEFF = &
            fstr_ctrl_get_data_array_ex( ctrl, data_fmt, fval1, fval2, fval3, fval4 )
          fval(1,:) = fval1
          fval(2,:) = fval2
          fval(3,:) = fval3
          fval(4,:) = fval4
        end block
      endif
    endif

    if( fstr_ctrl_get_EXPANSION_COEFF==0 ) &
      fstr_ctrl_get_EXPANSION_COEFF = fstr_ctrl_set_EXPANSION_COEFF( matval, dict, ipt, depends, fval )
    if( allocated(fval) ) deallocate(fval)
  end function fstr_ctrl_get_EXPANSION_COEFF

  !----------------------------------------------------------------------
  !> Store !EXPANSION_COEF of TYPE=ISOTROPIC (ipt=1) or ORTHOTROPIC (ipt=2) in the material.
  !> The elements take the coefficients of ORTHOTROPIC if the material holds them, so that ISOTROPIC deletes them.
  !> fval(:,i) holds the i-th data line, with the temperature in its last column if depends=1.
  !> Returns 1 if ipt, depends or the shape of fval is out of these. Writes the reason and returns 1
  !> if fval has no line.
  integer function fstr_ctrl_set_EXPANSION_COEFF( matval, dict, ipt, depends, fval )
    real(kind=kreal),intent(inout) :: matval(:)
    type(DICT_STRUCT), pointer     :: dict
    integer(kind=kint), intent(in) :: ipt
    integer(kind=kint), intent(in) :: depends
    real(kind=kreal), intent(in)   :: fval(:,:)

    integer(kind=kint) :: n
    type( tTable )           :: mttable

    fstr_ctrl_set_EXPANSION_COEFF = 1
    n = size(fval,2)
    if( depends<0 .or. depends>1 ) return
    if( ipt==1 ) then
      if( size(fval,1)/=1+depends ) return
    else if( ipt==2 ) then
      if( size(fval,1)/=3+depends ) return
    else
      return
    endif
    if( n<1 ) then
      call write_store_error( 'EXPANSION_COEF : data lines are required.' )
      return
    endif
    fstr_ctrl_set_EXPANSION_COEFF = 0

    if( ipt==1 ) then
      matval(M_EXPANSION) = fval(1,1)
      call init_table( mttable,depends, 1+depends, n, fval )
      call dict_add_key( dict, MC_THERMOEXP, mttable )
      call dict_delete_key( dict, MC_ORTHOEXP )
    else
      call init_table( mttable, depends, 3+depends,n, fval )
      call dict_add_key( dict, MC_ORTHOEXP, mttable )
    endif

    call finalize_table( mttable )
  end function fstr_ctrl_set_EXPANSION_COEFF

  !----------------------------------------------------------------------
  !> Read in !DAMPING (element-wise Rayleigh damping)
  !!
  !! Format:
  !!   !DAMPING, TYPE=RAYLEIGH
  !!    Rm, Rk
  !!
  !! TYPE selects the damping model and is optional (currently only RAYLEIGH
  !! is supported, which is also the default). The mass-proportional
  !! coefficient Rm (alpha) and the stiffness-proportional coefficient Rk
  !! (beta) are read from the following data line.
  integer function fstr_ctrl_get_RAYLEIGH_DAMPING( ctrl, matval, is_RD )
    integer(kind=kint), intent(in) :: ctrl
    real(kind=kreal), intent(inout)  :: matval(:)
    logical, intent(out)           :: is_RD
    integer(kind=kint) :: ipt
    real(kind=kreal) :: RM, RK
    character(len=HECMW_NAME_LEN) :: type_list

    fstr_ctrl_get_RAYLEIGH_DAMPING = -1
    is_RD = .false.

    ! --- option TYPE: damping model selection (only RAYLEIGH supported) ---
    type_list = 'RAYLEIGH '
    ipt = 1  ! default
    if( fstr_ctrl_get_param_ex( ctrl, 'TYPE ', type_list, 0, 'P', ipt ) /= 0 ) return

    ! --- data line: Rm (mass-proportional), Rk (stiffness-proportional) ---
    RM = 0.0d0
    RK = 0.0d0
    if( fstr_ctrl_get_data_ex( ctrl, 1, 'rr ', RM, RK ) /= 0 ) return

    matval(M_DAMPING_RM) = RM
    matval(M_DAMPING_RK) = RK
    is_RD = .true.
    fstr_ctrl_get_RAYLEIGH_DAMPING = 0
  end function fstr_ctrl_get_RAYLEIGH_DAMPING

  integer function read_user_matl( ctrl, matval )
    integer(kind=kint), intent(in)    :: ctrl
    real(kind=kreal),intent(inout)    :: matval(:)

    integer(kind=kint) :: n, i, j
    real(kind=kreal)   :: fval(10,10)

    read_user_matl = -1

    n = fstr_ctrl_get_data_line_n( ctrl )
    if( n > 10 ) stop "Num of data lines for user-defined material exceeds 10"
    fval =0.d0
    block
      real(kind=kreal) :: fval1(10), fval2(10), fval3(10), fval4(10), fval5(10), &
        fval6(10), fval7(10), fval8(10), fval9(10), fval10(10)
      fval1 = fval(1,:)
      fval2 = fval(2,:)
      fval3 = fval(3,:)
      fval4 = fval(4,:)
      fval5 = fval(5,:)
      fval6 = fval(6,:)
      fval7 = fval(7,:)
      fval8 = fval(8,:)
      fval9 = fval(9,:)
      fval10 = fval(10,:)
      if( fstr_ctrl_get_data_array_ex( ctrl, 'rrrrrrrrrr ', fval1, fval2, fval3,  &
        fval4, fval5, fval6, fval7, fval8, fval9, fval10 ) /= 0 ) return
      fval(1,:) = fval1
      fval(2,:) = fval2
      fval(3,:) = fval3
      fval(4,:) = fval4
      fval(5,:) = fval5
      fval(6,:) = fval6
      fval(7,:) = fval7
      fval(8,:) = fval8
      fval(9,:) = fval9
      fval(10,:) = fval10
    end block
    do i=1,10
      do j=1,10
        matval((i-1)*10+j)=fval(j,i)
      enddo
    enddo

    read_user_matl = 0
  end function read_user_matl

  !> The readers fstr_ctrl_get_* only read a card of the control file, and the stores fstr_ctrl_set_*
  !> check what they store. When the data lines are out of what a store takes, it writes the reason
  !> by this on the standard output and in FSTR.msg, and returns 1 without changing the material.
  subroutine write_store_error( msg )
    use m_fstr, only: IMSG
    character(*), intent(in) :: msg

    write(*,*) msg
    write(IMSG,*) msg
  end subroutine write_store_error

  !----------------------------------------------------------------------
  !> Read in !FLUID
  integer function fstr_ctrl_get_FLUID( ctrl, mattype, nlgeom, matval, dict )
    integer(kind=kint), intent(in)    :: ctrl
    integer(kind=kint), intent(inout) :: mattype
    integer(kind=kint), intent(out)   :: nlgeom
    real(kind=kreal),intent(inout)    :: matval(:)
    type(DICT_STRUCT), pointer        :: dict

    integer(kind=kint) :: rcode, depends, ipt, n
    real(kind=kreal), allocatable :: fval(:,:)
    character(len=HECMW_NAME_LEN) :: data_fmt
    type( tTable )        :: mattable
    character(len=256) :: s

    fstr_ctrl_get_FLUID = -1
    depends = 0
    rcode = fstr_ctrl_get_param_ex( ctrl, 'DEPENDENCIES ', '# ',           0,   'I',   depends )
    if( rcode /= 0 ) return
    if( depends>1 ) depends=1   ! temperature depends only currently
    if( depends > 3 ) stop "We cannot read dependencies>3 right now"
    nlgeom = TOTALLAG   !default value

    ipt=1
    s = 'INCOMP_NEWTONIAN '
    if( fstr_ctrl_get_param_ex( ctrl, 'TYPE ',  s, 0, 'P',   ipt    ) /= 0 ) return

    n = fstr_ctrl_get_data_line_n( ctrl )
    ! ISOTROPIC
    if( ipt==1 ) then
      allocate( fval(1+depends,n) )
      fval =0.0d0
      if( depends==0 ) then
        data_fmt = "R "
        block
          real(kind=kreal) :: fval1(n)
          fval1 = fval(1,:)
          fstr_ctrl_get_FLUID = &
            fstr_ctrl_get_data_array_ex( ctrl, data_fmt, fval1 )
          fval(1,:) = fval1
        end block
      endif
      if( depends==1 ) then
        data_fmt = "RR "
        block
          real(kind=kreal) :: fval1(n), fval2(n)
          fval1 = fval(1,:)
          fval2 = fval(2,:)
          fstr_ctrl_get_FLUID = &
            fstr_ctrl_get_data_array_ex( ctrl, data_fmt, fval1, fval2 )
          fval(1,:) = fval1
          fval(2,:) = fval2
        end block
      endif
      if( fstr_ctrl_get_FLUID ==0 ) then
        matval(M_VISCOSITY) = fval(1,1)
        call init_table( mattable, depends, 1+depends,n, fval )
        call dict_add_key( dict, MC_INCOMP_NEWTONIAN, mattable )
        !         call print_table( mattable, 6 ); pause
      endif
      mattype = INCOMP_NEWTONIAN

    else
      stop "ERROR: Material type not supported"

    endif

    call finalize_table( mattable )
    if( allocated(fval) ) deallocate(fval)
  end function fstr_ctrl_get_FLUID

  !> Read in !CURE_KINETICS
  integer function fstr_ctrl_get_CURE_KINETICS( ctrl, toffset, kinetics, dict )
    integer(kind=kint), intent(in) :: ctrl
    real(kind=kreal), intent(in)   :: toffset      !< absolute temperature at the model temperature 0
    real(kind=kreal), intent(out)  :: kinetics(6)  !< A1, E1/R, A2, E2/R, m, n
    type(DICT_STRUCT), pointer     :: dict

    integer(kind=kint) :: ipt
    type( tTable ) :: mattable

    fstr_ctrl_get_CURE_KINETICS = -1
    ipt = 1
    if( fstr_ctrl_get_param_ex( ctrl, 'TYPE ', 'KAMAL ', 0, 'P', ipt ) /= 0 ) return
    if( fstr_ctrl_get_data_ex( ctrl, 1, "RRRRRR ", kinetics(1), kinetics(2), kinetics(3), &
      kinetics(4), kinetics(5), kinetics(6) ) /= 0 ) return

    call init_table( mattable, 0, 7, 1, [kinetics, toffset] )
    call dict_add_key( dict, MC_CURE_KINETICS, mattable )
    call finalize_table( mattable )
    fstr_ctrl_get_CURE_KINETICS = 0
  end function fstr_ctrl_get_CURE_KINETICS

  !> Read in !CURE_GEL_POINT
  integer function fstr_ctrl_get_CURE_GEL_POINT( ctrl, alpha_gel, dict )
    integer(kind=kint), intent(in) :: ctrl
    real(kind=kreal), intent(out)  :: alpha_gel  !< degree of cure at the gel point
    type(DICT_STRUCT), pointer     :: dict

    type( tTable ) :: mattable

    fstr_ctrl_get_CURE_GEL_POINT = -1
    if( fstr_ctrl_get_data_ex( ctrl, 1, "R ", alpha_gel ) /= 0 ) return
    call init_table( mattable, 0, 1, 1, [alpha_gel] )
    call dict_add_key( dict, MC_CURE_GEL_POINT, mattable )
    call finalize_table( mattable )
    fstr_ctrl_get_CURE_GEL_POINT = 0
  end function fstr_ctrl_get_CURE_GEL_POINT

  !> Read in !CURE_SHRINKAGE
  integer function fstr_ctrl_get_CURE_SHRINKAGE( ctrl, shrinkage, dict )
    integer(kind=kint), intent(in) :: ctrl
    real(kind=kreal), intent(out)  :: shrinkage  !< volume shrinkage of the full cure
    type(DICT_STRUCT), pointer     :: dict

    type( tTable ) :: mattable

    fstr_ctrl_get_CURE_SHRINKAGE = -1
    if( fstr_ctrl_get_data_ex( ctrl, 1, "R ", shrinkage ) /= 0 ) return
    call init_table( mattable, 0, 1, 1, [shrinkage] )
    call dict_add_key( dict, MC_CURE_SHRINKAGE, mattable )
    call finalize_table( mattable )
    fstr_ctrl_get_CURE_SHRINKAGE = 0
  end function fstr_ctrl_get_CURE_SHRINKAGE

  !----------------------------------------------------------------------
  !> Read in !SPRING_D
  integer function fstr_ctrl_get_SPRING_D( ctrl, mattype, nlgeom, matval_i, dict )
    integer(kind=kint), intent(in)    :: ctrl
    integer(kind=kint), intent(inout) :: mattype
    integer(kind=kint), intent(out)   :: nlgeom
    integer(kind=kint), intent(inout) :: matval_i(:)
    type(DICT_STRUCT), pointer        :: dict

    integer(kind=kint) :: depends, n
    real(kind=kreal), allocatable :: fval(:,:)
    integer(kind=kint), allocatable :: ival(:,:)
    character(len=HECMW_NAME_LEN) :: data_fmt

    fstr_ctrl_get_SPRING_D = -1
    depends = 0
    nlgeom = INFINITESIMAL   !default value

    n = fstr_ctrl_get_data_line_n( ctrl )
    allocate( fval(1+depends,n), ival(2,n) )
    fval =0.0d0
    ival =0
    if( depends==0 ) then
      data_fmt = "IIR "
      block
        integer(kind=kint) :: ival1(n), ival2(n)
        real(kind=kreal) :: fval1(n)
        ival1 = ival(1,:)
        ival2 = ival(2,:)
        fval1 = fval(1,:)
        fstr_ctrl_get_SPRING_D = &
          fstr_ctrl_get_data_array_ex( ctrl, data_fmt, ival1, ival2, fval1 )
        ival(1,:) = ival1
        ival(2,:) = ival2
        fval(1,:) = fval1
      end block
    !else if( depends==1 ) then
    !  data_fmt = "IIRR "
    !  fstr_ctrl_get_SPRING_D = &
    !    fstr_ctrl_get_data_array_ex( ctrl, data_fmt, ival(1,:), ival(2,:), fval(1,:), fval(2,:) )
    endif
    if( fstr_ctrl_get_SPRING_D ==0 ) &
      fstr_ctrl_get_SPRING_D = fstr_ctrl_set_SPRING_D( mattype, matval_i, dict, ival, fval(1,:) )

    if( allocated(fval) ) deallocate(fval)
    if( allocated(ival) ) deallocate(ival)
  end function fstr_ctrl_get_SPRING_D

  !----------------------------------------------------------------------
  !> Store !SPRING_D in the material. The i-th spring of the constant coeff(i) is between the dof ival(1,i) of
  !> the first node and the dof ival(2,i) of the second. Writes the reason and returns 1 if a dof is not 1 to 3.
  integer function fstr_ctrl_set_SPRING_D( mattype, matval_i, dict, ival, coeff )
    integer(kind=kint), intent(inout) :: mattype
    integer(kind=kint), intent(inout) :: matval_i(:)
    type(DICT_STRUCT), pointer        :: dict
    integer(kind=kint), intent(in)    :: ival(:,:)
    real(kind=kreal), intent(in)      :: coeff(:)

    integer(kind=kint) :: i
    type( tTable )        :: mattable
    character(len=DICT_KEY_LENGTH) :: spkey

    fstr_ctrl_set_SPRING_D = 0
    do i=1,size(coeff)
      if( minval(ival(1:2,i)) < 1 .or. maxval(ival(1:2,i)) > 3 ) then
        write(*,'(a,i0,a,i0,a,i0,a)') '### Error: !SPRING_D : DOF1 and DOF2 must be 1, 2 or 3 (data line ', i, ': ', &
          ival(1,i), ', ', ival(2,i), ')'
        fstr_ctrl_set_SPRING_D = 1
      endif
    enddo
    if( fstr_ctrl_set_SPRING_D /= 0 ) return

    mattype = CONNECTOR
    matval_i(M_SPRING_D_NDOFFSET+1) = size(coeff) ! number of dof pairs
    do i=1,size(coeff)
      matval_i(M_SPRING_D_NDOFFSET+2*i  ) = ival(1,i) ! first dof
      matval_i(M_SPRING_D_NDOFFSET+2*i+1) = ival(2,i) ! second dof
      call init_table( mattable, 0, 1, 1, coeff(i:i) )
      write(spkey,'(A,I0)') trim(MC_SPRING),i
      call dict_add_key( dict, trim(spkey), mattable )
      call finalize_table( mattable )
    enddo
  end function fstr_ctrl_set_SPRING_D

  !----------------------------------------------------------------------
  !> Read in !SPRING_A
  integer function fstr_ctrl_get_SPRING_A( ctrl, mattype, nlgeom, matval_i, dict )
    integer(kind=kint), intent(in)    :: ctrl
    integer(kind=kint), intent(inout) :: mattype
    integer(kind=kint), intent(out)   :: nlgeom
    integer(kind=kint), intent(inout) :: matval_i(:)
    type(DICT_STRUCT), pointer        :: dict

    integer(kind=kint) :: depends, n
    real(kind=kreal), allocatable :: fval(:,:)
    character(len=HECMW_NAME_LEN) :: data_fmt

    fstr_ctrl_get_SPRING_A = -1
    depends = 0
    nlgeom = INFINITESIMAL   !default value

    n = fstr_ctrl_get_data_line_n( ctrl )
    allocate( fval(1+depends,n) )
    fval =0.0d0
    if( depends==0 ) then
      data_fmt = "R "
      block
        real(kind=kreal) :: fval1(n)
        fval1 = fval(1,:)
        fstr_ctrl_get_SPRING_A = &
          fstr_ctrl_get_data_array_ex( ctrl, data_fmt, fval1 )
        fval(1,:) = fval1
      end block
    !else if( depends==1 ) then
    !  data_fmt = "IIRR "
    !  fstr_ctrl_get_SPRING_A = &
    !    fstr_ctrl_get_data_array_ex( ctrl, data_fmt, fval(1,:), fval(2,:) )
    endif
    if( fstr_ctrl_get_SPRING_A ==0 ) &
      fstr_ctrl_get_SPRING_A = fstr_ctrl_set_SPRING_A( mattype, matval_i, dict, fval(1,:) )

    if( allocated(fval) ) deallocate(fval)
  end function fstr_ctrl_get_SPRING_A

  !----------------------------------------------------------------------
  !> Store !SPRING_A in the material. The last constant of coeff is used.
  integer function fstr_ctrl_set_SPRING_A( mattype, matval_i, dict, coeff )
    integer(kind=kint), intent(inout) :: mattype
    integer(kind=kint), intent(inout) :: matval_i(:)
    type(DICT_STRUCT), pointer        :: dict
    real(kind=kreal), intent(in)      :: coeff(:)

    integer(kind=kint) :: i
    type( tTable )        :: mattable
    character(len=DICT_KEY_LENGTH) :: spkey

    fstr_ctrl_set_SPRING_A = 0
    mattype = CONNECTOR
    matval_i(M_SPRING_A_NDOFFSET+1) = 1 ! number of dof pairs
    do i=1,size(coeff)
      call init_table( mattable, 0, 1, 1, coeff(i:i) )
      write(spkey,'(A,A)') trim(MC_SPRING),'_A'
      call dict_add_key( dict, trim(spkey), mattable )
      call finalize_table( mattable )
    enddo
  end function fstr_ctrl_set_SPRING_A

  !----------------------------------------------------------------------
  !> Read in !DASHPOT_D
  integer function fstr_ctrl_get_DASHPOT_D( ctrl, mattype, nlgeom, matval_i, dict )
    integer(kind=kint), intent(in)    :: ctrl
    integer(kind=kint), intent(inout) :: mattype
    integer(kind=kint), intent(out)   :: nlgeom
    integer(kind=kint), intent(inout) :: matval_i(:)
    type(DICT_STRUCT), pointer        :: dict

    integer(kind=kint) :: depends, n
    real(kind=kreal), allocatable :: fval(:,:)
    integer(kind=kint), allocatable :: ival(:,:)
    character(len=HECMW_NAME_LEN) :: data_fmt

    fstr_ctrl_get_DASHPOT_D = -1
    depends = 0
    nlgeom = INFINITESIMAL   !default value

    n = fstr_ctrl_get_data_line_n( ctrl )
    allocate( fval(1+depends,n), ival(2,n) )
    fval =0.0d0
    ival =0
    if( depends==0 ) then
      data_fmt = "IIR "
      block
        integer(kind=kint) :: ival1(n), ival2(n)
        real(kind=kreal) :: fval1(n)
        ival1 = ival(1,:)
        ival2 = ival(2,:)
        fval1 = fval(1,:)
        fstr_ctrl_get_DASHPOT_D = &
          fstr_ctrl_get_data_array_ex( ctrl, data_fmt, ival1, ival2, fval1 )
        ival(1,:) = ival1
        ival(2,:) = ival2
        fval(1,:) = fval1
      end block
    !else if( depends==1 ) then
    !  data_fmt = "IIRR "
    !  fstr_ctrl_get_DASHPOT_D = &
    !    fstr_ctrl_get_data_array_ex( ctrl, data_fmt, ival(1,:), ival(2,:), fval(1,:), fval(2,:) )
    endif
    if( fstr_ctrl_get_DASHPOT_D ==0 ) &
      fstr_ctrl_get_DASHPOT_D = fstr_ctrl_set_DASHPOT_D( mattype, matval_i, dict, ival, fval(1,:) )

    if( allocated(fval) ) deallocate(fval)
    if( allocated(ival) ) deallocate(ival)
  end function fstr_ctrl_get_DASHPOT_D

  !----------------------------------------------------------------------
  !> Store !DASHPOT_D in the material, as fstr_ctrl_set_SPRING_D
  integer function fstr_ctrl_set_DASHPOT_D( mattype, matval_i, dict, ival, coeff )
    integer(kind=kint), intent(inout) :: mattype
    integer(kind=kint), intent(inout) :: matval_i(:)
    type(DICT_STRUCT), pointer        :: dict
    integer(kind=kint), intent(in)    :: ival(:,:)
    real(kind=kreal), intent(in)      :: coeff(:)

    integer(kind=kint) :: i
    type( tTable )        :: mattable
    character(len=DICT_KEY_LENGTH) :: spkey

    fstr_ctrl_set_DASHPOT_D = 0
    do i=1,size(coeff)
      if( minval(ival(1:2,i)) < 1 .or. maxval(ival(1:2,i)) > 3 ) then
        write(*,'(a,i0,a,i0,a,i0,a)') '### Error: !DASHPOT_D : DOF1 and DOF2 must be 1, 2 or 3 (data line ', i, ': ', &
          ival(1,i), ', ', ival(2,i), ')'
        fstr_ctrl_set_DASHPOT_D = 1
      endif
    enddo
    if( fstr_ctrl_set_DASHPOT_D /= 0 ) return

    mattype = CONNECTOR
    matval_i(M_DASHPOT_D_NDOFFSET+1) = size(coeff) ! number of dof pairs
    do i=1,size(coeff)
      matval_i(M_DASHPOT_D_NDOFFSET+2*i  ) = ival(1,i) ! first dof
      matval_i(M_DASHPOT_D_NDOFFSET+2*i+1) = ival(2,i) ! second dof
      call init_table( mattable, 0, 1, 1, coeff(i:i) )
      write(spkey,'(A,I0)') trim(MC_DASHPOT),i
      call dict_add_key( dict, trim(spkey), mattable )
      call finalize_table( mattable )
    enddo
  end function fstr_ctrl_set_DASHPOT_D

  !----------------------------------------------------------------------
  !> Read in !DASHPOT_A
  integer function fstr_ctrl_get_DASHPOT_A( ctrl, mattype, nlgeom, matval_i, dict )
    integer(kind=kint), intent(in)    :: ctrl
    integer(kind=kint), intent(inout) :: mattype
    integer(kind=kint), intent(out)   :: nlgeom
    integer(kind=kint), intent(inout) :: matval_i(:)
    type(DICT_STRUCT), pointer        :: dict

    integer(kind=kint) :: depends, n
    real(kind=kreal), allocatable :: fval(:,:)
    character(len=HECMW_NAME_LEN) :: data_fmt

    fstr_ctrl_get_DASHPOT_A = -1
    depends = 0
    nlgeom = INFINITESIMAL   !default value

    n = fstr_ctrl_get_data_line_n( ctrl )
    allocate( fval(1+depends,n) )
    fval =0.0d0
    if( depends==0 ) then
      data_fmt = "R "
      block
        real(kind=kreal) :: fval1(n)
        fval1 = fval(1,:)
        fstr_ctrl_get_DASHPOT_A = &
          fstr_ctrl_get_data_array_ex( ctrl, data_fmt, fval1 )
        fval(1,:) = fval1
      end block
    !else if( depends==1 ) then
    !  data_fmt = "IIRR "
    !  fstr_ctrl_get_DASHPOT_A = &
    !    fstr_ctrl_get_data_array_ex( ctrl, data_fmt, fval(1,:), fval(2,:) )
    endif
    if( fstr_ctrl_get_DASHPOT_A ==0 ) &
      fstr_ctrl_get_DASHPOT_A = fstr_ctrl_set_DASHPOT_A( mattype, matval_i, dict, fval(1,:) )

    if( allocated(fval) ) deallocate(fval)
  end function fstr_ctrl_get_DASHPOT_A

  !----------------------------------------------------------------------
  !> Store !DASHPOT_A in the material, as fstr_ctrl_set_SPRING_A
  integer function fstr_ctrl_set_DASHPOT_A( mattype, matval_i, dict, coeff )
    integer(kind=kint), intent(inout) :: mattype
    integer(kind=kint), intent(inout) :: matval_i(:)
    type(DICT_STRUCT), pointer        :: dict
    real(kind=kreal), intent(in)      :: coeff(:)

    integer(kind=kint) :: i
    type( tTable )        :: mattable
    character(len=DICT_KEY_LENGTH) :: spkey

    fstr_ctrl_set_DASHPOT_A = 0
    mattype = CONNECTOR
    matval_i(M_DASHPOT_A_NDOFFSET+1) = 1 ! number of dof pairs
    do i=1,size(coeff)
      call init_table( mattable, 0, 1, 1, coeff(i:i) )
      write(spkey,'(A,A)') trim(MC_DASHPOT),'_A'
      call dict_add_key( dict, trim(spkey), mattable )
      call finalize_table( mattable )
    enddo
  end function fstr_ctrl_set_DASHPOT_A

end module fstr_ctrl_material
