!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
module m_fstr_EIG_output

contains

  !> scale each eigenvector so that its component of the largest absolute value becomes +1
  subroutine fstr_eigen_normalize(hecMESH, hecMAT, fstrEIG)
    use m_fstr
    implicit none
    type(hecmwST_local_mesh) :: hecMESH
    type(hecmwST_matrix)     :: hecMAT
    type(fstr_eigen)         :: fstrEIG

    integer(kind=kint) :: NNDOF, i, j
    real(kind=kreal)   :: chk, vmax
    real(kind=kreal), pointer :: eigvec(:,:)

    NNDOF  = hecMAT%N*hecMESH%n_dof
    eigvec => fstrEIG%eigvec

    do j = 1, fstrEIG%iter
      chk  = 0.0d0
      vmax = 0.0d0
      do i = 1, NNDOF
        chk  = max(chk,  dabs(eigvec(i,j)))
        vmax = max(vmax, eigvec(i,j))
      enddo
      call hecmw_allreduce_R1(hecMESH, chk, hecmw_max)
      call hecmw_allreduce_R1(hecMESH, vmax, hecmw_max)
      if(chk /= 0.0d0)then
        ! A tie between +a and -a goes to the positive one so that serial and parallel runs pick the same sign.
        if(vmax /= chk) chk = -chk
        chk = 1.0d0/chk
        do i = 1, NNDOF
          eigvec(i,j) = eigvec(i,j) * chk
        enddo
        if(associated(fstrEIG%lagrange) .and. j <= fstrEIG%nget) fstrEIG%lagrange(:,j) = fstrEIG%lagrange(:,j) * chk
      endif
    enddo
  end subroutine fstr_eigen_normalize

  !> residual of the eigenproblem as solved, i.e. in the reduced space of the MPC elimination
  subroutine fstr_eigen_residual(hecMESH, hecMAT, fstrEIG, hecEBC)
    use m_fstr
    use hecmw_solver_las
    use hecmw_ebc_defer
    implicit none
    type(hecmwST_local_mesh) :: hecMESH
    type(hecmwST_matrix)     :: hecMAT
    type(fstr_eigen)         :: fstrEIG
    type(hecmwST_ebc)        :: hecEBC

    integer(kind=kint) :: NNDOF, NPNDOF, i, j
    real(kind=kreal)   :: chk, shift
    real(kind=kreal), allocatable :: t(:), u(:)
    integer(kind=kint), allocatable :: mark(:)

    NNDOF  = hecMAT%N *hecMAT%NDOF
    NPNDOF = hecMAT%NP*hecMAT%NDOF

    allocate(fstrEIG%resid(fstrEIG%nget))
    allocate(t(NPNDOF))
    allocate(u(NPNDOF))

    ! the free-free case works on [K] + sigma [M], see lanczos_set_initial_value
    shift = 0.0d0
    if(fstrEIG%is_free) shift = fstrEIG%sigma

    ! The eigenvectors are already back in the original space. Without the slave dofs they are
    ! the vectors of the reduced space again, because the back transformation copies the other dofs.
    allocate(mark(NPNDOF))
    mark = 0
    if(hecmw_mat_get_mpc_method(hecMAT) == 3) call hecmw_mpc_mark_slave(hecMESH, hecMAT, mark)

    do j = 1, fstrEIG%nget
      u = 0.0d0
      do i = 1, NNDOF
        if(mark(i) == 0) u(i) = fstrEIG%eigvec(i,j)
      enddo
      call hecmw_matvec(hecMESH, hecMAT, u, t)

      do i = 1, NNDOF
        t(i) = t(i) - (fstrEIG%eigval(j) + shift)*fstrEIG%mass(i)*u(i)
      enddo
      call hecmw_ebc_project_local(hecEBC, hecMAT%N, t)
      chk = 0.0d0
      do i = 1, NNDOF
        chk = chk + t(i)**2
      enddo
      call hecmw_allreduce_R1(hecMESH, chk, hecmw_sum)
      fstrEIG%resid(j) = dsqrt(chk)
    enddo

    deallocate(mark)
    deallocate(t)
    deallocate(u)
  end subroutine fstr_eigen_residual

  !> fstr_eigen_residual of the stiffness with the terms of the contact or !EMBED
  subroutine fstr_eigen_residual_contact(hecMESH, hecMAT, fstrEIG, hecEBC)
    use m_fstr
    use m_fstr_EIG_lanczos_util
    use hecmw_ebc_defer
    implicit none
    type(hecmwST_local_mesh) :: hecMESH
    type(hecmwST_matrix)     :: hecMAT
    type(fstr_eigen)         :: fstrEIG
    type(hecmwST_ebc)        :: hecEBC

    integer(kind=kint) :: NNDOF, NPNDOF, i, j
    real(kind=kreal)   :: shift
    real(kind=kreal), allocatable :: f(:), u(:)
    real(kind=kreal), pointer     :: lag(:)

    NNDOF  = hecMAT%N *hecMAT%NDOF
    NPNDOF = hecMAT%NP*hecMAT%NDOF

    allocate(fstrEIG%resid(fstrEIG%nget))
    allocate(f(NPNDOF), u(NPNDOF))
    f = 0.0d0
    u = 0.0d0

    ! the free-free case works on [K] + sigma [M], see lanczos_set_initial_value
    shift = 0.0d0
    if(fstrEIG%is_free) shift = fstrEIG%sigma

    do j = 1, fstrEIG%nget
      do i = 1, NNDOF
        u(i) = fstrEIG%eigvec(i,j)
        f(i) = (fstrEIG%eigval(j) + shift)*fstrEIG%mass(i)*u(i)
      enddo
      lag => fstrEIG%lagrange(:,j)
      fstrEIG%resid(j) = lanczos_contact_residual(hecMESH, hecMAT, hecEBC, u, lag, f)
    enddo

    deallocate(f, u)
  end subroutine fstr_eigen_residual_contact

  subroutine fstr_eigen_output(hecMESH, hecMAT, fstrEIG)
    use m_fstr
    use m_fstr_EIG_lanczos_util
    implicit none
    type(hecmwST_local_mesh) :: hecMESH
    type(hecmwST_matrix)     :: hecMAT
    type(fstr_eigen)         :: fstrEIG

    integer(kind=kint) :: N, NDOF
    integer(kind=kint) :: i, j, k, in, nget
    real(kind=kreal)   :: gm
    real(kind=kreal), allocatable :: r(:)
    real(kind=kreal), pointer     :: mass(:), eigval(:), eigvec(:,:)

    N      = hecMAT%N
    NDOF   = hecMESH%n_dof

    nget   =  fstrEIG%nget
    mass   => fstrEIG%mass
    eigval => fstrEIG%eigval
    eigvec => fstrEIG%eigvec

    allocate(fstrEIG%effmass(NDOF*nget))
    allocate(fstrEIG%partfactor(NDOF*nget))
    allocate(r(NDOF))
    fstrEIG%effmass    = 0.0d0
    fstrEIG%partfactor = 0.0d0

    do i = 1, nget
      r  = 0.0d0
      gm = 0.0d0
      do j = 1, N
        do k = 1, NDOF
          in = NDOF*(j-1) + k
          if(.not. fstrEIG%is_dummy_node(j)) r(k) = r(k) + mass(in)*eigvec(in,i)
          gm   = gm   + mass(in)*eigvec(in,i)*eigvec(in,i)
        enddo
      enddo

      call hecmw_allreduce_R(hecMESH, r, NDOF, hecmw_sum)
      call hecmw_allreduce_R1(hecMESH, gm, hecmw_sum)

      gm = 1.0d0/gm
      do j = 1, NDOF
        in = NDOF*(i-1) + j
        fstrEIG%partfactor(in) = gm*r(j)
        fstrEIG%effmass(in)    = gm*r(j)*r(j)
      enddo
    enddo

    call EGLIST(hecMAT, fstrEIG)

    if(myrank == 0)then
      write(IMSG,*) ''
      write(IMSG,*) '*----------------------------------------------*'
      write(IMSG,*) '*--E I G E N V A L U E  C O N V E R G E N C E--*'
      write(IMSG,*) 'Absolute residual =  |(||Kx - lambda*Mx||)|'
      write(IMSG,*) '   Iter.#   Eigenvalue    Abs. Residual  '
      write(ILOG,*) '   Iter.#   Eigenvalue    Abs. Residual  '
      write(IMSG,*) '   *-----*  *---------*  *--------------*'
    endif

    do j = 1, fstrEIG%nget
      if(myrank == 0)then
        write(IMSG,'(2x,i5,2x,1p5e15.6)') j, eigval(j), fstrEIG%resid(j)
        write(ILOG,'(i5,1p5e12.4)') j, eigval(j), fstrEIG%resid(j)
      endif
    enddo

    if(myrank == 0)then
      write(IMSG,*)'*    ---END Eigenvalue listing---     *'
    endif

    deallocate(r)
  end subroutine fstr_eigen_output

  subroutine fstr_eigen_make_result_step(hecMESH, fstrEIG, fstrRESULT, istep)
    use m_fstr
    use m_hecmw2fstr_mesh_conv
    use hecmw_util
    implicit none
    type(hecmwST_local_mesh)  :: hecMESH
    type(fstr_eigen)          :: fstrEIG
    type(hecmwST_result_data) :: fstrRESULT
    integer(kind=kint) :: istep, i

    integer(kind=kint) :: NP, NDOF, NPNDOF
    real(kind=kreal), pointer :: eigvec(:,:)
    real(kind=kreal), allocatable :: X(:)

    NP     = hecMESH%n_node
    NDOF   = hecMESH%n_dof
    NPNDOF = NP * NDOF

    eigvec => fstrEIG%eigvec
    allocate(X(NPNDOF))
    X = 0.0d0

    do i=1,NPNDOF
      X(i) = eigvec(i,istep)
    enddo
    call hecmw_update_R(hecMESH, X, NP, NDOF)

    fstrRESULT%ng_component = 1
    fstrRESULT%ne_component = 0
    allocate(fstrRESULT%ng_dof(1))
    allocate(fstrRESULT%global_label(1))
    allocate(fstrRESULT%global_val_item(1))
    fstrRESULT%ng_dof(1) = 1
    fstrRESULT%global_label(1) = 'EIGENVALUE'
    fstrRESULT%global_val_item(1) = fstrEIG%eigval(istep)

    if( NDOF == 6 ) then
      fstrRESULT%nn_component = 2
      allocate(fstrRESULT%nn_dof(2))
      allocate(fstrRESULT%node_label(2))
      allocate(fstrRESULT%node_val_item(6*NP))
      fstrRESULT%nn_dof(1) = 3
      fstrRESULT%nn_dof(2) = 3
      fstrRESULT%node_label(1) = 'DISPLACEMENT'
      fstrRESULT%node_label(2) = 'ROTATION'
      do i = 1, NP
        fstrRESULT%node_val_item((i-1)*6+1:(i-1)*6+3) = X((i-1)*NDOF+1:(i-1)*NDOF+3)
        fstrRESULT%node_val_item((i-1)*6+4:(i-1)*6+6) = X((i-1)*NDOF+4:(i-1)*NDOF+6)
      enddo
    else
      fstrRESULT%nn_component = 1
      allocate(fstrRESULT%nn_dof(1))
      allocate(fstrRESULT%node_label(1))
      allocate(fstrRESULT%node_val_item(NDOF*NP))
      fstrRESULT%nn_dof(1) = NDOF
      fstrRESULT%node_label(1) = 'DISPLACEMENT'
      fstrRESULT%node_val_item = X
    endif

    deallocate(X)
  end subroutine

  subroutine fstr_eigen_output_visual(hecMESH, fstrEIG, fstrRESULT)
    use m_fstr
    use m_hecmw2fstr_mesh_conv
    use hecmw_util
    implicit none
    type(hecmwST_local_mesh)  :: hecMESH
    type(fstr_eigen)          :: fstrEIG
    type(hecmwST_result_data) :: fstrRESULT
    integer(kind=kint) :: istep, nget
    nget = fstrEIG%nget
    do istep = 1, nget
      call hecmw_nullify_result_data(fstrRESULT)
      call fstr_eigen_make_result_step(hecMESH, fstrEIG, fstrRESULT, istep)
      call fstr2hecmw_mesh_conv(hecMESH)
      call hecmw_visualize_init
      call hecmw_visualize( hecMESH, fstrRESULT, istep )
      call hecmw_visualize_finalize
      call hecmw2fstr_mesh_conv(hecMESH)
      call hecmw_result_free(fstrRESULT)
    end do
  end subroutine

  subroutine fstr_eigen_output_result(hecMESH, fstrEIG)
    use m_fstr
    use m_hecmw2fstr_mesh_conv
    use hecmw_util
    implicit none
    type(hecmwST_local_mesh)  :: hecMESH
    type(fstr_eigen)          :: fstrEIG

    integer(kind=kint) :: NP, NDOF, NPNDOF, istep, nget, i
    character(len=HECMW_HEADER_LEN) :: header
    character(len=HECMW_MSG_LEN)    :: comment
    character(len=HECMW_NAME_LEN)   :: label
    character(len=HECMW_NAME_LEN)   :: nameID

    real(kind=kreal), pointer :: eigvec(:,:)
    real(kind=kreal), allocatable :: X(:), egval(:)
    real(kind=kreal), allocatable :: disp3(:), rot3(:)

    nget   = fstrEIG%nget
    NP     = hecMESH%n_node
    NDOF   = hecMESH%n_dof
    NPNDOF = NP * NDOF

    eigvec => fstrEIG%eigvec
    allocate(X(NPNDOF))
    X = 0.0d0
    allocate(egval(1))

    do istep = 1, nget
      egval(1) = fstrEIG%eigval(istep)
      do i=1,NPNDOF
        X(i) = eigvec(i,istep)
      enddo
      call hecmw_update_R(hecMESH, X, NP, NDOF)

      header = "*fstrresult"
      comment = "eigen_result"
      call hecmw_result_init(hecMESH,istep,header,comment)
      label = "EIGENVALUE"
      call hecmw_result_add(HECMW_RESULT_DTYPE_GLOBAL,1,label,egval)
      if( NDOF == 6 ) then
        allocate(disp3(NP*3))
        allocate(rot3(NP*3))
        disp3 = 0.0d0
        rot3  = 0.0d0
        do i = 1, NP
          disp3((i-1)*3+1:(i-1)*3+3) = X((i-1)*NDOF+1:(i-1)*NDOF+3)
          rot3 ((i-1)*3+1:(i-1)*3+3) = X((i-1)*NDOF+4:(i-1)*NDOF+6)
        enddo
        label = "DISPLACEMENT"
        call hecmw_result_add(HECMW_RESULT_DTYPE_NODE,3,label,disp3)
        label = "ROTATION"
        call hecmw_result_add(HECMW_RESULT_DTYPE_NODE,3,label,rot3)
        deallocate(disp3)
        deallocate(rot3)
      else
        label = "DISPLACEMENT"
        call hecmw_result_add(HECMW_RESULT_DTYPE_NODE,NDOF,label,X)
      endif
      nameID = "fstrRES"
      call hecmw_result_write_by_name(nameID)
      call hecmw_result_finalize
    end do
    deallocate(egval)
    deallocate(X)
  end subroutine

  !> Output eigenvalues and vectors
  subroutine EGLIST(hecMAT, fstrEIG)
    use m_fstr
    use hecmw_util
    use m_fstr_EIG_lanczos_util
    implicit none
    type(hecmwST_matrix)     :: hecMAT
    type(fstr_eigen)         :: fstrEIG

    integer(kind=kint) :: NDOF
    integer(kind=kint) :: i, j, in, iter ,nget
    real(kind=kreal)   :: pi, angle, freq, pf(3), em(3)
    real(kind=kreal), pointer :: eigval(:)

    NDOF = hecMAT%NDOF
    nget = fstrEIG%nget
    iter = fstrEIG%iter
    PI   = 4.0d0 * datan(1.0d0)
    eigval => fstrEIG%eigval

    if(myrank == 0)then
      write(ILOG,*)""
      write(ILOG,"(a)")"********************************"
      write(ILOG,"(a)")"*RESULT OF EIGEN VALUE ANALYSIS*"
      write(ILOG,"(a)")"********************************"
      write(ILOG,"(a)")""
      write(ILOG,"(a,i8)")"NUMBER OF ITERATIONS = ",iter
      write(ILOG,"(a,1pe12.4)")"TOTAL MASS = ",fstrEIG%totalmass
      write(ILOG,"(a)")""
      write(ILOG,"(3a)")"                   ANGLE       FREQUENCY   ",&
        "PARTICIPATION FACTOR                EFFECTIVE MASS"
      write(ILOG,"(3a)")"  NO.  EIGENVALUE  FREQUENCY   (HZ)        ",&
        "X           Y           Z           X           Y           Z"
      write(ILOG,"(3a)")"  ---  ----------  ----------  ----------  ",&
        "----------  ----------  ----------  ----------  ----------  ----------"
      write(*,*)""
      write(*,"(a)")"#----------------------------------#"
      write(*,"(a)")"#  RESULT OF EIGEN VALUE ANALYSIS  #"
      write(*,"(a)")"#----------------------------------#"
      write(*,"(a)")""
      write(*,"(a,i8)")"### NUMBER OF ITERATIONS = ",iter
      write(*,"(a,1pe12.4)")"### TOTAL MASS = ",fstrEIG%totalmass
      write(*,"(a)")""
      write(*,"(3a)")"       PERIOD     FREQUENCY  ",&
        "PARTICIPATION FACTOR             EFFECTIVE MASS"
      write(*,"(3a)")"  NO.  [Sec]      [HZ]       ",&
        "X          Y          Z          X          Y          Z"
      write(*,"(3a)")"  ---  ---------  ---------  ",&
        "---------  ---------  ---------  ---------  ---------  ---------"

      in = 0
      do i = 1, nget
        in = in + 1
        if(eigval(i) < 0.0d0) eigval(i) = 0.0d0
        angle = dsqrt(eigval(i))
        freq = angle*0.5d0/PI

        pf = 0.0d0
        em = 0.0d0
        do j = 1, min(NDOF, 3)
          pf(j) = fstrEIG%partfactor(NDOF*(i-1) + j)
          em(j) = fstrEIG%effmass(NDOF*(i-1) + j)
        enddo

        write(ILOG,'(I5,1P9E12.4)') in, eigval(i), angle, freq, pf(1), pf(2), pf(3), em(1), em(2), em(3)
        write(*   ,'(I5,1P8E11.3)') in, 1.0d0/freq, freq, pf(1), pf(2), pf(3), em(1), em(2), em(3)
      enddo
      write(ILOG,*)""
      write(*,*)""
    endif

  end subroutine EGLIST
end module m_fstr_EIG_output


