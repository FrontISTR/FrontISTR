!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> \brief  Lanczos iteration calculation
module m_fstr_EIG_lanczos
contains

  !> SOLVE EIGENVALUE PROBLEM
  subroutine fstr_solve_lanczos(hecMESH, hecMAT, fstrSOLID, fstrEIG, hecEBC, is_contact)
    use m_fstr
    use hecmw_util
    use m_eigen_lib
    use m_fstr_EIG_lanczos_util
    use m_fstr_EIG_tridiag
    use hecmw_ebc_defer
    use hecmw_solver_las

    implicit none

    type(hecmwST_local_mesh) :: hecMESH
    type(hecmwST_matrix)     :: hecMAT
    type(fstr_solid)         :: fstrSOLID
    type(fstr_eigen)         :: fstrEIG
    type(hecmwST_ebc)        :: hecEBC
    logical, intent(in)      :: is_contact  !< hecMAT has the terms of the contact or !EMBED (fstr_solve_eigen)
    type(fstr_tri_diag)      :: Tri
    type(fstr_eigen_vec), pointer :: Q(:)
    integer(kind=kint) :: N, NP, NDOF, NNDOF, NPNDOF
    integer(kind=kint) :: iter, maxiter
    integer(kind=kint) :: i, j, in, jn, ik
    integer(kind=kint) :: ig, ig0, is0, ie0
    integer(kind=kint) :: nconst, nlag
    real(kind=kreal)   :: t1, t2
    real(kind=kreal)   :: alpha, beta, beta0, resid
    real(kind=kreal), allocatable :: s(:), t(:), p(:)
    real(kind=kreal), allocatable :: lag(:,:)  ! Lagrange multipliers of the solution of each iteration
    integer(kind=kint), allocatable :: mark(:)
    character(len=HECMW_MSG_LEN) :: msg(2), place
    logical :: is_converge, unusable
    ! a linear solution whose relative residual reaches this carries an error of about one percent, and
    ! the eigenvalues computed from it inherit that error; falling short of the tolerance by less than
    ! this is common and leaves the eigenvalues usable
    real(kind=kreal), parameter :: RESID_UNUSABLE = 1.0d-2

    N      = hecMAT%N
    NP     = hecMAT%NP
    NDOF   = hecMESH%n_dof
    NNDOF  = N *NDOF
    NPNDOF = NP*NDOF

    allocate(fstrEIG%filter(NPNDOF))
    fstrEIG%filter = 1.0d0
    !fstrEIG%sigma = 0.01d0

    jn = 0
    do i = 1, NPNDOF
      if(hecEBC%mark(i) == 0) cycle
      jn = jn + 1
      fstrEIG%filter(i) = 0.0d0
    enddo
    jn = jn + hecmw_ebc_count_local(hecEBC, NP)

    nconst = 0
    nlag   = 0
    if(is_contact)then
      ! solve_LINEQ_contact gives the solution at the slave dofs of !EQUATION too, so they are not filtered
      allocate(mark(NPNDOF))
      call hecmw_mpc_mark_slave(hecMESH, hecMAT, mark)
      nlag   = hecMAT%lagmat%num_lagrange
      nconst = count(mark(1:NNDOF) == 1) + nlag
      deallocate(mark)
    else if(hecmw_mat_get_mpc_method(hecMAT) == 3)then
      allocate(mark(NPNDOF))
      call hecmw_mpc_mark_slave(hecMESH, hecMAT, mark)
      do i = 1, NPNDOF
        if(mark(i) == 1) fstrEIG%filter(i) = 0.0d0
      enddo
      deallocate(mark)
    endif

    do ig0 = 1, fstrSOLID%SPRING_ngrp_tot
      if( fstrSOLID%SPRING_ngrp_DOF(ig0) > NDOF ) cycle
      ig = fstrSOLID%SPRING_ngrp_ID(ig0)
      iS0 = hecMESH%node_group%grp_index(ig-1) + 1
      iE0 = hecMESH%node_group%grp_index(ig  )
      do ik = iS0, iE0
        jn = jn + 1
      enddo
    enddo

    call hecmw_allreduce_I1(hecMESH, jn, hecmw_sum)
    if(jn == 0)then
      fstrEIG%is_free = .true.
      if(myrank == 0)then
        write(*,"(a,1pe12.4)") '** free modal analysis: shift factor =', fstrEIG%sigma
      endif
    endif

    call hecmw_update_R(hecMESH, fstrEIG%filter, NP, NDOF)

    in = 0
    do i = 1, NNDOF
      if(fstrEIG%filter(i) == 1.0d0) in = in + 1
    enddo
    in = in - hecmw_ebc_count_local(hecEBC, N) - nconst
    call hecmw_allreduce_I1(hecMESH, in, hecmw_sum)

    fstrEIG%maxiter = fstrEIG%maxiter + 1
    if(in < fstrEIG%maxiter)then
      if(myrank == 0)then
        write(IMSG,*) '** changed maxiter to system matrix size.'
      endif
      fstrEIG%maxiter = in + 1
    endif

    if(in < fstrEIG%nget)then
      fstrEIG%nget = in
    endif

    maxiter   = fstrEIG%maxiter

    allocate(Q(0:maxiter))
    allocate(Q(0)%q(NPNDOF))
    allocate(Q(1)%q(NPNDOF))
    allocate(fstrEIG%eigval(maxiter))
    allocate(fstrEIG%eigvec(NPNDOF, maxiter))
    allocate(Tri%alpha(maxiter))
    allocate(Tri%beta(maxiter))
    allocate(t(NPNDOF))
    allocate(s(NPNDOF))
    allocate(p(NPNDOF))
    allocate(lag(nlag, maxiter))

    fstrEIG%eigval = 0.0d0
    fstrEIG%eigvec = 0.0d0
    t      = 0.0d0
    p      = 0.0d0
    s      = 0.0d0
    Q(0)%q = 0.0d0
    Q(1)%q = 0.0d0
    Tri%alpha = 0.0d0
    Tri%beta  = 0.0d0
    hecMAT%X  = 0.0d0

    call lanczos_set_initial_value(hecMESH, hecMAT, fstrEIG, hecEBC, is_contact, fstrEIG%eigvec, p, Q(1)%q, Tri%beta(1))

    hecMAT%Iarray(98) = 1 !Assembly complete
    hecMAT%Iarray(97) = 1 !Need numerical factorization

    if(myrank == 0)then
      write(IMSG,*)
      write(IMSG,*) ' *****   STAGE Begin Lanczos loop     **'
    endif

    do iter = 1, maxiter-1
      !> q = A^{-1} p
      if(is_contact)then
        call lanczos_solve_contact(hecMESH, hecMAT, hecEBC, p)
        if(nlag > 0) lag(:,iter) = hecMAT%lagmat%X_lagrange(1:nlag)
      else
        do i = 1, NPNDOF
          hecMAT%B(i) = p(i)
        enddo

        call solve_LINEQ(hecMESH, hecMAT)
      endif

      ! the Lanczos vectors are built from this solution, so a solver that fell short of its tolerance is
      ! tolerated only while the solution stays usable
      if(hecmw_mat_get_flag_diverged(hecMAT) /= kNO .or. hecmw_mat_get_flag_converged(hecMAT) == kNO)then
        if(is_contact)then
          t1 = 0.0d0
          do i = 1, NNDOF
            t1 = t1 + p(i)**2
          enddo
          call hecmw_allreduce_R1(hecMESH, t1, hecmw_sum)
          resid = lanczos_contact_residual(hecMESH, hecMAT, hecEBC, hecMAT%X, hecMAT%lagmat%X_lagrange, p)/dsqrt(t1)
        else
          resid = hecmw_rel_resid_L2(hecMESH, hecMAT)
        endif
        unusable = (resid >= RESID_UNUSABLE .or. resid /= resid)  ! the second test catches NaN
        write(place,'(a,i0,a,1pe12.5)') ' at Lanczos iteration ', iter, '; relative residual =', resid
        if(.not. unusable)then
          msg(1) = '### WARNING: the linear solver did not converge'//trim(place)
          msg(2) = '   the eigenvalues may carry an error of a comparable order'
        else if(hecmw_mat_get_solver_type(hecMAT) == 1 .and. hecmw_mat_get_flag_diverged(hecMAT) == kNO)then
          msg(1) = '### ERROR: the linear solver did not converge'//trim(place)
          msg(2) = '   the eigenvalues cannot be computed from it; loosen the residual tolerance given in !SOLVER'
        else  ! a looser tolerance helps neither a direct solver nor a breakdown
          msg(1) = '### ERROR: the linear solver failed'//trim(place)
          msg(2) = '   the eigenvalues cannot be computed'
        endif
        if(myrank == 0)then
          write(*,'(a/a)')    trim(msg(1)), trim(msg(2))
          write(ILOG,'(a/a)') trim(msg(1)), trim(msg(2))
        endif
        if(unusable) call fstr_abort( HECMW_EXIT_NOCONV )
      endif

      allocate(Q(iter+1)%q(NPNDOF))

      do i = 1, NPNDOF
        t(i) = hecMAT%X(i) * fstrEIG%filter(i)
      enddo
      ! p has components along the constrained local axes where the lumped mass of the node differs
      ! among its directions, as after the MPC elimination
      call hecmw_ebc_project_local(hecEBC, NP, t)

      !> t = t - beta * q_{i-1}
      !> alpha = p * t
      do i = 1, NPNDOF
        t(i) = t(i) - Tri%beta(iter) * Q(iter-1)%q(i)
      enddo

      alpha = 0.0d0
      do i = 1, NNDOF
        alpha = alpha + p(i) * t(i)
      enddo
      call hecmw_allreduce_R1(hecMESH, alpha, hecmw_sum)
      Tri%alpha(iter) = alpha

      !> t = t - alpha * q_i
      do i = 1, NPNDOF
        t(i) = t(i) - Tri%alpha(iter) * Q(iter)%q(i)
      enddo

      !> re-orthogonalization
      s = 0.0d0

      do i = 1, NPNDOF
        s(i) = fstrEIG%mass(i) * t(i)
      enddo

      do j = 0, iter
        t1 = 0.0d0
        do i = 1, NNDOF
          t1 = t1 + Q(j)%q(i) * s(i)
        enddo
        call hecmw_allreduce_R1(hecMESH, t1, hecmw_sum)
        do i = 1, NPNDOF
          t(i) = t(i) - t1 * Q(j)%q(i)
        enddo
      enddo
      ! projected again: the subtractions cancel most of t, and the rounding left out of the
      ! projection would become large in the new Lanczos vector
      call hecmw_ebc_project_local(hecEBC, NP, t)

      !> beta = || {t}^t [M] {t} ||_2
      do i = 1, NPNDOF
        s(i) = fstrEIG%mass(i) * t(i)
      enddo

      beta = 0.0d0
      do i = 1, NNDOF
        beta = beta + s(i) * t(i)
      enddo
      call hecmw_allreduce_R1(hecMESH, beta, hecmw_sum)
      Tri%beta(iter+1) = dsqrt(beta)

      !> p = s / beta
      !> q = t / beta
      beta = 1.0d0/Tri%beta(iter+1)
      do i = 1, NPNDOF
        p(i)           = s(i) * beta
        Q(iter+1)%q(i) = t(i) * beta
      enddo

      fstrEIG%iter = iter
      if(iter == 1) beta0 = Tri%beta(iter+1)

      call tridiag(hecMESH, hecMAT, fstrEIG, Q, Tri, iter, is_converge)

      if(is_converge) exit
    enddo

    ! The modes are sums of the Lanczos vectors, and so are their Lagrange multipliers. The solutions above are of the
    ! right-hand sides [M]{q}, which are 1/(eigenvalue + shift) times the ones of the modes.
    if(is_contact)then
      allocate(fstrEIG%lagrange(nlag, fstrEIG%nget))
      fstrEIG%lagrange = 0.0d0
      do j = 1, fstrEIG%nget
        do i = 1, fstrEIG%iter
          t1 = 0.0d0
          do in = 1, NNDOF
            t1 = t1 + Q(i)%q(in) * fstrEIG%mass(in) * fstrEIG%eigvec(in,j)
          enddo
          call hecmw_allreduce_R1(hecMESH, t1, hecmw_sum)
          fstrEIG%lagrange(:,j) = fstrEIG%lagrange(:,j) + t1 * lag(:,i)
        enddo
        t1 = fstrEIG%eigval(j)
        if(fstrEIG%is_free) t1 = t1 + fstrEIG%sigma
        fstrEIG%lagrange(:,j) = t1 * fstrEIG%lagrange(:,j)
      enddo
    endif

    do i = 0, iter
      if(associated(Q(i)%q)) deallocate(Q(i)%q)
    enddo
    deallocate(Tri%alpha)
    deallocate(Tri%beta)
    deallocate(t)
    deallocate(s)
    deallocate(p)
    deallocate(lag)

    t2 = hecmw_Wtime()

    if(myrank == 0)then
      write(IMSG,*)
      write(IMSG,*) ' *     STAGE Output and postprocessing    **'
      write(idbg,'(a,f10.2)') 'Lanczos loop (sec) :', T2 - T1
    endif

  end subroutine fstr_solve_lanczos

end module m_fstr_EIG_lanczos
