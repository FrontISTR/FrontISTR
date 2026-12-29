!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
module m_fstr_EIG_lanczos_util

contains

  !> Solve A x = b with the contact and !EMBED, x to hecMAT%X and the Lagrange multipliers to hecMAT%lagmat%X_lagrange
  subroutine lanczos_solve_contact(hecMESH, hecMAT, hecEBC, b)
    use m_fstr
    use hecmw_util
    use hecmw_ebc_defer
    use m_solve_LINEQ_contact
    use mContact
    implicit none
    type(hecmwST_local_mesh) :: hecMESH
    type(hecmwST_matrix)     :: hecMAT
    type(hecmwST_ebc)        :: hecEBC
    real(kind=kreal), intent(in) :: b(:)

    hecMAT%B(1:hecMAT%NP*hecMAT%NDOF) = b(1:hecMAT%NP*hecMAT%NDOF)
    call hecmw_mat_clear_b_external(hecMAT)
    hecMAT%X = 0.0d0
    call solve_LINEQ_contact(hecMESH, hecMAT, hecEBC, 1.0d0, fstr_is_contact_active())
  end subroutine lanczos_solve_contact

  !> Norm of b - K x - Bu lag of the solution x and the Lagrange multipliers lag of lanczos_solve_contact, without the
  !> reactions of the boundary conditions and of !EQUATION
  function lanczos_contact_residual(hecMESH, hecMAT, hecEBC, x, lag, b) result(resid)
    use m_fstr
    use hecmw_util
    use hecmw_ebc_defer
    use hecmw_solver_las
    use m_solve_LINEQ_contact
    implicit none
    type(hecmwST_local_mesh) :: hecMESH
    type(hecmwST_matrix)     :: hecMAT
    type(hecmwST_ebc)        :: hecEBC
    real(kind=kreal), intent(inout)       :: x(:)
    real(kind=kreal), pointer, intent(in) :: lag(:)
    real(kind=kreal), intent(in)          :: b(:)
    real(kind=kreal) :: resid
    integer(kind=kint) :: i, NNDOF
    real(kind=kreal)   :: time
    real(kind=kreal), allocatable :: r(:), t(:)

    NNDOF = hecMAT%N*hecMAT%NDOF
    allocate(r(hecMAT%NP*hecMAT%NDOF), t(hecMAT%NP*hecMAT%NDOF))
    r = 0.0d0
    t = 0.0d0

    call matvec_LINEQ_contact(hecMESH, hecMAT, x, lag, r)
    do i = 1, NNDOF
      r(i) = b(i) - r(i)
    enddo
    ! the reactions of !EQUATION vanish in the reduced space
    time = 0.0d0
    call hecmw_Ttvec(hecMESH, hecMAT%NDOF, r, t, time)
    call hecmw_ebc_project_local(hecEBC, hecMAT%N, t)

    resid = 0.0d0
    do i = 1, NNDOF
      if(hecEBC%mark(i) == 0) resid = resid + t(i)**2
    enddo
    call hecmw_allreduce_R1(hecMESH, resid, hecmw_sum)
    resid = dsqrt(resid)
    deallocate(r, t)
  end function lanczos_contact_residual

  !> Initialize Lanczos iterations
  subroutine lanczos_set_initial_value(hecMESH, hecMAT, fstrEIG, hecEBC, is_contact, eigvec, p, q, beta)
    use m_fstr
    use hecmw_util
    use hecmw_ebc_defer
    implicit none
    type(hecmwST_local_mesh) :: hecMESH
    type(hecmwST_matrix)     :: hecMAT
    type(fstr_eigen)         :: fstrEIG
    type(hecmwST_ebc)        :: hecEBC
    logical, intent(in)      :: is_contact  !< hecMAT has the terms of the contact or !EMBED
    integer(kind=kint) :: N, NP, NDOF, NDOF2, NNDOF, NPNDOF
    integer(kind=kint) :: i, j, nshift
    real(kind=kreal)   :: eigvec(:, :), p(:), beta, chk, sigma
    real(kind=kreal), allocatable :: temp(:)
    real(kind=kreal), pointer     :: q(:), mass(:), filter(:)

    N      = hecMAT%N
    NP     = hecMAT%NP
    NDOF   = hecMESH%n_dof
    NDOF2  = NDOF*NDOF
    NNDOF  = N *NDOF
    NPNDOF = NP*NDOF

    sigma  = fstrEIG%sigma
    mass   => fstrEIG%mass
    filter => fstrEIG%filter

    allocate(temp(NNDOF))
    temp = 0.0d0

    !> shifting
    if(fstrEIG%is_free)then
      nshift = NP
      ! solve_LINEQ_contact adds the rows of the external nodes to those of the owner rank
      if(is_contact) nshift = N
      do i = 1, nshift
        do j = 1, NDOF
          hecMAT%D(NDOF2*(i-1) + (NDOF+1)*(j-1) + 1) = hecMAT%D(NDOF2*(i-1) + (NDOF+1)*(j-1) + 1) + sigma * mass(NDOF*(i-1) + j)
        enddo
      enddo
    endif

    call URAND1(NNDOF, temp, hecMESH%my_rank)

    do i = 1, NNDOF
      temp(i) = temp(i) * filter(i)
    enddo
    call hecmw_ebc_project_local(hecEBC, N, temp)

    !> M-orthogonalization
    do i = 1, NNDOF
      eigvec(i,1) = mass(i) * temp(i)
    enddo

    chk = 0.0d0
    do i = 1, NNDOF
      chk = chk + temp(i) * eigvec(i,1)
    enddo
    call hecmw_allreduce_R1(hecMESH, chk, hecmw_sum)
    beta = dsqrt(chk)

    if(beta == 0.0d0)then
      call hecmw_finalize()
      stop "Self-orthogonal"
    endif

    chk = 1.0d0/beta
    do i = 1, NNDOF
      q(i) = temp(i) * chk
    enddo

    do i = 1, NNDOF
      p(i) = mass(i) * q(i)
    enddo

    ! the random vector does not satisfy the constraints of the contact, while the solutions, of which the other
    ! Lanczos vectors are built, do
    if(is_contact)then
      call lanczos_solve_contact(hecMESH, hecMAT, hecEBC, p)
      if(hecmw_mat_get_flag_diverged(hecMAT) /= kNO) return  ! reported at the first iteration
      do i = 1, NNDOF
        temp(i) = hecMAT%X(i) * filter(i)
      enddo
      call hecmw_ebc_project_local(hecEBC, N, temp)

      chk = 0.0d0
      do i = 1, NNDOF
        chk = chk + mass(i) * temp(i)**2
      enddo
      call hecmw_allreduce_R1(hecMESH, chk, hecmw_sum)
      chk = 1.0d0/dsqrt(chk)
      do i = 1, NNDOF
        q(i) = temp(i) * chk
        p(i) = mass(i) * q(i)
      enddo
    endif
  end subroutine lanczos_set_initial_value

  !> Sort eigenvalues
  subroutine EVSORT(EIG, NEW, NEIG)
    use hecmw
    implicit none
    integer(kind=kint) :: i, j, n, ip, minloc, NEIG, IBAF, NEW(NEIG)
    real(kind=kreal) :: EMIN, EIG(NEIG)

    do i = 1, NEIG
      NEW(i) = i
    enddo

    n = NEIG-1
    do i = 1, n
      minloc = i
      EMIN = dabs(EIG(NEW(I)))
      IP = I+1
      do J=IP,NEIG
        if(dabs(EIG(NEW(J))).LT.EMIN)then
          minloc = J
          EMIN = dabs(EIG(NEW(J)))
        endif
      enddo
      IBAF = NEW(I)
      NEW(I) = NEW(minloc)
      NEW(minloc) = IBAF
    enddo
  end subroutine EVSORT

  subroutine URAND1(N, X, SHIFT)
    use hecmw
    implicit none
    real(kind=kreal) :: X(N), INVM
    integer(kind=kint), parameter :: MM = 1664501
    integer(kind=kint), parameter :: LAMBDA = 1229
    integer(kind=kint), parameter :: MU = 351750
    integer(kind=kint) :: i, N, IR, SHIFT

    IR = 0
    INVM = 1.0D0 / MM
    do I = 1, SHIFT
      IR = mod( LAMBDA * IR + MU, MM)
    enddo
    do I = SHIFT+1, SHIFT+N
      IR = mod( LAMBDA * IR + MU, MM)
      X(I-SHIFT) = INVM * IR
    enddo
  end subroutine URAND1

end module m_fstr_EIG_lanczos_util

