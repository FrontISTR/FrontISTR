!-------------------------------------------------------------------------------
! Copyright (c) 2026 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> \brief Essential boundary conditions kept as per-DOF marks and values so that
!> they can be imposed on the matrix after the MPC processing

module hecmw_ebc_defer
  use hecmw_util
  use m_hecmw_comm_f
  implicit none

  private
  public :: hecmwST_ebc
  public :: hecmw_ebc_init
  public :: hecmw_ebc_set
  public :: hecmw_ebc_set_local
  public :: hecmw_ebc_apply
  public :: hecmw_ebc_extend
  public :: hecmw_ebc_convert_slave
  public :: hecmw_ebc_project_local
  public :: hecmw_ebc_prescribe_local
  public :: hecmw_ebc_count_local
  public :: hecmw_ebc_finalize

  type hecmwST_ebc
    integer(kind=kint) :: ndof = 0
    integer(kind=kint), pointer :: mark(:) => null()
    real(kind=kreal), pointer :: val(:) => null()
    !> conditions in local axes, three DOFs per node: mark and value of local axis k of
    !> node i at 3*(i-1)+k, and the axis in global components at lrot(9*(i-1)+3*(k-1)+1:)
    integer(kind=kint), pointer :: lmark(:) => null()
    real(kind=kreal), pointer :: lval(:) => null()
    real(kind=kreal), pointer :: lrot(:) => null()
  end type hecmwST_ebc

contains

  !C
  !C***
  !C*** hecmw_ebc_init
  !C***
  !C
  subroutine hecmw_ebc_init(hecMAT, hecEBC)
    implicit none
    type (hecmwST_matrix), intent(in) :: hecMAT
    type (hecmwST_ebc), intent(inout) :: hecEBC
    integer(kind=kint) :: npndof

    call hecmw_ebc_finalize(hecEBC)
    hecEBC%ndof = hecMAT%NDOF
    npndof = hecMAT%NP * hecMAT%NDOF
    allocate(hecEBC%mark(npndof))
    allocate(hecEBC%val(npndof))
    hecEBC%mark(:) = 0
    hecEBC%val(:) = 0.d0
  end subroutine hecmw_ebc_init

  !C
  !C***
  !C*** hecmw_ebc_set
  !C***
  !C
  subroutine hecmw_ebc_set(hecEBC, inode, idof, val)
    implicit none
    type (hecmwST_ebc), intent(inout) :: hecEBC
    integer(kind=kint), intent(in) :: inode, idof
    real(kind=kreal), intent(in) :: val
    integer(kind=kint) :: k

    if (idof > hecEBC%ndof) return
    k = hecEBC%ndof * (inode - 1) + idof
    if (hecEBC%mark(k) /= 0 .and. hecEBC%val(k) /= val) then
      write(*,'(a,i0,a,i0,a,i0,a,2(1pe14.6))') 'WARNING: rank ', hecmw_comm_get_rank(), &
          ': boundary value of local node ', inode, ' dof ', idof, ' overwritten:', hecEBC%val(k), val
    endif
    hecEBC%mark(k) = 1
    hecEBC%val(k) = val
  end subroutine hecmw_ebc_set

  !C
  !C***
  !C*** hecmw_ebc_set_local
  !C***
  !C
  !> Condition on the displacement of the node along its local axis idof. rot(k,:) is
  !> local axis k of the node in global components, the three rows orthonormal.
  subroutine hecmw_ebc_set_local(hecEBC, inode, idof, val, rot)
    implicit none
    type (hecmwST_ebc), intent(inout) :: hecEBC
    integer(kind=kint), intent(in) :: inode, idof
    real(kind=kreal), intent(in) :: val
    real(kind=kreal), intent(in) :: rot(3,3)
    integer(kind=kint) :: k, nnode, ia, ib

    if (idof > hecEBC%ndof) return
    if (.not. associated(hecEBC%lmark)) then
      nnode = size(hecEBC%mark) / hecEBC%ndof
      allocate(hecEBC%lmark(3*nnode))
      allocate(hecEBC%lval(3*nnode))
      allocate(hecEBC%lrot(9*nnode))
      hecEBC%lmark(:) = 0
      hecEBC%lval(:) = 0.d0
      hecEBC%lrot(:) = 0.d0
    endif
    k = 3 * (inode - 1) + idof
    if (hecEBC%lmark(k) /= 0 .and. hecEBC%lval(k) /= val) then
      write(*,'(a,i0,a,i0,a,i0,a,2(1pe14.6))') 'WARNING: rank ', hecmw_comm_get_rank(), &
          ': boundary value of local node ', inode, ' local dof ', idof, ' overwritten:', hecEBC%lval(k), val
    endif
    hecEBC%lmark(k) = 1
    hecEBC%lval(k) = val
    do ia = 1, 3
      do ib = 1, 3
        hecEBC%lrot(9*(inode-1)+3*(ia-1)+ib) = rot(ia,ib)
      enddo
    enddo
  end subroutine hecmw_ebc_set_local

  !C
  !C***
  !C*** hecmw_ebc_apply
  !C***
  !C
  subroutine hecmw_ebc_apply(hecMESH, hecMAT, hecEBC)
    implicit none
    type (hecmwST_local_mesh), intent(in) :: hecMESH
    type (hecmwST_matrix), intent(inout) :: hecMAT
    type (hecmwST_ebc), intent(inout) :: hecEBC
    integer(kind=kint) :: is_local

    call hecmw_ebc_extend(hecMESH, hecMAT, hecEBC)
    call hecmw_ebc_convert_slave(hecMESH, hecMAT, hecEBC)
    call hecmw_ebc_impose(hecMAT, hecEBC, 1.d0)

    is_local = 0
    if (associated(hecEBC%lmark)) is_local = 1
    call hecmw_allreduce_I1(hecMESH, is_local, hecmw_max)
    if (is_local /= 0) then
      call hecmw_ebc_extend_local(hecMESH, hecMAT, hecEBC)
      call hecmw_ebc_check_local(hecMESH, hecMAT, hecEBC)
      call hecmw_ebc_impose_local(hecMAT, hecEBC, 1.d0)
    endif
  end subroutine hecmw_ebc_apply

  !C
  !C***
  !C*** hecmw_ebc_extend
  !C***
  !C
  !> The matrix may have more nodes than the mesh the marks were set on (the MPC
  !> reduction imports external nodes), and a mark may be set only on a rank that
  !> does not own the node, so the marks are summed onto the owner and distributed
  !> back instead of just being updated from the owner.
  subroutine hecmw_ebc_extend(hecMESH, hecMAT, hecEBC)
    implicit none
    type (hecmwST_local_mesh), intent(in) :: hecMESH
    type (hecmwST_matrix), intent(in) :: hecMAT
    type (hecmwST_ebc), intent(inout) :: hecEBC
    integer(kind=kint), pointer :: mark(:)
    real(kind=kreal), pointer :: val(:)
    integer(kind=kint) :: ndof, npndof, npndof_old, i

    ndof = hecMAT%NDOF
    npndof = hecMAT%NP * ndof
    npndof_old = size(hecEBC%mark)

    if (npndof > npndof_old) then
      allocate(mark(npndof))
      allocate(val(npndof))
      mark(:) = 0
      val(:) = 0.d0
      do i = 1, npndof_old
        mark(i) = hecEBC%mark(i)
        val(i) = hecEBC%val(i)
      enddo
      deallocate(hecEBC%mark)
      deallocate(hecEBC%val)
      hecEBC%mark => mark
      hecEBC%val => val
    endif

    call hecmw_assemble_I(hecMESH, hecEBC%mark, hecMAT%NP, ndof)
    call hecmw_assemble_R(hecMESH, hecEBC%val, hecMAT%NP, ndof)
    call hecmw_update_I(hecMESH, hecEBC%mark, hecMAT%NP, ndof)
    call hecmw_update_R(hecMESH, hecEBC%val, hecMAT%NP, ndof)

    do i = 1, npndof
      if (hecEBC%mark(i) == 0) cycle
      hecEBC%val(i) = hecEBC%val(i) / hecEBC%mark(i)
      hecEBC%mark(i) = 1
    enddo
  end subroutine hecmw_ebc_extend

  !C
  !C***
  !C*** hecmw_ebc_convert_slave
  !C***
  !C
  !> A condition on the slave DOF of a single-master constraint a_s u_s + a_m u_m = c
  !> is imposed as u_m = (c - a_s u_s) / a_m, since the slave DOF is eliminated.
  !> A constraint without a master, a_s u_s = c, already gives the displacement.
  !> The change is summed onto the owner rank because the constraint is held only
  !> by the ranks that have all of its nodes.
  !>
  !> A constraint with several masters is not supported yet: the condition on its slave
  !> becomes a constraint among the masters, which has to be eliminated in turn. Imposing
  !> it on the slave with the penalty method gives wrong reactions, since the force of
  !> a constraint is found from the residual of its slave (fstr_Update_NDForce_MPC).
  !> The slave may be in no first term of the input, because the mesh reader rewrites
  !> chained constraints. The error is to be removed when such a condition is supported.
  subroutine hecmw_ebc_convert_slave(hecMESH, hecMAT, hecEBC)
    implicit none
    type (hecmwST_local_mesh), intent(in) :: hecMESH
    type (hecmwST_matrix), intent(in) :: hecMAT
    type (hecmwST_ebc), intent(inout) :: hecEBC
    integer(kind=kint), allocatable :: dmark(:)
    real(kind=kreal), allocatable :: dval(:)
    integer(kind=kint) :: ndof, npndof, i, j, k, km, ks, kk, nchange
    real(kind=kreal) :: um, tol

    ndof = hecMAT%NDOF
    npndof = hecMAT%NP * ndof
    allocate(dmark(npndof))
    allocate(dval(npndof))
    dmark(:) = 0
    dval(:) = 0.d0
    nchange = 0

    OUTER: do i = 1, hecMESH%mpc%n_mpc
      do j = hecMESH%mpc%mpc_index(i-1)+1, hecMESH%mpc%mpc_index(i)
        if (hecMESH%mpc%mpc_dof(j) > ndof) cycle OUTER
      enddo
      k = hecMESH%mpc%mpc_index(i-1) + 1
      ks = ndof * (hecMESH%mpc%mpc_item(k) - 1) + hecMESH%mpc%mpc_dof(k)
      if (hecEBC%mark(ks) == 0) cycle
      if (hecMESH%mpc%mpc_index(i) - hecMESH%mpc%mpc_index(i-1) == 1) then
        um = hecMESH%mpc%mpc_const(i) / hecMESH%mpc%mpc_val(k)
        if (abs(hecEBC%val(ks) - um) > 1.d-10 * max(1.d0, abs(um))) then
          write(*,'(a,i0,a,i0,a)') 'ERROR: the boundary condition on node ', &
              hecMESH%global_node_ID(hecMESH%mpc%mpc_item(k)), ' dof ', hecMESH%mpc%mpc_dof(k), &
              ' conflicts with !EQUATION, which determines its displacement'
          call hecmw_abort(hecmw_comm_get_comm())
        endif
        dmark(ks) = -1
        nchange = nchange + 1
        cycle
      endif
      if (hecMESH%mpc%mpc_index(i) - hecMESH%mpc%mpc_index(i-1) /= 2) then
        write(*,'(a,i0,a,i0,a)') 'ERROR: a boundary condition is given to node ', &
            hecMESH%global_node_ID(hecMESH%mpc%mpc_item(k)), ' dof ', hecMESH%mpc%mpc_dof(k), &
            ', the slave of an !EQUATION with more than one master, which is not supported yet'
        write(*,'(a)') ' Write the !EQUATION with a node without boundary conditions in the first term.'
        write(*,'(a)') ' If this node is in no first term, it became the slave when chained !EQUATIONs were rewritten.'// &
            ' When rigid bodies share nodes, add the !EQUATIONs between their reference nodes, with the one without'// &
            ' boundary conditions in the first term'
        call hecmw_abort(hecmw_comm_get_comm())
      endif
      km = k + 1
      kk = ndof * (hecMESH%mpc%mpc_item(km) - 1) + hecMESH%mpc%mpc_dof(km)
      um = (hecMESH%mpc%mpc_const(i) - hecMESH%mpc%mpc_val(k) * hecEBC%val(ks)) / hecMESH%mpc%mpc_val(km)
      tol = 1.d-10 * max(1.d0, abs(um))
      if ((hecEBC%mark(kk) /= 0 .and. abs(hecEBC%val(kk) - um) > tol) .or. &
          (dmark(kk) /= 0 .and. abs(dval(kk) - um) > tol)) then
        write(*,'(a,i0,a,i0,a,i0,a,i0,a)') 'ERROR: the boundary condition on node ', &
            hecMESH%global_node_ID(hecMESH%mpc%mpc_item(k)), ' dof ', hecMESH%mpc%mpc_dof(k), &
            ', the slave of an !EQUATION, conflicts with the one on its master node ', &
            hecMESH%global_node_ID(hecMESH%mpc%mpc_item(km)), ' dof ', hecMESH%mpc%mpc_dof(km), ''
        call hecmw_abort(hecmw_comm_get_comm())
      endif
      if (hecEBC%mark(kk) == 0) then
        dmark(kk) = 1
        dval(kk) = um
      endif
      dmark(ks) = -1
      nchange = nchange + 1
    enddo OUTER

    call hecmw_allreduce_I1(hecMESH, nchange, hecmw_sum)
    if (nchange > 0) then
      call hecmw_assemble_I(hecMESH, dmark, hecMAT%NP, ndof)
      call hecmw_assemble_R(hecMESH, dval, hecMAT%NP, ndof)
      do i = 1, npndof
        if (dmark(i) > 0) then
          hecEBC%mark(i) = 1
          hecEBC%val(i) = dval(i) / dmark(i)
        else if (dmark(i) < 0) then
          hecEBC%mark(i) = 0
          hecEBC%val(i) = 0.d0
        endif
      enddo
      call hecmw_update_I(hecMESH, hecEBC%mark, hecMAT%NP, ndof)
      call hecmw_update_R(hecMESH, hecEBC%val, hecMAT%NP, ndof)
    endif

    deallocate(dmark)
    deallocate(dval)
  end subroutine hecmw_ebc_convert_slave

  !C
  !C***
  !C*** hecmw_ebc_impose
  !C***
  !C
  !> For every marked DOF, the column is moved to the right-hand side, the row and the
  !> column are cleared, and diag and diag times the prescribed value are put on the
  !> diagonal and the right-hand side. The columns are found by sweeping the rows
  !> instead of through the row of the constrained node, whose entries have been moved
  !> to the owner rank when the node is external to the reduced matrix.
  subroutine hecmw_ebc_impose(hecMAT, hecEBC, diag)
    implicit none
    type (hecmwST_matrix), intent(inout) :: hecMAT
    type (hecmwST_ebc), intent(in) :: hecEBC
    real(kind=kreal), intent(in) :: diag
    integer(kind=kint) :: ndof, ndof2, i, j, k, idof, jdof, ir, jc, idx

    ndof = hecMAT%NDOF
    ndof2 = ndof * ndof

    do i = 1, hecMAT%NP
      do idof = 1, ndof
        ir = ndof * (i - 1) + idof
        do jdof = 1, ndof
          jc = ndof * (i - 1) + jdof
          idx = ndof2 * (i - 1) + ndof * (idof - 1) + jdof
          if (hecEBC%mark(ir) /= 0) then
            hecMAT%D(idx) = 0.d0
          else if (hecEBC%mark(jc) /= 0) then
            hecMAT%B(ir) = hecMAT%B(ir) - hecMAT%D(idx) * hecEBC%val(jc)
            hecMAT%D(idx) = 0.d0
          endif
        enddo
      enddo
      do k = hecMAT%indexL(i-1) + 1, hecMAT%indexL(i)
        j = hecMAT%itemL(k)
        do idof = 1, ndof
          ir = ndof * (i - 1) + idof
          do jdof = 1, ndof
            jc = ndof * (j - 1) + jdof
            idx = ndof2 * (k - 1) + ndof * (idof - 1) + jdof
            if (hecEBC%mark(ir) /= 0) then
              hecMAT%AL(idx) = 0.d0
            else if (hecEBC%mark(jc) /= 0) then
              hecMAT%B(ir) = hecMAT%B(ir) - hecMAT%AL(idx) * hecEBC%val(jc)
              hecMAT%AL(idx) = 0.d0
            endif
          enddo
        enddo
      enddo
      do k = hecMAT%indexU(i-1) + 1, hecMAT%indexU(i)
        j = hecMAT%itemU(k)
        do idof = 1, ndof
          ir = ndof * (i - 1) + idof
          do jdof = 1, ndof
            jc = ndof * (j - 1) + jdof
            idx = ndof2 * (k - 1) + ndof * (idof - 1) + jdof
            if (hecEBC%mark(ir) /= 0) then
              hecMAT%AU(idx) = 0.d0
            else if (hecEBC%mark(jc) /= 0) then
              hecMAT%B(ir) = hecMAT%B(ir) - hecMAT%AU(idx) * hecEBC%val(jc)
              hecMAT%AU(idx) = 0.d0
            endif
          enddo
        enddo
      enddo
    enddo

    do i = 1, hecMAT%NP
      do idof = 1, ndof
        ir = ndof * (i - 1) + idof
        if (hecEBC%mark(ir) == 0) cycle
        hecMAT%D(ndof2 * (i - 1) + ndof * (idof - 1) + idof) = diag
        hecMAT%B(ir) = diag * hecEBC%val(ir)
      enddo
    enddo
  end subroutine hecmw_ebc_impose

  !C
  !C***
  !C*** hecmw_ebc_extend_local
  !C***
  !C
  !> Same as hecmw_ebc_extend for the conditions in local axes. A rank that set none
  !> takes part with zeros. The axes of a node set by several ranks are the same and
  !> are summed and divided by the number of those ranks.
  subroutine hecmw_ebc_extend_local(hecMESH, hecMAT, hecEBC)
    implicit none
    type (hecmwST_local_mesh), intent(in) :: hecMESH
    type (hecmwST_matrix), intent(in) :: hecMAT
    type (hecmwST_ebc), intent(inout) :: hecEBC
    integer(kind=kint), pointer :: lmark(:)
    real(kind=kreal), pointer :: lval(:), lrot(:)
    integer(kind=kint), allocatable :: nset(:)
    integer(kind=kint) :: np, np_old, i

    np = hecMAT%NP
    np_old = 0
    if (associated(hecEBC%lmark)) np_old = size(hecEBC%lmark) / 3

    if (np > np_old) then
      allocate(lmark(3*np))
      allocate(lval(3*np))
      allocate(lrot(9*np))
      lmark(:) = 0
      lval(:) = 0.d0
      lrot(:) = 0.d0
      if (np_old > 0) then
        lmark(1:3*np_old) = hecEBC%lmark(:)
        lval(1:3*np_old) = hecEBC%lval(:)
        lrot(1:9*np_old) = hecEBC%lrot(:)
        deallocate(hecEBC%lmark)
        deallocate(hecEBC%lval)
        deallocate(hecEBC%lrot)
      endif
      hecEBC%lmark => lmark
      hecEBC%lval => lval
      hecEBC%lrot => lrot
    endif

    allocate(nset(np))
    do i = 1, np
      nset(i) = 0
      if (any(hecEBC%lmark(3*i-2:3*i) /= 0)) nset(i) = 1
    enddo
    call hecmw_assemble_I(hecMESH, nset, np, 1)
    call hecmw_assemble_R(hecMESH, hecEBC%lrot, np, 9)
    do i = 1, np
      if (nset(i) == 0) cycle
      hecEBC%lrot(9*i-8:9*i) = hecEBC%lrot(9*i-8:9*i) / nset(i)
    enddo
    call hecmw_update_R(hecMESH, hecEBC%lrot, np, 9)
    deallocate(nset)

    call hecmw_assemble_I(hecMESH, hecEBC%lmark, np, 3)
    call hecmw_assemble_R(hecMESH, hecEBC%lval, np, 3)
    call hecmw_update_I(hecMESH, hecEBC%lmark, np, 3)
    call hecmw_update_R(hecMESH, hecEBC%lval, np, 3)

    do i = 1, 3*np
      if (hecEBC%lmark(i) == 0) cycle
      hecEBC%lval(i) = hecEBC%lval(i) / hecEBC%lmark(i)
      hecEBC%lmark(i) = 1
    enddo
  end subroutine hecmw_ebc_extend_local

  !C
  !C***
  !C*** hecmw_ebc_check_local
  !C***
  !C
  !> The projection of a node mixes its three DOFs, so it would break a condition in
  !> global axes on the same node. Remove this error when the two conditions are imposed
  !> together.
  subroutine hecmw_ebc_check_local(hecMESH, hecMAT, hecEBC)
    implicit none
    type (hecmwST_local_mesh), intent(in) :: hecMESH
    type (hecmwST_matrix), intent(in) :: hecMAT
    type (hecmwST_ebc), intent(in) :: hecEBC
    integer(kind=kint) :: i

    do i = 1, hecMAT%NP
      if (all(hecEBC%lmark(3*i-2:3*i) == 0)) cycle
      if (all(hecEBC%mark(3*i-2:3*i) == 0)) cycle
      write(*,'(a,i0,a)') 'ERROR: node ', hecMESH%global_node_ID(i), &
          ' has a boundary condition in global axes, moved from the slave of an !EQUATION,' // &
          ' and one in local axes; this combination is not supported yet'
      call hecmw_abort(hecmw_comm_get_comm())
    enddo
  end subroutine hecmw_ebc_check_local

  !C
  !C***
  !C*** hecmw_ebc_impose_local
  !C***
  !C
  !> Conditions in local axes are imposed with the projection P_i and the prescribed
  !> displacement g_i of each such node (hecmw_ebc_local_projection):
  !> B_i <- P_i (B_i - sum_j K_ij g_j), K_ij <- P_i K_ij P_j, K_ii <- K_ii + d_i (I - P_i)
  !> and B_i <- B_i + d_i g_i. These leave the rows and columns cleared by the global pass
  !> as they are. The constrained directions share the 3x3 block with the free ones, so
  !> d_i = diag |tr K_ii|/3 keeps them at the scale of the stiffness, where a unit
  !> diagonal would be lost in the rounding of the block.
  subroutine hecmw_ebc_impose_local(hecMAT, hecEBC, diag)
    implicit none
    type (hecmwST_matrix), intent(inout) :: hecMAT
    type (hecmwST_ebc), intent(in) :: hecEBC
    real(kind=kreal), intent(in) :: diag
    integer(kind=kint), allocatable :: iloc(:)
    real(kind=kreal), allocatable :: P(:,:,:), g(:,:), d(:)
    real(kind=kreal) :: eye
    integer(kind=kint) :: np, nloc, i, k, li, lj, ia, ib

    np = hecMAT%NP
    allocate(iloc(np))
    nloc = 0
    do i = 1, np
      iloc(i) = 0
      if (all(hecEBC%lmark(3*i-2:3*i) == 0)) cycle
      nloc = nloc + 1
      iloc(i) = nloc
    enddo
    allocate(P(3,3,nloc))
    allocate(g(3,nloc))
    allocate(d(nloc))
    do i = 1, np
      li = iloc(i)
      if (li == 0) cycle
      call hecmw_ebc_local_projection(hecEBC, i, P(:,:,li), g(:,li))
      d(li) = abs(hecMAT%D(9*i-8) + hecMAT%D(9*i-4) + hecMAT%D(9*i)) / 3.d0
      if (d(li) == 0.d0) d(li) = 1.d0
      d(li) = diag * d(li)
    enddo

    do i = 1, np
      li = iloc(i)
      if (li > 0) call hecmw_ebc_project_block(hecMAT%D(9*i-8:9*i), hecMAT%B(3*i-2:3*i), li, li, P, g)
      do k = hecMAT%indexL(i-1) + 1, hecMAT%indexL(i)
        lj = iloc(hecMAT%itemL(k))
        if (li > 0 .or. lj > 0) &
            call hecmw_ebc_project_block(hecMAT%AL(9*k-8:9*k), hecMAT%B(3*i-2:3*i), li, lj, P, g)
      enddo
      do k = hecMAT%indexU(i-1) + 1, hecMAT%indexU(i)
        lj = iloc(hecMAT%itemU(k))
        if (li > 0 .or. lj > 0) &
            call hecmw_ebc_project_block(hecMAT%AU(9*k-8:9*k), hecMAT%B(3*i-2:3*i), li, lj, P, g)
      enddo
      if (li > 0) hecMAT%B(3*i-2:3*i) = matmul(P(:,:,li), hecMAT%B(3*i-2:3*i))
    enddo

    do i = 1, np
      li = iloc(i)
      if (li == 0) cycle
      do ia = 1, 3
        do ib = 1, 3
          eye = 0.d0
          if (ia == ib) eye = 1.d0
          hecMAT%D(9*(i-1)+3*(ia-1)+ib) = hecMAT%D(9*(i-1)+3*(ia-1)+ib) + d(li) * (eye - P(ia,ib,li))
        enddo
      enddo
      hecMAT%B(3*i-2:3*i) = hecMAT%B(3*i-2:3*i) + d(li) * g(:,li)
    enddo

    deallocate(iloc)
    deallocate(P)
    deallocate(g)
    deallocate(d)
  end subroutine hecmw_ebc_impose_local

  !C
  !C***
  !C*** hecmw_ebc_project_block
  !C***
  !C
  !> The operations of hecmw_ebc_impose_local on one block K_ij, stored row by row in A,
  !> and on the right-hand side B_i of its row. li and lj index P and g of nodes i and j,
  !> 0 for a node without conditions in local axes.
  subroutine hecmw_ebc_project_block(A, B, li, lj, P, g)
    implicit none
    real(kind=kreal), intent(inout) :: A(9), B(3)
    integer(kind=kint), intent(in) :: li, lj
    real(kind=kreal), intent(in) :: P(:,:,:), g(:,:)
    real(kind=kreal) :: K(3,3)
    integer(kind=kint) :: ia, ib

    do ia = 1, 3
      do ib = 1, 3
        K(ia,ib) = A(3*(ia-1)+ib)
      enddo
    enddo
    if (lj > 0) then
      B(:) = B(:) - matmul(K, g(:,lj))
      K = matmul(K, P(:,:,lj))
    endif
    if (li > 0) K = matmul(P(:,:,li), K)
    do ia = 1, 3
      do ib = 1, 3
        A(3*(ia-1)+ib) = K(ia,ib)
      enddo
    enddo
  end subroutine hecmw_ebc_project_block

  !C
  !C***
  !C*** hecmw_ebc_local_projection
  !C***
  !C
  !> P = I - sum_k t_k t_k^T and g = sum_k u_k t_k of the node, k over its local axes t_k
  !> with a condition u_k
  subroutine hecmw_ebc_local_projection(hecEBC, inode, P, g)
    implicit none
    type (hecmwST_ebc), intent(in) :: hecEBC
    integer(kind=kint), intent(in) :: inode
    real(kind=kreal), intent(out) :: P(3,3), g(3)
    real(kind=kreal) :: t(3)
    integer(kind=kint) :: k, ia, ib

    P(:,:) = 0.d0
    do ia = 1, 3
      P(ia,ia) = 1.d0
    enddo
    g(:) = 0.d0
    do k = 1, 3
      if (hecEBC%lmark(3*(inode-1)+k) == 0) cycle
      t(:) = hecEBC%lrot(9*(inode-1)+3*(k-1)+1:9*(inode-1)+3*k)
      do ia = 1, 3
        do ib = 1, 3
          P(ia,ib) = P(ia,ib) - t(ia) * t(ib)
        enddo
      enddo
      g(:) = g(:) + hecEBC%lval(3*(inode-1)+k) * t(:)
    enddo
  end subroutine hecmw_ebc_local_projection

  !C
  !C***
  !C*** hecmw_ebc_project_local
  !C***
  !C
  !> v_i <- P_i v_i for the nodes 1..n with conditions in local axes
  subroutine hecmw_ebc_project_local(hecEBC, n, v)
    implicit none
    type (hecmwST_ebc), intent(in) :: hecEBC
    integer(kind=kint), intent(in) :: n
    real(kind=kreal), intent(inout) :: v(:)
    real(kind=kreal) :: P(3,3), g(3)
    integer(kind=kint) :: i

    if (.not. associated(hecEBC%lmark)) return
    do i = 1, n
      if (all(hecEBC%lmark(3*i-2:3*i) == 0)) cycle
      call hecmw_ebc_local_projection(hecEBC, i, P, g)
      v(3*i-2:3*i) = matmul(P, v(3*i-2:3*i))
    enddo
  end subroutine hecmw_ebc_project_local

  !C
  !C***
  !C*** hecmw_ebc_prescribe_local
  !C***
  !C
  !> v_i <- P_i v_i + g_i for the nodes 1..n with conditions in local axes
  subroutine hecmw_ebc_prescribe_local(hecEBC, n, v)
    implicit none
    type (hecmwST_ebc), intent(in) :: hecEBC
    integer(kind=kint), intent(in) :: n
    real(kind=kreal), intent(inout) :: v(:)
    real(kind=kreal) :: P(3,3), g(3)
    integer(kind=kint) :: i

    if (.not. associated(hecEBC%lmark)) return
    do i = 1, n
      if (all(hecEBC%lmark(3*i-2:3*i) == 0)) cycle
      call hecmw_ebc_local_projection(hecEBC, i, P, g)
      v(3*i-2:3*i) = matmul(P, v(3*i-2:3*i)) + g(:)
    enddo
  end subroutine hecmw_ebc_prescribe_local

  !C
  !C***
  !C*** hecmw_ebc_count_local
  !C***
  !C
  !> Number of the conditions in local axes on the nodes 1..n
  function hecmw_ebc_count_local(hecEBC, n)
    implicit none
    integer(kind=kint) :: hecmw_ebc_count_local
    type (hecmwST_ebc), intent(in) :: hecEBC
    integer(kind=kint), intent(in) :: n

    hecmw_ebc_count_local = 0
    if (associated(hecEBC%lmark)) hecmw_ebc_count_local = count(hecEBC%lmark(1:3*n) /= 0)
  end function hecmw_ebc_count_local

  !C
  !C***
  !C*** hecmw_ebc_finalize
  !C***
  !C
  subroutine hecmw_ebc_finalize(hecEBC)
    implicit none
    type (hecmwST_ebc), intent(inout) :: hecEBC

    hecEBC%ndof = 0
    if (associated(hecEBC%mark)) deallocate(hecEBC%mark)
    if (associated(hecEBC%val)) deallocate(hecEBC%val)
    if (associated(hecEBC%lmark)) deallocate(hecEBC%lmark)
    if (associated(hecEBC%lval)) deallocate(hecEBC%lval)
    if (associated(hecEBC%lrot)) deallocate(hecEBC%lrot)
    nullify(hecEBC%mark)
    nullify(hecEBC%val)
    nullify(hecEBC%lmark)
    nullify(hecEBC%lval)
    nullify(hecEBC%lrot)
  end subroutine hecmw_ebc_finalize

end module hecmw_ebc_defer
