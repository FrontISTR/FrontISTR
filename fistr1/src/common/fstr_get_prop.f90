!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> \brief This module provides a function to fetch material properties from hecmw
module m_static_get_prop
contains
  !C
  !C***
  !C*** GET_PROP for FSTR solver
  !C***
  !C
  subroutine fstr_get_prop(hecMESH,shell_var,isect,ee,pp,rho,alpha,thick,n_totlyr,alpha_over_mu,  &
      beam_radius,beam_angle1,beam_angle2,beam_angle3,   &
      beam_angle4,beam_angle5,beam_angle6)
    use m_fstr
    use mMaterial

    implicit none
    type (hecmwST_local_mesh) :: hecMESH
    type (tshellmat), pointer :: shell_var(:)
    integer(kind=kint) :: n_item, n_subitem, ihead, isect, mid, mpos
    integer(kind=kint) :: shell_ortho, n_totlyr, section_type
    real(kind=kreal) :: ee, pp, rho, alpha, thick, alpha_over_mu
    real(kind=kreal) :: beam_radius,beam_angle1,beam_angle2,beam_angle3,beam_angle4,beam_angle5,beam_angle6

    n_totlyr = 1
    shell_ortho = -1

    !*EHM June 24 04
    !Get thickness
    n_item = hecMESH%section%sect_R_index(isect)-hecMESH%section%sect_R_index(isect-1)
    ihead = hecMESH%section%sect_R_index(isect-1)

    !do i = 1,n_item
    thick = hecMESH%section%sect_R_item(ihead+1)
    section_type = hecMESH%section%sect_type(isect)

    !IF(thick.LE.0.0) STOP "Zero thickness <= 0 is illegal"
    !Print *,'cval:',cval
    !PAUSE
    !end do
    !C** material ID
    mid=hecMESH%section%sect_mat_ID_item(isect)

    !C** Number of Item
    n_item=hecMESH%material%mat_ITEM_index(mid)-hecMESH%material%mat_ITEM_index(mid-1)

    !C** Head position
    ihead=hecMESH%material%mat_ITEM_index(mid-1)
    !C Get ITEM of Material (Young's Modulus & Poisson's Ratio
    ee=0.0
    pp=0.0
    alpha_over_mu = 0.0
    beam_radius = 0.0
    beam_angle1 = 0.0
    beam_angle2 = 0.0
    beam_angle3 = 0.0
    beam_angle4 = 0.0
    beam_angle5 = 0.0
    beam_angle6 = 0.0
    if( n_item .lt. 1 ) then
      write(IMSG,*) 'n_item=',n_item
      write(IMSG,*) '###Error 1'
      stop
    endif


    if ( n_item.ge.1 ) then
      !C** Number of Sub Item
      n_subitem = hecMESH%material%mat_subITEM_index(ihead+1)                          &
        - hecMESH%material%mat_subITEM_index(ihead)
      !C** Head position
      mpos=hecMESH%material%mat_subITEM_index(ihead)
      !C Get SUBITEM of Material
      alpha_over_mu=1.0D-3
      !<<********************   shell analysis   ********************
      if (section_type == HECMW_SECT_TYPE_SHELL)then
        call fstr_get_prop_shell(hecMESH,shell_var,n_subitem,ee,pp,thick, &
          n_totlyr,shell_ortho,mpos)
      else
        if( n_subitem .lt. 1 .and. .not. fstr_mesh_is_anisotropic( hecMESH, mid ) ) then
          write(IMSG,*) '###Error 2'
          stop
        endif
        if ( n_subitem.ge.1 ) then
          ee=hecMESH%material%mat_val(hecMESH%material%mat_table_index(mpos)+1)
        endif
        if ( n_subitem.ge.2 ) then
          pp=hecMESH%material%mat_val(hecMESH%material%mat_table_index(mpos+1)+1)
        endif
        if ( n_subitem.ge.9 ) then
          beam_radius = hecMESH%material%mat_val(hecMESH%material%mat_table_index(mpos+2)+1)
          beam_angle1 = hecMESH%material%mat_val(hecMESH%material%mat_table_index(mpos+3)+1)
          beam_angle2 = hecMESH%material%mat_val(hecMESH%material%mat_table_index(mpos+4)+1)
          beam_angle3 = hecMESH%material%mat_val(hecMESH%material%mat_table_index(mpos+5)+1)
          beam_angle4 = hecMESH%material%mat_val(hecMESH%material%mat_table_index(mpos+6)+1)
          beam_angle5 = hecMESH%material%mat_val(hecMESH%material%mat_table_index(mpos+7)+1)
          beam_angle6 = hecMESH%material%mat_val(hecMESH%material%mat_table_index(mpos+8)+1)
        endif
      endif
    endif
    !C Get ITEM of Material (Density)
    rho=0.0
    if ( n_item.ge.2 ) then
      !C** Number of Sub Item
      n_subitem=hecMESH%material%mat_subITEM_index(ihead+2)                            &
        -hecMESH%material%mat_subITEM_index(ihead+1)
      !C** Head position
      mpos=hecMESH%material%mat_subITEM_index(ihead+1)
      !C Get SUBITEM of Material
      if( n_subitem .lt. 1 ) then
        write(IMSG,*) '###Error 3'
        stop
      endif
      if ( n_subitem.ge.1 ) then
        rho=hecMESH%material%mat_val(hecMESH%material%mat_table_index(mpos)+1)
      endif
      if ( n_subitem.ge.2 ) then
        alpha_over_mu=hecMESH%material%mat_val(hecMESH%material%mat_table_index(mpos+1)+1)
      endif
    endif
    !C Get ITEM of Material (Thermal Expansion)
    alpha=0.0
    if ( n_item.ge.3 ) then
      !C** Number of Sub Item
      n_subitem=hecMESH%material%mat_subITEM_index(ihead+3)                            &
        -hecMESH%material%mat_subITEM_index(ihead+2)
      !C** Head position
      mpos=hecMESH%material%mat_subITEM_index(ihead+2)
      !C Get SUBITEM of Material
      if( n_subitem .lt. 1 ) then
        write(IMSG,*) '###Error 4'
        stop
      endif
      if ( n_subitem.ge.1 ) then
        alpha=hecMESH%material%mat_val(hecMESH%material%mat_table_index(mpos)+1)
      endif
    endif

  end subroutine fstr_get_prop

  !> Whether the mesh has the elastic constants of the material mid. hecmw1 gives a material of an inp file without
  !> *ELASTIC the items 1 to 3 of the density, the specific heat and the conductivity, and the empty item 4. Then rho is
  !> the density, 0 if not given.
  logical function fstr_mesh_has_elastic( hecMESH, mid, rho )
    use m_fstr
    implicit none
    type(hecmwST_local_mesh), intent(in) :: hecMESH
    integer(kind=kint), intent(in) :: mid
    real(kind=kreal), intent(out) :: rho

    integer(kind=kint) :: ihead, n_item, mpos

    rho = 0.0d0
    ihead = hecMESH%material%mat_ITEM_index(mid-1)
    n_item = hecMESH%material%mat_ITEM_index(mid) - ihead
    fstr_mesh_has_elastic = n_item /= 4
    if( fstr_mesh_has_elastic ) return
    fstr_mesh_has_elastic = hecMESH%material%mat_subITEM_index(ihead+4) > hecMESH%material%mat_subITEM_index(ihead+3)
    if( fstr_mesh_has_elastic ) return
    mpos = hecMESH%material%mat_subITEM_index(ihead)
    if( hecMESH%material%mat_subITEM_index(ihead+1) > mpos ) &
      rho = hecMESH%material%mat_VAL( hecMESH%material%mat_TABLE_index(mpos) + 1 )
  end function fstr_mesh_has_elastic

  !> Whether the material mid of the mesh has *ELASTIC of an inp file other than TYPE=ISOTROPIC. hecmw1 gives the empty
  !> item 1 to it, since the constants are not those that fstr_get_prop takes. The material cards of the inp file, when it
  !> gives the analysis, or of the cnt file define the material.
  logical function fstr_mesh_is_anisotropic( hecMESH, mid )
    use m_fstr
    implicit none
    type(hecmwST_local_mesh), intent(in) :: hecMESH
    integer(kind=kint), intent(in) :: mid

    integer(kind=kint) :: ihead, n_item

    ihead = hecMESH%material%mat_ITEM_index(mid-1)
    n_item = hecMESH%material%mat_ITEM_index(mid) - ihead
    fstr_mesh_is_anisotropic = .false.
    if( n_item < 1 .or. n_item == 4 ) return  ! 4 items are of a material without *ELASTIC (fstr_mesh_has_elastic)
    fstr_mesh_is_anisotropic = hecMESH%material%mat_subITEM_index(ihead+1) == hecMESH%material%mat_subITEM_index(ihead)
  end function fstr_mesh_is_anisotropic

  subroutine fstr_get_prop_shell(hecMESH,shell_var,n_subitem,ee,pp,thick, &
      n_totlyr,shell_ortho,mpos)
    use m_fstr
    implicit none
    type (hecmwST_local_mesh) :: hecMESH
    type (tshellmat),pointer :: shell_var(:)
    real(kind=kreal) :: ee, pp, thick, tmp
    integer(kind=kint) :: count, i, j, flag
    integer(kind=kint) :: shell_ortho, n_totlyr
    integer(kind=kint) :: n_subitem, mpos

    if( n_subitem .lt. 1 ) then
      write(IMSG,*) '###Error 2'
      stop
    elseif( n_subitem == 2) then
      n_totlyr = 1
      shell_ortho = 0
      ee = hecMESH%material%mat_val(hecMESH%material%mat_table_index(mpos)+1)
      pp = hecMESH%material%mat_val(hecMESH%material%mat_table_index(mpos+1)+1)

      allocate(shell_var(1))
      shell_var(1)%ortho = 0
      shell_var(1)%ee = ee
      shell_var(1)%pp = pp
      shell_var(1)%weight= 1.0d0

    elseif( n_subitem == 3) then
      n_totlyr = 1
      shell_ortho = 0
      ee = hecMESH%material%mat_val(hecMESH%material%mat_table_index(mpos)+1)
      pp = hecMESH%material%mat_val(hecMESH%material%mat_table_index(mpos+1)+1)
      thick=hecMESH%material%mat_val(hecMESH%material%mat_table_index(mpos+2)+1)

      allocate(shell_var(1))
      shell_var(1)%ortho = 0
      shell_var(1)%ee = ee
      shell_var(1)%pp = pp
      shell_var(1)%weight= 1.0d0

      write(IMSG,*) '###NOTICE : shell thickness is updated'

    elseif( n_subitem >= 4) then
      n_totlyr=0

      i=1
      flag=int(hecMESH%material%mat_val(hecMESH%material%mat_table_index(mpos+i-1)+1))
      if(flag == 0)then
        if(mod(n_subitem-1, 3) == 0)then
          n_totlyr=(n_subitem-1)/3
        else
          write(IMSG,*) '###Error: Shell property invalid'
          write(*,*) '###Error: Shell property invalid'
          stop
        endif
      elseif(flag == 1)then
        if(mod(n_subitem-1, 8) == 0)then
          n_totlyr=(n_subitem-1)/8
        else
          write(IMSG,*) '###Error: Shell property invalid'
          write(*,*) '###Error: Shell property invalid'
          stop
        endif
      else
        write(IMSG,*) '###Error: Shell property invalid'
        write(*,*) '###Error: Shell property invalid'
        stop
      endif

      allocate(shell_var(n_totlyr))
      count=1
      i=2
      do j=1,n_totlyr
        !search material
        if(flag==0)then
          shell_var(count)%ortho = flag
          shell_var(count)%ee    = hecMESH%material%mat_val(hecMESH%material%mat_table_index(mpos+i-1)+1)
          shell_var(count)%pp    = hecMESH%material%mat_val(hecMESH%material%mat_table_index(mpos+i)+1)
          shell_var(count)%weight= hecMESH%material%mat_val(hecMESH%material%mat_table_index(mpos+i+1)+1)
          i=i+3
        elseif(flag==1)then
          shell_var(count)%ortho = flag
          shell_var(count)%ee    = hecMESH%material%mat_val(hecMESH%material%mat_table_index(mpos+i-1)+1)
          shell_var(count)%pp    = hecMESH%material%mat_val(hecMESH%material%mat_table_index(mpos+i)+1)
          shell_var(count)%ee2   = hecMESH%material%mat_val(hecMESH%material%mat_table_index(mpos+i+1)+1)
          shell_var(count)%g12   = hecMESH%material%mat_val(hecMESH%material%mat_table_index(mpos+i+2)+1)
          shell_var(count)%g23   = hecMESH%material%mat_val(hecMESH%material%mat_table_index(mpos+i+3)+1)
          shell_var(count)%g31   = hecMESH%material%mat_val(hecMESH%material%mat_table_index(mpos+i+4)+1)
          shell_var(count)%angle = hecMESH%material%mat_val(hecMESH%material%mat_table_index(mpos+i+5)+1) &
            / 180.0D0 * (4.0D0*datan(1.0D0))
          shell_var(count)%weight= hecMESH%material%mat_val(hecMESH%material%mat_table_index(mpos+i+6)+1)
          i=i+8
        else
          write(IMSG,*) '###Error: Shell property invalid'
          stop
        endif
        count=count+1
      enddo

      !check weight
      tmp = 0.0d0
      do i=1,n_totlyr
        tmp = tmp + shell_var(i)%weight
      enddo
      if(tmp /= 1.0d0)then
        write(IMSG,"(a)")"### NOTICE: Total thickness is not equal to the sum of laminated layers' thickness"
      endif
      do i=1,n_totlyr
        shell_var(i)%weight = shell_var(i)%weight / tmp
      enddo
    endif

  end subroutine fstr_get_prop_shell
end module m_static_get_prop
