!-------------------------------------------------------------------------------
! Copyright (c) 2019 FrontISTR Commons
! This software is released under the MIT License, see LICENSE.txt
!-------------------------------------------------------------------------------
!> \brief This module provides a subroutine for setting heat radiate
!! boundary conditions
module m_heat_mat_ass_bc_RADIATE
contains
  !C
  !C***
  !C*** MAT_ASS_RADIATE
  !C***
  !C
  subroutine heat_mat_ass_bc_RADIATE( hecMESH, hecMAT, fstrSOLID, fstrHEAT, ISTEP, CTIME )

    use m_fstr
    use m_heat_get_amplitude
    use m_heat_LIB_RADIATE

    implicit none
    integer(kind=kint) :: k, icel, isuf, iam1, iam2, ic_type, isect, nn, is, j, mm, m, ic, ip
    integer(kind=kint) :: jp, ISTEP, iset
    real(kind=kreal)   :: CTIME, TZERO, RR, SINK, thick
    type(fstr_solid)         :: fstrSOLID
    type(fstr_heat)          :: fstrHEAT
    type(hecmwST_matrix)     :: hecMAT
    type(hecmwST_local_mesh) :: hecMESH

    real(kind=kreal)   :: xx(20), yy(20), zz(20), tt(20)
    real(kind=kreal)   :: term1(64), term2(20), stiff(8,8)
    integer(kind=kint) :: nodLocal(20), nsuf(8), nodSurf(8)

    TZERO = hecMESH%zero_temp
    !C
    do k = 1, fstrHEAT%R_SUF_tot
      icel    = fstrHEAT%R_SUF_elem(k)
      if( fstrSOLID%elements(icel)%elemact_flag == kELACT_INACTIVE ) cycle

      isuf    = fstrHEAT%R_SUF_surf(k)
      iam1    = fstrHEAT%R_SUF_ampl(k,1)
      iam2    = fstrHEAT%R_SUF_ampl(k,2)
      RR      = fstrHEAT%R_SUF_val (k,1)
      call heat_get_amplitude ( hecMESH, fstrHEAT, ISTEP, iam1, CTIME, RR )
      SINK    = fstrHEAT%R_SUF_val (k,2)
      call heat_get_amplitude ( hecMESH, fstrHEAT, ISTEP, iam2, CTIME, SINK )
      ic_type = hecMESH%elem_type(icel)
      if( ic_type == 641 ) ic_type = 611
      if( ic_type == 761 ) ic_type = 731
      if( ic_type == 781 ) ic_type = 741
      if (hecmw_is_etype_link(ic_type)) cycle
      if (hecmw_is_etype_patch(ic_type)) cycle
      isect   = hecMESH%section_ID(icel)
      !C**
      nn = hecmw_get_max_node(ic_type)
      !C**
      is = hecMESH%elem_node_index(icel-1)
      do j = 1, nn
        nodLOCAL(j) = hecMESH%elem_node_item(is+j)
        xx(j) = hecMESH%node( 3*nodLOCAL(j)-2 )
        yy(j) = hecMESH%node( 3*nodLOCAL(j)-1 )
        zz(j) = hecMESH%node( 3*nodLOCAL(j)   )
        tt(j) = fstrHEAT%TEMP( nodLOCAL(j) )
      enddo
      !C**
      if    ( ic_type.eq.231 ) then
        is = hecMesh%section%sect_R_index(isect)
        thick = hecMESH%section%sect_R_item(is)
        mm=2
        iset = getSectType( hecMESH%section%sect_opt(isect) )
        call heat_RADIATE_231(nn,xx,yy,thick,tt,isuf,RR,SINK,TZERO,mm,term1,term2,nsuf,iset)
      elseif( ic_type.eq.232 ) then
        is = hecMesh%section%sect_R_index(isect)
        thick = hecMESH%section%sect_R_item(is)
        mm=3
        iset = getSectType( hecMESH%section%sect_opt(isect) )
        call heat_RADIATE_232(nn,xx,yy,thick,tt,isuf,RR,SINK,TZERO,mm,term1,term2,nsuf,iset)
      elseif( ic_type.eq.241 ) then
        is = hecMesh%section%sect_R_index(isect)
        thick = hecMESH%section%sect_R_item(is)
        mm=2
        iset = getSectType( hecMESH%section%sect_opt(isect) )
        call heat_RADIATE_241(nn,xx,yy,thick,tt,isuf,RR,SINK,TZERO,mm,term1,term2,nsuf,iset)
      elseif( ic_type.eq.242 ) then
        is = hecMesh%section%sect_R_index(isect)
        thick = hecMESH%section%sect_R_item(is)
        mm=3
        iset = getSectType( hecMESH%section%sect_opt(isect) )
        call heat_RADIATE_242(nn,xx,yy,thick,tt,isuf,RR,SINK,TZERO,mm,term1,term2,nsuf,iset)
      elseif( ic_type.eq.341 ) then
        mm=3
        call heat_RADIATE_341(nn,xx,yy,zz,tt,isuf,RR,SINK,TZERO,mm,term1,term2,nsuf)
      elseif( ic_type.eq.342 ) then
        mm=6
        call heat_RADIATE_342(nn,xx,yy,zz,tt,isuf,RR,SINK,TZERO,mm,term1,term2,nsuf)
      elseif( ic_type.eq.351 ) then
        mm=4
        if( isuf.eq.1 .or. isuf.eq.2 ) mm=3
        call heat_RADIATE_351(nn,xx,yy,zz,tt,isuf,RR,SINK,TZERO,mm,term1,term2,nsuf)
      elseif( ic_type.eq.352 ) then
        mm=8
        if( isuf.eq.1 .or. isuf.eq.2 ) mm=6
        call heat_RADIATE_352(nn,xx,yy,zz,tt,isuf,RR,SINK,TZERO,mm,term1,term2,nsuf)
      elseif( ic_type.eq.361 ) then
        mm=4
        call heat_RADIATE_361(nn,xx,yy,zz,tt,isuf,RR,SINK,TZERO,mm,term1,term2,nsuf)
      elseif( ic_type.eq.362 ) then
        mm=8
        call heat_RADIATE_362(nn,xx,yy,zz,tt,isuf,RR,SINK,TZERO,mm,term1,term2,nsuf)
      elseif( ic_type.eq.731 ) then
        call heat_RADIATE_731(nn,xx,yy,zz,tt,RR,SINK,TZERO,term1,term2)
        mm=3
        do m = 1, mm
          nsuf(m) = m
        enddo
      elseif( ic_type.eq.741 ) then
        call heat_RADIATE_741(nn,xx,yy,zz,tt,RR,SINK,TZERO,term1,term2)
        mm=4
        do m = 1, mm
          nsuf(m) = m
        enddo
      else
        ! the section of a line element has no perimeter, which the radiation needs
        write(*,*) '###ERROR### : !RADIATE on this element type is not supported yet'
        write(*,*) ' ic_type = ', ic_type
        call fstr_abort( HECMW_EXIT_MODEL )
      endif
      !C
      do ip = 1, mm
        nodSurf(ip) = nodLOCAL(nsuf(ip))
      end do
      !C
      ic = 0
      stiff = 0.d0
      do ip = 1, mm
        do jp = 1, mm
          ic = ic + 1
          stiff(ip,jp) = -term1(ic)
        enddo
      enddo
      !C
      call hecmw_mat_ass_elem(hecMAT, mm, nodSurf, stiff)
      !C
      do ip = 1, mm
        !$omp atomic
        hecMAT%B(nodSurf(ip)) = hecMAT%B(nodSurf(ip)) - term2(ip)
      end do
      !C
    enddo

  end subroutine heat_mat_ass_bc_RADIATE
end module m_heat_mat_ass_bc_RADIATE
