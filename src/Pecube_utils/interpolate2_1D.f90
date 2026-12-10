

!----------------------------------------------------------------------------------------------------
subroutine interpolate2_1D(t1,t2,nt,z1,z2,nz)
   
  ! Interpolate form higher resolution array
  ! to lower resolution array
   ! t1 = initial time array (high res)
   ! t2 = time array (low res)
   ! z1 = former array (high res)
   ! z2 = array to interpolate (low res)
   
    implicit none
    integer nt,nz
    double precision t1(nt),t2(nz),z1(nt)
    double precision z2(nz)
    integer ti, zi
    double precision weight, tol

    tol = 1e-4
    
    do zi=1,nz
      ! loop through low res array
        ti = 0
      do ti=1,nt ! loop through high res array
        if (t2(zi).ge.(t1(ti)-tol)) then
          if (ti.eq.1) then
            z2(zi) = z1(1)
          elseif (ti.eq.nt) then
            z2(zi) = z1(nt)
          else
            weight = (z1(ti-1) - z1(ti)) / (t1(ti-1) - t1(ti))
            z2(zi) = z1(ti-1) + weight*(t1(ti-1)-t2(zi))
          endif
          goto 1
        endif
      enddo
      print*,'problem in interpolate2_1D'
        print*, nt, nz, ti, zi
      print*, 't2 = ', t2(zi)
      print*, 't1 = ', t1(ti)
      print*, 't1 i-1 = ', t1(ti-1)
      print*, 'z1 i = ', z1(ti)
      print*, 'z1 i-1 = ', z1(ti-1)
      print*, 'zi = ', zi
      print*, 'ti = ', ti
      stop
1      CONTINUE
    enddo
    
end subroutine interpolate2_1D
