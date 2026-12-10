
!----------------------------------------------------------------------------------------------------
subroutine interp_1D(t1,t2,nt,z1,z2,nz)
   
   ! t1 = initial time array
   ! t2 = time array interpolated
   ! z1 = former array
   ! z2 = array to interpolate
   
    implicit none
    integer nt,nz
    double precision t1(nt),t2(nz),z1(nt),z2(nz)
    integer ti, zi
    double precision weight, tol

    tol = 1e-4
    
    ! Loop array to be interpolated
    ! t1(1) = 0
    do zi=1,nz
      ! loop through bigger array (minute time step)
        ti = 0
      do ti=2,nt
        if (t1(ti).ge.(t2(zi)-tol)) then
          weight = (z1(ti) - z1(ti-1)) / (t1(ti) - t1(ti-1))
          z2(zi) = z1(ti-1) + weight*(t2(zi) - t1(ti-1))
          goto 1
        endif
      enddo
      ! If issue print variables
      print*,'problem in interp_1D'
      print*, nt, nz, ti, zi
      print*, t2
      print*, t1
      print*, z1
      print*, z2
      print*, 't2 = ', t2(zi)
      print*, 't1 = ', t1(ti)
      print*, 't1 i-1 = ', t1(ti-1)
      print*, 'z1 i = ', z1(ti)
      print*, 'z1 i-1 = ', z1(ti-1)
      print*, 'zi = ', zi
      print*, 'ti = ', ti
      stop
      ! else continue
1      CONTINUE
    enddo
    z2(nz) = z2(nz-1)+1e-10
    
end subroutine interp_1D
