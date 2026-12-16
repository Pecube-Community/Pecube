! Reads one node's time, temperature and depth from scratch history records.
subroutine read_thermal_history (nrec,nsurf,istep,i,ztime,ztemp,depth)
  implicit none

  integer, intent(in) :: nrec,nsurf,istep,i
  real*4, intent(out) :: ztime(nrec),ztemp(nrec),depth(nrec)
  integer :: irec,k
  real*4 :: zjunk

  do irec=1,nrec
    read (100+istep,rec=irec) ztime(irec),(zjunk,k=1,i-1),ztemp(irec), &
                                  (zjunk,k=i+1,nsurf), &
                                  (zjunk,k=1,i-1),depth(irec)
  enddo
end subroutine read_thermal_history
