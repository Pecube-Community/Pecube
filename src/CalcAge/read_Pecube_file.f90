


!--------------------------------------------------------------------------
subroutine read_Pecube_file (run,TotGrains,ntime,time,temperature_samples)

! This subroutine read the TimeTemperature.csv file provided by Pecube,
! and stores the time and temperature vectors.
implicit none

character*(*) :: run
integer i,TotGrains,ntime,io
double precision time(ntime),temperature_samples(ntime,TotGrains)

open (77,file=run//'/output/TimeTemperaturePaths.csv',status='old',action='read')
rewind (77)
read (77,*) 
do i=1,ntime
    read (77,*,iostat=io) time(i), temperature_samples(i,:)
enddo
close (77)

end subroutine
