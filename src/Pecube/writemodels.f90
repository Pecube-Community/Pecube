
!--------------------------------------------------------------------------------------------

subroutine writemodels (nb_inverted_parameters,ntot,models,misfit,ns1,ns2,itmax,nh_max,nh,header,run)

implicit none

integer :: nb_inverted_parameters,ntot,ns1,ns2,itmax,nh_max,nh
real*4 :: models (nb_inverted_parameters,*)
real*4 :: misfit (ntot)
character*(*) :: header
character*5 run
character*9 cparam(1024)

integer :: i,k

  do k=1,1024
  write (cparam(k),'(a5,i4)') 'param',k
  if (k.lt.10) cparam(k)(6:8)='000'
  if (k.lt.100) cparam(k)(6:7)='00'
  if (k.lt.1000) cparam(k)(6:6)='0'
  enddo

open (87,file=run//'/NA/NA_results.csv',status='unknown')
write (87,'(1025a)') 'Misfit',(','//cparam(k),k=1,nb_inverted_parameters)
  do i=1,ntot
  write (87,'(g15.9,1024(a,g15.9))') misfit(i),(',',models(k,i),k=1,nb_inverted_parameters)
  enddo
close (87)

end subroutine writemodels
