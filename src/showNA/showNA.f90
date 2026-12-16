
!---------------------------

program showNA

      use definitions

      type (faulttype) fault(1024)
      real*4 param(1024),range(2,1024)
      integer nb_inverted_parameters,nfault,nd0
      character iq*1,ci*2,cj*2,ck*2

      double precision junk
      integer nr,i,j,k,ii
      double precision,dimension(:),allocatable::misfit
      double precision,dimension(:,:),allocatable::val
      iproc=0
      nproc=1

      if (iproc.eq.0) then
      nb_inverted_parameters=0
      if (iproc.eq.0) then
      open (77,file='input/fault_parameters.txt',status='old')
11    read (77,'(a1)') iq
      if (iq.eq.'$' .or. iq.eq.' ') goto 11
      backspace (77)
      read (77,*) nfault
      if (nfault.eq.0) nfault=1
      close (77)
      endif
      call create_pecube_in (fault,nfault,nb_inverted_parameters,range,param)
      close (7)
      endif

      if (nb_inverted_parameters.eq.0) then
      print*,'No NA results to show...'
      else
      print*,nb_inverted_parameters,'parameters'
      print*,'range:'
        do i=1,nb_inverted_parameters
        print*,range(1,i),range(2,i)
        enddo
      endif

open (7,file='NA/NA_results.txt',status='old')
nr=0
1 read (7,*,end=2) junk
nr=nr+1
goto 1
2 print*,nr,'model runs',nb_inverted_parameters,'model parameters'
allocate (misfit(nr),val(max(3,nb_inverted_parameters),nr))
rewind (7)
  do i=1,nr
  read (7,*) misfit(i),(val(j,i),j=1,nb_inverted_parameters)
  enddo
close (7)
  do i=1,nr
    do j=1,nb_inverted_parameters
    val(j,i)=(val(j,i)-range(1,j))/(range(2,j)-range(1,j))
    enddo
  enddo

nd0=nb_inverted_parameters
4 continue
if (nb_inverted_parameters.lt.3) then
nb_inverted_parameters=nb_inverted_parameters+1
val(nb_inverted_parameters,:)=0.5
goto 4
endif

do i=1,nb_inverted_parameters
do j=i+1,nb_inverted_parameters
do k=j+1,nb_inverted_parameters

write (ci,'(i2)') i
if (i.lt.10) ci(1:1)='0'
write (cj,'(i2)') j
if (j.lt.10) cj(1:1)='0'
write (ck,'(i2)') k
if (k.lt.10) ck(1:1)='0'

iunit=77

if (nd0.eq.1) then
open(unit=iunit,file='VTK/NA_'//ci//'.vtk')
elseif (nd0.eq.1) then
open(unit=iunit,file='VTK/NA_'//ci//'_'//cj//'.vtk')
else
open(unit=iunit,file='VTK/NA_'//ci//'_'//cj//'_'//ck//'.vtk')
endif
write(iunit,'(a)')'# vtk DataFile Version 3.0'
write(iunit,'(a)')'NA Results parameters '//ci//cj//ck
write(iunit,'(a)')'ASCII'
write(iunit,'(a)')'DATASET UNSTRUCTURED_GRID'
write(iunit,'(a7,i10,a6)')'POINTS ',nr,' float'
  do ii=1,nr
  write(iunit,'(3f16.11)') val(i,ii),val(j,ii),val(k,ii)
  enddo
write(iunit,'(A6, 2I10)') 'CELLS ',1,nr+1
write (iunit,'(256I10)') nr,(ii-1,ii=1,nr)
write(iunit,'(A11, I10)') 'CELL_TYPES ',1
write (iunit,'(I10)') 2
write(iunit,'(a11,i10)')'POINT_DATA ',nr
write(iunit,'(a)')'SCALARS Misfit float 1'
write(iunit,'(a)')'LOOKUP_TABLE default'
  do ii=1,nr
  write (iunit,'(f18.5)') misfit(ii)
  enddo
close(iunit)

enddo
enddo
enddo

end program showNA
