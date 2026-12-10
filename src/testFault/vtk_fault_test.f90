
!----------------

subroutine vtk_fault_test (x,y,z,vx,vy,vz,nx,ny,nz,fault,nfault,istep,time,run)

use Pecube

implicit none

type (faulttype) fault(nfault)
double precision x(nx,ny,nz),y(nx,ny,nz),z(nx,ny,nz)
double precision vx(nx,ny,nz),vy(nx,ny,nz),vz(nx,ny,nz)
integer nx,ny,nz,nfault
integer iunit,i1,i2,i,j,k,istep,itime
character cs*3,cf*1,ct*3,run*5
double precision ymin,ymax,time

write(cs,'(i3)') istep-1
if (istep-1.lt.10) cs(1:2)='00'
if (istep-1.lt.100) cs(1:1)='0'

itime=int(time+1.d-10)
write(ct,'(i3)') itime
if (itime.lt.10) ct(1:2)='00'
if (itime.lt.100) ct(1:1)='0'

iunit=30
open(unit=iunit,file=run//'/VTK/velo'//cs//'.vtk')
write(iunit,'(a)')'# vtk DataFile Version 3.0'
write(iunit,'(a)')'velocities'
write(iunit,'(a)')'ASCII'
write(iunit,'(a)')'DATASET UNSTRUCTURED_GRID'
write(iunit,'(a17)')'FIELD FieldData 1'
write(iunit,'(a15)')'TIME 1 1 double'
write(iunit,'(3f16.11)') time
write(iunit,'(a7,i10,a6)')'POINTS ',nx*ny*nz,' float'

do k=1,nz
  do j=1,ny
    do i=1,nx
    write(iunit,'(3f16.11)') x(i,j,k),y(i,j,k),z(i,j,k)
    enddo
  enddo
enddo

write(iunit,'(A6, 2I10)') 'CELLS ',(nx-1)*(ny-1)*(nz-1),9*(nx-1)*(ny-1)*(nz-1)
do k=1,nz-1
  do j=1,ny-1
    do i=1,nx-1
    i1=nx*ny*(k-1)+nx*(j-1)+i-1
    i2=i1+nx*ny
    write(iunit,'(9I10)')8,i1,i1+1,i1+nx,i1+nx+1,i2,i2+1,i2+nx,i2+nx+1
    enddo
  enddo
enddo

write(iunit,'(A11, I10)') 'CELL_TYPES ',(nx-1)*(ny-1)*(nz-1)
do k=1,(nx-1)*(ny-1)*(nz-1)
   write(iunit,'(I2)')11 ! octree  (8 nodes)
end do

write(iunit,'(a11,i10)')'POINT_DATA ',nx*ny*nz

write(iunit,'(a)')'VECTORS velo float'
do k=1,nz
  do j=1,ny
    do i=1,nx
    write(iunit,'(3f18.13)') vx(i,j,k),vy(i,j,k),vz(i,j,k)
    enddo
  enddo
enddo

close (iunit)

ymin=minval(y)
ymax=maxval(y)

do i=1,nfault
cf=char(64+i)
iunit=30
open(unit=iunit,file=run//'/VTK/fault'//cf//cs//'.vtk')
write(iunit,'(a)')'# vtk DataFile Version 3.0'
write(iunit,'(a)')'surface'
write(iunit,'(a)')'ASCII'
write(iunit,'(a)')'DATASET UNSTRUCTURED_GRID'
write(iunit,'(a7,i10,a6)')'POINTS ',fault(i)%n*2,' float'
  do k=1,fault(i)%n
  write(iunit,'(3f16.11)') fault(i)%x1+fault(i)%xn*fault(i)%x(k), &
                           fault(i)%y1+fault(i)%yn*fault(i)%x(k),fault(i)%y(k)
  enddo
  do k=1,fault(i)%n
  write(iunit,'(3f16.11)') fault(i)%x2+fault(i)%xn*fault(i)%x(k), &
                           fault(i)%y2+fault(i)%yn*fault(i)%x(k),fault(i)%y(k)
  enddo
write(iunit,'(A6, 2I10)') 'CELLS ',fault(i)%n-1,(1+4)*(fault(i)%n-1)
  do k=1,fault(i)%n-1
  write(iunit,'(9I10)')4,k-1,k,k+fault(i)%n,k-1+fault(i)%n
  enddo
write(iunit,'(A11, I10)') 'CELL_TYPES ',fault(i)%n-1
  do k=1,fault(i)%n-1
  write(iunit,'(I2)')9 ! rectangles
  enddo
close(iunit)
enddo

return

end subroutine vtk_fault_test
