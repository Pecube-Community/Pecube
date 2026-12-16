!---------------------------

program testFault

! this program tests the input files for a Pecube run
! it goes through the time steps and topo given in topo_parameters.txt
! and uses the fault information in fault_parameters.txt to produce
! a series of VTK files that can be visualized in MayaVi

! Per time step, it generates a topo file, a velocity file and a series of fault files

use Pecube

implicit none

type (parameters) p
type (faulttype),dimension(:),pointer::fault,faultp
double precision,dimension(:,:,:),allocatable::x,y,z,vx,vy,vz
integer nfault,i,j,k
integer nx,ny,nz,fltflag,nb_inverted_parameters
integer nstep,istep,jstep
double precision xmin,xmax,ymin,ymax,zmin,zmax
double precision dt,time,xl,yl,crust_thickness,xlon1,xlat1,xlon2,xlat2
double precision timesteps(1000)
integer dosteps(1000)
character iq*1, run*5
real*4 param(1024),range(2,1024)

integer :: numarg

numarg=command_argument_count()
if (numarg.eq.0) then
print*,'You need to specify a run directory (i.e. RUN00 for example)'
stop 'End of run'
else
call getarg (1,run)
endif

!call system ('mkdir -p '//run//'/VTK')
!call system ('rm '//run//'/VTK/*')

! read in the number of faults

p%run_name = run
! Initiate nb_inverted_parameters (mod. Xavier Robert; 2022/02/11)
nb_inverted_parameters=0                                              
call read_input_file (run//'/input/Pecube.in', 0, p, nb_inverted_parameters, range, param)
nfault = p%nfault
if (nfault.eq.0) nfault=1

if (nfault.gt.0) allocate (fault(nfault),faultp(nfault))

print*,'Creating topo files'

! gets the geometry of the box, the resolution of the run
! the time steps from the topo_parameters .txt file

! also generates the topo VTK files

call testTopo (p,nx,ny,nz,xl,yl,crust_thickness,timesteps,dosteps,nstep,xlon1,xlat1,xlon2,xlat2,fltflag)

! reads in the faults gemetry
print *, 'Test Fault'
if (nfault.eq.0) stop

nb_inverted_parameters=0
call read_in_fault_parameters (fault,nfault,xlon1,xlat1,xlon2,xlat2,xl,yl,crust_thickness,timesteps(nstep+1), &
                               nb_inverted_parameters,range,param,run)

! defines the 3D mesh
xmin=0.d0
xmax=xl
ymin=0.d0
ymax=yl
zmin=0.d0
zmax=crust_thickness

allocate (x(nx,ny,nz),y(nx,ny,nz),z(nx,ny,nz))

do k=1,nz
  do j=1,ny
    do i=1,nx
    x(i,j,k)=xmin+(xmax-xmin)*float(i-1)/float(nx-1)
    y(i,j,k)=ymin+(ymax-ymin)*float(j-1)/float(ny-1)
    z(i,j,k)=zmin+(zmax-zmin)*float(k-1)/float(nz-1)
    enddo
  enddo
enddo

! steps through time backwards from now (t=0) calculating the velocity
! at the time steps defined in topo_parameters.txt
! as well as the geometry of the faults

! doing so it creates VTK files

allocate (vx(nx,ny,nz),vy(nx,ny,nz),vz(nx,ny,nz))

time=timesteps(nstep+1)


print*,'Creating fault and velocity files'

do istep=nstep,1,-1

! finds the velocity field
do k=1,nz
  do j=1,ny
    do i=1,nx
    call find_velocity (x(i,j,k),y(i,j,k),z(i,j,k), &
                    vx(i,j,k),vy(i,j,k),vz(i,j,k), &
                    fault,nfault,time,1,xmin,xmax,ymin,ymax)
    enddo
  enddo
enddo

! creates the VTK files

if (dosteps(istep+1).eq.1) then
call vtk_fault_test (x,y,z,vx,vy,vz,nx,ny,nz,fault,nfault,istep+1,timesteps(nstep+1)-time,run)
print*,'Step',istep,'done'
endif

! updates the fault geometry

dt=-(timesteps(istep+1)-timesteps(istep))/100
  do jstep=1,100
  time=time+dt
  if (fltflag.eq.1) call move_fault (fault,faultp,nfault,dt,time,xmin,xmax,ymin,ymax)
  enddo
enddo

istep=0

do k=1,nz
  do j=1,ny
    do i=1,nx
    call find_velocity (x(i,j,k),y(i,j,k),z(i,j,k), &
                    vx(i,j,k),vy(i,j,k),vz(i,j,k), &
                    fault,nfault,time,1,xmin,xmax,ymin,ymax)
    enddo
  enddo
enddo

if (dosteps(nstep+1).eq.1) then
call vtk_fault_test (x,y,z,vx,vy,vz,nx,ny,nz,fault,nfault,istep+1,timesteps(nstep+1)-time,run)
print*,'Step',istep,'done'
endif

deallocate (x,y)
deallocate (vx,vy,vz)
if (nfault.gt.0) deallocate (fault,faultp)

end program testFault
