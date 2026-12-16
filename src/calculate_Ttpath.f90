subroutine calculate_ttpath (nrec,nsurf,nz,istep,nb_tt_paths,ttpath_time,ttpath_temperature, &
                                   iproc,nb_inverted_parameters)
!--------------------------------------------------------------------------
! subroutine to return the temperature for a given set of time values
!--------------------------------------------------------------------------

  implicit none

  integer nsurf,nrec,nz,istep,i,ij,irec,k
  integer nb_tt_paths(nsurf)
  double precision ttpath_time(1024,nsurf),ttpath_temperature(1024,nsurf)
  real*4,dimension(:),allocatable::depth,ztime,ztemp 
  real*4 zjunk,timenow
  integer iproc,nb_inverted_parameters
  double precision rat
  double precision,dimension(:,:),allocatable::mem

  allocate (ztime(nrec),ztemp(nrec),depth(nrec))

  do i=1,nsurf
	ij=(i-1)*nz+1
	do irec=1,nrec
		read (100+istep,rec=irec) ztime(irec),(zjunk,k=1,i-1),ztemp(irec), &
								(zjunk,k=i+1,nsurf), &
								(zjunk,k=1,i-1),depth(irec)
	enddo
	timenow=ztime(nrec)
	ztime=ztime-timenow

	do k=1,nb_tt_paths(i)
	  ttpath_temperature(k,i)=ztemp(nrec)
	  if (ttpath_time(k,i).gt.ztime(1))then
		ttpath_temperature(k,i)=ztemp(1)
		ttpath_temperature(k,i)=-9999.d0
	  else
		do irec=1,nrec-1
		  if ((ttpath_time(k,i)-ztime(irec))*(ttpath_time(k,i)-ztime(irec+1)).le.0.d0) then
			rat=(ttpath_time(k,i)-ztime(irec+1))/(ztime(irec)-ztime(irec+1))
			ttpath_temperature(k,i)=ztemp(irec+1)+(ztemp(irec)-ztemp(irec+1))*rat
		  endif
		enddo
	  endif
	enddo

  enddo

  if (iproc.eq.0.and.nb_inverted_parameters.eq.0) print*,''
  
  deallocate (ztime,ztemp,depth)
  
  return
  
	
  end subroutine calculate_ttpath
