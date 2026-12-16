subroutine calculate_ttpath (nrec,nsurf,nz,istep,nb_tt_paths,ttpath_time,ttpath_temperature, &
                                   iproc,nb_inverted_parameters)
!--------------------------------------------------------------------------
! subroutine to return the temperature for a given set of time values
!--------------------------------------------------------------------------

  use thermal_history_module, only: interpolate_ttpath
  implicit none

  integer nsurf,nrec,nz,istep,i,ij
  integer nb_tt_paths(nsurf)
  real*4 ttpath_time(1024,nsurf),ttpath_temperature(1024,nsurf)
  real*4,dimension(:),allocatable::depth,ztime,ztemp 
  integer iproc,nb_inverted_parameters

  allocate (ztime(nrec),ztemp(nrec),depth(nrec))

  do i=1,nsurf
	ij=(i-1)*nz+1
	call read_thermal_history(nrec,nsurf,istep,i,ztime,ztemp,depth)
	call interpolate_ttpath(nrec,nb_tt_paths(i),ztime,ztemp,ttpath_time(:,i),ttpath_temperature(:,i))

  enddo

  if (iproc.eq.0.and.nb_inverted_parameters.eq.0) print*,''
  
  deallocate (ztime,ztemp,depth)
  
  return
  
	
  end subroutine calculate_ttpath
