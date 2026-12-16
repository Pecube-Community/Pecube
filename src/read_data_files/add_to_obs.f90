
!----------------------------

subroutine add_to_obs (t, nx, ny, f, s, obs, sample, nsample, fnme, field_name, nfield)

use read_data_module

integer :: nx, ny, nsample, nfield
character*100, dimension(nx,ny) :: t
character*100, dimension(nx) :: f
character*100, dimension(ny) :: s
character*100, dimension(nsample) :: sample
character(len=1024) :: fnme
double precision, dimension(nfield, nsample) :: obs
integer :: i,j,jsample,it
character*6, dimension(nfield) :: field_name
double precision val
integer, dimension(:,:), allocatable :: nb_observation

allocate (nb_observation(nfield, nsample))
nb_observation = 0

! gets data from file table into observation array
  do j = 1, ny
    do jsample = 1, nsample
      if (trim(s(j))==trim(sample(jsample))) then
        do i=1, nx
          do it = 1, nfield
            if (trim(ucase(f(i))).eq.trim(field_name(it))) then
              read (t(i,j),*,end=999,err=998) val
              if (obs(it,jsample).lt.-9998.) then
              obs(it,jsample) = val
              nb_observation(it,jsample) = 1
              ! if we want several observations in same location (ex: AHe + 43He)
              ! this has to be commented...
!               else
!               print *, val
!               print *, obs(it,jsample)
!               obs(it,jsample) = obs(it,jsample) + val
!               print *, obs(it,jsample)
!               print *, ''
!               nb_observation(it,jsample) = nb_observation(it,jsample) + 1
              endif
  999       continue
            endif
          enddo
        enddo
      endif
    enddo
  enddo
where (nb_observation.ne.0) obs = obs/nb_observation

deallocate (nb_observation)

!  do jsample = 1, nsample
!  if (obs(1,jsample).lt.0.d0) obs(1,jsample) = obs(1,jsample) + 360.d0
!  enddo

return

998 continue
print*,'Error in reading '//field_name(it)//' for sample '//sample(jsample)
stop 'Wrong format'

end subroutine add_to_obs
