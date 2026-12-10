
!----------------------------

! Here we run a few tests on the data to make sure that they can be localized, that each data has its uncertainty and that
! uncertainty has its data

subroutine check_obs (nsample, sample, obs, field_name, nfield, xlon1, xlon2, xlat1, xlat2, iproc)

integer :: nsample, nfield
double precision, dimension(nfield,nsample) :: obs
double precision, intent(in) :: xlon1, xlon2, xlat1, xlat2

integer :: jsample, i, it
character*6, dimension(nfield) :: field_name
character*100, dimension(nsample) :: sample

! remove samples that are not in the Pecube box defined by xlon1, xlon2, xlat1, xlat2
1111 continue
  do jsample = 1, nsample
    if ((obs(1,jsample)-xlon1)*(obs(1,jsample)-xlon2).gt.0.d0 .or. &
        (obs(2,jsample)-xlat1)*(obs(2,jsample)-xlat2).gt.0.d0) then
      if (iproc.eq.0) write (123,'(a)') 'Warning: sample '//trim(sample(jsample))//' Outside lat-lon box for this Pecube run'
      if (iproc.eq.0) write (123,'(a)') 'Lat-Lon:'
      if (iproc.eq.0) write (123,*) obs(2,jsample), obs(1,jsample)
      if (iproc.eq.0) write (123,'(a)') 'Bounds:'
      if (iproc.eq.0) write (123,*) xlat1, xlat2, xlon1, xlon2
      do isample = jsample, nsample - 1
        obs(:,isample) = obs(:,isample + 1)
        sample(isample) = sample(isample + 1)
      enddo
      nsample = nsample - 1
    goto 1111
    endif
  enddo

! sends warning and error messages

  do jsample = 1, nsample
    if (obs(1,jsample).lt.-9998..and.iproc.eq.0) write (123,'(a)') 'Error: NO LONGITUDE, cannot use sample '&
                                //trim(sample(jsample))//' that is not located'
    if (obs(2,jsample).lt.-9998..and.iproc.eq.0) write (123,'(a)') 'Error: NO LATITUDE, cannot use sample '&
                                //trim(sample(jsample))//' that is not located'
    if (obs(3,jsample).lt.-9998..and.iproc.eq.0) write (123,'(a)') 'Warning: No Height provided, set to zero for sample '&
                                //trim(sample(jsample))
    do i = 4, 19, 2
      if (obs(i,jsample).gt.-9998. .and. obs(i+1,jsample).lt.-9998..and.iproc.eq.0) write (123,'(a)') &
       'Warning: Adding uncertainty for ' &
       //field_name(i)//' in sample '//trim(sample(jsample))
      if (obs(i,jsample).lt.-9998. .and. obs(i+1,jsample).gt.-9998..and.iproc.eq.0) write (123,'(a)') &
       'Error: Uncertainty is specified' &
       //'but not data for '//field_name(i)//' in sample '//trim(sample(jsample))
    enddo
  enddo

! normalizes track distributions
  do jsample = 1, nsample
    if (maxval(obs(20:39,jsample)).gt.0.d0) then
      where (obs(20:39,jsample).lt.-9998.) obs(20:39,jsample)=0.d0
      obs(20:39,jsample)=obs(20:39,jsample)/sum(obs(20:39,jsample))
    endif
  enddo

! set height to 0 and size to 100 if not given
  do jsample = 1, nsample
    if (obs(3,jsample).lt.-9998.) obs(3,jsample) = 0.d0
    if (obs(40,jsample).lt.-9998.) obs(40,jsample) = 100.d0
  enddo

! stop execution if errors detected

  do jsample = 1, nsample
    if (obs(1,jsample).lt.-9998.) then
    print*,'Error: NO LONGITUDE, cannot use sample '//trim(sample(jsample))//' that is not located'
    stop
    endif
    if (obs(2,jsample).lt.-9998.) then
    print*,'Error: NO LATITUDE, cannot use sample '//trim(sample(jsample))//' that is not located'
    stop
    endif
    do i = 4, 19, 2
    if (obs(i,jsample).gt.-9998. .and. obs(i+1,jsample).lt.-9998.) obs(i+1,jsample) = obs(i,jsample)/10.d0
      if (obs(i,jsample).lt.-9998. .and. obs(i+1,jsample).gt.-9998.) then
      print*, 'Error: Uncertainty is specified but data not for '//field_name(i)//' in sample '//trim(sample(jsample))
      stop
      endif
    enddo
  enddo

end subroutine check_obs
