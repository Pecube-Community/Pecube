
!----------------------------

subroutine read_data_files_for_thermal_histories (folder, cproc, xlon1, xlon2, xlat1, xlat2, nb_inverted_parameters, nb_observation, is_unix)

! this subroutine finds and reads the thermal histories from all files contained in folder
! and writes it to unit 111 (the data input file for Pecube)

use read_string_module

implicit none

double precision, intent(in) :: xlon1, xlon2, xlat1, xlat2
character*(*) :: folder
integer, intent(in) :: nb_inverted_parameters
character(len=1024) :: fnme
integer :: itemph, jtemph, isample, jsample, itimeh, jtimeh, idtemph, jdtemph
integer :: ilat, jlat, ilon, jlon, iheight, jheight
integer :: nb_observation, nb_tt_paths
character*100 :: sample, field
double precision :: lat, lon, height, timeh(10000), temph(10000), dtemph(10000)
integer :: i
character*4 :: cproc
character(len=1024) :: folderOS
logical is_unix

! first count the number of thermal histories in all files

nb_observation = 0

open (8, file='tmp/data_lst'//cproc//'.txt', status='old', err=996)

  do

  read (8,'(a)', end=995) fnme
  ! Check Os system
  if (is_unix) then
    folderOS = trim(folder//'/'//trim(fnme))
  else
    folderOS = trim(folder//'\'//trim(fnme))
  endif
  
  open (9, file = folderOS, status = 'old')
  call find_string (9, 'TIMEH', itimeh, jtimeh)
    if (itimeh.ne.0) then
    call find_string (9, 'SAMPLE', isample, jsample)

      if (isample.ne.0) then
      sample=''
        do while (trim(sample).ne.'NotFound')
        jsample = jsample + 1
        sample = read_string(9, isample, jsample)
        if (sample.ne.''.and.sample.ne.'NotFound') then
        call find_string (9, 'LAT', ilat, jlat)
          if (ilat.eq.0) then
          print*,'Need LAT to locate sample ',sample,' in file ',trim(folderOS)
          stop
          endif
        field = read_string(9, ilat, jsample)
        read(field,*) lat
        call find_string (9, 'LON', ilon, jlon)
          if (ilon.eq.0) then
          print*,'Need LON to locate sample ',sample,' in file ',trim(folderOS)
          stop
          endif
        field = read_string(9, ilon, jsample)
        read(field,*) lon
!        if (lon.lt.0.d0) lon = lon + 360.d0
        if ((lon - xlon1)*(lon - xlon2).le.0.d0 .and. (lat - xlat1)*(lat - xlat2).le.0.d0) nb_observation = nb_observation + 1
        endif
        enddo
      endif
    endif

  close (9)
  enddo

995 close (8)
996 continue

if (nb_inverted_parameters.eq.0) print*,'Number of Thermal Histories:',nb_observation

if (nb_observation.eq.0) return

open (111, file = folder//cproc//'.txt', access = 'append')

! then reads the lat, lon, height and thermal histories of all samples in all files

open (8, file='tmp/data_lst'//cproc//'.txt', status='old', err=994)

  do

  read (8,'(a)', end=993) fnme
  ! Check Os system
  if (is_unix) then
    folderOS = trim(folder//'/'//trim(fnme))
  else
    folderOS = trim(folder//'\'//trim(fnme))
  endif
  open (9, file = folderOS, status = 'old')
  call find_string (9, 'SAMPLE', isample, jsample)
  call find_string (9, 'TIMEH', itimeh, jtimeh)
  call find_string (9, 'TEMPH', itemph, jtemph)
  call find_string (9, 'DTEMPH', idtemph, jdtemph)
  call find_string (9, 'LAT', ilat, jlat)
    if (ilat.eq.0) then
    print*,'Need LAT to locate sample ',sample,' in file ',trim(folderOS)
    stop
    endif
  field = read_string(9, ilat, jsample+1)
  read(field,*) lat
  call find_string (9, 'LON', ilon, jlon)
    if (ilon.eq.0) then
    print*,'Need LON to locate sample ',sample,' in file ',trim(folderOS)
    stop
    endif
  field = read_string(9, ilon, jsample+1)
  read(field,*) lon
!  if (lon.lt.0.d0) lon = lon + 360.d0

    if (itimeh.ne.0) then
    call find_string (9, 'SAMPLE', isample, jsample)

      if (itemph.eq.0) then
      print*,'Found TIMEH field but not TEMPH field in file ',trim(folderOS)
      stop
      endif

      if (isample.ne.0) then
      sample=''
      nb_tt_paths=0

        do while (trim(sample).ne.'NotFound')
        jsample = jsample + 1
        sample = read_string(9, isample, jsample)

          if (sample.ne.'') then
            if (nb_tt_paths.ne.0) then
            if ((lon - xlon1)*(lon - xlon2).le.0.d0 .and. (lat - xlat1)*(lat - xlat2).le.0.d0) &
              write (111,*) lon,lat,height,nb_tt_paths,(timeh(i),temph(i),dtemph(i),i=1,nb_tt_paths)
            endif
            if (sample.ne.'NotFound') then
            call find_string (9, 'LAT', ilat, jlat)
              if (ilat.eq.0) then
              print*,'Need LAT to locate sample ',sample,' in file ',trim(folderOS)
              stop
              endif
            field = read_string(9, ilat, jsample)
            read(field,*) lat
            call find_string (9, 'LON', ilon, jlon)
              if (ilon.eq.0) then
              print*,'Need LON to locate sample ',sample,' in file ',trim(folderOS)
              stop
              endif
            field = read_string(9, ilon, jsample)
            read(field,*) lon
!            if (lon.lt.0.d0) lon = lon + 360.d0
            call find_string (9, 'HEIGHT', iheight, jheight)
            height = 0.
              if (iheight.ne.0) then
              field = read_string(9, iheight, jsample)
              read(field,*) height
              endif
            nb_tt_paths = 0
            endif
          endif

        field = read_string(9, itimeh, jsample)
          if (field.ne.''.and.field.ne.'NotFound') then
          nb_tt_paths = nb_tt_paths + 1
          field = read_string(9, itimeh, jsample)
          read (field,*,err=999) timeh(nb_tt_paths)
          field = read_string(9, itemph, jsample)
          read (field,*,err=998) temph(nb_tt_paths)
            if (idtemph.ne.0) then
            field = read_string(9, idtemph, jsample)
            read (field,*,err=997) dtemph(nb_tt_paths)
            else
            dtemph(nb_tt_paths) = temph(nb_tt_paths)*0.1d0
            endif
          endif

        enddo

      endif

    endif

  close (9)
  enddo

993 close (8)
994 continue

close (111)

return

999 continue
print*,'Error in reading time value in temperature history in file '//trim(folder//'/'//fnme)//' at line ',jsample
stop 'Wrong format'

998 continue
print*,'Error in reading temperature value in temperature history in file '//trim(folder//'/'//fnme)//' at line ',jsample
stop 'Wrong format'

997 continue
print*,'Error in reading temperature uncertainty in temperature history in file '//trim(folder//'/'//fnme)//' at line ',jsample
stop 'Wrong format'

end subroutine read_data_files_for_thermal_histories
