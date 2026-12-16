
!----------------------------

subroutine read_data_files_for_43He (folder, cproc, xlon1, xlon2, xlat1, xlat2, nb_inverted_parameters, nb_observation, is_unix)

! this subroutine finds and reads the thermal histories from all files contained in folder
! and writes it to unit 111 (the data input file for Pecube)

use read_string_module

implicit none

double precision, intent(in) :: xlon1, xlon2, xlat1, xlat2
character*(*) :: folder
integer, intent(in) :: nb_inverted_parameters
character(len=1024) :: fnme
integer :: idurh, jdurh, itemph, jtemph, irel, jrel, idrel, jdrel, iarel, jarel, idarel, jdarel
integer :: ilat, jlat, ilon, jlon, iheight, jheight, iage, jage, idage, jdage, isize, jsize, isample, jsample
integer :: nb_observation, nb_tt_paths, iuppm, juppm, ithppm, jthppm, irmr0, jrmr0
character*100 :: sample, field,sample_prev
double precision :: lat, lon, height,size43,age,dage
double precision :: temph(10000),durh(10000),rel(10000),drel(10000),arel(10000),darel(10000)
real UPPM, THPPM, RMR0 ! Maxime
integer :: i,ksample
character*4 :: cproc
character(len=1024) :: folderOS
logical is_unix

! first count the number of 43 samples in all files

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
  call find_string (9, 'DUR43', idurh, jdurh)
    if (idurh.ne.0) then
    ! Find the location of SAMPLE field
    call find_string (9, 'SAMPLE', isample, jsample)
      if (isample.ne.0) then
      sample=''
      sample_prev = ''
        do while (trim(sample).ne.'NotFound')
          jsample = jsample + 1
          ! Read sample ID
          sample = read_string(9, isample, jsample)
          if (trim(sample).eq.trim(sample_prev)) goto 888
          sample_prev = sample
          ! If reading is a success
          if (sample.ne.''.and.sample.ne.'NotFound') then
            ! Find latitude
            call find_string (9, 'LAT', ilat, jlat)
            if (ilat.eq.0) then
              print*,'Need LAT to locate sample ',sample,' in file ',trim(folderOS)
              stop
            endif
            ! Read latitude
            field = read_string(9, ilat, jsample)
            read(field,*) lat
            ! Find longitude
            call find_string (9, 'LON', ilon, jlon)
            if (ilon.eq.0) then
              print*,'Need LON to locate sample ',sample,' in file ',trim(folderOS)
              stop
            endif
           ! Read longitude
           field = read_string(9, ilon, jsample)
           read(field,*) lon
!          if (lon.lt.0.d0) lon = lon + 360.d0
           if ((lon - xlon1)*(lon - xlon2).le.0.d0 .and. (lat - xlat1)*(lat - xlat2).le.0.d0) nb_observation = nb_observation + 1
          endif !end sample.ne.''
888     continue
        enddo ! end do while
      endif
    endif

  close (9)
  enddo

995 close (8)
996 continue

if (nb_inverted_parameters.eq.0) print*,'Number of 43He Age Data:',nb_observation

if (nb_observation.eq.0) return

open (111, file = folder//cproc//'.txt', access = 'append')

! then reads the lat, lon, height and 43He data of all samples in all files

open (8, file='tmp/data_lst'//cproc//'.txt', status='old', err=994)


  do

    read (8,'(a)', end=993) fnme
    ! Check Os system
      if (is_unix) then
        folderOS = trim(folder//'/'//trim(fnme))
      else
        folderOS = trim(folder//'\'//trim(fnme))
      endif
    ! find sample line, heating schedule, and gas released data
    open (9, file = folderOS, status = 'old')
    call find_string (9, 'SAMPLE', isample, jsample)
    call find_string (9, 'DUR43', idurh, jdurh)
    call find_string (9, 'TEMP43', itemph, jtemph)
    call find_string (9, 'rel', irel, jrel) ! Maxime
    call find_string (9, 'drel', idrel, jdrel) !Maxime
    call find_string (9, 'arel', iarel, jarel)
    call find_string (9, 'darel', idarel, jdarel)

    if (idurh.ne.0) then
      call find_string (9, 'SAMPLE', isample, jsample)

      if (itemph.eq.0) then
        print*,'Found DUR43 field but not TEMP43 field in file ',trim(folderOS)
        stop
      endif

      if (isample.ne.0) then
        sample=''
        sample_prev = ''
        nb_tt_paths=0

        do while (trim(sample).ne.'NotFound')
          jsample = jsample + 1
          sample = read_string(9, isample, jsample)
          if (trim(sample).ne.trim(sample_prev).or.sample.eq.'NotFound') then
              ! Write data in temporary file
              if (nb_tt_paths.ne.0) then
                if ((lon - xlon1)*(lon - xlon2).le.0.d0 .and. (lat - xlat1)*(lat - xlat2).le.0.d0) then
                  write (111,*) sample_prev,lon,lat,height,size43,age,dage,nb_tt_paths,UPPM,THPPM,RMR0,&
                  (temph(i),durh(i),rel(i),drel(i),arel(i),darel(i),i=1,nb_tt_paths) ! Maxime added UPPM and THPPM
                endif
              endif
              nb_tt_paths = 0 
          endif
          sample_prev = sample
          if (trim(sample).ne.''.and.trim(sample).ne.'NotFound') then
              ! index Latitude
              call find_string (9, 'LAT', ilat, jlat)
              if (ilat.eq.0) then
                print*,'Need LAT to locate sample ',sample,' in file ',trim(folderOS)
                stop
              endif
              ! index Longitude
              call find_string (9, 'LON', ilon, jlon)
              if (ilat.eq.0) then
                print*,'Need LON to locate sample ',sample,' in file ',trim(folderOS)
                stop
              endif
              ! index grain size
              call find_string (9, 'SIZE', isize, jsize)
              if (isize.eq.0) then
                print*,'Need GRAIN SIZE for 43He data in sample ',sample,' in file ',trim(folderOS)
                stop
              endif
              ! index Age
              call find_string (9, 'AGE43', iage, jage)
              if (iage.eq.0) then
                print*,'Need AGE43 for 43He data in sample ',sample,' in file ',trim(folderOS)
                stop
              endif
              ! Maxime - Find U concentration
              call find_string (9, 'UPPM', iuppm, juppm)
              if (iuppm.eq.0) then
                print*,'Need UPPM for 43He data in sample ',sample,' in file ',trim(folderOS)
                stop
              endif
              ! Maxime - Find Th concentration
              call find_string (9, 'THPPM', ithppm, jthppm)
              if (ithppm.eq.0) then
                print*,'Need THPPM for 43He data in sample ',sample,' in file ',trim(folderOS)
                stop
              endif
              ! Maxime - Find RMR0 concentration
              call find_string (9, 'KINAHE', irmr0, jrmr0)
              if (irmr0.eq.0) then
                 print*,'Need KINAHE for 43He data in sample ',sample,' in file ',trim(folderOS)
                 stop
              endif
              ! index elevation
              call find_string (9, 'HEIGHT', iheight, jheight)
              ! index Error age
              call find_string (9, 'DAGE43', idage, jdage)
              ! Read latitude
              field = read_string(9, ilat, jsample)
              read(field,*) lat
              ! Read longitude
              field = read_string(9, ilon, jsample)
              read(field,*) lon
              ! Read grian size
              field = read_string(9, isize, jsample)
              read(field,*,err=899) size43
              ! Read age
              field = read_string(9, iage, jsample)
              read(field,*,err=898) age
              ! Maxime - read UPPM
              field = read_string(9, iuppm, jsample)
              read(field,*,err=900) UPPM
              ! Maxime - read THPPM
              field = read_string(9, ithppm, jsample)
              read(field,*,err=901) THPPM
              ! Maxime - read RMR0
              field = read_string(9, irmr0, jsample)
              read(field,*,err=902) RMR0
              ! Read Elevation
              height = 0.
              if (iheight.ne.0) then
                field = read_string(9, iheight, jsample)
                read(field,*) height
              endif
              ! Read error age
              dage = age*0.1d0
              if (idage.ne.0) then
                field = read_string(9, idage, jsample)
                read(field,*,err=897) dage
              endif
              ! Read duration
              field = read_string(9, idurh, jsample)
              if (field.ne.''.and.field.ne.'NotFound') then
                nb_tt_paths = nb_tt_paths + 1
                field = read_string(9, idurh, jsample)
                read (field,*,err=896) durh(nb_tt_paths)
                ! Read temperature
                field = read_string(9, itemph, jsample)
                read (field,*,err=895) temph(nb_tt_paths)
                ! Read release 3He
                field = read_string(9, irel, jsample)
                read (field,*,err=894) rel(nb_tt_paths)
                ! Read error release 3He
                if (idrel.ne.0) then
                  field = read_string(9, idrel, jsample)
                  read (field,*,err=893) drel(nb_tt_paths)
                else
                  drel(nb_tt_paths) = rel(nb_tt_paths)*0.1d0
                endif
                ! Read release 4He
                field = read_string(9, iarel, jsample)
                read (field,*,err=892) arel(nb_tt_paths)
                ! Read error release 4He
                if (idarel.ne.0) then
                  field = read_string(9, idarel, jsample)
                  read (field,*,err=891) darel(nb_tt_paths)
                else
                  darel(nb_tt_paths) = arel(nb_tt_paths)*0.1d0
                endif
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

902 continue
print*,'Error in reading RMR0 concentration in 43He data in file '//trim(folder//'/'//fnme)//' at line ',jsample
stop 'Wrong format'

901 continue
print*,'Error in reading Th concentration in 43He data in file '//trim(folder//'/'//fnme)//' at line ',jsample
stop 'Wrong format'

900 continue
print*,'Error in reading U concentration in 43He data in file '//trim(folder//'/'//fnme)//' at line ',jsample
stop 'Wrong format'

899 continue
print*,'Error in reading grain size in 43He data in file '//trim(folder//'/'//fnme)//' at line ',jsample
stop 'Wrong format'

898 continue
print*,'Error in reading 43He age in file '//trim(folder//'/'//fnme)//' at line ',jsample
stop 'Wrong format'

897 continue
print*,'Error in reading uncertainty in 43He age in file '//trim(folder//'/'//fnme)//' at line ',jsample
stop 'Wrong format'

896 continue
print*,'Error in reading 43He heating step duration in file '//trim(folder//'/'//fnme)//' at line ',jsample
stop 'Wrong format'

895 continue
print*,'Error in reading 43He heating step temperature in file '//trim(folder//'/'//fnme)//' at line ',jsample
stop 'Wrong format'

894 continue
print*,'Error in reading percent gas released in 43He data in file '//trim(folder//'/'//fnme)//' at line ',jsample
stop 'Wrong format'

893 continue
print*,'Error in reading uncertainty in percent gas released in 43He data in file '//trim(folder//'/'//fnme)//' at line ',jsample
stop 'Wrong format'

892 continue
print*,'Error in reading age gas released in 43He data in file '//trim(folder//'/'//fnme)//' at line ',jsample
stop 'Wrong format'

891 continue
print*,'Error in reading uncertainty in age gas released in 43He data in file '//trim(folder//'/'//fnme)//' at line ',jsample
stop 'Wrong format'

end subroutine read_data_files_for_43He
