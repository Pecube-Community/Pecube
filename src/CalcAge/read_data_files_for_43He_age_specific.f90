


!---------------------------------------------------------------------------------------------------
subroutine read_data_files_for_43He_age_specific (folder, nb_observation, is_unix, run, sample_list,&
    size43,age43,dage43,UPPM43, THPPM43, RMR043, nb_step_max, temph,durh,rel,drel,arel,darel)

! this subroutine finds and reads the thermal histories from all files contained in folder
! and writes it to unit 111 (the data input file for Pecube)
! temph: temperature at steps (°C)
! durh: duration of step (h)
! rel: cumsum3He ratio od steps
! drel: uncertainty on rel
! arel: Rs/Rb ratio od steps
! darel: uncertainty on arel

use read_string_module

implicit none

character*(*) :: folder,run
character(len=1024) :: fnme
integer :: idurh, jdurh, itemph, jtemph, irel, jrel, idrel, jdrel, iarel, jarel, idarel, jdarel
integer :: ilat, jlat, ilon, jlon, iheight, jheight, iage, jage, idage, jdage, isize, jsize, isample, jsample
integer :: nb_observation, nb_tt_paths, iuppm, juppm, ithppm, jthppm, irmr0, jrmr0, nb_step_max
character*100 :: sample, field,sample_prev
double precision :: lat, lon
double precision, dimension(nb_step_max,nb_observation) :: temph,durh,rel,drel,arel,darel
real UPPM43(nb_observation), THPPM43(nb_observation), RMR043(nb_observation),age43(nb_observation),dage43(nb_observation),size43(nb_observation)
integer :: i,ksample, countSample
character(len=1024) :: folderOS
logical is_unix
character(len=20), dimension(nb_observation) :: sample_list

countSample = 0
fnme = 'He43_data.csv'

! Open input 4He/3He file. it should have been written by Pecube
if (is_unix) then
    open (9,file=run//'/data/'//trim(folder)//'/'//trim(fnme),status='old')
else
    open (9,file=run//'\data\'//trim(folder)//'\'//trim(fnme),status='old')
endif

! find sample line, heating schedule, and gas released data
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
    print*,'Found DUR43 field but not TEMP43 field in file ',trim(folder)
    stop
 endif

 if (isample.ne.0) then
    sample=''
    sample_prev = ''
    nb_tt_paths=0
    ! Loop until the end of file
    do while (trim(sample).ne.'NotFound')
     jsample = jsample + 1
     sample = read_string(9, isample, jsample)
     if (trim(sample).ne.trim(sample_prev).and.sample.ne.'NotFound') then
        countSample = countSample +1
        ! Write data in temporary file
        sample_list(countSample) = trim(sample)
        ! if (nb_tt_paths.ne.0) then
        
        ! endif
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
      read(field,*,err=899) size43(countSample)
      ! Read age
      field = read_string(9, iage, jsample)
      read(field,*,err=898) age43(countSample)
      ! Maxime - read UPPM
      field = read_string(9, iuppm, jsample)
      read(field,*,err=900) UPPM43(countSample)
      ! Maxime - read THPPM
      field = read_string(9, ithppm, jsample)
      read(field,*,err=901) THPPM43(countSample)
      ! Maxime - read RMR0
      field = read_string(9, irmr0, jsample)
      read(field,*,err=902) RMR043(countSample)
      ! Read error age
      dage43 = age43*0.1d0
      if (idage.ne.0) then
        field = read_string(9, idage, jsample)
        read(field,*,err=897) dage43(countSample)
      endif
      ! Read duration
      field = read_string(9, idurh, jsample)
      if (field.ne.''.and.field.ne.'NotFound') then
        nb_tt_paths = nb_tt_paths + 1
        field = read_string(9, idurh, jsample)
        read (field,*,err=896) durh(nb_tt_paths,countSample)
        ! Read temperature
        field = read_string(9, itemph, jsample)
        read (field,*,err=895) temph(nb_tt_paths,countSample)
        ! Read release 3He
        field = read_string(9, irel, jsample)
        read (field,*,err=894) rel(nb_tt_paths,countSample)
        ! Read error release 3He
        if (idrel.ne.0) then
            field = read_string(9, idrel, jsample)
            read (field,*,err=893) drel(nb_tt_paths,countSample)
        else
            drel(nb_tt_paths,countSample) = rel(nb_tt_paths,countSample)*0.1d0
        endif
        ! Read release 4He
        field = read_string(9, iarel, jsample)
        read (field,*,err=892) arel(nb_tt_paths,countSample)
        ! Read error release 4He
        if (idarel.ne.0) then
            field = read_string(9, idarel, jsample)
            read (field,*,err=891) darel(nb_tt_paths,countSample)
        else
            darel(nb_tt_paths,countSample) = arel(nb_tt_paths,countSample)*0.1d0
        endif
      endif
     endif

    enddo

 endif

endif

close (9)

994 continue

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

end subroutine read_data_files_for_43He_age_specific
