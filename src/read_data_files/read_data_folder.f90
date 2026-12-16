
!----------------------------

subroutine read_data_folder ( folder, echo, xlon1, xlon2, xlat1, xlat2, iproc, nb_inverted_parameters, &
                              nb_observation_thermochronometers, nb_observation_tt_paths, nb_observation_he43, nb_observation_tl, nb_observation_osl, nb_observation_esr)                                          

! subroutines goes throuh the files in forlder "folder" and attempts to read the data in each of them
! This subroutines is called in 'create_pecube_in.f90'

use read_data_module

implicit none

character(len=*), intent(in) :: folder
integer, intent(in) :: echo 
double precision, intent(in) :: xlon1, xlon2, xlat1, xlat2
integer, intent(in) :: iproc, nb_inverted_parameters

character(len=1024) :: fnme
logical french, is_unix
character*100 :: folder2
character*100, dimension(:,:), allocatable :: t
character*100, dimension(:), allocatable :: f,s,sample
integer :: nx,ny,nsample,nfield
integer :: i,j
double precision, dimension(:,:), allocatable :: obs
character*6, dimension(:), allocatable :: field_name
character*4 :: cproc

integer nb_observation_thermochronometers, nb_observation_tt_paths, nb_observation_he43, nb_observation_tl,nb_observation_osl,nb_observation_esr      

if (nb_inverted_parameters.eq.0 .and. echo.gt.0) print*,'---------------------------------------------------------------------------------'                       
if (nb_inverted_parameters.eq.0 .and. echo.gt.0) print*,'-----------------------------Reading data----------------------------------------'
if (nb_inverted_parameters.eq.0 .and. echo.gt.0) print*,'---------------------------------------------------------------------------------'
                                                                                               
nfield = 50
allocate (field_name(nfield))

field_name = (/'LON   ','LAT   ','HEIGHT','AHE   ','DAHE  ','AFT   ','DAFT  ','ZHE   ','DZHE  ', &
'ZFT   ','DZFT  ','KAR   ','DKAR  ','BAR   ','DBAR  ','MAR   ','DMAR  ','HAR   ','DHAR  ', &
'TL1   ','TL2   ','TL3   ','TL4   ','TL5   ','TL6   ','TL7   ','TL8   ','TL9   ','TL10  ', &
'TL11  ','TL12  ','TL13  ','TL14  ','TL15  ','TL16  ','TL17  ','TL18  ','TL19  ','TL20  ', &
'SIZE  ','ASIZE ','AUPPM ', 'ATHPPM','KINAFT','KINAHE','ZUPPM ','ZTHPPM','ZSIZE ','MFTL  ','DMFTL '/) !Maxime

french=.false.

write (cproc,'(i4)') iproc
if (iproc.lt.10) cproc(1:3)='000'
if (iproc.lt.100) cproc(1:2)='00'
if (iproc.lt.1000) cproc(1:1)='0'

! Check Os system
call GetOperatingSystem(is_unix)
if (is_unix) then
    call system ('mkdir -p tmp')
    call system ('ls '//folder//' > tmp/data_lst'//cproc//'.txt')
    if (nb_inverted_parameters.eq.0) then
      print*,'Reading data from folder: ',folder
    endif
else
    call RemoveDirectory(".\tmp")
    call system ('mkdir tmp\')
    !Change slash to backslash
    folder2 = folder
    do i = 1, len_trim(folder2)
        if (folder2(i:i) == '/') then
          ! Replace backslash with forward slash
          folder2(i:i) = '\'
        end if
    end do
    folder2 = trim(folder2)
    call system('dir /b ' // folder2 // ' > tmp\data_lst' // cproc // '.txt')
    if (nb_inverted_parameters.eq.0) then
      print*,'Reading data from folder: ',folder2
    endif
endif



! first find number of samples

nsample = 0
allocate (sample(1000))
if (is_unix) then
    open (8, file='tmp/data_lst'//cproc//'.txt', status='old', err=999)
else
    open (8, file='tmp\data_lst'//cproc//'.txt', status='old', err=999)
endif
  do
  ! Read each csv files stored in data_lst
  read (8,'(a)', end=998) fnme
  if (is_unix) then
    call read_data_files (folder//'/'//fnme, t, nx, ny, f, s)
  else
    call read_data_files (trim(folder2)//'\'//fnme, t, nx, ny, f, s)
  endif
    do i = 1, ny
      do j = 1, nsample
      if (trim(s(i)) == sample(j)) goto 997
      enddo
    nsample = nsample + 1
    sample(nsample) = trim(s(i))
997 continue
    enddo
  deallocate (t,f,s)
  enddo
998 continue
close (8)
999 continue

! second fill the obs array with data from the files
allocate (obs(nfield,nsample))
obs = -9999.

if (is_unix) then
    open (8, file='tmp/data_lst'//cproc//'.txt', status='old', err=996)
else
    open (8, file='tmp\data_lst'//cproc//'.txt', status='old', err=996)
endif

  do
  read (8,'(a)', end=995) fnme
  if (is_unix) then
    call read_data_files (folder//'/'//fnme, t, nx, ny, f, s)
  else
    call read_data_files (trim(folder2)//'\'//fnme, t, nx, ny, f, s)
  endif
  call add_to_obs (t, nx, ny, f, s, obs, sample, nsample, fnme, field_name, nfield)
  deallocate (t,f,s)
  enddo
995 continue
close (8)
996 continue

! third check that data is complete
if (is_unix) then
    if (iproc.eq.0) open (123, file = folder//'_Messages.txt', status = 'unknown')
else
    if (iproc.eq.0) call CheckFileExistence(trim(folder2)//'_Messages.txt')
    if (iproc.eq.0) open (123, file = trim(folder2)//'_Messages.txt', status = 'unknown')
endif
call check_obs (nsample, sample, obs, field_name, nfield, xlon1, xlon2, xlat1, xlat2, iproc)
if (iproc.eq.0) close (123)


! HERE WE WRITE DATA TO PECUBE INPUT FILE
if (is_unix) then
    open (111, file = folder//cproc//'.txt')
    !write (111,*) nsample
      do i = 1, nsample
      write (111,*) (obs(j,i), j = 1, nfield)
      enddo
    close (111)
    ! Maxime - Write obs sample name
    open (112, file = folder//cproc//'samples.txt')
    !write (111,*) nsample
      do i = 1, nsample
      write (112,*) sample(i)
      enddo
    close (112)
    nb_observation_thermochronometers = nsample            

    if (nb_inverted_parameters.eq.0.and.iproc.eq.0 .and. echo.ge.0) print*,'Number of Samples:',nsample

    ! now scans folder for thermal histories
    call read_data_files_for_thermal_histories (folder,cproc, xlon1, xlon2, xlat1, xlat2, nb_inverted_parameters, nb_observation_tt_paths, is_unix)
    ! now scans folder for thermal histories
    call read_data_files_for_43He (folder,cproc, xlon1, xlon2, xlat1, xlat2, nb_inverted_parameters, nb_observation_he43, is_unix)
    ! now scans for TSL data
    call read_data_files_for_TSL (folder,cproc, xlon1, xlon2, xlat1, xlat2, nb_inverted_parameters, nb_observation_tl, is_unix)
    ! now scans for OSL data
    call read_data_files_for_OSL (folder,cproc, xlon1, xlon2, xlat1, xlat2, nb_inverted_parameters, nb_observation_osl, is_unix)
    ! now scans for ESR data
    call read_data_files_for_ESR (folder,cproc, xlon1, xlon2, xlat1, xlat2, nb_inverted_parameters, nb_observation_esr, is_unix) 
    
else
    call CheckFileExistence(trim(folder2)//cproc//'.txt')
    open (111, file = trim(folder2)//cproc//'.txt')
    !write (111,*) nsample
      do i = 1, nsample
      write (111,*) (obs(j,i), j = 1, nfield)
      enddo
    close (111)
    ! Maxime - Write obs sample name
    call CheckFileExistence(trim(folder2)//cproc//'samples.txt')
    open (112, file = trim(folder2)//cproc//'samples.txt')
    !write (111,*) nsample
      do i = 1, nsample
      write (112,*) sample(i)
      enddo
    close (112)
    nb_observation_thermochronometers = nsample            

    if (nb_inverted_parameters.eq.0.and.iproc.eq.0 .and. echo.ge.0) print*,'Number of Samples:',nsample

    ! now scans folder for thermal histories
    call read_data_files_for_thermal_histories (trim(folder2),cproc, xlon1, xlon2, xlat1, xlat2, nb_inverted_parameters, nb_observation_tt_paths, is_unix)
    ! now scans folder for thermal histories
    call read_data_files_for_43He (trim(folder2),cproc, xlon1, xlon2, xlat1, xlat2, nb_inverted_parameters, nb_observation_he43, is_unix)
    ! now scans for TSL data
    call read_data_files_for_TSL (trim(folder2),cproc, xlon1, xlon2, xlat1, xlat2, nb_inverted_parameters, nb_observation_tl, is_unix)
    ! now scans for OSL data
    call read_data_files_for_OSL (trim(folder2),cproc, xlon1, xlon2, xlat1, xlat2, nb_inverted_parameters, nb_observation_osl, is_unix)
    ! now scans for ESR data
    call read_data_files_for_ESR (trim(folder2),cproc, xlon1, xlon2, xlat1, xlat2, nb_inverted_parameters, nb_observation_esr, is_unix)  
endif
                                                                          
deallocate (sample, field_name)

if (nb_inverted_parameters.eq.0 .and. echo.gt.0) then
print*,'---------------------------------------------------------------------------------'
endif

return

end subroutine read_data_folder
