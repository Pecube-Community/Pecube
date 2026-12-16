  
  !----------------------------

  subroutine read_data_files_for_ESR (folder, cproc, xlon1, xlon2, xlat1, xlat2, nb_inverted_parameters, nb_observation, is_unix)

    ! this subroutine finds and reads the TSL data from all files contained in folder
    ! and writes it to unit 111 (the data input file for Pecube)
    
    use read_string_module
    
    implicit none
    
    double precision, intent(in) :: xlon1, xlon2, xlat1, xlat2
    character*(*) :: folder
    integer, intent(in) :: nb_inverted_parameters
    character(len=1024) :: fnme
    integer :: isample
    integer :: nb_observation
    double precision :: lat, lon, height, sample_dose_rate, d0, logs, trap_depth, sigmaet, nn, dnn,imax
    double precision :: GOK_a, GOK_b
    integer :: i,j, ntag
    character*4 cproc
    character*128 tag0(14)
    character*128 sample_names(10000)
    double precision sample_values(13, 10000)
    integer nsamples
    character(len=1024) :: folderOS
    logical is_unix
    character*128 tagSample
    
    ! first count the number of thermal histories in all files
    
    nb_observation = 0
    ntag = 13
    tagSample = 'SAMPLEESR'
    tag0(1)='LON'
    tag0(2)='LAT'
    tag0(3)='HEIGHT'
    tag0(4)='SAMPLE_DOSE_RATE'
    tag0(5)='D0'
    tag0(6)='LOGS'
    tag0(7)='ET'
    tag0(8)='SIGMAET'
    tag0(9)='N/N'
    tag0(10)='DNN'
  tag0(11) = 'a'
  tag0(12) = 'b'
    tag0(13)='Lmax'
    
    if (is_unix) then
        open (8, file='tmp/data_lst'//cproc//'.txt', status='old', err=996)
    else
        open (8, file='tmp\data_lst'//cproc//'.txt', status='old', err=996)
    endif
    do
      read (8,'(a)', end=995) fnme
      ! Check Os system
      if (is_unix) then
        folderOS = trim(folder//'/'//trim(fnme))
      else
        folderOS = trim(folder//'\'//trim(fnme))
      endif
      call read_table(folderOS, tag0, ntag, sample_names, sample_values, nsamples, 10000,tagSample)

      do isample = 1, nsamples
        if (abs(sample_values(8,isample)+9999).gt.tiny(0.d0)) then ! Check for ESR, Name of sample Header is SAMPLEESR
          do j = 1,ntag
            if (abs(sample_values(j,isample)+9999).lt.tiny(0.d0) .and. j.ne.3) then
              if (nb_inverted_parameters.eq.0) print*,'ESR Sample ',trim(sample_names(isample)),' needs the ',trim(tag0(j)),' field'
              stop
            endif
          enddo
          lon = sample_values(1,isample)
          lat = sample_values(2,isample)
          ! print *, 'lat = ', lat, xlat1, xlat2
          ! print *, 'lon = ', lon, xlon1, xlon2
          ! print *, 'Sample Name = ', sample_names(isample)
          ! print *, 'sample_values = ',sample_values(1:10,isample)
          if ((lon - xlon1)*(lon - xlon2).le.0.d0 .and. (lat - xlat1)*(lat - xlat2).le.0.d0) &
            nb_observation = nb_observation + 1
        endif
      enddo
    enddo
    
    995 close (8)
    996 continue
    
    if (nb_inverted_parameters.eq.0) print*,'Number of ESR Ages Data:', nb_observation
    
    if (nb_observation.eq.0) return
    

    open (111, file = folder//cproc//'.txt', access = 'append')
    
    ! then reads the lat, lon, height and TSL data of all samples in all files
    if (is_unix) then
        open (8, file='tmp/data_lst'//cproc//'.txt', status='old', err=994)
    else
        open (8, file='tmp\data_lst'//cproc//'.txt', status='old', err=994)
    endif
    
    do
      read (8,'(a)', end=993) fnme
      ! Check Os system
      if (is_unix) then
        folderOS = trim(folder//'/'//trim(fnme))
      else
        folderOS = trim(folder//'\'//trim(fnme))
      endif
      call read_table(folderOS, tag0, ntag, sample_names, sample_values, nsamples, 10000,tagSample)
      do isample = 1, nsamples
        if (abs(sample_values(8,isample)+9999).gt.tiny(0.d0)) then
          lon = sample_values(1,isample)
          lat = sample_values(2,isample)
          height = sample_values(3,isample)
          if (abs(height+9999.).lt.tiny(height)) height = 0
          sample_dose_rate = sample_values(4,isample)
          d0 = sample_values(5,isample)
          logs = sample_values(6,isample)
          trap_depth = sample_values(7,isample)
          sigmaet = sample_values(8,isample)
          nn = sample_values(9,isample)
          dnn = sample_values(10,isample)
      GOK_a = sample_values(11,isample)
      GOK_b = sample_values(12, isample)
          imax = sample_values(13,isample)
          if ((lon - xlon1)*(lon - xlon2).le.0.d0 .and. (lat - xlat1)*(lat - xlat2).le.0.d0) &
            write (111,*) trim(sample_names(isample)),lon,lat,height,sample_dose_rate,d0,logs,trap_depth,sigmaet,nn,dnn,&
                  GOK_a,GOK_b,imax
        endif
      enddo
    enddo
    
    993 close (8)
    994 continue
    
    close (111)
    
    return
    
    end subroutine read_data_files_for_ESR
