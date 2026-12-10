

!---------------------------------------------------------------------------------------------------
subroutine get_number_43He (dataFolder, nobs, is_unix, run, nhist)

use read_string_module

implicit none

character*(*) :: dataFolder,run
character(len=1024) :: fnme
integer :: isample, jsample, idurh, jdurh
integer :: nobs
integer, dimension(50) :: nhist
character*100 :: sample,sample_prev,field
character(len=1024) :: folderOS
logical is_unix

! first count the number of 43 samples in all files

nobs = 0
nhist = 0 ! Number os heating step for each spectrum

! Open input 4He/3He file. it should have been written by Pecube
if (is_unix) then
    open (9,file=run//'/data/'//trim(dataFolder)//'/He43_data.csv',status='old')
else
    open (9,file=run//'\data\'//trim(dataFolder)//'\He43_data.csv',status='old')
endif

! Find the location of SAMPLE field
call find_string (9, 'SAMPLE', isample, jsample)
call find_string (9, 'DUR43', idurh, jdurh)

if (isample.ne.0) then ! if found
    sample=''
    sample_prev = ''
    ! Read sample names
    do while (trim(sample).ne.'NotFound')
     jsample = jsample + 1
     ! Read sample ID
     sample = read_string(9, isample, jsample)
     if (trim(sample).eq.trim(sample_prev)) goto 888
     sample_prev = sample
     ! If reading is a success add sample to count
     if (sample.ne.''.and.sample.ne.'NotFound') then
        nobs = nobs + 1
     endif 
     888   continue
     ! Read duration
     field = read_string(9, idurh, jsample)
     if (field.ne.''.and.field.ne.'NotFound') then
        nhist(nobs) = nhist(nobs) + 1
     endif
    enddo ! end do while
endif

close (9) ! close 43He input file

if (nobs.eq.0) return ! No 4He/3He data found

end subroutine get_number_43He
