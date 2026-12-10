

!--------------------------------------------------------------------------
subroutine read_observations (run,dataFolder,TotGrains,nsamples,&
        gsize_array,Ug_array,Thg_array,KINAHE,KINAFT,gsizez_array,Ugz_array,Thgz_array,&
        AFT_Obs,AHE_Obs,ZHE_Obs,KAR_Obs,BAR_Obs,MAR_Obs,HAR_Obs,is_unix)

! This subroutine read the TimeTemperature.csv file provided by Pecube,
! and stores the time and temperature vectors.

implicit none
interface read_string

function read_string (unit, istring, jstring) result (out)

integer, intent(in)  :: unit, istring, jstring
character(:), allocatable  :: out

end function read_string

end interface

character*(*) :: run,dataFolder
integer :: nsamples, i, TotGrains,io,cnt, loc
integer :: isample,jsample,izuppm,jzuppm,izthppm,jzthppm,izsize,jzsize
integer :: iauppm,jauppm,iathppm,jathppm,iasize,jasize
integer :: irmr0,jrmr0,ikinAFT,jkinAFT,iahe,jahe,izhe,jzhe,iaft,jaft
integer :: ikar,ibar,imar,ihar,jkar,jbar,jmar,jhar
real gsize_array(TotGrains),Ug_array(TotGrains),Thg_array(TotGrains)
double precision KINAHE(TotGrains), KINAFT(TotGrains)
real gsizez_array(TotGrains),Ugz_array(TotGrains),Thgz_array(TotGrains)
integer AFT_Obs(TotGrains),AHE_Obs(TotGrains),ZHE_Obs(TotGrains)
integer KAR_Obs(TotGrains),BAR_Obs(TotGrains),MAR_Obs(TotGrains)
integer HAR_Obs(TotGrains)
! real,dimension(:),allocatable::AFTOBS,ZHEOBS,ZFTOBS
! real,dimension(:),allocatable::KAROBS,BAROBS,MAROBS
! real,dimension(:),allocatable::HAROBS,FT01OBS,FT02OBS
! real,dimension(:),allocatable::FT03OBS,FT04OBS,FT05OBS
! real,dimension(:),allocatable::FT06OBS,FT07OBS,FT08OBS
! real,dimension(:),allocatable::FT09OBS,FT10OBS,FT11OBS,FT12OBS
! real,dimension(:),allocatable::FT13OBS,FT14OBS,FT15OBS,FT16OBS
! real,dimension(:),allocatable::FT17OBS,FT18OBS,FT19OBS,FT20OBS
logical is_unix

character*100 :: sample, field


! Open input AGE file. it should have been written by Pecube
if (is_unix) then
    open (12,file=run//'/data/'//trim(dataFolder)//'/'//trim(dataFolder)//'.csv',status='old')
else
    open (12,file=run//'\data\'//trim(dataFolder)//'\'//trim(dataFolder)//'.csv',status='old')
endif

!###### Read into the file to store parameters ######
! First line are the headers
! find column of specific label
jsample = 0
call find_string (12, 'SAMPLE', isample, jsample)

loc = 0
if (isample.ne.0) then
    sample=''
    cnt = 0
    do while (trim(sample).ne.'NotFound')
        jsample = jsample + 1
        cnt = cnt + 1
        sample = read_string(12, isample, jsample)
        if (sample.ne.'') then
            if (sample.ne.'NotFound') then
                ! Find grain size
                call find_string (12, 'ASIZE', iasize, jasize)
                ! Find U concentration
                call find_string (12, 'AUPPM', iauppm, jauppm)
                ! Find Th concentration
                call find_string (12, 'ATHPPM', iathppm, jathppm)
                ! Find rmr0 AHE
                call find_string (12, 'KINAHE', irmr0, jrmr0)
                ! Find rmr0 AFT
                call find_string (12, 'KINAFT', ikinAFT, jkinAFT)
                ! Find grain size
                call find_string (12, 'ZSIZE', izsize, jzsize)
                ! Find U concentration
                call find_string (12, 'ZUPPM', izuppm, jzuppm)
                ! Find Th concentration
                call find_string (12, 'ZTHPPM', izthppm, jzthppm)
                ! Find AHe obs
                call find_string (12, 'AHE', iahe, jahe)
                ! Find ZHe obs
                call find_string (12, 'ZHE', izhe, jzhe)
                ! Find AFT obs
                call find_string (12, 'AFT', iaft, jaft)
                ! Find KAr obs
                call find_string (12, 'KAR', ikar, jkar)
                ! Find BAR obs
                call find_string (12, 'BAR', ibar, jbar)
                ! Find MAR obs
                call find_string (12, 'MAR', imar, jmar)
                ! Find HAR obs
                call find_string (12, 'HAR', ihar, jhar)
                
                !  Read zircon grains size
                if (iasize.ne.0) then
                    loc = 1
                    field = read_string(12, iasize, jsample)
                    if (field.eq.'NotFound') goto 110
                    if (field.ne.'') then
                        read(field,*,err=899) gsize_array(cnt)
                    else
                        gsize_array(cnt) = -9999
                    endif
                endif
                110 continue
                ! Read uppm
                if (iauppm.ne.0) then
                    loc = 2
                    field = read_string(12, iauppm, jsample)
                    if (field.eq.'NotFound') goto 111
                    if (field.ne.'') then
                        read(field,*,err=899) Ug_array(cnt)
                    else
                        Ug_array(cnt) = -9999
                    endif
                endif
                111 continue
                ! Read thppm 
                if (iathppm.ne.0) then
                    loc = 3
                    field = read_string(12, iathppm, jsample)
                    if (field.eq.'NotFound') goto 112
                    if (field.ne.'') then
                         read(field,*,err=899) Thg_array(cnt)
                    else
                         Thg_array(cnt) = -9999
                    endif
                endif
                112 continue
                ! Read rmr0 AHE
                if (irmr0.ne.0) then
                    loc = 4
                    field = read_string(12, irmr0, jsample)
                    if (field.eq.'NotFound') goto 113
                    if (field.ne.'') then
                        read(field,*,err=899) KINAHE(cnt)
                    else
                     KINAHE(cnt) = -9999
                    endif
                endif
                113 continue
                ! Read rmr0 AFT
                if (ikinAFT.ne.0) then
                    loc = 5
                    field = read_string(12, ikinAFT, jsample)
                    if (field.eq.'NotFound') goto 114
                    if (field.ne.'') then
                        read(field,*,err=899) KINAFT(cnt)
                    else
                     KINAFT(cnt) = -9999
                    endif
                endif
                114 continue
                ! Read zircon grains size
                if (izsize.ne.0) then
                    loc = 6
                    field = read_string(12, izsize, jsample)
                    if (field.eq.'NotFound') goto 115
                    if (field.ne.'') then
                        read(field,*,err=899) gsizez_array(cnt)
                    else
                        gsizez_array(cnt) = -9999
                    endif
                endif
                115 continue
                ! Read uppm
                if (izuppm.ne.0) then
                    loc = 7
                    field = read_string(12, izuppm, jsample)
                    if (field.eq.'NotFound') goto 116
                    if (field.ne.'') then
                        read(field,*,err=899) Ugz_array(cnt)
                    else
                        Ugz_array(cnt) = -9999
                    endif
                endif
                116 continue
                ! Read thppm 
                if (izthppm.ne.0) then
                    loc = 8
                    field = read_string(12, izthppm, jsample)
                    if (field.eq.'NotFound') goto 117
                     if (field.ne.'') then
                         read(field,*,err=899) Thgz_array(cnt)
                     else
                         Thgz_array(cnt) = -9999
                     endif
                endif
                117 continue
               ! is AHE obs ? 
               if (iahe.ne.0) then
                   loc = 9
                   field = read_string(12, iahe, jsample)
                   if (field.eq.'NotFound') goto 118
                    if (field.ne.'') then
                        AHE_Obs(cnt) = 1
                    else
                        AHE_Obs(cnt) = 0
                    endif
               endif
               118 continue
               ! is ZHE obs ? 
               if (izhe.ne.0) then
                   loc = 10
                   field = read_string(12, izhe, jsample)
                   if (field.eq.'NotFound') goto 119
                    if (field.ne.'') then
                        ZHE_Obs(cnt) = 1
                    else
                        ZHE_Obs(cnt) = 0
                    endif
                endif
                119 continue
               ! is AFT obs ? 
               if (iaft.ne.0) then
                   loc = 11
                   field = read_string(12, iaft, jsample)
                   if (field.eq.'NotFound') goto 120
                    if (field.ne.'') then
                        AFT_Obs(cnt) = 1
                    else
                        AFT_Obs(cnt) = 0
                    endif
               endif
               120 continue
               ! is KAr obs ? 
               if (ikar.ne.0) then
                   loc = 12
                   field = read_string(12, ikar, jsample)
                   if (field.eq.'NotFound') goto 121
                    if (field.ne.'') then
                        KAR_Obs(cnt) = 1
                    else
                        KAR_Obs(cnt) = 0
                    endif
                endif
                121 continue
               ! is BAr obs ? 
               if (ibar.ne.0) then
                   loc = 13
                   field = read_string(12, ibar, jsample)
                   if (field.eq.'NotFound') goto 122
                    if (field.ne.'') then
                        BAR_Obs(cnt) = 1
                    else
                        BAR_Obs(cnt) = 0
                    endif
               endif
               122 continue
               ! is MAr obs ? 
               if (imar.ne.0) then
                   loc = 14
                   field = read_string(12, imar, jsample)
                    if (field.ne.'') then
                        MAR_Obs(cnt) = 1
                    else
                        MAR_Obs(cnt) = 0
                    endif
               endif
               ! is HAr obs ? 
               if (ihar.ne.0) then
                   loc = 15
                   field = read_string(12, ihar, jsample)
                   if (field.eq.'NotFound') goto 123
                    if (field.ne.'') then
                        HAR_Obs(cnt) = 1
                    else
                        HAR_Obs(cnt) = 0
                    endif
               endif
               123 continue
            endif
        endif
    enddo
endif
close(12)

return
    
899 continue
print*,'Error in reading observations at line ',jsample, ' loc = ', loc, ' cnt = ', cnt
stop 'Wrong format'


    
    
end subroutine read_observations
