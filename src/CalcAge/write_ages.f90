


!--------------------------------------------------------------------------
subroutine write_ages (run,ntime,nsamples,ageAHe_array,ageAFT_array,ageZHe_array,&
        AHe_flag,AFT_flag,KAr_flag,BAr_flag,MAr_flag,HAr_flag,AnnModel,ZHe_flag,&
        ageKAr_array,ageBAr_array,ageMAr_array,ageHAr_array,MFTL_array,DMFTL_array,is_unix)

! This subroutine read the TimeTemperature.csv file provided by Pecube,
! and stores the time and temperature vectors.
implicit none
character*(*) :: run
integer nsamples, i, ntime, TotGrains,io
integer AHe_flag,AFT_flag,ZHe_flag,AnnModel
integer KAr_flag,BAr_flag,MAr_flag,HAr_flag
real ageAHe_array(nsamples),ageAFT_array(nsamples),ageZHe_array(nsamples)
real ageKAr_array(nsamples),ageBAr_array(nsamples),ageMAr_array(nsamples)
real ageHAr_array(nsamples), MFTL_array(nsamples), DMFTL_array(nsamples)
character*50,dimension(:),allocatable::SAMPLE
double precision,dimension(:),allocatable::LON,LAT,HeightObs,HeightPred,AHEOBS,AHEPred
double precision,dimension(:),allocatable::AFTOBS,AFTPRED,ZHEOBS,ZHEPRED,ZFTOBS,ZFTPRED
double precision,dimension(:),allocatable::KAROBS,KARPRED,BAROBS,BARPRED,MAROBS,MARPRED
double precision,dimension(:),allocatable::HAROBS,HARPRED,MFTLOBS,MFTLPRED,DMFTLOBS,DMFTLPRED
double precision,dimension(:),allocatable::FT01OBS,FT01PRED,FT02OBS,FT02PRED
double precision,dimension(:),allocatable::FT03OBS,FT03PRED,FT04OBS,FT04PRED,FT05OBS,FT05PRED
double precision,dimension(:),allocatable::FT06OBS,FT06PRED,FT07OBS,FT07PRED,FT08OBS,FT08PRED
double precision,dimension(:),allocatable::FT09OBS,FT09PRED,FT10OBS,FT10PRED,FT11OBS,FT11PRED,FT12OBS,FT12PRED
double precision,dimension(:),allocatable::FT13OBS,FT13PRED,FT14OBS,FT14PRED,FT15OBS,FT15PRED,FT16OBS,FT16PRED
double precision,dimension(:),allocatable::FT17OBS,FT17PRED,FT18OBS,FT18PRED,FT19OBS,FT19PRED,FT20OBS,FT20PRED
logical is_unix

! Open CompareAGE file. it should have been written by Pecube
open (13,file=run//'/output/CompareAGE.csv',status='old')

! Allocate arrays
allocate  (SAMPLE(nsamples),LON(nsamples),LAT(nsamples),HeightObs(nsamples),HeightPred(nsamples),AHEOBS(nsamples),&
    AHEPred(nsamples),AFTOBS(nsamples),AFTPRED(nsamples),ZHEOBS(nsamples),ZHEPRED(nsamples),&
    ZFTOBS(nsamples),ZFTPRED(nsamples),KAROBS(nsamples),KARPRED(nsamples),BAROBS(nsamples),BARPRED(nsamples),&
    MAROBS(nsamples),MARPRED(nsamples),HAROBS(nsamples),HARPRED(nsamples),MFTLOBS(nsamples),MFTLPRED(nsamples),&
    DMFTLOBS(nsamples),DMFTLPRED(nsamples),&
    FT01OBS(nsamples),FT01PRED(nsamples),&
    FT02OBS(nsamples),FT02PRED(nsamples),FT03OBS(nsamples),FT03PRED(nsamples),FT04OBS(nsamples),&
    FT04PRED(nsamples),FT05OBS(nsamples),FT05PRED(nsamples),FT06OBS(nsamples),FT06PRED(nsamples),&
    FT07OBS(nsamples),FT07PRED(nsamples),FT08OBS(nsamples),FT08PRED(nsamples),FT09OBS(nsamples),&
    FT09PRED(nsamples),FT10OBS(nsamples),FT10PRED(nsamples),FT11OBS(nsamples),FT11PRED(nsamples),&
    FT12OBS(nsamples),FT12PRED(nsamples),FT13OBS(nsamples),FT13PRED(nsamples),FT14OBS(nsamples),&
    FT14PRED(nsamples),FT15OBS(nsamples),FT15PRED(nsamples),FT16OBS(nsamples),FT16PRED(nsamples),&
    FT17OBS(nsamples),FT17PRED(nsamples),FT18OBS(nsamples),FT18PRED(nsamples),FT19OBS(nsamples),&
    FT19PRED(nsamples),FT20OBS(nsamples),FT20PRED(nsamples))
    
AHEOBS = -9999
AHEPRED = -9999
AFTOBS = -9999
AFTPRED = -9999
ZHEOBS = -9999
ZHEPRED = -9999
ZFTOBS = -9999
ZFTPRED = -9999
KAROBS = -9999
KARPRED = -9999
BAROBS = -9999
BARPRED = -9999
MAROBS = -9999
MARPRED = -9999
HAROBS = -9999
HARPRED = -9999
MFTLOBS = -9999
MFTLPRED = -9999
DMFTLOBS = -9999
DMFTLPRED = -9999

!###### Read into the file to store parameters ######
! First line are the headers
! Sample, 'LON','LAT','HEIGHTOBS','HEIGHTPRED', &
!     'AHEOBS','AHEPRED','AFTOBS','AFTPRED','ZHEOBS','ZHEPRED','ZFTOBS','ZFTPRED', &
!     'KAROBS','KARPRED','BAROBS','BARPRED','MAROBS','MARPRED','HAROBS','HARPRED', &
!     'FT01OBS','FT01PRED','FT02OBS','FT02PRED','FT03OBS','FT03PRED','FT04OBS','FT04PRED', &
!     'FT05OBS','FT05PRED','FT06OBS','FT06PRED','FT07OBS','FT07PRED','FT08OBS','FT08PRED', &
!     'FT09OBS','FT09PRED','FT10OBS','FT10PRED','FT11OBS','FT11PRED','FT12OBS','FT12PRED', &
!     'FT13OBS','FT13PRED','FT14OBS','FT14PRED','FT15OBS','FT15PRED','FT16OBS','FT16PRED', &
!     'FT17OBS','FT17PRED','FT18OBS','FT18PRED','FT19OBS','FT19PRED','FT20OBS','FT20PRED'
read (13,*) 
do i=1,nsamples
    read (13,*,iostat=io) SAMPLE(i),LON(i),LAT(i),HeightObs(i),HeightPred(i),AHEOBS(i),&
        AHEPRED(i),AFTOBS(i),AFTPRED(i),ZHEOBS(i),ZHEPRED(i),&
        ZFTOBS(i),ZFTPRED(i),KAROBS(i),KARPRED(i),BAROBS(i),BARPRED(i),&
        MAROBS(i),MARPRED(i),HAROBS(i),HARPRED(i),MFTLOBS(i),MFTLPRED(i),&
        DMFTLOBS(i),DMFTLPRED(i),FT01OBS(i),FT01PRED(i),&
        FT02OBS(i),FT02PRED(i),FT03OBS(i),FT03PRED(i),FT04OBS(i),&
        FT04PRED(i),FT05OBS(i),FT05PRED(i),FT06OBS(i),FT06PRED(i),&
        FT07OBS(i),FT07PRED(i),FT08OBS(i),FT08PRED(i),FT09OBS(i),&
        FT09PRED(i),FT10OBS(i),FT10PRED(i),FT11OBS(i),FT11PRED(i),&
        FT12OBS(i),FT12PRED(i),FT13OBS(i),FT13PRED(i),FT14OBS(i),&
        FT14PRED(i),FT15OBS(i),FT15PRED(i),FT16OBS(i),FT16PRED(i),&
        FT17OBS(i),FT17PRED(i),FT18OBS(i),FT18PRED(i),FT19OBS(i),&
        FT19PRED(i),FT20OBS(i),FT20PRED(i)
enddo
close(13)

! Write updates in CompareAge.csv
if (is_unix) then
    open (13,file=run//'/output/CompareAGE.csv',status='unknown')
else 
    call CheckFileExistence(run//'\output\CompareAGE.csv')
    open (13,file=run//'\output\CompareAGE.csv',status='unknown')
endif
! first write Headers
write (13,'(a,64(",",a))') 'SAMPLE','LON','LAT','HEIGHTOBS','HEIGHTPRED', &
            'AHEOBS','AHEPRED','AFTOBS','AFTPRED','ZHEOBS','ZHEPRED','ZFTOBS','ZFTPRED', &
            'KAROBS','KARPRED','BAROBS','BARPRED','MAROBS','MARPRED','HAROBS','HARPRED', &
            'MFTLOBS','MFTLPRED','DMFTLOBS','DMFTLPRED',&
            'FT01OBS','FT01PRED','FT02OBS','FT02PRED','FT03OBS','FT03PRED','FT04OBS','FT04PRED', &
            'FT05OBS','FT05PRED','FT06OBS','FT06PRED','FT07OBS','FT07PRED','FT08OBS','FT08PRED', &
            'FT09OBS','FT09PRED','FT10OBS','FT10PRED','FT11OBS','FT11PRED','FT12OBS','FT12PRED', &
            'FT13OBS','FT13PRED','FT14OBS','FT14PRED','FT15OBS','FT15PRED','FT16OBS','FT16PRED', &
            'FT17OBS','FT17PRED','FT18OBS','FT18PRED','FT19OBS','FT19PRED','FT20OBS','FT20PRED'

! Then write new predictions
! first check thermochronometers flag
! if no prediction, get the default value read from CompareAge.csv file
if (AHe_flag.eq.0) ageAHe_array = AHEPRED
if (AFT_flag.eq.0) ageAFT_array = AFTPRED
if (ZHe_flag.eq.0) ageZHe_array = ZHEPRED
if (BAr_flag.eq.0) ageBAr_array = BARPRED
if (KAr_flag.eq.0) ageKAr_array = KARPRED
if (MAr_flag.eq.0) ageMAr_array = MARPRED
if (HAr_flag.eq.0) ageHAr_array = HARPRED
MFTL_array = MFTLOBS
DMFTL_array = DMFTLOBS

do i=1,nsamples 

    write (13,'(A,",",g12.6,63(",",g12.6))') trim(SAMPLE(i)),LON(i),LAT(i),HeightObs(i),HeightPred(i),AHEOBS(i),&
        ageAHe_array(i),AFTOBS(i),ageAFT_array(i),ZHEOBS(i),ageZHe_array(i),&
        ZFTOBS(i),ZFTPRED(i),KAROBS(i),ageKAr_array(i),BAROBS(i),ageBAr_array(i),&
        MAROBS(i),ageMAr_array(i),HAROBS(i),ageHAr_array(i),MFTL_array(i),MFTLPRED(i),&
        DMFTL_array(i),DMFTLPRED(i),FT01OBS(i),FT01PRED(i),&
        FT02OBS(i),FT02PRED(i),FT03OBS(i),FT03PRED(i),FT04OBS(i),&
        FT04PRED(i),FT05OBS(i),FT05PRED(i),FT06OBS(i),FT06PRED(i),&
        FT07OBS(i),FT07PRED(i),FT08OBS(i),FT08PRED(i),FT09OBS(i),&
        FT09PRED(i),FT10OBS(i),FT10PRED(i),FT11OBS(i),FT11PRED(i),&
        FT12OBS(i),FT12PRED(i),FT13OBS(i),FT13PRED(i),FT14OBS(i),&
        FT14PRED(i),FT15OBS(i),FT15PRED(i),FT16OBS(i),FT16PRED(i),&
        FT17OBS(i),FT17PRED(i),FT18OBS(i),FT18PRED(i),FT19OBS(i),&
        FT19PRED(i),FT20OBS(i),FT20PRED(i)
enddo
close(13)

end subroutine write_ages
