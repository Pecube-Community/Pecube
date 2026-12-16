

!---------------------------------------------------------------------------------------------------
subroutine write_files_for_43He_age_specific ( nb_observation, is_unix, run, sample_list,&
    age43_obs,age43_pred, nsteps_list, nstep_max,RsRb_obs,RsRb_pred,Sum3He_obs,&
    Sum3He_pred,RsRb_ejec)

! Write output file 'Compare43HE.csv' with predicted 4He/3He

implicit none

logical is_unix
character*(*) :: run
integer :: nsteps_list(50), nstep_max, i, j, nb_observation
real age43_obs(nb_observation), age43_pred(nb_observation)
character(len=20), dimension(nb_observation) :: sample_list
double precision :: RsRb_obs(nstep_max,nb_observation),RsRb_pred(nstep_max,nb_observation),RsRb_ejec(nstep_max,nb_observation)
double precision :: Sum3He_obs(nstep_max,nb_observation),Sum3He_pred(nstep_max,nb_observation)

! Write updates in CompareAge.csv
if (is_unix) then
    open (13,file=run//'/output/Compare43HE.csv',status='unknown')
else 
    call CheckFileExistence(run//'\output\Compare43HE.csv')
    open (13,file=run//'\output\Compare43HE.csv',status='unknown')
endif

! first write Headers
write (13,'(a,8(",",a))') 'SAMPLE','AGE43OBS','AGE43PRED','RELEASED',&
    'RELEASEDPRED','AGERELEASED','AGERELEASEDPRED','ARELEJEC'

! Write 4He/3He profiles
do i=1,nb_observation ! loop through sample
    do j=1,nsteps_list(i) ! loop through heating steps
    write (13,'(a,7(",",g12.6))')trim(sample_list(i)),age43_obs(i),age43_pred(i),&
        Sum3He_obs(j,i),Sum3He_pred(j,i),RsRb_obs(j,i),RsRb_pred(j,i),RsRb_ejec(j,i)
    enddo
enddo
close(13)


end subroutine write_files_for_43He_age_specific