! Scores observed and predicted 4He/3He release data.
module he43_misfit_module
  implicit none

contains

  ! Accumulates step-age or release misfits for one 4He/3He sample.
  subroutine calculate_he43_misfit(nb_heating,He43_inv_flag,misfitflag,iobs,i,age43He,age43Hep, &
                                    agereleased,dagereleased,agereleasedp,released,releasedp,He43_Ejec, &
                                    sampleID_array,nb_inverted_parameters,nb_observation_he43,misfitres,misfit3,nmisfit3)
    integer, intent(in) :: nb_heating,He43_inv_flag,misfitflag,iobs,nb_inverted_parameters,nb_observation_he43
    integer, intent(inout) :: i,nmisfit3
    real*4, contiguous, intent(in) :: age43He(:)
    real*4, intent(in) :: age43Hep
    real*4, intent(inout) :: misfitres,misfit3
    double precision, contiguous, intent(in) :: agereleased(:,:),dagereleased(:,:),released(:,:)
    double precision, intent(in) :: agereleasedp(nb_heating),releasedp(nb_heating),He43_Ejec(nb_heating)
    character(len=*), intent(in) :: sampleID_array(:)
    double precision, allocatable :: StepAgeObs(:),StepAgePred(:),relError(:)
    double precision :: maxStepAgeObs,maxStepAgePred,misfitres_dp
    integer, parameter :: sp = selected_real_kind(6)

    if (He43_inv_flag.eq.1) then
      allocate (StepAgeObs(nb_heating),StepAgePred(nb_heating),relError(nb_heating))
      do i=1,nb_heating
        StepAgeObs(i) = agereleased(i,iobs)/He43_Ejec(i)*age43He(iobs)
        StepAgePred(i) = agereleasedp(i)/He43_Ejec(i)*age43Hep
        relError(i) = dagereleased(i,iobs)/agereleased(i,iobs)
      enddo
      maxStepAgeObs = maxval(StepAgeObs(:))
      maxStepAgePred = maxval(StepAgePred(:))
    endif

    do i=1,nb_heating
      if (He43_inv_flag.eq.0) then
        call misfit_calculation_DP(misfitflag,agereleasedp(i),agereleased(i,iobs),dagereleased(i,iobs),misfitres_dp)
        misfitres = real(misfitres_dp, kind=sp)
      elseif (He43_inv_flag.eq.1) then
        StepAgeObs(i) = StepAgeObs(i)/age43He(iobs)
        StepAgePred(i) = StepAgePred(i)/age43Hep
        relError(i) = relError(i)*StepAgeObs(i)
        call misfit_calculation_DP(misfitflag,StepAgePred(i),StepAgeObs(i),relError(i),misfitres_dp)
        misfitres = real(misfitres_dp, kind=sp)
      endif
      misfit3=misfit3+misfitres
      nmisfit3=nmisfit3+1
      if (nb_inverted_parameters.eq.0.and.nb_observation_he43.gt.0) &
        write (133,'(a,7(",",g12.6))') trim(sampleID_array(iobs)),age43He(iobs),age43Hep, &
          released(i,iobs),releasedp(i),agereleased(i,iobs),agereleasedp(i),He43_Ejec(i)
    enddo

    if (He43_inv_flag.eq.1) then
      deallocate (StepAgeObs,StepAgePred,relError)
    endif
  end subroutine calculate_he43_misfit
end module he43_misfit_module
