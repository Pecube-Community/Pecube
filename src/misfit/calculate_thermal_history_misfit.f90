! Scores observed time-temperature paths against interpolated model histories.
module thermal_history_misfit_module
  implicit none

contains

  ! Accumulates in-range path-point misfits and writes path comparisons.
  subroutine calculate_thermal_history_misfit(nb_inverted_parameters,nb_observation_thermochronometers, &
                                              nb_observation_tt_paths,nb_tt_paths,lonobs,latobs,ttpath_time, &
                                              ttpath_temperature,predicted_ttpath_temperature,errortemphist, &
                                              misfitflag,error_pred,datafit,misfitres,misfit2,nmisfit2,iobs,j)
    integer, intent(in) :: nb_inverted_parameters,nb_observation_thermochronometers,nb_observation_tt_paths,misfitflag
    integer, contiguous, intent(in) :: nb_tt_paths(:)
    integer, intent(inout) :: iobs,j
    integer, intent(out) :: nmisfit2
    real*4, contiguous, intent(in) :: lonobs(:),latobs(:),ttpath_time(:,:),ttpath_temperature(:,:),errortemphist(:,:)
    real*4, contiguous, intent(inout) :: predicted_ttpath_temperature(:,:)
    real*4, intent(in) :: error_pred
    real*4, intent(inout) :: datafit,misfitres
    real*4, intent(out) :: misfit2

    nmisfit2 = 0
    misfit2 = 0.
    do iobs=nb_observation_thermochronometers+1,nb_observation_thermochronometers+nb_observation_tt_paths
      if (nb_inverted_parameters.eq.0.and.nb_observation_tt_paths.gt.0) &
        write (13,'(g15.9,",",g15.9)') lonobs(iobs),latobs(iobs)
      do j=1,nb_tt_paths(iobs)
        if (predicted_ttpath_temperature(j,iobs).gt.-9998.d0) then
          call misfit_calculation(misfitflag,ttpath_temperature(j,iobs),predicted_ttpath_temperature(j,iobs), &
                                  errortemphist(j,iobs),misfitres,error_pred,datafit)
          misfit2 = misfit2+misfitres
          nmisfit2 = nmisfit2+1
        endif
        if (nb_inverted_parameters.eq.0.and.nb_observation_tt_paths.gt.0) &
          write (13,'(g15.9,2(",",g15.9))') &
            ttpath_time(j,iobs),ttpath_temperature(j,iobs),predicted_ttpath_temperature(j,iobs)
      enddo
    enddo
  end subroutine calculate_thermal_history_misfit
end module thermal_history_misfit_module
