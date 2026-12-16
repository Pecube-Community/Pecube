! Computes sample age, fission-track length and likelihood misfits.
module sample_misfit_module
  use Pecube, only: parameters
  implicit none

contains

  ! Scores one sample's available thermochronometer observations and lengths.
  subroutine calculate_sample_misfit(p,ageflag,iobs,j,ageheobs,dageheobs,ageftobs,dageftobs, &
                                     ageheZobs,dageheZobs,ageftZobs,dageftZobs,agearKobs,dagearKobs, &
                                     agearBobs,dagearBobs,agearMobs,dagearMobs,agearHobs,dagearHobs, &
                                     agehe,ageft,ageheZ,ageftZ,agearK,agearB,agearM,agearH, &
                                     observed_mean_fissiontrack_length,observed_std_fissiontrack_dist, &
                                     predicted_mean_fissiontrack_length,predicted_std_fissiontrack_dist, &
                                     tlobs,observed_fissiontrack_dist,misfitflag,error_pred,datafit,misfitres, &
                                     misfit1,misfitAHE,misfitAFT,misfitZHE,misfitZFT,misfitKAR,misfitBAR, &
                                     misfitMAR,misfitHAR,misfitMFTL,misfitDMFTL,misfit1a, &
                                     nmisfit1,nmisfitAHE,nmisfitAFT,nmisfitZHE,nmisfitZFT,nmisfitKAR, &
                                     nmisfitBAR,nmisfitMAR,nmisfitHAR,nmisfitMFTL,nmisfit1a, &
                                     LL_AHE,LL_AFT,LL_ZHE,LL_ZFT,LL_KAR,LL_BAR,LL_MAR,LL_HAR,LL_MFTL,LL_DMFTL)
    type(parameters), intent(in) :: p
    integer, intent(in) :: ageflag(9),iobs
    integer, intent(inout) :: j,misfitflag,nmisfit1,nmisfitAHE,nmisfitAFT,nmisfitZHE,nmisfitZFT,nmisfitKAR
    integer, intent(inout) :: nmisfitBAR,nmisfitMAR,nmisfitHAR,nmisfitMFTL,nmisfit1a
    real*4, intent(in) :: ageheobs,dageheobs,ageftobs,dageftobs,ageheZobs,dageheZobs,ageftZobs,dageftZobs
    real*4, intent(in) :: agearKobs,dagearKobs,agearBobs,dagearBobs,agearMobs,dagearMobs,agearHobs,dagearHobs
    real*4, contiguous, intent(inout) :: agehe(:),ageft(:),ageheZ(:),ageftZ(:)
    real*4, contiguous, intent(inout) :: agearK(:),agearB(:),agearM(:),agearH(:)
    double precision, intent(in) :: observed_mean_fissiontrack_length,observed_std_fissiontrack_dist,tlobs(20)
    double precision, contiguous, intent(in) :: predicted_mean_fissiontrack_length(:),predicted_std_fissiontrack_dist(:)
    double precision, contiguous, intent(in) :: observed_fissiontrack_dist(:,:)
    real*4, intent(inout) :: error_pred,datafit,misfitres,misfit1,misfitAHE,misfitAFT,misfitZHE,misfitZFT
    real*4, intent(inout) :: misfitKAR,misfitBAR,misfitMAR,misfitHAR,misfitMFTL,misfitDMFTL,misfit1a
    real*4, intent(inout) :: LL_AHE,LL_AFT,LL_ZHE,LL_ZFT,LL_KAR,LL_BAR,LL_MAR,LL_HAR,LL_MFTL,LL_DMFTL
    real*4 :: MFTL_unc,MFTL_std_unc,LL_results
    integer, parameter :: sp = selected_real_kind(6)

    datafit = 0
    misfitflag = p%misfit_function
    error_pred = real(p%error_predictions, kind=sp)
    if (ageheobs.gt.0.) then
      call misfit_calculation(misfitflag,ageheobs,agehe(iobs),dageheobs,misfitres,error_pred,datafit)
      misfitAHE = misfitAHE+misfitres
      misfit1 = misfit1+misfitres
      call LL_calculation(misfitflag,ageheobs,agehe(iobs),dageheobs,LL_results,error_pred)
      LL_AHE = LL_AHE+LL_results
      nmisfit1 = nmisfit1+1
      nmisfitAHE = nmisfitAHE+1
    endif
    if (ageftobs.gt.0.) then
      call misfit_calculation(misfitflag,ageftobs,ageft(iobs),dageftobs,misfitres,error_pred,datafit)
      misfitAFT = misfitAFT+misfitres
      misfit1 = misfit1+misfitres
      call LL_calculation(misfitflag,ageftobs,ageft(iobs),dageftobs,LL_results,error_pred)
      LL_AFT = LL_AFT+LL_results
      nmisfitAFT = nmisfitAFT+1
      nmisfit1 = nmisfit1+1
      if (ageflag(9).eq.1.and.observed_mean_fissiontrack_length.gt.0.) then
        MFTL_unc = real(p%MFTL_error) * real(observed_mean_fissiontrack_length)
        MFTL_std_unc = real(p%MFTL_std_error) * real(observed_std_fissiontrack_dist)
        call misfit_calculation(misfitflag,real(observed_mean_fissiontrack_length), &
                                real(predicted_mean_fissiontrack_length(iobs))+1e-6,MFTL_unc,misfitres,error_pred,datafit)
        misfitMFTL = misfitMFTL+misfitres
        misfit1 = misfit1+misfitres
        call misfit_calculation(misfitflag,real(observed_std_fissiontrack_dist), &
                                real(predicted_std_fissiontrack_dist(iobs))+1e-6,MFTL_std_unc,misfitres,error_pred,datafit)
        misfitDMFTL = misfitDMFTL+misfitres
        misfit1 = misfit1+misfitres
        nmisfitMFTL = nmisfitMFTL+1
        call LL_calculation(misfitflag,real(observed_mean_fissiontrack_length), &
                            real(predicted_mean_fissiontrack_length(iobs))+1e-6,MFTL_unc,LL_results,error_pred)
        LL_MFTL = LL_MFTL+LL_results
        call LL_calculation(misfitflag,real(observed_std_fissiontrack_dist), &
                            real(predicted_std_fissiontrack_dist(iobs))+1e-6,MFTL_std_unc,LL_results,error_pred)
        LL_DMFTL = LL_DMFTL+LL_results
        nmisfit1 = nmisfit1+2
      endif
    endif
    if (ageheZobs.gt.0.) then
      call misfit_calculation(misfitflag,ageheZobs,ageheZ(iobs),dageheZobs,misfitres,error_pred,datafit)
      misfitZHE = misfitZHE+misfitres
      misfit1 = misfit1+misfitres
      call LL_calculation(misfitflag,ageheZobs,ageheZ(iobs),dageheZobs,LL_results,error_pred)
      LL_ZHE = LL_ZHE+LL_results
      nmisfit1 = nmisfit1+1
      nmisfitZHE = nmisfitZHE+1
    endif
    if (ageftZobs.gt.0.) then
      call misfit_calculation(misfitflag,ageftZobs,ageftZ(iobs),dageftZobs,misfitres,error_pred,datafit)
      misfitZFT = misfitZFT+misfitres
      misfit1 = misfit1+misfitres
      call LL_calculation(misfitflag,ageftZobs,ageftZ(iobs),dageftZobs,LL_results,error_pred)
      LL_ZFT = LL_ZFT+LL_results
      nmisfit1 = nmisfit1+1
      nmisfitZFT = nmisfitZFT+1
    endif
    if (agearKobs.gt.0.) then
      call misfit_calculation(misfitflag,agearKobs,agearK(iobs),dagearKobs,misfitres,error_pred,datafit)
      misfitKAR = misfitKAR+misfitres
      misfit1 = misfit1+misfitres
      call LL_calculation(misfitflag,agearKobs,agearK(iobs),dagearKobs,LL_results,error_pred)
      LL_KAR = LL_KAR+LL_results
      nmisfit1 = nmisfit1+1
      nmisfitKAR = nmisfitKAR+1
    endif
    if (agearBobs.gt.0.) then
      call misfit_calculation(misfitflag,agearBobs,agearB(iobs),dagearBobs,misfitres,error_pred,datafit)
      misfitBAR = misfitBAR+misfitres
      misfit1 = misfit1+misfitres
      call LL_calculation(misfitflag,agearBobs,agearB(iobs),dagearBobs,LL_results,error_pred)
      LL_BAR = LL_BAR+LL_results
      nmisfit1 = nmisfit1+1
      nmisfitBAR = nmisfitBAR+1
    endif
    if (agearMobs.gt.0.) then
      call misfit_calculation(misfitflag,agearMobs,agearM(iobs),dagearMobs,misfitres,error_pred,datafit)
      misfitMAR = misfitMAR+misfitres
      misfit1 = misfit1+misfitres
      call LL_calculation(misfitflag,agearMobs,agearM(iobs),dagearMobs,LL_results,error_pred)
      LL_MAR = LL_MAR+LL_results
      nmisfit1 = nmisfit1+1
      nmisfitMAR = nmisfitMAR+1
    endif
    if (agearHobs.gt.0.) then
      call misfit_calculation(misfitflag,agearHobs,agearH(iobs),dagearHobs,misfitres,error_pred,datafit)
      misfitHAR = misfitHAR+misfitres
      misfit1 = misfit1+misfitres
      call LL_calculation(misfitflag,agearHobs,agearH(iobs),dagearHobs,LL_results,error_pred)
      LL_HAR = LL_HAR+LL_results
      nmisfit1 = nmisfit1+1
      nmisfitHAR = nmisfitHAR+1
    endif

    nmisfit1a = 0
    misfit1a = 0.
    if (tlobs(1).gt.-1.d-3) then
      do j=1,20
        misfit1a = real(misfit1a+(tlobs(j)-observed_fissiontrack_dist(j,iobs))**2, kind=sp)
        nmisfit1a = nmisfit1a+1
      enddo
    endif
  end subroutine calculate_sample_misfit
end module sample_misfit_module
