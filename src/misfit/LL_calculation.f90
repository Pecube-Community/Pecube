       
 !--------------------------------------------------------------------------------------------

subroutine LL_calculation (flag,obs,pred,error,results,error_pred)

 ! this routine computes the misfit function (phi):
 ! Three options are available:
 !    - L2-norm : flag = 1
 !    - L1-norm : flag = 2
 ! for real numbers

  integer flag,n
  real *4 results, pred,obs,error, error_obs, error_pred2

  real *4 error_pred
       
  ! Check whether user wants to add error on predictions
  results = 0.0
  error_pred2 = 0.0
  error_obs = error
  if (error_pred.gt.0) then
    error_pred2 = pred*(error_pred/100)
  endif

  if (flag.eq.4.or.flag.eq.5) then ! L1-norm or Corrected L1-norm
      results = -log(2*error) - (abs(obs-pred)/(sqrt(error**2+error_pred2**2)))

  elseif (flag.eq.1.or.flag.eq.2.or.flag.eq.3) then ! Chi-squared, Corrected chi-squared or L2-norm
      results = -(log(2*3.14159265359)/2 + (log(error)) + 0.5*((obs-pred)**2/(error**2+error_pred2**2)))

  elseif (flag.eq.6) then
      results = -(0.5*(obs/error)*log(pred/obs))**2
  endif

  return
       
end subroutine LL_calculation
