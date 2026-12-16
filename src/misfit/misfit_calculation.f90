 
 !--------------------------------------------------------------------------------------------

subroutine misfit_calculation (flag,obs,pred,error,results,error_pred,datafit)

 ! this routine computes the misfit function (phi):
 ! Three options are available:
 !    - L2-norm : flag = 1
 !    - L1-norm : flag = 2
 ! ! for real numbers

    integer flag
    real *4 results, pred,obs,error,error_pred, datafit, error_obs, error_pred2

        ! Check whether user wants to add error on predictions
    error_obs = error + 1e-10
    error_pred2 = 0.0
    pred = pred + 1e-10
        if (error_pred.gt.0) then
            error_pred2 = pred*(error_pred/100)
        endif

    if (flag.eq.1.or.flag.eq.2.or.flag.eq.3) then ! Chi-squared, Corrected chi-squared or L2-norm
        results = (obs - pred)**2 / (error**2 + error_pred2**2)

    elseif (flag.eq.4.or.flag.eq.5) then ! L1-norm or Corrected L1-norm
        results = abs((obs - pred) / sqrt(error**2 + error_pred2**2))

      elseif (flag.eq.6) then ! Log-scale misfit
        results = (0.5*(obs/error)*log(obs/pred))**2
    endif

      if (results.le.1) then
            datafit = datafit + 1
      endif

    return
       
end subroutine misfit_calculation
