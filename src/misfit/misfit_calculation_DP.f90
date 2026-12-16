
 !--------------------------------------------------------------------------------------------

subroutine misfit_calculation_DP (flag,obs,pred,error,results)

 ! this routine computes the misfit function (phi):
 ! This double-precision routine always computes the L1-norm.

  integer flag
  double precision pred,obs,error
  real *8 results
  results = abs((obs - pred) / error)
  return
       
end subroutine misfit_calculation_DP
