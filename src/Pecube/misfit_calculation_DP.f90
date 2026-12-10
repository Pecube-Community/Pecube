
 !--------------------------------------------------------------------------------------------

subroutine misfit_calculation_DP (flag,obs,pred,error,results)

 ! this routine computes the misfit function (phi):
 ! Three options are available:
 !    - L2-norm : flag = 1
 !    - L1-norm : flag = 2
 ! For double precision numbers

  integer flag
  double precision pred,obs,error
  real *8 results
  flag = 1
!        if (flag.eq.1.or.flag.eq.2) then
!            results = ((obs - pred) / error)**2
!        elseif (flag.eq.3.or.flag.eq.4) then
    results = abs((obs - pred) / error)
!        endif
  return
       
end subroutine misfit_calculation_DP
