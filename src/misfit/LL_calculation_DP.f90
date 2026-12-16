       
 !--------------------------------------------------------------------------------------------

subroutine LL_calculation_DP (flag,obs,pred,error,results)

 ! this routine computes the misfit function (phi):
 ! Three options are available:
 !    - L2-norm : flag = 1
 !    - L1-norm : flag = 2
  ! For double precision numbers

  integer flag
  double precision pred,obs,error
  real *8 results
  flag=1
!        if (flag.eq.3.or.flag.eq.4) then !L1-norm
           results = -log(2*error) - (abs(obs-pred)/error)
!        elseif (flag.eq.1.or.flag.eq.2) then !L2-norm
!            results = -(log(2*3.14159265359)/2 + (log(error)) + 0.5*((obs-pred)/error)**2)
!        endif
  return
       
end subroutine LL_calculation_DP
