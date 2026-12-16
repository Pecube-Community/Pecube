! Scores OSL observations against predicted ages or normalized signals.
module osl_misfit_module
  implicit none

contains

  ! Accumulates one OSL observation's selected-target misfit.
  subroutine calculate_osl_misfit(misfitflag,OSLmisfitTarget,tc_signal_nn,ageOSLf,nnf,tc_signal_nn_uncertainty, &
                                  misfitres,error_pred,datafit,misfit5,nmisfit5)
    integer, intent(in) :: misfitflag,OSLmisfitTarget
    integer, intent(inout) :: nmisfit5
    real*4, intent(in) :: tc_signal_nn,tc_signal_nn_uncertainty,error_pred
    real*4, intent(inout) :: ageOSLf,nnf,misfitres,datafit,misfit5

    if (OSLmisfitTarget.eq.0) then
      call misfit_calculation(misfitflag,tc_signal_nn,ageOSLf,tc_signal_nn_uncertainty,misfitres,error_pred,datafit)
    else
      call misfit_calculation(misfitflag,tc_signal_nn,nnf,tc_signal_nn_uncertainty,misfitres,error_pred,datafit)
      ageOSLf = nnf
    endif
    misfit5=misfit5+misfitres
    nmisfit5=nmisfit5+1
  end subroutine calculate_osl_misfit
end module osl_misfit_module
