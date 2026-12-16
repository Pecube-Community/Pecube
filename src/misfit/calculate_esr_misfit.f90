! Scores ESR observations against predicted ages or normalized signals.
module esr_misfit_module
  implicit none

contains

  ! Accumulates one ESR observation's selected-target misfit.
  subroutine calculate_esr_misfit(misfitflag,ESRmisfitTarget,tc_signal_nn,ageESRf,nnf,tc_signal_nn_uncertainty, &
                                  misfitres,error_pred,datafit,misfit6,nmisfit6)
    integer, intent(in) :: misfitflag,ESRmisfitTarget
    integer, intent(inout) :: nmisfit6
    real*4, intent(in) :: tc_signal_nn,tc_signal_nn_uncertainty,error_pred
    real*4, intent(inout) :: ageESRf,nnf,misfitres,datafit,misfit6

    if (ESRmisfitTarget.eq.0) then
      call misfit_calculation(misfitflag,tc_signal_nn,ageESRf,tc_signal_nn_uncertainty,misfitres,error_pred,datafit)
    else
      call misfit_calculation(misfitflag,tc_signal_nn,nnf,tc_signal_nn_uncertainty,misfitres,error_pred,datafit)
      ageESRf = nnf
    endif
    misfit6=misfit6+misfitres+1e-3
    nmisfit6=nmisfit6+1
  end subroutine calculate_esr_misfit
end module esr_misfit_module
