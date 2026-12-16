! Scores thermoluminescence observations against normalized signals.
module tl_misfit_module
  implicit none

contains

  ! Accumulates one TL observation's signal misfit.
  subroutine calculate_tl_misfit(misfitflag,tc_signal_nn,nnf,tc_signal_nn_uncertainty, &
                                 misfitres,error_pred,datafit,misfit4,nmisfit4)
    integer, intent(in) :: misfitflag
    integer, intent(inout) :: nmisfit4
    real*4, intent(in) :: tc_signal_nn,tc_signal_nn_uncertainty,error_pred
    real*4, intent(inout) :: nnf,misfitres,datafit,misfit4

    call misfit_calculation(misfitflag,tc_signal_nn,nnf,tc_signal_nn_uncertainty,misfitres,error_pred,datafit)
    misfit4=misfit4+misfitres
    nmisfit4=nmisfit4+1
  end subroutine calculate_tl_misfit
end module tl_misfit_module
