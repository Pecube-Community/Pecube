! Provides 4He/3He age and heating-release predictions.
module he43_age_module
  use Pecube, only: parameters
  implicit none

contains

  ! Computes the sample age, step releases and inversion outputs.
  subroutine predict_he43_ages(p,jrec,nb_heating,ageflag,time43He,temperature43He,duration,theating, &
                               age43Hep,size43He,Alpha_Ejec_Flag,RDmodel,Uppm43,Thppm43,D0_spec,Ea_spec, &
                               rmr043,kinFTLID,ageTimeAHe,He43_flag,agereleasedp,releasedp,He43_Ejec, &
                               agereleased,released,He43_inv_flag,data_ADAM_array)
    type(parameters), intent(in) :: p
    integer, intent(in) :: jrec,nb_heating,ageflag(9)
    integer, intent(inout) :: Alpha_Ejec_Flag,RDmodel,kinFTLID,He43_flag,He43_inv_flag
    real*4, intent(inout) :: age43Hep,size43He,Uppm43,Thppm43,ageTimeAHe(jrec)
    double precision, intent(inout) :: time43He(jrec),temperature43He(jrec)
    double precision, intent(inout) :: duration(nb_heating),theating(nb_heating)
    double precision, intent(inout) :: D0_spec,Ea_spec,rmr043
    double precision, intent(inout) :: agereleasedp(nb_heating),releasedp(nb_heating),He43_Ejec(nb_heating)
    double precision, intent(inout) :: agereleased(nb_heating),released(nb_heating),data_ADAM_array(3,1000000)
    double precision :: age43Hep_double

    if (ageflag(1).eq.1) then
      He43_inv_flag = p%He43_inv_flag
      He43_flag = p%He43_flag

      call Compute_rmr0(rmr043, kinFTLID)
      call Hediff(time43He,temperature43He,jrec,duration,theating,nb_heating,age43Hep,size43He, &
                  Alpha_Ejec_Flag,RDmodel,Uppm43,Thppm43,D0_spec,Ea_spec,rmr043,ageTimeAHe,He43_flag, &
                  agereleasedp,releasedp,He43_Ejec,agereleased,released,He43_inv_flag,data_ADAM_array,1,0)
    else
      call Diffusion1D(time43He,temperature43He,jrec,theating,duration,nb_heating, &
                       age43Hep_double,releasedp,agereleasedp,size43He)
      age43Hep = real(age43Hep_double,kind=kind(age43Hep))
    endif
  end subroutine predict_he43_ages
end module he43_age_module
