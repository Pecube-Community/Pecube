! Predicts thermochronometer ages and trapped-charge signals for surfaces nodes
! at targeted times.
module surface_age_module
  use Pecube, only: parameters
  use age_calculation_module, only: calculate_ages_impl
  use surface_tl_calculation_module, only: calculate_TL_impl
  use surface_osl_calculation_module, only: calculate_OSL_impl
  use surface_esr_calculation_module, only: calculate_ESR_impl
  use thermal_history_module, only: thermal_history_data
  use postprocessing_state_module, only: postprocessing_state_data
  implicit none

contains

  ! Calculates one stage's surface-node ages and TL, OSL and ESR signals.
  subroutine predict_surface_ages(p,jrec,nsurf,nz,istep,iproc,nb_inverted_parameters,tprevious,ftlflag,ageflag, &
                                  age_ahe,age_zhe,age_aft,age_zft,age_kar,age_bar,age_mar,age_har, &
                                  fissiontrack_dist,mean_fissiontrack_length,std_fissiontrack_dist,grainsize, &
                                  ASize,AUppm,AThppm,kinFTL_AFT,kinFTL_AHe,Init_FTL_Model,Init_FTL_value,kinFTLID,rhoST, &
                                  D0_spec,Ea_spec,RDmodel,Alpha_Ejec_Flag,data_ADAM_array, &
                                  D0z,Eaz,RDmodelz,ZUppm,ZThppm,ZSize,sampleID,EdgeAge,durationHeating, &
                                  temp_heat,He43_flag,D0k,Eak,D0b,Eab,D0m,Eam,D0h,Eah,nNtl,nNosl,nNesr,ageOSL,ageESR, &
                                  history_time,history_temperature)
    type(parameters), intent(in) :: p
    integer, intent(in) :: jrec,nsurf,nz,istep,iproc,nb_inverted_parameters,ftlflag,ageflag(9)
    double precision, intent(in) :: tprevious
    integer, intent(inout) :: Init_FTL_Model,kinFTLID,RDmodel,Alpha_Ejec_Flag,RDmodelz,He43_flag
    real*4, intent(inout) :: age_ahe(nsurf),age_zhe(nsurf),age_aft(nsurf),age_zft(nsurf)
    real*4, intent(inout) :: age_kar(nsurf),age_bar(nsurf),age_mar(nsurf),age_har(nsurf)
    real*4, intent(inout) :: grainsize(nsurf),ASize(nsurf),AUppm(nsurf),AThppm(nsurf)
    real*4, intent(inout) :: ZUppm(nsurf),ZThppm(nsurf),ZSize(nsurf),EdgeAge(nsurf)
    real*4, intent(inout) :: nNtl(nsurf),nNosl(nsurf),nNesr(nsurf),ageOSL(nsurf),ageESR(nsurf)
    double precision, intent(inout) :: fissiontrack_dist(20,nsurf),mean_fissiontrack_length(nsurf)
    double precision, intent(inout) :: std_fissiontrack_dist(nsurf),kinFTL_AFT(nsurf),kinFTL_AHe(nsurf)
    double precision, intent(inout) :: Init_FTL_value,rhoST,D0_spec,Ea_spec,D0z,Eaz
    double precision, intent(inout) :: D0k,Eak,D0b,Eab,D0m,Eam,D0h,Eah
    double precision, intent(inout) :: data_ADAM_array(3,1000000),durationHeating(20),temp_heat(20)
    character*50, intent(in) :: sampleID
    real*4, intent(in), optional :: history_time(:),history_temperature(:,:)
    character*50 :: surface_sampleID(nsurf)
    integer, parameter :: sp = selected_real_kind(6)

    if (nb_inverted_parameters.eq.0.and.p%echo_input_file.gt.0) then
      write (6,*) ''
      write (6,*) 'Calculating ages'
    endif
    grainsize = real(p%grainradius, kind=sp)
    AUppm = real(p%AUPPM, kind=sp)
    AThppm = real(p%AThPPM, kind=sp)
    kinFTL_AFT = p%Kinetic_FTL_Parameter_value_AFT
    kinFTL_AHe = p%Kinetic_FTL_Parameter_value_AHe
    kinFTLID = p%Kinetic_FTL_Parameter
    Init_FTL_Model = p%Init_FTL_Model
    Init_FTL_value = p%Init_FTL_value
    rhoST = p%rhoST
    D0_spec = p%D0_AHe
    Ea_spec = p%Ea_AHe
    RDmodel = p%RDmodel
    ASize = real(p%ASize, kind=sp)
    D0z = p%D0_ZHe
    Eaz = p%Ea_ZHe
    RDmodelz = p%RDmodelz
    ZSize = real(p%ZSize, kind=sp)
    ZThppm = real(p%ZThppm, kind=sp)
    ZUppm = real(p%ZUppm, kind=sp)
    D0k = p%D0_KAr
    Eak = p%Ea_KAr
    D0b = p%D0_BAr
    Eab = p%Ea_BAr
    D0m = p%D0_MAr
    Eam = p%Ea_MAr
    D0h = p%D0_HAr
    Eah = p%Ea_HAr
    Alpha_Ejec_Flag = p%Alpha_Ejec_Flag
    durationHeating = p%duration
    temp_heat = p%theating
    He43_flag = p%He43_flag

    ! Surface prediction never writes per-sample T-T paths.
    surface_sampleID=''
    call calculate_ages_impl (jrec,nsurf,nz,istep,age_ahe,age_zhe,age_aft,age_zft,age_kar,age_bar,age_mar,age_har, &
            fissiontrack_dist,mean_fissiontrack_length,std_fissiontrack_dist,tprevious,ftlflag,ageflag,iproc, &
            nb_inverted_parameters,.FALSE.,grainsize, &
            ASize,AUppm,AThppm,kinFTL_AFT,kinFTL_AHe,Init_FTL_Model,Init_FTL_value,kinFTLID,rhoST, &
            D0_spec,Ea_spec,RDmodel,Alpha_Ejec_Flag,data_ADAM_array, &
            D0z,Eaz,RDmodelz,ZUppm,ZThppm,ZSize,surface_sampleID,EdgeAge,durationHeating, &
            temp_heat,He43_flag,D0k,Eak,D0b,Eab,D0m,Eam,D0h,Eah,history_time,history_temperature)

    if (nb_inverted_parameters.eq.0.and.p%age_TL_flag.ne.0.and.p%echo_input_file.gt.0) then
      write (6,*) ''
      write (6,*) 'Calculating TL'
      call calculate_TL_impl (jrec,nsurf,nz,istep,nNtl,p%TL_doser,p%TL_D0,p%TL_a,p%TL_b,p%TL_Et,p%TL_logs, &
                              p%TL_logrho,p%TL_Model,history_time,history_temperature)
    endif
    if (nb_inverted_parameters.eq.0.and.p%age_OSL_flag.ne.0.and.p%echo_input_file.gt.0) then
      write (6,*) ''
      write (6,*) 'Calculating OSL'
      call calculate_OSL_impl (jrec,nsurf,nz,istep,nNosl,ageOSL,p%OSL_doser,p%OSL_D0,p%OSL_Et,p%OSL_Eu,p%OSL_logs, &
                               p%OSL_logrho,p%OSL_Lmax,p%OSL_a,p%OSL_Model,history_time,history_temperature)
      if (p%OSL_misfit_Target.eq.0) then
        nNosl = ageOSL
      endif
    endif
    if (nb_inverted_parameters.eq.0.and.p%age_ESR_flag.ne.0.and.p%echo_input_file.gt.0) then
      write (6,*) ''
      write (6,*) 'Calculating ESR'
      call calculate_ESR_impl (jrec,nsurf,nz,istep,nNesr,ageESR,p%ESR_doser,p%ESR_D0,p%ESR_logs,p%ESR_Et, &
                               p%ESR_sigmaEt,p%ESR_Lmax,p%ESR_a,p%ESR_b,p%ESR_Model,history_time,history_temperature)
      if (p%ESR_misfit_Target.eq.0) then
        nNesr = ageESR
      endif
    endif
  end subroutine predict_surface_ages

  ! Replays saved surface stages, predicts ages and writes age output files.
  subroutine postprocess_surface_ages(thermal_histories,postprocessing_state,iproc,nb_inverted_parameters,run,data_ADAM_array)
    type(thermal_history_data), intent(in) :: thermal_histories
    type(postprocessing_state_data), intent(inout) :: postprocessing_state
    integer, intent(in) :: iproc,nb_inverted_parameters
    character*5, intent(in) :: run
    double precision, intent(inout) :: data_ADAM_array(:,:)
    integer :: nsurf,nelemsurf,npe,nstep,istep,irec,i,j,unit,unit_csv,nrec
    integer :: Init_FTL_Model,kinFTLID,He43_flag
    real*4, allocatable :: age_ahe(:),age_zhe(:),age_aft(:),age_zft(:),age_kar(:),age_bar(:),age_mar(:),age_har(:)
    real*4, allocatable :: grainsize(:),ASize(:),AUppm(:),AThppm(:),ZUppm(:),ZThppm(:),ZSize(:),EdgeAge(:)
    real*4, allocatable :: nNtl(:),nNosl(:),nNesr(:),ageOSL(:),ageESR(:)
    double precision, allocatable :: fissiontrack_dist(:,:),mean_fissiontrack_length(:),std_fissiontrack_dist(:)
    double precision, allocatable :: kinFTL_AFT(:),kinFTL_AHe(:)
    double precision :: Init_FTL_value,rhoST,D0k,Eak,D0b,Eab,D0m,Eam,D0h,Eah,length(20),xxx,yyy
    character*50 :: sampleID
    character*3 :: cstep
    integer, parameter :: sp = selected_real_kind(6)

    if (.not.allocated(thermal_histories%surface_stages)) error stop 'Surface stage histories are missing'
    if (lbound(thermal_histories%surface_stages,1).ne.0) error stop 'Initial surface stage is missing'
    if (.not.allocated(thermal_histories%xsurf).or..not.allocated(postprocessing_state%iconsurf)) &
      error stop 'Surface geometry is missing'
    if (size(data_ADAM_array,1).ne.3.or.size(data_ADAM_array,2).ne.1000000) error stop 'Invalid ADAM data'
    nsurf=size(thermal_histories%xsurf)
    npe=postprocessing_state%npe
    nelemsurf=size(postprocessing_state%iconsurf,2)
    nstep=ubound(thermal_histories%surface_stages,1)
    if (nstep.lt.1.or.size(postprocessing_state%iconsurf,1).ne.npe) error stop 'Invalid surface stage geometry'

    allocate (age_ahe(nsurf),age_zhe(nsurf),age_aft(nsurf),age_zft(nsurf),age_kar(nsurf),age_bar(nsurf), &
      age_mar(nsurf),age_har(nsurf),grainsize(nsurf),ASize(nsurf),AUppm(nsurf),AThppm(nsurf), &
      ZUppm(nsurf),ZThppm(nsurf),ZSize(nsurf),EdgeAge(nsurf),nNtl(nsurf),nNosl(nsurf),nNesr(nsurf), &
      ageOSL(nsurf),ageESR(nsurf),fissiontrack_dist(20,nsurf),mean_fissiontrack_length(nsurf), &
      std_fissiontrack_dist(nsurf),kinFTL_AFT(nsurf),kinFTL_AHe(nsurf))
    age_ahe=real(postprocessing_state%tprevious,kind=sp)
    age_zhe=age_ahe
    age_aft=age_ahe
    age_zft=age_ahe
    age_kar=age_ahe
    age_bar=age_ahe
    age_mar=age_ahe
    age_har=age_ahe
    fissiontrack_dist=0.d0
    mean_fissiontrack_length=0.d0
    std_fissiontrack_dist=0.d0
    EdgeAge=0.
    nNtl=0.
    nNosl=0.
    nNesr=0.
    ageOSL=0.
    ageESR=0.
    sampleID=''
    do i=1,20
      length(i)=i
    enddo

    if (iproc.eq.0.and.nb_inverted_parameters.eq.0) &
      open (newunit=unit,file=run//'/output/Ages.out',status='unknown',access='direct', &
            recl=4*(5+17*nsurf+npe*nelemsurf))
    irec=0
    do istep=0,nstep
      associate (stage => thermal_histories%surface_stages(istep),p => postprocessing_state%p)
        if (stage%istep.ne.istep) error stop 'Incorrect surface stage index'
        if (.not.allocated(stage%time).or..not.allocated(stage%temperature).or. &
            .not.allocated(stage%xsurf).or..not.allocated(stage%ysurf).or..not.allocated(stage%zsurf)) &
          error stop 'Surface stage data is missing'
        if (size(stage%xsurf).ne.nsurf.or.size(stage%ysurf).ne.nsurf.or.size(stage%zsurf).ne.nsurf) &
          error stop 'Invalid surface stage coordinates'
        nrec=size(stage%time)
        if (size(stage%temperature,1).ne.nrec.or.size(stage%temperature,2).ne.nsurf) &
          error stop 'Invalid surface stage history shape'
        if (istep.eq.0.and.nrec.ne.0) error stop 'Initial surface stage history must be empty'
        if (istep.gt.0.and.nrec.lt.1) error stop 'Surface stage history is empty'

        if (istep.gt.0.and.postprocessing_state%agecomput.eq.1) then
          call predict_surface_ages(p,nrec,nsurf,postprocessing_state%nz,istep,iproc,nb_inverted_parameters, &
            postprocessing_state%tprevious,postprocessing_state%ftlflag,postprocessing_state%ageflag, &
            age_ahe,age_zhe,age_aft,age_zft,age_kar,age_bar,age_mar,age_har, &
            fissiontrack_dist,mean_fissiontrack_length,std_fissiontrack_dist,grainsize,ASize,AUppm,AThppm, &
            kinFTL_AFT,kinFTL_AHe,Init_FTL_Model,Init_FTL_value,kinFTLID,rhoST, &
            postprocessing_state%D0_spec,postprocessing_state%Ea_spec,postprocessing_state%RDmodel, &
            postprocessing_state%Alpha_Ejec_Flag,data_ADAM_array,postprocessing_state%D0z,postprocessing_state%Eaz, &
            postprocessing_state%RDmodelz,ZUppm,ZThppm,ZSize,sampleID,EdgeAge,postprocessing_state%durationHeating, &
            postprocessing_state%temp_heat,He43_flag,D0k,Eak,D0b,Eab,D0m,Eam,D0h,Eah,nNtl,nNosl,nNesr,ageOSL,ageESR, &
            stage%time,stage%temperature)
        endif

        if (stage%iout.ne.1) cycle
        irec=irec+1
        if (.not.allocated(stage%exhumation)) error stop 'Surface stage exhumation is missing'
        if (size(stage%exhumation).ne.nsurf) error stop 'Invalid surface stage exhumation'
        if (iproc.eq.0.and.nb_inverted_parameters.eq.0) then
          write (unit,rec=irec) nsurf,nelemsurf,npe,postprocessing_state%agecomput,sngl(stage%surface_time), &
            sngl(stage%xsurf),sngl(stage%ysurf),sngl(postprocessing_state%crust_thickness+stage%zsurf), &
            stage%exhumation,age_ahe,age_zhe,age_aft,age_zft,age_kar,age_bar,age_mar,age_har,EdgeAge, &
            (sngl(sum(length*fissiontrack_dist(:,j))),j=1,nsurf),nNtl,nNosl,nNesr,postprocessing_state%iconsurf

          if (postprocessing_state%agecomput.eq.1) then
            write (cstep,'(i3)') istep
            if (istep.lt.10) cstep(1:2)='00'
            if (istep.lt.100) cstep(1:1)='0'
            open (newunit=unit_csv,file=run//'/output/Ages'//cstep//'.csv',status='unknown')
            write (unit_csv,'(a)') 'Longitude,Latitude,Height,HeApatite,HeZircon,FTApatite,' &
              //'FTZircon,ArKFeldspar,ArBiotite,ArMuscovite,ArHornblend,' &
              //'EdgeAge,FTApMeanTL,nNtl,nNosl,nNesr'
            do i=1,nsurf
              xxx=postprocessing_state%xlonmin+(postprocessing_state%xlonmax-postprocessing_state%xlonmin)* &
                (stage%xsurf(i)-postprocessing_state%xmin)/(postprocessing_state%xmax-postprocessing_state%xmin)
              yyy=postprocessing_state%xlatmin+(postprocessing_state%xlatmax-postprocessing_state%xlatmin)* &
                (stage%ysurf(i)-postprocessing_state%ymin)/(postprocessing_state%ymax-postprocessing_state%ymin)
              write (unit_csv,'(g12.6,15(",",g12.6))') xxx,yyy,stage%zsurf(i)*1000,age_ahe(i),age_zhe(i), &
                age_aft(i),age_zft(i),age_kar(i),age_bar(i),age_mar(i),age_har(i),EdgeAge(i), &
                sngl(sum(length*fissiontrack_dist(:,i))),nNtl(i),nNosl(i),nNesr(i)
            enddo
            close (unit_csv)
          endif
        endif
      end associate
    enddo
    if (iproc.eq.0.and.nb_inverted_parameters.eq.0) then
      close (unit)
      open (newunit=unit,file=run//'/output/Ages.out',status='unknown',access='direct',recl=4)
      write (unit,rec=irec*(5+17*nsurf+npe*nelemsurf)+1) -1
      close (unit)
    endif
  end subroutine postprocess_surface_ages
end module surface_age_module
