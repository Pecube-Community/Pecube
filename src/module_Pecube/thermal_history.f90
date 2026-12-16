! Stores solver thermal histories and provides history capture and interpolation.
module thermal_history_module
  use postprocessing_state_module, only: postprocessing_state_data
  implicit none

  ! Arrays used for storing thermal histories for surface nodes
  type surface_stage_history_data
    integer :: istep=0,iout=0
    double precision :: surface_time=0.d0
    real*4, allocatable :: time(:),temperature(:,:)
    real*4, allocatable :: exhumation(:)
    double precision, allocatable :: xsurf(:),ysurf(:),zsurf(:)
  end type surface_stage_history_data

  ! Arrays used for storing thermal histories at sample locations (if provided)
  type thermal_history_data
    logical :: complete = .false.
    ! Time records are in Myr; columns follow surface-node or observation order.
    real*4, allocatable :: time(:)
    real*4, allocatable :: temperature(:,:),sample_temperature(:,:)
    double precision, allocatable :: xsurf(:),ysurf(:),zsurf(:)
    double precision, allocatable :: sample_depth_x(:),sample_depth_y(:),sample_depth_z(:)
    type(surface_stage_history_data), allocatable :: surface_stages(:)
  end type thermal_history_data

  interface
    ! Solves the thermal model and returns captured histories and run state.
    subroutine forward(nb_inverted_parameters,param,run,iproc,thermal_histories,postprocessing_state)
      import thermal_history_data,postprocessing_state_data
      integer :: nb_inverted_parameters,iproc
      real*4 :: param(nb_inverted_parameters)
      character*5 :: run
      type(thermal_history_data), intent(out) :: thermal_histories
      type(postprocessing_state_data), intent(out) :: postprocessing_state
    end subroutine forward

    ! Predicts ages and signals from a completed forward run.
    subroutine age_calculation(nb_inverted_parameters,run,iproc,thermal_histories,postprocessing_state)
      import thermal_history_data,postprocessing_state_data
      integer :: nb_inverted_parameters,iproc
      character*5 :: run
      type(thermal_history_data), intent(in) :: thermal_histories
      type(postprocessing_state_data), intent(inout) :: postprocessing_state
    end subroutine age_calculation

    ! Scores completed age and signal predictions against their observations.
    subroutine calculate_model_misfit(nb_inverted_parameters,param,misfit,run,iproc,thermal_histories,postprocessing_state)
      import thermal_history_data,postprocessing_state_data
      integer :: nb_inverted_parameters,iproc
      real*4 :: param(nb_inverted_parameters),misfit
      character*5 :: run
      type(thermal_history_data), intent(in) :: thermal_histories
      type(postprocessing_state_data), intent(inout) :: postprocessing_state
    end subroutine calculate_model_misfit
    
  end interface

contains

  ! Copies one stage's surface particle histories and metadata from scratch.
  ! Stage is a timing on the exhumation scenario
  ! This subroutine captures thermal histories of rock ending at the surface at a
  ! targeted time during the exhumation history
  subroutine capture_surface_stage_history(nrec,nsurf,istep,iout,surface_time,xsurf,ysurf,zsurf,stage)
    integer, intent(in) :: nrec,nsurf,istep,iout
    double precision, intent(in) :: surface_time,xsurf(nsurf),ysurf(nsurf),zsurf(nsurf)
    type(surface_stage_history_data), intent(out) :: stage
    integer :: irec

    stage%istep=istep
    stage%iout=iout
    stage%surface_time=surface_time
    stage%xsurf=xsurf
    stage%ysurf=ysurf
    stage%zsurf=zsurf
    allocate (stage%time(nrec),stage%temperature(nrec,nsurf))
    do irec=1,nrec
      read (100+istep,rec=irec) stage%time(irec),stage%temperature(irec,:)
    enddo
  end subroutine capture_surface_stage_history

  ! Captures final-surface and observation histories into the returned value.
  ! This subroutine reads thermal histories from the Pecube output files and stores them
  ! in the thermal_histories structure for further processing.
  subroutine capture_thermal_histories(nrec,nsurf,nb_observation,istep,xsurf,ysurf,zsurf, &
                                       sample_depth_x,sample_depth_y,sample_depth_z,thermal_histories)
    integer, intent(in) :: nrec,nsurf,nb_observation,istep
    double precision, intent(in) :: xsurf(nsurf),ysurf(nsurf),zsurf(nsurf)
    double precision, intent(in) :: sample_depth_x(nb_observation),sample_depth_y(nb_observation),sample_depth_z(nb_observation)
    type(thermal_history_data), intent(out) :: thermal_histories
    integer :: irec
    real*4 :: t1

    allocate (thermal_histories%time(nrec),thermal_histories%temperature(nrec,nsurf), &
              thermal_histories%sample_temperature(nrec,nb_observation))
    allocate (thermal_histories%xsurf(nsurf),thermal_histories%ysurf(nsurf),thermal_histories%zsurf(nsurf))
    allocate (thermal_histories%sample_depth_x(nb_observation),thermal_histories%sample_depth_y(nb_observation), &
              thermal_histories%sample_depth_z(nb_observation))

    do irec=1,nrec
      read (100+istep,rec=irec) thermal_histories%time(irec),thermal_histories%temperature(irec,:)
      read (500,rec=irec) t1,thermal_histories%sample_temperature(irec,:)
      if (t1.ne.thermal_histories%time(irec)) error stop 'Thermal history times do not match'
    enddo

    thermal_histories%xsurf=xsurf
    thermal_histories%ysurf=ysurf
    thermal_histories%zsurf=zsurf
    thermal_histories%sample_depth_x=sample_depth_x
    thermal_histories%sample_depth_y=sample_depth_y
    thermal_histories%sample_depth_z=sample_depth_z
    thermal_histories%complete=.true.
  end subroutine capture_thermal_histories

  ! Interpolates one thermal history at requested observation times.
  subroutine interpolate_ttpath(nrec,nb_tt_paths,ztime,ztemp,ttpath_time,ttpath_temperature)
    integer, intent(in) :: nrec,nb_tt_paths
    real*4, intent(inout) :: ztime(nrec),ttpath_temperature(:)
    real*4, intent(in) :: ztemp(nrec),ttpath_time(:)
    integer :: k,irec
    real*4 :: timenow
    double precision :: rat

    timenow=ztime(nrec)
    ztime=ztime-timenow
    do k=1,nb_tt_paths
      ttpath_temperature(k)=ztemp(nrec)
      if (ttpath_time(k).gt.ztime(1)) then
        ttpath_temperature(k)=-9999.d0
      else
        do irec=1,nrec-1
          if ((ttpath_time(k)-ztime(irec))*(ttpath_time(k)-ztime(irec+1)).le.0.d0) then
            rat=(ttpath_time(k)-ztime(irec+1))/(ztime(irec)-ztime(irec+1))
            ttpath_temperature(k)=ztemp(irec+1)+(ztemp(irec)-ztemp(irec+1))*rat
          endif
        enddo
      endif
    enddo
  end subroutine interpolate_ttpath

  ! Predicts observation temperatures directly from buffered thermal histories.
  subroutine calculate_ttpath_from_histories(thermal_histories,nb_tt_paths,ttpath_time,ttpath_temperature, &
                                              iproc,nb_inverted_parameters)
    type(thermal_history_data), intent(in) :: thermal_histories
    integer, intent(in) :: nb_tt_paths(:),iproc,nb_inverted_parameters
    real*4, intent(in) :: ttpath_time(:,:)
    real*4, intent(inout) :: ttpath_temperature(:,:)
    integer :: i,nrec,nsurf
    real*4, allocatable :: ztime(:)

    if (.not.thermal_histories%complete) error stop 'Thermal histories are incomplete'
    if (.not.allocated(thermal_histories%time).or..not.allocated(thermal_histories%sample_temperature)) &
      error stop 'Observation thermal histories are missing'
    nrec=size(thermal_histories%time)
    nsurf=size(thermal_histories%sample_temperature,2)
    if (nrec.lt.1.or.size(thermal_histories%sample_temperature,1).ne.nrec) &
      error stop 'Invalid observation thermal histories'
    if (size(nb_tt_paths).ne.nsurf.or.size(ttpath_time,2).ne.nsurf.or.size(ttpath_temperature,2).ne.nsurf) &
      error stop 'Observation thermal history count mismatch'
    if (any(nb_tt_paths.lt.0).or.any(nb_tt_paths.gt.size(ttpath_time,1)).or. &
        any(nb_tt_paths.gt.size(ttpath_temperature,1))) error stop 'Invalid thermal history observation count'

    allocate (ztime(nrec))
    do i=1,nsurf
      ztime=thermal_histories%time
      call interpolate_ttpath(nrec,nb_tt_paths(i),ztime,thermal_histories%sample_temperature(:,i), &
                               ttpath_time(:,i),ttpath_temperature(:,i))
    enddo
    if (iproc.eq.0.and.nb_inverted_parameters.eq.0) print*,''
  end subroutine calculate_ttpath_from_histories

  ! Copies and shifts buffered observation histories for path output.
  subroutine extract_ttpath_from_histories(thermal_histories,ttpath_time,ttpath_temperature,iproc,nb_inverted_parameters)
    type(thermal_history_data), intent(in) :: thermal_histories
    double precision, intent(out) :: ttpath_time(:,:),ttpath_temperature(:,:)
    integer, intent(in) :: iproc,nb_inverted_parameters
    integer :: i,nrec,nsurf
    real*4 :: timenow

    if (.not.thermal_histories%complete) error stop 'Thermal histories are incomplete'
    if (.not.allocated(thermal_histories%time).or..not.allocated(thermal_histories%sample_temperature)) &
      error stop 'Observation thermal histories are missing'
    nrec=size(thermal_histories%time)
    nsurf=size(thermal_histories%sample_temperature,2)
    if (nrec.lt.1.or.size(thermal_histories%sample_temperature,1).ne.nrec) &
      error stop 'Invalid observation thermal histories'
    if (size(ttpath_time,1).ne.nrec.or.size(ttpath_time,2).ne.nsurf.or. &
        size(ttpath_temperature,1).ne.nrec.or.size(ttpath_temperature,2).ne.nsurf) &
      error stop 'Observation thermal history output shape mismatch'

    do i=1,nsurf
      ttpath_time(:,i)=thermal_histories%time
      ttpath_temperature(:,i)=thermal_histories%sample_temperature(:,i)
      timenow=ttpath_time(nrec,i)
      ttpath_time(:,i)=ttpath_time(:,i)-timenow
    enddo
    if (iproc.eq.0.and.nb_inverted_parameters.eq.0) print*,''
  end subroutine extract_ttpath_from_histories
end module thermal_history_module
