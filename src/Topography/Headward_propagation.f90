

subroutine Headward_propagation(topomag,topoRef, z, topooffset, istep, nstep, amplification, nsurf, Di_percent,&
                    time_incision_start,time_incision_stop, Zinit, Zpresent, time, time_prev, Zmin, Zmax,tauH)

    ! Routine to get a wave propagating upvalley

    ! W : propagation rate [m/Myr]
    ! Di : relative depth of incision (%)
    ! time_incision_start : Onset timing of wave propagation [Ma]
    ! time_incision_stop : ending time of wave propagation [Ma]
    ! Zinit: initial elevation before incision 
    ! Zpresent: present topography (elevation)

    ! Zmin: min elevation at time of wave propagation start
    ! Zmax: max elevation at time of wave propagation start
    ! amplification = array of size nx*ny where to store spatial variation of topo amplitude
    ! z: new topography
    ! time_prev > time

    ! Authors: Maxime Bernard

    implicit none

    integer nsurf, istep, nstep, ij
    double precision Di, W, time_incision_start,time_incision_stop, time_diff, tauH
    double precision topoRef, time, time_prev, Di_percent, wave_front, wave_front_prev
    double precision minR, maxR, Zmin, Zmax,  check, Amp, dt, current_ftime, ftime_prev
    double precision topooffset(nstep+1), topomag(nstep+1), tol
    double precision amplification(nsurf), rate(nsurf), Zpresent(nsurf), z(nsurf), Zinit(nsurf)
    double precision time_after_wave, time_after_wave_array(nsurf)

    !!!!! Parameters !!!!
    Di = Di_percent/100
    tol = 1e-8
    time_diff = time_incision_start - time_incision_stop
    if (time_prev.eq.time_incision_start) time_prev = time_incision_start+1e-8
    ! Get wave propagation rate (km/Myr)
    W = (Zmax - Zmin) / (time_incision_start - time_incision_stop) ! for constant wave propagation rate (i.e., linear increase of wave front)
    
    !!!!! Handle non-linear change of wave propagation rate !!!!!!
    current_ftime = 0.0
    if (time.ge.time_incision_start) then ! if the wave propagation did not start yet the wave front stay at minimum elevation
        current_ftime = 0.0
    elseif (time.le.time_incision_stop) then ! if the wave propagation finished  the wave front is at maximum elevation
        current_ftime = 1.0
    else
        current_ftime = 1 - (time - time_incision_stop) / ( time_incision_start - time_incision_stop)
    endif
    ! for previous time step
    ftime_prev = 0.0
    if (time_prev.ge.time_incision_start) then ! if the wave propagation did not start yet the wave front stay at minimum elevation
        ftime_prev = 0.0
    elseif (time_prev.le.time_incision_stop) then ! if the wave propagation finished  the wave front is at maximum elevation
        ftime_prev = 1.0
    else
        ftime_prev = 1 - (time_prev - time_incision_stop) / ( time_incision_start - time_incision_stop)
    endif
    ! Apply non-constant propagation rate
    if (tauH.ne.0.0) then
        current_ftime = ( 1 - exp(-current_ftime * tauH / ( time_incision_start - time_incision_stop))) / &
                (1 - exp(-tauH / ( time_incision_start - time_incision_stop)))
        
        ftime_prev = ( 1 - exp(-ftime_prev * tauH / ( time_incision_start - time_incision_stop))) / &
                (1 - exp(-tauH / ( time_incision_start - time_incision_stop)))
    endif
    
    !!!!! Get the elevation of wave front !!!!
    wave_front = Zmin + W*(time_incision_start - time_incision_stop) * current_ftime
    wave_front_prev = Zmin + W*(time_incision_start - time_incision_stop) * ftime_prev
    
    ! print *,'time = ', time
    ! print *,'time_prev = ', time_prev
    ! print *,'time_incision_start = ', time_incision_start
    ! print *,'time_incision_stop = ', time_incision_stop
    ! print *,'W = ', W
    ! print *,'Di = ', Di
    ! print *,'zmin = ', Zmin
    ! print *,'tauH = ', tauH
    ! print *,'wave_front = ', wave_front
    ! print *,'wave_front_prev = ', wave_front_prev
    ! print *,'current_ftime = ', current_ftime
    ! print *,'ftime_prev = ', ftime_prev
    ! print *,' '
    
    ! Do propagation (get new amplitude)
    if (time.eq.0.0) then
        amplification(:) = 1.0 ! this should be equal to amplification at the ending time of wave propagation
    elseif (time.lt.time_incision_start.and.time.ge.time_incision_stop) then
        minR = wave_front_prev
        maxR = wave_front
        do ij=1,nsurf
            ! Topo in wave mask
            if (Zinit(ij).ge.minR.and.Zinit(ij).lt.maxR) then
                ! amplification(ij) = amplification(ij) + (Di*(1-amplification(ij)))
                ! We assume the incision during this time step is only due to the wave
                ! applied to the amp at time = time_prev
                ! Amplification now
                amplification(ij) = amplification(ij) + (Di*(1-amplification(ij)))
            ! topo above wave
            elseif (Zinit(ij).ge.maxR) then
                amplification(ij) = topomag(istep+1)
            ! topo below wave
            elseif (Zinit(ij).lt.minR) then !Below wave, rate of incision = regional rate of incision
                !time_after_wave = (Zinit(ij) - Zmin) / W + time_incision_start
                rate(ij) = (topomag(istep+1) - topomag(istep)) / (time_prev - time)
                !dt = time_after_wave - time
                amplification(ij) = amplification(ij) + rate(ij)* (time_prev - time)
            endif
        enddo
    elseif (time.lt.time_incision_stop) then
        ! All elevation are below the wave front and incised at regional rate
        !time_after_wave_array = (Zinit - Zmin) / W + time_incision_start
        rate = (topomag(istep+1) - topomag(istep)) / (time_prev - time)
        amplification = amplification + rate * (time_prev - time)
        ! Ensure Amplification <= 1
        do ij=1,nsurf
            if (amplification(ij).gt.1) amplification(ij) = 1
        enddo
    else ! if time >= time_incision start
        amplification(:) = topomag(istep+1)
    endif

    ! Get new elevation
    z(:) = topoRef - (amplification * (topoRef - Zpresent)) + topooffset(istep+1)

end subroutine Headward_propagation
