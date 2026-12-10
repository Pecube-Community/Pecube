

subroutine get_initial_topo(topomag, topooffset, timek, nstep, topoRef, Zpresent, nsurf,&
                            time_incision_start,time_incision_stop, NewTopo)

    ! Routine to get initial topography before wave propagation

    ! topoRef: Reference topography
    ! Zpresent: Present-day topography
    ! time_incision : Onset timing of wave propagation [Ma]
    ! timek: model time array (time increases)
    ! maxTime: Starting time of modelling (Ma)

    implicit none

    integer nsurf,nstep,istep,ind
    double precision topoRef, topomag(nstep), topooffset(nstep), timek(nstep+1), Zpresent(nsurf)
    double precision topomag2(nstep+1), topooffset2(nstep+1)
    double precision time, rate, NewTopo(nsurf), amplification, Toffset
    double precision time_incision_stop, time_incision_start, maxTime, tol
    

    tol = 1e-8
    maxTime = maxval(timek(:))
    ! Consider last time step for amplification and offset
    topomag2 = 0.0
    topomag2(1:nstep) = topomag
    topomag2(nstep+1) = 1.0
    topooffset2 = 0.0
    topooffset2(1:nstep) = topooffset
    topooffset2(nstep+1) = 0.0

    ! First find index time incision start
    ind = nstep +1 !Default is last time step (i.e., t = 0)
    do istep=1,nstep
        time = timek(istep)
        ! print *, 'timek = ', timek(istep)
        ! print *, 'maxTime = ', maxTime
        if (time.lt.time_incision_start) then ! We take the first index that is lower than tstart
            ind = istep
            goto 999
        endif
    enddo

    999 continue

    ! Amplification
    if (ind.eq.1) then 
        ! If we start wave propagation at the start of the modelling 
        ! then amplification equal the user input amplification for the initial topography
        rate = 0.0
        amplification = topomag2(1)
        ! Offset
        Toffset = topooffset2(1) 
    else
        ! We search for the amplification value at time of wave propagation start
        rate = (topomag2(ind)+tol - topomag2(ind-1)+tol) / (timek(ind-1) - timek(ind))
        amplification = topomag2(ind-1) + rate * (timek(ind-1) - time_incision_start)
        ! Offset
        rate = (topooffset2(ind-1)+tol - topooffset2(ind)+tol) / (timek(ind-1) - timek(ind))
        Toffset = topooffset2(ind-1) - rate * (timek(ind-1) - time_incision_start)
    endif
    
    ! Get topo at the onset of incision
    NewTopo(:) = topoRef - (amplification *(topoRef-Zpresent)) + Toffset
    
end subroutine get_initial_topo