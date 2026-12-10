subroutine Synthetic_topography(topomag,topoRefflag, z, topooffset, istep, nstep, nsurf,&
                    X,lambda,Final_offset,phase_array,Final_amp,Final_phase,topo_ref_custom,nx,ny)
                    
    ! Generate a synthetic topography (sinusoidal) for each time step.
    ! topography is controlled by:
    !  - topomag: amplification of relief at time(istep)
    !  - topoRefflag: flag for reference elevation from which to apply amplification
    !  - topooffset: vertical offset on z (m) at time(istep)
    !  - X: distance along longitude (m)
    !  - lambda: topography wavelength (m)
    
    ! output is z: the topography at time(istep)
     implicit none
     
     integer nsurf, istep, nstep, ij, topoRefflag,nx,ny
     double precision topoRef, pi, lambda
     double precision topooffset(nstep+1), topomag(nstep+1), phase_array(nstep+1)
     double precision Zpresetn(nsurf), z(nsurf), X(nsurf),Final_offset,Final_amp,Final_phase
     double precision FinalTopo(nsurf), topo_ref_custom
     
     pi = 3.1415927
     ! Final topography
     do ij=1,nsurf
        FinalTopo(ij) = (Final_amp/2*sin(2*pi* (X(ij)+ Final_phase) / lambda) + Final_offset)
     enddo  
     ! Get reference topography from final topography
     if (topoRefflag.eq.0) then !from sea level
      topoRef = 0
    elseif (topoRefflag.eq.1) then !from min elevation
      topoRef = minval(FinalTopo(:))
    elseif (topoRefflag.eq.2) then !from max elevation
      topoRef = maxval(FinalTopo(:))
    elseif (topoRefflag.eq.3) then !from mean elevation
      topoRef = sum(FinalTopo(:))/(nx*ny)
    elseif (topoRefflag.eq.4) then !from custom elevation
      topoRef = topo_ref_custom
    elseif (topoRefflag.eq.5) then !from mean elevation but varying amplitude
      topoRef = sum(FinalTopo(:))/(nx*ny)
    endif !end Maxime
            
            
     ! topography at time(istep)
     do ij=1,nsurf
        z(ij) = topoRef - (topomag(istep) * (topoRef - (Final_amp/2*sin(2*pi* (X(ij)+ Final_phase + phase_array(istep)) / lambda) +&
        Final_offset))) + topooffset(istep)
     enddo  
    
    
                
end subroutine Synthetic_topography
