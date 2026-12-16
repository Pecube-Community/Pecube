      subroutine extract_ttpath (nrec,nsurf,nz,istep,ttpath_time,ttpath_temperature, &
                                 iproc,nb_inverted_parameters)
!__________________________________________________________________________
!This file has been changed to use ketcham program. 
!original version is found in calculate_ages_old.f90 in this same folder
!by VKP
!__________________________________________________________________________

      implicit none

      integer nsurf,nrec,nz,istep,i,ij,irec,k
      double precision ttpath_time(nrec,nsurf),ttpath_temperature(nrec,nsurf)
      real*4 zjunk(nrec),timenow,t1(nrec),t2(nrec)
      integer iproc,nb_inverted_parameters
      double precision rat,depth

        do i=1,nsurf
        ij=(i-1)*nz+1
            call read_thermal_history(nrec,nsurf,istep,i,t1,t2,zjunk)
            do irec=1,nrec
            ttpath_time(irec,i)=t1(irec)
            ttpath_temperature(irec,i)=t2(irec)
            enddo
        timenow=ttpath_time(nrec,i)
        ttpath_time(:,i)=ttpath_time(:,i)-timenow
        enddo

      if (iproc.eq.0.and.nb_inverted_parameters.eq.0) print*,''

      return
      end
