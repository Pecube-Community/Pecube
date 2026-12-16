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
      real*4 zjunk,timenow,t1,t2
      integer iproc,nb_inverted_parameters
      double precision rat,depth

        do i=1,nsurf
        ij=(i-1)*nz+1
            do irec=1,nrec
            read (100+istep,rec=irec) t1,(zjunk,k=1,i-1),t2, &
                                    (zjunk,k=i+1,nsurf), &
                                    (zjunk,k=1,i-1),zjunk
            ttpath_time(irec,i)=t1
            ttpath_temperature(irec,i)=t2
            enddo
        timenow=ttpath_time(nrec,i)
        ttpath_time=ttpath_time-timenow
        enddo

      if (iproc.eq.0.and.nb_inverted_parameters.eq.0) print*,''

      return
      end
