      ! Calculates normalized TL signals for surface-node thermal histories.
      module surface_tl_calculation_module
      implicit none
      contains

      ! Runs the TL model using scratch records or an in-memory history.
      subroutine calculate_TL_impl (nrec,nsurf,nz,istep,nN,TL_doser,TL_D0,&
                TL_a,TL_b,TL_Et,TL_logs,TL_logrho,TL_Model,history_time,history_temperature)
!__________________________________________________________________________
! modified version of calculate_ages.f90 for TL
! Calculate TL n/N or ages signals (test version).
! Trapped-charge models are all stored in Trapped-charge.f90 file.
! 
! Author: Maxime Bernard
!__________________________________________________________________________

      implicit none

      integer nsurf,nrec,nz,istep,i,ij,irec,k
      real*4 nN(nsurf)
      real*4,dimension(:),allocatable::depth,ztime,ztemp,ztime_3,ztemp_3    
      real*4 zjunk,timenow,ftld(17),ftldmean,ftldsd,grainsize(nsurf)
      double precision fdist(200),alo,oldest_age,final_age,mean_fissiontrack_length
      double precision fissiontrack_dist(20,nsurf),tprevious
      double precision TL_doser,TL_D0,TL_a,TL_b,TL_Et,TL_logs,TL_logrho,params(8),res
      integer aftmodel
      integer iproc,nb_inverted_parameters, TL_Model
      real*4, intent(in), optional :: history_time(:),history_temperature(:,:)

      ! external TLModel
      external Luminescence
      double precision nnf_array(nrec,1),age_array(nrec,1),TL_Lmax
      integer no, io, TLModel

      if (present(history_time).neqv.present(history_temperature)) error stop 'Incomplete TL histories'
      if (present(history_time)) then
        if (nrec.lt.1) error stop 'Empty TL histories'
        if (size(history_time).ne.nrec) error stop 'Invalid TL history times'
        if (size(history_temperature,1).ne.nrec.or.size(history_temperature,2).lt.nsurf) &
          error stop 'Invalid TL history temperatures'
      endif

      allocate (ztime(nrec),ztemp(nrec),depth(nrec),ztime_3(nrec),ztemp_3(nrec))

      nN=0.

        do i=1,nsurf
        if (iproc.eq.0.and.nb_inverted_parameters.eq.0) call screen_counter (i,nsurf,0)
        ij=(i-1)*nz+1
        if (present(history_time)) then
            ztime=history_time
            ztemp=history_temperature(:,i)
        else
            call read_thermal_history(nrec,nsurf,istep,i,ztime,ztemp,depth)
        endif
        timenow=ztime(nrec)
        ztime=ztime-timenow

        no = 1
        io = 1
        nnf_array(:,1) = 0.d0
        age_array(:,1) = 0.d0
        ! Only the normalized signal is used; the required age output is discarded.
        TL_Lmax = 1.d0
        params(1) = TL_doser
        params(2) = TL_D0
        params(3) = TL_a
        params(4) = TL_Et
        params(5) = 0.
        params(6) = TL_logs
        params(7) = TL_b
        params(8) = TL_logrho
    
        if (TL_Model.eq.0) then
            call GOK_FAD_model (dble(ztime), dble(ztemp), nrec, TL_doser, TL_D0, TL_a, TL_Et,&
                                TL_logs, TL_b, TL_logrho,TL_Lmax,nnf_array,age_array,no,io)
            ! res = TLModel (dble(ztime), dble(ztemp), nrec, params)
        endif

        nN(i) = nnf_array(nrec,1)
        
        enddo

      if (iproc.eq.0.and.nb_inverted_parameters.eq.0) print*,''

      deallocate (ztime,ztime_3,ztemp,ztemp_3,depth)

      return
      end subroutine calculate_TL_impl
      end module surface_tl_calculation_module

      ! Preserves the legacy scratch-history TL interface.
      subroutine calculate_TL (nrec,nsurf,nz,istep,nN,TL_doser,TL_D0,&
                TL_a,TL_b,TL_Et,TL_logs,TL_logrho,TL_Model)
      use surface_tl_calculation_module, only: calculate_TL_impl
      implicit none
      integer :: nrec,nsurf,nz,istep,TL_Model
      real*4 :: nN(nsurf)
      double precision :: TL_doser,TL_D0,TL_a,TL_b,TL_Et,TL_logs,TL_logrho
      call calculate_TL_impl(nrec,nsurf,nz,istep,nN,TL_doser,TL_D0,TL_a,TL_b,TL_Et,TL_logs,TL_logrho,TL_Model)
      end subroutine calculate_TL
