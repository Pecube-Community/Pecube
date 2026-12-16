!--------------------------------------------------------------------------------------------
!This version of Pecube is compatible with PecubeGUI

program Main

 use Pecube
 use thermal_history_module, only: thermal_history_data,forward,age_calculation,calculate_model_misfit
 use postprocessing_state_module, only: postprocessing_state_data
 type (version) :: vers
 type (parameters) :: p, p0
 type (thermal_history_data) :: thermal_histories
 type (postprocessing_state_data) :: postprocessing_state
 integer :: nb_inverted_parameters, ninter, ierr
 real*4, dimension(1024) :: par
 real*4, dimension(2,1024) :: range
 real*4 :: misfit, val1, val2, dval
 real*4, dimension(:), allocatable :: param_array
 character*5 run
 character*15 value_string

 character*9 arg
 integer :: numarg

 integer k
 character*9 cparam(1024)
 character*7 cAges(1024)
 logical is_unix ! Maxime


 numarg=command_argument_count()
 if (numarg.eq.0) then
  write (*,*) 'You need to specify a run directory (i.e. RUN00 for example)'
  stop 'End of run'
 else
   call getarg (1,arg)
   if (arg.eq.'--version') then
      write (*,*) vers%str
      stop
   else
      run = arg
   endif
 endif
 ! Check Os system
 call GetOperatingSystem(is_unix)

 ! checks that the run directory exists, otherwise exits

 open (7,file=run//'/input/Pecube.in',status='unknown',err=999)
 goto 998
 999 write (*,*) 'Cant open/create '//run//'/input/Pecube.in'
 write (*,*) 'Check that the directory '//run//'/input exists'
 stop
 998 continue
 close (7)

 if (is_unix) then
    call system ('rm '//run//'/output/*')
    ! For NA do not delete na.nad, can be reused...
    call system ('rm '//run//'/NA/NA_int_res.csv')
    call system ('rm '//run//'/NA/NA_results.csv')
    call system ('rm '//run//'/NA/na.in')
    call system ('rm '//run//'/NA/models.in')
    call system ('mkdir "'//run//'/output"')
    call system ('mkdir "'//run//'/data"')
    call system ('mkdir "'//run//'/NA"')
    call system ('mkdir "'//run//'/LOG"')
 else
    call system ('del /Q '//run//'\output\*')
    call system ('del /Q '//run//'\NA\NA_int_res.csv')
    call system ('del /Q '//run//'\NA\NA_results.csv')
    call system ('del /Q '//run//'\NA\na.in')
    call system ('del /Q '//run//'\NA\models.in')
  call system ('del /Q '//run//'\NA\Age*')
  call system ('del /Q '//run//'\NA\Elevation*')
    call system ('mkdir "'//run//'/output"')
    call system ('mkdir "'//run//'/data"')
    call system ('mkdir "'//run//'/NA"')
    call system ('mkdir "'//run//'/LOG"')
 endif
 nb_inverted_parameters = 0
 par = 0.

 call read_input_file (run//'/input/Pecube.in', 0, p0, nb_inverted_parameters, range, par)
 if (p0%echo_input_file.gt.0.and.nb_inverted_parameters.eq.0) then
  write (*,*) '---------------------------------------------------------------------------------'
  write (*,*) '-------------------------------Pecube--------------------------------------------'
  write (*,*) '---------------------------------------------------------------------------------'
  write (*,*) 'version:',vers%str
  write (*,*) '---------------------------------------------------------------------------------'
  write (*,*) '-----------------------Echoing input parameters----------------------------------'
  write (*,*) '---------------------------------------------------------------------------------'
 endif

 nb_inverted_parameters = 0
 par = 0.
 range = 0.
 if (p0%echo_input_file.eq.4) write (*,*) 'Complete list of model parameters'
 call read_input_file (run//'/input/Pecube.in', p0%echo_input_file, p, nb_inverted_parameters, range, par)
 if (p0%echo_input_file.eq.4) stop

 if (p0%echo_input_file.gt.0.and.nb_inverted_parameters.eq.0) then
  write (*,*) '---------------------------------------------------------------------------------'
 endif

 if (nb_inverted_parameters.ne.0) then
    do k=1,1024
       ! Parameters and Age label
     write (cparam(k),'(a5,i4)') 'Param',k
       write (cAges(k),'(a3,i4)') 'Age',k
     if (k.lt.10) then
          cparam(k)(6:8)='000'
          cAges(k)(4:6) = '000'
     elseif (k.lt.100) then
          cparam(k)(6:7)='00'
          cAges(k)(4:5) = '00'
     elseif (k.lt.1000) then
          cparam(k)(6:6)='0'
          cAges(k)(4:4) = '0'
       endif
    enddo
    open (71,file=run//'/NA/NA_int_res.csv',status='unknown')
    ! write (71,'(1025a)') 'Misfit',(','//cparam(k),k=1,nb_inverted_parameters),',','datascore'
    write (71,'(1025a)') 'Misfit',(','//cparam(k),k=1,nb_inverted_parameters)
    close (71)
    open  (71,file=run//'/NA/na.in',status='unknown')
    if (p%inversion_mode.eq.2) then ! batch mode
       write (71,'(a)') '#'
       write (71,'(a)') '#       Uniform MC input options file'
       write (71,'(a)') '#'
       write (71,'(a)') '0         : Algorithm type (NA or Uniform MC: 1=MC,0=NA)'
    else
     write (71,'(a)') '#'
       write (71,'(a)') '#       Neighbourhood Algorithm input options file'
       write (71,'(a)') '#'
       write (71,'(a)') '0         : Algorithm type (NA or Uniform MC: 1=MC,0=NA)'
    endif
    write (71,'(i5,a)') p%maximum_number_of_iterations,'         : Maximum number of iterations'
    write (71,'(i5,a)') p%sample_size_for_first_iteration,'        : Sample size for first iteration'
    write (71,'(i5,a)') p%sample_size_for_all_other_iterations,'         : Sample size for all other iterations'
    write (71,'(i5,a)') p%number_of_cells_to_resample,'         : Number of cells to re-sample'
    if (p%inversion_mode.eq.2) then !Batch mode
       write (71,'(a)') 'y,210728  : Use Quasi random number generator ? (y/n);random seed'
       write (71,'(a)') '2         : Type of initial sample (0=random;1=read in a NAD file)'
    else
       write (71,'(a)') 'n,210728  : Use Quasi random number generator ? (y/n);random seed'
       if (p%inversion_mode.eq.1) then ! from previous inversion file (na.nad)
          write (71,'(a)') '1         : Type of initial sample (0=random;1=read in a NAD file)'
       else
          write (71,'(a)') '0         : Type of initial sample (0=random;1=read in a NAD file)'
       endif
    endif
    write (71,'(a)') '2         : Output information level (0=silent,1=summary info,2=1+models)'
    write (71,'(a)') 'y         : Turn timing mode on ? (y/n)'
    write (71,'(a)') 'n         : Turn debug mode on ? (y/n)'
    close (71)

    ! open (71,file=run//'/NA/He43.csv',status='new',action='write',position='rewind')
    ! close (71)
    

    if (p%inversion_mode.eq.2) then
    
       ! First write the list of parameter values in misfit.in
       open (unit=72,file=run//'/NA/models.in',status='unknown',iostat=ierr,position='rewind')
       ! Check if the file was opened successfully
       if (ierr /= 0) then
            print *, 'Error opening misfit.in file'
            stop
       endif
       val1 = range(1,1) ! min value for parameter to batch
       val2 = range(2,1) ! max value for parameter to batch
       ninter = p%sample_size_for_first_iteration-1 ! number of intervals
       allocate (param_array(ninter+2))
       dval = (val2 - val1) / ninter
       param_array = (/((val1+dval*(i-1)), i=1,ninter+2)/)
       do k=1,ninter+2
        ! Write empty line
        write (72,'(g2.0)') '  '
          ! write random misfit
          write (72,'(A)') '0.5' 
          ! write parameter value
          write (value_string,'(g15.5)') param_array(k)
          write (72,'(A)') adjustl(value_string)
       enddo
       close(72)
      
       ! Initiate file to write ages
       if (p%age_ESR_flag.ne.0.) then
      open (71,file=run//'/NA/AgeESR.csv',status='new',action='write',position='rewind')
      close (71)
     endif
     if (p%age_AHe_flag.ne.0.) then
      open (71,file=run//'/NA/AgeApatiteHelium.csv',status='new',action='write',position='rewind')
      
        ! write (71,'(1025a)') 'Misfit',(','//cAges(k),k=1,nb_inverted_parameters)
      ! write (71,'("Predicted Apatite Helium Ages")')
      close (71)
     endif
     if (p%age_AFT_flag.ne.0.) then
      open (71,file=run//'/NA/AgeApatiteFT.csv',status='new',action='write',position='rewind')
        ! write (71,'(1025a)') 'Misfit',(','//cAges(k),k=1,nb_inverted_parameters)
      ! write (71,'("Predicted Apatite FT Ages")')
      close (71)
     endif
     if (p%age_ZHe_flag.ne.0.) then
      open (71,file=run//'/NA/AgeZirconHelium.csv',status='new',action='write',position='rewind')
        ! write (71,'(1025a)') 'Misfit',(','//cAges(k),k=1,nb_inverted_parameters)
      ! write (71,'("Predicted Zircon Helium Ages")')
      close (71)
     endif
     if (p%age_ZFT_flag.ne.0.) then
      open (71,file=run//'/NA/AgeZirconFT.csv',status='new',action='write',position='rewind')
        ! write (71,'(1025a)') 'Misfit',(','//cAges(k),k=1,nb_inverted_parameters)
      ! write (71,'("Predicted Zircon FT Ages")')
      close (71)
     endif
     if (p%age_KAr_flag.ne.0.) then
      open (71,file=run//'/NA/AgeKSparArgon.csv',status='new',action='write',position='rewind')
        ! write (71,'(1025a)') 'Misfit',(','//cAges(k),k=1,nb_inverted_parameters)
      ! write (71,'("Predicted K-spar Argon Ages")')
      close (71)
     endif
     if (p%age_BAr_flag.ne.0.) then
      open (71,file=run//'/NA/AgeBiotiteArgon.csv',status='new',action='write',position='rewind')
        ! write (71,'(1025a)') 'Misfit',(','//cAges(k),k=1,nb_inverted_parameters)
      ! write (71,'("Predicted Biotite Argon Ages")')
      close (71)
     endif
     if (p%age_MAr_flag.ne.0.) then
      open (71,file=run//'/NA/AgeMuscoviteArgon.csv',status='new',action='write',position='rewind')
        ! write (71,'(1025a)') 'Misfit',(','//cAges(k),k=1,nb_inverted_parameters)
      ! write (71,'("Predicted Muscovite Argon Ages")')
      close (71)
     endif
     if (p%age_HAr_flag.ne.0.) then
      open (71,file=run//'/NA/AgeHornblendeArgon.csv',status='new',action='write',position='rewind')
        ! write (71,'(1025a)') 'Misfit',(','//cAges(k),k=1,nb_inverted_parameters)
      ! write (71,'("Predicted Hornblende Argon Ages")')
      close (71)
     endif
      
      !   ! Initiate file to write elevation
      ! open (71,file=run//'/NA/ElevationPredicted.csv',status='new',action='write',position='rewind')
      ! close (71)
    endif
  endif

  if (nb_inverted_parameters.eq.0) then
    ! Call Pecube - return therma histories
    misfit=9999.
    call forward (nb_inverted_parameters, par, run, 0, thermal_histories, postprocessing_state)
    if (postprocessing_state%ready) then
      call age_calculation(nb_inverted_parameters,run,0,thermal_histories,postprocessing_state)
      call calculate_model_misfit(nb_inverted_parameters,par,misfit,run,0,thermal_histories,postprocessing_state)
    endif
  else
    call NA (nb_inverted_parameters, range, run)
  endif

end program Main
