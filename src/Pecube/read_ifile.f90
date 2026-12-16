
!--------------------------------------------------------------------------------------------

subroutine read_ifile (nb_inverted_parameters,param,misfit,run, iproc)

    use Pecube
    
    !      implicit real*8 (a-h,o-z)
    implicit none
    
    type (version) :: vers
    type (parameters) p
    type (faulttype),dimension(:),allocatable::fault,faultp
    
    integer nb_inverted_parameters, iproc
    real*4 param(nb_inverted_parameters)
    real*4 misfit
    real*4 range(2,1024)
    real*4 times(1000)
    
    character run*5
    
    integer i
    double precision eps
    
    integer check
    
    call cpu_time (times(1))
    
    eps=tiny(eps)
    
    nb_inverted_parameters=0
    check = 0
    p%run_name = run
    call read_input_file (run//'/input/Pecube.in', 0, p, nb_inverted_parameters, range, param)

end subroutine read_ifile
