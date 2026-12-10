



!----------------------------------------------------------------------------------------------------
subroutine Romberg_integration(integrand,grainsize,res,nrad)

    implicit none
    integer decdigs, maxSt, minSt, st,j,i,nrad
    real, dimension(:), allocatable:: romall
    real, dimension(:,:), allocatable::rom
    real h,sumRom,integrand(nrad), res
    real *4 grainsize
    decdigs = 10

    allocate (romall(nrad))
    allocate (rom(2,decdigs))
    
    !Romberg integration algorithms
    rom = 0.
    romall(:) = integrand(:)
    h = grainsize - 0
    rom(1,1) = h*(romall(1)+romall(nrad))/2
    do i=2,decdigs
        st = 2**(decdigs-i+1)
        maxSt = 2**(decdigs-1)  
        minSt = st/2 + 1
        sumRom = 0.
        do j=minSt,maxSt,st
            sumRom = sumRom + romall(j)
        enddo
        rom(2,1) = (rom(1,1)+h*sumRom)/2
        do j=1,i-1
            rom(2,j+1) = ((4**j)*rom(2,j)-rom(1,j))/((4**j)-1)
        enddo
        rom(1,1:i) = rom(2,1:i)
        h=h/2
    enddo
    res = rom(1,decdigs)
    
    deallocate (romall, rom)
    
end subroutine 




