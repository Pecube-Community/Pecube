    
    
! ---------------------------------------------------------------------------------
subroutine isinarray(array,val2find, nstep,res)

  double precision :: array(nstep),val2find
  integer :: nstep, res, i
  
  res = 0
  do i=1, nstep
    if ((array(i)+1e-3 - val2find) * (array(i)-1e-3 - val2find).lt.0.d0) then
        res = 1
    endif
  enddo
  
end subroutine isinarray
