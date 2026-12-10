
!--------------------------------------------------------------------------------------------

subroutine rescale_parameter (max_val,range,nd, new_par_val,ref)

! This routine give a new value for the parameter if its value is 
! above another parameter value set by the user (for inversion)
! ref is whether the user wish the maximum value (ref = 0) or
! the minum value (ref = 1)
integer nd, ref
double precision new_par_val,max_val,u
real*4,intent(inout)::range(2,1024)

call RANDOM_NUMBER(u)

if (ref.eq.0) then
    new_par_val = range(1,nd) + (max_val-range(1,nd))*u
elseif (ref.eq.1) then
    new_par_val = max_val + (range(2,nd) - max_val)*u
endif
! print *, 'u = ', u, max_val, range(1,nd), range(2,nd)

end subroutine rescale_parameter


