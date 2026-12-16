
!--------------------------------------------------------------------------------------------

subroutine user_init (nb_inverted_parameters,range,scales)

implicit none

real*4 range(2,*)
real*4 scales(*)
integer nb_inverted_parameters

scales(1:nb_inverted_parameters)=-1.

end subroutine user_init
