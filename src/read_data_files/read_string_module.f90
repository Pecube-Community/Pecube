
!----------------------------

module read_string_module

!----------------------------

interface read_string

!----------------------------

function read_string (unit, istring, jstring) result (out)

integer, intent(in)  :: unit, istring, jstring
character(:), allocatable  :: out

end function read_string

end interface

!----------------------------

end module read_string_module
