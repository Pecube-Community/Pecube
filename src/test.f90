program test

use Pecube

implicit none

type (parameters) p
integer nb_inverted_parameters
real*4 range(2,1024),par(1024)

nb_inverted_parameters = 0
par = 0.
range = 0.
call read_input_file ('Pecube.in', 1, p, nb_inverted_parameters, range, par)

print*,p%time_start

end program test
