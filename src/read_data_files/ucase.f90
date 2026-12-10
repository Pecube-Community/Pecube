
!-----------------------------

function ucase(in) result (out)

! returns the uppercase version of the string in

implicit none

character (*), intent(in)  :: in
character(:), allocatable  :: out

integer                    :: i, j

out = trim(in)
do i = 1, len_trim(out)
j = iachar(out(i:i))
if ((j-97)*(j-122).le.0) out(i:i) = achar(j-32)
end do

end function ucase

!-----------------------------

!program test

!use read_data_module

!character*100, dimension(:,:), allocatable :: t
!character*100, dimension(:), allocatable :: f,s
!integer nx,ny
!integer i,j,k

!call read_data_files ('Test.csv',t,nx,ny,f,s)
!print*, 'Fields: ',(trim(f(k)),' ', k = 1, nx)
!print*, 'samples: ',(trim(s(k)),' ', k = 1, ny)
!  do j = 1, ny
!  print*, (trim(t(i,j)),' ', i = 1, nx)
!  enddo

!end program test

!program test

!call read_data_folder ('tmp', .true.)

!end program test

