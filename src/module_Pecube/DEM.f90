
!--------------------------------------------------------------------------------------------

module DEM

!--------------------------------------------------------------------------------------------

interface ExtractDEM

subroutine ExtractDEM (lonmin, latmin, nx, ny, demout, PecubeFnme, DEMFnme)

double precision, intent(in) :: lonmin, latmin
integer, intent(in) :: nx, ny
double precision, dimension(:,:), pointer, optional, intent(out) :: demout
character*(*), optional, intent(in) :: PecubeFnme, DEMFnme

end subroutine ExtractDEM

end interface ExtractDEM

!--------------------------------------------------------------------------------------------

end module DEM

!--------------------------------------------------------------------------------------------
