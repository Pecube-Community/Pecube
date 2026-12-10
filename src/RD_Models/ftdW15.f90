

!-------------------------------------------------------------------------------------------
subroutine ftdW15(Uppm_bulk, Thppm_bulk, time_points, npts, erhos_W)
! Calculates an effective damage density at one time step for apatite He diffusion
! time must have the same endpoint as time_points
! Return the value for EDD at current time step

! Adapted from Greg Balco -- Berkeley Geochronology Center -- Feb 2009
! with previous modification by C. Willett and M. Fox -- 2015/2016
! Adapted by Maxime Bernard (Potsdam University) 

implicit none

!Variables
integer npts
double precision Uppm_bulk,Thppm_bulk,lambda238,lambda235,lambda232,lambdaf
double precision maxt,dty,LL,nq,Nu,N238,N235,N232,rho,rhov_B,erhos_W
double precision D238,D235,D232
double precision time_points(2),tago_W15(2),rho_v(2)

maxt = maxval(time_points)
dty = abs(time_points(npts) - time_points(npts-1))

!Set constants
lambda232 = 4.948e-11
lambda238 = 1.511e-10
lambda235 = 9.849e-10
lambdaf = 8.46e-17
 
!Track density eaquation constants 
LL = 8.1e-4
nq = 0.91
rho = 3.2 !Density for apatite

!----------- Compute atom number density concentrations of U, Th -------------
!Atoms/g concentrations of U, Th
NU = Uppm_bulk*1.e-6*6.02e23/238.02891 !g/g * (g/mol)^-1 = mol/g * ats/mol = ats/g
N238 = NU*(137.88/(137.88+1.))
N235 = NU*(1./(137.88+1))
N232 = Thppm_bulk*1.e-6*6.02e23/232.03806

!Convert to atoms/cm3
D238 = N238*rho !ats/g * g/cm3 = ats/cm3
D235 = N235*rho
D232 = N232*rho

!--------- Calculate track production in given time step ---------------------
!What time is it?
tago_W15 = maxt - time_points

!Do track generation calculation
!rho_v in tracks/cm3
rho_v = D238*(exp(lambda238*(tago_W15+dty))-exp(lambda238*tago_W15)) + &
        (7./8.)*D235*(exp(lambda235*(tago_W15+dty))-exp(lambda235*tago_W15)) + &
        (3./4.)*D232*(exp(lambda232*(tago_W15+dty))-exp(lambda232*tago_W15))
        
!Step 1 is a dummy step; set 0 to avoid confusion
rhov_B = rho_v(2)

!Effective damage density
!number of decays times lambda_fission/lambda_alpha times etching efficiency
!times etchable range of single fission fragment
erhos_W = rhov_B*(lambdaf/lambda238)*nq*LL

end subroutine ftdW15
