

!-------------------------------------------------------------------------------------------
subroutine RD17(time, temperature, ntime, nrad, Uppm_array, Thppm_array, rad, D0a2, He_flag, diffusivities, rhov_stored,&
            data_ADAM_array)

! This subroutine compute the diffusivity according to the amount of radiation damages (ADAM)
! This script has been provided by Chelsea Willett (Willett et al., 2017)
! Authors: Chelsea Willett (University of California, Berkeley) and Matthew Fox (University College London)
! Adapted by Maxime Bernard (Potsdam University)

implicit none
integer ntime,nrad,i,j,nstep,lower_t_fine,upper_t_fine,ind_EDD,aa,He_flag
double precision time(ntime), temperature(ntime)
real diffusivities(ntime)
real Uppm_array(nrad), Thppm_array(nrad)
real *4 rad
real *8 D0a2
double precision Uppm_W, Thppm_W
double precision Etrap, D0a2_W
real omega, psi, rhov_stored

!Decay constants
double precision lambda235, lambda238, lambda232

double precision R
real dtf(ntime)

!Variables
double precision EDD_prev,N238,N235,temp_step,u_fine,erhos_W,dt_small,EDD_now,EL_W
double precision lnD0a2_interp,Ea_interp,EDD_lower,EDD_higher,Ea_lower,Ea_higher
double precision lnD0a2_lower,lnD0a2_higher,weight,check_interp,c0_Ea,c1_Ea,c2_Ea,c3_Ea,c3_Ea_interp
double precision c0_d0,c1_d0,c2_d0,alpha0,alpha_Ea,delta_Ea,Ea_new,c3_d0,c3_d0_interp
double precision alpha_d0,delta_LnD0a2,lnD0a2_new,EDD_out_Ea_interp,Ea_new_lower
double precision Ea_new_higher,check_weight,EDD_out_lnD_interp,lnD_new_lower,lnD_new_higher
double precision EDD_new,diff_calc_EDD_Ea,D_temp,time_years(ntime),tempK(ntime)
double precision NTh_vector(ntime),N238_vector(ntime),N235_vector(ntime),NU_vector(ntime)
integer ind_Ea,ind_lnD,nb_data
double precision,dimension(:),allocatable::EDD_data,Ea_data,lnD0a2_data,Tago
double precision,dimension(:),allocatable::K_step
double precision,dimension(:),allocatable::time_points_fine,temp_points_fine,Tt_fine,temp_fine
double precision,dimension(:),allocatable::time_points_small
double precision,dimension(3,1000000)::data_ADAM_array

Etrap = 34*1.e3 !J/mol
omega = 1.e-22
psi= 10.e-13
nb_data = 1.e6
D0a2_W = D0a2

!No zonation
Uppm_W = Uppm_array(1)
Thppm_W = Thppm_array(1)

!Decay constants
lambda232 = 4.948e-11
lambda238 = 1.511e-10
lambda235 = 9.849e-10

R = 8.3144598 !J/(K*mol)
if (He_flag.eq.1) then
    dtf(2:ntime) = abs(time(2:ntime)-time(1:ntime-1)) !a minute time step 
    time_years = time !time is already in years
else
    dtf(:) = 1.e5 !smaller time step for diffusion
    time_years = (maxval(time)-time)*1e6
endif

tempK = temperature + 273.15 !temperature in Kelvin

EDD_prev = 0. !initialize to be cumulatively summed in solver loop

!----------- Initialisation ------------
!Open up the curves that relate Ea and lnD0a2 to damage
!Flowers et al (2009) supplementary figures
! allocate (data_array(3,nb_data))
allocate (EDD_data(nb_data),Ea_data(nb_data), lnD0a2_data(nb_data))

! open (17, file='src/Willett_data.txt',status='old',action='read')
! !First row = EDD; Second row = Ea, third row = ln(D0/a²)
! read (17,*) data_array
! close (17)

!Assign data to variables
EDD_data(:) = data_ADAM_array(1,:)
Ea_data(:) = data_ADAM_array(2,:)
lnD0a2_data(:) = data_ADAM_array(3,:)
EL_W = minval(Ea_data(:))*1000.

!Calculate how much parent you have at each time step going backwards
!from today's observed concentrations, no zonation
!Calculate [Th] going back
allocate (Tago(ntime))
Tago = maxval(time_years) - time_years
NTh_vector = Thppm_W*exp(lambda232*Tago)

!Calculate [U] going back, account for two isotopes
N238 = Uppm_W*(137.88/(137.88+1))
N238_vector = N238*exp(lambda238*Tago)

N235 = Uppm_W*(1/(137.88+1))
N235_vector = N235*exp(lambda235*Tago)
NU_vector = N238_vector + N235_vector

!Define parameters - from Willett et al. 2017 EPSL
c0_Ea = 58.6;
c1_Ea = 1.;
c2_Ea = -21820.;
c0_d0 = 58.4; ! fit done in Millions-of-years
c1_d0 = 1.; ! fit done in Millions-of-years
c2_d0 = -21700.; ! fit done in Millions-of-years

!Initialize vector to store diffusivities
allocate (K_step(ntime))
K_step = 0.

!------------- Compute diffusivities -------------------
allocate (time_points_fine(2), temp_points_fine(2))
allocate (time_points_small(2))
do i=2, ntime !step 1 is all zeros, start at step 2

    !Compute temperature
    temp_step = (tempK(i) + tempK(i-1))/2
    
    !Generate a miniature Tt path for subloop
    time_points_fine(:) = (/time_years(i-1), time_years(i)/)
    temp_points_fine(:) = (/tempK(i-1), tempK(i)/)
    nstep = (time_points_fine(2)-time_points_fine(1))/dtf(i)
    
    allocate(Tt_fine(nstep+1),temp_fine(nstep+1))
    Tt_fine = (/(time_points_fine(1)+(j-1)*dtf(i),j=1,nstep+1)/)

    !Redefine temperature on a regular vector
    temp_fine(:) = 0.
    temp_fine(1) = temp_points_fine(1)
    lower_t_fine = 1 !index of time points below current value of Tt
    upper_t_fine = 2 !index of time points above current value of Tt
    do j=2,nstep
        u_fine = (time_points_fine(lower_t_fine)-Tt_fine(j))&
            / (time_points_fine(lower_t_fine)-time_points_fine(upper_t_fine))
        temp_fine(j) = (1-u_fine)*temp_points_fine(lower_t_fine) + &
            u_fine*temp_points_fine(upper_t_fine)
        if (Tt_fine(j+1).gt.time_points_fine(upper_t_fine)) then
            lower_t_fine = lower_t_fine + 1
            upper_t_fine = upper_t_fine + 1
        endif
    enddo
    temp_fine(nstep+1) = temp_points_fine(2)

    !Now go within the detailed time-history
    do aa=2,size(temp_fine)
        dt_small = Tt_fine(aa) - Tt_fine(aa-1)
        
        !Compute EDD
        erhos_W = 0.
        time_points_small = (/Tt_fine(aa-1), Tt_fine(aa)/)
        
        if (He_Flag.eq.1.and.aa.eq.2.and.i.eq.2) then !start from erhos_W from the end of the geological model
            EDD_prev = rhov_stored
        endif
        
        call ftdW15(NU_vector(i),NTh_vector(i),time_points_small,2,erhos_W)
        EDD_now = EDD_prev + erhos_W

        !Read Ea off of Flowers 2009 Damage-Ea curves
        ind_EDD = 0.
        do j=1,nb_data
            if (EDD_now.le.EDD_data(j)) then
                ind_EDD = j
                exit
            endif
        enddo

        !interpolate between this selected neighbor and the other neighbor
        !that's just higher than the target value
        if (ind_EDD.eq.1) then
            Ea_interp = Ea_data(1)
            lnD0a2_interp = lnD0a2_data(1)
        else
            EDD_lower = EDD_data(ind_EDD-1)
            EDD_higher = EDD_data(ind_EDD)
            Ea_lower = Ea_data(ind_EDD-1)
            Ea_higher = Ea_data(ind_EDD)
            lnD0a2_lower = lnD0a2_data(ind_EDD-1)
            lnD0a2_higher = lnD0a2_data(ind_EDD)
            
            weight = (EDD_higher-EDD_now)/(EDD_higher-EDD_lower)
            check_interp = EDD_lower*weight+EDD_higher*(1-weight)
            
            Ea_interp = Ea_lower*weight+Ea_higher*(1-weight)
            lnD0a2_interp = lnD0a2_lower*weight+lnD0a2_higher*(1-weight)
        endif

        !Function to determine delta_Ea from ADAM paper
        !Load up the relationship between Ea and EDD from Flowers (2009)
        !Electronic Annex Figure 2
        if (ind_EDD.eq.1) then
            c3_Ea = Ea_data(ind_EDD) - EL_W/1000.
        else
            c3_Ea_interp = Ea_lower*weight+Ea_higher*(1-weight)
            c3_Ea = c3_Ea_interp - EL_W/1000.
        endif

        if (c3_Ea.lt.0) then
            print *, 'In RD17.f90: c3_Ea < 0 !'
            stop
            c3_Ea = 0
        endif
        
        !Equation (1) - Willett et al. 2017
        alpha0 = exp(c0_Ea)
        alpha_Ea = alpha0*exp(c2_Ea/temp_step)
        delta_Ea = c3_Ea*(exp(-alpha_Ea*(dt_small/1e6)**c1_Ea)-1) !for fit in Myrs
        !Add delta_Ea to previous Ea (in kJ)
        Ea_new = delta_Ea + Ea_interp

        !Function to determine delta_lnD0a2 from ADAM paper
        !Use relationship between lnD0a2 and EDD from Flowers et
        !al 2009 Electronic Annex Figure 2
        if (ind_EDD.eq.1) then
            c3_d0 = lnD0a2_data(ind_EDD) - log(D0a2_W)
        else
            c3_d0_interp = lnD0a2_lower*weight+lnD0a2_higher*(1-weight)
            c3_d0 = c3_d0_interp - log(D0a2_W)
        endif
        
        !Equation (2) - Willett et al. 2017
        alpha0 = exp(c0_d0)
        alpha_d0 = alpha0*exp(c2_d0/temp_step)
        delta_LnD0a2 = c3_d0*(exp(-alpha_d0*(dt_small/1e6)**c1_d0)-1) !for fit in Myrs
        !Add delta_Ea to previous Ea (in kJ)
        lnD0a2_new = lnD0a2_interp + delta_lnD0a2
        
        !Use new Ea and lnd0a2 to get new EDD
        ind_Ea = 0.
        do j=1,nb_data
            if (Ea_new.le.Ea_data(j)) then
                ind_Ea = j
                exit
            endif
        enddo
        ind_lnD = 0.
        do j=1,nb_data
            if (lnD0a2_new.le.lnD0a2_data(j)) then
                ind_lnD = j
                exit
            endif
        enddo
        
        !EDD from new Ea value
        if (ind_Ea.eq.1) then
            EDD_out_Ea_interp = EDD_data(1)
        else
            Ea_new_lower = Ea_data(ind_Ea-1)
            Ea_new_higher = Ea_data(ind_Ea)
            weight = (Ea_new_higher-Ea_new)/(Ea_new_higher-Ea_new_lower)
            check_weight = Ea_new_lower*weight+Ea_new_higher*(1-weight)
            if (abs(check_weight-Ea_new).gt.1.e-10) then
                print *,i, abs(check_weight-Ea_new)
                stop 'In RD17.f90: Rounding error for new EDD value'
            endif
            EDD_lower = EDD_data(ind_Ea-1)
            EDD_higher = EDD_data(ind_Ea)
            EDD_out_Ea_interp = EDD_lower*weight+EDD_higher*(1-weight)
        endif
        
        !EDD from new lnD0a2 value
        if (ind_lnD.eq.1) then
            EDD_out_lnD_interp = EDD_data(1)
        else
            lnD_new_lower = lnD0a2_data(ind_lnD-1)
            lnD_new_higher = lnD0a2_data(ind_lnD)
            weight = (lnD_new_higher-lnD0a2_new)/(lnD_new_higher-lnD_new_lower)
            check_weight = lnD_new_lower*weight+lnD_new_higher*(1-weight)
            EDD_lower = EDD_data(ind_lnD-1)
            EDD_higher = EDD_data(ind_lnD)
            EDD_out_lnD_interp = EDD_lower*weight+EDD_higher*(1-weight)
        endif
        EDD_new = EDD_out_Ea_interp
        EDD_prev = EDD_out_Ea_interp
        
        !Use damage and temperature to calculate the diffusivity 
        !according to RDAAM
        diff_calc_EDD_Ea = (D0a2_W*exp(-EL_W/(R*temp_step)))/ &
                        (1+(psi*EDD_new+omega*(EDD_new**3)) &
                        * exp(Etrap/(R*temp_step)))
                        
        !Convert to K for use in age equation and He diffusion
        D_temp = diff_calc_EDD_Ea*(rad**2) !Now in cm2/s
        
    enddo
    K_step(i) = D_temp
    
    deallocate (Tt_fine,temp_fine)
    enddo
    !store EDD of the geological model to be used later
    !for 4He/3He predicitons
    if (He_Flag.eq.0) then
        rhov_stored = Edd_prev
    endif
    diffusivities(:) = K_step(:)*1e8 !µm²/s

deallocate (EDD_data, Ea_data, lnD0a2_data)
deallocate (Tago)
deallocate (K_step,time_points_fine,temp_points_fine,time_points_small)

end subroutine RD17
