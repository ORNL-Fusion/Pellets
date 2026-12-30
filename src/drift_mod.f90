MODULE DRIFT_MOD
!!-------------------------------------------------------------------------------
!! DRIFT_MOD is an F90 module of routines that calculates the change in 
!! pellet penetraion depth based on three drift scaling laws.	
!!
!! References:
!!
!!  Parks 2000
!!  Baylor 2007
!!  Koechl
!!  
!!-------------------------------------------------------------------------------

USE SPEC_KIND_MOD
USE LINEAR1_MOD
USE AJAX_MOD
IMPLICIT NONE
                     
CONTAINS

SUBROUTINE DRIFT_PARKS_SCALE(W,r_p,ne_inf,Te_inf,R,B,M0, &
                             T0,cA_inf,beta_inf,kap_c, &
                             beta_ratio, &
                             Sigma_0,c_0_bar,Psi_int,DelR)

  !!------------------------------------------------------------------
  !! DRIFT_PARKS_SCALE calculates the change in pellet position Delta R
  !! based on an ad-hoc scaling law.
  !! See Parks et al. (2000)
  !!
  !! We use the same convention as Parks but also include the
  !! corresponding PELLET parameters along with their units.
  !!------------------------------------------------------------------

  REAL(KIND=RSPEC), PARAMETER :: &
  !! free space permeability [kg/s**2/A**2]
    mu0 = 1.25663706e-06,                 &
  !! Coloumb charge (eV --> J)
    e0 = 1.60217663e-19,                  &
  !! ion mass [kg]
  !! PELLET: NA
    mi = 1.6735575e-27,                   &
  !! gas constant [-]
    gam = 5./3.,                          &
  !! latent energy of ionization [eV/ion]
    eps_ion = 13.6,                       &
  !! dissociation energy              
    eps_diss = 2.2,                       &
  !! heat flux attenutation
    muE = 0.5,                            &
  !! scale /cm**3 --> /m**3
    ne_scale = 1.0e6

  REAL(KIND=RSPEC) :: &
  !! Coulomb log for electron-neutral interactions
    lnLam_en,                        &
  !! Coloumb log for electron-electron interactions
    lnLam_ee,                        &
  !! beta at the sonic radius
    beta_star_prime,                 &
  !! temperature at the sonic radius [eV]
    T_star_prime,                    &
  !! temperature at the location where M=1
    T_star,                          &
  !! sound speed at the channel entrance
    cs_0,                            &
  !! beta at the channel entrance [-]
    beta_0,                          &
  !! background plasma density (ion) [/m**3]
  !! PELLET: NA
    ni_inf,                          &
  !!------------------------------------------------------------------
  !! These "termX" variable names could
  !! stand to be a little more descriptive
  !!------------------------------------------------------------------
  !! separating terms for Sigma_0 calc 
  !! to keep the code a bit cleaner
    Sigma_0_term1, Sigma_0_term2,    &
    Sigma_0_term3,                   &
  !! separating terms for beta_ratio calc 
  !! to keep the code a bit cleaner
    beta_ratio_term1,                & 
    beta_ratio_term2,                &
  !! separating terms for kap_c calc 
  !! to keep the code a bit cleaner
    kap_c_term1, kap_c_term2,        &
    kap_c_term3,                     & 
  !! quant is a scalar multiple of many variables that
  !! pops up a lot, so useful to have defined
  !! (yes, it desperately needs a different name but I don't
  !! have that computing capacity right now.)
    quant 

  REAL(KIND=RSPEC), INTENT(IN) :: &
    W,                            &
    !! pellet mass in amu [-]
    !! PELLET: amu_pel [-] 
    r_p,                          &
    !! pellet radius [cm]
    !! PELLET: r0 [m]
    !! scale input by 1.0E2
    ne_inf,                       &
    !! background plasma density [/cm**3]
    !! PELLET: den0 [/m**3]
    !! scale input by 1.0E6
    Te_inf,                       &
    !! background plasma temperature [eV]
    !! PELLET: te0 [keV]
    !! no scaling
    R,                            &
    !! major radius [cm]
    !! PELLET: r0 [m]
    !! no scaling
    B,                            &
    !! toroidal magnetic field [T]
    !! PELLET: bt0 [T]
    !! no scaling
    M0,                           &
    !! mach number at the channel entrance [-]
    !! PELLET: NA
    T0                             
    !! temperature at the channel entrance [eV]
    !! PELLET: NA

  !!------------------------------------------------------------------#
  !! Currently these out quantities are just to compare with
  !! the calculations in Parks et al. (2000)
  !!------------------------------------------------------------------#

  REAL(KIND=RSPEC), INTENT(OUT) :: &
  !! background plasma beta
    beta_inf,                      &
  !! 
    c_0_bar,                       &
  !! Alfven velocity of background plasma
    cA_inf,                        &
  !! normalized cloud opacity (?) (dimensionless)
    Sigma_0,                       &
  !! ratio of channel entrance and  background plasma betas
    beta_ratio,                    &
  !! kap_c == r_perp/r_p
    kap_c,                         &
  !! toroidal drive integral
    Psi_int,                       &
  !! final penetration depth [cm]
    DelR    

  !!------------------------------------------------------------------#
  !! Calculating scalar quantities
  !!------------------------------------------------------------------#

  lnLam_en = log(2.0*Te_inf/7.5)
  lnLam_ee = 23.5 - log(((ne_inf)**(1./2.))*((Te_inf)**(-5./6.)))
  quant = ne_inf*r_p*lnLam_en
  beta_inf = 4.0*mu0*(ne_inf*ne_scale)*(Te_inf*e0)/B**2.0

  !!------------------------------------------------------------------
  !! Calculate sonic radius quantities
  !!
  !! Beta and temperatures at the sonic radius r_star_prime, which is the
  !! transition from sub- to super-sonic velocity, r_star_prime ~ 1.6r_p.
  !!------------------------------------------------------------------

  beta_star_prime = 4.3e3*((W/quant)**(1./3.))*(Te_inf**(2./3.))*beta_inf
  T_star_prime = 1.88e-9*((W/Te_inf)**(1./3.))*(quant**(2./3.))

  !!------------------------------------------------------------------
  !! temperature where M = 1
  !!------------------------------------------------------------------
  T_star = T0*(((1.0 + gam*(M0**2.0))**2.0)/(((1.0 + gam)**2.0)*(M0**2)))

  !!------------------------------------------------------------------
  !! background plasma Alfven velocity
  !!------------------------------------------------------------------

  !! assuming quasi-neutrality
  ni_inf = ne_inf

  cA_inf = B/((mu0*(W*mi)*(ni_inf*ne_scale)))**(1./2.)
  cA_inf = cA_inf*1.0e2

  !!------------------------------------------------------------------
  !! Quantities at channel entrance
  !!------------------------------------------------------------------

  cs_0 = (2.0*gam*(T0*e0)/(W*mi))**(1./2.)
  c_0_bar = ((cs_0**2.0)/gam)**(1./2.)
  cs_0 = cs_0*1.0e2
  c_0_bar = c_0_bar*1.0e2

  kap_c_term1 = 1.54e4*(Te_inf**(1./6.))
  kap_c_term2 = ((1.0 - muE)**(1./2.))*(W**(1./6.))*(quant**(1./3.))
  kap_c_term3 = (4.0*gam*T_star + eps_diss + eps_ion)**(1./2.)
  kap_c = (kap_c_term1/kap_c_term2)*kap_c_term3

  !!------------------------------------------------------------------
  !! Dimensionless quantities at channel entrance
  !!------------------------------------------------------------------

  !! For the life of me I cannot get Sigma_0 to match the paper value...
  !! which is leading to a final DelR 50% larger than it should be.
  Sigma_0_term1 = ((582.0*(R**(1./2.)))/(M0*((kap_c)**(3./2.))*(W**(1./3.))*cs_0))
  Sigma_0_term2 = ((((ne_inf)**2.0)/(Te_inf*r_p))**(1./6.))
  Sigma_0_term3 = (lnLam_ee/(lnLam_en**(2./3.)))
  Sigma_0 = Sigma_0_term1*Sigma_0_term2*Sigma_0_term3

  beta_ratio_term1 = 406.0*cs_0*(Te_inf**(5./6.))/(M0*(kap_c**2.0))
  beta_ratio_term2 = (W/quant)**(2./3.)
  beta_ratio = beta_ratio_term1*beta_ratio_term2

  !!------------------------------------------------------------------
  !! Toroidal drive integral
  !!------------------------------------------------------------------

  !! This expression is valid only for beta_ratio < 10
  !! Can add extended definition later on

  Psi_int = 0.036*(Sigma_0**1.1)*((beta_ratio - 1.0)**2.64)

  !!------------------------------------------------------------------
  !! Penetration depth (Eq. 28)
  !!------------------------------------------------------------------

  beta_0 = beta_ratio*beta_inf
  DelR = 0.5*beta_0*kap_c*r_p*(cA_inf/c_0_bar)*Psi_int

  OPEN (UNIT=10,FILE="parks_2000_test.txt",ACTION="write")
  WRITE(10,*) kap_c, &
              beta_ratio,beta_0, &
              Sigma_0,Psi_int,DelR
  CLOSE (10)

END SUBROUTINE DRIFT_PARKS_SCALE

SUBROUTINE DRIFT_D3D_SCALE(B,Te0,Teped,r_pel,qa, &
                        DelR)

REAL(KIND=RSPEC), intent(in) :: &
!> magnetic field [T] 
  B,                            &
!> central electron temp [keV]
  Te0,                          &
!> pedestal electron temp [keV]
  Teped,                        &
!> pellet radius [m]
  r_pel,                        &
!> safety factor at the edge    
  qa

real(kind=rspec), intent(out) :: &
!> drift radius
  DelR 

DelR = B**(-0.15)*Te0**(-0.13)*Teped**(0.5)*r_pel**(0.76)*qa**(-0.15)

END SUBROUTINE DRIFT_D3D_SCALE

SUBROUTINE DRIFT_HPI2_SCALE(v_p,r_p,ne0,Te0,alpha,lambda,a0,r0, &
                      B0,kappa,Del_drift)

real(kind=rspec), parameter :: &
!> constants (see Table 4 in Koechl for Delta 1)  
  C1  = 0.116,    &
  C2  = 0.120,    &
  C3  = 0.368,    &
  C4  = 0.041,    &
  C5  = 0.015,    &
  C6  = 1.665,    &
  C7  = 0.439,    &
  C8  = 0.217,    &
  C9  = -0.038,   &
  C10 = 0.493,    &
  C11 = 0.193,    &
  C12 = -0.346,   &
  C13 = -0.204

real(kind=rspec), intent(in) :: &
  v_p,      &
!> pellet velocity [m/s]
!> input velocity from PELLET in [m/s]
!> no scaling needed
  ne0,      &
! !> axial electron density [1E19 1/m**3]
! !> input ne0 from PELLET in [1/m**3]
! !> so scale input by 1.0E-19.
  r_p,      &      
! !> pellet radius [mm]
! !> input pellet radius from PELLET in [m]
! !> so scale input by 1.0E3.
  Te0,      &
!> axial electron temperature [keV]
!> input Te0 from PELLET [keV]
!> no scaling needed
  alpha,    &
!> pellet injection angle w.r.t the horizontal
!> outward direction in range [-pi, pi]
!> input from PELLET NA.
  lambda,   &
!> "impact parameter of the pellet trajectory" [-]
!> input from PELLET NA.
  a0,       &
!> minor radius [m]
!> input a0 from PELLET in [m]
!> no scaling needed
  r0,       &
!> major radius [m]
!> input r0 from PELLET in [m]
!> no scaling needed
  B0,       &
!> toroidal field strength [T]
!> input B0 from PELLET in [T]
!> no scaling needed
  kappa
!> plasma elongation close to the separatrix [-]

! real(kind=rspec), intent(in) :: & 
!   ne0,      &
! !> axial electron density [1E19 1/m**3]
! !> input ne0 from PELLET in [1/m**3]
! !> so scale input by 1.0E-19.
!   r_p      
! !> pellet radius [mm]
! !> input pellet radius from PELLET in [m]
! !> so scale input by 1.0E3.

real(kind=rspec), intent(out) :: &
  Del_drift

Del_drift = C1*((v_p/100)**C2)*(r_p**C3)*(ne0**C4) &
            *(Te0**C5)*((ABS(ABS(alpha) - C6) + C8)**C7) &
            *((1.0 - Lambda)**C9)*(a0**C10)*(R0**C11)*(ABS(B0)**C12) &
            *(kappa**C13)

END SUBROUTINE DRIFT_HPI2_SCALE

SUBROUTINE DRIFT_HPI2_DEPOSITION(n_rm,rho_rm,dvol_r,n_p,rcyl_p,rflx_p,map_p,n_ablated_p,drift_distance, &
                                 delta_ne_drift,iflag,message, &
                                 N_TAN,N_AXIS,N_TOT,N_LOST,N_BAL)
  !!
  ! ----- Declaration of input variables --------------------------------------
  INTEGER, INTENT(IN) :: &
    n_rm,                & 
      !! Number of points in interface/node grid [-]
    n_p                    
      !! Number of nodes + intersections [-]

  INTEGER, INTENT(IN) :: &
    map_p(:)               
      !! Plasma cell for each path segment [-]

  REAL(KIND=rspec), INTENT(IN) :: &
    drift_distance         
      !! Drift distance in minor radius [m]

  REAL(KIND=rspec), INTENT(IN) :: & 
    rho_rm(:),              & 
      !! Radial node interface grid [-]
    dvol_r(:),              & 
      !! Volume of each radial shell [m\(^3)\]
    rcyl_p(:,:),            & 
      !! Cylindrical coordinates of ablation events 
      !! [m,rad,m]
    rflx_p(:,:),            & 
      !! Flux coordinates of ablation events 
      !! [-,rad,rad]
    n_ablated_p(:)            
      !! Number of particles ablated at each event [-]


  ! ----- Declaration of output variables -------------------------------------
  CHARACTER(len=*), INTENT(OUT) :: &
    message               
      !! Warning or error message [character], blank on success

  INTEGER, INTENT(OUT) :: &
    iflag
      !! Completion status flag: `-1` for warning, `0` for success,
      !! `1` for an error.
  
  REAL(KIND=rspec), INTENT(OUT) :: &
    delta_ne_drift(n_rm)     
      !! Drifted density profile [1/m**3]

  REAL(KIND=rspec), INTENT(OUT), OPTIONAL :: &
     N_TAN,               & 
      !! Number of ablated particles shifted by outward bias [-]
     N_AXIS,              & 
      !! Number of particles that cross the magnetic axis [-]
     N_TOT,               & 
      !! Total number of ablated particles [-]
     N_LOST,              & 
      !! Number of particles lost outside the domain [-]
     N_BAL                  
      !! Particle balance residual (ablated - deposited - lost)


  ! ----- Declaration of local variables --------------------------------------
  INTEGER :: &
    ll,ii,jj

  REAL(KIND=rspec) :: &
    tau,rhor_p,rhoz_p,grad_rho,s,rm_lo,rm_hi, &
    overlap,fraction,a_edge,width,inside,overlap_axis, &
    n_total,n_lost_count

  REAL(KIND=rspec) :: &
    rminor_rm(n_rm),n_deposited_r(n_rm), &
    car_start(3),car_end(3),car_evt(3),cyl_evt(3),flx_evt(3), &
    g_cyl(6)

  REAL(KIND=rspec), PARAMETER :: tan_tol = 0.01_rspec
  LOGICAL :: tan_flag

  ! ----- Initialisation ------------------------------------------------------
  iflag=0
  message=''

  n_lost_count=0.0_rspec
  n_deposited_r(:)=0.0_rspec
  delta_ne_drift(:)=0.0_rspec
  tan_flag = .FALSE.

  IF(PRESENT(N_TAN)) N_TAN=0.0_rspec
  IF(PRESENT(N_AXIS)) N_AXIS=0.0_rspec
  IF(PRESENT(N_LOST)) N_LOST=0.0_rspec
  IF(PRESENT(N_BAL)) N_BAL=0.0_rspec

  ! ---------------------------------------------------------------------------
  IF(ANY(dvol_r(1:n_rm-1) <= 0.0_rspec)) THEN
    iflag=1
    message='DRIFT_HPI2_DEPOSITION(1)/ERROR:flux tube volume dvol_r contains a negative value'
    RETURN
  ENDIF

  CALL AJAX_FIND_MIDPLANE(n_rm,rho_rm,rminor_rm,iflag,message)

  IF(iflag > 0) THEN
    message = 'DRIFT_HPI2_DEPOSITION(2):'//TRIM(message)
    RETURN
  ENDIF

  IF(ANY(rminor_rm(2:n_rm) <= rminor_rm(1:n_rm-1))) THEN
    iflag=1
    message='DRIFT_HPI2_DEPOSITION(3)/ERROR:rminor must be strictly increasing'
    RETURN
  ENDIF

  a_edge = rminor_rm(n_rm)

  DO ll = 1,n_p-1 ! Over number of event points

    IF(n_ablated_p(ll) == 0.0_rspec) CYCLE

    ii = map_p(ll)

    IF(ii < 1 .OR. ii >= n_rm) THEN
      iflag = 1
      message = 'DRIFT_HPI2_DEPOSITION(4)/ERROR: ablation outside radial grid'
      RETURN
    ENDIF

    CALL AJAX_CYL2CAR(rcyl_p(:,ll),car_start)
    CALL AJAX_CYL2CAR(rcyl_p(:,ll+1),car_end)

    car_evt(:) = 0.5_rspec * (car_start(:) + car_end(:))

    CALL AJAX_CAR2CYL(car_evt, cyl_evt)

    flx_evt(:) = rflx_p(:,ll)

    CALL AJAX_CYL2FLX(cyl_evt,flx_evt,iflag,message,G_CYL=g_cyl,TAU=tau)

    IF(iflag /= 0) THEN
      message = 'DRIFT_HPI2_DEPOSITION(5):'//TRIM(message)
      IF(iflag > 0) RETURN
    ENDIF

    IF(tau == 0.0_rspec) THEN
      iflag=1
      message = 'DRIFT_HPI2_DEPOSITION(6)/ERROR:CYL2FLX coordinate transformation failed, tau=0.0'
      RETURN
    ENDIF

    rhor_p = -g_cyl(5)/tau
    rhoz_p = g_cyl(2)/tau
    grad_rho = HYPOT(rhor_p,rhoz_p)

    IF(ABS(rhor_p) <= tan_tol*grad_rho) THEN
      s = 1.0_rspec ! As first approx. we bias shift outward
      IF(PRESENT(N_TAN)) N_TAN = N_TAN + n_ablated_p(ll)
      tan_flag = .TRUE.
    ELSE
      s = SIGN(1.0_rspec,rhor_p)
    ENDIF

    rm_lo = rminor_rm(ii) + s*drift_distance
    rm_hi = rminor_rm(ii+1) + s*drift_distance
    width = rm_hi - rm_lo
    inside = MAX(0.0_rspec, MIN(rm_hi,a_edge) - MAX(rm_lo,-a_edge))
    n_lost_count = n_lost_count + n_ablated_p(ll)*(1.0_rspec - inside/width)

    IF(PRESENT(N_AXIS) .AND. rm_lo < 0.0_rspec) THEN
      N_AXIS = N_AXIS + n_ablated_p(ll) * MIN(1.0_rspec,-rm_lo/width)
    ENDIF

    DO jj=1,n_rm-1 ! Over number of radial node points

      IF(rminor_rm(jj+1) <= MAX(0.0_rspec,rm_lo,-rm_hi)) CYCLE
      IF(rminor_rm(jj) >= MAX(rm_hi,-rm_lo)) EXIT

      ! Overlap on the original side of the axis.
      overlap = MAX(0.0_rspec, MIN(rm_hi,rminor_rm(jj+1)) &
                            - MAX(rm_lo,rminor_rm(jj)))

      ! The negative part of the shifted interval maps to positive minor radius.
      overlap_axis = MAX(0.0_rspec, MIN(-rm_lo,rminor_rm(jj+1)) &
                                  - MAX(-rm_hi,rminor_rm(jj)))
      fraction = (overlap + overlap_axis) / (rm_hi - rm_lo)

      n_deposited_r(jj) = n_deposited_r(jj) + fraction * n_ablated_p(ll)

    ENDDO ! Over number of radial node points

  ENDDO ! Over number of event points

  IF(tan_flag) THEN
    iflag = -1
    message = 'DRIFT_HPI2_DEPOSITION(7)/WARNING:drift direction nearly tangent to the flux surface'
  ENDIF

  DO jj=1,n_rm-1 ! Over number of radial node points

    delta_ne_drift(jj) = n_deposited_r(jj) / dvol_r(jj)

  ENDDO ! Over number of radial node points

  n_total = SUM(n_ablated_p(1:n_p-1))

  IF(PRESENT(N_TOT)) N_TOT = n_total
  IF(PRESENT(N_LOST)) N_LOST = n_lost_count
  IF(PRESENT(N_BAL)) N_BAL = n_total - SUM(n_deposited_r(1:n_rm-1)) - n_lost_count

END SUBROUTINE DRIFT_HPI2_DEPOSITION

SUBROUTINE DRIFT_D3D_DEPOSITION(n_rm,rho_rm,n_p,n_ablated_p,rflx_p,rcyl_p,dvol_r,v_pel,t_p,s_p,drift_distance,delta_ne_drift,iflag,message,N_TOT,N_LOST,N_BAL)
  !!
  ! ----- Declaration of input variables --------------------------------------
  INTEGER, INTENT(IN) :: &
    n_rm,                & 
      !! Number of points in interface/node grid [-]
    n_p                    
      !! Number of nodes + intersections [-]

  REAL(KIND=rspec), INTENT(IN) :: &
    v_pel,               &
      !! Pellet velocity [m/s]
    drift_distance         
      !! Drift distance in minor radius [m]

  REAL(KIND=rspec), INTENT(IN) :: & 
    rho_rm(:),           & 
      !! Radial node interface grid [-]
    dvol_r(:),           & 
      !! Volume of each radial shell [m\(^3)\]
    t_p(:),              &
      !! Time at completion of ablation interval [s]
    s_p(:),              &
      !! Cumulative distance from the injection point [m]
    rcyl_p(:,:),         & 
      !! Cylindrical coordinates of ablation events 
      !! [m,rad,m]
    rflx_p(:,:),         & 
      !! Flux coordinates of ablation events 
      !! [-,rad,rad]
    n_ablated_p(:)
      !! Number of particles ablated at each event [-]


  ! ----- Declaration of output variables -------------------------------------
  CHARACTER(len=*), INTENT(OUT) :: &
    message               
      !! Warning or error message [character], blank on success

  INTEGER, INTENT(OUT) :: &
    iflag
      !! Completion status flag: `-1` for warning, `0` for success,
      !! `1` for an error.
  
  REAL(KIND=rspec), INTENT(OUT) :: &
    delta_ne_drift(n_rm)     
      !! Drifted density profile [1/m**3]

  REAL(KIND=rspec), INTENT(OUT), OPTIONAL :: &
     N_TOT,               & 
      !! Total number of ablated particles [-]
     N_LOST,              & 
      !! Number of particles lost outside the domain [-]
     N_BAL                  
      !! Particle balance (ablated - deposited - lost)


  ! ----- Declaration of local variables --------------------------------------
  INTEGER :: &
    ll,jj,ll_abl_depth,ll_abl_start

  REAL(KIND=rspec) :: &
    s_end,fraction,ds,rho_20,rho_peak,sigma_rho, &
    rho_mid,n_total,s_rho,rho_r,rho_z,tau, &
    rho_edge,dvdrho_edge,w_out,w_in,n_lost_count,rho_anchor, &
    flx_abl_depth(3),cyl_abl_depth(3), &
    car_end(3),car_start(3),car_abl_depth(3), &
    cyl_20(3),flx_20(3),g_r(n_rm),g_cyl(6)

  REAL(KIND=rspec), PARAMETER :: &
    f = 0.4_rspec, &
    tan_tol = 0.01_rspec, &
    z_pi = 3.141592654 
    
  ! ----- Initialisation ------------------------------------------------------
  iflag=0
  message=''

  ll_abl_start=0
  ll_abl_depth=0
  delta_ne_drift(:)=0.0_rspec

  ! ---------------------------------------------------------------------------
  DO ll=1,n_p-1
    IF(n_ablated_p(ll) /= 0.0_rspec) THEN
      ll_abl_depth = ll
      flx_abl_depth = rflx_p(:,ll_abl_depth)
      cyl_abl_depth = rcyl_p(:,ll_abl_depth)
    ENDIF
  ENDDO

  DO ll=n_p-1,1,-1
    IF(n_ablated_p(ll) /= 0.0_rspec) THEN
      ll_abl_start = ll
    ENDIF
  ENDDO

  ds = s_p(ll_abl_depth+1) - s_p(ll_abl_depth)
  s_end = s_p(1) + v_pel * t_p(ll_abl_depth)
  fraction = (s_end - s_p(ll_abl_depth))/ds
  fraction = MAX(0.0_rspec, MIN(1.0_rspec, fraction))

  CALL AJAX_CYL2CAR(rcyl_p(:,ll_abl_depth),car_start)
  CALL AJAX_CYL2CAR(rcyl_p(:,ll_abl_depth+1),car_end)

  car_abl_depth(:) = car_start(:) + fraction*(car_end(:) - car_start(:))
  CALL AJAX_CAR2CYL(car_abl_depth,cyl_abl_depth)

  flx_abl_depth(:) = rflx_p(:,ll_abl_depth)
  CALL AJAX_CYL2FLX(cyl_abl_depth,flx_abl_depth,iflag,message, &
                    G_CYL=g_cyl,TAU=tau)
  IF(iflag > 0) RETURN

  IF(ABS(tau) <= TINY(tau)) THEN
    iflag = 1
    message = 'DRIFT_D3D_DEPOSITION/ERROR: zero Jacobian at ablation endpoint'
    RETURN
  ENDIF

  rho_r = -g_cyl(5)/tau
  rho_z =  g_cyl(2)/tau

  IF(ABS(rho_r) <= tan_tol*HYPOT(rho_r,rho_z)) THEN
    s_rho = 1.0_rspec    ! Same outward bias as HPI2
  ELSE
    s_rho = SIGN(1.0_rspec,rho_r)
  ENDIF

  flx_20(:) = flx_abl_depth(:)
  cyl_20(:) = cyl_abl_depth(:)
  cyl_20(1) = cyl_abl_depth(1) + drift_distance

  CALL AJAX_CYL2FLX(cyl_20(:),flx_20(:),iflag,message)
  rho_20=flx_20(1)
  IF(s_rho < 0.0_rspec) THEN
    rho_anchor = rflx_p(1,ll_abl_start)
  ELSE
    rho_anchor = flx_abl_depth(1)
  ENDIF

  rho_peak=rho_20 + f * (rho_anchor - rho_20)
  n_total=SUM(n_ablated_p(1:n_p-1))
  sigma_rho=ABS(rho_peak - rho_20) / (SQRT(2.0_rspec * LOG(5.0_rspec)))

  DO jj = 1,n_rm-1
    rho_mid = 0.5_rspec * (rho_rm(jj) + rho_rm(jj+1))
    g_r(jj) = EXP(-0.5_rspec*((rho_mid-rho_peak)/sigma_rho)**2)
    IF(s_rho < 0.0_rspec .AND. rho_mid > rho_anchor) g_r(jj) = 0.0_rspec
  ENDDO

  jj = n_rm-1
  w_in = SUM(g_r(1:jj)*dvol_r(1:jj))
  w_out = 0.0_rspec

  IF(s_rho > 0.0_rspec) THEN
    rho_edge = rho_rm(n_rm)
    dvdrho_edge = dvol_r(jj)/(rho_rm(jj+1) - rho_rm(jj))
    w_out = dvdrho_edge * sigma_rho * SQRT(z_pi/2.0_rspec) &
          * ERFC((rho_edge-rho_peak)/(SQRT(2.0_rspec)*sigma_rho))
  ENDIF

  n_lost_count = n_total*w_out/(w_in + w_out)
  delta_ne_drift(1:jj) = n_total*g_r(1:jj)/(w_in + w_out)

  IF(PRESENT(N_TOT)) N_TOT=n_total
  IF(PRESENT(N_LOST)) N_LOST=n_lost_count
  IF(PRESENT(N_BAL)) N_BAL=n_total - SUM(delta_ne_drift(1:jj)*dvol_r(1:jj)) - n_lost_count

END SUBROUTINE DRIFT_D3D_DEPOSITION

SUBROUTINE DRIFT_REMAP_DEPOSITION(k_drift,ncplas,n,n_evt,rho_r,rho_rm,map_p,rcyl_p,rflx_p, &
                                  pden_r,src_p,drift,shifted_pro,message,iflag, &
                                  DVOL_R,RPEL_EVT_P,RPEL_R,RPEL_DRIFT_R, &
                                  RPEL_CYL_R,RPEL_CYL_DRIFT_R)

INTEGER, INTENT(IN) :: k_drift,ncplas,n,n_evt
INTEGER, INTENT(IN) :: map_p(:)

REAL(KIND=RSPEC), INTENT(IN) :: rho_r(:),rho_rm(:),rcyl_p(:,:),rflx_p(:,:)
REAL(KIND=RSPEC), INTENT(IN) :: pden_r(:),src_p(:),drift
REAL(KIND=RSPEC), INTENT(OUT) :: shifted_pro(:)

CHARACTER(len=*), INTENT(OUT) :: message
INTEGER, INTENT(OUT) :: iflag

REAL(KIND=RSPEC), INTENT(IN), OPTIONAL :: DVOL_R(:),RPEL_EVT_P(:)
REAL(KIND=RSPEC), INTENT(OUT), OPTIONAL :: RPEL_R(:),RPEL_DRIFT_R(:)
REAL(KIND=RSPEC), INTENT(OUT), OPTIONAL :: RPEL_CYL_R(:,:),RPEL_CYL_DRIFT_R(:,:)

INTEGER :: i,l,j,iold,i_depth,l_depth,jlo,jhi
INTEGER, ALLOCATABLE :: jlo_map(:),jhi_map(:)
REAL(KIND=RSPEC) :: rho_edge,rho_axis,rho_depth_old,rho_depth_new
REAL(KIND=RSPEC) :: eta,rho_new,particles,coord_w,depth_w,wlo,whi,drho
REAL(KIND=RSPEC) :: old_cyl(3),new_cyl(3),old_flx(3),new_flx(3)
REAL(KIND=RSPEC) :: cyl_evt(3),cyl_drift_evt(3),flx_evt(3)
REAL(KIND=RSPEC), ALLOCATABLE :: part_old(:),part_new(:),evt_part_old(:),evt_part_new(:)
REAL(KIND=RSPEC), ALLOCATABLE :: mom_old(:),mom_new(:),rho_new_map(:),wlo_map(:),whi_map(:)
REAL(KIND=RSPEC), ALLOCATABLE :: cyl_mom_old(:,:),cyl_mom_new(:,:)

iflag = 0
message = ''
shifted_pro(:) = 0.0_RSPEC
IF(PRESENT(RPEL_R)) RPEL_R(:) = 0.0_RSPEC
IF(PRESENT(RPEL_DRIFT_R)) RPEL_DRIFT_R(:) = 0.0_RSPEC
IF(PRESENT(RPEL_CYL_R)) RPEL_CYL_R(:,:) = 0.0_RSPEC
IF(PRESENT(RPEL_CYL_DRIFT_R)) RPEL_CYL_DRIFT_R(:,:) = 0.0_RSPEC

IF(.NOT.PRESENT(DVOL_R)) THEN
  iflag = 1
  message = 'DRIFT_REMAP_DEPOSITION: DVOL_R is required for conservative source remap'
  RETURN
ENDIF

ALLOCATE(part_old(n),part_new(n),evt_part_old(n),evt_part_new(n), &
         mom_old(n),mom_new(n),cyl_mom_old(3,n),cyl_mom_new(3,n), &
         jlo_map(n),jhi_map(n),rho_new_map(n),wlo_map(n),whi_map(n))
part_old(:)=pden_r(1:n)*DVOL_R(1:n)
part_new(:)=0.0_RSPEC
evt_part_old(:)=0.0_RSPEC; evt_part_new(:)=0.0_RSPEC
mom_old(:)=0.0_RSPEC;  mom_new(:)=0.0_RSPEC
cyl_mom_old(:,:)=0.0_RSPEC; cyl_mom_new(:,:)=0.0_RSPEC

rho_edge = rho_r(ncplas)
rho_axis = rho_r(1)

! Find the innermost rho_t cell with source in the completed profile.
i_depth = 0
l_depth = 0
rho_depth_old = HUGE(1.0_RSPEC)

DO i=1,ncplas
  IF(ABS(part_old(i)) > TINY(1.0_RSPEC)) THEN
    IF(rho_r(i) < rho_depth_old) THEN
      rho_depth_old = rho_r(i)
      i_depth = i
    ENDIF
  ENDIF
ENDDO

IF(i_depth == 0) THEN
  shifted_pro(:)=pden_r(:)
  RETURN
ENDIF

! Source-weighted physical location of the depth cell, using actual path branch.
old_cyl(:)=0.0_RSPEC
depth_w=0.0_RSPEC

DO l=1,n_evt
  iold = map_p(l)
  IF(iold < 1 .OR. iold > n) CYCLE
  IF(ABS(src_p(l)) <= TINY(1.0_RSPEC)) CYCLE

  particles = src_p(l)*DVOL_R(iold)
  evt_part_old(iold) = evt_part_old(iold) + particles

  IF(l+1 <= SIZE(rcyl_p,2)) THEN
    cyl_evt(:) = 0.5_RSPEC*(rcyl_p(:,l) + rcyl_p(:,l+1))
  ELSE
    cyl_evt(:) = rcyl_p(:,l)
  ENDIF

  cyl_mom_old(:,iold) = cyl_mom_old(:,iold) + particles*cyl_evt(:)

  IF(PRESENT(RPEL_EVT_P)) mom_old(iold) = mom_old(iold) + particles*RPEL_EVT_P(l)

  IF(iold == i_depth) THEN
    IF(l_depth == 0) l_depth = l
    coord_w = ABS(particles)
    old_cyl(:) = old_cyl(:) + coord_w*cyl_evt(:)
    depth_w = depth_w + coord_w
  ENDIF
ENDDO

IF(depth_w > 0.0_RSPEC) THEN
  old_cyl(:) = old_cyl(:)/depth_w
ELSE
  iflag = 1
  message = 'DRIFT_REMAP_DEPOSITION: zero coordinate weight at deposition depth'
  RETURN
ENDIF

old_flx(:) = 0.0_RSPEC
IF(l_depth > 0 .AND. l_depth <= SIZE(rflx_p,2)) old_flx(:) = rflx_p(:,l_depth)
old_flx(1) = rho_depth_old
old_flx(3) = old_cyl(2)

CALL AJAX_CYL2FLX(old_cyl,old_flx,iflag,message)
IF(iflag > 0) THEN
  message = 'DRIFT_REMAP_DEPOSITION(old depth)/'//message
  RETURN
ENDIF

! old_flx(1) is the flux coordinate of the source-weighted cylindrical centroid.
! rho_depth_old is the rho_t grid-cell coordinate of the deepest deposited source.

new_cyl(:) = old_cyl(:)
IF(k_drift /= 0) new_cyl(1) = old_cyl(1) + drift

new_flx(:) = old_flx(:)
new_flx(3) = new_cyl(2)

CALL AJAX_CYL2FLX(new_cyl,new_flx,iflag,message)
IF(iflag > 0) THEN
  message = 'DRIFT_REMAP_DEPOSITION(new depth)/'//message
  RETURN
ENDIF

! Apply the centroid's change in flux coordinate to the source-grid depth cell.
rho_depth_new = MIN(MAX(rho_depth_old + (new_flx(1)-old_flx(1)),rho_axis),rho_edge)

PRINT *, 'Index of deposition depth             : ', i_depth
PRINT *, 'Deposition depth cell rho_t           : ', rho_depth_old
PRINT *, 'Deposition depth centroid flx coords  : ', old_flx
PRINT *, 'Deposition depth centroid cyl coords  : ', old_cyl
PRINT *, 'Drift distance in R                   : ', drift
PRINT *, 'Drifted deposition depth cell rho_t   : ', rho_depth_new
PRINT *, 'Drifted deposition depth centroid cyl : ', new_cyl
PRINT *, 'Drifted deposition depth centroid flx : ', new_flx

! Map the completed source profile as particle counts, then divide by new volumes.
! Save the same cell weights for event provenance and R/Z diagnostics below.
DO i=1,n
  rho_new_map(i) = rho_r(i)
  jlo_map(i) = i
  jhi_map(i) = i
  wlo_map(i) = 1.0_RSPEC
  whi_map(i) = 0.0_RSPEC

  IF(i <= ncplas) THEN
    IF(ABS(rho_depth_old-rho_edge) > TINY(1.0_RSPEC)) THEN
      eta = (rho_r(i)-rho_edge)/(rho_depth_old-rho_edge)
      eta = MIN(MAX(eta,0.0_RSPEC),1.0_RSPEC)
    ELSE
      eta = 1.0_RSPEC
    ENDIF
    rho_new = rho_edge + eta*(rho_depth_new-rho_edge)
    rho_new_map(i) = rho_new

    IF(rho_new <= rho_r(1)) THEN
      jlo_map(i) = 1
      jhi_map(i) = 1
    ELSEIF(rho_new >= rho_r(ncplas)) THEN
      jlo_map(i) = ncplas
      jhi_map(i) = ncplas
    ELSE
      DO j=1,ncplas-1
        IF(rho_new >= rho_r(j) .AND. rho_new <= rho_r(j+1)) THEN
          jlo_map(i) = j
          EXIT
        ENDIF
      ENDDO
      jhi_map(i) = jlo_map(i) + 1
      drho = rho_r(jhi_map(i)) - rho_r(jlo_map(i))
      IF(drho > TINY(1.0_RSPEC)) THEN
        whi_map(i) = (rho_new-rho_r(jlo_map(i)))/drho
        whi_map(i) = MIN(MAX(whi_map(i),0.0_RSPEC),1.0_RSPEC)
        wlo_map(i) = 1.0_RSPEC-whi_map(i)
      ELSE
        jhi_map(i) = jlo_map(i)
      ENDIF
    ENDIF
  ENDIF

  part_new(jlo_map(i)) = part_new(jlo_map(i)) + wlo_map(i)*part_old(i)
  IF(jhi_map(i) /= jlo_map(i)) &
    part_new(jhi_map(i)) = part_new(jhi_map(i)) + whi_map(i)*part_old(i)
ENDDO

! Event data remain labels of the ablation origin, even in destination bins.
DO l=1,n_evt
  iold = map_p(l)
  IF(iold < 1 .OR. iold > n) CYCLE
  IF(ABS(src_p(l)) <= TINY(1.0_RSPEC)) CYCLE

  particles = src_p(l)*DVOL_R(iold)

  IF(l+1 <= SIZE(rcyl_p,2)) THEN
    cyl_evt(:) = 0.5_RSPEC*(rcyl_p(:,l) + rcyl_p(:,l+1))
  ELSE
    cyl_evt(:) = rcyl_p(:,l)
  ENDIF

  cyl_drift_evt(:) = cyl_evt(:)

  IF(iold <= ncplas) THEN
    flx_evt(:) = 0.0_RSPEC
    IF(l <= SIZE(rflx_p,2)) flx_evt(:) = rflx_p(:,l)
    flx_evt(3) = cyl_evt(2)

    CALL AJAX_CYL2FLX(cyl_evt,flx_evt,iflag,message)
    IF(iflag > 0) THEN
      message = 'DRIFT_REMAP_DEPOSITION(event coord)/'//message
      RETURN
    ENDIF

    flx_evt(1) = rho_new_map(iold)
    CALL AJAX_FLX2CYL(flx_evt,cyl_drift_evt,iflag,message)
    IF(iflag > 0) THEN
      message = 'DRIFT_REMAP_DEPOSITION(event drift coord)/'//message
      RETURN
    ENDIF
  ENDIF

  jlo = jlo_map(iold)
  jhi = jhi_map(iold)
  wlo = wlo_map(iold)
  whi = whi_map(iold)

  evt_part_new(jlo) = evt_part_new(jlo) + wlo*particles
  cyl_mom_new(:,jlo) = cyl_mom_new(:,jlo) + wlo*particles*cyl_drift_evt(:)
  IF(PRESENT(RPEL_EVT_P)) mom_new(jlo) = mom_new(jlo) + wlo*particles*RPEL_EVT_P(l)

  IF(jhi /= jlo .AND. whi > 0.0_RSPEC) THEN
    evt_part_new(jhi) = evt_part_new(jhi) + whi*particles
    cyl_mom_new(:,jhi) = cyl_mom_new(:,jhi) + whi*particles*cyl_drift_evt(:)
    IF(PRESENT(RPEL_EVT_P)) mom_new(jhi) = mom_new(jhi) + whi*particles*RPEL_EVT_P(l)
  ENDIF
ENDDO

DO i=1,n
  IF(DVOL_R(i) > 0.0_RSPEC) THEN
    shifted_pro(i) = part_new(i)/DVOL_R(i)
  ELSEIF(ABS(part_new(i)) > TINY(1.0_RSPEC)) THEN
    iflag = 1
    message = 'DRIFT_REMAP_DEPOSITION: source mapped to a cell with nonpositive volume'
    RETURN
  ENDIF

  IF(PRESENT(RPEL_EVT_P) .AND. PRESENT(RPEL_R)) THEN
    IF(ABS(evt_part_old(i)) > TINY(1.0_RSPEC)) RPEL_R(i) = mom_old(i)/evt_part_old(i)
  ENDIF

  IF(PRESENT(RPEL_EVT_P) .AND. PRESENT(RPEL_DRIFT_R)) THEN
    IF(ABS(evt_part_new(i)) > TINY(1.0_RSPEC)) RPEL_DRIFT_R(i) = mom_new(i)/evt_part_new(i)
  ENDIF

  IF(PRESENT(RPEL_CYL_R)) THEN
    IF(ABS(evt_part_old(i)) > TINY(1.0_RSPEC)) RPEL_CYL_R(:,i) = cyl_mom_old(:,i)/evt_part_old(i)
  ENDIF

  IF(PRESENT(RPEL_CYL_DRIFT_R)) THEN
    IF(ABS(evt_part_new(i)) > TINY(1.0_RSPEC)) RPEL_CYL_DRIFT_R(:,i) = cyl_mom_new(:,i)/evt_part_new(i)
  ENDIF
ENDDO

END SUBROUTINE DRIFT_REMAP_DEPOSITION

END MODULE DRIFT_MOD
