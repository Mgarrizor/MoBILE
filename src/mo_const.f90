MODULE mo_const
  implicit none
! This module deals with array declarations, model parameters and the 
! selection of constants by disease case.
!
! Author: Miguel Garrido Zornoza 2024 
! Contact: mgarrizoraca@gmail.com
!
! Index
!
! === 1. DECLARATIONS ===
! === 2. EXECUTABLE STATEMENTS ===
! === 3. SUBPROGRAM SECTION ===

! === 1. DECLARATIONS ===
! Model Parameters ----------------------------------
    
    !********** Integration **********************
    integer :: nsteps       ! Number of integration steps (days) (either Namelist of Read from file)
    integer :: nagent       ! Number of agents
    integer :: nagent_max   ! Max agent-slot capacity for population growth; defaults to nagent
    real, allocatable    :: scale(:)   ! Scale factor to transform numbers into a densities
    real, allocatable    :: scaleI(:)  ! Inverse of scale
    !integer :: nalive       ! Number of alive agents
    real    :: dt = 1.      ! Time step (fixed)
    real    :: da = 1./365. ! Age increase per time step 
    integer :: ncid_out     ! ID of output NetCDF file
    integer :: ncid_in      ! ID of input NetCDF files
    integer :: ncid_grp(4)  ! ID of groups: 1 - Vector ; 2 - Human ; 3 - Climate ; 4 - Hydro
    integer :: ncid_sbgrp(7)! ID of disease subgroups: 1 - Susceptible ; 2 - Exposed ; 3 - Infected ; 4 - Asymptomatic ; 5 - Recovered
                            !                          6 - Immunity ; 7 - New Cases (Inew)        
    integer :: TempVarID, ncTempID
    integer :: RainVarID, ncRainID
    integer :: ImmVarID, ncImmID   ! IDs for immunity forcing file


    real    :: eps = 1e-15  ! Numerical tolerance
    ! double precision (not real): these get passed to nf90_def_var_fill for
    ! nf90_double output variables (pop/rain/t2m), which reads 8 bytes at the
    ! given address -- a 4-byte real here would leave the library reading 4
    ! bytes of adjacent memory as the other half of the value, corrupting it.
    double precision :: FillValue    ! Population density FillValue
    double precision :: FillValue_rain ! Rainfall Fill Value
    double precision :: FillValue_temp ! Temperature Fill Value
    real, parameter :: pi = 4*atan(1.) ! Pi 
    real, parameter :: Re = 6371.009   ! Mean radius of the Earth [km]
    double precision, parameter :: Re_area = 6371000.d0 ! Radius of the Earth for the cell areas [m], as in cdo gridarea

    !********** Mobility and people **************************

    real, allocatable :: Q(:,:)           ! Probability of visit matrix for short trips (based on the mobility scheme)
    real, allocatable :: Q_2(:,:)         ! Probability of visit matrix for long trips  (based on the mobility scheme)
    real, allocatable :: Q_short(:,:)     ! Mobility "dice" for daily trips, used when agents=.true.
    real, allocatable :: Q_long(:,:)      ! Mobility "dice" for long overnight trips
    real, allocatable :: dist(:,:)        ! Distance matrix

    logical, allocatable :: mask_pop(:)    ! (nxy)
    logical, allocatable :: mask_grav(:,:) ! (nxy,nxy) 2D long array with r_cut off information 
    logical, allocatable :: mask_mob(:)    ! (nxy) Mask with the grid points where agents can move - combines mask_pop and mask_grav

    integer, allocatable :: npeop(:)    ! Number of agents in each grid cell
    ! Chunk size for SCHEDULE(STATIC, agent_chunk) in mo_timestep.f90 -- keep
    ! in sync with the pragma there.
    integer, parameter :: agent_chunk = 500
    ! npeop(:), broken down by each agent's owning thread (nxy,nthreads) --
    ! fixed per agent for its life under STATIC scheduling, so written
    ! lock-free, one column per thread.
    integer, allocatable :: npeop_thread(:,:)
    ! Fixed total (dead+alive) slots per (cell,thread), snapshotted once at
    ! init. nslots_thread-npeop_thread = a thread's current dead-slot capacity.
    integer, allocatable :: nslots_thread(:,:)
    ! sum(nslots_thread,dim=2), cached once at init -- each cell's initial
    ! (all-active) agent count, used as the denominator for today's
    ! active-agent fraction in agents_pre_diagnostics.
    integer, allocatable :: npeop_init(:)
    real, allocatable :: HA(:)          ! Human to agent ratio
    ! Today's claimable birth tickets per (cell,thread), set in
    ! agents_pre_diagnostics; claimed lock-free by each thread from its own
    ! column.
    integer, allocatable :: nbirths_left(:,:)
    ! Diagnostic: birth tickets drawn over the run vs. how many found a dead/
    ! reserve slot to claim (mo_agents.f90's agents_pre_diagnostics/
    ! agents_report_birth_capacity) -- reveals whether growth_ratio_ceiling's
    ! reserve capacity is being exhausted before a run ends.
    integer :: run_births_requested = 0
    integer :: run_births_claimed = 0
    real, allocatable :: pop_dens(:)    ! 1D long array for human population density 
    real, allocatable :: Ipop_dens(:)   ! Inverse of 1D long array for human population density 
    real, allocatable :: D(:)           ! Dilution factor
    real              :: P_a            ! Number of agents per person in the simulation
    real, allocatable :: A_cell(:)      ! Area of grid cells

    real, allocatable :: age_weights(:)   ! Array with age structure
    integer, allocatable :: age_counts(:) ! 1D array of age structure (for output)
    integer :: age_blocks(16) = (/ 1,2,3,4,5,6,7,8,10,12,15,20,30,45,60,80 /)  ! Age intervals to disaggreate diagnostics
    ! Labels of disaggregated age structure (to improve --> automatise based on age_blocks(:))
    !character(len=100) ::  I_age_names(8)= [character(len=20) :: "I_0<","I_1-4","I_5-9","I_10-14","I_15-19","I_20-39","I_40-59","I_60>"]
    !character(len=100) ::  A_age_names(8)= [character(len=20) :: "A_0<","A_1-4","A_5-9","A_10-14","A_15-19","A_20-39","A_40-59","A_60>"]
    !character(len=100) ::  imm_age_names(8)= [character(len=20) :: "imm_0<","imm_1-4","imm_5-9","imm_10-14","imm_15-19","imm_20-39","imm_40-59","imm_60>"]
    integer, parameter :: STR_LEN = 100
    ! Declare as allocatable
    character(len=STR_LEN), allocatable :: I_age_names(:), A_age_names(:), imm_age_names(:), I_new_age_names(:)
    character(len=STR_LEN), allocatable :: N_a_age_names(:)
    !character(len=10), dimension(3)      :: prefixes = ["I_  ", "A_  ", "imm_"]
  
    !********* Spin Up ***************************

    real, allocatable :: SU_new(:) ! (nxy) Array with year average to test convergence
    real, allocatable :: SU_old(:) ! (nxy) Array with year average to test convergence
    real, allocatable :: SU_ref(:) ! (nxy) SU_new of the first spin-up year
    real, allocatable :: SU_par_new(:) ! (nxy) Same as SU_new, for the anti-parasite immunity
    real, allocatable :: SU_par_old(:) ! (nxy) Same as SU_old, for the anti-parasite immunity
    logical :: SU_conv ! Convergence flag
    logical :: SU_conv_par ! Convergence flag of the anti-parasite immunity
    real :: SU_tol     ! Tolerance for convergence (vector density)
    real :: SU_tol_imm ! Tolerance for convergence (clinical and anti-parasite immunity)
  !  real :: SU_old     ! 

    !********** Grid *****************************
    integer :: nlon  ! Number of longitude points
    integer :: nlat  ! Number of latitude points
    integer :: nxy   ! Number of lattice points (=nlat*nlon)
    integer :: ntime ! Number of time steps in forcing input data

    real    :: dx  ! Horizontal discretization
    real    :: dy  ! Vertical discretization

    integer :: seed=1234      ! 
    integer :: spin_up=1      ! Spin-up 

    ! Conceptual case
    integer, parameter :: ncity=1  ! Number of radial cities in the grid
    real, parameter ::      L=100. ! Latice side length (km)
    !--

    real, allocatable :: lon_coord(:)  !
    real, allocatable :: lat_coord(:)  !
    real, allocatable :: time_coord(:)  !

    integer :: xy_seed                  !
    ! Mapped 2D grid arrays
    integer, allocatable :: x_coord_1d(:)  ! 
    integer, allocatable :: y_coord_1d(:)  !

    real, allocatable :: grid(:,:)         ! (nlon,nlat)
    real, allocatable :: grid_clim(:,:,:)    ! (nlon,nlat,ntime)

    !********** Disease **************************

    real, allocatable, target :: S(:) ! 1D long array for Sensitive density
    real, allocatable, target :: Sa(:,:)! (nxy,nage_blocks)
    real, allocatable, target :: E(:) ! 1D long array for Exposed density
    real, allocatable, target :: Ea(:,:)! (nxy,nage_blocks)
    real, allocatable, target :: I(:) ! 1D long array for Infected density
    real, allocatable, target :: Ia(:,:)! (nxy,nage_blocks) 
    real, allocatable, target :: I_new(:) ! 1D long array for New cases (Infected)
    real, allocatable, target :: Ia_new(:,:)! (nxy,nage_blocks) 
    real, allocatable, target :: A(:) ! 1D long array for Asymptomatic density
    real, allocatable, target :: Aa(:,:)! (nxy,nage_blocks)
    real, allocatable, target :: R(:) ! 1D long array for Recovered density
    real, allocatable, target :: Ra(:,:)! (nxy,nage_blocks)

    ! Per-thread, per-block staging (nxy,nthreads,nage_blocks) for the age-
    ! disaggregated arrays above -- one column set per BLOCK, not per exact
    ! age, mirroring how Iage_stat_ptr(:,:)%arr_p already aliases many ages
    ! onto the same block array (see find_block in mo_grid.f90).
    ! Sa/Ea/Ra have no output flag and no reader anywhere (mo_netcdf.f90) --
    ! not staged here; agents_diagnostics skips writing them (see istat check).
    real, allocatable, target :: Ia_priv(:,:,:), Aa_priv(:,:,:), Ia_new_priv(:,:,:)
    real, allocatable, target :: imm_a_priv(:,:,:), N_a_priv(:,:,:)

    type array_pointers
      real, pointer :: arr_p(:)
      ! Per-thread staging (nxy, nthreads): each thread accumulates into its own
      ! column lock-free; agents_post_diagnostics sums columns into arr_p once a day.
      ! Pointer (not allocatable): age-disaggregated entries that share an age
      ! block (see find_block) must also share the same staging column, or the
      ! reset/merge cost scales with the number of exact ages (80) instead of
      ! blocks (16) -- see Sa_priv etc. below.
      real, pointer :: arr_p_priv(:,:)
    end type array_pointers
    
    type(array_pointers) :: status_pointer(6)  ! SEIAR+I_new
    type(array_pointers), allocatable :: Iage_stat_ptr(:,:)  !(istatus,iage)

    !--- Cholera ---
    real, allocatable :: B(:) ! 1D long array for Bacterial density
    real, allocatable :: F(:) ! 1D long array for Force of infection

    real, allocatable :: exc(:) ! 1D long array for the excretion events
    real, allocatable :: exc_clim(:) ! 1D long array for clim-driven excretion events

    real, allocatable :: B_old(:) !  
    real, allocatable :: A_old(:) ! 

    ! Cholera parameters 
    
    real :: mu_B, theta_e, theta_p, mu, rho, sigma, gamma, alpha, beta ! Disease
    real :: birth_rate ! Daily per-agent birth probability; defaults to mu (see namelist_const)
    ! Per-agent daily death probability by integer age (0-79); materialized
    ! from mortality_file if given, else broadcast from the scalar mu (see
    ! namelist_const). Agent-based death checks only -- the non-agent bulk
    ! SIAR path keeps using the scalar mu. Static for the whole run.
    real :: mu_age(0:79)
    ! What the per-agent death checks (mo_agents.f90) actually read. Defaults
    ! to a copy of mu_age(:) and stays that way for the whole run unless
    ! mortality_time_file was supplied, in which case agents_pre_diagnostics
    ! overwrites it daily by interpolating mu_age_years(:,:) at the current
    ! time (see in_mortality_time, mo_control.f90).
    real :: mu_age_today(0:79)
    ! mu(a,t): age-AND-year mortality grid, linearly interpolated in time
    ! per age row (see interp1). mu_years(:) is years elapsed since
    ! simulation start (0,1,2,...), same rebasing as birth_years(:).
    ! Materialized from mortality_time_file if given, else a length-1 series
    ! equal to mu_age(:) (never touched again -- mu_age_today(:) alone is
    ! enough to reproduce that case).
    real, allocatable :: mu_years(:), mu_age_years(:,:) ! mu_age_years(0:79,:)
    ! b(t): yearly birth-rate series, linearly interpolated daily (see
    ! interp1). birth_years(:) is years elapsed since simulation start
    ! (0,1,2,...), not calendar years -- rebased on read. Materialized from
    ! birthrate_file if given, else a length-1 series equal to birth_rate.
    real, allocatable :: birth_years(:), birth_vals(:)

    !--- Shape-invariant demographics ------------------------------------
    ! Target age DENSITY s(a), built once by demog_build_shape from
    ! age_weights(:) (the CUMULATIVE distribution read from cumm_age.txt).
    ! Sums to 1. Double precision: the file carries only 4 decimals, so
    ! consecutive tail differences are O(1e-4) and every rate below is a
    ! ratio of two of them.
    integer, parameter :: n_shadow_bins = 80*365 ! 29200 DAILY age bins
    ! Horizon (years) for both the b_calib secant solve and the init self-test.
    ! Long enough that the shape has largely equilibrated, short enough that
    ! the handful of replica runs at init stay ~seconds.
    integer, parameter :: demog_calib_years = 15
    double precision :: s_target(0:79)
    double precision :: s_open80 = 0.d0
        !! Share of the population aged 80 or more. It is part of `s_target(79)`,
        !! the open class (79+), and is used to obtain the mortality of that class
    ! Spin-up rates: shape-invariant at g_annual = 1, hence time-INVARIANT.
    ! Precomputed once because the convergence loop replays itime=1..365 an
    ! unknown number of times and any itime-dependent rate would drift.
    real :: b_spin
    real :: mu_spin(0:79)
    ! Growth-mode rates of the real run: shape-invariant at g_annual = demog_growth, constant, precomputed once.
    real :: b_grow
    real :: mu_grow(0:79)
    ! Today's rates actually handed to the birth draw / death checks.
    real :: b_t_today = 0.
    ! Today's FACTUAL rates. In counterfactual mode these drive the shadow
    ! population instead of the agents.
    real :: b_fac_today = 0.
    real :: mu_fac_today(0:79)
    ! Deterministic shadow of what the FACTUAL population would do, in DAILY
    ! age bins so aging is an exact one-bin shift (no numerical diffusion).
    ! Bin k covers annual age k/365; the last bin is the open-ended 79+
    ! reservoir, mirroring min(floor(age),79) in the death checks.
    ! DOUBLE PRECISION is mandatory: g_daily-1 is ~7e-5 while single-precision
    ! summation of 29200 terms errs by ~1e-5..1e-3, i.e. the same order as
    ! the signal we are trying to read off it.
    double precision, allocatable :: n_shadow(:) ! (0:n_shadow_bins-1)
    integer :: shadow_last_itime = -1 ! guards against double-stepping the shadow
    real :: g_ann_today = 1.          ! today's target annual growth factor
    ! Multiplier on b_daily that makes the ABM's own daily scheme actually
    ! realize the requested g_annual (see demog_calib_factor). 1.0 = off.
    real :: b_calib = 1.

    real :: D_pop, H_0, D_grav, m       ! Pop. density and mobility
    real :: B_0, fS_0, fI_0, fA_0, fR_0 ! Initial conditions

    !--- Malaria ---

    real, allocatable :: EIR(:)     ! 1D long array for Entomological Inoculation Rate
    real, allocatable :: hbr(:)     ! 1D long array for Human Biting Rate
    real, allocatable :: imm(:)     ! 1D long array for Acquired Clinical Immunity
    real, allocatable :: imm_par(:) ! 1D long array for Acquired Anti-parasite Immunity
    ! Per-thread staging (nxy, nthreads) for EIR/hbr/imm/imm_par -- same pattern as arr_p_priv above
    real, allocatable :: EIR_priv(:,:), hbr_priv(:,:), imm_priv(:,:), imm_par_priv(:,:)
    ! NOTE: the cell mean of the per-agent infection probability is P_1 = 1-exp(-psi*w_NB*lambda_1*P_v0).
    ! EIR (lambda_1) is that of an adult: the exposure at the agent's age, psi, is not in it.
    ! EIR is a rate and can grow without bound; P_1 saturates at 1, so it is the
    ! quantity that shows where transmission is actually limited.
    real, allocatable :: P1(:), P1_priv(:,:)
    real(8), allocatable :: esc_log(:) ! Running sum of log(1-P1): escape exponent
    integer :: nday_sat = 0            ! Days accumulated into esc_log
    logical :: sat_reported = .false.  ! Saturation diagnostic already printed
    real, allocatable :: imm_2D(:,:) ! (nx,ny) 2D array for immunity forcing at slice itime
    real, allocatable, target :: imm_a(:,:) !(nxy,nage_blocks) Immunity disaggregated by age
    real, allocatable, target :: N_a(:,:) !(nxy,nage_blocks)   Agent number disaggregated by age
    ! Host-vector parameters

    real :: K_h                         ! 
    real :: k_NB                        ! Negative Binomial dispersion coefficient

    integer :: iip 
    integer :: d_symp                   ! Duration of the symptoms of an attack [day]
    integer :: d_case                   ! Minimum time between two attacks to count both as new cases [day]
    real :: bite_night, bite_day        ! 
    ! Intervention multiplier on the biting rates in agents_malaria, applied to
    ! both human->vector and vector->human. 1 = no intervention.
    ! Senegal, 400 steps: f=0.5 gave mean EIR x0.47.
    real :: interv_factor = 1.
    ! Spatially varying intervention:  f(x) = interv_factor * exp(beta*u(x))
    ! with u the signed distance in DEGREES from the domain centre along an axis
    ! at bearing `interv_theta` (clockwise from north), and f capped at 1.
    ! beta = 0 reproduces the uniform scalar exactly.
    real :: interv_beta  = 0.   ! log-slope of f per degree along the axis
    real :: interv_theta = 0.   ! axis bearing [deg clockwise from north]
    real, allocatable :: interv_f(:)  ! (nxy) per-cell intervention factor
    real :: m_short, m_long             ! Fraction of short and long trip travellers
    real :: r_ret                       ! Time scale for long trip return home
    real :: fE_0                        ! Initial conditions

    real :: b_rate                      ! Mosquito biting rate (bites/mosquito/day)
    real :: psi_0, k_psi                ! Age-dependent exposure to bites

    real :: mat_rate                        ! Immunity - loss rate of maternal immunity 
    real :: e_0, e1, e2, A1, e_th           ! Immunity - clinical immunity acquisition parametrization
    real :: e_0_par, e1_par, e2_par, A1_par ! Immunity - anti-parasite immunity acquisition parametrization
    real :: d_sig,d_mu,sig_1,mu_1           ! Immunity - clearance times parametrization
    real :: fA_chr                          ! Fraction of chronic asymptomatics
    integer :: tau_chr                      ! Duration of chronic parasitaemia
 
    real :: alph_max, alph_min, alph_a, k_alph  ! Symptomatics
    !real :: sig_m, e_m                     ! Old scheme

    ! Sigmoidal curve param ~ slope
    real :: m_a, m_c, k_m !

    ! Sigmoidal curve param ~ inflection point
    real :: i_star_a, i_star_c, k_star

    ! Half-life schemes for immunity waning
    real :: d_c, d_a, k_e              ! Clinical
    real :: d_c_par, d_a_par, k_e_par  ! Anti-parasite

    !--- VECTRI/Malaria ---
    ! mo_vectri.f90
    integer, parameter :: ninfv=25       ! Resolution of vector parasite development
    real :: P_v0                         ! Probability of vector to human infection upon biting from fully infective vector
    real :: P_h0                         ! Probability of human to vector infection upon biting from a susceptible vector to an infected human host
    real :: P_max  

    real, allocatable :: rvect(:,:)         ! (0:ninfv,nlon*nlat)
    integer, allocatable :: nbites(:)       ! (nlon*nlat) Infective bites
                                            ! (vectors that were infected upon
                                            ! bitting a human)
    real, allocatable :: rgonof(:)          ! Gonotrophic cycle 
    real, allocatable :: m_0(:), m_1(:), m_all(:)  ! Vector to host ratio times the vector biting rate

    ! VECTRI -- soil
!   real :: soilinfil_SA=(1./3.)*(50+250+750)
    real :: soilinfil_SA=675.16 ! (calibrated, Senegal)

    !********** Clima **************************
    ! Pointers (not allocatable) so that spin-up can redirect them to a
    ! climatology and swap back to the real record afterwards -- see
    ! mo_spinup.f90. ALLOCATE works on POINTER arrays exactly as before.
    real, pointer :: rainfall(:,:) => null()    ! 2D long array for rainfall (nxy,t)
    real, pointer :: t2m(:,:) => null()         ! 2D long array for temperature (nxy,t)

    real :: point_rain, point_temp

    !********** NetCDF **************************
    real                 :: fill_pop       !
    ! NetCDF IDs
    integer, allocatable :: arr_VarID(:)
    integer :: DimId(4) = [1,2,3,4] !(lon,lat,time,age)
    integer :: Var3D
    ! Attribute list
    character(len=100), allocatable ::  att_list(:)     ! List of NetCDF file attributes (system params)


    ! === 2. SUBPROGRAM SECTION ===
    CONTAINS

    subroutine init_age_labels()
        ! Local use indexes to initialize age names
        integer :: i_age, p_age, n_age
        character(len=10), dimension(5) :: prefixes = ["I_   ", "A_   ", "imm_ ", "Inew_", "Na_  "]

        n_age = size(age_blocks)
        allocate(I_age_names(n_age), A_age_names(n_age), imm_age_names(n_age), I_new_age_names(n_age))
        allocate(N_a_age_names(n_age))

        do i_age = 1, n_age
            do p_age = 1, 5
                select case(p_age)
                    case(1); call build_label(I_age_names(i_age),     prefixes(p_age), i_age, n_age, age_blocks)
                    case(2); call build_label(A_age_names(i_age),     prefixes(p_age), i_age, n_age, age_blocks)
                    case(3); call build_label(imm_age_names(i_age),   prefixes(p_age), i_age, n_age, age_blocks)
                    case(4); call build_label(I_new_age_names(i_age), prefixes(p_age), i_age, n_age, age_blocks)
                    case(5); call build_label(N_a_age_names(i_age),   prefixes(p_age), i_age, n_age, age_blocks)
                end select
            end do
        end do
    end subroutine init_age_labels

    subroutine build_label(str, pre, idx, total, blocks)
        character(len=*), intent(out) :: str
        character(len=*), intent(in)  :: pre
        integer, intent(in)           :: idx, total, blocks(:)
        
        if (idx == 1) then
            write(str, '(A, "0-", I0)') trim(pre), blocks(idx)-1
        else if (idx < total) then
            write(str, '(A, I0, "-", I0)') trim(pre), blocks(idx-1), blocks(idx)-1
        else
            write(str, '(A, I0, "+")') trim(pre), blocks(idx-1)
        end if
        str = adjustl(str)
    end subroutine build_label

    subroutine const_disease(idis)
      implicit none

      !==================================
      !
      ! Case 0: Cholera
      ! Case 1: Malaria [Non-functional]
      ! Case 2: Dengue  [Non-functional] 
      !
      !==================================

      integer, intent(in) :: idis
      character(len=100) :: disease_name
      birth_rate = -1. ! Sentinel: namelist_const sets birth_rate = mu if still negative
      ! Disease-specific values
      SELECT case(idis)
      case (0)
        disease_name="Cholera"
        !
        ! Disease ---------------------------------------------------------------------
        ! - Default disease values from [ref:c1], [ref:c2]
        !   and references therein (see Supp. Information in Rinaldo, table S2)
        !
        mu_B =0.2         ! Bacterial decay rate                   [day^-1]
        theta_e=0.141     ! (normalized) Baseline excretion/contamination rate from infected population [day^-1]
        theta_p=0.141     ! Effect of precipitation in the climate-driven excretion rate                [mm^-1]
        mu   =1./(61.*365)! Background human mortality rate        [day^-1]
        rho  =1./(3.*365) ! Loss of immunity rate                  [day^-1]
        sigma=0.2         ! Proportion of symptomatics             [fraction]
        gamma=0.2         ! Recovery rate                          [day^-1]
        alpha=0.004       ! Death rate (infection or other causes) [day^-1]
        !    
        ! Mobility ---------------------------------------------------
        m_short=0.0   ! Fraction of mobile population (could be an array to account for age, ... but is set to one constant for now)
        D_grav=2.     ! e-folding distance for gravity model [km] ; Rinaldo et al. (2012) gives 100km for Haiti's epidemic --> not very realistic
        beta=1.       ! Contact rate [day^-1]
        
        ! Idealized world parameters
        D_pop=10   ! e-folding decay for radial city         [km]
        H_0=2000   ! Human population density at city centre [km^2]
        
        ! Default initial conditions ---------------------------------
        B_0 =0.1  ! Initial bacterial concentration [dimensionless] (has been normalized by K --> See referenced model)
        fS_0=1.   ! Susceptible  [fraction]
        fI_0=0.   ! Infected     [fraction]
        fA_0=0.   ! Asymptomatic [fraction]
        fR_0=0.   ! Recovered    [fraction]

        ! Attribute list 
        !att_list = ['mu_B','theta_e', 'theta_p', 'mu', 'rho', 'sigma', 'gamma', 'alpha', 'm', 'D_grav', 'beta']

      case(1)
        disease_name="Malaria"
        !
        ! Default disease values for human host
        iip = 10              ! Intrinsic incubation period [day] Cowman et al 2016 [DOI: https://doi.org/10.1016/j.cell.2016.07.055]
        ! Attacks: after d_symp days of symptoms (I) the infection goes on as asymptomatic (A)
        d_symp = 5            ! Untreated clinical disease, as in malariasimulation (dd) [https://github.com/mrc-ide/malariasimulation]
        d_case = 15           ! Dielmo's definition of separate attacks, Trape et al. 2014 [DOI: https://doi.org/10.1016/S1473-3099(14)70712-1]
        bite_night = 0.       ! Base daily probability to get bitten overnight. Should be a function of wellfare index (availability of bednets, ...)
        interv_factor = 1.    ! Intervention multiplier on human-vector contact (1 = none)
        interv_beta   = 0.    ! Spatial log-slope of f per degree (0 = uniform)
        interv_theta  = 0.    ! Axis bearing for the f gradient [deg from north]
        bite_day   = 0.       ! Base daily probability to get bitten during day (relevant for short daily trips and vectors that are active during day hours)
!       P_v0 = 0.3            ! Base vector to human transmission probability  Ermert et al. 2011 [DOI:]
        P_v0 = 0.3453         ! Base vector to human transmission probability (calibrated, Senegal)
        P_h0 = 0.2            ! Base human to vector transmission probability  Ermert et al. 2011 [DOI:]
        P_max= 0.2466         ! Maximum transmission probability (calibrated, Senegal); mean and sd ~ 0.2 +- 0.15 Churcher et al. 2013 [DOI:]
                              !                                  ~ 0.125       Bousema  et al. 2011 [DOI:] ---> and references therein | Ouedraogo 2009 [DOI:]
                              !                                                                                                        | Schneider 2007 [DOI:]
                              ! Vector biting rate [day^(-1)]
        b_rate = 0.5          ! 20 [bites/person/day] - mean of 1.6 bites/person/hour from 18:00 - 6:30 (~ 1.6*12.5=20) Nzioki et al. 2023 [DOI:]
        K_h = 0.0003          ! Free (tuning) parameter
        k_NB = 2.5            ! Guelbéogo et al. 2018 [DOI: https://doi.org/10.7554/eLife.32625]
        ! Age-dependent exposure to bites, relative to an adult's (age_exposure)
        psi_0 = 1.            ! At birth; 1: no age dependence. Griffin et al. 2014 [DOI: https://doi.org/10.1038/ncomms4136]: 0.15
        k_psi = 8.            ! e-folding age [years]           Griffin et al. 2014: 8
      
        ! Background human mortality rate [day^-1] [ref] 
        ! mu  = 1./(61.*365) ! example case for 61 years of age
        ! mu  = 0.0416/365.  ! Exponential fit to Senegal's 2000 WorldPop age structure
        ! mu  = 0.0354/365.  ! Exponential fit to Senegal's 2020 WorldPop age structure
        mu = 0.0291/365.     ! Exponential fit to Ghana's 2020 WorldPop age structure
        !-- Clinical immunity scheme --!
        ! Base increase in endemicity level [per infectious bite]    
        e_0    = 0.1970 ! (Garrido-Zornoza 2026) calibrated, Dielmo (Senegal)
        ! e-folding factor in boosted maternal/naive immunity acquisition (fast) 
        e1     = 0.2393 ! (Garrido-Zornoza 2026) calibrated, Dielmo (Senegal)
        ! e-folding factor in gradual immunity acquisition (slow) 
        e2     = 1.7276 ! (Garrido-Zornoza 2026) calibrated, Dielmo (Senegal)
        ! Coefficient weighting each time scale 
        A1     = 0.9894 ! (Garrido-Zornoza 2026) calibrated, Dielmo (Senegal)
        ! Threshold endemicity level value for R --> S transition 
        e_th   = 0.001  ! [unidentified]
        
        !-- Anti-parasite immunity scheme --!
        e_0_par = e_0*0.8 ! [unidentified]
        e1_par  = e1*0.8  ! [unidentified]
        e2_par  = e2*0.8  ! [unidentified]
        A1_par  = A1      ! [unidentified]

        mat_rate = log(2.)/(6.*30)  ! Loss rate of maternal immunity = ln(2)/(Half-life of maternal immunity) [day^-1] (~ 6 months)
                                  !
                                  ! 3-9 months Gupta 1999 [DOI:]
                                  ! 3   months Ghani 2009 [DOI:]
        !-------------------------!
        ! Immunity waning scheme  !
        !-------------------------!
        ! The scheme is shared by both
        ! - Clinical immunity
        ! - Anti-parasite immunity
        !
        ! t_e(1/2): Half-life of clinical/anti-parasite immunity
        ! Some models have an all-age value, fitted to data, e.g.,
        ! ln(2)/(t_e(1/2))  = 5   [yr] Filipe 2007 [DOI:]
        !                   = 6.9 [yr] Ghani  2009 [DOI:]
        !
        ! In-house scheme is a function of age, where
        ! the time scale switches from t_c (child's waning)
        ! to t_a (adult's waning) an e-folding age "k_e".
        !
        !  --> t_e(1/2) = t_c(1/2) + (t_a(1/2) - t_c(1/2))*(1-e(-a/k_e))
        ! Clinical
        d_c = 200.                ! t_c(1/2)
        d_a = 10.*365             ! t_a(1/2)
        k_e = 15.                 ! k_e: e-folding age for maturation of immunity's half-life
        !
        ! Anti-parasite 
        d_c_par = 200.            
        d_a_par = 10.*365
        k_e_par = 15.
        !-------------------------!
        ! Clearance time scheme   !
        !-------------------------!
        ! - Parameters for the log-Normal distributions
        ! - Fixed (not subject to calibration)
        ! - The reported mean and std are those of the corresponding normal distributions.                          
        ! %
        ! i_par = 0 case:
        ! Sama et al. 2006a       - Fitted from the Malaria Therapy data set - USA (PfPR ~ 0 %) 
        ! [DOI:]                    (mu_1 = 5.2,  sig1 = 0.73)
        ! %                          
        ! i_par = 1 case:
        ! Bretscher et al. 2011   - Fitted from an endemic setting - Ghana (PfPR ~ 75%)
        ! [DOI:]                          (mu_2 = 1.66, sig2 = 1.20)
        ! %
        d_mu    = -3.54           ! mu_2 - mu_1  
        d_sig   =  0.47           ! sig_2 - sig_1
        sig_1   =  0.73           ! 
        mu_1    =  5.2            !
        !---------------------------------!
        ! Symptomatic probability scheme  !
        !---------------------------------!
                          ! These values are only relevant when 
        fA_chr   = 0.05   ! Fraction of chronic asymptomatics    [unidentified]
        tau_chr  = 365.*2 ! Duration of chronic parasitaemia     [unidentified]
                          !
        k_alph   = 7.2476 ! (calibrated, Senegal)
        alph_a   = 0.     ! Adult floor of alph_min: 0 keeps the decay to zero
        alph_min = 0.4258 ! (calibrated, Senegal) We take the lowest we can find from literature focusing on highly endemic areas reporting (with PCR) adult prevalence
                          !    1-0.311 (Malawi) Topazian    2020 [DOI:]
                          !    1-0.482 (DCR)    Mvumbi      2015 [DOI:]
                          !    1-0.520 (Gabon)  Dal-Bianco  2007 [DOI:]
                          !    1-0.680 (Ghana)  Heinemann   2020 [DOI:]
        ! So far this one ---> 1-0.721 (Ghana)  Owusu-Agyei 2002 [DOI:] 
        alph_max = 1.    !

        ! sig_m  = 20.   ! Old scheme
        ! e_m    = 0.35  ! Old scheme  

        ! Sigmoidal curve param ~ slope
        m_a = 10
        m_c = 60
        k_m = 10

        ! Sigmoidal curve param ~ inflection point
        i_star_a = 0.15  
        i_star_c = 0.9868  ! (calibrated, Senegal)
        k_star   = 15.8706 ! (calibrated, Senegal)

        !---------------------------------!
        ! Mobility scheme [not calibrated ; untested ]
        !---------------------------------!
        m_short=0.    ! Fraction of mobile population making short daily trips (could be an array to account for age, ... but is set to one constant for now)
        m_long =0.    ! Fraction of mobile population starting long overnight trips
        r_ret  =1./5. ! Rate of long trip return [day^-1]
        D_grav =2.    ! e-folding distance for gravity model [km] 

        ! Idealized world parameters
        ! Old code [TO BE DELETED]
        D_pop=10   ! e-folding decay for radial city         [km]
        H_0=2000   ! Human population density at city centre [km^2]

        ! Default initial conditions ---------------------------------
        ! Old code [TO BE DELETED] --> the model requires a spin-up
        !                              to avoid a cold start
        fS_0=1.   ! Susceptible  [fraction]
        fE_0=0.   ! Exposed      [fraction]
        fI_0=0.   ! Symptomatic  [fraction]
        fA_0=0.   ! Asymptomatic [fraction]
        fR_0=0.   ! Recovered    [fraction]

        ! Attribute list 
        !att_list = ['m_short','m_long', 'bite_night']

      case(2)
        disease_name="Dengue"

      case default
        print *, "Incorrect case, choose disID between: 0 (cholera) and 1 (malaria)"
        ERROR STOP
      end SELECT

      print *, "Disease: ", disease_name
    end subroutine const_disease


    subroutine read_mortality_file(path, mu_age)
    !===
        ! Reads a two-column (age,mortality_rate) CSV with a header row into
        ! mu_age(0:79), indexed by the file's own age column (not line order).
        implicit none
        character(len=*), intent(in) :: path
        real, intent(inout) :: mu_age(0:79)

        ! Local use only
        character(len=200) :: header
        integer :: age_val, io_status, n_read
        real :: rate_val

        OPEN(UNIT=21, FILE=trim(path), STATUS='OLD', ACTION='READ')
        READ(UNIT=21, FMT='(A)') header ! Skip header row

        n_read = 0
        do
            READ(UNIT=21, FMT=*, IOSTAT=io_status) age_val, rate_val
            if (io_status /= 0) EXIT
            if (age_val >= 0 .and. age_val <= 79) then
                ! CSV values are per capita per YEAR (the AGEING notebook
                ! convention); mu_age(:) must stay in the same per-day units
                ! as the scalar mu fallback (mo_const.f90), which every
                ! per-agent death check compares directly against a daily
                ! generate_random() draw.
                mu_age(age_val) = rate_val * da
                n_read = n_read + 1
            end if
        end do
        CLOSE(UNIT=21)

        if (n_read /= 80) then
            print *, "Warning: mortality_file did not have exactly 80 age rows (0-79); found", n_read
        end if
    end subroutine read_mortality_file


    subroutine read_mortality_time_file(path, mu_years, mu_age_years)
    !===
        ! Reads a (age, year1, year2, ...) CSV with a header row into
        ! mu_age_years(0:79, n_years), indexed by the file's own age column
        ! (not line order). mu_years(:) is rebased to years-since-first-column
        ! (0,1,2,...), same convention as read_birthrate_file.
        implicit none
        character(len=*), intent(in) :: path
        real, allocatable, intent(out) :: mu_years(:)
        real, allocatable, intent(out) :: mu_age_years(:,:)

        ! Local use only
        character(len=4000) :: header, remainder
        real :: dummy_years(200), row_vals(200)
        integer :: age_val, io_status, n_years, n_read, comma_pos

        OPEN(UNIT=23, FILE=trim(path), STATUS='OLD', ACTION='READ')
        READ(UNIT=23, FMT='(A)') header

        ! Parse header "age,2015,2016,...": every token after the first comma
        ! is a year column label.
        comma_pos = index(header, ',')
        remainder = header(comma_pos+1:)
        n_years = 0
        do while (len_trim(remainder) > 0)
            comma_pos = index(remainder, ',')
            n_years = n_years + 1
            if (comma_pos == 0) then
                read(remainder, *) dummy_years(n_years)
                exit
            else
                read(remainder(1:comma_pos-1), *) dummy_years(n_years)
                remainder = remainder(comma_pos+1:)
            end if
        end do

        allocate(mu_years(n_years))
        mu_years(:) = dummy_years(1:n_years) - dummy_years(1)

        allocate(mu_age_years(0:79, n_years))

        n_read = 0
        do
            READ(UNIT=23, FMT=*, IOSTAT=io_status) age_val, row_vals(1:n_years)
            if (io_status /= 0) EXIT
            if (age_val >= 0 .and. age_val <= 79) then
                ! Same per-YEAR -> per-DAY conversion as read_mortality_file/
                ! read_birthrate_file (the AGEING notebook convention).
                mu_age_years(age_val,:) = row_vals(1:n_years) * da
                n_read = n_read + 1
            end if
        end do
        CLOSE(UNIT=23)

        if (n_read /= 80) then
            print *, "Warning: mortality_time_file did not have exactly 80 age rows (0-79); found", n_read
        end if
    end subroutine read_mortality_time_file


    subroutine read_birthrate_file(path, birth_years, birth_vals)
    !===
        ! Reads a two-column (year,birth_rate) CSV with a header row.
        ! birth_years(:) is rebased to years-since-first-row (0,1,2,...) --
        ! the model never needs to know the real calendar year.
        implicit none
        character(len=*), intent(in) :: path
        real, allocatable, intent(out) :: birth_years(:), birth_vals(:)

        ! Local use only
        character(len=200) :: header
        real :: dummy_years(200), dummy_vals(200)
        integer :: year_val, num_elements, io_status
        real :: rate_val

        OPEN(UNIT=22, FILE=trim(path), STATUS='OLD', ACTION='READ')
        READ(UNIT=22, FMT='(A)') header ! Skip header row

        num_elements = 0
        do
            READ(UNIT=22, FMT=*, IOSTAT=io_status) year_val, rate_val
            if (io_status /= 0) EXIT
            num_elements = num_elements + 1
            dummy_years(num_elements) = real(year_val)
            dummy_vals(num_elements) = rate_val
            if (num_elements >= size(dummy_years)) then
                print *, "Warning: The birth-rate array is full. Some data may not have been read."
                EXIT
            end if
        end do
        CLOSE(UNIT=22)

        allocate(birth_years(num_elements))
        allocate(birth_vals(num_elements))
        birth_years(:) = dummy_years(1:num_elements) - dummy_years(1)
        ! CSV values are per capita per YEAR (the AGEING notebook convention);
        ! birth_vals(:) must stay in the same per-day units as the scalar
        ! birth_rate fallback (namelist_const), which agents_pre_diagnostics
        ! feeds directly into ignbin() as a daily probability.
        birth_vals(:) = dummy_vals(1:num_elements) * da
    end subroutine read_birthrate_file


    function interp1(x, xs, ys) result(y)
    !===
        ! Linear interpolation, clamped at both ends. Guards the length-1
        ! case (constant series -- no file supplied) so it never divides
        ! by zero.
        implicit none
        real, intent(in) :: x
        real, intent(in) :: xs(:), ys(:)
        real :: y

        ! Local use only
        integer :: i, n

        n = size(xs)
        if (n == 1) then
            y = ys(1)
            return
        end if

        if (x <= xs(1)) then
            y = ys(1)
        else if (x >= xs(n)) then
            y = ys(n)
        else
            do i = 1, n-1
                if (x >= xs(i) .and. x <= xs(i+1)) then
                    y = ys(i) + (x-xs(i))/(xs(i+1)-xs(i))*(ys(i+1)-ys(i))
                    return
                end if
            end do
            y = ys(n) ! Unreachable given the bounds checks above
        end if
    end function interp1


    subroutine demog_build_shape(cumm, s)
        !! Turns the cumulative age distribution of `cumm_age.txt` into the share
        !! of the population in each age class, `s(a)`, which sum to 1. Classes 0
        !! to 78 span one year. The last one is open: it holds everyone aged 79 or
        !! more. The share aged 80 or more is also stored apart, in `s_open80`.
        implicit none
        real, intent(in) :: cumm(:)
            !! Cumulative distribution: `cumm(k)` is the share of people younger than `k` years
        double precision, intent(out) :: s(0:79)
            !! Share of the population in each age class

        ! Local use only
        double precision, parameter :: S_FLOOR = 1.0d-6
        double precision :: total
        integer :: a, nfix

        ! mu_age/mu_age_today/mu_spin are all hard-sized (0:79); a file with a
        ! different row count would silently mis-map ages onto rates.
        if (size(cumm) /= 80) then
            print *, 'demog_build_shape: cumm_age.txt must have exactly 80 rows; found', size(cumm)
            ERROR STOP
        end if

        s(0) = dble(cumm(1))
        do a = 1, 79
            s(a) = dble(cumm(a+1)) - dble(cumm(a))
        end do

        if (any(s < 0.d0)) then
            print *, 'demog_build_shape: cumm_age.txt is not monotonically increasing --> STOP'
            ERROR STOP
        end if

        ! The file is written to 4 decimals, so two consecutive tail values can
        ! round to the same number, giving s(a)=0 and an infinite s(a+1)/s(a).
        nfix = count(s < S_FLOOR)
        if (nfix > 0) then
            print *, 'Warning: demog_build_shape floored', nfix, 'age bin(s) at', S_FLOOR
            where (s < S_FLOOR) s = S_FLOOR
        end if

        ! The file ends at age 79, so whoever is missing from its last value,
        ! 1-cumm(80), is aged 80 or more. Add them to the open class
        s_open80 = max(1.d0 - dble(cumm(80)), 0.d0)
        s(79) = s(79) + s_open80

        ! Make the shares sum to 1 (they already do unless some were floored)
        total = sum(s)
        s(:) = s(:) / total
        s_open80 = s_open80 / total
    end subroutine demog_build_shape


    subroutine demog_shape_rates(g_annual, b_daily, mu_daily)
        !! Birth and death rates that keep the age structure at `s_target` while
        !! the population is multiplied by `g_annual` every year. With `ratio(a)`
        !! from `demog_shape_ratio`:
        !!
        !! - annual survival: `surv(a) = g_annual*ratio(a)`, at most 1
        !! - daily probability of death: `mu(a) = -ln(surv(a))*da`
        !! - daily births per person: `b = g_annual*s_target(0)*da*b_calib`
        implicit none
        real, intent(in) :: g_annual
            !! Annual growth factor (1 = constant population)
        real, intent(out) :: b_daily
            !! Births per person and day
        real, intent(out) :: mu_daily(0:79)
            !! Probability of dying in a day, by age class

        ! Local use only
        integer :: a
        double precision :: sv

        do a = 0, 79
            ! Fraction of age class a that must survive the year
            sv = dble(g_annual) * demog_shape_ratio(a)
            ! Where the shares increase with age, the class would have to gain
            ! people (sv > 1), which no mortality can produce: nobody dies then
            sv = min(sv, 1.d0)
            sv = max(sv, 1.d-6) ! keep -log finite
            mu_daily(a) = real(-log(sv) * dble(da))
            mu_daily(a) = min(mu_daily(a), 0.5) ! it is a daily PROBABILITY
        end do

        b_daily = real(dble(g_annual) * s_target(0) * dble(da) * dble(b_calib))
        ! ignbin (mo_ranlib.f90) hard-STOPs outside (0,1).
        b_daily = min(max(b_daily, 1.0e-12), 0.999999)
    end subroutine demog_shape_rates


    function demog_shape_ratio(a) result(ratio)
        !! Fraction of age class `a` that survives one year in a population of
        !! constant size and age structure `s_target`. One year later, the
        !! survivors of class `a` are the people of class `a+1`, so the fraction
        !! is the share of `a+1` divided by that of `a`.
        !!
        !! The last class (79+) is open: its survivors stay in it, and are now
        !! 80 or more. Their fraction is the share aged 80+ divided by that aged
        !! 79+. The rest die, and are replaced by the people who turn 79.
        implicit none
        integer, intent(in) :: a
            !! Age class (0-79)
        double precision :: ratio
            !! Fraction that survives one year (above 1 if the shares increase with age)

        if (a < 78) then
            ! One-year classes
            ratio = s_target(a+1) / s_target(a)
        else if (a == 78) then
            ! The survivors are aged 79 exactly: the open class without the 80+
            ratio = (s_target(79) - s_open80) / s_target(78)
        else
            ! Open class: of those aged 79+, the ones aged 80+ a year later
            ratio = s_open80 / s_target(79)
        end if
    end function demog_shape_ratio


    subroutine demog_replica(g_annual, n_years, g_eff, tvd)
    !===
        ! Deterministic replica of the ABM's OWN daily scheme (daily death
        ! probability per annual age bin, births drawn from the current live
        ! total, annual bin shift). Used both to calibrate b_calib and to
        ! self-test the generator at init. Reports the realized annual growth
        ! factor and the total-variation distance of the realized shape from
        ! s_target(:).
        implicit none
        real, intent(in) :: g_annual
        integer, intent(in) :: n_years
        double precision, intent(out) :: g_eff, tvd

        ! Local use only
        ! DAILY age bins, like n_shadow: the ABM ages agents continuously
        ! (age = age + da every day), so a coarser annual-bin replica with a
        ! once-a-year shift would leave bin 0 empty at the moment of
        ! measurement and report a spurious TVD of about s(0).
        double precision, allocatable :: n(:)
        double precision :: tot0, tot, before, births, top, agg(0:79)
        real :: b_daily, mu_daily(0:79)
        integer :: a, k, id

        call demog_shape_rates(g_annual, b_daily, mu_daily)

        allocate(n(0:n_shadow_bins-1))
        do a = 0, 79
            do id = 0, 364
                n(a*365 + id) = s_target(a) / 365.d0
            end do
        end do
        tot0 = sum(n)

        do id = 1, n_years*365
            before = sum(n)
            do k = 0, n_shadow_bins-1
                n(k) = n(k) * (1.d0 - dble(mu_daily(k/365)))
            end do
            top = n(n_shadow_bins-1)
            do k = n_shadow_bins-1, 1, -1
                n(k) = n(k-1)
            end do
            n(n_shadow_bins-1) = n(n_shadow_bins-1) + top
            births = dble(b_daily) * before
            n(0) = births
        end do

        tot = sum(n)
        g_eff = exp(log(tot/tot0)/dble(n_years))
        ! Aggregate the daily bins back to annual ones before comparing.
        do a = 0, 79
            agg(a) = sum(n(a*365:a*365+364))
        end do
        tvd = 0.5d0 * sum(abs(agg(:)/tot - s_target(:)))
        deallocate(n)
    end subroutine demog_replica


    function demog_calib_factor(g_annual) result(f)
    !===
        ! Secant solve for the b_daily multiplier that makes the ABM's daily
        ! scheme realize g_annual. Needed because that scheme loses ~0.28%/yr
        ! at g=1: the target shape is only stationary to ~0.998/yr once surv
        ! is clamped, and births are drawn from TODAY's live count, so the
        ! intra-year decline shrinks the birth flux. Sensitivity dg/df ~ s(0),
        ! so this converges in a handful of iterations.
        implicit none
        real, intent(in) :: g_annual
        real :: f

        ! Local use only
        double precision :: g_eff, tvd
        integer :: it
        real :: f_save

        ! Calibrate over the SAME horizon demog_print_diagnostics reports on:
        ! the realized growth is horizon-dependent while the shape is still
        ! equilibrating away from the (clamp-perturbed) target, so calibrating
        ! short and reporting long leaves a visible residual.
        f_save = b_calib
        f = 1.
        do it = 1, 6
            b_calib = f
            call demog_replica(g_annual, demog_calib_years, g_eff, tvd)
            if (abs(g_eff - dble(g_annual)) < 1.d-6) exit
            f = f + real((dble(g_annual) - g_eff) / s_target(0))
        end do
        b_calib = f_save ! caller assigns the result; don't leave it half-applied
    end function demog_calib_factor


    subroutine demog_shadow_init()
    !===
        ! Allocates the shadow population and seeds it with s_target(:) spread
        ! uniformly across the 365 daily bins within each year of age.
        implicit none
        integer :: a, id

        if (.not. allocated(n_shadow)) allocate(n_shadow(0:n_shadow_bins-1))
        do a = 0, 79
            do id = 0, 364
                n_shadow(a*365 + id) = s_target(a) / 365.d0
            end do
        end do
        shadow_last_itime = -1
    end subroutine demog_shadow_init


    subroutine demog_shadow_step(b_fac, mu_fac, g_daily)
    !===
        ! Advances the shadow one day under the FACTUAL rates, using the same
        ! three operators the ABM applies to its agents (die, age, be born),
        ! and returns that day's growth factor. Aging is an exact one-bin
        ! shift, so there is no numerical diffusion.
        implicit none
        real, intent(in) :: b_fac
        real, intent(in) :: mu_fac(0:79)
        double precision, intent(out) :: g_daily

        ! Local use only
        integer :: k
        double precision :: before, births, top

        before = sum(n_shadow)
        do k = 0, n_shadow_bins-1
            n_shadow(k) = n_shadow(k) * (1.d0 - dble(mu_fac(k/365)))
        end do
        ! Age by exactly one bin. The last bin is the open-ended 79+ reservoir:
        ! it ABSORBS its inflow rather than falling off the end, matching
        ! min(floor(age),79) in the agent death checks.
        top = n_shadow(n_shadow_bins-1)
        do k = n_shadow_bins-1, 1, -1
            n_shadow(k) = n_shadow(k-1)
        end do
        n_shadow(n_shadow_bins-1) = n_shadow(n_shadow_bins-1) + top
        births = dble(b_fac) * before
        n_shadow(0) = births ! overwrites the stale copy the shift left behind
        g_daily = sum(n_shadow) / before
    end subroutine demog_shadow_step


    subroutine demog_print_diagnostics()
    !===
        ! Init-time self-test of the shape-invariant generator. Cheap (<1 ms),
        ! so it stays on permanently -- it is the fastest way to notice that a
        ! new cumm_age.txt has broken the generator.
        implicit none
        real :: b_daily, mu_daily(0:79)
        double precision :: g_eff, tvd
        integer :: a, nclamp, nclamp_real
        double precision :: sv, sv_max
        character(len=400) :: clamp_list
        character(len=8) :: agestr

        call demog_shape_rates(1.0, b_daily, mu_daily)

        nclamp = 0
        nclamp_real = 0
        sv_max = 0.d0
        clamp_list = ''
        do a = 0, 79
            ! Survival needed without growth; above 1 it cannot be reached
            sv = demog_shape_ratio(a)
            if (sv >= 1.d0) then
                nclamp = nclamp + 1
                sv_max = max(sv_max, sv)
                ! Only list clamps big enough to be a real structural artifact.
                ! cumm_age.txt carries 4 decimals, so a flat stretch of the tail
                ! rounds into a spurious ~1e-4 "rise"; those clamp at surv~1.0000
                ! and are numerically irrelevant. A genuine age-band
                ! interpolation artifact needs surv well above 1 (e.g. 1.067).
                if (sv > 1.001d0) then
                    nclamp_real = nclamp_real + 1
                    write(agestr,'(I0)') a
                    if (len_trim(clamp_list) == 0) then
                        clamp_list = trim(agestr)
                    else if (len_trim(clamp_list) < 380) then
                        clamp_list = trim(clamp_list)//','//trim(agestr)
                    end if
                end if
            end if
        end do

        write(*,*) '=========================='
        write(*,*) 'Shape-invariant demographics'
        write(*,'(A,F10.6,A,ES12.4,A,ES12.4)') '  sum(s) =', sum(s_target), &
            '   min(s) =', minval(s_target), '   max(s) =', maxval(s_target)
        ! A clamped age is one where cumm_age.txt's density RISES with age, which
        ! would need surv>1 (people appearing from nowhere) to reproduce. Listing
        ! them makes an interpolation artifact in a new age file easy to spot:
        ! a real population's density decreases monotonically, so ideally this
        ! list is empty. Each clamped age costs a little shape fidelity (TVD
        ! below) and forces b_calib away from 1.
        write(*,'(A,I3,A,I3,A,F7.4,A)') '  surv clamped at 1.0 for ', nclamp, &
            ' of 80 ages;', nclamp_real, ' materially (worst needed surv =', sv_max, ')'
        if (nclamp_real > 0) then
            write(*,'(A,A)') '    ages: ', trim(clamp_list)
            write(*,*) '   (density rises with age there -- a cumm_age.txt interpolation'
            write(*,*) '    artifact; the model cannot reproduce it without negative mortality)'
        end if
        write(*,'(A,ES12.4,A,ES12.4,A,ES12.4)') '  b_daily =', b_daily, &
            '   mu_daily(0) =', mu_daily(0), '   mu_daily(79) =', mu_daily(79)
        write(*,'(A,F10.6)') '  b_calib =', b_calib
        call demog_replica(1.0, demog_calib_years, g_eff, tvd)
        write(*,'(A,I3,A,F10.6,A,F8.4,A)') '  ', demog_calib_years, &
            '-yr replica at g=1: g_eff =', g_eff, '   shape TVD =', 100.d0*tvd, ' %'
        write(*,*) '=========================='
    end subroutine demog_print_diagnostics


    subroutine demog_print_growth(g_annual)
    !===
        ! Init-time check of the growth mode: the growth the ABM's daily scheme realizes with the rates of
        ! g_annual (b_calib set for it by the caller), and how far the shape drifts from cumm_age.txt.
        implicit none
        real, intent(in) :: g_annual
        double precision :: g_eff, tvd

        call demog_replica(g_annual, demog_calib_years, g_eff, tvd)
        write(*,*) '=========================='
        write(*,'(A,F10.6,A,F8.4,A)') '  Growth mode: demog_growth =', g_annual, &
            ' (', 100.*(g_annual - 1.), ' % a year)'
        write(*,'(A,ES12.4,A,ES12.4,A,ES12.4,A,F10.6)') '  b_daily =', b_grow, &
            '   mu_daily(0) =', mu_grow(0), '   mu_daily(79) =', mu_grow(79), '   b_calib =', b_calib
        write(*,'(A,I3,A,F10.6,A,F8.4,A)') '  ', demog_calib_years, &
            '-yr replica at demog_growth: g_eff =', g_eff, '   shape TVD =', 100.d0*tvd, ' %'
        write(*,*) '=========================='
    end subroutine demog_print_growth


end MODULE mo_const