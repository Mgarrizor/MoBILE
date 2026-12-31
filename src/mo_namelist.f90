MODULE mo_namelist
! This module deals with the NAMELIST(S) information

! Author: Miguel Garrido Zornoza (2024)
! Contact: mgarrizoraca@gmail.com
!

    use, intrinsic :: iso_fortran_env, only: stderr => error_unit
    use mo_const
    use mo_control


    use mo_constants !-- VECTRI

#ifdef COUPLED
    use mo_vectri, only: out_vect, out_vecinfc, out_larv, out_wpond, out_wurbn, out_wperm
#endif

    implicit none

    CONTAINS

        subroutine namelist_inout(run_name,disID,nsteps,seed,spin_up)
            implicit none
            
            character(len=100), intent(out):: run_name
            integer, intent(out) :: disID, nsteps, seed, spin_up
            
            ! Local use only
            character(len=1000) :: line
            integer:: file_unit, iostats
            integer:: arg_num,ierr
            integer :: vecID   ! Vector species: VECTRI's case (mo_constants: ivec); 0, An. gambiae, if the namelist has none
            
            ! Define namelist
            namelist /INOUT/ run_name, disID, nsteps, seed, spin_up, vecID, ecology
            vecID = 0

            arg_num = 1
            ! Read first command line argument (namelist name)
            CALL GET_COMMAND_ARGUMENT(arg_num, VALUE=namelist_filename, STATUS=ierr)
            !
            ! Does the file exist?
            inquire (file=namelist_filename, iostat=iostats)

             if (iostats /= 0) then
                 write (stderr, '("Error: namelist file does not exist")')
                 return
             end if

            ! Open and read namelist
            open (action='read', file=namelist_filename, iostat=iostats, newunit=file_unit)
            read (nml=INOUT, iostat=iostats, unit=file_unit)

            ! If file exists but reading failed
            if (iostats /= 0) then
                write (stderr, '("Error: invalid namelist format")')
                ! Output line where failure occured
                ! https://degenerateconic.com/namelist-error-checking.html
                backspace(file_unit)
                read(file_unit,fmt='(A)') line
                write(stderr,'(A)') 'Invalid line in namelist is: '//trim(line)
                ERROR STOP
            end if
            
            close (file_unit)
            ivec = vecID   ! Read before init_constants, which sets the species' values from it

        end subroutine namelist_inout

        subroutine namelist_human(pop_file,nagent,imm_file,mortality_file,birthrate_file,mortality_time_file, &
                                  demog_counterfactual,demog_growth)
            implicit none

            character(len=200), intent(out):: pop_file, imm_file, mortality_file, birthrate_file, mortality_time_file
            integer, intent(out) :: nagent
            logical, intent(out) :: demog_counterfactual
            real, intent(out) :: demog_growth

            ! Local use only
            character(len=1000) :: line
            integer:: file_unit, iostats

            ! Define namelist
            namelist /HUMAN/ pop_file, nagent, imm_file, mortality_file, birthrate_file, mortality_time_file, &
                             demog_counterfactual, demog_growth

            ! Does the file exist?
            inquire (file=namelist_filename, iostat=iostats)

             if (iostats /= 0) then
                 write (stderr, '("Error: namelist file does not exist")')
                 return
             end if

            ! intent(out) dummies are undefined on entry and a namelist read
            ! leaves un-supplied variables untouched, so this default has to be
            ! set explicitly here (same reason growth_ratio_ceiling is defaulted
            ! before the &CONST read).
            demog_counterfactual = .false.
            demog_growth = 0.

            ! Open and read namelist
            open (action='read', file=namelist_filename, iostat=iostats, newunit=file_unit)
            read (nml=HUMAN, iostat=iostats, unit=file_unit)

            ! If file exists but reading failed
            if (iostats /= 0) then
                write (stderr, '("Error: invalid namelist format")')
                ! Output line where failure occured
                ! https://degenerateconic.com/namelist-error-checking.html
                backspace(file_unit)
                read(file_unit,fmt='(A)') line
                write(stderr,'(A)') 'Invalid line in namelist is: '//trim(line)
                ERROR STOP
            end if

            if (len(trim(imm_file)) /= 0) then
                print *, '--> Immunity forcing ', imm_file
                in_imm = .true.
            end if

            close (file_unit)

        end subroutine namelist_human



        subroutine namelist_clima(rain_file,t2m_file)
            implicit none

            character(len=200), intent(out):: rain_file, t2m_file
            
            ! Local use only
            character(len=1000) :: line
            integer:: file_unit, iostats
            
            ! Define namelist
            namelist /CLIMA/ rain_file, t2m_file

            ! Does the file exist?
            inquire (file=namelist_filename, iostat=iostats)

             if (iostats /= 0) then
                 write (stderr, '("Error: namelist file does not exist")')
                 return
             end if

            ! Open and read namelist
            open (action='read', file=namelist_filename, iostat=iostats, newunit=file_unit)
            read (nml=CLIMA, iostat=iostats, unit=file_unit)

            ! If file exists but reading failed
            if (iostats /= 0) then
                write (stderr, '("Error: invalid namelist format")')
                ! Output line where failure occured
                ! https://degenerateconic.com/namelist-error-checking.html
                backspace(file_unit)
                read(file_unit,fmt='(A)') line
                write(stderr,'(A)') 'Invalid line in namelist is: '//trim(line)
                ERROR STOP
            end if

            if (len(trim(rain_file)) == 0) then
                print *, 'No rainfall input'
                out_rain = .false.
            end if 

            if (len(trim(t2m_file)) == 0) then
                print *, 'No temperature input'
                out_t2m = .false.
            end if

            
            close (file_unit)
            
        end subroutine namelist_clima


        subroutine namelist_const
        ! - Contains all model constants
        ! - Overwrites default values selected 
        !   by case at mo_const.f90

        ! - Especially usefull for sensitivity analysis and calibration 

        ! - You can use a NAMELIST to input values for specific parameters, and it is perfectly valid 
        !   to provide only a subset of the parameters defined in the NAMELIST. 
        !   When you input a single parameter value, the program will update only that specific parameter, 
        !   while the others will retain their default or previously assigned values.
            implicit none

            ! Local use only
            character(len=1000) :: line
            integer:: file_unit, iostats
            real :: growth_ratio_ceiling ! nagent_max = ceiling(nagent*growth_ratio_ceiling); 1.0 = no growth

            ! Define namelist
            ! - We should have here all model parameters that are being changed to their params.txt value
            !
            namelist /CONST/ mu_B, theta_e, theta_p, mu, birth_rate, rho, sigma, gamma, alpha, beta, & ! cholera disease params
                             growth_ratio_ceiling,                                       & ! agent-slot capacity ceiling (nagent_max = ceiling(nagent*growth_ratio_ceiling))
                             m_long, m_short, D_grav, D_pop, H_0,                        & ! mobility params gravity model
                             B_0, fS_0, fI_0, fA_0, fR_0,                                & ! initial conditions
                             K_h, b_rate, P_v0, k_NB, P_h0, P_max, psi_0, k_psi,         & ! Vector-human transmission params
                             interv_factor, interv_beta, interv_theta,                   & ! Intervention multiplier + spatial gradient
                             wurbn_ratio,                                                & ! "Urban" fraction
                             wperm_ratio, wperm_default,                                 & ! Permanent fraction
                             wpond_min, wpond_max, wpond_ratio, wpond_shapep2,           & ! Pond scheme
                             rlarv_flushtau, rlarv_flushmin,                             & ! Rain-driven mortality
                             soilinfil_SA,                                               & ! Soil infiltration parameter for Sensitivity Analysis purposes
                             wpond_depthref, wpond_CN, wpond_ref,                        & ! Pond scheme (Asare et al. 2019?)
                             wpond_evap,                                                 & ! Evaporation from the ponds
                             dgono,dsporo,                                               & !
                             e_0, e1, e2, A1, e_th, mat_rate, rho,                       & ! Immunity scheme
                             e_0_par, e1_par, e2_par, A1_par,                            & ! Anti-parasite immunity scheme 
                             m_a, m_c, k_m, i_star_a, i_star_c, k_star,                  & ! Symptomatic scheme
                             d_symp, d_case,                                             & ! Attacks: duration, minimum time between cases
                             d_c, d_a, k_e,                                          & ! Half-life clinical
                             d_c_par, d_a_par, k_e_par,                              & ! Half-life anti-parasite
                             fA_chr, tau_chr,                                        & ! Chronic asymptomatic reservoir
                             rvecsurv, rvecsurv_min,                                 & ! Adult vector survival
                             wurbn_tau, wurbn_sf,                                    & ! Urban water: log(people per km2 / wurbn_tau + 1) x wurbn_sf
                             rbiocapacity, rlarvsurv, rlarv_tmin, neggmn,            & ! Larvae and eggs (per species in init_constants)
                             rtgono, rtsporo,                                        & ! Gonotrophic and sporogonic thresholds (per species)
                             rbeta_indoor,                                           & ! Weight of the indoor temperature felt by adult vectors
                             alph_min,alph_a,k_alph                                        !

            ! Does the file exist?
            inquire (file=namelist_filename, iostat=iostats)

             if (iostats /= 0) then
                 write (stderr, '("Error: namelist file does not exist")')
                 return
             end if

            growth_ratio_ceiling = 1.0 ! Default: no spare capacity (nagent_max = nagent)

            ! Open and read namelist
            open (action='read', file=namelist_filename, iostat=iostats, newunit=file_unit)
            read (nml=CONST, iostat=iostats, unit=file_unit)

            
            ! If file exists but reading failed
            if (iostats /= 0) then
                write (stderr, '("Error: invalid namelist format")')
                ! Output line where failure occured
                ! https://degenerateconic.com/namelist-error-checking.html
                backspace(file_unit)
                read(file_unit,fmt='(A)') line
                write(stderr,'(A)') 'Invalid line in namelist is: '//trim(line)
                ERROR STOP
            end if

            close (file_unit)

            ! Default birth_rate to mu if not set in params.txt (see const_disease's sentinel)
            if (birth_rate < 0.) then
                birth_rate = mu
            end if

            ! Materialize mu_age(:)/birth_years(:)/birth_vals(:): from the
            ! external files if given, else broadcast/collapse from the
            ! scalars above (reproduces today's constant-rate behavior).
            if (len(trim(mortality_file)) == 0) then
                mu_age(:) = mu
            else
                print *, '--> Age-specific mortality ', mortality_file
                call read_mortality_file(mortality_file, mu_age)
            end if

            if (len(trim(birthrate_file)) == 0) then
                allocate(birth_years(1), birth_vals(1))
                birth_years(1) = 0.
                birth_vals(1) = birth_rate
            else
                print *, '--> Time-varying birth rate ', birthrate_file
                call read_birthrate_file(birthrate_file, birth_years, birth_vals)
            end if

            ! mu_age_today(:) is what the per-agent death checks actually read
            ! (mo_agents.f90). Defaults to mu_age(:) above and stays that way
            ! for the whole run unless mortality_time_file overrides it daily
            ! (agents_pre_diagnostics, gated by in_mortality_time below).
            mu_age_today(:) = mu_age(:)
            if (len(trim(mortality_time_file)) /= 0) then
                print *, '--> Age-and-time-varying mortality ', mortality_time_file
                call read_mortality_time_file(mortality_time_file, mu_years, mu_age_years)
                in_mortality_time = .true.
                mu_age_today(:) = mu_age_years(:,1) ! Day-0 value
            end if

            ! growth_ratio_ceiling < 1.0 (shrinkage) isn't supported by the
            ! additive extra-capacity mechanism in agents_init -- clamp
            ! instead of silently ignoring it.
            if (growth_ratio_ceiling < 1.0) then
                print *, 'Warning: growth_ratio_ceiling < 1.0 is not supported; clamping to 1.0'
                growth_ratio_ceiling = 1.0
            end if
            nagent_max = ceiling(real(nagent) * growth_ratio_ceiling)
        end subroutine namelist_const


        subroutine namelist_output
        ! - Selects the output fields at run time. Flags not set in &OUTPUT keep the defaults in
        !   mo_control and mo_vectri.
        ! - Only flags that do nothing but select output are listed. out_rain and out_t2m also
        !   gate reading the forcing, and diag_age the age-stratified accumulation.
            implicit none

            ! Local use only
            character(len=1000) :: line
            integer:: file_unit, iostats

            ! Define namelist
            namelist /OUTPUT/ out_pop, out_age, out_N, out_HA, out_S, out_E, out_I, out_Ia, &
                              out_I_new, out_Ia_new, out_A, out_Aa, out_R, out_EIR, out_P1, &
                              out_hbr, out_imm, out_imm_a, out_imm_par, out_N_a
#ifdef COUPLED
            namelist /OUTPUT/ out_vect, out_vecinfc, out_larv, out_wpond, out_wurbn, out_wperm
#endif

            ! Does the file exist?
            inquire (file=namelist_filename, iostat=iostats)

             if (iostats /= 0) then
                 write (stderr, '("Error: namelist file does not exist")')
                 return
             end if

            ! Open and read namelist
            open (action='read', file=namelist_filename, iostat=iostats, newunit=file_unit)
            read (nml=OUTPUT, iostat=iostats, unit=file_unit)

            ! If file exists but reading failed
            if (iostats /= 0) then
                write (stderr, '("Error: invalid namelist format")')
                ! Output line where failure occured
                ! https://degenerateconic.com/namelist-error-checking.html
                backspace(file_unit)
                read(file_unit,fmt='(A)') line
                write(stderr,'(A)') 'Invalid line in namelist is: '//trim(line)
                ERROR STOP
            end if

            close (file_unit)

        end subroutine namelist_output




















end MODULE mo_namelist