MODULE mo_spinup
! This module contains spin-up methods
! to deal with the slow adjustment of
! immunity.

! Author: Miguel Garrido Zornoza (2025)
! Contact: mgarrizoraca@gmail.com

  USE mo_const, only: nxy, nsteps, t2m, rainfall

implicit none

  integer, parameter :: ndays_year = 365
  integer, parameter :: max_clim_years = 5   ! Cap on years averaged into the spin-up climatology

  ! Aliases to the real driver record (set by build_spinup_climatology,
  ! consumed by restore_spinup_forcing) and the climatological year that
  ! t2m/rainfall are redirected to during spin-up.
  real, pointer :: t2m_real(:,:) => null(), rainfall_real(:,:) => null()
  real, pointer :: t2m_clim(:,:) => null(), rainfall_clim(:,:) => null()

CONTAINS

! Build a day-of-year climatology (averaged over up to max_clim_years
! complete years at the start of the driver record) and point t2m/rainfall
! at it, so the existing spin-up loop (itime=1,365 in mobile.f90) integrates
! against a typical seasonal cycle instead of replaying the raw first year (previous version).
! Call restore_spinup_forcing() to swap the real record back in afterwards.
subroutine build_spinup_climatology()

    implicit none

    integer :: nyears_avail, nyears_use, iy, id, idx

    nyears_avail = nsteps / ndays_year
    if (nyears_avail < 1) then
        print *, 'Cannot build spin-up climatology: less than 1 full year of driver data --> Exit'
        ERROR STOP
    end if
    nyears_use = min(nyears_avail, max_clim_years)

    allocate(t2m_clim(nxy,ndays_year))
    allocate(rainfall_clim(nxy,ndays_year))
    t2m_clim(:,:)      = 0.
    rainfall_clim(:,:) = 0.

    do iy = 0, nyears_use - 1
        do id = 1, ndays_year
            idx = iy*ndays_year + id
            t2m_clim(:,id)      = t2m_clim(:,id)      + t2m(:,idx)
            rainfall_clim(:,id) = rainfall_clim(:,id) + rainfall(:,idx)
        end do
    end do

    t2m_clim(:,:)      = t2m_clim(:,:)      / real(nyears_use)
    rainfall_clim(:,:) = rainfall_clim(:,:) / real(nyears_use)

    print '("Spin-up climatology built from ",i2," year(s) (cap = ",i2,").")', nyears_use, max_clim_years

    ! Alias the real record, then redirect t2m/rainfall to the climatology
    t2m_real      => t2m
    rainfall_real => rainfall
    t2m           => t2m_clim
    rainfall      => rainfall_clim

end subroutine build_spinup_climatology

! Swap t2m/rainfall back to the real driver record and free the
! climatology arrays built by build_spinup_climatology().
subroutine restore_spinup_forcing()

    implicit none

    t2m      => t2m_real
    rainfall => rainfall_real
    nullify(t2m_real, rainfall_real)
    deallocate(t2m_clim, rainfall_clim)

end subroutine restore_spinup_forcing

! Direct integration
subroutine DI(x_new,x_old,tol_SU,conv)

    implicit none

    real, allocatable, intent(inout) :: x_new(:) ! Array with values averaged over the whole spatial domain (daily time step)
    real, allocatable, intent(inout) :: x_old(:) ! Array with values averaged over the whole spatial domain (daily time step)
    real, intent(in) :: tol_SU                   ! Tolerance of convergence
    logical, intent(out) :: conv                 ! Convergence boolean

    ! Local use only
    real :: eps_SU   ! Epsilon Spin-Up
    integer :: n 
    real :: dummy(size(x_new))

    n = size(x_new)
    dummy(:) = 0.
    if (n /= 0) then
        n = count(mask=(x_new(:) > 0.))
        where (x_new(:) > 0.)
            dummy(:) = abs(x_new(:)-x_old(:))
                !/x_new(:)     
                ! Supressed relative deviation since it blows up (low numbers + stochasticity)
        end where
        !
        eps_SU = sum(dummy(:))/n 
                !*100 
                ! Deviation expressed in percentage
        !
        WRITE(*,'(1a1,A20,F6.4,A5,F6.4)', advance='no') char(13),'Spin-up convergence ',eps_SU,' <=? ',tol_SU
        print *, sum(x_new(:)), sum(x_old(:))
    else 
        print*, 'Cannot compute mean during Spin-up --> Exit'
        ERROR STOP
    end if
    !
    ! Set on every call (also to .false.): with two fields tested, both must pass in the same year
    conv = (eps_SU <= tol_SU)
    !
end subroutine DI


subroutine DI_relative(x_new,x_old,tol_SU,conv)
    ! Convergence of a spin-up year by the relative change of a field: the total change over the cells as a share of
    ! the total, sum|x_new - x_old| / sum(x_new); converged when at most tol_SU (e.g. 0.015, 1.5 %). For fields of any
    ! scale, e.g. vector densities, where DI's absolute tolerance would pass at once

    implicit none

    real, allocatable, intent(inout) :: x_new(:) ! Field averaged over the spin-up year, per cell
    real, allocatable, intent(inout) :: x_old(:) ! The same, the year before
    real, intent(in) :: tol_SU                   ! Tolerance of convergence (a share of the total)
    logical, intent(out) :: conv                 ! Convergence boolean

    ! Local use only
    real :: eps_SU   ! Relative change of the year

    if (.not. (sum(x_new(:)) > 0.)) then
        print *, 'Cannot compute the relative change during spin-up: the field is zero everywhere --> Exit'
        ERROR STOP
    end if
    eps_SU = sum(abs(x_new(:) - x_old(:)))/sum(x_new(:))
    WRITE(*,'(1a1,A20,F6.4,A5,F6.4)', advance='no') char(13),'Spin-up convergence ',eps_SU,' <=? ',tol_SU
    print *, sum(x_new(:)), sum(x_old(:))
    conv = (eps_SU <= tol_SU)

end subroutine DI_relative


subroutine DI_groups(x_new,x_old,x_ref,n_ag,tol_SU,conv)
    ! Convergence of a spin-up year for fields carried by the agents (the immunities):
    !
    !   eps = sum_k N_k*|dx_k| / sum_k N_k*x_k  <=  tol_SU (e.g. 0.005, 0.5 %)
    !
    ! N_k: agents in group k; x_k, dx_k: mean of the field over them and its change since the year before.
    ! I.e. the absolute change averaged over the groups, weighted by their agents, relative to the mean field.
    !
    ! The groups gather cells of similar transmission: equal intervals of x_ref, the clinical immunity of the
    ! first spin-up year. Why groups:
    ! - Cell by cell (DI_relative), the noise of cells with few agents adds up and the tolerance is rarely met
    ! - Over the whole map, cells where the field rises would cancel out others where it falls

    implicit none

    integer, parameter :: ngroups = 5
    real, intent(in) :: x_new(:)    ! Field averaged over the spin-up year, per cell
    real, intent(in) :: x_old(:)    ! The same, the year before
    real, intent(in) :: x_ref(:)    ! Field that sets the groups
    integer, intent(in) :: n_ag(:)  ! Agents per cell
    real, intent(in) :: tol_SU      ! Tolerance of convergence (a share of the mean)
    logical, intent(out) :: conv    ! Convergence boolean

    ! Local use only
    real :: eps_SU             ! Relative change of the year
    real :: dx(ngroups), total ! N_k*dx_k of each group, and sum_k N_k*x_k
    real :: lo, width
    integer :: i, k

    lo = minval(x_ref(:), mask=n_ag(:)>0)
    width = (maxval(x_ref(:), mask=n_ag(:)>0) - lo)/ngroups
    dx(:) = 0.
    do i = 1, size(x_new)
        if (n_ag(i) == 0) cycle
        k = 1
        if (width > 0.) k = max(min(int((x_ref(i) - lo)/width) + 1, ngroups), 1)
        dx(k) = dx(k) + n_ag(i)*(x_new(i) - x_old(i))
    end do
    total = sum(n_ag(:)*x_new(:))
    if (.not. (total > 0.)) then
        print *, 'Cannot compute the relative change during spin-up: the field is zero everywhere --> Exit'
        ERROR STOP
    end if
    eps_SU = sum(abs(dx(:)))/total
    WRITE(*,'(1a1,A20,F6.4,A5,F6.4)', advance='no') char(13),'Spin-up convergence ',eps_SU,' <=? ',tol_SU
    print *, total/sum(n_ag(:)), sum(n_ag(:)*x_old(:))/sum(n_ag(:))
    conv = (eps_SU <= tol_SU)

end subroutine DI_groups

! Anderson acceleration method
subroutine AA()
    ! https://www.youtube.com/watch?v=fU_Ey5haF_M 
    ! Problem is the convergence is measured on a diagnostic variable (year and grid average of immunity level)
    ! instead of the prognostic imm of each agent. How do we deal with this?
    ! Should we look for explicit convergence of each imm attribute?

    implicit none

end subroutine AA


end MODULE mo_spinup