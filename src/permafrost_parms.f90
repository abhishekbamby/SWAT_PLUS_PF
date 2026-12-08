!! =========================================================================
!!  permafrost_parms_module  —  v6.0 (energy-conserving phase change)
!!  BUILD MARKER: PF_V6_0_1_ENTHALPY
!! =========================================================================
!! Changes vs v5.x (response to ENVSOFT-D-26-02562 reviews):
!!   * ONE soil-freezing characteristic (scale PF_T_SCALE) is used for the
!!     latent heat, the liquid/ice partition, the frozen-soil conductivity
!!     and the Stefan ice content.  PF_T_SCALE_ICE, PF_FREEZE_DT and
!!     PF_ICE_SAT_FRAC are REMOVED: a second curve and a fixed latent window
!!     made the latent heat released differ from the ice actually formed
!!     (energy not conserved).
!!   * PF_CV_ICE_W: sensible heat capacity of ice per unit WATER-EQUIVALENT
!!     volume (= PF_CV_ICE * rho_w/rho_ice).  All water contents are tracked
!!     as water-equivalent depths, so the ice/water density difference is
!!     handled explicitly in the heat capacity.
!!   * Numerical controls for the implicit enthalpy solver (PF_THETA_T,
!!     PF_NSUB_MAX, PF_PICARD_MAX, PF_PICARD_TOL, PF_EBAL_TOL).
!!   * New state pf_wfrz_prev (freezable water at the last thermal solve),
!!     used to add the latent/sensible heat carried by water fluxes.
!!   * Energy-balance diagnostics pf_ebal_* per HRU.
!!   * pf_ice_frac is REINTERPRETED: it is the initial volumetric content of
!!     freezable water (ground ice) in initially frozen layers, i.e. a real
!!     water mass, not a free multiplier on the latent heat.
!! =========================================================================
!! Changes vs v4.8a:
!!   + pf_cn_boost(:)        – max fractional CN increase (per‑HRU)
!!   + pf_cn_thresh(:)       – surface frozen depth threshold (mm) for boost ramp
!!   + pf_cn_exp(:)          – exponent for non‑linear ramp (negative)
!!   + PF_CN_SURFACE_THRESH_DEF (100 mm) replaces hard‑coded 2000 mm ALT threshold
!! =========================================================================
module permafrost_parms_module
  implicit none

  !! double-precision kind used inside the thermal solver
  integer, parameter :: pf_dp = kind(1.0d0)

  real, allocatable :: pf_tmean_ann(:)
  real, allocatable :: pf_stefan_fac(:)
  real, allocatable :: pf_alt_min(:)
  real, allocatable :: pf_geo_grad(:)
  integer, allocatable :: pf_flag(:)

  real, allocatable :: pf_lambda_t(:)
  real, allocatable :: pf_lambda_f(:)
  real, allocatable :: pf_lam_i(:)
  !! v6.0: per-HRU INITIAL volumetric content of freezable water (water above
  !! wilting point, held as ground ice) in layers that are frozen at
  !! initialisation.  It sets a real water mass: the same water is melted by
  !! the thaw front, released to the hydrology, and refrozen, so latent heat
  !! and ice mass are always consistent.  0 = not set -> the initial soil
  !! water from SWAT+ is used.  (v4.9.3-v5.x used it only as a latent-heat
  !! multiplier, independent of the water actually present.)
  real, allocatable :: pf_ice_frac(:)

  real, allocatable :: pf_snow_lambda(:)
  real, allocatable :: pf_t_eff(:)

  real, allocatable :: pf_kres(:)

  real, allocatable :: pf_boundary_res(:)
  real, allocatable :: pf_snow_basal(:)

  integer, allocatable :: pf_talik_flag(:)
  integer, allocatable :: pf_freeze_days(:)
  real, allocatable :: pf_tmean_running(:)

  logical, allocatable :: pf_thaw_started(:)

  real, allocatable :: pf_aqu_thaw_min(:)
  real, allocatable :: pf_aqu_thaw_max(:)

  !! [CN‑IMPROVEMENT] new CN boost parameters (per‑HRU)
  real, allocatable :: pf_cn_boost(:)        ! max fractional increase (e.g., 0.15)
  real, allocatable :: pf_cn_thresh(:)       ! surface frozen depth threshold (mm)
  real, allocatable :: pf_cn_exp(:)          ! exponent for exponential ramp (negative)

  ! ----------------------------------------------------------------------
  ! Physical constants
  ! ----------------------------------------------------------------------
  real, parameter :: PF_LF         = 334000.0
  real, parameter :: PF_RHO_ICE    =    917.0
  real, parameter :: PF_RHO_W      =   1000.0
  real, parameter :: PF_T_MELT     =      0.0
  real, parameter :: PF_DT         =      1.0
  real, parameter :: PF_SECS       =  86400.0

  real, parameter :: PF_CV_MINERAL =  2.00e6     !! J m-3 K-1 per unit solid volume
  real, parameter :: PF_CV_WATER   =  4.18e6     !! J m-3 K-1 per unit liquid volume
  real, parameter :: PF_CV_ICE     =  1.93e6     !! J m-3 K-1 per unit ICE volume
  !! v6.0: ice heat capacity per unit WATER-EQUIVALENT volume.  Water and ice
  !! are both stored as water-equivalent depth (mm); 1 m3 of water freezes to
  !! rho_w/rho_ice = 1.09 m3 of ice, so per water-equivalent volume
  !! C_ice,w = C_ice * rho_w / rho_ice  (= rho_w * c_ice ~ 2.10e6).
  real, parameter :: PF_CV_ICE_W   =  PF_CV_ICE * PF_RHO_W / PF_RHO_ICE

  integer, parameter :: PF_NBED      = 4
  real,    parameter :: PF_BED_BOT   = 20000.0
  real,    parameter :: PF_LAMBDA_BED = 2.7
  real,    parameter :: PF_CV_BED     = 2.0e6

  ! CN boost defaults
  real,    parameter :: PF_CN_BOOST_DEF      = 0.15
  real,    parameter :: PF_CN_THRESH_DEF     = 100.0      ! mm (top 10 cm)
  real,    parameter :: PF_CN_EXP_DEF        = -3.0       ! exponential rate

  !! =====================================================================
  !! v6.0: SINGLE soil-freezing characteristic (SFCC).
  !!   f(T) = 1                          , T >= PF_T_FREEZE
  !!   f(T) = exp((T - PF_T_FREEZE)/PF_T_SCALE), T <  PF_T_FREEZE
  !! f is the liquid fraction of the FREEZABLE water (water above wilting
  !! point); wilting-point (adsorbed) water is the residual unfrozen water.
  !! The SAME f sets (a) the latent heat in the enthalpy, (b) the liquid/ice
  !! partition, (c) the frozen hydraulic conductivity, (d) the Stefan ice
  !! content.  This is what makes the phase change energy-conserving.
  !! Liquid fraction at PF_T_SCALE = 0.5 C:
  !!   -0.5 C -> 0.45   -1 C -> 0.17   -2 C -> 0.02   -3 C -> 0.003
  !! Physical range ~0.3-1.0 C (coarse to fine soils; Kurylyk & Watanabe
  !! 2013).  Should be constrained with site SFCC data where available.
  !! =====================================================================
  real, parameter :: PF_T_FREEZE      = -0.1
  real, parameter :: PF_T_SCALE       =  0.5

  !! =====================================================================
  !! v6.0: implicit enthalpy solver controls.
  !!   PF_THETA_T   : time weighting (1.0 = fully implicit, L-stable;
  !!                  0.5 = Crank-Nicolson).  Fully implicit is the default:
  !!                  with a daily step and the 10 mm SWAT+ surface layer the
  !!                  Fourier number is O(10^2-10^3), and Crank-Nicolson (not
  !!                  L-stable) gives a slowly decaying day-to-day oscillation
  !!                  of ~0.1-0.4 C in the surface layer after abrupt forcing
  !!                  changes (v6.0 test T6); near 0 C this flips the phase
  !!                  state, conductivity and ice partition of thin layers.
  !!                  The implicit solution is monotone.
  !!   PF_NSUB_MIN  : minimum number of sub-steps per day (1 = daily step).
  !!   PF_NSUB_MAX  : maximum number of sub-steps per day (adaptive halving
  !!                  when the nonlinear iteration does not converge).
  !!   PF_PICARD_MAX: maximum outer iterations (conductivity update) per sub-step.
  !!   PF_NEWTON_MAX: maximum damped-Newton iterations per outer iteration.
  !!   PF_PICARD_TOL: temperature convergence tolerance [C].
  !!   PF_EBAL_TOL  : per-cell enthalpy closure tolerance [J m-2].
  !! =====================================================================
  real,    parameter :: PF_THETA_T    = 1.0
  integer, parameter :: PF_NSUB_MIN   = 1     !! minimum sub-steps per day (accuracy control)
  integer, parameter :: PF_NSUB_MAX   = 256
  integer, parameter :: PF_PICARD_MAX = 100   !! outer (conductivity) iterations
  integer, parameter :: PF_NEWTON_MAX = 60    !! inner Newton iterations per outer step
  real,    parameter :: PF_PICARD_TOL = 1.0e-6
  real,    parameter :: PF_EBAL_TOL   = 1.0e-3

  !! =====================================================================
  !! v5.1: EXCESS ICE (segregated ice / ice lenses).
  !!
  !! Real permafrost ground-ice content EXCEEDS pore saturation — the soil
  !! HEAVES rather than ejecting water.  Capping ice at ul (pore volume)
  !! forced surplus water back out of the profile, and every route it was
  !! given (surface runoff / back-up / talik bypass) produced a pathology.
  !!
  !! PF_EXCESS_ICE is the maximum ice content as a multiple of pore volume:
  !!   1.0     = pore-saturated only (no excess ice) — the v5.0 behaviour
  !!   1.5-2.0 = typical for ice-rich permafrost with segregated ice
  !!
  !! Used by BOTH pf_ice_partition (the freeze/thaw ceiling) and
  !! swr_percmain (freeze-on-contact capacity).  They must agree.
  !! =====================================================================
  real, parameter :: PF_EXCESS_ICE    =  1.5

  !! =====================================================================
  !! v5.2.2: ICE IMPEDANCE exponent (Lundin 1990; Hansson et al. 2004).
  !!
  !!     k_frozen = k_unfrozen * 10^(-PF_IMPEDE_OMEGA * ice_saturation)
  !!
  !! It is ICE blocking the pores that stops flow, not temperature per se.
  !! Without this, the temperature curve alone leaves frozen ground at
  !! 26-100% of thawed conductivity — permafrost behaves as a SIEVE, water
  !! drains straight down, nothing backs up above the permafrost table, and
  !! no suprapermafrost lateral flow can be generated.
  !!
  !! Typical literature range: 4-8.  Higher = stronger blocking.
  !!   OMEGA = 6, ice_sat = 1.0  ->  K reduced by 1e-6  (true aquitard)
  !! =====================================================================
  real, parameter :: PF_IMPEDE_OMEGA  =  6.0

  !! v6.0: PF_T_SCALE_ICE (second freezing curve) and PF_ICE_SAT_FRAC
  !! (latent-heat multiplier) removed -- see PF_T_SCALE above.
  real, parameter :: PF_UWC_EXP       =  0.40
  !! v6.0.2: PF_LAT_EXP = 0 -> pf_lat_frac = 1: lateral flow from thawed layers is
  !! not scaled by (thaw depth / profile depth).  Frozen-ground control on lateral
  !! flow acts only through the temperature-dependent K_lat and the T >= 0 gate.
  real, parameter :: PF_LAT_EXP       =  0.0
  real, parameter :: PF_TALIK_FRAC    =  0.05

  real, parameter :: PF_DEEP_TAU_DAYS = 10950.0
  real, parameter :: PF_MEAN_TAU_DAYS =  365.0

  real,    parameter :: PF_FREEZE_RESET_T  = -2.0
  integer, parameter :: PF_FREEZE_RESET_N  = 14

  real, parameter :: PF_TDD_ONSET_MIN = 50.0

  real, parameter :: PF_AQU_THAW_MIN_DEF = 300.0
  real, parameter :: PF_AQU_THAW_MAX_DEF = 1500.0

  real,    allocatable :: pf_alt(:)
  !! v6.0.7: largest thaw depth of the previous and of the current season (mm);
  !! frozen layers above max(prev, curr) are seasonally frozen
  real,    allocatable :: pf_alt_prevmax(:), pf_alt_runmax(:)
  real,    allocatable :: pf_tdd(:)
  integer, allocatable :: pf_ptlyr(:)
  real,    allocatable :: pf_st(:,:)

  !! =====================================================================
  !! v5.0 (PF_V5_0_ICESTOR): frozen soil-water storage state.
  !! pf_ice_st(j,k) [mm H2O] — water removed from soil(j)%phys(k)%st and
  !! held as immobile ice while the layer is below the unfrozen-water
  !! ceiling, returned to st as the layer warms (pf_ice_partition in
  !! permafrost_heat.f90).  Soil layers 1..nl only — bedrock thermal
  !! nodes carry no hydrological water.
  !! INVARIANT: st + pf_ice_st is conserved across the phase change;
  !! only st is visible to the water router, ET, and plant uptake.
  !! =====================================================================
  real,    allocatable :: pf_ice_st(:,:)

  !! =====================================================================
  !! v6.0 (PF_V6_0_1_ENTHALPY): freezable water (st + pf_ice_st, mm) that was
  !! present at the last thermal solve.  The difference to the current
  !! value is the net water exchanged by the hydrology since then; its
  !! enthalpy (sensible + latent) is added to the layer before the next
  !! thermal solve, so that water entering frozen ground releases its
  !! latent heat when it freezes (incl. freeze-on-contact / segregated ice).
  !! =====================================================================
  real(pf_dp), allocatable :: pf_wfrz_prev(:,:)

  !! v6.0: double-precision copy of the thermal state (same indexing as
  !! pf_st).  The solver, the water-flux enthalpy step and the partition use
  !! it, so enthalpy is conserved across days without single-precision
  !! rounding of temperatures; pf_st is kept in step for all other readers.
  real(pf_dp), allocatable :: pf_tsol(:,:)

  !! v6.0 energy-balance diagnostics of the last daily solve, per HRU [J m-2]
  !!   pf_ebal_de   : change of column enthalpy by conduction
  !!   pf_ebal_flux : net conductive heat entering through top and bottom
  !!   pf_ebal_adv  : enthalpy carried in/out by net water exchange
  !!   pf_ebal_res  : closure residual = de - flux  (should be ~0)
  real(pf_dp), allocatable :: pf_ebal_de(:), pf_ebal_flux(:)
  real(pf_dp), allocatable :: pf_ebal_adv(:), pf_ebal_res(:)
  integer,     allocatable :: pf_nsub_used(:), pf_iter_used(:), pf_nonconv(:)

contains

  subroutine pf_parms_alloc(nhru, max_lyr)
    integer, intent(in) :: nhru, max_lyr
    allocate(pf_tmean_ann(nhru),  pf_stefan_fac(nhru))
    allocate(pf_alt_min(nhru),    pf_geo_grad(nhru))
    allocate(pf_flag(nhru))
    allocate(pf_talik_flag(nhru))
    allocate(pf_freeze_days(nhru))
    allocate(pf_tmean_running(nhru))
    allocate(pf_lambda_t(nhru),   pf_lambda_f(nhru))
    allocate(pf_lam_i(nhru))
    allocate(pf_ice_frac(nhru))
    allocate(pf_snow_lambda(nhru))
    allocate(pf_t_eff(nhru))
    allocate(pf_kres(nhru))
    allocate(pf_boundary_res(nhru))
    allocate(pf_snow_basal(nhru))
    allocate(pf_thaw_started(nhru))
    allocate(pf_aqu_thaw_min(nhru))
    allocate(pf_aqu_thaw_max(nhru))
    !! [CN‑IMPROVEMENT] allocate new CN arrays
    allocate(pf_cn_boost(nhru))
    allocate(pf_cn_thresh(nhru))
    allocate(pf_cn_exp(nhru))
    allocate(pf_alt(nhru),        pf_tdd(nhru))
    allocate(pf_alt_prevmax(nhru), pf_alt_runmax(nhru))
    allocate(pf_ptlyr(nhru))
    allocate(pf_st(nhru, 0:max_lyr+PF_NBED+1))
    !! v5.0: ice storage spans hydrological soil layers only (1..max_lyr)
    allocate(pf_ice_st(nhru, max_lyr))
    !! v6.0: water-flux enthalpy bookkeeping and energy diagnostics
    allocate(pf_wfrz_prev(nhru, max_lyr))
    allocate(pf_tsol(nhru, 0:max_lyr+PF_NBED+1))
    allocate(pf_ebal_de(nhru), pf_ebal_flux(nhru), pf_ebal_adv(nhru), pf_ebal_res(nhru))
    allocate(pf_nsub_used(nhru), pf_iter_used(nhru), pf_nonconv(nhru))

    pf_tmean_ann     = -3.0
    pf_stefan_fac    =  1.0
    pf_alt_min       =  100.0
    pf_geo_grad      =  0.025
    pf_flag          =  0
    pf_talik_flag    =  0
    pf_freeze_days   =  0
    pf_tmean_running = -3.0
    pf_lambda_t      =  1.5
    pf_lambda_f      =  2.2
    pf_lam_i         =  1.5
    !! v6.0: 0.0 sentinel = "not set" -> initial frozen-layer water is the
    !! SWAT+ initial soil water.  If set (calibration.cal), it is the initial
    !! volumetric freezable-water (ground-ice) content of initially frozen
    !! layers; see pf_heat_init.
    pf_ice_frac      =  0.0
    pf_snow_lambda   =  0.15
    pf_t_eff         =  0.0
    pf_kres          =  0.001
    pf_boundary_res  =  0.5
    pf_snow_basal    = -3.0
    pf_thaw_started  = .false.
    pf_aqu_thaw_min  =  PF_AQU_THAW_MIN_DEF
    pf_aqu_thaw_max  =  PF_AQU_THAW_MAX_DEF
    !! [CN‑IMPROVEMENT] initialise CN defaults
    pf_cn_boost      =  PF_CN_BOOST_DEF
    pf_cn_thresh     =  PF_CN_THRESH_DEF
    pf_cn_exp        =  PF_CN_EXP_DEF
    pf_alt           =  100.0
    pf_alt_prevmax   =  0.0
    pf_alt_runmax    =  0.0
    pf_tdd           =  0.0
    pf_ptlyr         =  1
    pf_st            = -3.0
    !! v6.0: the initial liquid/ice partition is set consistently with the
    !! initial temperature profile in pf_heat_init (no longer ice-free).
    pf_ice_st        =  0.0
    pf_wfrz_prev     =  0.0_pf_dp
    pf_tsol          = -3.0_pf_dp
    pf_ebal_de       =  0.0_pf_dp
    pf_ebal_flux     =  0.0_pf_dp
    pf_ebal_adv      =  0.0_pf_dp
    pf_ebal_res      =  0.0_pf_dp
    pf_nsub_used     =  0
    pf_iter_used     =  0
    pf_nonconv       =  0

    write(*,'(a)') ' [PF-V6.0] permafrost_parms_module allocated (ENTHALPY: energy-conserving phase change).'
  end subroutine pf_parms_alloc

  subroutine pf_lambda_from_texture(sand_frac, clay_frac, bd, Sr, &
                                    lambda_t, lambda_f)
    real, intent(in)  :: sand_frac, clay_frac, bd, Sr
    real, intent(out) :: lambda_t, lambda_f
    real :: por, Sr_clamped
    real :: lambda_s, lambda_sat_t, lambda_sat_f, lambda_dry
    real :: ke_t, ke_f, denom

    por = 1.0 - bd / 2.65
    por = max(0.05, min(0.70, por))
    lambda_s   = 7.7**sand_frac * 2.0**(1.0 - sand_frac)
    denom = 2700.0 - 947.0*bd
    if (abs(denom) < 1.0) denom = 1.0
    lambda_dry = (135.0*bd + 64.7) / denom
    lambda_sat_t = lambda_s**(1.0-por) * 0.594**por
    lambda_sat_f = lambda_s**(1.0-por) * 2.22**por

    Sr_clamped = max(0.05, min(1.0, Sr))
    if (sand_frac > 0.4) then
      ke_t = 0.7*log10(Sr_clamped) + 1.0
    else
      ke_t = log10(Sr_clamped) + 1.0
    end if
    ke_t = max(0.0, min(1.0, ke_t))
    ke_f = max(0.0, min(1.0, Sr_clamped))

    lambda_t = lambda_dry + ke_t * (lambda_sat_t - lambda_dry)
    lambda_f = lambda_dry + ke_f * (lambda_sat_f - lambda_dry)
    lambda_t = max(0.3, min(5.5, lambda_t))
    lambda_f = max(0.5, min(6.0, lambda_f))
  end subroutine pf_lambda_from_texture

end module permafrost_parms_module