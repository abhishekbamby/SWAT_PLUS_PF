!! =========================================================================
!!  permafrost_heat.f90  —  v6.0
!!  BUILD MARKER: PF_V6_0_ENTHALPY  (energy-conserving phase change)
!!
!!  v6.0 — physics corrections (response to ENVSOFT-D-26-02562 reviews)
!!
!!  [1] ENERGY CONSERVATION OF THE PHASE CHANGE (Reviewer 2; Reviewer 3, 4-5)
!!      OLD: latent heat added as a constant block theta_frz*L*rho/dT_f over
!!           a fixed 2 C window (theta_frz a calibrated number, independent
!!           of the water present), while the unfrozen water followed one
!!           exponential curve (T_scale = 2.0) and the ice partition a second
!!           one (T_scale = 0.5).  The latent heat released was therefore
!!           not L times the ice actually formed.
!!      NEW: the conserved variable is the volumetric ENTHALPY of each
!!           layer, built from ONE soil-freezing characteristic f(T) and the
!!           ACTUAL water present:
!!             E = C_s T + rho_w*w_wp*(c_w T + L)
!!                 + rho_w*W*[ f (c_w T + L) + (1-f) c_i T ]
!!           (per unit area; W freezable water, w_wp wilting-point water,
!!           both water-equivalent depths).  The liquid/ice partition,
!!           frozen conductivity and Stefan ice content use the same f.
!!  [2] CONSERVATIVE FINITE-VOLUME DISCRETISATION
!!      OLD: storage evaluated on half node spacings (not the layer
!!           thickness) and node conductivity used on both faces, so heat
!!           leaving a cell did not equal heat entering its neighbour.
!!      NEW: control volume = actual layer thickness; interface conductance
!!           = series combination of the two half-cells; fluxes telescope,
!!           so the column enthalpy changes only by the boundary fluxes.
!!  [3] NONLINEAR SOLVE WITH CLOSURE CHECK
!!      Implicit (theta-weighted, default fully implicit) enthalpy equation,
!!      chord (secant) Picard iteration on the storage term, adaptive
!!      sub-stepping when the iteration does not converge.  The daily
!!      enthalpy-closure residual is stored in pf_ebal_res.
!!  [4] LATENT HEAT CARRIED BY WATER FLUXES (Reviewer 3, 5)
!!      Net water exchanged by the hydrology since the last solve enters as
!!      liquid (at max(T,0) C) or leaves as liquid at the layer temperature,
!!      with its latent heat.  Water percolating into frozen ground (incl.
!!      freeze-on-contact / segregated ice) therefore warms it on freezing.
!!  [5] UNITS: soil%phys%wp is a volumetric FRACTION in SWAT+; v5.x added /
!!      subtracted it as millimetres.  Wilting-point water is now wp*thick.
!!  [6] VERTICAL vs LATERAL CONDUCTIVITY (Reviewer 3, comments 1 and 3)
!!      Conductivity is evaluated on a sub-layer reconstruction of the full
!!      (two-sided) temperature profile.  Vertical K = harmonic (series)
!!      mean, lateral K = arithmetic (parallel) mean.  Refrozen near-surface
!!      layers in autumn are restricted; the thawed part of a layer resting
!!      on the permafrost table still drains laterally.
!!
!!  Unchanged from v5.x: Goodrich snow boundary, TDD logic, deep-boundary
!!  relaxation, bottom-up thaw-depth scan and Stefan onset blend, CN adjustment.
!!
!!  Later versions:
!!    v6.0.2  aquifer recharge split only at the permafrost table; lateral
!!            flow not scaled by thaw depth (PF_LAT_EXP = 0, pf_lat_frac = 1).
!!    v6.0.3  aquifer discharge gate removed (pf_aqu_active_frac deleted in
!!            v6.0.4); the aquifer is standard SWAT+.
!!    v6.0.4  thaw-depth ghost node uses the actual bedrock grid; dead code
!!            and outdated comments removed.
!!    v6.0.5  frozen ground no longer receives water that SWAT+ routes by
!!            liquid storage only: saturation excess (swr_satexcess), lateral
!!            inflow (rls_routesoil) and frozen-to-frozen percolation
!!            (swr_percmain).  In v6.0.4 these filled the perennially frozen
!!            profile with ice.
!!    v6.0.7  saturation excess and lateral inflow may enter SEASONALLY frozen
!!            layers (above the largest thaw depth of the previous or current
!!            season), limited to their air-filled pore space; perennially
!!            frozen layers receive no water.  The v6.0.5 frozen-to-frozen
!!            percolation block is removed (it did not affect the ice sink).
!!    v6.0.6  output only: pf_alt_liq.txt, thaw depth including the thawed
!!            fraction of the first frozen layer (model results unchanged).
!! =========================================================================
module permafrost_heat
  use permafrost_parms_module
  use soil_module
  use hru_module
  use time_module, only : time
  implicit none

  !! double-precision physical constants used by the thermal solver
  real(pf_dp), parameter, private :: PFD_CW   = real(PF_CV_WATER,   pf_dp)          !! J m-3 K-1 (liquid)
  real(pf_dp), parameter, private :: PFD_CIW  = real(PF_CV_ICE_W,   pf_dp)          !! J m-3 K-1 (ice, per water-equiv. volume)
  real(pf_dp), parameter, private :: PFD_LV   = real(PF_RHO_W, pf_dp) * real(PF_LF, pf_dp)  !! J m-3 (latent heat per water volume)
  real(pf_dp), parameter, private :: PFD_CVM  = real(PF_CV_MINERAL, pf_dp)
  real(pf_dp), parameter, private :: PFD_CBED = real(PF_CV_BED,     pf_dp)
  real(pf_dp), parameter, private :: PFD_LBED = real(PF_LAMBDA_BED, pf_dp)
  real(pf_dp), parameter, private :: PFD_TF   = real(PF_T_FREEZE,   pf_dp)
  real(pf_dp), parameter, private :: PFD_TS   = real(PF_T_SCALE,    pf_dp)
  integer,     parameter, private :: PF_KSUB  = 16   !! sub-intervals per layer for conductivity

contains

  !! =====================================================================
  !! Soil-freezing characteristic: liquid fraction of the freezable water.
  !! =====================================================================
  pure real(pf_dp) function pf_sfcc_f(T)
    real(pf_dp), intent(in) :: T
    if (T >= PFD_TF) then
      pf_sfcc_f = 1.0_pf_dp
    else
      pf_sfcc_f = exp( max(-700.0_pf_dp, (T - PFD_TF) / PFD_TS) )
    end if
  end function pf_sfcc_f

  pure real(pf_dp) function pf_sfcc_dfdT(T)
    real(pf_dp), intent(in) :: T
    if (T >= PFD_TF) then
      pf_sfcc_dfdT = 0.0_pf_dp
    else
      pf_sfcc_dfdT = pf_sfcc_f(T) / PFD_TS
    end if
  end function pf_sfcc_dfdT

  !! =====================================================================
  !! Enthalpy of a soil layer per unit area [J m-2].
  !!   T    : temperature [C]
  !!   wmm  : freezable water (above wilting point), water-equivalent [mm]
  !!   wpmm : wilting-point (never frozen) water [mm]
  !!   cs   : heat capacity of the solid matrix per unit area [J m-2 K-1]
  !! Reference state: solids at 0 C, all water as ice at 0 C.
  !! =====================================================================
  pure real(pf_dp) function pf_e_soil(T, wmm, wpmm, cs)
    real(pf_dp), intent(in) :: T, wmm, wpmm, cs
    real(pf_dp) :: f, hl, hi
    f  = pf_sfcc_f(T)
    hl = PFD_CW * T + PFD_LV          !! J m-3 of liquid water
    hi = PFD_CIW * T                  !! J m-3 of (water-equivalent) ice
    pf_e_soil = cs * T + 1.0e-3_pf_dp * wpmm * hl &
              + 1.0e-3_pf_dp * wmm * ( f * hl + (1.0_pf_dp - f) * hi )
  end function pf_e_soil

  !! dE/dT (apparent heat capacity per unit area) [J m-2 K-1]
  pure real(pf_dp) function pf_c_soil(T, wmm, wpmm, cs)
    real(pf_dp), intent(in) :: T, wmm, wpmm, cs
    real(pf_dp) :: f, df
    f  = pf_sfcc_f(T)
    df = pf_sfcc_dfdT(T)
    pf_c_soil = cs + 1.0e-3_pf_dp * wpmm * PFD_CW &
              + 1.0e-3_pf_dp * wmm * ( f * PFD_CW + (1.0_pf_dp - f) * PFD_CIW &
                                     + df * (PFD_CW * T + PFD_LV - PFD_CIW * T) )
  end function pf_c_soil

  !! Bulk thermal conductivity: geometric blend of the thawed and frozen
  !! Johansen values weighted by the liquid fraction of the freezable water.
  pure real(pf_dp) function pf_lambda_soil(T, lt, lf)
    real(pf_dp), intent(in) :: T, lt, lf
    real(pf_dp) :: f
    f = pf_sfcc_f(T)
    pf_lambda_soil = lt**f * lf**(1.0_pf_dp - f)
  end function pf_lambda_soil

  !! Temperature that gives a target layer enthalpy (E is strictly monotone).
  real(pf_dp) function pf_t_from_e(etgt, wmm, wpmm, cs, tguess)
    real(pf_dp), intent(in) :: etgt, wmm, wpmm, cs, tguess
    real(pf_dp) :: lo, hi, t, tn, e, dedt
    integer :: it
    lo = -100.0_pf_dp
    hi =  100.0_pf_dp
    if (etgt <= pf_e_soil(lo, wmm, wpmm, cs)) then
      pf_t_from_e = lo
      return
    end if
    if (etgt >= pf_e_soil(hi, wmm, wpmm, cs)) then
      pf_t_from_e = hi
      return
    end if
    t = min(max(tguess, lo), hi)
    do it = 1, 200
      e = pf_e_soil(t, wmm, wpmm, cs) - etgt
      if (abs(e) <= 1.0e-6_pf_dp) exit
      if (e > 0.0_pf_dp) then
        hi = t
      else
        lo = t
      end if
      dedt = pf_c_soil(t, wmm, wpmm, cs)
      tn = t - e / dedt
      if (tn <= lo .or. tn >= hi) tn = 0.5_pf_dp * (lo + hi)
      if (abs(tn - t) < 1.0e-12_pf_dp) then
        t = tn
        exit
      end if
      t = tn
    end do
    pf_t_from_e = t
  end function pf_t_from_e

  !! =====================================================================
  !! Thermal grid: soil layers 1..nl (actual SWAT+ layers) + PF_NBED equal
  !! bedrock cells down to zbot.  dz = cell thickness [m], zc = cell centre
  !! [m].  The deep Dirichlet value pf_st(j,nl+PF_NBED+1) acts at z = zbot.
  !! =====================================================================
  subroutine pf_grid(j, nl, dz, zc, zbot)
    integer, intent(in) :: j, nl
    real(pf_dp), intent(out) :: dz(nl+PF_NBED), zc(nl+PF_NBED), zbot
    integer :: k
    real(pf_dp) :: dtop, dbot, sbot, bdz
    dtop = 0.0_pf_dp
    do k = 1, nl
      dbot = real(soil(j)%phys(k)%d, pf_dp)
      if (dbot < dtop + 1.0_pf_dp) dbot = dtop + 1.0_pf_dp     !! guard: >= 1 mm
      dz(k) = (dbot - dtop) * 1.0e-3_pf_dp
      zc(k) = 0.5_pf_dp * (dtop + dbot) * 1.0e-3_pf_dp
      dtop  = dbot
    end do
    sbot = dtop * 1.0e-3_pf_dp
    zbot = max(real(PF_BED_BOT, pf_dp) * 1.0e-3_pf_dp, sbot + real(PF_NBED, pf_dp))
    bdz  = (zbot - sbot) / real(PF_NBED, pf_dp)
    do k = 1, PF_NBED
      dz(nl+k) = bdz
      zc(nl+k) = sbot + (real(k, pf_dp) - 0.5_pf_dp) * bdz
    end do
  end subroutine pf_grid

  !! Water state of soil layer k (all water-equivalent depths, mm) and the
  !! solid heat capacity per unit area.
  subroutine pf_layer_water(j, k, dzk, wmm, wpmm, cs)
    integer, intent(in) :: j, k
    real(pf_dp), intent(in)  :: dzk
    real(pf_dp), intent(out) :: wmm, wpmm, cs
    real(pf_dp) :: por
    wmm  = max(0.0_pf_dp, real(soil(j)%phys(k)%st, pf_dp) + real(pf_ice_st(j,k), pf_dp))
    !! soil%phys%wp is a volumetric FRACTION in SWAT+ (wpmm = wp*thick)
    wpmm = max(0.0_pf_dp, real(soil(j)%phys(k)%wp, pf_dp)) * dzk * 1000.0_pf_dp
    por  = real(soil(j)%phys(k)%por, pf_dp)
    if (por <= 0.0_pf_dp .or. por >= 1.0_pf_dp) por = 1.0_pf_dp - real(soil(j)%phys(k)%bd, pf_dp) / 2.65_pf_dp
    por  = max(0.0_pf_dp, min(0.95_pf_dp, por))
    cs   = (1.0_pf_dp - por) * PFD_CVM * dzk
  end subroutine pf_layer_water

  !! -----------------------------------------------------------------------
  !! v6.0.1: amount (mm) of an inflow of liquid water xin (mm, arriving at
  !! 0 C, the advective-inflow enthalpy used by pf_heat_daily) that freezes
  !! on contact with layer k of HRU j.  The inflow is mixed into the layer at
  !! constant enthalpy (E' = E + xin*rho*L, W' = W + xin), the equilibrium
  !! temperature T' = T(E', W') is found with the model's own enthalpy
  !! function, and the ice formed is W'(1-f(T')) - W(1-f(T)), bounded to
  !! [0, xin].  This is exactly what the next pf_ice_partition will
  !! diagnose, so water frozen here is not melted back the next day.
  !! -----------------------------------------------------------------------
  real function pf_contact_freeze(j, k, xin)
    integer, intent(in) :: j, k
    real,    intent(in) :: xin
    integer :: nl
    real(pf_dp) :: dz(soil(j)%nly+PF_NBED), zc(soil(j)%nly+PF_NBED), zbot
    real(pf_dp) :: wmm, wpmm, cs, t0, e1, t1, x, ice0, ice1
    pf_contact_freeze = 0.0
    if (xin <= 0.0) return
    nl = soil(j)%nly
    call pf_grid(j, nl, dz, zc, zbot)
    call pf_layer_water(j, k, dz(k), wmm, wpmm, cs)
    t0 = pf_tsol(j, k)
    if (t0 >= 0.0_pf_dp) return
    x    = real(xin, pf_dp)
    ice0 = wmm * (1.0_pf_dp - pf_sfcc_f(t0))
    e1   = pf_e_soil(t0, wmm, wpmm, cs) + 1.0e-3_pf_dp * x * PFD_LV
    t1   = pf_t_from_e(e1, wmm + x, wpmm, cs, t0)
    ice1 = (wmm + x) * (1.0_pf_dp - pf_sfcc_f(t1))
    pf_contact_freeze = real(max(0.0_pf_dp, min(x, ice1 - ice0)))
  end function pf_contact_freeze

  !! Interface conductances [W m-2 K-1]: g(0) surface->cell 1, g(k) between
  !! cells k and k+1 (series of the two half cells), g(nz) cell nz -> zbot.
  subroutine pf_conductances(nz, dz, lam, g)
    integer, intent(in) :: nz
    real(pf_dp), intent(in)  :: dz(nz), lam(nz)
    real(pf_dp), intent(out) :: g(0:nz)
    integer :: k
    g(0) = lam(1) / (0.5_pf_dp * dz(1))
    do k = 1, nz - 1
      g(k) = 1.0_pf_dp / (0.5_pf_dp * dz(k) / lam(k) + 0.5_pf_dp * dz(k+1) / lam(k+1))
    end do
    g(nz) = lam(nz) / (0.5_pf_dp * dz(nz))
  end subroutine pf_conductances

  !! Thomas algorithm for a(k) x(k-1) + b(k) x(k) + c(k) x(k+1) = r(k)
  subroutine pf_thomas(n, a, b, c, r, x)
    integer, intent(in) :: n
    real(pf_dp), intent(in)  :: a(n), b(n), c(n), r(n)
    real(pf_dp), intent(out) :: x(n)
    real(pf_dp) :: cp(n), rp(n), m
    integer :: k
    cp(1) = c(1) / b(1)
    rp(1) = r(1) / b(1)
    do k = 2, n
      m     = b(k) - a(k) * cp(k-1)
      cp(k) = c(k) / m
      rp(k) = (r(k) - a(k) * rp(k-1)) / m
    end do
    x(n) = rp(n)
    do k = n - 1, 1, -1
      x(k) = rp(k) - cp(k) * x(k+1)
    end do
  end subroutine pf_thomas

  subroutine pf_heat_init(nhru, max_lyr)
    integer, intent(in) :: nhru, max_lyr
    integer :: j, il, nl, nz, n_talik
    real    :: tmean, sand_f, clay_f, bd_avg, lt, lf, Sr_init
    real(pf_dp) :: dz(max_lyr+PF_NBED), zc(max_lyr+PF_NBED), zbot
    real(pf_dp) :: t0, wmm, wpmm, cs, f, liq, ice, ul
    write(*,'(a)') ' [PF-V6.0] pf_heat_init starting.'
    n_talik = 0
    do j = 1, nhru
      pf_thaw_started(j) = .false.
      if (pf_flag(j) /= 1) cycle
      nl = soil(j)%nly
      nz = nl + PF_NBED
      call pf_grid(j, nl, dz(1:nz), zc(1:nz), zbot)

      !! ---- initial temperature profile (MAAT + geothermal gradient) -------
      if (pf_talik_flag(j) == 1) then
        n_talik = n_talik + 1
        t0 = 0.5_pf_dp
      else
        tmean = pf_tmean_ann(j)
        if (tmean >= 0.0) tmean = -1.5
        pf_tmean_ann(j) = tmean
        t0 = real(tmean, pf_dp)
      end if
      pf_tsol(j, 0) = t0
      do il = 1, nz
        pf_tsol(j, il) = t0 + real(pf_geo_grad(j), pf_dp) * zc(il)
      end do
      pf_tsol(j, nz+1) = t0 + real(pf_geo_grad(j), pf_dp) * zbot
      do il = 0, nz + 1
        pf_st(j, il) = real(pf_tsol(j, il))
      end do
      pf_tdd(j) = 0.0
      pf_freeze_days(j) = 0
      pf_tmean_running(j) = real(t0)

      !! ---- thermal conductivities from texture (unchanged) ----------------
      sand_f = 0.0; clay_f = 0.0; bd_avg = 0.0
      do il = 1, min(6, nl)
        sand_f = sand_f + soil(j)%phys(il)%sand / 100.0
        clay_f = clay_f + soil(j)%phys(il)%clay / 100.0
        bd_avg = bd_avg + soil(j)%phys(il)%bd
      end do
      sand_f = sand_f / min(6, nl)
      clay_f = clay_f / min(6, nl)
      bd_avg = bd_avg / min(6, nl)
      Sr_init = 0.6
      call pf_lambda_from_texture(sand_f, clay_f, bd_avg, Sr_init, lt, lf)
      if (pf_lambda_t(j) <= 0.0) pf_lambda_t(j) = lt
      if (pf_lambda_f(j) <= 0.0) pf_lambda_f(j) = lf
      pf_kres(j) = max(0.0001, min(0.05, pf_kres(j)))

      !! ---- v6.0: initial water/ice state consistent with the temperatures --
      !! Freezable water W (mm) is partitioned with the SAME freezing curve
      !! used by the enthalpy solver.  If pf_ice_frac is set it defines the
      !! initial freezable-water (ground-ice) content of initially frozen
      !! layers, bounded by the ground-ice capacity used by the hydrology.
      do il = 1, nl
        call pf_layer_water(j, il, dz(il), wmm, wpmm, cs)
        if (pf_talik_flag(j) /= 1 .and. pf_ice_frac(j) > 0.0 .and. &
            pf_tsol(j, il) < PFD_TF) then
          ul  = max(0.0_pf_dp, real(soil(j)%phys(il)%ul, pf_dp))
          wmm = real(pf_ice_frac(j), pf_dp) * dz(il) * 1000.0_pf_dp
          wmm = min(wmm, real(PF_EXCESS_ICE, pf_dp) * ul)
        end if
        f   = pf_sfcc_f(pf_tsol(j, il))
        liq = wmm * f
        if (wmm >= 1.0e-6_pf_dp) then
          liq = max(liq, 1.0e-6_pf_dp)
        else
          liq = wmm
        end if
        ice = wmm - liq
        soil(j)%phys(il)%st = real(liq)
        pf_ice_st(j, il)    = real(ice)
        !! store with the same expression the daily solve uses
        call pf_layer_water(j, il, dz(il), wmm, wpmm, cs)
        pf_wfrz_prev(j, il) = wmm
      end do
      soil(j)%sw = 0.
      do il = 1, nl
        soil(j)%sw = soil(j)%sw + soil(j)%phys(il)%st
      end do

      if (pf_talik_flag(j) == 1) then
        pf_alt(j)   = real(soil(j)%phys(nl)%d)
        pf_ptlyr(j) = nl
      else
        call pf_alt_update(j, nl)
      end if
      call pf_st_writeback(j, nl)
    end do
    write(*,'(a,i0,a)') ' [PF-V6.0] pf_heat_init complete. Talik HRUs: ', n_talik, '.'
  end subroutine pf_heat_init

  subroutine pf_heat_daily(j, nl, t_surf, sno_mm)
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
    integer, intent(in) :: j, nl
    real,    intent(in) :: t_surf, sno_mm
    integer :: nz, k, isub, nsub, it, it_used, itn, ls
    logical :: conv, ok_day
    real    :: t_eff_surf, R_snow, lambda_snow, boundary_res, tdd_increment
    real    :: alpha_mean, alpha_bc, target_deep
    real(pf_dp) :: t_st0_dp
    real(pf_dp) :: dz(nl+PF_NBED), zc(nl+PF_NBED), zbot
    real(pf_dp) :: wmm(nl), wpmm(nl), csa(nl), wprev
    real(pf_dp) :: t_day0(nl+PF_NBED), told(nl+PF_NBED), tit(nl+PF_NBED), tnew(nl+PF_NBED)
    real(pf_dp) :: eold(nl+PF_NBED), cap(nl+PF_NBED), lam(nl+PF_NBED)
    real(pf_dp) :: gold(0:nl+PF_NBED), gnew(0:nl+PF_NBED), qold(0:nl+PF_NBED)
    real(pf_dp) :: a(nl+PF_NBED), b(nl+PF_NBED), c(nl+PF_NBED), r(nl+PF_NBED)
    real(pf_dp) :: lt, lf, th, dts, ts_a, ts_b, tdeep, dmax, rmax
    real(pf_dp) :: dw, tw, etgt, de_sub, fl_sub, de_day, fl_day, adv_day, res_day
    real(pf_dp) :: rres(nl+PF_NBED), rtry(nl+PF_NBED), dlt(nl+PF_NBED), ttry(nl+PF_NBED)
    real(pf_dp) :: rnorm, rn_try, alpha

    !! =================================================================
    !! 1. Upper boundary: Goodrich (1982) snow resistance (unchanged)
    !! =================================================================
    lambda_snow = pf_snow_lambda(j)
    if (lambda_snow < 0.01) lambda_snow = 0.15
    boundary_res = pf_boundary_res(j)
    if (sno_mm > 5.0) then
      R_snow = (sno_mm / 1000.0) / lambda_snow
      t_eff_surf = t_surf           * (boundary_res / (R_snow + boundary_res)) + &
                   pf_snow_basal(j) * (R_snow        / (R_snow + boundary_res))
    else
      t_eff_surf = t_surf
    end if
    pf_t_eff(j) = t_eff_surf
    t_st0_dp      = pf_tsol(j, 0)
    pf_tsol(j, 0) = real(t_eff_surf, pf_dp)
    pf_st(j, 0)   = t_eff_surf

    !! =================================================================
    !! 2. Grid and water state
    !! =================================================================
    nz = nl + PF_NBED
    call pf_grid(j, nl, dz, zc, zbot)
    do k = 1, nl
      call pf_layer_water(j, k, dz(k), wmm(k), wpmm(k), csa(k))
    end do
    lt    = max(0.05_pf_dp, real(pf_lambda_t(j), pf_dp))
    lf    = max(0.05_pf_dp, real(pf_lambda_f(j), pf_dp))
    tdeep = pf_tsol(j, nz+1)
    th    = max(0.5_pf_dp, min(1.0_pf_dp, real(PF_THETA_T, pf_dp)))

    !! =================================================================
    !! 3. Enthalpy carried by the net water exchanged by the hydrology
    !!    since the last solve.  Added water enters as liquid at max(T,0)
    !!    (i.e. carrying latent heat into frozen ground); removed water
    !!    leaves as liquid at the layer temperature.  The new temperature
    !!    follows from the layer enthalpy at the new water content.
    !! =================================================================
    adv_day = 0.0_pf_dp
    do k = 1, nl
      wprev = real(pf_wfrz_prev(j, k), pf_dp)
      dw    = wmm(k) - wprev
      if (abs(dw) > 0.0_pf_dp) then
        tw = pf_tsol(j, k)
        if (dw > 0.0_pf_dp) tw = max(tw, 0.0_pf_dp)
        etgt = pf_e_soil(pf_tsol(j, k), wprev, wpmm(k), csa(k)) &
             + 1.0e-3_pf_dp * dw * (PFD_CW * tw + PFD_LV)
        adv_day = adv_day + 1.0e-3_pf_dp * dw * (PFD_CW * tw + PFD_LV)
        pf_tsol(j, k) = pf_t_from_e(etgt, wmm(k), wpmm(k), csa(k), pf_tsol(j, k))
        pf_st(j, k)   = real(pf_tsol(j, k))
      end if
    end do

    !! =================================================================
    !! 4. Implicit enthalpy solve (conservative finite volume)
    !!      [E_k(T^{n+1}) - E_k^n]/dt = th*(q_{k-1}-q_k)^{n+1} + (1-th)*(q_{k-1}-q_k)^n
    !!    q = downward conductive flux through cell faces.  The cell residual
    !!    R_k = E_k(T) - E_k^n - dt*[...] is driven to ~0 by damped Newton
    !!    iteration, so the storage change equals E(T^{n+1}) - E^n exactly
    !!    and the column enthalpy changes only by the boundary fluxes.
    !!    Sub-steps are halved adaptively if the iteration does not converge.
    !! =================================================================
    do k = 1, nz
      t_day0(k) = pf_tsol(j, k)
    end do
    nsub = max(1, PF_NSUB_MIN)
    do
      dts     = 86400.0_pf_dp / real(nsub, pf_dp)
      told    = t_day0
      ok_day  = .true.
      it_used = 0
      de_day  = 0.0_pf_dp
      fl_day  = 0.0_pf_dp
      res_day = 0.0_pf_dp
      do isub = 1, nsub
        ts_a = t_st0_dp + (real(t_eff_surf, pf_dp) - t_st0_dp) &
                          * real(isub - 1, pf_dp) / real(nsub, pf_dp)
        ts_b = t_st0_dp + (real(t_eff_surf, pf_dp) - t_st0_dp) &
                          * real(isub, pf_dp) / real(nsub, pf_dp)
        !! ---- old-level enthalpy, conductances and fluxes ----
        do k = 1, nz
          if (k <= nl) then
            eold(k) = pf_e_soil(told(k), wmm(k), wpmm(k), csa(k))
            lam(k)  = pf_lambda_soil(told(k), lt, lf)
          else
            eold(k) = PFD_CBED * dz(k) * told(k)
            lam(k)  = PFD_LBED
          end if
        end do
        call pf_conductances(nz, dz, lam, gold)
        qold(0) = gold(0) * (ts_a - told(1))
        do k = 1, nz - 1
          qold(k) = gold(k) * (told(k) - told(k+1))
        end do
        qold(nz) = gold(nz) * (told(nz) - tdeep)

        !! ---- outer loop: conductivities lagged at the current iterate;
        !!      inner loop: Newton on the cell enthalpy residuals with a
        !!      backtracking line search on ||R||.  For fixed conductances the
        !!      residual is the gradient of a strictly convex function
        !!      (E monotone in T, conduction matrix symmetric positive
        !!      definite), so the damped Newton iteration converges globally,
        !!      including across the kink of f(T) at the freezing point.
        tit  = told
        conv = .false.
        do it = 1, PF_PICARD_MAX
          do k = 1, nz
            if (k <= nl) then
              lam(k) = pf_lambda_soil(tit(k), lt, lf)
            else
              lam(k) = PFD_LBED
            end if
          end do
          call pf_conductances(nz, dz, lam, gnew)
          tnew = tit
          call pf_resid(tnew, rres, rnorm)
          do itn = 1, PF_NEWTON_MAX
            if (maxval(abs(rres)) < real(PF_EBAL_TOL, pf_dp)) exit
            do k = 1, nz
              if (k <= nl) then
                cap(k) = pf_c_soil(tnew(k), wmm(k), wpmm(k), csa(k))
              else
                cap(k) = PFD_CBED * dz(k)
              end if
              a(k) = 0.0_pf_dp
              c(k) = 0.0_pf_dp
              if (k > 1)  a(k) = -dts * th * gnew(k-1)
              if (k < nz) c(k) = -dts * th * gnew(k)
              b(k) = cap(k) + dts * th * (gnew(k-1) + gnew(k))
              r(k) = -rres(k)
            end do
            call pf_thomas(nz, a, b, c, r, dlt)
            if (any(ieee_is_nan(dlt))) exit
            alpha = 1.0_pf_dp
            do ls = 1, 50
              ttry = tnew + alpha * dlt
              call pf_resid(ttry, rtry, rn_try)
              if (rn_try <= (1.0_pf_dp - 1.0e-4_pf_dp * alpha) * rnorm) exit
              alpha = 0.5_pf_dp * alpha
            end do
            tnew  = ttry
            rres  = rtry
            rnorm = rn_try
          end do
          !! sanity: reject NaN / runaway values (forces sub-step refinement)
          if (any(ieee_is_nan(tnew)) .or. any(abs(tnew) > 150.0_pf_dp)) exit
          dmax = maxval(abs(tnew - tit))
          rmax = maxval(abs(rres))
          tit  = tnew
          if (dmax < real(PF_PICARD_TOL, pf_dp) .and. rmax < real(PF_EBAL_TOL, pf_dp)) then
            conv = .true.
            exit
          end if
        end do
        it_used = max(it_used, it)
        if (.not. conv) then
          ok_day = .false.
          exit
        end if

        !! ---- sub-step energy accounting (column sums) ----
        de_sub = 0.0_pf_dp
        do k = 1, nz
          if (k <= nl) then
            de_sub = de_sub + pf_e_soil(tnew(k), wmm(k), wpmm(k), csa(k)) - eold(k)
          else
            de_sub = de_sub + PFD_CBED * dz(k) * tnew(k) - eold(k)
          end if
        end do
        fl_sub = dts * ( th * ( gnew(0) * (ts_b - tnew(1)) - gnew(nz) * (tnew(nz) - tdeep) ) &
                       + (1.0_pf_dp - th) * ( qold(0) - qold(nz) ) )
        de_day  = de_day  + de_sub
        fl_day  = fl_day  + fl_sub
        res_day = res_day + (de_sub - fl_sub)
        told = tnew
      end do
      if (ok_day .or. nsub >= PF_NSUB_MAX) exit
      nsub = 2 * nsub
    end do

    if (ok_day) then
      do k = 1, nz
        pf_tsol(j, k) = told(k)
        pf_st(j, k)   = real(told(k))
      end do
    else
      !! Not converged even at PF_NSUB_MAX sub-steps: keep the start-of-day
      !! profile and flag it.  (Not expected; reported in pf_nonconv.)
      pf_nonconv(j) = pf_nonconv(j) + 1
      if (pf_nonconv(j) <= 5) write(*,'(a,i6,a,i5,a,i4)') &
        ' [PF-V6.0] WARNING: thermal solve did not converge, HRU=', j, &
        ' year=', time%yrc, ' day=', time%day
      de_day  = 0.0_pf_dp
      fl_day  = 0.0_pf_dp
      res_day = 0.0_pf_dp
    end if
    pf_ebal_de(j)   = de_day
    pf_ebal_flux(j) = fl_day
    pf_ebal_adv(j)  = adv_day
    pf_ebal_res(j)  = res_day
    pf_nsub_used(j) = nsub
    pf_iter_used(j) = it_used

    !! freezable water seen by this solve (for tomorrow's water-flux
    !! enthalpy); refreshed again after the partition in pf_ice_partition.
    do k = 1, nl
      pf_wfrz_prev(j, k) = wmm(k)
    end do

    !! =================================================================
    !! 5. TDD, freeze-day counter, running mean, deep boundary (unchanged)
    !! =================================================================
    tdd_increment = max(0.0, t_surf)
    pf_tdd(j) = pf_tdd(j) + tdd_increment
    if (t_eff_surf < PF_FREEZE_RESET_T) then
      pf_freeze_days(j) = pf_freeze_days(j) + 1
    else
      pf_freeze_days(j) = 0
    end if
    alpha_mean = 1.0 / PF_MEAN_TAU_DAYS
    pf_tmean_running(j) = pf_tmean_running(j) + alpha_mean * &
                          (t_eff_surf - pf_tmean_running(j))
    target_deep = pf_tmean_ann(j) + pf_geo_grad(j) * real(zbot)
    if (pf_flag(j) == 1) target_deep = min(target_deep, PF_T_FREEZE)
    alpha_bc = 1.0 / PF_DEEP_TAU_DAYS
    pf_tsol(j, nz+1) = pf_tsol(j, nz+1) + real(alpha_bc, pf_dp) * &
                       (real(target_deep, pf_dp) - pf_tsol(j, nz+1))
    pf_st(j, nz+1)   = real(pf_tsol(j, nz+1))

  contains

    !! Cell enthalpy residuals of the implicit balance [J m-2] for trial
    !! temperatures tt, with the conductances gnew of the current outer
    !! iterate; rn = Euclidean norm.  Interior face fluxes are evaluated once
    !! per face, so sum(rr) = column storage change - boundary heat input.
    subroutine pf_resid(tt, rr, rn)
      real(pf_dp), intent(in)  :: tt(:)
      real(pf_dp), intent(out) :: rr(:), rn
      integer :: kk
      real(pf_dp) :: qu, qd, ee
      do kk = 1, nz
        if (kk == 1) then
          qu = gnew(0) * (ts_b - tt(1))
        else
          qu = gnew(kk-1) * (tt(kk-1) - tt(kk))
        end if
        if (kk == nz) then
          qd = gnew(nz) * (tt(nz) - tdeep)
        else
          qd = gnew(kk) * (tt(kk) - tt(kk+1))
        end if
        if (kk <= nl) then
          ee = pf_e_soil(tt(kk), wmm(kk), wpmm(kk), csa(kk))
        else
          ee = PFD_CBED * dz(kk) * tt(kk)
        end if
        rr(kk) = ee - eold(kk) &
               - dts * ( th * (qu - qd) + (1.0_pf_dp - th) * (qold(kk-1) - qold(kk)) )
      end do
      rn = sqrt(sum(rr(1:nz)**2))
    end subroutine pf_resid

  end subroutine pf_heat_daily

  subroutine pf_tdd_reset(j)
    integer, intent(in) :: j
    pf_tdd(j) = 0.0
    pf_freeze_days(j) = 0
    !! v4.6: also clear the seasonal thaw flag so the next thaw
    !! triggers the Stefan/profile blend.  Safe because this routine
    !! is now only called from hru_control after a sustained refreeze
    !! (PF_FREEZE_RESET_N days) or on Jan 1.
    pf_thaw_started(j) = .false.
  end subroutine pf_tdd_reset

  subroutine pf_st_writeback(j, nl)
    integer, intent(in) :: j, nl
    integer :: k
    real    :: t_val
    do k = 1, nl
      t_val = pf_st(j, k)
      if (t_val /= t_val) cycle
      if (abs(t_val) > 1.0e6) cycle
      if (t_val > -50.0 .and. t_val < 70.0) then
        soil(j)%phys(k)%tmp = max(0.01, t_val)
      end if
    end do
  end subroutine pf_st_writeback

  !! =====================================================================
  !! v6.0 — pf_ice_partition
  !! ---------------------------------------------------------------------
  !! Liquid/ice partition of the freezable water W = st + pf_ice_st of each
  !! soil layer, DIAGNOSED from today's solved temperature with the SAME
  !! soil-freezing characteristic f(T) that defines the enthalpy:
  !!     st = f(T) * W ,   pf_ice_st = (1 - f(T)) * W
  !! Because the enthalpy E(T; W) already contains f(T), the latent heat
  !! used by the thermal solve is exactly L times the ice set here, i.e.
  !! energy and mass are closed together.  W is conserved exactly (the
  !! partition only redistributes it).  Wilting-point water is never frozen
  !! and is not part of st (SWAT+ convention).  The same rule applies to
  !! talik HRUs (a talik is an outcome of the thermal state; near-surface
  !! seasonal frost in a talik HRU is therefore represented).
  !! The v5.x field-capacity cap on frozen-layer liquid was removed: it moved
  !! liquid water into the ice store without the corresponding latent heat.
  !! Lateral flow from frozen layers remains switched off in swr_percmain.
  !! MUST be called after pf_heat_daily/pf_st_writeback and BEFORE
  !! swr_percmain on the same day (hru_control ordering).
  !! =====================================================================
  subroutine pf_ice_partition(j, nl)
    integer, intent(in) :: j, nl
    integer :: k
    real    :: w_r, ice_r
    real(pf_dp) :: f, wmm, wpmm, cs
    real(pf_dp) :: dz(nl+PF_NBED), zc(nl+PF_NBED), zbot

    if (pf_flag(j) /= 1) return

    call pf_grid(j, nl, dz, zc, zbot)
    do k = 1, nl
      w_r = max(0.0, soil(j)%phys(k)%st + pf_ice_st(j, k))
      f   = pf_sfcc_f(pf_tsol(j, k))     !! same (double) temperature as the solve
      ice_r = real( real(w_r, pf_dp) * (1.0_pf_dp - f) )
      !! keep SWAT+ liquid storage strictly positive (taken from the ice,
      !! never created) and avoid denormal ice remnants
      if (w_r >= 1.0e-6) then
        ice_r = min(ice_r, w_r - 1.0e-6)
      else
        ice_r = 0.0
      end if
      if (ice_r < 1.0e-9) ice_r = 0.0
      pf_ice_st(j, k)    = ice_r
      soil(j)%phys(k)%st = w_r - ice_r
      !! freezable water after the partition, same expression as the solver
      call pf_layer_water(j, k, dz(k), wmm, wpmm, cs)
      pf_wfrz_prev(j, k) = wmm
    end do
  end subroutine pf_ice_partition

  subroutine pf_alt_update(j, nl)
    integer, intent(in) :: j, nl
    integer :: il, il_thaw
    integer :: nl6
    real    :: alt_stefan, alt_profile, theta_ice, alt_final
    real    :: z_c(0:nl+1), dz_m, dT_c, z_zero_m
    real    :: dtop_mm, thick_mm

    !! Talik HRU: entire profile is "thawed" by definition.
    if (pf_talik_flag(j) == 1) then
        pf_alt(j) = real(soil(j)%phys(nl)%d)
        pf_ptlyr(j) = nl
        return
    end if

    !! ------------------------------------------------------------------
    !! Representative ice content (Stefan denominator)
    !! v6.0: freezable water actually held in the upper layers, frozen with
    !! the same soil-freezing characteristic as the enthalpy solver
    !! (v5.x used a saturated-pore estimate from a different curve).
    !! ------------------------------------------------------------------
    nl6 = min(6, nl)
    theta_ice = 0.0
    dtop_mm   = 0.0
    do il = 1, nl6
        thick_mm  = max(1.0, soil(j)%phys(il)%d - dtop_mm)
        dtop_mm   = soil(j)%phys(il)%d
        theta_ice = theta_ice + (soil(j)%phys(il)%st + pf_ice_st(j, il)) / thick_mm &
                    * real(1.0_pf_dp - pf_sfcc_f(-5.0_pf_dp))
    end do
    theta_ice = theta_ice / real(nl6)
    theta_ice = max(0.01, min(0.60, theta_ice))

    !! ------------------------------------------------------------------
    !! Stefan estimate (used only for first-thaw blending each season)
    !! ------------------------------------------------------------------
    if (pf_tdd(j) > 0.0) then
        alt_stefan = sqrt(2.0 * pf_lambda_t(j) * pf_tdd(j) * 86400.0 / &
                          (PF_RHO_W * PF_LF * theta_ice))
        alt_stefan = alt_stefan * 1000.0
        alt_stefan = pf_stefan_fac(j) * alt_stefan
    else
        alt_stefan = pf_alt_min(j)
    end if

    !! ------------------------------------------------------------------
    !! Depth grid: layer centres (metres) + ghost node below profile
    !! ------------------------------------------------------------------
    z_c(0) = 0.0
    do il = 1, nl
        if (il == 1) then
            z_c(il) = soil(j)%phys(1)%d / 2000.0
        else
            z_c(il) = (soil(j)%phys(il-1)%d + soil(j)%phys(il)%d) / 2000.0
        end if
    end do
    !! v4.9: node nl+1 is now the first BEDROCK thermal node centre (decoupled
    !! grid), not the old soil-bottom ghost.  ALT is still clamped to the soil
    !! profile depth below, so hydrological ALT cannot exceed the soil column.
    !! v6.0.4: centre of the first bedrock cell of the thermal grid (pf_grid:
    !! zbot = max(PF_BED_BOT, profile base + PF_NBED m), PF_NBED equal cells)
    z_c(nl+1) = soil(j)%phys(nl)%d / 1000.0 &
              + 0.5 * (max(PF_BED_BOT/1000.0, soil(j)%phys(nl)%d/1000.0 + real(PF_NBED)) &
                       - soil(j)%phys(nl)%d/1000.0) / real(PF_NBED)

    !! ==================================================================
    !! v4.6 FIX 1 — Find DEEPEST thawed layer (scan from the bottom up)
    !! ------------------------------------------------------------------
    !! Previous v4.5 logic scanned downward and exited at the first
    !! frozen layer.  That made ALT collapse to pf_alt_min every time
    !! the surface flickered below 0 in autumn, even though layers
    !! 2..N were still warm.  Result: noisy ALT plateau bouncing
    !! between ~0 and ~1000 mm through Sep-Oct.
    !!
    !! Non-talik permafrost columns always have a frozen deep boundary,
    !! so the deepest thawed layer unambiguously marks the active layer
    !! base — surface re-freeze above it is harmless.
    !! ==================================================================
    il_thaw = 0
    do il = nl, 1, -1
        if (pf_st(j, il) >= PF_T_MELT) then
            il_thaw = il
            exit
        end if
    end do

    !! ------------------------------------------------------------------
    !! Linear interpolation between il_thaw (T>=0) and il_thaw+1 (T<0)
    !! to locate the 0 °C isotherm in metres, then convert to mm.
    !! ------------------------------------------------------------------
    alt_profile = 0.0
    if (il_thaw == 0) then
        alt_profile = 0.0
    else if (il_thaw == nl) then
        !! Thaw extends through the deepest layer — check ghost node
        if (pf_st(j, nl+1) < PF_T_MELT) then
            dz_m = z_c(nl+1) - z_c(nl)
            dT_c = pf_st(j,nl) - pf_st(j,nl+1)
            if (dT_c > 1.0e-6) then
                z_zero_m = z_c(nl) + dz_m * pf_st(j,nl) / dT_c
                alt_profile = min(z_zero_m * 1000.0, real(soil(j)%phys(nl)%d))
            else
                alt_profile = soil(j)%phys(nl)%d
            end if
        else
            alt_profile = soil(j)%phys(nl)%d
        end if
    else
        dz_m = z_c(il_thaw+1) - z_c(il_thaw)
        dT_c = pf_st(j,il_thaw) - pf_st(j,il_thaw+1)
        if (dT_c > 1.0e-6) then
            z_zero_m = z_c(il_thaw) + dz_m * pf_st(j,il_thaw) / dT_c
            alt_profile = z_zero_m * 1000.0
        else
            alt_profile = soil(j)%phys(il_thaw)%d
        end if
    end if

    !! ==================================================================
    !! v4.6 FIX 2 — do NOT call pf_tdd_reset inside this routine
    !! ------------------------------------------------------------------
    !! TDD reset is now driven exclusively by hru_control:
    !!     (a) Jan-1 calendar reset, or
    !!     (b) pf_freeze_days >= PF_FREEZE_RESET_N (14 cold days).
    !! Resetting TDD whenever alt_profile happens to hit 0 (which can
    !! occur on a single warm-to-cold autumn day) was the cause of TDD
    !! being wiped prematurely.  Just clear the thaw flag — it'll be
    !! re-armed naturally when alt_profile climbs back above 0 next
    !! thaw season after a real refreeze.
    !! ==================================================================
    if (alt_profile <= 0.0) then
        alt_final = pf_alt_min(j)
        !! No pf_tdd_reset here.  See v4.6 FIX 2 note above.
    else
        if (.not. pf_thaw_started(j)) then
            !! FIX B (v4.8a): guard the first-thaw blend with a minimum
            !! TDD threshold before arming pf_thaw_started.
            !!
            !! Problem: now that TDD accumulates from air temperature
            !! (FIX A), a single mild winter day (e.g. +1 °C) increments
            !! TDD slightly and alt_profile can briefly exceed zero.  This
            !! triggered the blend prematurely, setting pf_thaw_started=T
            !! on a winter day, then resetting it 14 days later via
            !! pf_tdd_reset — producing repeated spurious ALT spikes and
            !! noisy phase-change layer oscillations through winter.
            !!
            !! Fix: only arm pf_thaw_started once TDD >= PF_TDD_ONSET_MIN
            !! (default 20 °C·day).  This filters out brief mild spells
            !! while still capturing the genuine thaw onset.  The blend
            !! still fires exactly once per thaw season on the first day
            !! TDD crosses the threshold — behaviour is otherwise identical
            !! to before.
            if (pf_tdd(j) >= PF_TDD_ONSET_MIN) then
                !! First genuine thaw of the year: blend profile and Stefan
                !! to avoid a jump from the winter floor.
                alt_final = 0.7 * alt_profile + 0.3 * alt_stefan
                pf_thaw_started(j) = .true.
            else
                !! TDD not yet at onset threshold — hold at winter floor.
                alt_final = pf_alt_min(j)
            end if
        else
            alt_final = alt_profile
        end if
    end if

    !! Clamp to physical limits
    alt_final = max(alt_final, pf_alt_min(j))
    alt_final = min(alt_final, real(soil(j)%phys(nl)%d))
    pf_alt(j) = alt_final

    !! v6.0.7: seasonal maximum thaw depth.  The season is closed on 1 January
    !! (the active layer is refrozen by then at Fuglebekken).
    if (time%day == 1) then
        pf_alt_prevmax(j) = pf_alt_runmax(j)
        pf_alt_runmax(j)  = 0.0
    end if
    pf_alt_runmax(j) = max(pf_alt_runmax(j), pf_alt(j))

    !! Layer index containing ALT (first layer whose bottom >= ALT)
    pf_ptlyr(j) = nl
    do il = 1, nl
        if (soil(j)%phys(il)%d >= pf_alt(j)) then
            pf_ptlyr(j) = il
            exit
        end if
    end do

    !! (v4.6: the former pin of the first frozen node to the freezing point
    !! was removed; latent heat is handled by the enthalpy solver.)
  end subroutine pf_alt_update

  !! =====================================================================
  !! v6.0 — frozen-soil hydraulic conductivity at temperature T [same units
  !! as k_full].  Same structure as Eq. 12 of the manuscript, but the liquid
  !! fraction and the ice saturation now come from the single freezing
  !! curve and the actual water content:
  !!   f      = liquid fraction of freezable water at T
  !!   S_ice  = W (1-f) / ul   (ice relative to saturable pore water)
  !!   K(T)   = max( K_full k_res 1e-3 , K_full max(k_res, f) 10^(-Omega S_ice) )
  !! K is continuous in T (K = K_full at and above the freezing point).
  !! =====================================================================
  pure real(pf_dp) function pf_k_of_T(T, kfull, wmm, ulmm, kres)
    real(pf_dp), intent(in) :: T, kfull, wmm, ulmm, kres
    real(pf_dp) :: f, sice, kk
    f = pf_sfcc_f(T)
    if (f >= 1.0_pf_dp) then
      pf_k_of_T = kfull
      return
    end if
    sice = wmm * (1.0_pf_dp - f) / max(ulmm, 1.0e-6_pf_dp)
    sice = max(0.0_pf_dp, min(1.0_pf_dp, sice))
    kk   = kfull * max(kres, f) * 10.0_pf_dp**( -real(PF_IMPEDE_OMEGA, pf_dp) * sice )
    pf_k_of_T = max(kfull * kres * 1.0e-3_pf_dp, kk)
  end function pf_k_of_T

  !! =====================================================================
  !! v6.0 — pf_layer_k : vertical and lateral effective conductivity of
  !! soil layer il (Reviewer 3, comments 1 and 3).
  !! ---------------------------------------------------------------------
  !! The temperature profile is reconstructed piecewise-linearly through the
  !! surface value (z = 0), all soil-layer centres and the first bedrock
  !! centre, so that BOTH thaw fronts are resolved (autumn: frozen cap over
  !! a thawed core over permafrost).  The layer is split into PF_KSUB equal
  !! sub-intervals with K(T) evaluated at each mid-point:
  !!   k_vert = harmonic mean  (sub-layers in SERIES   -> percolation)
  !!   k_lat  = arithmetic mean (sub-layers in PARALLEL -> lateral flow)
  !! A refrozen near-surface layer is therefore restricted even though it
  !! lies above the deeper thaw front, and a layer straddling the permafrost
  !! table drains vertically through its frozen part only at the frozen
  !! rate, while its thawed part still conducts lateral flow.
  !! =====================================================================
  subroutine pf_layer_k(j, il, k_full, k_vert, k_lat)
    integer, intent(in)  :: j, il
    real,    intent(in)  :: k_full
    real,    intent(out) :: k_vert, k_lat
    integer :: nl, i, p
    real(pf_dp) :: dz(soil(j)%nly+PF_NBED), zc(soil(j)%nly+PF_NBED), zbot
    real(pf_dp) :: zp(0:soil(j)%nly+1), tp(0:soil(j)%nly+1)
    real(pf_dp) :: ztop, h, zm, tm, kk, sum_k, sum_inv, wmm, ulmm, kf, kres

    if (pf_flag(j) /= 1 .or. k_full <= 0.0) then
      k_vert = k_full
      k_lat  = k_full
      return
    end if
    nl = soil(j)%nly
    call pf_grid(j, nl, dz, zc, zbot)
    zp(0) = 0.0_pf_dp
    tp(0) = real(pf_st(j, 0), pf_dp)
    do i = 1, nl + 1
      zp(i) = zc(i)
      tp(i) = real(pf_st(j, i), pf_dp)
    end do

    kf   = real(k_full, pf_dp)
    kres = real(pf_kres(j), pf_dp)
    wmm  = max(0.0_pf_dp, real(soil(j)%phys(il)%st, pf_dp) + real(pf_ice_st(j, il), pf_dp))
    ulmm = real(soil(j)%phys(il)%ul, pf_dp)
    ztop = zc(il) - 0.5_pf_dp * dz(il)
    h    = dz(il) / real(PF_KSUB, pf_dp)
    sum_k   = 0.0_pf_dp
    sum_inv = 0.0_pf_dp
    p = 0
    do i = 1, PF_KSUB
      zm = ztop + (real(i, pf_dp) - 0.5_pf_dp) * h
      do while (p < nl .and. zm > zp(p+1))
        p = p + 1
      end do
      tm = tp(p) + (tp(p+1) - tp(p)) * (zm - zp(p)) / (zp(p+1) - zp(p))
      kk = pf_k_of_T(tm, kf, wmm, ulmm, kres)
      sum_k   = sum_k + kk
      sum_inv = sum_inv + 1.0_pf_dp / kk
    end do
    k_lat  = real(sum_k / real(PF_KSUB, pf_dp))
    k_vert = real(real(PF_KSUB, pf_dp) / sum_inv)
  end subroutine pf_layer_k

  !! Backward-compatible wrapper: vertical effective conductivity.
  real function pf_impermlayer_k(j, il, k_full)
    integer, intent(in) :: j, il
    real,    intent(in) :: k_full
    real :: kv, kl
    call pf_layer_k(j, il, k_full, kv, kl)
    pf_impermlayer_k = kv
  end function pf_impermlayer_k

  !! =====================================================================
  !! v6.0 — pf_percmicro_split
  !! ---------------------------------------------------------------------
  !! SWAT+ swr_percmicro uses ONE conductivity for both lateral flow and
  !! percolation.  For a partially frozen layer these differ (parallel vs
  !! series), so swr_percmicro is evaluated twice and recombined with its
  !! own final partition rules:
  !!   pass 1 (lateral): k = k_lat, st temporarily set to fc so that the
  !!          percolation term is zero and cannot cap lateral flow;
  !!   pass 2 (vertical): k = k_vert, latq_co and lyrtile temporarily zero
  !!          so that lateral flow and tile flow cannot cap percolation;
  !!   then the joint caps of swr_percmicro are applied to (latlyr, sepday).
  !! When k_vert = k_lat this reproduces a single swr_percmicro call exactly
  !! (verified in the v6.0 test harness).  All temporarily modified fields
  !! are restored before return.
  !! =====================================================================
  subroutine pf_percmicro_split(j, j1, k_vert, k_lat)
    integer, intent(in) :: j, j1
    real,    intent(in) :: k_vert, k_lat
    external :: swr_percmicro
    real :: k_save, st_save, latq_save, lyrt_save, lat_h, sep_v, ratio

    k_save = soil(j)%phys(j1)%k

    !! ---- pass 1: lateral flow with the parallel conductivity ----
    st_save = soil(j)%phys(j1)%st
    soil(j)%phys(j1)%st = soil(j)%phys(j1)%fc
    soil(j)%phys(j1)%k  = k_lat
    call swr_percmicro(j1)
    lat_h = latlyr
    soil(j)%phys(j1)%st = st_save

    !! ---- pass 2: percolation with the series conductivity ----
    latq_save = hru(j)%hyd%latq_co
    lyrt_save = lyrtile
    hru(j)%hyd%latq_co = 0.0
    lyrtile = 0.0
    soil(j)%phys(j1)%k = k_vert
    call swr_percmicro(j1)
    sep_v = sepday
    hru(j)%hyd%latq_co = latq_save
    lyrtile = lyrt_save
    soil(j)%phys(j1)%k = k_save

    !! ---- recombine with swr_percmicro's own partition rules ----
    latlyr = lat_h
    sepday = sep_v
    if (sepday + latlyr > sw_excess) then
      ratio  = sepday / (latlyr + sepday)
      sepday = sw_excess * ratio
      latlyr = sw_excess * (1. - ratio)
    endif
    if (sepday + lyrtile > sw_excess) then
      sepday = sw_excess - lyrtile
    endif
  end subroutine pf_percmicro_split

  !! Lateral-flow scaling (Z_t/D)**PF_LAT_EXP. PF_LAT_EXP = 0 since v6.0.2, so
  !! this returns 1: lateral flow is not scaled by thaw depth.
  real function pf_lat_frac(j)
    integer, intent(in) :: j
    real :: total_d, alt_frac
    if (pf_flag(j) /= 1) then
      pf_lat_frac = 1.0
      return
    end if
    if (pf_talik_flag(j) == 1) then
      pf_lat_frac = 1.0
      return
    end if
    total_d = real(soil(j)%phys(soil(j)%nly)%d)
    total_d = max(1.0, total_d)
    alt_frac = pf_alt(j) / total_d
    alt_frac = max(0.01, min(1.0, alt_frac))
    pf_lat_frac = alt_frac ** PF_LAT_EXP
  end function pf_lat_frac

  real function pf_thaw_depth(j)
    !! ------------------------------------------------------------------
    !! Depth (mm) of the thaw front below the surface = top of the
    !! shallowest FROZEN layer.  Correct predictor for surface infiltration:
    !!     surface layer frozen   -> 0            (no thawed cap, impermeable)
    !!     thin thawed cap        -> small depth  (near-impermeable surface)
    !!     deep summer thaw       -> large depth  (freely draining surface)
    !!     whole profile thawed   -> profile base
    !!
    !! v4.9.1 FIX: replaces pf_surface_frozen_depth(), which scanned for the
    !! first THAWED layer and returned 0 for a thawed surface.  That value,
    !! fed into the decaying CN ramp, produced max boost in summer and none
    !! in winter -- backwards.  This routine inverts the scan and interpolates
    !! the 0 C isotherm between layer centres.
    !! ------------------------------------------------------------------
    integer, intent(in) :: j
    integer :: k, nl
    real    :: z_above, z_below, t_above, t_below, frac

    nl = soil(j)%nly

    !! Surface layer itself frozen -> no thawed cap.
    if (pf_st(j, 1) < PF_T_MELT) then
      pf_thaw_depth = 0.0
      return
    end if

    do k = 2, nl
      if (pf_st(j, k) < PF_T_MELT) then
        if (k == 2) then
          z_above = soil(j)%phys(1)%d / 2.0
        else
          z_above = (soil(j)%phys(k-2)%d + soil(j)%phys(k-1)%d) / 2.0
        end if
        z_below = (soil(j)%phys(k-1)%d + soil(j)%phys(k)%d) / 2.0
        t_above = pf_st(j, k-1)
        t_below = pf_st(j, k)
        if (t_above - t_below > 1.e-6) then
          frac = (t_above - PF_T_MELT) / (t_above - t_below)
          frac = max(0.0, min(1.0, frac))
          pf_thaw_depth = z_above + frac * (z_below - z_above)
        else
          pf_thaw_depth = z_above
        end if
        return
      end if
    end do

    pf_thaw_depth = real(soil(j)%phys(nl)%d)   !! entire profile thawed
  end function pf_thaw_depth

  !! [CN‑IMPROVEMENT] new CN boost using surface frozen depth and exponential ramp
  real function pf_cn_adjust(j, cn2_in)
    !! [CN-IMPROVEMENT] v4.9.1: CN boost driven by near-surface thaw depth.
    !! Maximal when the surface is frozen; decays as the thawed cap deepens.
    !! Ramp/clamp identical to v4.9 -- only the predictor changed
    !! (pf_thaw_depth instead of pf_surface_frozen_depth), which fixes the sign.
    integer, intent(in) :: j
    real,    intent(in) :: cn2_in
    real :: thaw_d, ramp, boost

    if (pf_flag(j) /= 1) then
      pf_cn_adjust = cn2_in
      return
    end if
    if (pf_talik_flag(j) == 1) then
      pf_cn_adjust = cn2_in
      return
    end if

    thaw_d = pf_thaw_depth(j)

    !! pf_cn_exp < 0:
    !!   thaw_d = 0       -> ramp = 1              -> full boost (frozen surface)
    !!   thaw_d = thresh  -> ramp = exp(pf_cn_exp) -> small boost
    !!   thaw_d >> thresh -> ramp -> 0            -> no boost (thawed surface)
    if (thaw_d < pf_cn_thresh(j)) then
      ramp  = exp(pf_cn_exp(j) * (thaw_d / pf_cn_thresh(j)))
      ramp  = max(0.0, min(1.0, ramp))
      boost = pf_cn_boost(j) * ramp
      pf_cn_adjust = min(cn2_in * (1.0 + boost), 98.0)
    else
      pf_cn_adjust = cn2_in
    end if
  end function pf_cn_adjust


end module permafrost_heat
