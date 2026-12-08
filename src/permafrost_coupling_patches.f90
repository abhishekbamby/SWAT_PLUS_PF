!! ============================================================
!! permafrost_coupling_patches.f90
!!
!! Reference guide — current state of the SWAT+ permafrost
!! extension as of the most recent patch session.
!!
!! This file is DOCUMENTATION ONLY (all Fortran comments).
!! It is excluded from compilation in CMakeLists.txt.
!!
!! Source layout expected by CMakeLists.txt:
!!   src/        — standard SWAT+ .f90 files + new pf files
!!   src/permafrost_parms.f90      ← modified v4.7 (aqu thaw thresholds)
!!   src/permafrost_heat.f90       ← modified v4.7 (pf_aqu_active_frac)
!!   src/permafrost_output.f90     ← modified v4.7 (AQU_ACT column)
!!   src/pf_parms_read.f90         ← modified v4.7 (14-col format)
!!   patched/    — modified replacements for vanilla SWAT+ files
!!   patched/hru_module.f90
!!   patched/hru_control.f90
!!   patched/stmp_solt.f90
!!   patched/swr_percmain.f90      ← modified (see below)
!!   patched/cal_parm_select.f90   ← modified (see below)
!!   patched/aqu_1d_control.f90    ← modified v4.7 (ALT-based aquifer gating)
!!   patched/main.f90 (or main.f90.in)
!!   patched/cal_parmchg_read.f90
!!   patched/proc_hru.f90
!!
!! Build (Release):
!!   cmake -B build -DCMAKE_BUILD_TYPE=Release
!!   cmake --build build --target swatplus_pf -j$(nproc)
!!
!! KEY DESIGN NOTE — soil(:) / hru(:) access
!! ============================================================
!!
!! permafrost_heat USEs soil_module and hru_module at the
!! MODULE level. Every subroutine and function inside the module
!! accesses soil(:) and hru(:) as host-associated variables.
!!
!! soil and hru must NEVER be passed as arguments to any
!! permafrost_heat routine. Correct argument lists:
!!
!!   pf_heat_init(nhru, max_lyr)           [2 args]
!!   pf_heat_daily(j, nl, t_surf, sno_mm)  [4 args]
!!   pf_alt_update(j, nl)                  [2 args]
!!   pf_st_writeback(j, nl)                [2 args]
!!   pf_tdd_reset(j)                       [1 arg]
!!   pf_impermlayer_k(j, il, k_full)       [3 args — function]
!!   pf_lat_frac(j)                        [1 arg  — function]
!!   pf_cn_adjust(j, cn2_in)               [2 args — function]
!!   pf_aqu_active_frac(iaq)               [1 arg  — function, v4.7]
!! ============================================================


!! ============================================================
!! v4.7 — Aquifer-channel coupling (NEW)
!! ============================================================
!!
!! Problem addressed
!! -----------------
!! Vanilla SWAT+ treats the aquifer as always-liquid year-round.
!! For supra-permafrost / active-layer aquifers (no sub-permafrost
!! water source), this is unphysical: the aquifer should freeze
!! off in winter and resume in spring as the active layer thaws.
!!
!! Without the gating, calibration must compensate by setting
!! alpha_bf unreasonably high (~0.2-0.3) to mimic the winter dry-up
!! via fast recession, which then breaks summer baseflow dynamics.
!!
!! Solution
!! --------
!! New function pf_aqu_active_frac(iaq) in permafrost_heat.f90
!! returns 0..1 scaling factor based on basin-averaged ALT:
!!
!!   ALT <= pf_aqu_thaw_min  →  aqu_active = 0.0  (frozen, winter)
!!   ALT >= pf_aqu_thaw_max  →  aqu_active = 1.0  (thawed, summer)
!!   linear ramp in between
!!
!! patched/aqu_1d_control.f90 multiplies the computed aqu_d(iaq)%flo
!! and aqu_d(iaq)%revap by aqu_active before subtracting from storage.
!! Water that "would have flowed" stays in storage and is released
!! when activation returns in spring → realistic freshet pulse.
!!
!! New parameters (in pf-parms.pf, columns 13 & 14)
!! -------------------------------------------------
!!   pf_aqu_thaw_min  (mm)  Default 300.   ALT below → frozen
!!   pf_aqu_thaw_max  (mm)  Default 1500.  ALT above → fully active
!!
!! Sub-permafrost behaviour: set both to 0 → function always returns
!! 1.0, gating is disabled, aquifer behaves as in vanilla SWAT+.
!!
!! Calibration ranges (suggested)
!!   pf_aqu_thaw_min   [100,   600]   mm
!!   pf_aqu_thaw_max   [800,  2000]   mm
!!
!! Mass conservation
!! -----------------
!! aqu_d(iaq)%stor = aqu_d(iaq)%stor - aqu_d(iaq)%flo  (after gating)
!! → storage retains the water that wasn't released, no loss
!!
!! Output verification
!! -------------------
!! permafrost_output.f90 v4.7 adds AQU_ACT column to pf_output.txt
!! showing the daily basin-averaged activation factor.  Expect:
!!   summer (Jul):    AQU_ACT ≈ 1.0
!!   autumn freeze:   AQU_ACT  drops from 1.0 to 0.0 over ~weeks
!!   winter (Feb):    AQU_ACT ≈ 0.0
!!   spring thaw:     AQU_ACT  ramps from 0.0 to 1.0
!!
!! ============================================================


!! ============================================================
!! 1. hru_control.f90  —  APPLIED  (patched/)
!! ============================================================
!!
!! Module USE section adds:
!!   use permafrost_heat,   only: pf_heat_daily, pf_alt_update,
!!                                pf_tdd_reset, pf_st_writeback
!!   use permafrost_output, only: pf_output_daily
!!   use permafrost_parms_module, only: pf_alt, pf_alt_min,
!!                                      pf_flag_mod => pf_flag
!!
!! Inside the HRU daily loop, AFTER sq_snom (so hru(j)%sno_mm
!! is today's SWE) and AFTER stmp_solt:
!!
!!   if (hru(j)%pf_flag == 1) then
!!     !! pf_flag divergence guard (Bug 3 fix):
!!     if (hru(j)%pf_flag /= pf_flag_mod(j)) then
!!       ... abort with diagnostic message ...
!!     end if
!!     if (time%day == 1) call pf_tdd_reset(j)
!!     !! w%tave = today's mean air temperature [°C]
!!     !! hru(j)%sno_mm = today's snow water equivalent [mm]
!!     call pf_heat_daily(j, soil(j)%nly, w%tave, hru(j)%sno_mm)
!!     call pf_alt_update(j, soil(j)%nly)
!!     call pf_st_writeback(j, soil(j)%nly)
!!     call pf_output_daily()
!!   end if
!!
!! NOTE: pf_output_daily() is called INSIDE the pf_flag==1 block
!! (Bug 1 fix). The old code called it outside, which overwrote
!! every HRU's output with the last HRU's values each day.


!! ============================================================
!! 2. main.f90 / main.f90.in  —  APPLIED  (patched/)
!! ============================================================
!!
!! After proc_cal (so calibrated pf values are in effect),
!! before proc_open:
!!
!!   #ifdef PERMAFROST
!!   !! FIX: db_mx%sol_lyr does not exist in SWAT+ rev.61.
!!   !! Derive max layers from the already-loaded soil data.
!!   call pf_heat_init(sp_ob%hru, maxval(soil(1:sp_ob%hru)%nly))
!!   call pf_output_init()
!!   #endif
!!
!! NOTE: db_mx%sol_lyr is NOT the correct argument. The actual
!! max soil layers must be derived with maxval(soil%nly) after
!! soil data is loaded. Using db_mx%sol_lyr causes pf_st to be
!! allocated too small and crashes on profiles with many layers.


!! ============================================================
!! 3. swr_percmain.f90  —  APPLIED  (patched/)
!!
!! Two changes for deep soil profiles (>500 mm):
!! ============================================================
!!
!! ── Change A: first-frozen-layer talik seep ────────────────
!!
!! The original code only sent the talik seep (pf_lat_seep_frac
!! = 5%) to sepbtm from the absolute LAST layer (j1 == nly).
!! For deep profiles (e.g. 15 m), the last layer is never
!! reached by percolating water → rchrg = 0 always.
!!
!! Fix: route the 5% seep to sepbtm from the FIRST frozen
!! layer whose top depth >= pf_alt. Two new local variables:
!!
!!   logical :: pf_talik_sent = .false.
!!   real    :: pf_this_top   = 0.
!!
!! Reset pf_talik_sent = .false. at the start of each HRU day
!! (before the slug loop).
!!
!! In the frozen-layer routing block:
!!
!!   pf_this_top = 0.0
!!   if (j1 > 1) pf_this_top = soil(j)%phys(j1-1)%d
!!
!!   if (j1 == soil(j)%nly .or. &
!!       (.not. pf_talik_sent .and. pf_this_top >= pf_alt(j))) then
!!     !! First frozen layer or bottom layer → feed aquifer
!!     sepbtm(j) = sepbtm(j) + sepday * pf_lat_seep_frac
!!     soil(j)%ly(j1)%prk = soil(j)%ly(j1)%prk + sepday * pf_lat_seep_frac
!!     pf_talik_sent = .true.
!!   else
!!     !! Interior frozen layer → lateral cryo-conduit to stream
!!     latq_frozen_seep = latq_frozen_seep + sepday * pf_lat_seep_frac
!!   end if
!!
!! ── Change B: pf_lat_seep_frac (hardcoded, not calibratable) ─
!!
!!   real, parameter :: pf_lat_seep_frac = 0.05
!!
!! This is the fraction of blocked flux rerouted at each frozen
!! layer. Currently hardcoded at 5%. To make it calibratable,
!! move to permafrost_parms_module as a per-HRU array and add a
!! case handler in cal_parm_select. Physical range: 0.01–0.15.


!! ============================================================
!! 4. permafrost_heat.f90  —  APPLIED  (src/)
!!    Three changes for correctness with deep profiles
!! ============================================================
!!
!! ── Change A: pf_alt_update — continuous thaw from surface ─
!!
!! OLD code scanned ALL layers and took ANY warm layer's depth:
!!
!!   do il = 1, nl
!!     if (pf_st(j, il) > PF_T_MELT) then
!!       alt_profile = soil(j)%phys(il)%d
!!     end if                    ← kept scanning after frozen
!!   end do
!!
!! Problem: a geothermally warmed deep layer (pf_st > 0 at
!! e.g. 12 m) would set pf_alt = 12000 mm, causing
!! pf_impermlayer_k to return full K for all genuinely frozen
!! layers above it.
!!
!! FIX — exit at first frozen layer:
!!
!!   do il = 1, nl
!!     if (pf_st(j, il) > PF_T_MELT) then
!!       alt_profile = soil(j)%phys(il)%d
!!     else
!!       exit   ← stop at first frozen layer
!!     end if
!!   end do
!!
!! ── Change B: pf_lat_frac — remove 2000 mm cap ─────────────
!!
!! OLD code:
!!   total_d = min(soil(j)%phys(soil(j)%nly)%d, 2000.0)
!!
!! For a 15 m profile with ALT = 700 mm:
!!   lat_frac = sqrt(700/2000) = 0.59  (wrong)
!!   lat_frac = sqrt(700/15000) = 0.22 (correct)
!! The cap caused active-layer lateral flow to be 2.7× too high,
!! routing too much water directly to the stream.
!!
!! FIX:
!!   total_d = max(1.0, real(soil(j)%phys(soil(j)%nly)%d))
!!
!! ── Change C: swr_latsed.f90 — NOT YET APPLIED ─────────────
!!
!! pf_lat_frac is not yet applied inside the lateral flow
!! routine (swr_latsed.f90). The function exists and is
!! correct. To apply it, find the lateral conductivity
!! calculation in swr_latsed.f90 and multiply by pf_lat_frac(j):
!!
!!   use permafrost_heat, only: pf_lat_frac
!!   ...
!!   k_lat_eff = soil(j)%ly(il)%k * pf_lat_frac(j)
!!
!! Without this patch, the ALT-based lateral flow suppression
!! only affects the latq_active_only scaling in swr_percmain,
!! not the direct lateral conductivity in swr_latsed.


!! ============================================================
!! 5. cal_parm_select.f90  —  APPLIED  (patched/)
!!    Lambda clamps raised for rock HRUs
!! ============================================================
!!
!! Rock outcrops at high-latitude sites (e.g. Svalbard) need
!! thermal conductivity up to 4.5–5.0 W/m·°C (thawed) and
!! 5.5 W/m·°C (frozen) to produce 10 m ALT with the Stefan
!! equation. The old clamps silently prevented calibration from
!! reaching physically correct values.
!!
!! CHANGED:
!!   pf_lambda_t: max(0.3, min(3.5, ...))  →  max(0.3, min(5.5, ...))
!!   pf_lambda_f: max(0.5, min(4.5, ...))  →  max(0.5, min(6.0, ...))
!!
!! All other pf_ case handlers are unchanged:
!!   pf_tmean_ann   — clamped at -1.5°C max (ensures permafrost)
!!   pf_stefan_fac  — no clamp (caller responsible)
!!   pf_alt_min     — no clamp
!!   pf_geo_grad    — no clamp
!!   pf_lam_i       — alias for pf_lambda_t (synced)
!!   pf_snow_lambda — max(0.05, min(0.40, ...))
!!   pf_kres        — max(0.0001, min(0.05, ...))


!! ============================================================
!! 6. swr_cn.f90  —  NOT YET APPLIED
!! ============================================================
!!
!! pf_cn_adjust() exists in permafrost_heat.f90 but nothing
!! calls it. It raises CN by 15% when ALT is at or near the
!! winter floor (frozen surface → impermeable → more runoff).
!!
!! To apply: in swr_cn.f90, find the CN2 assignment:
!!   cn2 = hru(j)%hyd%cn2
!!
!! Add immediately after:
!!   use permafrost_heat, only: pf_cn_adjust
!!   ...
!!   cn2 = pf_cn_adjust(j, cn2)
!!
!! Current workaround: cn_froz in parameters.bsn applies a
!! basin-wide CN adjustment for frozen soil. pf_cn_adjust
!! provides a physically-based per-HRU seasonal adjustment
!! driven by the actual ALT rather than a fixed scalar.


!! ============================================================
!! 7. stmp_solt.f90  —  APPLIED  (patched/)
!! ============================================================
!!
!! For non-permafrost HRUs, pf_st(j,0) is set to today's raw
!! air temperature so the permafrost heat solver has a valid
!! surface BC for any future pf_flag change:
!!
!!   #ifdef PERMAFROST
!!   if (hru(j)%pf_flag /= 1) pf_st(j,0) = w%tave
!!   #endif
!!
!! Bug 5 fix: condition was previously (pf_flag == 1), which
!! fired for permafrost HRUs — overwriting the snow-insulated
!! surface temperature needed by pf_heat_daily's Crank-Nicolson
!! explicit half. Condition must be /= 1, not == 1.


!! ============================================================
!! 8. pf-parms.pf — input file format (current)
!! ============================================================
!!
!! Space or tab delimited. One row per permafrost HRU.
!! Non-permafrost HRUs are omitted (pf_flag defaults to 0).
!!
!! Column order:
!!   hru  pf_flag  pf_tmean_ann  pf_stefan_fac  pf_alt_min
!!        pf_geo_grad  pf_lambda_t  pf_lambda_f
!!        pf_snow_lambda  pf_kres
!!
!! pf_kres is optional for backward compatibility — 9-column
!! files (without pf_kres) are accepted; pf_kres keeps its
!! default value of 0.001.
!!
!! pf_lambda_t = 0.0 and pf_lambda_f = 0.0 → auto-derived
!! from soil texture (Johansen 1975 method, top 6 layers).
!!
!! Example (tundra HRU + rock HRU):
!!   hru  pf_flag  pf_tmean_ann  pf_stefan_fac  pf_alt_min  pf_geo_grad  pf_lambda_t  pf_lambda_f  pf_snow_lambda  pf_kres
!!     1        1        -2.130          0.900      200.000       0.0250        0.000        0.000           0.200    0.001
!!     7        1        -2.130          2.570      200.000       0.0250        4.500        5.500           0.200    0.001
!!
!! Row 1: tundra — lambda auto-derived from texture; stefan=0.9 → ~700 mm ALT
!! Row 7: rock outcrop — explicit lambda; stefan=2.57 → ~10000 mm ALT


!! ============================================================
!! 9. Calibratable parameters — current complete list
!! ============================================================
!!
!! All handled in cal_parm_select.f90 (patched/):
!!
!!   pf_tmean_ann    hru   [-20, -1.5]   °C     mean annual T (clamped ≤ -1.5)
!!   pf_stefan_fac   hru   [0.5,  3.5]   -      ALT Stefan multiplier
!!   pf_alt_min      hru   [100, 500]    mm     winter ALT floor
!!   pf_geo_grad     hru   [0.01, 0.04]  °C/m   geothermal gradient
!!   pf_lambda_t     hru   [0.3,  5.5]   W/m·°C thawed conductivity (raised from 3.5)
!!   pf_lambda_f     hru   [0.5,  6.0]   W/m·°C frozen conductivity  (raised from 4.5)
!!   pf_lam_i        hru   [0.3,  5.5]   W/m·°C alias for pf_lambda_t (legacy)
!!   pf_snow_lambda  hru   [0.05, 0.40]  W/m·°C snow thermal conductivity
!!   pf_kres         hru   [0.0001, 0.05] -     frozen-layer K fraction
!!
!! NOT calibratable (hardcoded):
!!   pf_lat_seep_frac = 0.05   in swr_percmain.f90
!!   Physical range: 0.01–0.15. To make calibratable, move to
!!   permafrost_parms_module as a per-HRU array.


!! ============================================================
!! 10. Recommended soil profile for deep profiles (>2 m)
!! ============================================================
!!
!! For profiles up to 15 m with pf_alt reaching up to 10 m
!! (rock HRUs), use a layer structure that spans both the
!! active zone and the deep permafrost:
!!
!!   Layer 1:     0 –   200 mm   Active layer surface
!!   Layer 2:   200 –   500 mm   Active layer mid
!!   Layer 3:   500 –  1000 mm   Transition / first freeze
!!   Layer 4:  1000 –  2000 mm   Permafrost top
!!   Layer 5:  2000 –  5000 mm   Permafrost
!!   Layer 6:  5000 – 10000 mm   Permafrost / ALT base (rock)
!!   Layer 7: 10000 – 15000 mm   Deep permafrost / bedrock
!!
!! K values: active layers use real soil K from lookup.
!! Permafrost layers: K = 0.001–0.010 mm/hr (reduced by pf_kres
!! at runtime via pf_impermlayer_k).
!!
!! swr_percmain sends 5% of blocked flux from the FIRST frozen
!! layer (layer whose top >= pf_alt) to sepbtm → aquifer.
!! For rock HRUs with pf_alt = 10000 mm, layer 7 is the first
!! frozen layer and feeds the aquifer in summer.
!! ============================================================
