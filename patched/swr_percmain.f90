subroutine swr_percmain

  !! =====================================================================
  !! v5.0 (PF_V5_0_ICESTOR) base: v4.9 percmain (K-substitution, talik
  !! seep, Bug 2/6 latq scaling, gwsoilq gate) + ice-occupied pore-space
  !! cap at layer water entry.  NOTE: the vanilla rev.61 file must NOT be
  !! used as the base for this routine — it lacks all pf machinery.
  !! =====================================================================

  use hru_module, only : hru, ihru, i_sep, inflpcp, isep, latlyr, latq, lyrtile, qstemm, sepbtm, sepcrktot, sepday,   &
         sw_excess, wt_shall, qtile, gwsoilq
  use soil_module
  use septic_data_module
  use hydrograph_module
  use basin_module
#ifdef PERMAFROST
  use permafrost_heat,         only: pf_layer_k, pf_percmicro_split, pf_lat_frac, pf_contact_freeze
  use permafrost_parms_module, only: pf_flag, pf_alt, pf_alt_min, PF_TALIK_FRAC, &
                                     pf_ice_st, pf_talik_flag, PF_EXCESS_ICE, &
                                     pf_st, PF_T_MELT, &
                                     pf_aqu_thaw_min, pf_aqu_thaw_max, PF_RHO_W, PF_RHO_ICE, &
                                     pf_alt_prevmax, pf_alt_runmax
  !! NOTE: surfq is NO LONGER imported. v5.1 removed the ice-rejection ->
  !! surface-runoff pathway that produced phantom winter runoff.
#endif

  implicit none

  external :: gwflow_soil, swr_drains, swr_origtile, swr_percmacro, swr_percmicro, swr_satexcess

  integer :: j = 0
  integer :: j1 = 0
  integer :: ires = 0
  real :: slug = 0.
  real :: sep_left = 0.
  real :: por_air = 0.
  real :: d = 0.
  real :: yy = 0.
  real :: xx = 0.
  real :: wat = 0.
  real :: sw_del = 0.
  real :: wt_del = 0.
  real :: sumqtile = 0.
#ifdef PERMAFROST
  !! PF_TALIK_FRAC: fraction of zeroed frozen-layer percolation
  !! redirected as trace seepage (talik / cryo-conduit pathway).
  !! PF_TALIK_FRAC: now the named constant PF_TALIK_FRAC from permafrost_parms_module (= 0.05)
  !! Using a module constant keeps the value in a single place for maintenance.
  real :: latq_frozen_seep = 0.
  !! k_orig / k_eff: saved and reduced hydraulic conductivity for
  !! the K-substitution mechanism described below.
  real :: k_orig = 0.
  real :: k_eff  = 0.
  real :: k_lat_pf = 0.            !! v6.0: lateral (parallel) effective K
  !! Bug 2 fix: track active-layer lateral flow separately so that
  !! pf_lat_frac is applied only to that portion (frozen-layer latq
  !! is already computed at k_full*pf_kres and must not be scaled again).
  real :: latq_active_only = 0.
  real :: latq_frozen_only = 0.
  !! Bug 6 fix: layer_top_pf is used to classify layers as active or frozen
  !! by position (layer top vs pf_alt), NOT by k_eff magnitude.
  !! Using k_eff < 1e-6 as the criterion missed nearly all frozen layers
  !! because with pf_kres >= 0.0001 and k_full > 0.01 mm/hr, k_eff >= 1e-6
  !! always, so frozen-layer latlyr was routed into latq_active_only and then
  !! double-reduced by pf_lat_frac (once by K*pf_kres, once by the scaling).
  real :: layer_top_pf = 0.
  !! talik-seep fix: route blocked percolation to aquifer from the FIRST
  !! frozen layer below pf_alt, not just from the absolute bottom layer.
  !! Without this, any profile deeper than ~500mm produces rchrg = 0 because
  !! the bottom layer is unreachable — water is blocked by the second frozen
  !! layer and never propagates to nly.
  !!   pf_talik_sent  : .true. once the first-frozen-layer seep has been
  !!                    routed to sepbtm for this HRU on this day; prevents
  !!                    double-counting if multiple slugs pass through.
  !!   pf_this_top    : top depth of the current layer (mm), used to test
  !!                    whether the layer starts at or below pf_alt.
  logical :: pf_talik_sent = .false.
  real    :: pf_this_top   = 0.
  !! v5.1 (FREEZE ON CONTACT): water entering a frozen layer becomes ice
  !! in place, rather than being rejected and rerouted.
  !!   pf_ice_room : remaining excess-ice capacity of the layer, mm
  !!                 = ul * PF_EXCESS_ICE - pf_ice_st
  !!   pf_frz      : water frozen on contact this step, mm
  !!                 = min(sepday, pf_ice_room).  Removed from sepday and
  !!                 added to pf_ice_st.  Released to st by pf_ice_partition
  !!                 when the layer thaws.
  !! Mass: sepday_in = pf_frz + sepday_out.  Nothing created or destroyed.
  real    :: pf_ice_room = 0.
  real    :: pf_frz      = 0.
  !! v5.3: suprapermafrost aquifer recharge at the permafrost table.
  !!   pf_aqu_frac : ALT ramp 0->1 over [pf_aqu_thaw_min, pf_aqu_thaw_max].
  !!                 0 = groundwater not yet activated (shallow ALT)
  !!                     -> all perched water backs up -> HIGH LATERAL FLOW
  !!                 1 = groundwater fully active (deep ALT)
  !!                     -> perched water recharges the aquifer -> BASEFLOW
  !!   pf_to_aqu   : the recharged fraction, mm -> sepbtm
  !!   pf_lo/pf_hi : the per-HRU ALT thresholds
  real    :: pf_aqu_frac = 0.
  real    :: pf_to_aqu   = 0.
  real    :: pf_lo       = 0.
  real    :: pf_hi       = 0.
  real    :: pf_air_room = 0.
  real    :: pf_excess   = 0.
  logical :: pf_above_thaw = .false.   !! v6.0.2: thawed layer exists below j1
  logical :: pf_perennial  = .false.   !! v6.0.8: layer lies below the deepest thaw of this or last season
  real    :: pf_ly_top     = 0.
  integer :: pf_k = 0
#endif

  j = ihru
  ires = hru(j)%dbs%surf_stor
#ifdef PERMAFROST
  latq_frozen_seep = 0.
  latq_active_only = 0.
  latq_frozen_only = 0.
  pf_talik_sent    = .false.
#endif

  !rtb gwflow: add groundwater transferred to soil profile
  !! v6.0.3: gwflow transfer to the soil is standard SWAT+ for all HRUs.
  !! v6.0.2 set gwsoilq = 0 for permafrost HRUs at the winter thaw floor,
  !! which discarded water already removed from the gwflow grid.
  if(bsn_cc%gwflow.eq.1) then
    call gwflow_soil(j)
  endif

  !! initialize water entering first soil layer
  if (ires==0) then
    sepday = inflpcp + irrig(j)%applied + ht1%flo / (hru(j)%area_ha * 10.)
  else
    sepday = inflpcp + ht1%flo / (hru(j)%area_ha * 10.)
  endif

  !! calculate crack flow
  if (bsn_cc%crk == 1) then
    call swr_percmacro
    sepday = sepday - sepcrktot
  endif

  slug = 1000.     ! mm per slug
  sep_left = sepday

  do                     ! slug loop
    !! v6.0.1: vanilla SWAT+ loop structure restored.  The layer pass MUST run
    !! at least once every day, also when no water enters the profile
    !! (sepday = 0): water stored above field capacity percolates and feeds
    !! lateral flow on dry days.  The v5 code exited here when sep_left <= 0,
    !! which suppressed all drainage and lateral-flow recession on days
    !! without infiltration.
    sepday = amin1(sep_left, slug)
    sep_left = sep_left - sepday
    sep_left = max(0., sep_left)

    do j1 = 1, soil(j)%nly
#ifdef PERMAFROST
      !! ══════════════════════════════════════════════════════════════════
      !! v5.1 (PF_V5_1_FREEZE_ON_CONTACT) — replaces the ICESTOR rejection logic
      !!
      !! OLD ARCHITECTURE (v5.0.x), now removed:
      !!   Water arriving at an ice-full layer was REJECTED, and the code then
      !!   had to decide where to send it (surfq / back-up / talik bypass /
      !!   ponding).  Every destination produced a new pathology:
      !!     - to surfq      -> phantom winter runoff (0.67 mm/day DJF, 96% of
      !!                        winter days, with zero snowmelt)
      !!     - back-up       -> evicted again by swr_satexcess, same result
      !!     - talik bypass  -> over-recharged the aquifer (Aqu/Total > 1.0)
      !!   Rejection was the flaw: it treated a PHASE-CHANGE problem as a
      !!   ROUTING problem.
      !!
      !! NEW ARCHITECTURE — water FREEZES ON CONTACT:
      !!   Water percolating into frozen ground does not go anywhere.  It
      !!   freezes where it lands.  That is precisely how segregated ice and
      !!   ice lenses form: liquid migrates to the freezing front and turns to
      !!   ice in place.  It occupies pore volume, is immobile, and is released
      !!   back to st by pf_ice_partition when the layer thaws in spring —
      !!   then drains normally at hydraulic conductivity.
      !!
      !!   No rejection.  No routing decision.  No surfq.  No bypass.
      !!
      !!   Self-limiting: as ice fills a layer, less room remains, so less
      !!   water can freeze there and the surplus simply continues downward
      !!   through the normal percolation path (throttled by the reduced
      !!   frozen-zone K).  Ice is bounded by PF_EXCESS_ICE * ul, which permits
      !!   supersaturation (excess/segregated ice) as real permafrost does.
      !!
      !! MASS: sepday_in = d_frz (-> pf_ice_st) + sepday_out (-> st, continues)
      !!       Nothing is created or destroyed.
      !! ══════════════════════════════════════════════════════════════════
      if (pf_flag(j) == 1 .and. sepday > 0. .and. pf_talik_flag(j) /= 1) then

        !! v5.2.1: gate on the LAYER'S OWN TEMPERATURE, not on its position
        !! relative to pf_alt. Using (layer_top >= pf_alt) mis-classified
        !! thawed layers as frozen whenever the active layer was shallow.
        if (pf_st(j,j1) < PF_T_MELT) then
          !! FROZEN layer: incoming water freezes on contact, up to the
          !! remaining excess-ice capacity of the layer.
          pf_ice_room = soil(j)%phys(j1)%ul * PF_EXCESS_ICE - pf_ice_st(j,j1)
          pf_ice_room = max(0., pf_ice_room)

          !! v6.0.8: a PERENNIALLY frozen layer (top at or below the deepest
          !! thaw of this season and of last season) is the permafrost body:
          !! it takes no new water, neither as contact ice nor into its pores.
          !! All arriving water is perched and split at the permafrost table
          !! below.  Same rule as swr_satexcess and rls_routesoil (v6.0.7);
          !! v6.0.7 still let percolation enter such layers.
          pf_ly_top = 0.
          if (j1 > 1) pf_ly_top = soil(j)%phys(j1-1)%d
          pf_perennial = (pf_ly_top >= max(pf_alt_prevmax(j), pf_alt_runmax(j)))
          if (pf_perennial) pf_ice_room = 0.

          !! v6.0.1: freezing on contact is limited by the layer's cold
          !! content (enthalpy, pf_contact_freeze), not only by ice room.
          !! v6.0 froze the whole inflow up to 1.5 x ul regardless of energy,
          !! and the next enthalpy partition melted it back (daily
          !! liquid/ice flip-flop of the perched water).
          pf_frz = min(sepday, pf_ice_room, pf_contact_freeze(j, j1, sepday))
          if (pf_frz > 0.) then
            pf_ice_st(j,j1) = pf_ice_st(j,j1) + pf_frz
            sepday          = sepday - pf_frz
          end if

          !! v6.0.1: the remaining liquid can enter the frozen layer only
          !! into its air-filled pore space (ul - liquid - ice volume); the
          !! excess is perched at the permafrost table and split below.
          pf_air_room = soil(j)%phys(j1)%ul - soil(j)%phys(j1)%st &
                        - pf_ice_st(j,j1) * (PF_RHO_W / PF_RHO_ICE)
          pf_air_room = max(0., pf_air_room)
          if (pf_perennial) pf_air_room = 0.
          pf_excess   = max(0., sepday - pf_air_room)
          sepday      = sepday - pf_excess

          !! ══════════════════════════════════════════════════════════════
          !! v5.3 — THE PERMAFROST TABLE.  Water perches here and SPLITS.
          !!
          !! CONCEPTUAL MODEL (corrected):
          !!   The aquifer is the SUPRAPERMAFROST saturated zone — it sits
          !!   ABOVE the permafrost table, within the active layer. The
          !!   permafrost beneath is the aquitard.
          !!
          !!   EARLY SEASON (shallow ALT): the soil above the groundwater is
          !!     still frozen, water cannot reach the saturated zone.
          !!     -> HIGH LATERAL FLOW, ZERO BASEFLOW
          !!   LATE SEASON (deep ALT): the active layer deepens, the
          !!     suprapermafrost groundwater activates.
          !!     -> LATERAL FLOW DECREASES, BASEFLOW TAKES OVER
          !!
          !! THE PLUMBING BUG THIS FIXES:
          !!   sepbtm (the aquifer's only recharge) was fed from the BOTTOM
          !!   soil layer, at 10 000 mm — deep inside the permafrost. So the
          !!   aquifer was being recharged THROUGH 7+ m of permanently frozen
          !!   ground. Making the permafrost a proper aquitard (ice impedance)
          !!   would therefore drive baseflow to zero forever, and the
          !!   late-season takeover could never occur.
          !!
          !! THE FIX:
          !!   Recharge the aquifer AT THE PERMAFROST TABLE, not at 10 m.
          !!   Water blocked by the ice-saturated layer splits:
          !!     to_aqu   = sepday * aqu_frac   -> sepbtm (suprapermafrost GW)
          !!     backup   = sepday - to_aqu     -> layer above, raises st > fc
          !!                                        -> SUPRAPERMAFROST LATERAL FLOW
          !!
          !!   aqu_frac ramps 0 -> 1 with ALT over [pf_aqu_thaw_min,
          !!   pf_aqu_thaw_max]: the groundwater "activates" as the active
          !!   layer deepens. That is exactly the seasonal handover.
          !!
          !! MASS: sepday = to_aqu + backup. Nothing created or destroyed.
          !! ══════════════════════════════════════════════════════════════
          if (pf_excess > 0.) then

            !! ALT ramp: is the suprapermafrost groundwater active yet?
            !! v6.0.2: the split applies only at the PERMAFROST TABLE, i.e. a
            !! frozen layer with no thawed layer beneath it.  A layer that has
            !! refrozen in autumn ABOVE a still-thawed core is not the
            !! permafrost table: water perched on it cannot pass through the
            !! ice to the aquifer, so all of it backs up.  (The test uses layer
            !! temperatures, not pf_alt, because the interpolated thaw depth
            !! usually lies inside the first frozen layer.)
            pf_above_thaw = .false.
            do pf_k = j1 + 1, soil(j)%nly
              if (pf_st(j,pf_k) >= PF_T_MELT) then
                pf_above_thaw = .true.
                exit
              end if
            end do
            pf_lo = pf_aqu_thaw_min(j)
            pf_hi = pf_aqu_thaw_max(j)
            if (pf_above_thaw) then
              pf_aqu_frac = 0.0
            else if (pf_alt(j) <= pf_alt_min(j) + 1.e-3) then
              !! v6.0.9: pf_alt is floored at pf_alt_min when the ground is
              !! frozen (winter).  At the floor there is no real thaw, so no
              !! suprapermafrost aquifer to recharge.  With pf_aqu_thaw_min
              !! below pf_alt_min, v6.0.8 recharged the aquifer all winter.
              pf_aqu_frac = 0.0
            else if (pf_hi <= pf_lo) then
              pf_aqu_frac = 1.0
            else
              pf_aqu_frac = (pf_alt(j) - pf_lo) / (pf_hi - pf_lo)
              pf_aqu_frac = max(0.0, min(1.0, pf_aqu_frac))
            end if

            !! Split the perched water at the permafrost table.
            pf_to_aqu = pf_excess * pf_aqu_frac
            sepbtm(j) = sepbtm(j) + pf_to_aqu
            soil(j)%ly(j1)%prk = soil(j)%ly(j1)%prk + pf_to_aqu
            pf_excess = pf_excess - pf_to_aqu

            !! Remainder backs up -> raises st above fc in the thawed layer
            !! above -> generates SUPRAPERMAFROST LATERAL FLOW.
            if (pf_excess > 0. .and. j1 > 1) then
              soil(j)%phys(j1-1)%st = soil(j)%phys(j1-1)%st + pf_excess
              pf_excess = 0.
            end if
            !! j1 == 1: nothing above it. sepday enters st; swr_satexcess
            !! pushes any excess up as frozen-ground infiltration excess.
            !! j1 == 1: nothing above; the excess enters the layer and
            !! swr_satexcess returns anything above saturation (as in v6.0)
            sepday    = sepday + pf_excess
            pf_excess = 0.
          end if
        end if
      end if
#endif
      !! add water moving into soil layer from overlying layer
      soil(j)%phys(j1)%st = soil(j)%phys(j1)%st + sepday

      !! septic tank inflow to biozone layer
      if (j1 == i_sep(j) .and. soil(j)%phys(j1)%tmp > 0. .and. &
            sep(isep)%opt  /= 0) then
        soil(j)%phys(j1)%st = soil(j)%phys(j1)%st + qstemm(j)
      end if

      !! determine gravity drained water in layer
      sw_excess = soil(j)%phys(j1)%st - soil(j)%phys(j1)%fc

      !! initialize variables for current layer
      sepday = 0.
      latlyr = 0.
      lyrtile = 0.

      if (sw_excess > 1.e-5) then

#ifdef PERMAFROST
        !! ── Frozen-K substitution ────────────────────────────────────────
        !! pf_st_writeback floors soil%phys%tmp at 0.01 C for all layers
        !! so that swr_percmicro's temperature gate (tmp <= 0 → sepday = 0)
        !! does not block percolation.  The correct physical limitation on
        !! drainage through frozen ground is hydraulic conductivity, not
        !! temperature.
        !!
        !! The layer's saturated K is temporarily replaced by effective
        !! frozen-soil conductivities (see v6.0 note below); k_orig is
        !! restored immediately after so no other module sees them.
        !!
        !! For truly impermeable layers (k_eff < 1e-6 mm/hr) the tiny
        !! computed sepday is zeroed and a fraction (PF_TALIK_FRAC)
        !! is redirected to lateral flow to conserve water mass.
        !!
        !! v6.0: TWO effective conductivities from pf_layer_k, evaluated on
        !! the reconstructed (two-sided) temperature profile of the layer:
        !!   k_eff    = harmonic mean  -> vertical percolation (series)
        !!   k_lat_pf = arithmetic mean -> lateral flow        (parallel)
        !! pf_percmicro_split evaluates swr_percmicro with each and applies
        !! swr_percmicro's own partition rules; for an unfrozen layer
        !! (k_eff = k_lat_pf = k_full) it equals a single swr_percmicro call.
        !! ----------------------------------------------------------------
        if (pf_flag(j) == 1) then
          k_orig = soil(j)%phys(j1)%k
          call pf_layer_k(j, j1, k_orig, k_eff, k_lat_pf)
          call pf_percmicro_split(j, j1, k_eff, k_lat_pf)
        else
          !! calculate tile flow (lyrtile), lateral flow (latlyr) and percolation (sepday)
          call swr_percmicro(j1)
        end if
#else
        !! calculate tile flow (lyrtile), lateral flow (latlyr) and percolation (sepday)
        call swr_percmicro(j1)
#endif

#ifdef PERMAFROST
        !! ════════════════════════════════════════════════════════════════
        !! v5.2.1 — NO LATERAL FLOW FROM FROZEN GROUND.
        !!
        !! A frozen layer holds its remaining liquid as films on ice and
        !! grains, which do not drain laterally under gravity, so a layer
        !! below 0 C generates no lateral flow.  (v6.0: the liquid amount
        !! itself now comes from the single freezing curve.)
        !!
        !! GATE ON LAYER TEMPERATURE, NOT ON pf_alt.
        !! v5.2 gated on (layer_top >= pf_alt), which classified almost the
        !! whole profile as frozen whenever the active layer was shallow — and
        !! that killed SUMMER lateral flow too (latq_gen fell to ~3 mm/yr).
        !! Suprapermafrost flow through the THAWED active layer is the dominant
        !! runoff pathway in permafrost catchments and must be preserved.
        !!
        !! The correct test is simply: is THIS layer below freezing?
        !!   pf_st(j,j1) <  0  -> frozen  -> no lateral flow
        !!   pf_st(j,j1) >= 0  -> thawed  -> lateral flow as normal
        !!
        !! Vertical drainage (sepday) is NOT zeroed — water still moves down
        !! through frozen ground at the reduced (series) conductivity from
        !! pf_layer_k, keeping the talik / film recharge path open.
        !! ════════════════════════════════════════════════════════════════
        if (pf_flag(j) == 1 .and. pf_talik_flag(j) /= 1) then
          if (pf_st(j,j1) < PF_T_MELT) then
            latlyr = 0.       !! this layer is frozen: no mobile water
          end if
        end if
#endif

#ifdef PERMAFROST
        if (pf_flag(j) == 1) then
          !! Restore original saturated K now that swr_percmicro has run.
          soil(j)%phys(j1)%k = k_orig

          !! If k_eff was below the impermeable threshold (< 1e-6 mm/hr)
          !! zero vertical drainage and route a trace fraction of the blocked
          !! flux via cryo-conduit pathways.
          !!
          !! FIX - aquifer always zero: the old code redirected the blocked
          !! flux only to latq_frozen_seep for every layer, including the
          !! bottom layer.  sepbtm was therefore never incremented on permafrost
          !! HRUs → aquifer received zero recharge for the entire simulation.
          !! Fix: bottom frozen layer routes its trace seep to sepbtm (talik /
          !! cryo-conduit drainage to aquifer); interior layers go to lateral.
          !!
          !! FIX - mass creation: the old code added PF_TALIK_FRAC*sepday
          !! to latq_frozen_seep but zeroed sepday before the general
          !! "st -= sepday" subtraction, so those water molecules appeared
          !! in latq without being deducted from layer storage.
          !! Fix: explicitly deduct the redirected fraction from st here,
          !! before sepday is zeroed.
          if (k_eff < 1.e-6) then
            !! Determine top depth of the current layer.
            pf_this_top = 0.0
            if (j1 > 1) pf_this_top = soil(j)%phys(j1-1)%d

            !! Route the talik seep to the AQUIFER from:
            !!   (a) the FIRST frozen layer whose top depth >= pf_alt — this
            !!       is the layer immediately below the active layer where
            !!       taliks form physically.  With a deep soil profile the old
            !!       code waited for the unreachable bottom layer, giving
            !!       rchrg = 0 for all profiles deeper than ~500 mm.
            !!   (b) the absolute bottom layer (j1 == nly) — secondary deep
            !!       pathway, fires regardless once (a) has already fired.
            !!
            !! All other interior frozen layers redirect the seep laterally
            !! as cryo-conduit flow (existing behaviour, unchanged).
            !!
            !! pf_talik_sent guards against counting the talik seep twice if
            !! the slug loop passes through the same frozen layer more than
            !! once in a single day.
            if (j1 == soil(j)%nly .or. &
                (.not. pf_talik_sent .and. pf_this_top >= pf_alt(j))) then
              !! Talik / subpermafrost drainage pathway → aquifer recharge.
              sepbtm(j) = sepbtm(j) + sepday * PF_TALIK_FRAC
              soil(j)%ly(j1)%prk = soil(j)%ly(j1)%prk + sepday * PF_TALIK_FRAC
              pf_talik_sent = .true.
            else
              !! Interior frozen layer: route seep laterally (cryo-conduit).
              latq_frozen_seep = latq_frozen_seep + sepday * PF_TALIK_FRAC
            end if
            !! Mass-conservative: deduct the redirected fraction from layer
            !! storage now.  The general "st -= sepday" below removes 0 since
            !! sepday is about to be zeroed, so this deduction would be missed.
            soil(j)%phys(j1)%st = soil(j)%phys(j1)%st - sepday * PF_TALIK_FRAC
            sepday = 0.
          else
            !! Bug 6 fix: classify this layer as active or frozen by POSITION
            !! (layer top vs pf_alt), not by k_eff magnitude.
            !! With pf_kres >= 0.0001 and k_full > 0.01 mm/hr, k_eff is always
            !! >= 1e-6, so the k_eff < 1e-6 branch above never fires for frozen
            !! layers in practice.  The old else branch accumulated frozen-layer
            !! latlyr into latq_active_only, causing it to be additionally scaled
            !! by pf_lat_frac at the end of the loop — double-reducing frozen
            !! lateral flow by sqrt(ALT/depth) beyond the K*pf_kres reduction.
            !!
            !! Correct criterion (mirrors pf_impermlayer_k):
            !!   active if layer_top < pf_alt  -> latlyr enters latq_active_only
            !!   frozen if layer_top >= pf_alt -> latlyr enters latq_frozen_only
            !!     (frozen latlyr is already K-reduced; must NOT be scaled again)
            if (j1 == 1) then
              layer_top_pf = 0.0
            else
              layer_top_pf = soil(j)%phys(j1-1)%d
            end if
            if (layer_top_pf < pf_alt(j)) then
              !! v6.0.1: active-layer lateral flow is scaled by pf_lat_frac
              !! HERE, before latlyr is removed from the layer, so the retained
              !! part stays in the soil.  v5/v6.0 removed the full latlyr and
              !! scaled latq after the loop: (1 - pf_lat_frac) was deleted.
              latlyr = latlyr * pf_lat_frac(j)
              latq_active_only = latq_active_only + latlyr
            end if
            !! Frozen-layer latlyr stays in latq(j) via the generic "+= latlyr" line
            !! below and flows into latq_frozen_only = latq(j) - latq_active_only.
          end if
        end if
#endif

        soil(j)%phys(j1)%st = soil(j)%phys(j1)%st - sepday - latlyr - lyrtile
        soil(j)%phys(j1)%st = Max(1.e-6, soil(j)%phys(j1)%st)
      end if

      !! summary calculations
      if (j1 == soil(j)%nly) then
        sepbtm(j) = sepbtm(j) + sepday
      end if
      latq(j) = latq(j) + latlyr
      qtile = qtile + lyrtile
      soil(j)%ly(j1)%flat = latlyr + lyrtile
      soil(j)%ly(j1)%prk = soil(j)%ly(j1)%prk + sepday
      if (latq(j) < 1.e-6) latq(j) = 0.
      if (qtile < 1.e-6) qtile = 0.
      if (soil(j)%ly(j1)%flat < 1.e-6) soil(j)%ly(j1)%flat = 0.
    end do
    if (sep_left <= 0.) exit         ! v6.0.1: exit test at loop END (vanilla)
  end do

#ifdef PERMAFROST
  !! FIX Bug 2 - lateral flow double-scaling.
  !! Old code:  latq = (latq_active + latq_frozen) * pf_lat_frac + latq_frozen_seep
  !!   → frozen-layer latq was already computed at K*pf_kres; multiplying by
  !!     pf_lat_frac reduced it a second time (significant for discontinuous PF
  !!     where pf_kres can be 0.01-0.05).
  !! New code:  latq = latq_active * pf_lat_frac + latq_frozen + latq_frozen_seep
  !!   → pf_lat_frac applied only to active-layer flow; frozen-layer flow passes
  !!     through at its already-reduced K, unscaled.
  if (pf_flag(j) == 1) then
    latq_frozen_only = latq(j) - latq_active_only
    latq(j) = latq(j) + latq_frozen_seep   !! v6.0.1: active part already scaled
    if (latq(j) < 1.e-6) latq(j) = 0.
  end if
#endif

  !! redistribute soil water if above saturation (high water table)
  call swr_satexcess

  !! update soil profile water
  soil(j)%sw = 0.
  do j1 = 1, soil(j)%nly
    soil(j)%sw = soil(j)%sw + soil(j)%phys(j1)%st
  end do

  !! compute shallow water table depth and tile flow (original code, unchanged)
  qtile = 0.
  wt_shall = soil(j)%zmx
  if (soil(j)%phys(2)%tmp > 0.) then
    por_air = 0.9
    d = soil(j)%zmx - hru(j)%lumv%sdr_dep
    if (bsn_cc%wtdn == 0) then
      if (soil(j)%sw > soil(j)%sumfc) then
        yy = soil(j)%sumul * por_air
        if (yy < 1.1 * soil(j)%sumfc) then
          yy = 1.1 * soil(j)%sumfc
        end if
        xx = (soil(j)%sw - soil(j)%sumfc) / (yy - soil(j)%sumfc)
        if (xx > 1.) xx = 1.
        wt_shall = xx * soil(j)%zmx
        wat = soil(j)%zmx - wt_shall
        if(wat > soil(j)%zmx) wat = soil(j)%zmx
      end if
    else
      do j1 = 1, soil(j)%nly
        if (soil(j)%wat_tbl < soil(j)%phys(j1)%d) then
          sw_del = soil(j)%swpwt - soil(j)%sw
          wt_del = sw_del * soil(j)%ly(j1)%vwt
          soil(j)%wat_tbl = soil(j)%wat_tbl + wt_del
          if(soil(j)%wat_tbl > soil(j)%zmx) soil(j)%wat_tbl = soil(j)%zmx
          wt_shall = soil(j)%zmx - soil(j)%wat_tbl
          soil(j)%swpwt = soil(j)%sw
          exit
        end if
      end do
    end if

    if (hru(j)%tiledrain > 0) then
      if (hru(j)%lumv%sdr_dep > 0.) then
        if (wt_shall <= d) then
          qtile = 0.
        else
          if (bsn_cc%tdrn == 1) then
            call swr_drains
          else
            call swr_origtile(d)
            if(qtile < 0.) qtile = 0.
          end if
        end if
      end if
    end if
  end if

  if (qtile > 0.) then
    sumqtile = qtile
    do j1 = 1, soil(j)%nly
      xx = soil(j)%phys(j1)%st - soil(j)%phys(j1)%fc
      if (xx > 0.) then
        if (xx > sumqtile) then
          soil(j)%phys(j1)%st = soil(j)%phys(j1)%st - sumqtile
          sumqtile = 0.
        else
          sumqtile = sumqtile - xx
          soil(j)%phys(j1)%st = soil(j)%phys(j1)%fc
        end if
      end if
    end do
    if (sumqtile > 0.) then
      qtile = qtile - sumqtile
      qtile = Max(0., qtile)
    end if
  end if

  !! update soil profile water again
  soil(j)%sw = 0.
  do j1 = 1, soil(j)%nly
    soil(j)%sw = soil(j)%sw + soil(j)%phys(j1)%st
  end do

  return
end subroutine swr_percmain