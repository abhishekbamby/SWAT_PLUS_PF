      subroutine rls_routesoil (iob)
      
!!    ~ ~ ~ PURPOSE ~ ~ ~

!!    ~ ~ ~ INCOMING VARIABLES ~ ~ ~
!!    name        |units         |definition
!!    ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ 
!!    ~ ~ ~ OUTGOING VARIABLES ~ ~ ~
!!    name        |units         |definition
!!    ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ 
!!
      use hru_module, only : ihru, latqrunon
      use soil_module
      use hydrograph_module
#ifdef PERMAFROST
      use permafrost_parms_module, only : pf_flag, pf_talik_flag, pf_st, PF_T_MELT, &
                                          pf_alt_prevmax, pf_alt_runmax
#endif
      
      implicit none

      real :: latqlyr = 0.          !mm         |lateral flow into layer 
      integer :: j = 0              !           |hru number
      integer, intent (in) :: iob   !           |object number
      integer :: lyr = 0            !           |layer number
      integer :: nthaw = 0          !           |layers that receive the inflow

      j = ihru
      
      latqrunon = ob(iob)%hin_lat%flo
      if (latqrunon > 1.e-9) then
      !!put in soil layers - weighted by depth of soil layer
        nthaw = soil(j)%nly
#ifdef PERMAFROST
        !! PF-module v6.0.7: lateral inflow from upslope enters only layers
        !! that are thawed or seasonally frozen (top above the largest thaw
        !! depth of the previous or current season), by thickness; it does
        !! not enter perennially frozen ground, where it would freeze in
        !! place (v6.0.4).  At least layer 1 always receives it; excess above
        !! saturation leaves as surface runoff (swr_satexcess).
        if (pf_flag(j) == 1 .and. pf_talik_flag(j) /= 1) then
          nthaw = 0
          do lyr = 1, soil(j)%nly
            if (pf_st(j,lyr) < PF_T_MELT) then
              if (lyr > 1) then
                if (soil(j)%phys(lyr-1)%d >=                                 &
                    max(pf_alt_prevmax(j), pf_alt_runmax(j))) exit
              end if
            end if
            nthaw = lyr
          end do
          nthaw = max(1, nthaw)
        end if
#endif
        do lyr = 1, nthaw
          latqlyr = (soil(j)%phys(lyr)%thick / soil(j)%phys(nthaw)%d) * latqrunon
          soil(j)%phys(lyr)%st = soil(j)%phys(lyr)%st + latqlyr
        end do
        !! excess above ul is added to surface storage in saturation excess routine
      end if

      return
      end subroutine rls_routesoil