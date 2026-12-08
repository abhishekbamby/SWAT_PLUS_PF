!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!! permafrost_output.f90  —  v6.0.4 (ICE_mm = frozen soil-water store)
!! BUILD MARKER: PF_V5_0_ICESTOR
!!
!! Writes pf_output.txt (one row per permafrost HRU per output day, END-OF-DAY state; v6.0.1) with columns:
!!   HRU | YEAR | DOY | ALT_mm | PT_LYR | T_surf_C | TDD_Cd | pf_kres | TALIK | AQU_ACT | ICE_mm
!!
!! ICE_mm is the per-HRU profile total of pf_ice_st (mm H2O held as
!! immobile soil ice).  REQUIRED for water-balance closure: without it,
!! winter shows a phantom "loss" equal to the frozen store.  Include this
!! column as a storage term in plot_water_balance.m.
!!
!! AQU_ACT: kept for file layout only. The aquifer discharge gate was removed
!! in v6.0.3, so the column is always 1.0.
!!
!! v6.0: a second file, pf_energy_balance.txt, is written for the same HRUs
!! and days (pf_output.txt is unchanged):
!!   HRU | YEAR | DOY | dE_cond | Flux_in | Adv_water | Residual | NSUB | ITER | NONCONV
!! all energies in J m-2 for the day; Residual = dE_cond - Flux_in is the
!! enthalpy-closure error of the thermal solve (should be ~0).
!!
!! Runtime configuration from pf-output.ctl (optional):
!!   hrus = all | <comma list of ints> | <single int>
!!   freq = N  (write every N days)
!!
!! Defaults when pf-output.ctl is absent: hrus = all, freq = 30.
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

module permafrost_output

  use hydrograph_module,       only : sp_ob
  use time_module,             only : time
  use hru_module,              only : hru
  use permafrost_heat,         only : pf_ptlyr, pf_st, pf_tdd
  use permafrost_parms_module, only : pf_alt, pf_flag, pf_kres, pf_talik_flag, pf_ice_st, &
                                      pf_ebal_de, pf_ebal_flux, pf_ebal_adv, pf_ebal_res, &
                                      pf_nsub_used, pf_iter_used, pf_nonconv
  use soil_module,             only : soil   !! v5.0: layer count for ICE_mm sum
  implicit none
  private

  public :: pf_output_init
  public :: pf_output_daily

  integer, parameter :: iu_pf    = 901
  integer, parameter :: iu_eb    = 902   !! v6.0 energy-balance diagnostics
  integer, parameter :: iu_al    = 903   !! v6.0.6 thaw depth incl. partly thawed layer
  integer, parameter :: MAX_DIAG = 64

  integer, save :: out_freq = 30
  integer, save :: n_diag_hru = 0
  integer, save :: diag_hru_list(MAX_DIAG) = 0

  integer, save :: last_written_day  = -1
  integer, save :: last_written_year = -1

contains

  subroutine pf_output_configure()
    character(len=256) :: line, key, val, val_lc
    character(len=16)  :: fname = "pf-output.ctl"
    integer            :: iu, ios, eq_pos, hash_pos
    integer            :: i, j, c, n_parsed, tmp_id
    logical            :: exists

    inquire(file=fname, exist=exists)
    if (.not. exists) then
      write(*,'(a)') &
        ' [PF-V4] pf-output.ctl not found — using defaults (hrus=all, freq=30).'
      return
    end if

    open(newunit=iu, file=fname, status='old', action='read', iostat=ios)
    if (ios /= 0) then
      write(*,'(a)') &
        ' [PF-V4] WARNING: cannot open pf-output.ctl — using defaults.'
      return
    end if

    do
      read(iu, '(a)', iostat=ios) line
      if (ios /= 0) exit

      hash_pos = index(line, '#')
      if (hash_pos > 0) line = line(1:hash_pos - 1)

      line = adjustl(line)
      if (len_trim(line) == 0) cycle

      eq_pos = index(line, '=')
      if (eq_pos < 2) cycle

      key = adjustl(line(1:eq_pos - 1))
      val = adjustl(line(eq_pos + 1:))

      do i = 1, len_trim(key)
        c = iachar(key(i:i))
        if (c >= iachar('A') .and. c <= iachar('Z')) then
          key(i:i) = achar(c + 32)
        end if
      end do

      select case (trim(key))

        case ('hrus')
          val_lc = val
          do i = 1, len_trim(val_lc)
            c = iachar(val_lc(i:i))
            if (c >= iachar('A') .and. c <= iachar('Z')) then
              val_lc(i:i) = achar(c + 32)
            end if
          end do

          if (trim(val_lc) == 'all') then
            n_diag_hru = 0
          else
            do i = 1, len_trim(val)
              if (val(i:i) == ',') val(i:i) = ' '
            end do
            n_parsed = 0
            diag_hru_list = 0
            j = 1
            do while (j <= len_trim(val) .and. n_parsed < MAX_DIAG)
              do while (j <= len_trim(val) .and. val(j:j) == ' ')
                j = j + 1
              end do
              if (j > len_trim(val)) exit
              i = j
              do while (i <= len_trim(val) .and. val(i:i) /= ' ')
                i = i + 1
              end do
              read(val(j:i-1), *, iostat=ios) tmp_id
              if (ios == 0 .and. tmp_id >= 1) then
                n_parsed = n_parsed + 1
                diag_hru_list(n_parsed) = tmp_id
              end if
              j = i
            end do
            n_diag_hru = n_parsed
            if (n_diag_hru == 0) then
              write(*,'(a)') &
                ' [PF-V4] WARNING: hrus= empty after parsing; using all.'
            end if
          end if

        case ('freq')
          read(val, *, iostat=ios) tmp_id
          if (ios == 0 .and. tmp_id >= 1) then
            out_freq = tmp_id
          else
            write(*,'(a)') &
              ' [PF-V4] WARNING: freq= invalid; keeping default 30.'
          end if

        case default
          write(*,'(a,a)') &
            ' [PF-V4] WARNING: unknown key in pf-output.ctl: ', trim(key)
      end select
    end do

    close(iu)

    if (n_diag_hru == 0) then
      write(*,'(a,i0,a)') &
        ' [PF-V4] pf-output.ctl: hrus=all  freq=', out_freq, ' days.'
    else
      !! Build HRU list as a string to avoid variable-count format mismatch.
      block
        character(len=512) :: list_str
        character(len=16)  :: num_str
        list_str = ''
        do i = 1, n_diag_hru
          write(num_str, '(i0)') diag_hru_list(i)
          if (i == 1) then
            list_str = trim(num_str)
          else
            list_str = trim(list_str) // ' ' // trim(num_str)
          end if
        end do
        write(*,'(a,a,a,i0,a)') &
          ' [PF-V4] pf-output.ctl: hrus=', trim(list_str), &
          '  freq=', out_freq, ' days.'
      end block
    end if

  end subroutine pf_output_configure


  subroutine pf_output_init()
    logical :: is_open

    write(*,'(a)') ' [PF-V4] pf_output_init starting.'

    call pf_output_configure()

    inquire(unit=iu_pf, opened=is_open)
    if (is_open) return
    open(unit=iu_pf, file='pf_output.txt', status='replace', action='write')
    write(iu_pf,'(a)') &
      'HRU    YEAR   DOY      ALT_mm  PT_LYR   T_surf_C     TDD_Cd     pf_kres  TALIK     AQU_ACT      ICE_mm'
    write(iu_pf,'(a)') &
      '------------------------------------------------------------------------------------------------------'
    last_written_day  = -1
    last_written_year = -1

    write(*,'(a)') ' [PF-V5.0] pf_output.txt header written (11 columns incl. AQU_ACT, ICE_mm).'

    !! v6.0: energy-balance diagnostics
    inquire(unit=iu_eb, opened=is_open)
    if (.not. is_open) then
      open(unit=iu_eb, file='pf_energy_balance.txt', status='replace', action='write')
      write(iu_eb,'(a)') &
        '   HRU   YEAR   DOY     dE_cond_Jm2     Flux_in_Jm2   Adv_water_Jm2    Residual_Jm2  NSUB  ITER NONCONV'
      write(*,'(a)') ' [PF-V6.0] pf_energy_balance.txt header written.'
    end if

    !! v6.0.6: thaw depth that includes the thawed fraction of the first
    !! frozen layer (output only; the model uses ALT_mm as before)
    inquire(unit=iu_al, opened=is_open)
    if (.not. is_open) then
      open(unit=iu_al, file='pf_alt_liq.txt', status='replace', action='write')
      write(iu_al,'(a)') '   HRU   YEAR   DOY      ALT_mm  ALT_liq_mm  IL_THAW    F_LIQ'
    end if
  end subroutine pf_output_init


  subroutine pf_output_daily(ih)
    !! v6.0.1: writes the row of ONE HRU (ih), called right after that HRU's
    !! permafrost update.  The v5/v6.0 routine wrote all HRUs when the first
    !! permafrost HRU called it, so every other HRU was written with the
    !! previous day's state under today's date.
    integer, intent(in) :: ih
    integer :: k
    logical :: selected
    real    :: aqu_act
    real    :: ice_tot   !! profile total of pf_ice_st for this HRU (mm)
    integer :: il_thaw, kk
    real    :: alt_liq, wtot, fliq

    if (pf_flag(ih) == 0) return
    if (mod(time%day - 1, out_freq) /= 0) return

    if (n_diag_hru == 0) then
      selected = .true.
    else
      selected = .false.
      do k = 1, n_diag_hru
        if (diag_hru_list(k) == ih) then
          selected = .true.
          exit
        end if
      end do
    end if
    if (.not. selected) return

    aqu_act = 1.0   !! v6.0.3: discharge gate removed; column kept for file layout

    ice_tot = 0.0
    do k = 1, soil(ih)%nly
      ice_tot = ice_tot + pf_ice_st(ih, k)
    end do

    write(iu_pf, '(i6, 2i7, f12.2, i8, 2f12.3, f12.6, i7, f12.4, f12.3)') &
      ih,                   &
      time%yrc,             &
      time%day,             &
      pf_alt(ih),           &
      pf_ptlyr(ih),         &
      pf_st(ih,0),          &
      pf_tdd(ih),           &
      pf_kres(ih),          &
      pf_talik_flag(ih),    &
      aqu_act,              &
      ice_tot

    write(iu_eb, '(i6, 2i7, 4es16.6, 2i6, i8)') &
      ih, time%yrc, time%day,                     &
      pf_ebal_de(ih), pf_ebal_flux(ih),           &
      pf_ebal_adv(ih), pf_ebal_res(ih),           &
      pf_nsub_used(ih), pf_iter_used(ih), pf_nonconv(ih)

    !! v6.0.6: ALT_liq = depth of the deepest layer at or above 0 C plus the
    !! liquid fraction (liquid / (liquid + ice)) of the frozen layer below it
    !! times that layer's thickness.  The enthalpy solver keeps a layer near
    !! the freezing point until it has thawed completely, so ALT_mm (0 C
    !! isotherm between layer centres) cannot show a front inside a thick
    !! layer; ALT_liq can.  Equal to ALT_mm when no layer is thawed.
    il_thaw = 0
    do k = soil(ih)%nly, 1, -1
      if (pf_st(ih,k) >= 0.0) then
        il_thaw = k
        exit
      end if
    end do
    alt_liq = pf_alt(ih)
    fliq    = 0.
    if (il_thaw > 0 .and. il_thaw < soil(ih)%nly) then
      kk   = il_thaw + 1
      wtot = soil(ih)%phys(kk)%st + pf_ice_st(ih,kk)
      if (wtot > 1.e-6) fliq = max(0., min(1., soil(ih)%phys(kk)%st / wtot))
      alt_liq = max(alt_liq, real(soil(ih)%phys(il_thaw)%d) + &
                fliq * real(soil(ih)%phys(kk)%d - soil(ih)%phys(il_thaw)%d))
    else if (il_thaw == soil(ih)%nly) then
      alt_liq = max(alt_liq, real(soil(ih)%phys(il_thaw)%d))
      fliq    = 1.
    end if
    write(iu_al, '(i6, 2i7, 2f12.1, i9, f9.3)') &
      ih, time%yrc, time%day, pf_alt(ih), alt_liq, il_thaw, fliq
  end subroutine pf_output_daily

end module permafrost_output