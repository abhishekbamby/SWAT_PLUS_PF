!! =========================================================================
!!  pf_parms_read.f90  —  v4.9 (+ CN boost parameters)
!!  BUILD MARKER: PF_V4_9_1_READFIX
!!
!!  v4.9.1 FIX: the data-row loop now parses each line from an internal
!!  string instead of reading list-directed items straight from the unit.
!!  The old unit reads spilled across record boundaries on any file with
!!  fewer than 17 columns, consuming two rows per pass and storing only
!!  every other HRU (even-only pf_flag, even-only pf_output.txt).
!!
!!  File format (up to 17 columns):
!!    hru pf_flag pf_tmean_ann pf_stefan_fac pf_alt_min pf_geo_grad
!!    pf_lambda_t pf_lambda_f pf_snow_lambda pf_kres pf_talik_flag
!!    pf_boundary_res pf_aqu_thaw_min pf_aqu_thaw_max
!!    pf_cn_boost pf_cn_thresh pf_cn_exp
!!
!!  New columns (15‑17) are optional; if absent, defaults are used.
!! =========================================================================
module pf_parms_read_mod
  implicit none
contains

  subroutine pf_parms_read()
    use hydrograph_module,       only: sp_ob
    use soil_module
    use hru_module,              only: hru
    use permafrost_parms_module

    integer           :: eof = 0
    integer           :: eof2 = 0
    integer           :: k = 0
    integer           :: hru_no = 0
    integer           :: flag_in = 0
    integer           :: talik_in = 0
    real              :: tmean_in, stefan_in, altmin_in, geo_in
    real              :: lam_t_in, lam_f_in, snow_lam_in
    real              :: kres_in, boundary_res_in
    real              :: aqu_thaw_min_in, aqu_thaw_max_in
    !! [CN‑IMPROVEMENT] new CN input variables
    real              :: cn_boost_in, cn_thresh_in, cn_exp_in
    logical           :: i_exist = .false.
    character(len=512) :: header = ""
    character(len=16) :: fname = "pf-parms.pf"

    write(*,'(a)') ' [PF‑V4.9] pf_parms_read starting.'

    call pf_parms_alloc(sp_ob%hru, maxval(soil(1:sp_ob%hru)%nly))

    inquire(file=fname, exist=i_exist)
    if (.not. i_exist) then
      write(*,'(a)') &
        ' [PF] pf-parms.pf not found — all HRUs use defaults (pf_flag=0).'
      do k = 1, sp_ob%hru
        hru(k)%pf_flag = pf_flag(k)
      end do
      return
    end if

    open(unit=1701, file=fname, status='old', iostat=eof)
    if (eof /= 0) then
      write(*,'(a)') ' [PF] ERROR: could not open pf-parms.pf'
      do k = 1, sp_ob%hru
        hru(k)%pf_flag = pf_flag(k)
      end do
      return
    end if

    !! ---------------------------------------------------------------------
    !! Read all data rows.  v4.9.1 FIX: every line is read into a string and
    !! parsed with an INTERNAL read, so a list-directed read can never spill
    !! onto the next record.  (The old code read 17 items directly from the
    !! unit; on files with <17 columns that read silently consumed two data
    !! rows per iteration, so only every other HRU was stored.)  The
    !! column-count fallback ladder is unchanged -- it is just sourced from
    !! `header` and applied to EVERY row, including the first one.
    !! ---------------------------------------------------------------------
    do
      read(1701, '(a)', iostat=eof) header
      if (eof /= 0) exit                                    ! end of file
      header = adjustl(header)
      if (len_trim(header) == 0) cycle                      ! blank line
      if (header(1:1) < '0' .or. header(1:1) > '9') cycle   ! header/comment

      !! sentinel defaults (resolved after the read)
      lam_t_in         = 0.0
      lam_f_in         = 0.0
      snow_lam_in      = 0.15
      kres_in          = -1.0
      talik_in         = -1
      boundary_res_in  = -1.0
      aqu_thaw_min_in  = -1.0
      aqu_thaw_max_in  = -1.0
      cn_boost_in      = -999.0   !! v6.0.4: sentinel outside every valid range
      cn_thresh_in     = -999.0
      cn_exp_in        = -999.0

      !! Column-count cascade (17 -> 15 -> 14 -> 12 -> 11 -> 10 -> 9),
      !! parsed from the line string so it can never span records.
      read(header, *, iostat=eof2) hru_no, flag_in, tmean_in, stefan_in, &
                                   altmin_in, geo_in, lam_t_in, lam_f_in, &
                                   snow_lam_in, kres_in, talik_in, boundary_res_in, &
                                   aqu_thaw_min_in, aqu_thaw_max_in, &
                                   cn_boost_in, cn_thresh_in, cn_exp_in
      if (eof2 /= 0) then
        cn_exp_in = -999.0
        read(header, *, iostat=eof2) hru_no, flag_in, tmean_in, stefan_in, &
                                     altmin_in, geo_in, lam_t_in, lam_f_in, &
                                     snow_lam_in, kres_in, talik_in, boundary_res_in, &
                                     aqu_thaw_min_in, aqu_thaw_max_in, &
                                     cn_boost_in, cn_thresh_in
        if (eof2 /= 0) then
          cn_boost_in  = -999.0
          cn_thresh_in = -999.0
          read(header, *, iostat=eof2) hru_no, flag_in, tmean_in, stefan_in, &
                                       altmin_in, geo_in, lam_t_in, lam_f_in, &
                                       snow_lam_in, kres_in, talik_in, boundary_res_in, &
                                       aqu_thaw_min_in, aqu_thaw_max_in
          if (eof2 /= 0) then
            aqu_thaw_min_in = -1.0
            aqu_thaw_max_in = -1.0
            read(header, *, iostat=eof2) hru_no, flag_in, tmean_in, stefan_in, &
                                         altmin_in, geo_in, lam_t_in, lam_f_in, &
                                         snow_lam_in, kres_in, talik_in, boundary_res_in
            if (eof2 /= 0) then
              boundary_res_in = -1.0
              read(header, *, iostat=eof2) hru_no, flag_in, tmean_in, stefan_in, &
                                           altmin_in, geo_in, lam_t_in, lam_f_in, &
                                           snow_lam_in, kres_in, talik_in
              if (eof2 /= 0) then
                talik_in = 0
                read(header, *, iostat=eof2) hru_no, flag_in, tmean_in, stefan_in, &
                                             altmin_in, geo_in, lam_t_in, lam_f_in, &
                                             snow_lam_in, kres_in
                if (eof2 /= 0) then
                  kres_in = -1.0
                  read(header, *, iostat=eof2) hru_no, flag_in, tmean_in, stefan_in, &
                                               altmin_in, geo_in, lam_t_in, lam_f_in, &
                                               snow_lam_in
                end if
              end if
            end if
          end if
        end if
      end if

      if (eof2 /= 0) then
        write(*,'(a,a)') ' [PF] WARNING: unparseable row skipped: ', trim(header)
        cycle
      end if

      !! resolve sentinels -> defaults (applied to every row, first included)
      if (kres_in < 0.0)         kres_in         = pf_kres(max(1, min(hru_no, sp_ob%hru)))
      if (talik_in < 0)          talik_in        = 0
      if (boundary_res_in < 0.0) boundary_res_in = 0.5
      if (aqu_thaw_min_in < 0.0) aqu_thaw_min_in = PF_AQU_THAW_MIN_DEF
      if (aqu_thaw_max_in < 0.0) aqu_thaw_max_in = PF_AQU_THAW_MAX_DEF
      !! v6.0.4: test the sentinel, not the sign (pf_cn_exp is negative by
      !! definition, so '< 0' replaced every valid exponent by the default)
      if (cn_boost_in  < -900.0) cn_boost_in     = PF_CN_BOOST_DEF
      if (cn_thresh_in < -900.0) cn_thresh_in    = PF_CN_THRESH_DEF
      if (cn_exp_in    < -900.0) cn_exp_in       = PF_CN_EXP_DEF

      if (hru_no < 1 .or. hru_no > sp_ob%hru) then
        write(*,'(a,i6,a,i6)') &
          ' [PF] WARNING: hru=', hru_no, ' out of range 1..', sp_ob%hru
        cycle
      end if

      call pf_store_row(hru_no, flag_in, tmean_in, stefan_in, altmin_in, &
                        geo_in, lam_t_in, lam_f_in, snow_lam_in, kres_in, &
                        talik_in, boundary_res_in, &
                        aqu_thaw_min_in, aqu_thaw_max_in, &
                        cn_boost_in, cn_thresh_in, cn_exp_in)
    end do
    close(1701)

    do k = 1, sp_ob%hru
      hru(k)%pf_flag = pf_flag(k)
    end do

    write(*,'(a,i6,a,i6,a,i6,a)') &
      ' [PF‑V4.9] pf-parms.pf: ', &
      count(pf_flag(1:sp_ob%hru) == 1), &
      ' permafrost HRUs (', &
      count(pf_talik_flag(1:sp_ob%hru) == 1), &
      ' taliks) out of ', sp_ob%hru, ' total.'
    write(*,'(a,f7.1,a,f7.1,a,f7.1,a)') &
      ' [PF‑V4.9] CN boost defaults: boost=', PF_CN_BOOST_DEF, &
      ', thresh=', PF_CN_THRESH_DEF, ' mm, exp=', PF_CN_EXP_DEF
  end subroutine pf_parms_read

  subroutine pf_store_row(hru_no, flag_in, tmean_in, stefan_in, altmin_in, &
                           geo_in, lam_t_in, lam_f_in, snow_lam_in, kres_in, &
                           talik_in, boundary_res_in, &
                           aqu_thaw_min_in, aqu_thaw_max_in, &
                           cn_boost_in, cn_thresh_in, cn_exp_in)
    use permafrost_parms_module

    integer, intent(in) :: hru_no, flag_in, talik_in
    real,    intent(in) :: tmean_in, stefan_in, altmin_in, geo_in
    real,    intent(in) :: lam_t_in, lam_f_in, snow_lam_in, kres_in, boundary_res_in
    real,    intent(in) :: aqu_thaw_min_in, aqu_thaw_max_in
    real,    intent(in) :: cn_boost_in, cn_thresh_in, cn_exp_in   !! [CN‑IMPROVEMENT]

    pf_flag(hru_no)        = flag_in
    pf_tmean_ann(hru_no)   = tmean_in
    pf_stefan_fac(hru_no)  = stefan_in
    pf_alt_min(hru_no)     = altmin_in
    pf_geo_grad(hru_no)    = geo_in
    if (lam_t_in > 0.0) then
      pf_lambda_t(hru_no) = max(0.3, min(5.5, lam_t_in))
    else
      pf_lambda_t(hru_no) = lam_t_in
    end if
    if (lam_f_in > 0.0) then
      pf_lambda_f(hru_no) = max(0.5, min(6.0, lam_f_in))
    else
      pf_lambda_f(hru_no) = lam_f_in
    end if
    pf_lam_i(hru_no)       = pf_lambda_t(hru_no)
    pf_snow_lambda(hru_no) = max(0.05, min(0.40, snow_lam_in))
    pf_kres(hru_no)        = max(0.0001, min(0.05, kres_in))
    pf_boundary_res(hru_no) = max(0.1, min(3.0, boundary_res_in))   !! v6.0.4: same bounds as calibration

    if (aqu_thaw_min_in >= 0.0) then
      pf_aqu_thaw_min(hru_no) = max(0.0, min(10000.0, aqu_thaw_min_in))
    else
      pf_aqu_thaw_min(hru_no) = PF_AQU_THAW_MIN_DEF
    end if
    if (aqu_thaw_max_in >= 0.0) then
      pf_aqu_thaw_max(hru_no) = max(0.0, min(10000.0, aqu_thaw_max_in))
    else
      pf_aqu_thaw_max(hru_no) = PF_AQU_THAW_MAX_DEF
    end if
    if (pf_aqu_thaw_max(hru_no) < pf_aqu_thaw_min(hru_no)) then
      write(*,'(a,i6,a)') &
        ' [PF] WARNING: HRU ', hru_no, &
        ' pf_aqu_thaw_max < pf_aqu_thaw_min: both set to 0, so a_HRU = 1 (full recharge split).'
      pf_aqu_thaw_min(hru_no) = 0.0
      pf_aqu_thaw_max(hru_no) = 0.0
    end if

    !! [CN‑IMPROVEMENT] store CN parameters (clamped to reasonable ranges)
    pf_cn_boost(hru_no)  = max(0.0, min(0.50, cn_boost_in))   ! 0–50% boost
    pf_cn_thresh(hru_no) = max(10.0, min(500.0, cn_thresh_in))! 10–500 mm
    pf_cn_exp(hru_no)    = max(-10.0, min(-0.5, cn_exp_in))   ! -10 to -0.5

    if (flag_in == 1 .and. talik_in == 1) then
      pf_talik_flag(hru_no) = 1
    else
      pf_talik_flag(hru_no) = 0
      if (flag_in /= 1 .and. talik_in == 1) then
        write(*,'(a,i6,a)') &
          ' [PF] WARNING: HRU ', hru_no, &
          ' has talik_flag=1 but pf_flag/=1; talik ignored.'
      end if
    end if

    if (flag_in == 1 .and. pf_talik_flag(hru_no) == 0 .and. &
        pf_tmean_ann(hru_no) > -1.5) then
      write(*,'(a,i6,a,f8.3,a)') &
        ' [PF] WARNING: HRU ', hru_no, &
        ' pf_tmean_ann=', pf_tmean_ann(hru_no), &
        ' C clamped to -1.5 C (too warm for permafrost init).'
      pf_tmean_ann(hru_no) = -1.5
    end if
  end subroutine pf_store_row

end module pf_parms_read_mod