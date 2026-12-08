[![Release](https://img.shields.io/github/release/<user>/<repo>.svg?style=flat-square)](https://github.com/<user>/<repo>/releases)

# PF-module: permafrost extension for SWAT+

The **PF-module** adds ground thermodynamics and permafrost hydrology to the
**Soil and Water Assessment Tool Plus** ([SWAT+](https://swatplus.gitbook.io/docs)).
It solves one-dimensional heat conduction with phase change for every permafrost
Hydrological Response Unit (HRU) and couples the resulting thermal state to the
SWAT+ water balance at the daily time step.

The module is built into SWAT+ through a compile-time option (`PERMAFROST`), so the
same source tree builds both the coupled model and standard SWAT+. With the option
switched off, the code builds standard SWAT+ unchanged.

SWAT+ is an open-source model jointly developed by the USDA Agricultural Research
Service ([USDA-ARS](http://ars.usda.gov)) and Texas A&M AgriLife Research, with
contributions from Colorado State University and others. The PF-module is based on
SWAT+ revision 61.0.2.

## What the module adds

**Ground thermal model**
- Enthalpy form of the heat equation, finite volume, fully implicit, solved with
  Newton iteration and line search; days that do not converge are repeated with up
  to 256 sub-steps.
- One soil-freezing characteristic controls latent heat, ice content, thermal
  conductivity and hydraulic conductivity.
- Upper boundary: effective surface temperature from air temperature with snow
  insulation. Lower boundary: four bedrock cells to at least 20 m depth, relaxing
  to the mean annual ground temperature and geothermal gradient.
- Daily thaw depth (0 °C isotherm) and active-layer thickness.
- Energy-balance diagnostics for every HRU and day.

**Coupling to the SWAT+ water balance**
- Partition of soil water into mobile liquid water and immobile ice.
- Hydraulic conductivity reduced by the liquid fraction and ice impedance
  (harmonic mean for percolation, arithmetic mean for lateral flow); lateral flow
  only from layers at or above 0 °C.
- Water entering frozen ground freezes on contact, fills the remaining pore space
  or is perched; perennially frozen ground takes no water and acts as an aquitard.
- Recharge of the shallow (supra-permafrost) aquifer only at the permafrost table,
  increasing with thaw depth. Aquifer return flow, revap and deep seepage follow
  standard SWAT+.
- The solved soil temperatures replace the SWAT+ soil-temperature estimate; the
  standard SWAT+ frozen-soil curve-number rule uses the solved temperature of
  soil layer 2.

## Directory structure

```
PF_module_v6.0.11b
├── src/                 ---> SWAT+ rev. 61.0.2 sources + the PF-module files
│   ├── permafrost_parms.f90     parameters, constants, state arrays
│   ├── permafrost_heat.f90      heat solver, thaw depth, liquid-ice partition
│   ├── permafrost_output.f90    daily output files
│   ├── pf_parms_read.f90        reader for pf-parms.pf
│   └── *.f90                    SWAT+ sources
├── patched/             ---> PF versions of the SWAT+ files changed by the module
│                             (replace the files of the same name in src/
│                             for the permafrost build only)
├── bin_windows/         ---> precompiled Windows executables
├── CMakeLists.txt       ---> builds swatplus_default and swatplus_pf
├── CMakePresets.json
├── BUILD.md             ---> build instructions
├── CHANGES_v6.0.*.md    ---> change log of each version
├── LICENSE              ---> GNU LGPL 2.1
├── NOTICE               ---> copyright, list of new and modified files
└── README.md            ---> this file
```

## Building

Two executables are built from the same tree:

| Target | Contents |
|---|---|
| `swatplus_default` | standard SWAT+ (`src/` without the PF-module files) |
| `swatplus_pf` | SWAT+ with the PF-module (`src/` with `patched/`, `PERMAFROST` defined) |

Windows (MinGW gfortran, e.g. Strawberry Perl):

```bash
cmake -S . -B build -G "MinGW Makefiles" -DCMAKE_BUILD_TYPE=Release
cmake --build build --target swatplus_pf swatplus_default
```

Linux:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --target swatplus_pf swatplus_default -j
```

Use Release builds for production runs. Debug builds add run-time checks and
floating-point traps that stop on harmless underflows.

Options: `-DPF_NATIVE=OFF` disables CPU-specific tuning of `swatplus_pf`;
`-DPF_LTO=ON` enables link-time optimisation (needs an LTO-capable `ar`).

Precompiled Windows executables are in `bin_windows/`.

## Inputs

A standard SWAT+ project (`TxtInOut`) is required. The PF-module reads, in addition:

**`pf-parms.pf`** (one row per HRU; header and comment lines are skipped; HRUs
not listed are treated as non-permafrost). Columns:

| # | Name | Meaning | Unit |
|---|---|---|---|
| 1 | `hru` | HRU number | – |
| 2 | `pf_flag` | 1 = permafrost HRU, 0 = not | – |
| 3 | `pf_tmean_ann` | mean annual ground temperature (values ≥ 0 are replaced by −1.5) | °C |
| 4 | `pf_stefan_fac` | Stefan correction factor (first day of the thaw season) | – |
| 5 | `pf_alt_min` | winter thaw-depth floor | mm |
| 6 | `pf_geo_grad` | geothermal gradient | °C m⁻¹ |
| 7 | `pf_lambda_t` | thawed thermal conductivity | W m⁻¹ K⁻¹ |
| 8 | `pf_lambda_f` | frozen thermal conductivity | W m⁻¹ K⁻¹ |
| 9 | `pf_snow_lambda` | effective snow conductivity per unit SWE | W m⁻¹ K⁻¹ |
| 10 | `pf_kres` | residual frozen conductivity fraction | – |
| 11 | `pf_talik_flag` | 1 = treat HRU as a talik (optional; not tested) | – |
| 12 | `pf_boundary_res` | surface boundary-layer resistance | m² K W⁻¹ |
| 13 | `pf_aqu_thaw_min` | thaw depth at which aquifer recharge starts | mm |
| 14 | `pf_aqu_thaw_max` | thaw depth of full aquifer recharge | mm |
| 15–17 | `pf_cn_boost`, `pf_cn_thresh`, `pf_cn_exp` | read for compatibility with v5 files; not used in v6 | – |

Files with 9 to 17 columns are accepted; missing columns take default values.

**`calibration.cal`**: PF-module parameters can be changed with object type `pf`,
for example `pf_lambda_t`, `pf_lambda_f`, `pf_kres`, `pf_boundary_res`,
`pf_snow_basal`, `pf_aqu_thaw_min` and `pf_aqu_thaw_max`.

**`pf-output.ctl`** (optional): selects output HRUs and frequency,
`hrus = all | <list> | <number>` and `freq = <days>` (default: all HRUs, every 30 days).

## Outputs

| File | Contents |
|---|---|
| `pf_output.txt` | per HRU and output day: thaw depth (`ALT_mm`), permafrost-table layer, surface temperature, thawing degree-days, `pf_kres`, talik flag, `AQU_ACT` (always 1 since v6.0.3), ground-ice storage (`ICE_mm`) |
| `pf_energy_balance.txt` | per HRU and output day: change of enthalpy, boundary heat flux, heat carried by water, closure residual (J m⁻²), number of sub-steps and iterations, non-convergence flag |

`ICE_mm` must be included as a storage term when closing the water balance.

## Version history

The current version is **6.0.11b** (December 2026). Changes of each version are
described in `CHANGES_v6.0.*.md`.

## License

The PF-module is a modified version of SWAT+ and is distributed under the
GNU Lesser General Public License, version 2.1 (see `LICENSE`). Copyright and the
list of new and modified files are given in `NOTICE`.

## Citation

If you use the PF-module, please cite:

Alphonse, A. B., Osuch, M., Senbeta, T. B., & Hanselmann, N. (2026). Incorporating
a Permafrost Module (PF-module) into SWAT+ for Catchment-Scale Hydrological
Modelling in Cold Regions. *Environmental Modelling & Software* (submitted).

## Contact

Abhishek Bamby Alphonse, Institute of Geophysics, Polish Academy of Sciences,
Warsaw, Poland. balphonse@igf.edu.pl

## SWAT+ documentation

[SWAT+ source documentation](https://swat-model.github.io/swatplus) ·
[SWAT+ input/output documentation](https://swatplus.gitbook.io/docs) ·
[SWAT at TAMU](https://swat.tamu.edu) ·
[SWAT+ on GitHub](https://github.com/swat-model/swatplus)
