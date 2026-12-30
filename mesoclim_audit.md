# mesoclim audit

Last updated 30 December 2026. This file lists open actions only. What has been done is recorded in the revision history at the end.

---

## 1. Setup and structure

**Package:** `mesoclim` 0.1.1 (GPL-2). It downscales coarse climate data (UKCP18 RCM 12 km, ERA5 0.25°) to sub-km resolution and from daily to hourly, with bias correction against HadUK-Grid. The target is GitHub plus a pkgdown site, not CRAN.

**Repository:** `https://github.com/ilyamaclean/mesoclim`.

| Branch | Role |
|---|---|
| `main` | Active development |
| `gh-pages` | pkgdown site output, written by `pkgdown::deploy_to_branch()` |
| `old_ver` | Old `main` before 10 Sept 2026 |
| `dev` | Superseded; everything is merged into `main` |

**Local only (gitignored):**
- `CLAUDE.md`, which holds the working guidance for Claude Code sessions.
- `docs/`, the pkgdown build output, now deleted locally.
- `analyses/`, `R_new/`, `raw_data_files/` and `extradocs/`. Don't save new files under `analyses/`.

This audit is kept in the repository root and committed so it can be shared. It's excluded from the package build via `.Rbuildignore`.

**Environment:**
- R 4.3.3 (arm64). Some CRAN packages now build from source; Rust is installed via Homebrew for `yaml12`, which `btw` needs.
- pandoc 3.10 comes from Positron, which `rmarkdown` picks up. The system pandoc at `/usr/local/bin` is 1.13.1 and too old for pkgdown.
- The `r-btw` MCP server gives Claude Code access to R documentation.

**Code layout:**
- `R/` holds 11 source files; see `CLAUDE.md` for what each file does.
- `src/mesoclimCpp.cpp` holds the Rcpp routines.
- `data/` holds 7 datasets, stored as wrapped SpatRasters that `read_climdata()` unwraps.
- `inst/extdata/` holds the sample NetCDF files, DTMs, HadUK observations and data-preparation scripts.
- `vignettes/` holds 4 vignettes, which are also the site articles. All run on package data at build time, except the downloads chunk in vignette 1 and the tiles example in vignette 2.

**Tests:** `devtools::test()` gives 83 passes and 1 skip, in `test-workerfunctions.R` and `test-tile_functions.R`.

---

## 2. Actions

### P0 — confirmed errors

These come from the 15 December 2026 optimisation review (`analyses/mesoclim_optimisation_review_AddTrees.md`, local only), rechecked against the code on `coastal-terravars` on 23 and 28 December 2026. The review's own ID is given in brackets. Line numbers are for `coastal-terravars` on 28 December 2026 and will drift as fixes go in. References [1]–[7] are listed in section 3.

**Evidence:** *Tested* = reproduced by running the package code on small grids. *Replicated* = the faulty lines were run on their own. *Read* = confirmed by reading the code only. This describes the evidence for the error; fixes other than E1, E2, E6–E12, E27 and E28 are untested proposals.

**Order of work:** E1, E2 and E7–E12 are fixed. Fix E3–E6 next, each with a regression test, and before recalibrating the coastal coefficients (action 2), because they change the outputs that calibration would use. The current tests all pass, so none of them catch these errors.

#### Errors that affect normal results

| ID | Problem | Functions to modify | Fix | Evidence |
|---|---|---|---|---|
| **E1** (SP-04) | **FIXED 30 Dec 2026.** Longwave elevation correction had the wrong sign. See *Resolution* below. | `lwdownscale()`, `spatialdownscale()` (`R/spatialdownscale.R`) | Rewritten to downscale sky emissivity | Tested; regression tests added |
| **E2** (a) | **FIXED 30 Dec 2026.** Clear-sky radiation was too high, most at low sun. See *Resolution* below. | `clearskyrad()` (`R/climatefunctions.R`); `clearskyradCpp()`, `clearskyraddCpp()` (`src/mesoclimCpp.cpp`); `swdownscale()`; `.cfcelev()` | Air mass, aerosol and dew point terms corrected; radiation above clear-sky kept | Tested; regression tests added |
| **E3** (T3) | **Hourly rain leaks between days.** Rain is interpolated between middays: daily totals of 10, 0, 0, 5, 0, 0 mm become 8.65, 1.15, 0.68, 3.75, 0.57, 0. | `prec_dailytohourly()` (`R/temporaldownscale.R:607`) | Stop-gap: `.daytohour(prec/24, Spline=FALSE)`. Method choice: action 1. | Tested |
| **E4** (T8) | **Extra wet days go to the driest days**, not the wettest as intended. Affects downscaled and bias-corrected rain. | `rainadjustv()` (`src/mesoclimCpp.cpp:709`), used through `rainadjustm()` by `precipdownscale()`, `precipcorrect()` and `precipcorrect_apply()` | Sort `rrain` in descending order | Tested |
| **E5** (SP-05) | **Dry periods give all `NaN` rain; runs under 10 timesteps fail.** 0/0 when a cell's total is zero, and a 10-step moving average on a shorter series. | `rainadjustv()` (`src/mesoclimCpp.cpp:731`); `.mav()` (`R/workerfunctions.R:72`), called at `R/spatialdownscale.R:759` and `R/biascorrect_functions.R:229, 298` | Return zeros if `rtot<=0` or `rsum==0`; limit the window to the series length | Tested |
| **E6** (T1) | **Hourly temperature jumps at midnight**, by up to 5.0 °C in Cornwall and 6.2 °C in Devon (ERA5 test, January–August 2024). See *Detail* below. | `hourlytempv()` (`src/mesoclimCpp.cpp:418`), `tempintdayCpp()` (`:356`) | Replace with one continuous curve across days. See the six steps below. | Tested; fix tested as an R prototype |
| **E7** (T2) | **FIXED 30 Dec 2026.** Cells used other cells' coordinates, cut to whole degrees: up to 3.2 °C error on a UK-wide test grid, 0.7 °C on the SW sample. | `temp_dailytohourly()` (`R/temporaldownscale.R`); `hourlytempm()` (`src/mesoclimCpp.cpp`) | Removed `t()`; `lat`/`lon` now `double`. The `t()` in `swrad_dailytohourly()` is correct: it matches its row-order `values()` call. | Tested; regression test added |
| **E8** (SP-02) | **FIXED 30 Dec 2026.** Daily diffuse radiation was wrong with `terrainshade=TRUE`: 94 against 134 W/m² from the hourly route in May. See *Resolution* below. | `swdownscale()`, daily branch | Uses the clear-sky fraction and weights hours by radiation | Tested; regression test added |
| **E9** (SP-07) | **FIXED 30 Dec 2026.** Hourly cold-air drainage was applied in the daytime, because `swrad=0` was hard-coded: 16% of 10:00–15:00 cell-hours qualified. See *Resolution* below. | `temphrly_downscale()`, `tempdaily_downscale()` (`R/spatialdownscale.R`) | Real `swrad` is used for hourly data; wind and test heights now match | Tested; regression tests added |
| **E10** (SP-06) | **FIXED 30 Dec 2026.** Wind direction lookup always missed on projected grids and fell back to an arithmetic mean of angles: wrong shelter sector on 2 of 31 days and 8.5% of hours in the sample, by up to 179°. | `winddownscale()` (`R/spatialdownscale.R`); `.tempcoastal()`, new `.centrewinddir()` (`R/workerfunctions.R`) | Interpolates east and north wind components at the centre of `dtmf`; uses their mean over the grid if missing. **Limitation:** one direction applies to the whole of `dtmf` or tile, so neighbouring tiles can differ by a sector, leaving a step at the join. | Tested; regression tests added |
| **E11** (SP-03) | **FIXED 30 Dec 2026.** Basins were wrongly merged on grids over 250 × 250 cells, affecting cold-air drainage. On `lizard50m.tif` there are now 689 basins, one per low point (554 before), and the largest covers 4% of the area (22% before). | `basindelin()` (`R/climatefunctions.R`) | Grids of any size are processed whole (2500 × 2500 cells in 7 s); the tiling functions and `renumberbasin()` are removed. **Recalculate any saved basin rasters** for grids over 250 × 250 cells. | Tested; regression tests added |
| **E12** (SP-19) | **FIXED 30 Dec 2026.** Sky view was wrong: 0.702 against 0.750 for an even 30° horizon, 0.838 against 0.750 for a valley. See *Resolution* below. | `calculate_terrain_shading()` (`R/climatefunctions.R`) | Averages cos² of the horizon angle over directions | Tested; regression test added |

#### E1, E2, E8, E9 and E12 resolution; E6 detail

**E1: longwave sign (fixed)**
- `lwdownscale()` now scales clear-sky emissivity by fine-scale temperature and humidity, keeping the coarse cloud effect (similar to TopoSCALE [2]). New arguments: `rh`, `rhf`, `tsf`.
- Longwave now changes by −2.9 W/m² per 100 m on the sample data, as observed in the Swiss Alps [1]; the old code gave +3.3.
- Longwave emitted by surrounding terrain is now included. Still to check: emissivity coefficients (action 3).

**E2: clear-sky radiation (fixed)**
- Air mass is `35/√(1224cos²z+1)`, matching standard values [3]; aerosol transmission is `0.935^m` [4, 5]; dew point is converted to °F for the water vapour term [6]. Night values are 0, and daily means use every minute.

| Zenith angle | Air mass, old | Air mass, new | Kasten & Young [3] | Clear-sky, old (W/m²) | Clear-sky, new (W/m²) | Old error |
|---|---|---|---|---|---|---|
| 0° | 1.00 | 1.00 | 1.00 | 1112 | 1066 | +4% |
| 60° | 1.00 | 2.00 | 1.99 | 555 | 469 | +19% |
| 70° | 1.00 | 2.91 | 2.90 | 379 | 288 | +31% |
| 80° | 0.99 | 5.68 | 5.59 | 191 | 110 | +74% |

- Daily mean at 50°N (W/m²), old → new: June 406 → 359; March 222 → 183; December 67 → 42.
- `swdownscale()` adds back radiation above the clear-sky value after the elevation adjustment, so totals are kept (99.7% of the ERA5 January sample). `.cfcelev()` limits fractions to 0.001–0.999 before its logit transform, so it works when every value is 0 or 1.
- Cloud-free ERA5 hours, January, zenith 71–84°: bias +26% → −13%, RMSE 54 → 27 W/m².
- **Still to check:** clear-sky values against summer observations; and `.cfcelev()`, whose empirical coefficients may have been fitted with the old clear-sky values.
- **Limit:** spreading January daily totals over hours isn't improved (RMSE 19.8 → 20.6 W/m²), because light under cloud is flatter through the day than clear-sky radiation.

**E6: hourly temperature jumps**

*Causes*
1. The trend towards the next day's minimum should start at sunset, but `lt + stt > dl` compares time of day with day *length*. It starts at about 16:00 with a 16-hour day and 08:00 with an 8-hour day, causing a step.
2. Hours before dawn should continue cooling from the previous day's sunset, but are calculated from the current day's maximum.
3. Each day is then rescaled separately to match its own minimum and maximum, so neighbouring days don't meet at midnight.

Starting the trend at sunset (`lt + stt > sr + dl`) fixes cause 1 only.

*Proposed method.* Build the whole series on one hourly axis, `t` = hours since 00 UTC on day 1. For each day `i`, `dl` (day length), `stt` (solar time offset) and `ng` (`ngtp`, sunset temperature as a fraction of the daily range) are calculated as now.

| Step | Calculation |
|---|---|
| 1. Times | `dawn = 24(i−1) + round(12 − dl/2 − stt)`; `sunset = 24(i−1) + 12 + dl/2 − stt`; `peak = round(dawn + rho/2)`, where `rho = π(sunset − dawn)/(π − asin(ng))`. Rounding puts the minimum and maximum exactly on an hour. |
| 2. Dawn to peak | `tmn + (tmx − tmn)·sin(π/2·(t − dawn)/(peak − dawn))` |
| 3. Peak to sunset | `tmn + (tmx − tmn)·sin(π/2 + (π/2 − asin(ng))·(t − peak)/(sunset − peak))`, ending at `Tss = tmn + (tmx − tmn)·ng` |
| 4. Sunset to next dawn | `tmn[i+1] + (Tss[i] − tmn[i+1])·f`, where `f = (exp(−c·u) − exp(−c))/(1 − exp(−c))`, `c = log(ng/srte)` and `u` runs from 0 at sunset to 1 at the next dawn. Use `f = 1 − u` if `c` is near 0. |
| 5. Midnight | Let `V` be the step 4 value at midnight, `lo = max(tmn[i], tmn[i+1])` and `hi = min(tmx[i], tmx[i+1])`. The target `B` is `V` limited to `lo`–`hi`, or `(lo + hi)/2` if `lo > hi`. Add `B − V`, scaled linearly from 0 at sunset to 1 at midnight and back to 0 at dawn. |
| 6. Limits | Limit each hour to its own day's `tmn`–`tmx`. This replaces the daily rescaling. |

Before the first dawn, use day 1's `Tss` 24 hours earlier; after the last sunset, cool towards the last day's own `tmn`.

*Test.* Daily minimum and maximum were taken from hourly ERA5 (January–August 2024, four land cells), the hours rebuilt, and the result compared with the original hours. All versions match the daily minimum and maximum exactly.

| Largest midnight step / hourly RMSE (°C) | Cornwall | Devon | Central Spain | Southern Spain |
|---|---|---|---|---|
| ERA5 | 1.3 / – | 2.2 / – | 4.1 / – | 4.2 / – |
| Current code | 5.0 / 0.96 | 6.2 / 1.10 | 4.9 / 1.25 | 4.3 / 1.12 |
| Switch at sunset only | 5.0 / 0.95 | 6.2 / 1.09 | 5.0 / 1.23 | 4.3 / 1.11 |
| **Proposed** | **0.7 / 0.88** | **0.9 / 1.03** | **1.4 / 1.23** | **1.6 / 1.18** |

- The main gain is continuity; hourly accuracy improves by about 7% in SW England, but is 5% worse in southern Spain. Real fronts passing at midnight are smoothed out.
- The `srte` default of 0.09 is still close to the best value for SW England.

*Implementation*
- Rewrite `hourlytempv()` to build the whole series, and delete `tempintdayCpp()`. This also removes the read past the end of `tmn` (`:432`). The arguments of `temp_dailytohourly()` don't change; update its `@details`.
- Not covered by the prototype: missing values, dawn falling on the previous UTC day (assign each dawn and peak to the UTC day it falls in), and polar day or night (`dl` of 24 or 0).
- Regression tests: exact daily minimum and maximum, a limit on midnight steps, the special cases above, and RMSE against the January ERA5 sample (`era5_sample.nc`; over 40 cells: current code 1.03 °C, prototype 0.92 °C).
- Results that will change: hourly temperature, humidity and longwave, and daily means (average bias in Cornwall −0.24 → −0.10 °C). Do this before recalibrating the coastal coefficients (action 2).

**E8: daily diffuse radiation (fixed)**
- `swdownscale()` now partitions hourly radiation using the clear-sky fraction, and spreads each daily mean over hours in proportion to clear-sky radiation.
- May sample: mean diffuse 94 → 134 W/m² (hourly route 134), RMSE 40.8 → 0.3 W/m². ERA5 January: RMSE 13.9 → about 4 W/m².

**E9: cold-air drainage (fixed)**
- Drainage needs negative net radiation and light wind: below about 1.1 m/s at 2 m for −60 W/m² at 10 °C. Hourly data now use real shortwave radiation; daily `tmin` keeps `swrad=0`, assuming it occurs at night.
- `.cad_conditions()` now uses the output temperature height (`thgto`), matching the wind it is given. For 1.5 m UKCP temperatures, this raises the wind limit by about 17%.
- **Limitations:**
  - Drainage is either fully on or off, so hourly temperatures can jump when conditions cross the threshold, and cold air doesn't build up overnight.
  - Conditions come from coarse-grid weather interpolated to the fine grid, so local wind shelter is ignored.

**E12: sky view (fixed)**
- Sky view is the mean of `1/(1+h²)` over directions, where `h` is the tangent of the horizon angle.

| Horizon | Exact | Old | New |
|---|---|---|---|
| 30° all round | 0.750 | 0.702 | 0.750 |
| 70° all round | 0.117 | 0.853 | 0.117 |
| Cliff, 60° on one side | 0.625 | 0.702 | 0.625 |
| Valley, 45° sides, open ends | 0.750 | 0.838 | 0.750 |

- `swdownscale()` has a new `skyview` argument, and `spatialdownscale()` passes its own. **Recalculate any saved sky view rasters.**

#### Errors for specific inputs

| ID | Problem | Functions to modify | Fix | Evidence |
|---|---|---|---|---|
| **E13** (T16) | **Data crossing a year boundary:** rasters fail and arrays are cut short (48 of 96 hours). | `pres_dailytohourly()` (`R/temporaldownscale.R:236–238`), `swrad_dailytohourly()` (`:382–384`), `wind_dailytohourly()` (`:558–566`) | Delete the year filters | Tested (pressure); read (others). `lw_dailytohourly()` fixed 30 Dec 2026 |
| **E14** (T7) | **Array wind input** comes back as a flat vector. | `wind_dailytohourly()` (`R/temporaldownscale.R:540`) | `out<-'array'`, not `'TRUE'` | Tested |
| **E15** (SP-08) | **Hourly tiled runs lose the last 23 hours** of each month (744 → 721). | `spatialdownscale_tiles()` (`R/tile_functions.R:111, 119`) | End each period at 23:59:59 | Tested |
| **E16** (T9) | **ERA5:** total (`msdwswrf`) and direct (`msdrswrf`) shortwave are swapped, `tme` isn't cut to the requested dates, and `msl` isn't cropped. | `era5toclimarray()` (`R/era5_functions.R:95, 101, 114–115`) | Swap the two; `tme<-tme[lyrs]`; crop `msl` | Read |
| **E17** (T10) | **`era5todaily()`** uses an undefined `era5files`, doesn't assign `a2` when `ssrd` is absent, assigns `a1` twice for diffuse, and `exists()` can find objects outside the function. | `era5todaily()` (`R/biascorrect_functions.R:469, 492, 532–533, 545`). Decide Q2 first: it may be deleted. | Correct the names and assignments | Read |
| **E18** (T13) | **ERA5 pressure is reduced for elevation twice.** `era5toclimarray()` returns surface pressure, but `pksealevel=TRUE` is the default: 90 kPa at 1000 m becomes 80 kPa. | `spatialdownscale()`, `spatialdownscale_tiles()` (default), `presdownscale()`, `era5toclimarray()`, `ukcp18toclimarray()` | Use one pressure convention for all inputs. `temporaldownscale()` also treats `pres` as surface pressure. | Tested |
| **E19** (SP-15) | **`patchsim=TRUE` fails** when there are fewer simulations than timesteps. | `.simpatch()` (`R/workerfunctions.R:390–411`) | Correct the number of simulations and the interpolation index | Tested |
| **E20** (SP-16) | **`tmin` > `tmax` check** misses inversions on some days, and fails when only some cells are inverted on every day. | `tempdaily_downscale()` (`R/spatialdownscale.R:132`) | `if (any(global(diurnal,"max",na.rm=TRUE)>0))` | Replicated |
| **E21** (T17) | **`checkinputs()`:** a typo (`min_teimstep`) fails on irregular timesteps, and the lower pressure limit uses the minimum elevation, so valid high-altitude pressure is rejected (84 kPa at 1500 m). | `checkinputs()` (`R/data_functions.R:190, 240`) | Correct the name; use `mxelev` for `mnp` | Tested |
| **E22** (SP-17) | **R `difprop()` treats solar altitude as zenith:** 0.25 against 0.84 from the C++ version at noon. The two versions also differ in the `sigma3` exponent. | `difprop()` (`R/climatefunctions.R:448`); `difpropCpp()` (`src/mesoclimCpp.cpp:229`) | `z <- 90 - .solalt(...)`; make the C++ term a power (`^0.834`) | Tested; `sigma3` read |
| **E23** (T12, SP-24) | **`tmin` equal to `tmax`** gives `NaN` for the day with raster input. `difpropmCpp()` reads outside its data for a single timestep. | `temp_dailytohourly()` (`R/temporaldownscale.R:69–71`); `difpropmCpp()` (`src/mesoclimCpp.cpp:320`) | Apply the vector input's 0.01 °C guard to rasters; test column 0 | Tested; `difpropmCpp()` read |
| **E24** (SP-22) | **Fallback wind call** passes heights as `wca` and `zi`. Only when `uzf` isn't supplied. | `temphrly_downscale()` (`R/spatialdownscale.R:277`) | Name the arguments: `zi=whgti, zo=thgto` | Read |
| **E25** (SP-23) | **SST gap filling:** the 5-cell fill overwrites the 2-cell fill. | `.spatinterp()` (`R/workerfunctions.R:200–203`) | Recalculate `s` before the 5-cell fill | Read |
| **E26** (T20) | **360-day calendar filling** interpolates rain, which can create false wet days. | `.fill_calendar_data()` (`R/ukcp_functions.R:171`) | Treat precipitation separately | Read |
| **E27** | **FIXED 30 Dec 2026.** Hourly `checkinputs()` paired times with the wrong cells, giving false warnings about shortwave radiation (188 of 576 ordinary values flagged). | `checkinputs()` (`R/data_functions.R`) | Times are repeated over cells | Tested; regression test added |
| **E28** | **FIXED 30 Dec 2026.** `Tpsdownscale()` never reprojected its input, so it failed when called directly with a grid in another coordinate system. | `Tpsdownscale()` (`R/climatefunctions.R`) | Reprojects `r` to match `dtmf` | Tested; regression test added |
| **E29** | **`get_dem()` assumes cell size is in metres.** A 0.25° grid requests zoom level 19 instead of about 3, so the download would be huge or fail. | `get_dem()` (`R/workerfunctions.R`) | Settle Q1 first. If kept, convert cell size to metres for longitude/latitude grids. | Zoom calculated; download not run |

#### Memory and speed

The causes were confirmed by reading the code. Except where noted, the figures are the review's and haven't been re-measured.

| ID | Problem | Functions to modify |
|---|---|---|
| **M1** (T4) | Clear-sky radiation is calculated for every cell and minute. Peak memory was about 18–21 copies of the minute-by-minute matrix (re-measured). Calculate it once per latitude and day. | `.clearskyraddaily()` (`R/workerfunctions.R:1165`); callers `swrad_dailytohourly()` and `checkinputs()` |
| **M2** | The whole period is held in memory: about 78 copies of the hourly grid for hourly input and 46 for daily. Process in blocks of time and write each to disk. | `spatialdownscale()`, `temporaldownscale()`, `spatialdownscale_tiles()` |
| **M3** | The memory check underestimates need by up to 46 times, and only warns. | `spatialdownscale()`, `temporaldownscale()` (`mem_info()` calls) |
| **M4** (SP-09) | One pass over the grid per basin; repeated for every tile and month. | `.cad_multiplier()` (`R/workerfunctions.R:728`), `.flowdir()`, `flowacc()` |
| **M5** (SP-10) | Sun position is calculated per cell and hour, with repeated matrix copies. | `clearskyradmCpp()`, `difpropmCpp()`, `solzenmCpp()` |
| **M6** (T6, T11) | Slow per-cell loops between daily and hourly. `int` indices overflow above 2³¹ values. | `.daytohour()`, `.hourtoday()`, `.ehr()`, `hourtodayCpp()` |
| **M8** (T15) | Searches the whole grid once per cell. | `biascorrect_apply()` (`R/biascorrect_functions.R:147`) |
| **M9** (T20) | Reads whole NetCDF variables before cropping. | `.nctoarray()` (`R/workerfunctions.R:980`) |

### P1 — correctness and methods

1. **Precipitation temporal downscaling.** `temporaldownscale()` → `prec_dailytohourly()` interpolates daily rain between middays, so it leaks into neighbouring days (E3).
   - Quick fix: give each hour 1/24 of its own day's total (E3).
   - Longer term: choose a realistic hourly method. `subdailyrain()` (Bartlett-Lewis / HyetosMinute approach) exists but isn't wired in. `HyetosMinute` isn't on CRAN or declared, and must be attached with `library()`.
   - Vignette 3's precipitation section is still marked "UNDER DEVELOPMENT".
2. **Tiling and coastal effect.** Full analysis and plan in `coastal_method.md`.
   - Coastal exposure only looks about 1.4 km upwind, crops `dtmm` to `dtmf`, and depends on the extent passed in. This is the likely cause of tile-boundary lines. Replacing it with the terravars method and precomputing exposure once per domain is in progress on branch `coastal-terravars` (plan phases 1–3).
   - After that, recalibrate the `.tempcoastal()` sea-weighting coefficients against observations (plan phase 4). Also review the mean-preserving correction: it's second order in the sea weight, and its blocks aren't aligned to `dtmc` cells.
   - `spatialdownscale_tiles()` merges overlaps with `merge()`, so the first tile's edge values win. Crop each tile's output to its core before merging.
   - Speed-ups for tiled runs (`coastal_method.md`, *Speed*): per-hour solar geometry in `swdownscale()`, parallel tiles, tile-outer loop order, and cropping inputs per tile.
   - Get vignette 2's tiles example working at an acceptable run time; it currently takes 2.5 minutes and has `eval=FALSE`.
   - Fix the floating-point noise in `inst/extdata/dtms/lizard50m.tif`'s extent (xmin `160000.000192`), which triggers the "tile size NOT divisible by resolution" warning.
3. **Longwave radiation.** Check the clear-sky emissivity coefficients in `.clearskyem()` (0.443 and exponent 1/8) against Konzelmann et al. (1994) [7]. Then decide the open question in vignette 3: whether to derive hourly downward longwave from net longwave by removing an upward longwave term based on hourly temperature.
4. **Tmean.** Decide when daily mean temperature can be `(tmax+tmin)/2` and when it must come from hourly temperatures. Vignette 2's humidity and longwave examples now use `(tmax+tmin)/2`, while the internal code uses `.hourtoday()`.
5. **Issue #7 / PR #8:** `subset_climdata()` returns an unbound `newdata` when the input is neither a SpatRaster nor a list. Review PR #8. The SpatRaster branch also pads the selection by ±1 month, which the list branch doesn't do; check that this is intended.
6. **Tests.** 3 of the 10 test files are empty stubs. Priorities are a regression test for each P0 fix, then tests for #7, `era5toclimarray()` (with and without `lsm`/`aoi`), `biascorrect_climdata()`, and a small `spatialdownscale()` / `temporaldownscale()` run on `ukcpinput`.
7. **Wind and precipitation fixes from `dev`.** These are merged, but `analyses/new_windz.R` and `analyses/new_precipdownscale.R` haven't been reviewed for further changes, and there are no tests for either.

### P1 — data and vignettes

8. **Data documentation and references.** Check that every dataset in `R/data.R` and every `inst/extdata` source has a correct description and citation (for example, `ukcp18sst` → Tinker et al. 2024).
9. **Geopotential → elevation.** Add a function to replace the inline conversion in vignette 1's ERA5 chunk. Check whether any other ancillary sources need it.
10. **Vignette 1:**
    - Where the UKCP `dtmc` comes from: it's cropped from `extdata/ukcp18rcm/orog_land-rcm_uk_12km_osgb.nc` (UKCP orography). Explain this in the text.
    - `dtmm`'s southern edge (y = 10,000) lies 2 km outside the snapped `dtmc` (y = 12,000).
    - Add an NCEP example.
    - Add humidity documentation.
    - Fill the draft gaps ("???", "link", "MORE", "`????`").
11. **Remaining vignette text:**
    - Vignette 2: the humidity section text is copied from the pressure section.
    - Vignette 3: "**CHECK**" notes on humidity and wind.
    - Vignette 4: statistics plots are labelled "obs−bc_model" but show raw future minus corrected data.
    - pkgdown warns about missing figure alt-text in all 4 vignettes.
12. **Broken example paths:**
    - `extdata/sst/…2018_gridT.nc` in the `.sea_to_coast` and `create_ukcpsst_data` examples should be `extdata/sst_sample/` (2020/2021).
    - `extdata/preprepdata/ukcp18rcm.Rds` (`R/ukcp_functions.R`) doesn't exist.
    - The `.cad_conditions` example uses the deleted `mesoclim::climdata` and a non-existent `$dtmc`.
13. **`inst/extdata/data_scripts/pkg_data_prep.R:33`** writes `dtmc` over `dtmf.tif`. It should write to `dtmc.tif`. Check whether the shipped `dtmf.tif` is correct.

### P2 — packaging and tidying

14. **`man/` is out of sync with roxygen.** `devtools::document()` changes 13 `.Rd` files and deletes 3 (`blend_tile_lists`, `climdata`, `mosaicblend`), which are currently published on the site as stale pages. Run it, commit, and redeploy.
15. **DESCRIPTION:**
    - Remove `abind` (unused).
    - Drop `raster` (one `brick()` call in `R/workerfunctions.R`). Its full import masks `lubridate::union/intersect/origin` and `magrittr::extract`.
    - Add `grDevices`, `graphics` and `stats` to `Imports` (they're used via `importFrom`).
    - Decide on `curl`/`elevatr`, which are only needed for `get_dem()` (see Q1).
16. **Exported dot-functions:** `.resample`, `.sea_to_coast`, `.spatinterp`, `.tempcad`, `.tempcoastal`, `.tmeinterp`. Either remove the dot or remove `@export`. Vignette 4 uses `.spatinterp()`.
17. **Apparently unused code** (verify before deleting): `.writenc`, `savenc`, `plotrain`, `.tempcad`; possibly `.cropnc`, `era5todaily`, `wet`. Keep `rainadjustv` (called by `rainadjustm` in C++) and `.clearskyraddaily` (called by `swrad_dailytohourly()` and `checkinputs()`); both were listed here by mistake.
18. **Unused data:**
    - `era5sst` (dataset).
    - `inst/extdata`: `era5/data_stream-*.nc` (0.8 MB), `dtms/era5lsm.tif` (1.6 MB), `dtms/era5dtmc.tif`, `dtms/shap_dtm1km.tif`, `dtms/altnaharra_1km.tif`, `haduk/altnaharra_wind_2020.tif` and `haduk/shap_rain_*`.
    - `dtms/era5dtm.tif` is now used only in examples.
19. **Missing `\examples`** in 27 `.Rd` files, including all bias-correction functions, `subset_climdata`, `landfill_climdata` and `calculate_windcoeffs`.

### Infrastructure

20. **Turn on GitHub Pages** (repo admin needed): Settings → Pages → Deploy from branch `gh-pages` / root. The site is deployed but returns 404 (`has_pages: false`).
21. **CI:** `usethis::use_github_action("check-standard")` and `use_github_action("pkgdown")`.
22. **Repository size:** `.git` is about 458 MB of history (old `climdata.rda`, `docs/`, `.o` files). Consider `git filter-repo` before any publication.
23. **Housekeeping:**
    - Delete the `dev` branch (local and remote) once it's no longer needed.
    - Review and drop the 3 stashes.
    - `analyses/issues_code.R` depends on deleted datasets.

### Open questions

- **Q1:** Keep `get_dem()` (and `curl`/`elevatr`), or delete it in favour of `microclimdata::dem_download()`?
- **Q2:** Keep or delete `.tempcad`, `era5todaily` and `landfill_climdata`? The last is exported and documented but has no example or caller.
- **Q3:** Should any `analyses/` scripts become articles or tests?
- **Q4:** Who owns the repo and site going forward (`ilyamaclean` vs `jrmosedale`)? This affects Pages activation and CI.

---

## 3. References

1. Marty, C., Philipona, R., Fröhlich, C. & Ohmura, A. (2002). Altitude dependence of surface radiation fluxes and cloud forcing in the Alps: results from the Alpine Surface Radiation Budget network. *Theoretical and Applied Climatology* 72, 137–155. <https://doi.org/10.1007/s007040200019>. Source of the −2.9 W/m² per 100 m gradient (annual mean, 370–3580 m).
2. Fiddes, J. & Gruber, S. (2014). TopoSCALE v.1.0: downscaling gridded climate data in complex terrain. *Geoscientific Model Development* 7, 387–405. <https://doi.org/10.5194/gmd-7-387-2014>.
3. Kasten, F. & Young, A. T. (1989). Revised optical air mass tables and approximation formula. *Applied Optics* 28, 4735–4738. <https://doi.org/10.1364/AO.28.004735>. The values in E2 were calculated from their formula.
4. Duchon, C. E. & O'Malley, M. S. (1999). Estimating cloud type from pyranometer observations. *Journal of Applied Meteorology* 38, 132–141. Describes the clear-sky model, with aerosol transmission as a power law in air mass and a base of 0.935.
5. Meyers, T. P. & Dale, R. F. (1983). Predicting daily insolation with hourly cloud height and coverage. *Journal of Climate and Applied Meteorology* 22, 537–545. Cited by [4] as the origin of the aerosol term.
6. Crawford, T. M. & Duchon, C. E. (1999). An improved parameterization for estimating effective atmospheric emissivity for use in calculating daytime downwelling longwave radiation. *Journal of Applied Meteorology* 38, 474–480. Uses a related clear-sky model; possibly also useful for action 3.
7. Konzelmann, T. et al. (1994). *Global and Planetary Change*. Used in `lwdownscale()`; citation and coefficients not yet checked. Sedlar & Hock (2009, <https://doi.org/10.5194/tc-3-75-2009>) fitted 0.4393 and 1/7.

**Still to check:** [1] and [2] were checked from their abstracts, and [3]–[6] from search extracts and citations, not the full papers. Before citing them in the package help, check the exact air mass and aerosol equations in [4] or [5]. The numerical checks in E2 don't depend on this.

---

## Revision history

| Date | Summary |
|---|---|
| 2026-09-09 | Initial static audit of `dev` @ `eea5324`. |
| 2026-09-10 | Work on `claude/funny-goodall`, then fast-forwarded to `main`: basin delineation rewritten in C++ (O(N log N)); redundant helpers removed; `climdata` (39 MB) replaced by `bcmodel_list`; vignettes moved to `vignettes/`; dot-function exports cleaned; `.Rbuildignore`/`.gitignore` updated; `dev` merged (wind and precipitation fixes, `landfill_climdata`); pkgdown config rewritten and site deployed to `gh-pages`; README fixed; `old_ver` created. |
| 2026-09-24 | Local checkout moved from `dev` to `main`. `btw` MCP set up (Rust installed). `era5toclimarray()` fixed: missing `lsm`, cropping without `aoi`, CRS84/EPSG:4326 resampling shift (`6af9311`). All four vignettes made to run on package data (`4791e6a`). Site rebuilt and pushed to `gh-pages`. |
| 2026-09-25 | Audit restructured into setup / open actions / history; to-dos from `to_dos.md` merged in; audit moved to repository root. Tinker et al. (2024) SST reference and typo fixes added to vignettes. `claude/funny-goodall` worktree and branch deleted. |
| 2026-09-30 | terravars coastal exposure, precomputed once per domain, implemented on branch `coastal-terravars` (plan phases 1–3; see `coastal_method.md`). `.resample()` uses BIGTIFF (issue #6, `05b8b00`). `create_overlapping_tiles()` edge cases fixed, with tests (`b9c79e3`). `coastal_method.md` added: coastal method analysis, comparison with microclima/terravars, and implementation plan (`d7ebe55`). |
| 2026-10-01 | `ukcpinput`, `ukcpfuture` and `bcmodel_list` extended from 3 × 3 to 4 × 3 cells (x 144000–192000) so they cover all of `lizard50m.tif`; reproducible via new `data-raw/ukcp_sample_data.R`. Dataset docs corrected (daily not hourly, `land-rcm`, actual variable list, `bcmodel_list` fitted for May 2018). |
| 2026-12-28 | Added the "P0 — confirmed errors" section (E1–E26, M1–M9) from the 15 December optimisation review, rechecked against `coastal-terravars`, with the functions to modify and references for the longwave and air mass errors. Corrected actions 1 (rain is interpolated, not spread evenly), 6 (test file count) and 17 (`rainadjustv` and `.clearskyraddaily` are in use). No package code changed. |
| 2026-12-30 | E1 fixed: `lwdownscale()` rewritten, `spatialdownscale()`, vignette 2 and help page updated, regression tests added in `test-spatialdownscale.R`. |
| 2026-12-30 | `lw_dailytohourly()` now uses the same clear-sky emissivity as `lwdownscale()` (shared `.clearskyem()`); `hrpres` argument and year filter (E13) removed; `.dewpoint()` deleted; vignette 3 and help page updated; tests added in `test-temporaldownscale.R`. |
| 2026-12-30 | E7 fixed: `temp_dailytohourly()` uses each cell's own exact coordinates; regression test added in `test-temporaldownscale.R`. |
| 2026-12-30 | E6: added a tested proposal for a continuous temperature curve across days. No package code changed. |
| 2026-12-30 | E2, E8, E12 and M7 fixed: `clearskyrad()` and its C++ version, `swdownscale()` (new `skyview` argument), `.cfcelev()` and `calculate_terrain_shading()`; help page updated; tests added in `test-climatefunctions.R` and `test-spatialdownscale.R`. |
| 2026-12-30 | E9 fixed: `temphrly_downscale()` uses real shortwave radiation for cold-air drainage, and both temperature functions test wind at the matching height; limitations noted; tests added in `test-spatialdownscale.R`. |
| 2026-12-30 | E11 fixed: `basindelin()` no longer tiles large grids; `.basindelin_big()`, `.docolumn()`, `.basinmosaic()` and `renumberbasin()` removed; tests added in `test-climatefunctions.R`. |
| 2026-12-30 | E10 fixed with a shared `.centrewinddir()`; E27 (`checkinputs()`) and E28 (`Tpsdownscale()`) found and fixed; E29 (`get_dem()`) added; help page updated; tests added in `test-spatialdownscale.R`, `test-data_functions.R` and `test-climatefunctions.R`. |
