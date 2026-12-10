<p align="center">
  <img src="assets/banner.svg" alt="xnav-india — Autonomous Relativistic X-Ray Pulsar Navigation Engine" width="100%">
</p>

<h1 align="center"><code>xnav-india</code></h1>

<p align="center">
  <strong>Rust autonomous X-ray pulsar navigation (XNAV) engine, 7-pulsar wrapped-MSP integer-cycle resolver, causal 8-state UKF, and embedded offline console validated on archival ISRO AstroSat telemetry and deep-space simulations.</strong>
</p>

<p align="center">
  <a href="https://doi.org/10.5281/zenodo.25067474"><img src="https://zenodo.org/badge/DOI/10.5281/zenodo.25067474.svg" alt="DOI"></a>
  <a href="https://github.com/meural-operator/xnav-india/actions/workflows/ci.yml"><img src="https://github.com/meural-operator/xnav-india/actions/workflows/ci.yml/badge.svg" alt="CI"></a>
  <a href="LICENSE-MIT"><img src="https://img.shields.io/badge/license-MIT%20%2F%20Apache--2.0-blue.svg" alt="License: MIT OR Apache-2.0"></a>
</p>

---

## Overview

Deep-space missions beyond Geostationary Orbit — cislunar transfers (**Chandrayaan**), Sun–Earth L1 halo orbits (**Aditya-L1**, `1.5M km`), and interplanetary cruises (**Mangalyaan Mars**, `> 1.2 AU`) — rely on Earth-based DSN/IDSN radiometric tracking subject to `21–43 min` round-trip light-time delays, solar conjunction blackouts, $R^{-2}/R^{-4}$ link attenuation, and `10–30 ppb` onboard OCXO clock drift (`259–777 km/day` equivalent range drift).

`xnav-india` implements an autonomous X-ray pulsar navigation solver and simulator as a **standalone Rust binary (`xnav`, `~5.1 MB`)** built on [`astrosat-rs`](https://github.com/meural-operator/astrosat-rs) (`astrosat-fits`, `astrosat-core`, `astrosat-laxpc`) and linked only against standard system libraries (`libc`, `libm`, `libgcc_s`):

- **Strict Orbit-File Isolation:** Real flight runs ingest AstroSat Level-2 FITS events (or reduce raw LAXPC Level-1 directories in-process via `astrosat-laxpc`), geocenter photons via JPL DE405 with $\mathbf{r}_{\mathrm{sc}} = \mathbf{0}$, fold strictly against external radio pulsar ephemerides (Jodrell Bank `crab2.txt` or TEMPO2 `.par`), and re-fold / refine spin frequency $f_0$ exclusively along the converged blind trajectory. The withheld `.orb` file is used only for post-convergence error evaluation.
- **7-Pulsar Wrapped-MSP Integer-Cycle Resolver:** Resolves multi-cycle phase ambiguities across wrapped millisecond pulsars (`1.558–151.582 ms`) from `500–2,500 km` initial position offsets and `0 µs` initial clock knowledge. Including `PSR J0030+0451` breaks the 6-pulsar `5,384 km` lattice near-resonance from $\chi^2_6 = 1.61$ to **$\chi^2_7 = 768.5$ (`27.7σ`)** (`3D PDOP = 1.263`, `4D GDOP = 1.683`).
- **Causal 8-State Positive-Weight UKF:** Propagates $[\mathbf{r}_{\mathrm{sc}}, \mathbf{v}_{\mathrm{sc}}, b_c, \dot{b}_c]^\top \in \mathbb{R}^8$ under `RK4` $J_2\text{--}J_4$ + drag / Earth–Moon 3-body / heliocentric dynamics with a 17-point positive-weight Julier–Uhlmann unscented transform ($W_0 = 0.20, W_{1\dots 16} = 0.05 > 0$), Joseph-stabilized updates, strictly causal acquisition-to-UKF handoff (`k >= n_acq`), and 2-DOF Mahalanobis $\chi^2$ cosmic-ray spike gating.
- **Embedded Offline Console (`xnav ui`):** Local web interface compiled into the `xnav` binary (`tiny_http` + HTML5 Canvas; no Node, Python, or external CDNs) for interactive orbit reconstruction, phase-time waterfall comparison, UKF error envelopes, and Mollweide constellation GDOP / SWaP exploration.

---

## Quickstart

### Prerequisites
Only a Rust toolchain (`rustc >= 1.88` + `cargo` via [rustup.rs](https://rustup.rs)) — **no C/C++/Fortran scientific libraries required**.

### Install (No `sudo` Required)

```bash
git clone https://github.com/meural-operator/xnav-india.git
cd xnav-india

# Installs to $HOME/.local/bin/xnav and verifies shared-library linkage + offline smoke checks
./scripts/install.sh

# Or build directly with Cargo
cargo build --release -p xnav-cli
./target/release/xnav --help
```

---

## XNAV-India Flight Dynamics Console (`xnav ui`)

Launch the embedded offline browser dashboard directly from the `xnav` binary:

```bash
# Starts XNAV-India Mission Control at http://127.0.0.1:8090/
xnav ui

# Optional: point auto-discovery at a local AstroSat data & JPL DE405 directory or custom port
xnav ui --data-root /path/to/astrosat/data --port 8090
```

- **ISRO Flight Telemetry Tab:** Run blind zero-`.orb` LAXPC or CZTI flight fixes (`50–1,000 km` perturbation slider, Pass-2 orbit-aided re-folding, unbinned Photon-MLE, strict synthetic-template toggle), inspect 3D orbital reconstruction, drag the interactive **Before (Roemer S-wave) / After (XNAV Lock)** phase-time waterfall wipe, and inspect Roemer/Doppler curves and post-fit CRLB residuals.
- **Deep-Space Autonomy Tab:** Simulate **Mangalyaan Mars (`1.22 AU`)**, **Aditya-L1 (`1.5M km`)**, **Chandrayaan Cislunar**, and **AstroSat Multi-Pulsar LEO** under 100% DSN blackout with adjustable aperture (`100–6,000 cm²`), dwell duration, blind cold-start error, and injected `15σ` cosmic-ray spikes.
- **Constellation & SWaP Tab:** Interactive Mollweide equal-area ICRS sky map, customizable pulsar beacon selection, live `3D PDOP` / `4D GDOP` / CRLB readout, and `100 → 6,000 cm²` hardware SWaP scaling curves.

---

## CLI Usage

Every subcommand supports `--json` (structured machine-readable output) and `--help`.

<details open>
<summary><strong>Flight Telemetry Solving, Deep-Space Simulation, Monte Carlo &amp; GDOP Examples</strong></summary>

```bash
# 1. List the built-in navigation pulsar catalog (SEXTANT MSPs + AstroSat Crab flight beacons)
xnav catalog

# 2. Compute 3D PDOP, 4D GDOP, and per-pulsar photon Cramér–Rao Lower Bounds
xnav gdop --obs-sec 3600 --area-cm2 1800

# 3. Blind zero-.orb AstroSat Crab LAXPC solve (Pass-2 re-fold + unbinned Photon MLE)
xnav solve \
  --input /path/to/crab_laxpc_9000000252/level2.event.fits \
  --ephem /path/to/JPLEPH.405 \
  --truth-orb /path/to/AstroSat.orb \
  --pulsar "Crab Pulsar (Jan 2016)" \
  --slice-sec 60 --min-photons 20000 \
  --init-pos-err-km 500 --init-vel-err-ms 50 \
  --photon-mle \
  --output ./laxpc_mle.json

# 4. Strict standalone flight solve with NO --truth-orb file (explicit initial state vector)
xnav solve \
  --input /path/to/crab_laxpc_9000000252/level2.event.fits \
  --ephem /path/to/JPLEPH.405 \
  --pulsar "Crab Pulsar (Jan 2016)" \
  --strict-blind \
  --init-state "-2235.627,6220.873,1001.893,-6.981557,-2.827928,0.086660"

# 5. Cross-instrument hard X-ray AstroSat CZTI solve (20–100 keV, 180 s slices, strict blind)
xnav solve \
  --input /path/to/AS1C04_007T02_9000002432cztM0_level2_quad_clean.evt \
  --ephem /path/to/JPLEPH.405 \
  --truth-orb /path/to/AS1C04_007T02_9000002432czt_level1.orb \
  --pulsar "Crab Pulsar (Oct 2018)" \
  --emin 20 --emax 100 --slice-sec 180 --min-photons 8000 \
  --init-pos-err-km 500 --init-vel-err-ms 50 \
  --strict-blind \
  --output ./czti_strict_blind.json

# 6. Direct raw AstroSat LAXPC Level-1 directory -> Level-2 reduction -> blind orbit fix
xnav solve \
  --input /path/to/20160107_G02_010T01_9000000252_level1/laxpc/01509 \
  --caldb /path/to/caldb/laxpc \
  --ephem /path/to/JPLEPH.405 \
  --pulsar "Crab Pulsar (Jan 2016)" \
  --init-pos-err-km 500

# 7. Strictly causal deep-space simulation under 100% DSN blackout & wrapped MSP phases
#    Scenarios: leo | lunar | aditya_l1 | mars
xnav simulate --scenario mars --area-cm2 1800 --init-pos-err-km 2500 --outliers 3 --output ./mars_sim.json

# 8. Rayon-parallelized N-seed randomized 3D Monte Carlo statistical verification
xnav monte-carlo --scenario mars --trials 50 --area-cm2 1800 --output ./mars_mc50.json

# 9. Independent raw-FITS .orb & Jodrell Bank crab2.txt verification (zero shared solver code)
python3 verification/verify_independent.py \
  --report-json ./laxpc_mle.json \
  --orb /path/to/AstroSat.orb \
  --label "AstroSat Crab LAXPC (Photon MLE)"
```

</details>

---

## Flight Telemetry & Deep-Space Validation

Full methodology, mathematical derivations, ablations, international space-agency comparisons, and scope limitations are documented in the **[XNAV-India Technical Report](docs/technical_report.md)**.

### 1. Archival ISRO AstroSat Flight Telemetry (`LAXPC` & `CZTI`, Without `.orb` Input)

| Flight Experiment / Solver Mode (No `.orb` Input) | Instrument & ObsID | Initial Offset Prior | Radial RMS (`km`) | LOS RMS (`km`) | 3D RMS (`km`) | Best 3D (`km`) | Post-Fit TOA (`µs`) | Median CRLB (`µs`) | Blind $f_0$ vs JB (`ppb`) | Runtime (`s`) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Blind Re-Fold + Unbinned Photon MLE (DE405)** | LAXPC `9000000252` (`25.81M` ph) | `500 km / 50 m/s` | **`1.16`** | **`4.73`** | **`15.38`** | **`11.99`** | `14.1` | `12.5` | `-4.65` | `5.66` |
| **Strict Synthetic-Template Blind (DE405)** | LAXPC `9000000252` (`25.81M` ph) | `500 km / 50 m/s` | **`2.28`** | **`6.71`** | `24.81` | `16.56` | `15.1` | `17.6` | **`+2.88`** | `4.04` |
| **Large-Offset Cold Start (`166×` Radial Compression)** | LAXPC `9000000252` (`1.25` orb) | **`1,000 km / 80 m/s`** | **`6.01`** | `20.13` | `40.64` | `19.48` | `13.4` | `12.5` | `+5.74` | `3.80` |
| **Cross-Instrument Hard X-Ray Strict Blind (`20–100 keV`)** | CZTI `9000002432` (`2.22M` ph) | `500 km / 50 m/s` | **`66.87`** | `126.85` | `154.15` | `99.57` | **`228.6`** | `214.7` | `+25.49` | `2.33` |
| **Cross-Instrument Hard X-Ray Blind Self-Template** | CZTI `9000002432` (`976 cm²`) | `500 km / 50 m/s` | `70.97` | `144.81` | `169.77` | `105.85` | **`170.7`** | `134.7` | **`+22.24`** | `2.27` |

- **Independent Raw-FITS `.orb` Parity:** Audited with the standalone zero-dependency binary parser in [`verification/verify_independent.py`](verification/verify_independent.py) — Radial RMS agrees with official ISRO `.orb` telemetry to **`0.0001–0.0007 km` (`10–70 cm`)**, recovering semi-major axis to **$\Delta a = +0.52\text{ km}$ (`0.0074%`)** on LAXPC and **$\Delta a = +0.75\text{ km}$ (`0.011%`)** on CZTI.
- **Genuinely Blind Spin Frequency ($f_0$):** Measured strictly post-convergence from photons barycentered with the blind solved trajectory, matching the official **Jodrell Bank Monthly Crab Ephemeris (`crab2.txt`)** to **`+2.88` / `-4.65 ppb`** (LAXPC Jan 2016) and **`+22.24` / `+25.49 ppb`** (CZTI Oct 2018).

<p align="center">
  <img src="assets/report_fig1_flight_laxpc.png" alt="Real AstroSat Crab LAXPC Flight Orbit Recovery — 42.2x Phase Coherence Snap and 1.16 km Radial Lock" width="100%">
</p>

### 2. 200-Trial Causal Deep-Space Monte Carlo & Aperture Trade (Simulated)

All `200` randomized 3D simulation trials (`4 × 50` seeds, `1,800 cm²` optics, wrapped `1.558–151.582 ms` pulsar phases, `0 µs` initial clock knowledge, causal handoff with zero data double-counting, idealized zero force-model mismatch and zero slew dead-time baseline):

| Mission Regime (`50` Randomized 3D Seeds Each) | Arc & Dwell (`Acq + UKF`) | Blind 3D Init | Cycle-Lock Rate | Final 3D Median (`km`) | Final 3D `P90 / P95 / Max` (`km`) | Best 3D Median (`km`) | Velocity RMS Median (`m/s`) | Clock Error $|\Delta b_c|$ Median (`µs`) | `15σ` Spikes Rejected |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **AstroSat 7-Pulsar LEO** | `4.08 hr` (`21 + 28 × 5m`) | `500 km / 40 m/s` | **`50 / 50` (`100.0%`)** | **`6.89`** | `11.70 / 15.12 / 17.96` | **`3.07`** | `10.77` | **`6.3`** | **`100 / 100`** |
| **Chandrayaan Cislunar 3-Body** | `24.5 hr` (`14 + 35 × 30m`) | `1,200 km / 25 m/s` | **`50 / 50` (`100.0%`)** | **`11.55`** | `27.46 / 36.07 / 44.97` | **`2.97`** | `0.77` | **`6.0`** | **`100 / 100`** |
| **Aditya-L1 Halo (`1.5M km`)** | `32.7 hr` (`28 + 21 × 40m`) | `1,500 km / 20 m/s` | **`50 / 50` (`100.0%`)** | **`9.96`** | `22.54 / 23.13 / 32.99` | **`3.02`** | `0.28` | **`5.0`** | **`100 / 100`** |
| **Mangalyaan Mars (`1.22 AU`)** | `63.0 hr` (`28 + 35 × 60m`) | `2,500 km / 30 m/s` | **`50 / 50` (`100.0%`)** | **`6.66`** | `18.13 / 21.13 / 30.52` | **`1.82`** | **`0.13`** | **`5.3`** | **`150 / 150`** |
| **Combined 4-Mission Campaign** | `4.1–63.0 hr` (Causal) | `500–2,500 km` | **`200 / 200` (`100.0%`)** | **`6.7–11.6`** | `194/200 < 30 km` (`97.0%`) | **`1.8–3.1`** | `0.13–10.8` | **`5.0–6.3`** | **`450 / 450` (`0` false)** |

| Deterministic Deep-Space Autonomy & Clock Calibration | 200-Trial Causal Monte Carlo & Lattice Alias Spectrum |
| :---: | :---: |
| <img src="assets/report_fig4_deepspace_deterministic.png" alt="Strictly Causal Deep-Space Deterministic Trajectories and Zero-Sync Clock Recovery" width="100%"> | <img src="assets/report_fig5_monte_carlo_200.png" alt="200-Trial Strictly Causal Randomized 3D Monte Carlo Verification and Lattice Alias Spectrum" width="100%"> |

<p align="center">
  <img src="assets/report_fig6_benchmarks_swap.png" alt="Independent Ground-Truth Audit, International Space-Agency Benchmarks, and 50-Seed Mars MC SWaP Aperture Cliff" width="100%">
</p>

> [!NOTE]
> Read the complete analysis — including the `50 → 1,000 km` Lost-in-Space stress sweep, single-pulsar RTN rank-deficiency mechanics, 6- vs 7-pulsar integer-lattice geometry, international flight benchmarks (NASA SEXTANT, Insight-HXMT, Tiangong-2 POLAR), and the `50 → 6,000 cm²` Barankin SWaP cliff (`200 cm²` minimum standalone zero-sync aperture) — in **[docs/technical_report.md](docs/technical_report.md)**.

---

## Architecture (3 Crates + Independent Verifier)

| Component | Responsibility | Entry Point |
| :--- | :--- | :--- |
| `xnav-core` | Pure-Rust XNAV physics engine: JPL DE405 geocentric barycentering, Taylor FFT & unbinned Photon-MLE TOAs, `RK4` $J_2\text{--}J_4$ + drag / 3-body / heliocentric dynamics, 9-branch velocity & sharp-basis integer-cycle lattice resolver, causal 8-state positive-weight UKF, TEMPO2 `.par` parser, GDOP/CRLB calculator, and Rayon-parallel deep-space & Monte Carlo simulator | [`crates/xnav-core`](crates/xnav-core/src/lib.rs) |
| `xnav-ui` | Zero-dependency embedded HTTP server (`tiny_http`) & 100% offline Flight Dynamics Console SPA (3D orbital viewport, before/after phase waterfall wipe, UKF error envelope, Mollweide sky map & SWaP curve) | [`crates/xnav-ui`](crates/xnav-ui/src/lib.rs) |
| `xnav-cli` | Unified `xnav` CLI (`solve`, `simulate`, `monte-carlo`, `gdop`, `catalog`, `ui`) with `--json` structured telemetry output and in-process raw LAXPC Level-1 reduction via `astrosat-laxpc` | [`crates/xnav-cli`](crates/xnav-cli/src/main.rs) |
| `verify_independent.py` | Standalone zero-dependency binary FITS `BINTABLE` `.orb` parser & Jodrell Bank `crab2.txt` cross-checker (zero shared solver or `astrosat-rs` code) | [`verification/verify_independent.py`](verification/verify_independent.py) |

---

## Data & Ephemerides

`xnav-india` bundles **zero** mission telemetry, orbit files, or ephemeris archives. All simulations (`simulate`, `monte-carlo`, `gdop`, `catalog`) and unit tests run 100% offline out of the box; to reproduce the real AstroSat flight telemetry benchmarks, obtain the public archival data from the official portals below:

1. **ISRO AstroSat Archival Observations ([ISSDC AstroBrowse](https://astrobrowse.issdc.gov.in/astro_archive/archive/Home.jsp)):**
   - **LAXPC Crab Pulsar (Jan 2016):** ObsID `9000000252` (reduce raw Level-1 to `level2.event.fits` + `AstroSat.orb` directly via `xnav solve` or [`astrosat-rs`](https://github.com/meural-operator/astrosat-rs)).
   - **CZTI Crab Pulsar (Oct 2018):** ObsID `9000002432` (`*_quad_clean.evt` + `aux/aux1/*czt_level1.orb`).
2. **External Radio Pulsar Ephemeris:**
   - Official **Jodrell Bank Observatory Crab Pulsar Monthly Ephemeris** ([`crab2.txt`](https://www.jb.man.ac.uk/~pulsar/crab/crab2.txt)), or any custom TEMPO2 `.par` file via `--par`.
3. **JPL DE405 Solar System Ephemeris (Recommended for Real Flight Telemetry):**
   - Built-in analytical SSB fallback works offline with zero external files.
   - For sub-30 ns barycentric accuracy, download NASA HEASARC FITS `JPLEPH.405` from [heasarc.gsfc.nasa.gov/FTP/xte/calib_data/clock/bary/](https://heasarc.gsfc.nasa.gov/FTP/xte/calib_data/clock/bary/) or raw JPL binary `lnxp1600p2200.405` from [ssd.jpl.nasa.gov/ftp/eph/planets/Linux/de405/](https://ssd.jpl.nasa.gov/ftp/eph/planets/Linux/de405/).
4. **Upstream Telemetry & Barycentering SDK:**
   - Powered by pinned [`astrosat-rs`](https://github.com/meural-operator/astrosat-rs) (`astrosat-fits`, `astrosat-core`, `astrosat-laxpc`).

---

## Running Tests & Verification

```bash
# Full offline unit, dynamics, UKF, deep-space simulation, and embedded UI HTTP tests
cargo test --workspace

# Strict formatting, Clippy (zero warnings), and rustdoc verification
cargo fmt --all --check
cargo clippy --workspace --all-targets -- -D warnings
cargo doc --workspace --no-deps

# End-to-end verification script (fmt, clippy, tests, release build, ldd audit, CLI & synthetic checks)
./scripts/verify_all.sh
```

---

## Acknowledgments

This work builds upon public flight archives, specifications, and ephemerides from the **Indian Space Research Organisation (ISRO)** AstroSat mission, the **Indian Space Science Data Centre (ISSDC)**, the **TIFR LAXPC** and **CZTI Payload Operations Centre** (IUCAA, TIFR, PRL, VSSC) teams, **NASA HEASARC** (`JPLEPH.405` and OGIP FITS standards), the **NASA NICER / SEXTANT** team for benchmark millisecond pulsar navigation literature, and the **Jodrell Bank Centre for Astrophysics** for the public Crab Pulsar monthly radio ephemeris (`crab2.txt`).

---

## Citation

If you use `xnav-india` in academic work or mission navigation studies, please cite it using [CITATION.cff](CITATION.cff) or the Zenodo archival record (Concept DOI [`10.5281/zenodo.25067474`](https://doi.org/10.5281/zenodo.25067474); `v0.1.1` DOI [`10.5281/zenodo.25067475`](https://doi.org/10.5281/zenodo.25067475)):

```bibtex
@software{musale2026xnavindia,
  author       = {Musale, Ashish Madhukar},
  title        = {xnav-india: Autonomous Relativistic X-Ray Pulsar Navigation for LEO, Cislunar \& Interplanetary Spacecraft},
  year         = 2026,
  publisher    = {Zenodo},
  version      = {v0.1.1},
  doi          = {10.5281/zenodo.25067474},
  url          = {https://doi.org/10.5281/zenodo.25067474}
}
```

---

## License

Dual-licensed under either **MIT** ([LICENSE-MIT](LICENSE-MIT)) or **Apache-2.0** ([LICENSE-APACHE](LICENSE-APACHE)), at your option.
