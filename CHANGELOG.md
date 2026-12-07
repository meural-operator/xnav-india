# Changelog

All notable changes to `xnav-india` will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [0.1.0] - 2026-12-07

### Added
- **3-crate pure-Rust workspace**: `xnav-core`, `xnav-cli`, and `xnav-ui`, powered by pinned [`astrosat-rs`](https://github.com/meural-operator/astrosat-rs) (`astrosat-fits`, `astrosat-core`, `astrosat-laxpc`).
- **Strict Zero-`.orb` Real-Flight XNAV Engine (`xnav-core`)**:
  - Geocentric JPL DE405 (and analytical fallback) Solar System barycentering (`r_sc = 0`), Taylor FFT and unbinned Photon-MLE sub-orbit TOA extraction, Pass-2 blind orbit-aided re-folding with curvature-bias elimination, and post-convergence genuinely blind spin-frequency measurement.
  - Validated on real ISRO AstroSat **LAXPC** (`ObsID 9000000252`, `25.81M` photons, **`1.16 km`** Radial RMS / `15.38 km` 3D RMS, `14.1 µs` TOA RMS vs `12.5 µs` CRLB, `+2.88` to `-4.65 ppb` blind $f_0$ vs Jodrell Bank) and **CZTI** (`ObsID 9000002432`, `20–100 keV`, `66.87 km` Radial RMS, `1.06×` hard-X CRLB).
- **7-Pulsar Wrapped-MSP Integer-Cycle Resolver & Strictly Causal 8-State UKF**:
  - 9-branch anti-aliasing velocity/clock-drift lock plus sharp-basis 4D integer-cycle lattice search incorporating NASA SEXTANT's `PSR J0030+0451` (breaking the 6-pulsar `5,384 km` alias from $\chi^2_6 = 1.61$ to $\chi^2_7 = 768.5$ / `27.7σ`, `3D PDOP = 1.263`, `4D GDOP = 1.683`).
  - Positive-weight Julier–Uhlmann 17-point UKF (`W_0 = 0.20, W_i = 0.05 > 0`), `RK4` $J_2\text{--}J_4$ + drag / Earth–Moon 3-body / heliocentric dynamics, zero-double-counting acquisition handoff, coupled two-state clock process noise, and 2-DOF Mahalanobis $\chi^2$ cosmic-ray spike gating (`200/200` causal Monte Carlo cycle lock, `450/450` `15σ` spikes rejected).
- **Unified CLI (`xnav-cli`)**: `xnav solve`, `simulate`, `monte-carlo`, `gdop`, `catalog`, and `ui` with `--json` output and optional direct raw LAXPC Level-1 reduction.
- **Embedded Mission Control Console (`xnav-ui`)**: Zero-dependency offline browser dashboard (`tiny_http` + HTML5 Canvas) with 3D orbit reconstruction, interactive before/after S-wave phase-waterfall wipe, deep-space UKF convergence plots, and all-sky Mollweide GDOP/SWaP visualizer.
- **Independent Verification & Publication Report**: Standalone raw-FITS `.orb` + Jodrell Bank `crab2.txt` verifier (`verification/verify_independent.py`) and complete flagship technical report (`docs/technical_report.md`) with six 300-DPI figures.
