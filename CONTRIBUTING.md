# Contributing to `xnav-india`

Thank you for your interest in contributing to `xnav-india`!

## Prerequisites & Toolchain

- **Rust MSRV**: `1.88` or newer (`rustup` via [https://rustup.rs](https://rustup.rs)) with `rustfmt` and `clippy`.
- **Zero External C/Fortran/CDN Policy**: `xnav-india` builds into a standalone pure-Rust binary with zero external C/C++/Fortran scientific libraries (`cfitsio`, `heasoft`, `glog`, `pil`, `gfortran`, OpenSSL) and zero external CDN URLs in `xnav-ui` assets.
- **Strict Ground-Truth Isolation**: Any change to flight-telemetry ingestion, barycentering, pulse-template construction, re-folding, or spin-frequency refinement must preserve the strict zero-`.orb` air-gap documented in [`docs/technical_report.md`](docs/technical_report.md).

## Development & Verification Workflow

1. **Formatting, Strict Linting & Docs**
   ```bash
   cargo fmt --all --check
   cargo clippy --workspace --all-targets -- -D warnings
   cargo doc --workspace --no-deps
   ```
2. **Offline Unit, Dynamics, Simulation & Embedded UI Tests** (no external observation data required)
   ```bash
   cargo test --workspace
   ```
3. **End-to-End Verification Script**
   ```bash
   ./scripts/verify_all.sh
   ```
4. **Independent Raw-FITS `.orb` & Radio Ephemeris Audit** (optional, requires ISSDC AstroSat archival data)
   ```bash
   python3 verification/verify_independent.py \
     --results-dir /path/to/xnav_json_reports \
     --laxpc-orb /path/to/AstroSat.orb \
     --czti-orb /path/to/AS1C04_007T02_9000002432czt_level1.orb
   ```

## Pull Request Guidelines

- Keep changes focused and well-tested; add unit or synthetic regression tests covering orbital dynamics, phase wrapping, integer-cycle acquisition, UKF covariance stability, and edge cases.
- Preserve strictly causal handoff (zero measurement double-counting between Stage-0 acquisition and sequential UKF filtering).
- Preserve deterministic seeded results across `xnav simulate` and `xnav monte-carlo`.
