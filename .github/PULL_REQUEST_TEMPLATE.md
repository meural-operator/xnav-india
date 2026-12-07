## Summary

<!-- Briefly describe what this PR changes and why. -->

## Checklist

- [ ] `cargo fmt --all --check` passes
- [ ] `cargo clippy --workspace --all-targets -- -D warnings` passes (`0` warnings)
- [ ] `cargo doc --workspace --no-deps` builds cleanly
- [ ] `cargo test --workspace` passes offline
- [ ] Zero `.orb` ground-truth ephemeris leakage introduced in flight solver paths
- [ ] Strictly causal acquisition-to-UKF handoff (zero measurement double-counting) preserved
- [ ] Zero external C/C++/Fortran/OpenSSL runtime dependencies or external CDN URLs introduced
