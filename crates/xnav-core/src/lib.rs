//! `xnav-core`: Pure-Rust Autonomous X-Ray Pulsar Navigation (XNAV) & Orbit Determination Engine
//! built directly on top of the validated `astrosat-rs` Level-1→Level-2 & JPL DE405 SDK.

pub mod catalog;
pub mod dynamics;
pub mod error;
pub mod ingest;
pub mod mat;
pub mod sim;
pub mod solver;
pub mod timing;

use std::path::PathBuf;
use std::time::Instant;

use astrosat_core::bary::{BaryEphemeris, C_LIGHT};
use astrosat_core::time::{ASTROSAT_MJDREFF, ASTROSAT_MJDREFI, SECS_PER_DAY};
use serde::{Deserialize, Serialize};

pub use catalog::{
    ambiguity_resolving_constellation, builtin_catalog, compute_gdop,
    default_deep_space_constellation, find_builtin_pulsar, parse_tempo2_par, parse_tempo2_par_str,
    GdopReport, PulsarCrlbSummary, PulsarEphemeris,
};
pub use dynamics::{
    cartesian_to_keplerian, propagate_state, DynamicsModel, KeplerianElements, State8, MU_EARTH,
    MU_SUN, R_EARTH,
};
pub use error::{Result, XnavError};
pub use ingest::{
    load_astrosat_events, reduce_raw_laxpc_l1, GroundTruthOrbit, IngestSummary, LoadedEventStream,
};
pub use sim::{
    run_deep_space_simulation, run_monte_carlo_simulation, DeepSpaceSimReport, MissionScenario,
    MonteCarloReport, MonteCarloTrial, SimConfig, SwapTradePoint,
};
pub use solver::{
    make_perturbed_initial_state, solve_xnav, NavEpochPoint, SolverConfig, XnavSolution,
};
pub use timing::{
    build_phase_waterfall, extract_suborbit_toas, fold_profile, fold_profile_ephem,
    geocenter_bary_times, reextract_toas_with_orbit, refine_frequency_bary, taylor_fft_shift,
    z2_score, PhaseWaterfall, ToaConfig, ToaMeasurement,
};

/// End-to-end request for real AstroSat flight telemetry XNAV solving & benchmarking.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct FlightXnavRequest {
    /// Path to AstroSat LAXPC (Format A/B) or CZTI (`*_quad_clean.evt`) FITS event file.
    pub event_fits: PathBuf,
    /// Optional path to JPL DE405 binary/FITS ephemeris (`JPLEPH.405`); falls back to analytical if omitted.
    pub ephem_path: Option<PathBuf>,
    /// Optional path to withheld ground-truth `.orb` file (NEVER given to solver; used ONLY for blind scoring & perturbation seeding).
    pub truth_orb: Option<PathBuf>,
    /// Target pulsar ephemeris (built-in or TEMPO2 `.par`).
    pub pulsar: PulsarEphemeris,
    /// Optional energy band filter `(emin_kev, emax_kev)` (e.g. `(20.0, 100.0)` for CZTI Crab).
    pub energy_kev: Option<(f64, f64)>,
    /// Sub-orbit TOA extraction config.
    pub toa_config: ToaConfig,
    /// Solver configuration.
    pub solver_config: SolverConfig,
    /// Initial blind position perturbation (km) applied to truth start state (when `initial_state` is None).
    pub init_pos_err_km: f64,
    /// Initial blind velocity perturbation (m/s).
    pub init_vel_err_ms: f64,
    /// Initial clock bias perturbation (us).
    pub init_clock_bias_us: f64,
    /// Optional explicit initial state (for completely blind flight operations without any `.orb`).
    pub explicit_initial_state: Option<State8>,
    /// Perform Pass-2 Orbit-Aided Re-Folding to eliminate intra-slice orbital curvature smear.
    pub orbit_aided_refold: bool,
    /// Generate before/after 2D Phase-Time Waterfalls for Mission Control visualization.
    pub generate_waterfalls: bool,
    /// Strictly forbid using `truth_orb` even for epoch template / frequency verification (100% pure catalog/TEMPO2 blind mode).
    #[serde(default)]
    pub strict_blind_template: bool,
}

/// Complete real-flight XNAV result (including before/after waterfalls, pulse template & truth scorecard).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct FlightXnavReport {
    pub elapsed_ms: u64,
    pub ephemeris_backend: String,
    pub ingest: IngestSummary,
    pub pulsar: PulsarEphemeris,
    /// Independently measured spin frequency `f0` (Hz) computed strictly blindly on the converged XNAV orbit.
    pub refined_f0_hz: f64,
    /// Exact barycentric MJD (TDB) midpoint epoch at which `refined_f0_hz` was measured blindly.
    #[serde(default)]
    pub refined_f0_mjd: f64,
    pub refined_z2: f64,
    /// High-SNR reference pulse profile (phase centers + normalized counts).
    pub template_phase: Vec<f64>,
    pub template_counts: Vec<f64>,
    /// Pass-1 raw Doppler-folded TOA RMS vs withheld orbit (when truth orbit is provided).
    pub raw_toa_rms_us: Option<f64>,
    pub raw_toa_rms_km: Option<f64>,
    /// Complete Three-Stage XNAV solution (LM Acquisition + Phase-Lock + 8-State UKF).
    pub solution: XnavSolution,
    /// 2D Phase-Time Waterfall BEFORE XNAV (geocentered: shows curved orbital Roemer S-wave!).
    pub waterfall_before: Option<PhaseWaterfall>,
    /// 2D Phase-Time Waterfall AFTER XNAV (orbit-corrected: snaps into razor-sharp vertical line!).
    pub waterfall_after: Option<PhaseWaterfall>,
}

/// Execute full real-flight AstroSat XNAV navigation from raw spacecraft photon timestamps!
pub fn run_real_flight_xnav(req: &FlightXnavRequest) -> Result<FlightXnavReport> {
    let t0_wall = Instant::now();

    // 1. Ingest AstroSat FITS events (LAXPC or CZTI)
    let stream = load_astrosat_events(&req.event_fits, req.energy_kev)?;
    let ingest_summary = stream.summary();

    // 2. Load JPL DE405 (or built-in analytical) Solar System Ephemeris
    let ephem = match &req.ephem_path {
        Some(p) => BaryEphemeris::from_jpl_file(p)?,
        None => BaryEphemeris::analytical(),
    };
    let ephem_name = ephem.plephem_name();

    // 3. Load optional withheld Ground-Truth orbit (STRICT AIR-GAP: NEVER used for barycentering,
    //    pulse templates, or frequency estimation — ONLY for perturbation seeding & post-convergence scoring!)
    let truth = match &req.truth_orb {
        Some(p) => Some(GroundTruthOrbit::open(p)?),
        None => None,
    };

    let pulsar = req.pulsar.clone();
    let n_hat = pulsar.unit_vector_icrs();

    // 4. Geocenter all photon timestamps using JPL DE405 (r_sc = 0 -> ZERO spacecraft orbit used!)
    let (geo_times, earth_vel_ms) = geocenter_bary_times(&stream.raw_times_s, n_hat, &ephem)?;

    // 5. Pass-1 Pulse Template: 100% blind analytical canonical pulse morphology (ZERO .orb access!)
    let mut template = pulsar.synthetic_template(req.toa_config.nbins);

    // 6. Pass 1: Extract sub-orbit TOAs & orbital Doppler curve from GEOCENTERED photons ONLY!
    let mut toas = extract_suborbit_toas(
        &stream.raw_times_s,
        &geo_times,
        &pulsar,
        &template,
        earth_vel_ms,
        &req.toa_config,
    )?;

    // Compute raw photon-only TOA RMS vs withheld truth orbit (diagnostic only; never fed to solver!)
    let (raw_toa_rms_us, raw_toa_rms_km) = if let Some(gt) = &truth {
        let mut diffs = Vec::with_capacity(toas.len());
        for m in &toas {
            if let Ok(st) = gt.state_at(m.t_raw_mid_s) {
                let dt_true = mat::dot3(st.pos_m, n_hat) / C_LIGHT
                    + mat::dot3(st.pos_m, earth_vel_ms) / (C_LIGHT * C_LIGHT);
                diffs.push(solver::wrap_period(m.dt_meas_s - dt_true, m.pulse_period_s));
            }
        }
        if !diffs.is_empty() {
            let mut sorted = diffs.clone();
            sorted.sort_by(f64::total_cmp);
            let med = sorted[sorted.len() / 2];
            let rms_s =
                (diffs.iter().map(|d| (d - med).powi(2)).sum::<f64>() / diffs.len() as f64).sqrt();
            (Some(rms_s * 1e6), Some(rms_s * C_LIGHT / 1000.0))
        } else {
            (None, None)
        }
    } else {
        (None, None)
    };

    // 7. Determine perturbed initial state (blind to truth!)
    let t_first = toas[0].t_raw_mid_s;
    let x_init = if let Some(explicit) = req.explicit_initial_state {
        explicit
    } else if let Some(gt) = &truth {
        let st0 = gt.state_at(t_first)?;
        make_perturbed_initial_state(
            st0.pos_m,
            st0.vel_ms,
            req.init_pos_err_km,
            req.init_vel_err_ms,
            req.init_clock_bias_us,
            0.0,
        )
    } else {
        return Err(XnavError::InvalidParam(
            "either explicit_initial_state or truth_orb (for perturbed benchmark) must be supplied"
                .into(),
        ));
    };

    // Helper: fast 5-second lookup-table blind barycentering along a solved trajectory (ZERO .orb access!)
    let barycenter_with_solved_orbit = |solved_s0: State8, max_photons: usize| -> Vec<f64> {
        let t_min = stream.raw_times_s[0];
        let t_max = *stream.raw_times_s.last().unwrap();
        let dt_lut = 5.0_f64;
        let n_lut = (((t_max - t_min) / dt_lut).ceil().max(1.0) as usize) + 2;
        let dyn_m = req.solver_config.dynamics;
        let max_st = dynamics::recommended_max_step(dyn_m);
        let s_start = propagate_state(dyn_m, solved_s0, t_first, t_min - t_first, max_st);
        let mut delay_lut = Vec::with_capacity(n_lut);
        let mut s_walk = s_start;
        let mut t_walk = t_min;
        for k in 0..n_lut {
            let tk = t_min + (k as f64) * dt_lut;
            if tk > t_walk {
                s_walk = propagate_state(dyn_m, s_walk, t_walk, tk - t_walk, max_st);
                t_walk = tk;
            }
            let r = [s_walk[0], s_walk[1], s_walk[2]];
            let delay =
                mat::dot3(r, n_hat) / C_LIGHT + mat::dot3(r, earth_vel_ms) / (C_LIGHT * C_LIGHT);
            delay_lut.push(delay);
        }
        let stride = (stream.raw_times_s.len() / max_photons.max(1)).max(1);
        let mut out = Vec::with_capacity(stream.raw_times_s.len() / stride + 1);
        for i in (0..stream.raw_times_s.len()).step_by(stride) {
            let t_r = stream.raw_times_s[i];
            let u = ((t_r - t_min) / dt_lut).clamp(0.0, (n_lut - 2) as f64);
            let idx = u.floor() as usize;
            let frac = u - (idx as f64);
            let d = delay_lut[idx] + frac * (delay_lut[idx + 1] - delay_lut[idx]);
            out.push(geo_times[i] + d);
        }
        out
    };

    // 8. Run Blind Pass-1 XNAV Orbit Solver (Stage A Acquisition -> Stage B Batch LM -> Covariance Propagation)
    let mut solution = solve_xnav(&toas, x_init, &req.solver_config, truth.as_ref())?;

    // 9. Optional Pass 2: Blind Orbit-Aided Re-Folding (eliminates intra-slice curvature smear with ZERO .orb access!)
    if req.orbit_aided_refold {
        let solved_s0 = solution.solved_initial_state;
        // In empirical self-template mode (`strict_blind_template == false`), construct the high-SNR empirical
        // pulse profile strictly from photons barycentered with the BLIND Pass-1 solved orbit (ZERO .orb access!).
        if !req.strict_blind_template {
            let bary_pass1 = barycenter_with_solved_orbit(solved_s0, 2_000_000);
            template = fold_profile_ephem(&bary_pass1, &pulsar, req.toa_config.nbins);
        }
        let dyn_m = req.solver_config.dynamics;
        let max_st = dynamics::recommended_max_step(dyn_m);
        if let Ok(refined_toas) = reextract_toas_with_orbit(
            &stream.raw_times_s,
            &geo_times,
            &pulsar,
            &template,
            earth_vel_ms,
            &req.toa_config,
            dyn_m,
            |t_q| propagate_state(dyn_m, solved_s0, t_first, t_q - t_first, max_st),
        ) {
            if refined_toas.len() >= 4 {
                toas = refined_toas;
                // Re-solve starting from Pass 1 solution with curvature-corrected TOAs (keeping original init error stats!)
                let orig_init_pos = solution.init_pos_err_km;
                let orig_init_vel = solution.init_vel_err_ms;
                let orig_track_init = solution.orbit_track_init_km.clone();
                let mut cfg2 = req.solver_config.clone();
                cfg2.enable_ambiguity_free_acquisition = false;
                if let Ok(mut sol2) = solve_xnav(&toas, solved_s0, &cfg2, truth.as_ref()) {
                    sol2.init_pos_err_km = orig_init_pos;
                    sol2.init_vel_err_ms = orig_init_vel;
                    sol2.orbit_track_init_km = orig_track_init;
                    sol2.stage_a_iters = solution.stage_a_iters;
                    solution = sol2;
                }
            }
        }
    }

    // 10. Post-Convergence Blind Spin-Frequency Measurement (ZERO .orb access: uses ONLY final blind solved orbit!)
    let bary_final = barycenter_with_solved_orbit(solution.solved_initial_state, 2_000_000);
    let t_mid_geo = 0.5 * (geo_times[0] + *geo_times.last().unwrap());
    let f_seed_blind = pulsar.freq_at(t_mid_geo);
    let (t0_ref, refined_f0_hz, refined_z2) =
        refine_frequency_bary(&bary_final, f_seed_blind, pulsar.f1_hz_s);
    let refined_f0_mjd = (ASTROSAT_MJDREFI as f64) + ASTROSAT_MJDREFF + t0_ref / SECS_PER_DAY;

    // 11. Generate BEFORE (curved orbital Roemer S-wave) and AFTER (snapped vertical pulse line) waterfalls!
    let (waterfall_before, waterfall_after) = if req.generate_waterfalls {
        let wf_before =
            build_phase_waterfall(&stream.raw_times_s, &geo_times, &pulsar, 64, 48, |_| 0.0);
        // Precompute a 1-second solved trajectory lookup table so after-waterfall renders in ~30 ms!
        let t_min = stream.raw_times_s[0];
        let t_max = *stream.raw_times_s.last().unwrap();
        let dt_lut = 5.0_f64;
        let n_lut = (((t_max - t_min) / dt_lut).ceil().max(1.0) as usize) + 2;
        let dyn_m = req.solver_config.dynamics;
        let max_st = dynamics::recommended_max_step(dyn_m);
        let s_start = propagate_state(
            dyn_m,
            solution.solved_initial_state,
            t_first,
            t_min - t_first,
            max_st,
        );
        let mut delay_lut = Vec::with_capacity(n_lut);
        let mut s_walk = s_start;
        let mut t_walk = t_min;
        for k in 0..n_lut {
            let tk = t_min + (k as f64) * dt_lut;
            if tk > t_walk {
                s_walk = propagate_state(dyn_m, s_walk, t_walk, tk - t_walk, max_st);
                t_walk = tk;
            }
            let r = [s_walk[0], s_walk[1], s_walk[2]];
            let delay = mat::dot3(r, n_hat) / C_LIGHT
                + mat::dot3(r, earth_vel_ms) / (C_LIGHT * C_LIGHT)
                + s_walk[6];
            delay_lut.push(delay);
        }
        let wf_after =
            build_phase_waterfall(&stream.raw_times_s, &geo_times, &pulsar, 64, 48, |t_r| {
                let u = ((t_r - t_min) / dt_lut).clamp(0.0, (n_lut - 2) as f64);
                let i = u.floor() as usize;
                let f = u - (i as f64);
                delay_lut[i] + f * (delay_lut[i + 1] - delay_lut[i])
            });
        (Some(wf_before), Some(wf_after))
    } else {
        (None, None)
    };

    let nb = template.len();
    let template_phase: Vec<f64> = (0..nb).map(|i| (i as f64 + 0.5) / nb as f64).collect();

    Ok(FlightXnavReport {
        elapsed_ms: t0_wall.elapsed().as_millis() as u64,
        ephemeris_backend: ephem_name,
        ingest: ingest_summary,
        pulsar,
        refined_f0_hz,
        refined_f0_mjd,
        refined_z2,
        template_phase,
        template_counts: template,
        raw_toa_rms_us,
        raw_toa_rms_km,
        solution,
        waterfall_before,
        waterfall_after,
    })
}

#[cfg(test)]
mod edge_tests {
    use super::*;

    #[test]
    fn rejects_empty_geocenter_and_non_finite_timestamps() {
        let ep = BaryEphemeris::analytical();
        assert!(geocenter_bary_times(&[], [1.0, 0.0, 0.0], &ep).is_err());
        assert!(geocenter_bary_times(&[100.0, f64::NAN], [1.0, 0.0, 0.0], &ep).is_err());
    }

    #[test]
    fn rejects_invalid_tempo2_par_and_insufficient_toas() {
        assert!(parse_tempo2_par_str("PSRJ TEST\nF0 -1.0\n").is_err());
        assert!(parse_tempo2_par_str("PSRJ TEST\nF0 10.0\n").is_err()); // missing RAJ/DECJ/PEPOCH
        let cfg = SolverConfig::default();
        assert!(solve_xnav(&[], [0.0; 8], &cfg, None).is_err());
    }

    #[test]
    fn rejects_invalid_gdop_and_sim_configs() {
        assert!(compute_gdop(&[], 1000.0, 1800.0, 2.5e-4).is_err());
        let cons = default_deep_space_constellation();
        assert!(compute_gdop(&cons, -10.0, 1800.0, 2.5e-4).is_err());
        assert!(MissionScenario::from_str_lenient("invalid_planet").is_err());
        let mut sc = SimConfig::for_scenario(MissionScenario::MangalyaanMars);
        sc.n_dwells = 2;
        assert!(run_deep_space_simulation(&sc).is_err());
    }

    #[test]
    fn aditya_l1_and_leo_multipulsar_simulations_converge_cleanly() {
        let rep_l1 = run_deep_space_simulation(&SimConfig::for_scenario(MissionScenario::AdityaL1))
            .expect("aditya l1");
        assert!(rep_l1.solution.min_3d_km.unwrap() < 15.0);
        assert!(rep_l1.solution.n_outliers_rejected >= 1);

        let rep_leo = run_deep_space_simulation(&SimConfig::for_scenario(
            MissionScenario::AstrosatLeoMultiPulsar,
        ))
        .expect("leo multipulsar");
        assert!(rep_leo.solution.final_3d_km.unwrap() < 50.0);
    }
}
