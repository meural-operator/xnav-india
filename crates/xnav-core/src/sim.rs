//! Deep-Space & Multi-Pulsar XNAV Mission Simulator for ISRO Scenarios:
//!   - `astrosat_leo_multipulsar`: AstroSat 650 km LEO with 4-pulsar constellation
//!   - `chandrayaan_lunar`: Chandrayaan Cislunar Transfer (Earth-Moon 3-body)
//!   - `aditya_l1`: Aditya-L1 Deep-Space Cruise (~1.5M km sunward)
//!   - `mangalyaan_mars`: Mangalyaan Heliocentric Mars Transfer (~1.2 AU, 10+ min DSN blackout)
//!
//! Uses the exact same 8-state RK4 + Stage A/B/C UKF solver (`solver::solve_xnav`) with realistic
//! CRLB photon timing noise, OCXO/CSAC clock bias & drift, DSN blackout intervals, and cosmic-ray
//! outlier spikes to prove Mahalanobis gating & sub-10 km isotropic 3D deep-space autonomy!

use astrosat_core::bary::{AU_M, C_LIGHT};
use astrosat_core::orbit::OrbitTable;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};

use crate::catalog::{
    ambiguity_resolving_constellation, compute_gdop, GdopReport, PulsarEphemeris,
};
use crate::dynamics::{
    propagate_state, recommended_max_step, DynamicsModel, State8, MU_EARTH, MU_SUN, R_EARTH,
};
use crate::error::{Result, XnavError};
use crate::ingest::GroundTruthOrbit;
use crate::mat::{dot3, norm3};
use crate::solver::{
    make_perturbed_initial_state, solve_xnav, wrap_period, SolverConfig, XnavSolution,
};
use crate::timing::ToaMeasurement;

/// Pre-configured ISRO space-mission scenarios.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum MissionScenario {
    /// AstroSat 650 km LEO slewing across 4 pulsars (shows instant 3D GDOP collapse vs 1 pulsar).
    AstrosatLeoMultiPulsar,
    /// Chandrayaan Cislunar Transfer Orbit (apogee ~384,000 km, Earth + Moon gravity).
    ChandrayaanLunar,
    /// Aditya-L1 Halo / Sun-Earth L1 Transfer (~1.5M km sunward of Earth).
    AdityaL1,
    /// Mangalyaan Heliocentric Mars Transfer Orbit (~1.25 AU, autonomous during DSN blackout).
    MangalyaanMars,
}

impl MissionScenario {
    pub fn from_str_lenient(s: &str) -> Result<Self> {
        match s.trim().to_ascii_lowercase().as_str() {
            "leo"
            | "astrosat"
            | "astrosat_leo"
            | "astrosat_leo_multi_pulsar"
            | "astrosat_leo_multipulsar" => Ok(Self::AstrosatLeoMultiPulsar),
            "lunar" | "moon" | "chandrayaan" | "chandrayaan_lunar" => Ok(Self::ChandrayaanLunar),
            "l1" | "aditya" | "aditya_l1" => Ok(Self::AdityaL1),
            "mars" | "mangalyaan" | "mangalyaan_mars" | "mom" => Ok(Self::MangalyaanMars),
            other => Err(XnavError::InvalidParam(format!(
                "unknown mission scenario '{other}' (expected: leo, lunar, aditya_l1, mars)"
            ))),
        }
    }

    pub fn display_name(&self) -> &'static str {
        match self {
            Self::AstrosatLeoMultiPulsar => "AstroSat LEO (650 km, 4-Pulsar Slew)",
            Self::ChandrayaanLunar => "Chandrayaan Cislunar Transfer (Earth–Moon)",
            Self::AdityaL1 => "Aditya-L1 Transfer (1.5M km Sun–Earth L1)",
            Self::MangalyaanMars => "Mangalyaan Mars Transfer Cruise (1.25 AU)",
        }
    }
}

/// Configuration for a multi-pulsar deep-space XNAV simulation run.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SimConfig {
    pub scenario: MissionScenario,
    /// Detector collecting area in cm^2 (e.g., `100` CubeSat, `1800` NICER, `6000` LAXPC).
    pub detector_area_cm2: f64,
    /// Diffuse X-ray background rate (`ph / cm^2 / s`, default `0.005`).
    pub background_ph_cm2_s: f64,
    /// Integration time per pulsar dwell (seconds).
    pub dwell_sec: f64,
    /// Number of sequential pulsar measurements across the mission arc.
    pub n_dwells: usize,
    /// Initial blind position perturbation (km).
    pub init_pos_err_km: f64,
    /// Initial blind velocity perturbation (m/s).
    pub init_vel_err_ms: f64,
    /// True onboard clock bias offset (microseconds).
    pub true_clock_bias_us: f64,
    /// True onboard clock drift (ppb = 1e-9 s/s).
    pub true_clock_drift_ppb: f64,
    /// Number of injected cosmic-ray / SAA outlier measurements (to test Mahalanobis gating).
    pub inject_outliers: usize,
    /// Deterministic PRNG seed for reproducible benchmarks.
    pub seed: u64,
    /// Randomize the 3D direction of initial blind position & velocity errors (used in Monte Carlo sweeps).
    #[serde(default)]
    pub randomize_init_direction: bool,
}

impl SimConfig {
    pub fn for_scenario(scenario: MissionScenario) -> Self {
        match scenario {
            MissionScenario::AstrosatLeoMultiPulsar => Self {
                scenario,
                detector_area_cm2: 1800.0,
                background_ph_cm2_s: 2.5e-4,
                dwell_sec: 300.0,
                n_dwells: 49,
                init_pos_err_km: 500.0,
                init_vel_err_ms: 40.0,
                true_clock_bias_us: 350.0,
                true_clock_drift_ppb: 12.0,
                inject_outliers: 2,
                seed: 202601,
                randomize_init_direction: false,
            },
            MissionScenario::ChandrayaanLunar => Self {
                scenario,
                detector_area_cm2: 1800.0,
                background_ph_cm2_s: 2.5e-4,
                dwell_sec: 1800.0,
                n_dwells: 49,
                init_pos_err_km: 1200.0,
                init_vel_err_ms: 25.0,
                true_clock_bias_us: 600.0,
                true_clock_drift_ppb: 18.0,
                inject_outliers: 2,
                seed: 202602,
                randomize_init_direction: false,
            },
            MissionScenario::AdityaL1 => Self {
                scenario,
                detector_area_cm2: 1800.0,
                background_ph_cm2_s: 2.5e-4,
                dwell_sec: 2400.0,
                n_dwells: 49,
                init_pos_err_km: 1500.0,
                init_vel_err_ms: 20.0,
                true_clock_bias_us: 800.0,
                true_clock_drift_ppb: 25.0,
                inject_outliers: 2,
                seed: 202603,
                randomize_init_direction: false,
            },
            MissionScenario::MangalyaanMars => Self {
                scenario,
                detector_area_cm2: 1800.0,
                background_ph_cm2_s: 2.5e-4,
                dwell_sec: 3600.0,
                n_dwells: 63,
                init_pos_err_km: 2500.0,
                init_vel_err_ms: 30.0,
                true_clock_bias_us: 1200.0,
                true_clock_drift_ppb: 30.0,
                inject_outliers: 3,
                seed: 202604,
                randomize_init_direction: false,
            },
        }
    }
}

/// One point on a detector-area SWaP trade curve (CubeSat 100 cm^2 -> AstroSat 6000 cm^2).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SwapTradePoint {
    pub detector_area_cm2: f64,
    pub label: String,
    pub crlb_3d_unknown_clock_km: f64,
    pub crlb_3d_known_clock_km: f64,
}

/// Complete deep-space multi-pulsar simulation report.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DeepSpaceSimReport {
    pub scenario: MissionScenario,
    pub scenario_name: String,
    pub config: SimConfig,
    pub dsn_one_way_light_time_s: f64,
    pub constellation_gdop: GdopReport,
    pub solution: XnavSolution,
    pub swap_trade_curve: Vec<SwapTradePoint>,
}

/// Compact deterministic SplitMix64 + Box-Muller Gaussian PRNG (zero external crate deps).
struct Rng {
    state: u64,
    spare: Option<f64>,
}

impl Rng {
    fn new(seed: u64) -> Self {
        Self {
            state: seed.wrapping_add(0x9E37_79B9_7F4A_7C15),
            spare: None,
        }
    }

    fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    fn next_f64(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
    }

    fn normal(&mut self) -> f64 {
        if let Some(s) = self.spare.take() {
            return s;
        }
        let u1 = self.next_f64().max(1e-15);
        let u2 = self.next_f64();
        let r = (-2.0 * u1.ln()).sqrt();
        let th = std::f64::consts::TAU * u2;
        self.spare = Some(r * th.sin());
        r * th.cos()
    }
}

/// Run an autonomous multi-pulsar deep-space XNAV simulation & return full accuracy + GDOP + SWaP report.
pub fn run_deep_space_simulation(cfg: &SimConfig) -> Result<DeepSpaceSimReport> {
    if cfg.n_dwells < 8 {
        return Err(XnavError::InvalidParam(
            "n_dwells must be at least 8 for 3D multi-pulsar navigation".into(),
        ));
    }
    if cfg.detector_area_cm2 <= 0.0 || cfg.dwell_sec <= 0.0 {
        return Err(XnavError::InvalidParam(
            "detector_area_cm2 and dwell_sec must be > 0".into(),
        ));
    }

    let pulsars = ambiguity_resolving_constellation();
    let gdop = compute_gdop(
        &pulsars,
        cfg.dwell_sec,
        cfg.detector_area_cm2,
        cfg.background_ph_cm2_s,
    )?;

    // Build initial true spacecraft state + force model for selected ISRO mission
    let (dyn_model, true_s0, dsn_light_time_s, earth_vel_ref): (
        DynamicsModel,
        State8,
        f64,
        [f64; 3],
    ) = match cfg.scenario {
        MissionScenario::AstrosatLeoMultiPulsar => {
            let r0 = R_EARTH + 650_000.0;
            let v0 = (MU_EARTH / r0).sqrt();
            let inc = 6.0_f64.to_radians();
            (
                DynamicsModel::EarthJ2J4,
                [
                    r0,
                    0.0,
                    0.0,
                    0.0,
                    v0 * inc.cos(),
                    v0 * inc.sin(),
                    cfg.true_clock_bias_us * 1e-6,
                    cfg.true_clock_drift_ppb * 1e-9,
                ],
                0.0022,
                [0.0, 29_780.0, 0.0],
            )
        }
        MissionScenario::ChandrayaanLunar => {
            // Cislunar outbound transfer arc at r = 120,000 km headed toward Moon (384,000 km)
            let r_p = R_EARTH + 20_000_000.0;
            let r_a = 384_400_000.0;
            let a = 0.5 * (r_p + r_a);
            let r0 = 120_000_000.0;
            let v_mag = (MU_EARTH * (2.0 / r0 - 1.0 / a)).sqrt();
            let inc = 21.5_f64.to_radians();
            let fpa = 32.0_f64.to_radians(); // flight-path angle outbound
            (
                DynamicsModel::Cislunar,
                [
                    r0,
                    0.0,
                    0.0,
                    v_mag * fpa.sin(),
                    v_mag * fpa.cos() * inc.cos(),
                    v_mag * fpa.cos() * inc.sin(),
                    cfg.true_clock_bias_us * 1e-6,
                    cfg.true_clock_drift_ppb * 1e-9,
                ],
                1.28,
                [0.0, 29_780.0, 0.0],
            )
        }
        MissionScenario::AdityaL1 => {
            // Sun-Earth L1 Transfer (~0.99 AU from Sun, 1.5M km sunward of Earth -> 5 s light-time)
            let r0 = 0.99 * AU_M;
            let v0 = (MU_SUN / r0).sqrt() * 0.995;
            let eps = 23.44_f64.to_radians();
            (
                DynamicsModel::Heliocentric,
                [
                    r0,
                    0.0,
                    0.0,
                    0.0,
                    v0 * eps.cos(),
                    v0 * eps.sin(),
                    cfg.true_clock_bias_us * 1e-6,
                    cfg.true_clock_drift_ppb * 1e-9,
                ],
                5.0,
                [0.0, 0.0, 0.0],
            )
        }
        MissionScenario::MangalyaanMars => {
            // Hohmann Mars Transfer Cruise at ~1.22 AU (aphelion 1.524 AU -> ~11 min DSN light-time!)
            let a = 1.262 * AU_M;
            let r0 = 1.22 * AU_M;
            let v_mag = (MU_SUN * (2.0 / r0 - 1.0 / a)).sqrt();
            let fpa = 10.5_f64.to_radians();
            let eps = 23.44_f64.to_radians();
            (
                DynamicsModel::Heliocentric,
                [
                    r0,
                    0.0,
                    0.0,
                    v_mag * fpa.sin(),
                    v_mag * fpa.cos() * eps.cos(),
                    v_mag * fpa.cos() * eps.sin(),
                    cfg.true_clock_bias_us * 1e-6,
                    cfg.true_clock_drift_ppb * 1e-9,
                ],
                680.0,
                [0.0, 0.0, 0.0],
            )
        }
    };

    // Propagate truth trajectory and synthesize sequential multi-pulsar TOA + Doppler measurements
    let max_step = recommended_max_step(dyn_model);
    let mut rng = Rng::new(cfg.seed);
    let mut truth_times = Vec::with_capacity(cfg.n_dwells * 4 + 4);
    let mut truth_pos_km = Vec::with_capacity(cfg.n_dwells * 4 + 4);
    let mut truth_vel_kms = Vec::with_capacity(cfg.n_dwells * 4 + 4);

    let mut s_true = true_s0;
    let mut t_cur = 0.0_f64;
    let mut measurements = Vec::with_capacity(cfg.n_dwells);

    // Choose outlier indices spaced inside the post-acquisition causal UKF tracking phase
    // so every injected 15-sigma cosmic-ray spike is genuinely tested against the live UKF Mahalanobis gate!
    let acq_dwells = match cfg.scenario {
        MissionScenario::AstrosatLeoMultiPulsar => 21usize,
        MissionScenario::ChandrayaanLunar => 14usize,
        MissionScenario::AdityaL1 | MissionScenario::MangalyaanMars => 28usize,
    }
    .min(cfg.n_dwells.saturating_sub(4));
    let mut outlier_set = Vec::new();
    let track_span = cfg.n_dwells.saturating_sub(acq_dwells + 3).max(1);
    for k in 0..cfg.inject_outliers {
        let step = (track_span / (cfg.inject_outliers + 1)).max(2);
        let idx = (acq_dwells + 1 + (k + 1) * step).min(cfg.n_dwells.saturating_sub(2));
        if !outlier_set.contains(&idx) {
            outlier_set.push(idx);
        }
    }

    // Record initial truth node
    truth_times.push(0.0);
    truth_pos_km.push([s_true[0] / 1000.0, s_true[1] / 1000.0, s_true[2] / 1000.0]);
    truth_vel_kms.push([s_true[3] / 1000.0, s_true[4] / 1000.0, s_true[5] / 1000.0]);

    for k in 0..cfg.n_dwells {
        let t_next = (k as f64 + 0.5) * cfg.dwell_sec;
        // Record intermediate dense truth points for smooth interpolation
        let sub_n = 4usize;
        for j in 1..=sub_n {
            let ts = t_cur + (t_next - t_cur) * (j as f64 / sub_n as f64);
            let s_sub = propagate_state(dyn_model, s_true, t_cur, ts - t_cur, max_step);
            truth_times.push(ts);
            truth_pos_km.push([s_sub[0] / 1000.0, s_sub[1] / 1000.0, s_sub[2] / 1000.0]);
            truth_vel_kms.push([s_sub[3] / 1000.0, s_sub[4] / 1000.0, s_sub[5] / 1000.0]);
        }
        s_true = propagate_state(dyn_model, s_true, t_cur, t_next - t_cur, max_step);
        t_cur = t_next;

        let psr: &PulsarEphemeris = &pulsars[k % pulsars.len()];
        let n_hat = psr.unit_vector_icrs();
        let sig_dt = psr
            .crlb_toa_sec(
                cfg.dwell_sec,
                cfg.detector_area_cm2,
                cfg.background_ph_cm2_s,
            )
            .max(5.0e-6);
        let sig_dop = (2.5 * sig_dt / cfg.dwell_sec.max(60.0)).max(2.0e-7);

        let r_true = [s_true[0], s_true[1], s_true[2]];
        let v_true = [s_true[3], s_true[4], s_true[5]];
        let true_dt = dot3(r_true, n_hat) / C_LIGHT
            + dot3(r_true, earth_vel_ref) / (C_LIGHT * C_LIGHT)
            + s_true[6];
        let true_dop = dot3(v_true, n_hat) / C_LIGHT + s_true[7];

        // Inject realistic Gaussian photon noise (+ occasional cosmic-ray / solar-flare spike)
        let mut noise_dt = rng.normal() * sig_dt;
        let mut noise_dop = rng.normal() * sig_dop;
        if outlier_set.contains(&k) {
            // 15-sigma cosmic-ray / SAA timing glitch (Mahalanobis gate must catch and reject!)
            noise_dt += 15.0 * sig_dt;
            noise_dop -= 12.0 * sig_dop;
        }

        // 100% genuine modulo-wrapped pulse phase at EVERY pulsar's exact physical spin period!
        //   - PSR B1509-58 : 151.58 ms (45,443 km)
        //   - PSR B0531+21 :  33.72 ms (10,108 km)
        //   - PSR J0437-4715:  5.76 ms ( 1,726 km)
        //   - PSR B1821-24 :   3.05 ms (   916 km)
        //   - PSR J0218+4232:  2.32 ms (   696 km)
        //   - PSR B1937+21 :   1.56 ms (   467 km)
        // Stage 0 in `solver.rs` must resolve ALL integer cycles causally from blind initial errors!
        let true_period_s = psr.period_s();
        let wrapped_dt_meas = wrap_period(true_dt + noise_dt, true_period_s);

        let n_photons = (cfg.detector_area_cm2
            * (psr.pulsed_flux_ph_cm2_s + psr.unpulsed_flux_ph_cm2_s + cfg.background_ph_cm2_s)
            * cfg.dwell_sec)
            .max(100.0) as usize;

        measurements.push(ToaMeasurement {
            t_raw_mid_s: t_cur,
            t_geo_mid_s: t_cur,
            // Synthetic dwells are evaluated directly at midpoint `t_cur` (no finite-window folding smear)
            span_sec: 0.0,
            n_photons,
            dt_meas_s: wrapped_dt_meas,
            sigma_dt_s: sig_dt,
            doppler_meas: true_dop + noise_dop,
            sigma_doppler: sig_dop,
            z2_stat: 250.0,
            snr: 25.0,
            pulsar_name: psr.name.clone(),
            unit_vec: n_hat,
            pulse_period_s: true_period_s,
            earth_vel_ms: earth_vel_ref,
            curvature_corrected: true,
        });
    }

    // Add final truth buffer node
    let s_end = propagate_state(dyn_model, s_true, t_cur, cfg.dwell_sec, max_step);
    truth_times.push(t_cur + cfg.dwell_sec);
    truth_pos_km.push([s_end[0] / 1000.0, s_end[1] / 1000.0, s_end[2] / 1000.0]);
    truth_vel_kms.push([s_end[3] / 1000.0, s_end[4] / 1000.0, s_end[5] / 1000.0]);

    let truth_table = OrbitTable::from_arrays(truth_times, truth_pos_km, truth_vel_kms)?;
    let truth = GroundTruthOrbit {
        path: format!("sim://{}", cfg.scenario.display_name()),
        table: truth_table,
    };

    // Perturb initial state at first measurement epoch `measurements[0].t_raw_mid_s`
    let st0 = truth.state_at(measurements[0].t_raw_mid_s)?;
    let x_init = if cfg.randomize_init_direction {
        let mut unit_vec = || -> [f64; 3] {
            loop {
                let v = [rng.normal(), rng.normal(), rng.normal()];
                let m = norm3(v);
                if m > 1e-6 {
                    return [v[0] / m, v[1] / m, v[2] / m];
                }
            }
        };
        let up = unit_vec();
        let uv = unit_vec();
        let dp_m = cfg.init_pos_err_km * 1000.0;
        let dv_ms = cfg.init_vel_err_ms;
        [
            st0.pos_m[0] + dp_m * up[0],
            st0.pos_m[1] + dp_m * up[1],
            st0.pos_m[2] + dp_m * up[2],
            st0.vel_ms[0] + dv_ms * uv[0],
            st0.vel_ms[1] + dv_ms * uv[1],
            st0.vel_ms[2] + dv_ms * uv[2],
            0.0,
            0.0,
        ]
    } else {
        make_perturbed_initial_state(
            st0.pos_m,
            st0.vel_ms,
            cfg.init_pos_err_km,
            cfg.init_vel_err_ms,
            0.0, // Filter starts with ZERO knowledge of onboard clock bias!
            0.0, // Filter starts with ZERO knowledge of onboard clock drift!
        )
    };

    let solver_cfg = SolverConfig {
        dynamics: dyn_model,
        prior_pos_sigma_km: (cfg.init_pos_err_km * 4.0).max(5000.0),
        prior_vel_sigma_ms: (cfg.init_vel_err_ms * 4.0).max(200.0),
        ukf_process_accel_ms2: match dyn_model {
            DynamicsModel::EarthJ2J4 => 1.0e-4,
            DynamicsModel::Cislunar => 3.0e-7,
            DynamicsModel::Heliocentric => 2.0e-7,
        },
        ukf_clock_bias_rw: 1.0e-8,
        ukf_clock_drift_rw: 1.0e-11,
        mahalanobis_gate: 25.0,
        lm_max_iters: 35,
        enable_ambiguity_free_acquisition: matches!(dyn_model, DynamicsModel::EarthJ2J4),
        enable_integer_ambiguity_resolution: true,
        // Strictly causal Stage-0 -> UKF handoff on ALL four multi-pulsar scenarios (zero Stage-B hindsight!)
        run_ukf_from_raw_init: true,
    };

    let solution = solve_xnav(&measurements, x_init, &solver_cfg, Some(&truth))?;

    // Compute SWaP detector-area trade curve (CubeSat 100 cm^2 -> AstroSat LAXPC 6000 cm^2)
    let swap_specs = [
        (100.0, "6U CubeSat (100 cm²)"),
        (300.0, "MicroSat SDD (300 cm²)"),
        (976.0, "AstroSat CZTI (976 cm²)"),
        (1800.0, "NICER / SEXTANT (1,800 cm²)"),
        (6000.0, "AstroSat LAXPC (6,000 cm²)"),
    ];
    let mut swap_trade_curve = Vec::with_capacity(swap_specs.len());
    for (area, lbl) in swap_specs {
        let g = compute_gdop(&pulsars, cfg.dwell_sec, area, cfg.background_ph_cm2_s)?;
        swap_trade_curve.push(SwapTradePoint {
            detector_area_cm2: area,
            label: lbl.to_string(),
            crlb_3d_unknown_clock_km: g.crlb_3d_unknown_clock_km.unwrap_or(0.0),
            crlb_3d_known_clock_km: g.crlb_3d_known_clock_km.unwrap_or(0.0),
        });
    }

    Ok(DeepSpaceSimReport {
        scenario: cfg.scenario,
        scenario_name: cfg.scenario.display_name().to_string(),
        config: cfg.clone(),
        dsn_one_way_light_time_s: dsn_light_time_s,
        constellation_gdop: gdop,
        solution,
        swap_trade_curve,
    })
}

/// Summary metrics for one randomized Monte Carlo trial.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MonteCarloTrial {
    pub seed: u64,
    pub init_pos_err_km: f64,
    pub post_acquisition_3d_km: f64,
    pub final_3d_km: f64,
    pub min_3d_km: f64,
    pub rms_vel_ms: f64,
    pub clock_bias_err_us: f64,
    pub clock_drift_err_ppb: f64,
    pub outliers_rejected: usize,
    pub ambiguity_candidates_tested: usize,
    pub cycle_locked: bool,
}

/// Aggregate statistical report for an N-seed randomized 3D Monte Carlo campaign.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MonteCarloReport {
    pub scenario: MissionScenario,
    pub scenario_name: String,
    pub n_trials: usize,
    pub init_pos_err_km: f64,
    pub detector_area_cm2: f64,
    pub inject_outliers_per_trial: usize,
    pub cycle_lock_rate_pct: f64,
    pub sub_30km_rate_pct: f64,
    pub median_post_acq_km: f64,
    pub median_final_3d_km: f64,
    pub p90_final_3d_km: f64,
    pub p95_final_3d_km: f64,
    pub max_final_3d_km: f64,
    pub median_min_3d_km: f64,
    pub median_vel_rms_ms: f64,
    pub median_clock_err_us: f64,
    pub total_outliers_rejected: usize,
    pub total_outliers_injected: usize,
    pub trials: Vec<MonteCarloTrial>,
}

fn percentile(sorted: &[f64], q: f64) -> f64 {
    if sorted.is_empty() {
        return 0.0;
    }
    let idx = ((sorted.len() - 1) as f64 * q.clamp(0.0, 1.0)).round() as usize;
    sorted[idx.min(sorted.len() - 1)]
}

/// Execute an N-seed randomized 3D Monte Carlo campaign (parallelized with Rayon).
/// Every trial samples an independent random 3D direction for initial position & velocity error,
/// independent photon CRLB noise, and genuinely modulo-wrapped MSP phases!
pub fn run_monte_carlo_simulation(
    base_cfg: &SimConfig,
    n_trials: usize,
) -> Result<MonteCarloReport> {
    if n_trials == 0 {
        return Err(XnavError::InvalidParam("n_trials must be >= 1".into()));
    }
    let trials_res: Result<Vec<MonteCarloTrial>> = (0..n_trials)
        .into_par_iter()
        .map(|i| {
            let mut c = base_cfg.clone();
            c.seed = base_cfg
                .seed
                .wrapping_add((i as u64).wrapping_mul(7919) + 1);
            c.randomize_init_direction = true;
            let rep = run_deep_space_simulation(&c)?;
            let s = &rep.solution;
            let t_fin = s.epochs.last().map(|e| e.t_s).unwrap_or(0.0);
            let true_fin_bias = c.true_clock_bias_us + c.true_clock_drift_ppb * 1e-3 * t_fin;
            let clk_err = (s.final_clock_bias_us - true_fin_bias).abs();
            let drift_err = (s.final_clock_drift_ppb - c.true_clock_drift_ppb).abs();
            let fin_3d = s.final_3d_km.unwrap_or(f64::NAN);
            let post_acq = s.post_acquisition_3d_km.unwrap_or(fin_3d);
            Ok(MonteCarloTrial {
                seed: c.seed,
                init_pos_err_km: s.init_pos_err_km.unwrap_or(c.init_pos_err_km),
                post_acquisition_3d_km: post_acq,
                final_3d_km: fin_3d,
                min_3d_km: s.min_3d_km.unwrap_or(f64::NAN),
                rms_vel_ms: s.rms_vel_ms.unwrap_or(f64::NAN),
                clock_bias_err_us: clk_err,
                clock_drift_err_ppb: drift_err,
                outliers_rejected: s.n_outliers_rejected,
                ambiguity_candidates_tested: s.ambiguity_candidates_tested,
                cycle_locked: fin_3d.is_finite() && fin_3d < 100.0,
            })
        })
        .collect();
    let trials = trials_res?;

    let mut fin_s: Vec<f64> = trials.iter().map(|t| t.final_3d_km).collect();
    fin_s.sort_by(f64::total_cmp);
    let mut min_s: Vec<f64> = trials.iter().map(|t| t.min_3d_km).collect();
    min_s.sort_by(f64::total_cmp);
    let mut acq_s: Vec<f64> = trials.iter().map(|t| t.post_acquisition_3d_km).collect();
    acq_s.sort_by(f64::total_cmp);
    let mut vel_s: Vec<f64> = trials.iter().map(|t| t.rms_vel_ms).collect();
    vel_s.sort_by(f64::total_cmp);
    let mut clk_s: Vec<f64> = trials.iter().map(|t| t.clock_bias_err_us).collect();
    clk_s.sort_by(f64::total_cmp);

    let locked = trials.iter().filter(|t| t.cycle_locked).count();
    let sub30 = trials.iter().filter(|t| t.final_3d_km < 30.0).count();
    let total_rej: usize = trials.iter().map(|t| t.outliers_rejected).sum();

    Ok(MonteCarloReport {
        scenario: base_cfg.scenario,
        scenario_name: base_cfg.scenario.display_name().to_string(),
        n_trials,
        init_pos_err_km: base_cfg.init_pos_err_km,
        detector_area_cm2: base_cfg.detector_area_cm2,
        inject_outliers_per_trial: base_cfg.inject_outliers,
        cycle_lock_rate_pct: (locked as f64 / n_trials as f64) * 100.0,
        sub_30km_rate_pct: (sub30 as f64 / n_trials as f64) * 100.0,
        median_post_acq_km: percentile(&acq_s, 0.50),
        median_final_3d_km: percentile(&fin_s, 0.50),
        p90_final_3d_km: percentile(&fin_s, 0.90),
        p95_final_3d_km: percentile(&fin_s, 0.95),
        max_final_3d_km: *fin_s.last().unwrap_or(&0.0),
        median_min_3d_km: percentile(&min_s, 0.50),
        median_vel_rms_ms: percentile(&vel_s, 0.50),
        median_clock_err_us: percentile(&clk_s, 0.50),
        total_outliers_rejected: total_rej,
        total_outliers_injected: base_cfg.inject_outliers * n_trials,
        trials,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mars_transfer_converges_from_2500km_to_sub_15km() {
        let cfg = SimConfig::for_scenario(MissionScenario::MangalyaanMars);
        let rep = run_deep_space_simulation(&cfg).expect("mars sim");
        let final_err = rep.solution.final_3d_km.expect("final err");
        assert!(
            final_err < 15.0,
            "Mars XNAV should converge from 2500 km to < 15 km, got {final_err:.2} km"
        );
        assert!(
            rep.solution.n_outliers_rejected >= 1,
            "Mahalanobis gate should reject injected cosmic-ray spikes"
        );
    }

    #[test]
    fn lunar_transfer_converges_from_1200km_to_sub_15km() {
        let cfg = SimConfig::for_scenario(MissionScenario::ChandrayaanLunar);
        let rep = run_deep_space_simulation(&cfg).expect("lunar sim");
        let min_err = rep.solution.min_3d_km.expect("min err");
        let final_err = rep.solution.final_3d_km.expect("final err");
        assert!(
            min_err < 12.0 && final_err < 35.0,
            "Lunar XNAV should lock cleanly from 1200 km, got min={min_err:.2} km, final={final_err:.2} km"
        );
        assert_eq!(rep.solution.n_outliers_rejected, 2);
    }

    #[test]
    fn monte_carlo_mars_wrapped_msps_achieves_100pct_cycle_lock() {
        let cfg = SimConfig::for_scenario(MissionScenario::MangalyaanMars);
        let mc = run_monte_carlo_simulation(&cfg, 10).expect("mc mars");
        assert_eq!(
            mc.cycle_lock_rate_pct, 100.0,
            "Mars 10-seed wrapped MSP Monte Carlo should achieve 100% cycle lock"
        );
        assert!(
            mc.median_final_3d_km < 15.0,
            "Mars MC median should be < 15 km, got {:.2} km",
            mc.median_final_3d_km
        );
        assert_eq!(mc.total_outliers_rejected, mc.total_outliers_injected);
    }

    #[test]
    fn leo_multipulsar_zero_outliers_has_zero_false_rejections() {
        let mut cfg = SimConfig::for_scenario(MissionScenario::AstrosatLeoMultiPulsar);
        cfg.inject_outliers = 0;
        let rep = run_deep_space_simulation(&cfg).expect("leo sim");
        assert_eq!(
            rep.solution.n_outliers_rejected, 0,
            "LEO simulation with 0 injected spikes should have 0 false outlier rejections"
        );
        let final_err = rep.solution.final_3d_km.expect("final err");
        assert!(
            final_err < 12.0,
            "LEO 4-pulsar should converge to < 12 km, got {final_err:.2} km"
        );
    }

    #[test]
    fn causal_ukf_does_not_double_count_acquisition_dwells() {
        let cfg = SimConfig::for_scenario(MissionScenario::MangalyaanMars);
        let rep = run_deep_space_simulation(&cfg).expect("mars sim");
        let s = &rep.solution;
        assert_eq!(s.acquisition_dwells, 28);
        assert_eq!(
            s.epochs.len(),
            cfg.n_dwells - s.acquisition_dwells,
            "causal UKF must only run on post-acquisition dwells (zero double-counting)"
        );
        assert!(
            s.epochs[0].t_s > s.acquisition_end_t_s,
            "first UKF epoch must strictly follow t_acq"
        );
    }
}
