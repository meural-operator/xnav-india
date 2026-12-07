//! Three-Stage Aerospace XNAV Orbit Determination & Clock-Drift Solver:
//!
//! 1. **Stage A — Ambiguity-Free Acquisition (Levenberg–Marquardt):**
//!    Fits orbital Doppler velocity `(v . n)/c + bdot_c` and intra-orbit continuously unwrapped
//!    phase differences `dt_{k+1} - dt_k` (ZERO integer pulse-cycle ambiguity!), pulling even
//!    500–2,000 km coarse/lost-in-space perturbations cleanly inside the half-cycle basin.
//! 2. **Stage B — Phase-Locked Full Precision Batch LM:**
//!    Unlocks phase-locked spacecraft Roemer + Lorentz delays + quadratic slice-curvature terms
//!    with Huber robust reweighting to hit the photon quantum Cramér–Rao Lower Bound (CRLB).
//! 3. **Stage C — Recursive 8-State Unscented Kalman Filter (UKF):**
//!    Real-time sequential tracker over `[x, y, z, vx, vy, vz, b_c, bdot_c]` with scaled sigma
//!    points, Joseph-form covariance update, Mahalanobis outlier gating, and 3-sigma envelopes.

use astrosat_core::bary::C_LIGHT;
use serde::{Deserialize, Serialize};

use crate::dynamics::{
    acceleration, cartesian_to_keplerian, propagate_state, recommended_max_step, DynamicsModel,
    KeplerianElements, State8, MU_EARTH, MU_SUN, R_EARTH,
};
use crate::error::{Result, XnavError};
use crate::ingest::GroundTruthOrbit;
use crate::mat::{add_outer_scaled, dot3, norm3, rtn_basis, sub3, Mat};
use crate::timing::ToaMeasurement;

/// Solver configuration parameters.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SolverConfig {
    pub dynamics: DynamicsModel,
    /// Weak Bayesian prior sigma on initial position (km) to regularize 1-pulsar axial null-space.
    pub prior_pos_sigma_km: f64,
    /// Weak Bayesian prior sigma on initial velocity (m/s).
    pub prior_vel_sigma_ms: f64,
    /// Process acceleration noise density (m/s^2) in UKF.
    pub ukf_process_accel_ms2: f64,
    /// Clock bias random-walk noise (s / sqrt(s)).
    pub ukf_clock_bias_rw: f64,
    /// Clock drift random-walk noise (s/s / sqrt(s)).
    pub ukf_clock_drift_rw: f64,
    /// Mahalanobis chi-squared gate threshold (rejects SAA / cosmic-ray outlier slices).
    pub mahalanobis_gate: f64,
    /// Maximum LM iterations per stage.
    pub lm_max_iters: usize,
    /// Enable Stage A ambiguity-free Doppler + delta-phase acquisition before Stage B phase-lock.
    pub enable_ambiguity_free_acquisition: bool,
    /// Enable Stage 0 Crab/long-wavelength anchored multi-pulsar integer-cycle lattice unwrapping
    /// (resolves true modulo-wrapped millisecond pulsar phases from 2,500+ km blind initial errors!).
    #[serde(default)]
    pub enable_integer_ambiguity_resolution: bool,
    /// Whether to run recursive UKF pass starting from Stage B covariance/state (or raw/Stage-0 state).
    pub run_ukf_from_raw_init: bool,
}

impl Default for SolverConfig {
    fn default() -> Self {
        Self {
            dynamics: DynamicsModel::EarthJ2J4,
            prior_pos_sigma_km: 800.0,
            prior_vel_sigma_ms: 150.0,
            ukf_process_accel_ms2: 2.0e-4,
            ukf_clock_bias_rw: 1.0e-8,
            ukf_clock_drift_rw: 1.0e-11,
            mahalanobis_gate: 36.0,
            lm_max_iters: 60,
            enable_ambiguity_free_acquisition: true,
            enable_integer_ambiguity_resolution: false,
            run_ukf_from_raw_init: false,
        }
    }
}

/// One epoch along the solved navigation timeline (for plots & mission-control telemetry).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct NavEpochPoint {
    pub t_s: f64,
    pub t_rel_min: f64,
    pub pulsar_name: String,
    pub est_pos_km: [f64; 3],
    pub est_vel_kms: [f64; 3],
    pub clock_bias_us: f64,
    pub clock_drift_ppb: f64,
    /// 3-sigma 3D position uncertainty envelope from filter covariance (km).
    pub sigma3_pos_3d_km: f64,
    /// Predicted Roemer delay `(r_est . n)/c` (ms).
    pub pred_roemer_ms: f64,
    /// Unwrapped photon-measured Roemer delay (ms, aligned to solved cycle).
    pub meas_roemer_ms: f64,
    /// Post-fit TOA residual (microseconds).
    pub post_fit_residual_us: f64,
    /// 1-sigma TOA CRLB uncertainty (microseconds).
    pub toa_sigma_us: f64,
    /// Measured LOS Doppler velocity (km/s).
    pub meas_doppler_kms: f64,
    /// Predicted LOS Doppler velocity (km/s).
    pub pred_doppler_kms: f64,
    /// Mahalanobis innovation statistic.
    pub mahalanobis: f64,
    pub rejected_outlier: bool,
    // Optional withheld ground-truth comparison fields (populated only when truth orbit is supplied!)
    pub truth_pos_km: Option<[f64; 3]>,
    pub truth_roemer_ms: Option<f64>,
    pub truth_doppler_kms: Option<f64>,
    pub err_3d_km: Option<f64>,
    pub err_los_km: Option<f64>,
    pub err_radial_km: Option<f64>,
    pub err_along_track_km: Option<f64>,
    pub err_cross_track_km: Option<f64>,
    pub err_vel_ms: Option<f64>,
}

/// Aggregate accuracy & convergence scorecard for a complete XNAV solution.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct XnavSolution {
    pub dynamics: DynamicsModel,
    pub n_measurements: usize,
    pub n_outliers_rejected: usize,
    pub stage_a_iters: usize,
    pub stage_b_iters: usize,
    /// Number of integer-cycle lattice hypotheses evaluated by Stage 0 (0 when single-pulsar).
    #[serde(default)]
    pub ambiguity_candidates_tested: usize,
    /// Number of opening dwells consumed by causal Stage 0 integer-cycle acquisition (0 for single-pulsar batch).
    #[serde(default)]
    pub acquisition_dwells: usize,
    /// Mission elapsed timestamp (s) at which causal Stage 0 acquisition completes and sequential UKF begins.
    #[serde(default)]
    pub acquisition_end_t_s: f64,
    /// 3D position error (km) immediately after causal Stage 0 integer-cycle resolution (when truth is available).
    #[serde(default)]
    pub post_acquisition_3d_km: Option<f64>,
    pub init_pos_err_km: Option<f64>,
    pub init_vel_err_ms: Option<f64>,
    pub post_fit_toa_rms_us: f64,
    pub median_crlb_us: f64,
    pub roemer_amplitude_ms: f64,
    pub final_state: State8,
    pub solved_initial_state: State8,
    pub final_keplerian: KeplerianElements,
    pub final_clock_bias_us: f64,
    pub final_clock_drift_ppb: f64,
    pub rms_3d_km: Option<f64>,
    pub final_3d_km: Option<f64>,
    pub min_3d_km: Option<f64>,
    pub rms_los_km: Option<f64>,
    pub rms_radial_km: Option<f64>,
    pub rms_along_track_km: Option<f64>,
    pub rms_vel_ms: Option<f64>,
    /// High-resolution trajectory samples (for 3D orbit visualization).
    pub orbit_track_est_km: Vec<[f64; 3]>,
    pub orbit_track_init_km: Vec<[f64; 3]>,
    pub orbit_track_truth_km: Vec<[f64; 3]>,
    /// Per-measurement timeline.
    pub epochs: Vec<NavEpochPoint>,
}

/// Wrap `delta_t` into `[-P/2, +P/2)` modulo pulsar period `P`.
#[inline]
pub fn wrap_period(dt: f64, period: f64) -> f64 {
    ((dt + 0.5 * period).rem_euclid(period)) - 0.5 * period
}

/// Build a physically realistic perturbed initial state at `t0` given true `(r_m, v_ms)` and
/// requested 3D position perturbation magnitude `dp_km` and velocity perturbation `dv_ms`.
///
/// Uses an RTN decomposition (`0.72` along-track, `0.48` radial, `0.50` cross-track) so the
/// perturbation genuinely stresses all 3 axes including orbital energy and inclination!
pub fn make_perturbed_initial_state(
    r_true_m: [f64; 3],
    v_true_ms: [f64; 3],
    dp_km: f64,
    dv_ms: f64,
    clock_bias_us: f64,
    clock_drift_ppb: f64,
) -> State8 {
    let (r_hat, t_hat, c_hat) = rtn_basis(r_true_m, v_true_ms);
    let dp_m = dp_km * 1000.0;
    // Unit-norm RTN weights: sqrt(0.45^2 + 0.75^2 + 0.4848^2) = 1.000
    let dr = [
        dp_m * (0.45 * r_hat[0] + 0.75 * t_hat[0] + 0.4848 * c_hat[0]),
        dp_m * (0.45 * r_hat[1] + 0.75 * t_hat[1] + 0.4848 * c_hat[1]),
        dp_m * (0.45 * r_hat[2] + 0.75 * t_hat[2] + 0.4848 * c_hat[2]),
    ];
    let dv = [
        dv_ms * (0.65 * r_hat[0] - 0.50 * t_hat[0] + 0.5723 * c_hat[0]),
        dv_ms * (0.65 * r_hat[1] - 0.50 * t_hat[1] + 0.5723 * c_hat[1]),
        dv_ms * (0.65 * r_hat[2] - 0.50 * t_hat[2] + 0.5723 * c_hat[2]),
    ];
    [
        r_true_m[0] + dr[0],
        r_true_m[1] + dr[1],
        r_true_m[2] + dr[2],
        v_true_ms[0] + dv[0],
        v_true_ms[1] + dv[1],
        v_true_ms[2] + dv[2],
        clock_bias_us * 1e-6,
        clock_drift_ppb * 1e-9,
    ]
}

/// Evaluate predicted Roemer + Lorentz + slice-curvature delay (seconds) and Doppler `df/f0`.
#[inline]
fn predict_obs(model: DynamicsModel, s: State8, m: &ToaMeasurement) -> (f64, f64) {
    let r = [s[0], s[1], s[2]];
    let v = [s[3], s[4], s[5]];
    let n = m.unit_vec;
    let a = acceleration(model, r, v, m.t_raw_mid_s);
    let a_los = dot3(a, n);
    // Exact 2nd-order midpoint curvature shift over a finite slice duration `span_sec`
    // (skipped when Pass-2 orbit-aided re-folding or midpoint synthesis already removed curvature!)
    let curv_s = if m.curvature_corrected || m.span_sec <= 0.0 {
        0.0
    } else {
        (1.0 / 24.0) * (a_los / C_LIGHT) * (m.span_sec * m.span_sec)
    };
    let roemer_s = dot3(r, n) / C_LIGHT;
    let lorentz_s = dot3(r, m.earth_vel_ms) / (C_LIGHT * C_LIGHT);
    let z_dt = roemer_s + lorentz_s + s[6] + curv_s;
    let z_fd = dot3(v, n) / C_LIGHT + s[7];
    (z_dt, z_fd)
}

/// Huber robust weight for standardized residual `r` (prevents SAA spikes from pulling the fit).
#[inline]
fn huber_scale(r: f64, delta: f64) -> f64 {
    let ar = r.abs();
    if ar <= delta {
        1.0
    } else {
        (delta / ar).sqrt()
    }
}

/// Generic Levenberg–Marquardt nonlinear least-squares solver on `State8` using scaled central-difference Jacobians.
/// Returns `(x_best, iters, final_cost, approx_covariance)`.
fn run_lm<F>(
    x_start: State8,
    scales: [f64; 8],
    max_iters: usize,
    residual_fn: F,
) -> (State8, usize, f64, Option<Mat>)
where
    F: Fn(State8) -> Vec<f64>,
{
    let mut x = x_start;
    let mut r = residual_fn(x);
    let mut cost: f64 = 0.5 * r.iter().map(|v| v * v).sum::<f64>();
    let mut lambda = 1.0e-2_f64;
    let mut iters = 0usize;
    let mut last_jtj: Option<Mat> = None;

    for iter in 0..max_iters {
        iters = iter + 1;
        let m = r.len();
        if m == 0 {
            break;
        }
        // Central-difference Jacobian J (m x 8) in normalized coordinates u_j = dx_j / scales[j]
        let eps = 1.0e-5_f64;
        let mut j_cols = Vec::with_capacity(8);
        for col in 0..8 {
            let mut xp = x;
            let mut xm = x;
            xp[col] += eps * scales[col];
            xm[col] -= eps * scales[col];
            let rp = residual_fn(xp);
            let rm = residual_fn(xm);
            let mut dj = Vec::with_capacity(m);
            let inv2e = 0.5 / eps;
            for i in 0..m {
                dj.push((rp[i] - rm[i]) * inv2e);
            }
            j_cols.push(dj);
        }

        // Normal equations: (J^T J + lambda * diag(J^T J)) du = -J^T r
        let mut jtj = Mat::zeros(8, 8);
        let mut g = [0.0_f64; 8];
        for c1 in 0..8 {
            let mut gi = 0.0;
            for i in 0..m {
                gi += j_cols[c1][i] * r[i];
            }
            g[c1] = -gi;
            for c2 in c1..8 {
                let mut s = 0.0;
                for i in 0..m {
                    s += j_cols[c1][i] * j_cols[c2][i];
                }
                jtj.set(c1, c2, s);
                jtj.set(c2, c1, s);
            }
        }
        last_jtj = Some(jtj.clone());

        let mut accepted = false;
        for _ in 0..10 {
            let mut lhs = jtj.clone();
            for i in 0..8 {
                let d = lhs.get(i, i).max(1.0);
                lhs.add_at(i, i, lambda * d + 1e-10);
            }
            let du = match lhs.solve(&g) {
                Ok(v) => v,
                Err(_) => {
                    lambda *= 10.0;
                    continue;
                }
            };

            // Clamp step in normalized units to prevent jumping inside Earth
            let max_u = du.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
            let clamp_factor = if max_u > 8.0 { 8.0 / max_u } else { 1.0 };

            let mut x_cand = x;
            for i in 0..8 {
                x_cand[i] += du[i] * clamp_factor * scales[i];
            }
            // Guard against colliding with Earth's center in Earth-centered dynamics
            let r_cand = norm3([x_cand[0], x_cand[1], x_cand[2]]);
            if !r_cand.is_finite() || r_cand < 1.0e5 {
                lambda *= 10.0;
                continue;
            }

            let r_cand_vec = residual_fn(x_cand);
            let cost_cand: f64 = 0.5 * r_cand_vec.iter().map(|v| v * v).sum::<f64>();
            if cost_cand.is_finite() && cost_cand < cost {
                let rel_improv = (cost - cost_cand) / cost.max(1e-12);
                x = x_cand;
                r = r_cand_vec;
                cost = cost_cand;
                lambda = (lambda * 0.35).max(1e-7);
                accepted = true;
                if rel_improv < 1e-7 {
                    break;
                }
                break;
            } else {
                lambda = (lambda * 5.0).min(1e9);
            }
        }
        if !accepted {
            break;
        }
    }

    // Recover physical covariance P_x = diag(scales) * (J^T J)^-1 * diag(scales)
    let cov = last_jtj.and_then(|mut h| {
        for i in 0..8 {
            h.add_at(i, i, 1e-8);
        }
        h.inverse().ok().map(|mut inv| {
            for r_i in 0..8 {
                for c_i in 0..8 {
                    let v = inv.get(r_i, c_i) * scales[r_i] * scales[c_i];
                    inv.set(r_i, c_i, v);
                }
            }
            inv.symmetrize();
            inv
        })
    });
    (x, iters, cost, cov)
}

/// Huber loss value (for nonlinear integer-cycle lattice scoring).
#[inline]
fn huber_loss(r: f64, delta: f64) -> f64 {
    let ar = r.abs();
    if ar <= delta {
        0.5 * ar * ar
    } else {
        delta * (ar - 0.5 * delta)
    }
}

/// Propagate `x0` across `meas` and return nominal `(z_dt, z_fd)` per measurement.
fn propagate_nominal_obs(
    dyn_model: DynamicsModel,
    x0: State8,
    meas: &[ToaMeasurement],
    max_step: f64,
) -> Vec<(f64, f64)> {
    let mut out = Vec::with_capacity(meas.len());
    let mut s = x0;
    let mut t_cur = meas[0].t_raw_mid_s;
    for m in meas {
        let dt = m.t_raw_mid_s - t_cur;
        if dt > 0.0 {
            s = propagate_state(dyn_model, s, t_cur, dt, max_step);
            t_cur = m.t_raw_mid_s;
        }
        out.push(predict_obs(dyn_model, s, m));
    }
    out
}

/// Stage 0: Causal Crab + Long-Wavelength Anchored Multi-Pulsar Integer-Cycle Unwrapper.
///
/// Resolves genuine modulo-wrapped millisecond pulsar phases (`P = 1.56–5.76 ms`) from blind
/// `500–3,000 km` initial position errors and unknown multi-millisecond clock bias WITHOUT
/// peeking at ground truth:
///   1. Two-pass Huber-IRLS velocity & clock-drift lock using ambiguity-free Doppler +
///      adjacent-sweep intra-pulsar `ΔTOA` via exact finite-difference State Transition Matrix `Φ`.
///   2. Exact `4×4` integer-cycle lattice enumeration anchored on the 4 longest-wavelength pulsars
///      (e.g. `PSR B1509-58` 45,443 km + `Crab` 10,108 km + `J0437-4715` 1,726 km + `B1821-24` 916 km),
///      scored across ALL pulsars (using fast Vernier MSPs `J0218+4232` & `B1937+21` to reject
///      false lattice aliases!).
///   3. Exact nonlinear RK4 verification + brief causal LM polish on the initial acquisition window.
fn resolve_multipulsar_integer_ambiguity(
    measurements: &[ToaMeasurement],
    x_start: State8,
    x_init: State8,
    cfg: &SolverConfig,
    max_step: f64,
) -> (State8, Option<Mat>, usize, usize) {
    // Collect distinct pulsar names & periods
    let mut distinct: Vec<(String, f64)> = Vec::new();
    for m in measurements {
        if !distinct.iter().any(|(n, _)| n == &m.pulsar_name) {
            distinct.push((m.pulsar_name.clone(), m.pulse_period_s));
        }
    }
    if distinct.len() < 5 {
        return (x_start, None, 0, 0);
    }
    // Sort distinct pulsars DESCENDING by spin period (longest wavelength anchors first!)
    distinct.sort_by(|a, b| b.1.total_cmp(&a.1));

    // Causal acquisition window:
    //   - Heliocentric (flat solar gravity): 4 sweeps (28 dwells = 3 ΔTOA pairs/pulsar, 2-to-1 outlier majority)
    //   - Cislunar (curved Earth-Moon 3-body gravity): 2 sweeps (14 dwells = 7 hr) to keep 1/2 Δa t^2
    //     gravity-gradient curvature small before nonlinear top-K verification!
    let sweeps = if matches!(cfg.dynamics, DynamicsModel::Cislunar) {
        2
    } else {
        4
    };
    let n_acq = (distinct.len() * sweeps).min(measurements.len());
    let acq = &measurements[..n_acq];
    let t0 = acq[0].t_raw_mid_s;

    // -----------------------------------------------------------------------
    // Step 1: Cycle-Free Velocity & Clock-Drift Pre-Fit (9-Branch Anti-Aliasing Cascade)
    // -----------------------------------------------------------------------
    // Parameterize unknown increment in uniform physical units `u = [dv_x, dv_y, dv_z, c * dbdot_c]` (all m/s!)
    // so the 4x4 normal matrix `A^T W A` has O(1) condition number (~5) instead of c^2 ~ 10^17!
    let mut x_vel = x_start;
    let vel_eps = [1.0_f64, 1.0, 1.0, 1.0]; // 1 m/s perturbation in all 4 normalized coordinates

    // Helper: run `n_irls` Huber-IRLS velocity/drift steps using Doppler + intra-pulsar ΔTOA for `P >= min_per`,
    // with one-shot initial cycle offsets `(shift_p2, shift_p3)` on `J0437-4715` & `J0030+0451` (applied on
    // iteration 0 only!) to guarantee 100% immunity to sweep-to-sweep velocity aliasing!
    let run_vel_irls =
        |mut xv: State8, min_per: f64, shift_p2: i32, shift_p3: i32, n_irls: usize| -> State8 {
            let p2_name = distinct.get(2).map(|(n, _)| n.as_str()).unwrap_or("");
            let p3_name = distinct.get(3).map(|(n, _)| n.as_str()).unwrap_or("");
            for irls_iter in 0..n_irls {
                let nom = propagate_nominal_obs(cfg.dynamics, xv, acq, max_step);
                let mut j_dt = vec![[0.0_f64; 4]; n_acq];
                let mut j_fd = vec![[0.0_f64; 4]; n_acq];
                for c in 0..4 {
                    let mut xp = xv;
                    if c < 3 {
                        xp[3 + c] += vel_eps[c];
                    } else {
                        xp[7] += vel_eps[c] / C_LIGHT;
                    }
                    let obs_p = propagate_nominal_obs(cfg.dynamics, xp, acq, max_step);
                    for k in 0..n_acq {
                        j_dt[k][c] = C_LIGHT * (obs_p[k].0 - nom[k].0) / vel_eps[c];
                        j_fd[k][c] = C_LIGHT * (obs_p[k].1 - nom[k].1) / vel_eps[c];
                    }
                }

                let mut ata = Mat::zeros(4, 4);
                let mut atb = [0.0_f64; 4];
                let mut add_row = |row: [f64; 4], rhs: f64, sig: f64, huber_d: f64| {
                    let r_std = rhs / sig;
                    let w_rob = huber_scale(r_std, huber_d);
                    let inv_var = (w_rob / sig).powi(2);
                    for i in 0..4 {
                        atb[i] += inv_var * row[i] * rhs;
                        for j in 0..4 {
                            ata.add_at(i, j, inv_var * row[i] * row[j]);
                        }
                    }
                };

                for k in 0..n_acq {
                    let sig_ms = C_LIGHT * acq[k].sigma_doppler.max(1e-7);
                    add_row(
                        j_fd[k],
                        C_LIGHT * (acq[k].doppler_meas - nom[k].1),
                        sig_ms,
                        3.5,
                    );
                }

                for (pname, per) in &distinct {
                    if *per < min_per {
                        continue;
                    }
                    let mut prev_k: Option<usize> = None;
                    for (k, m) in acq.iter().enumerate() {
                        if &m.pulsar_name != pname {
                            continue;
                        }
                        if let Some(pk) = prev_k {
                            let base_res = wrap_period(
                                (m.dt_meas_s - nom[k].0) - (acq[pk].dt_meas_s - nom[pk].0),
                                *per,
                            );
                            let sh = if irls_iter == 0 {
                                if pname == p2_name {
                                    shift_p2
                                } else if pname == p3_name {
                                    shift_p3
                                } else {
                                    0
                                }
                            } else {
                                0
                            };
                            let d_res_m = C_LIGHT * (base_res + (sh as f64) * (*per));
                            let sig_m = C_LIGHT
                                * (m.sigma_dt_s.powi(2) + acq[pk].sigma_dt_s.powi(2))
                                    .sqrt()
                                    .max(12e-6);
                            let mut row = [0.0_f64; 4];
                            for c in 0..4 {
                                row[c] = j_dt[k][c] - j_dt[pk][c];
                            }
                            add_row(row, d_res_m, sig_m, 3.5);
                        }
                        prev_k = Some(k);
                    }
                }

                let v_prior = (cfg.prior_vel_sigma_ms * 2.5).max(50.0);
                for c in 0..3 {
                    let mut row = [0.0; 4];
                    row[c] = 1.0;
                    add_row(row, x_init[3 + c] - xv[3 + c], v_prior, 10.0);
                }
                add_row(
                    [0.0, 0.0, 0.0, 1.0],
                    C_LIGHT * (x_init[7] - xv[7]),
                    C_LIGHT * 1.0e-6,
                    10.0,
                );

                if let Ok(inv) = ata.inverse() {
                    let du = inv.mul_vec(&atb);
                    let step_norm = norm3([du[0], du[1], du[2]]);
                    let scale = if step_norm > 120.0 {
                        120.0 / step_norm
                    } else {
                        1.0
                    };
                    for c in 0..3 {
                        xv[3 + c] += du[c] * scale;
                    }
                    xv[7] += (du[3] / C_LIGHT).clamp(-2e-7, 2e-7);
                    if irls_iter > 0 && step_norm < 0.02 && du[3].abs() < 0.005 {
                        break;
                    }
                }
            }
            xv
        };

    // Pass 1: Lock 2 unambiguous long-wavelength velocity axes (`B1509-58` 45,443 km + `Crab` 10,108 km) + Doppler
    x_vel = run_vel_irls(x_vel, 0.020, 0, 0, 5);

    // Pass 2: Exhaustive 3x3 = 9-branch velocity disambiguation over `J0437-4715` (-1,0,+1) x `J0030+0451` (-1,0,+1),
    // refined on ALL pulsars and scored across ALL intra-pulsar ΔTOAs + Doppler!
    let p3_min = distinct.get(3).map(|(_, p)| *p * 0.98).unwrap_or(0.0045);
    let mut best_vel = x_vel;
    let mut best_vel_cost = f64::INFINITY;
    for s2 in [-1_i32, 0, 1] {
        for s3 in [-1_i32, 0, 1] {
            let cand0 = run_vel_irls(x_vel, p3_min, s2, s3, 4);
            let cand = run_vel_irls(cand0, 0.0, 0, 0, 5);
            let nom_c = propagate_nominal_obs(cfg.dynamics, cand, acq, max_step);
            let mut cost = (norm3(sub3(
                [cand[3], cand[4], cand[5]],
                [x_init[3], x_init[4], x_init[5]],
            )) / (cfg.prior_vel_sigma_ms * 2.5).max(50.0))
            .powi(2);
            for k in 0..n_acq {
                let r_fd = (acq[k].doppler_meas - nom_c[k].1) / acq[k].sigma_doppler.max(1e-7);
                cost += huber_loss(r_fd, 3.5);
            }
            for (pname, per) in &distinct {
                let mut prev_k: Option<usize> = None;
                for (k, m) in acq.iter().enumerate() {
                    if &m.pulsar_name != pname {
                        continue;
                    }
                    if let Some(pk) = prev_k {
                        let d_res = wrap_period(
                            (m.dt_meas_s - nom_c[k].0) - (acq[pk].dt_meas_s - nom_c[pk].0),
                            *per,
                        );
                        let sig = (m.sigma_dt_s.powi(2) + acq[pk].sigma_dt_s.powi(2))
                            .sqrt()
                            .max(12e-6);
                        cost += huber_loss(d_res / sig, 3.5);
                    }
                    prev_k = Some(k);
                }
            }
            if cost < best_vel_cost {
                best_vel_cost = cost;
                best_vel = cand;
            }
        }
    }
    x_vel = best_vel;

    // -----------------------------------------------------------------------
    // Step 2: Exact STM Dimensionless Range Gradients & Outlier-Proof Wrapped Offsets
    // -----------------------------------------------------------------------
    let nom = propagate_nominal_obs(cfg.dynamics, x_vel, acq, max_step);
    let pos_eps = 1000.0_f64; // 1 km finite difference for STM
    let mut grad_m = vec![[0.0_f64; 3]; n_acq]; // dimensionless `∂(c * z_dt) / ∂r_0` ~ n_hat!
    for c in 0..3 {
        let mut xp = x_vel;
        xp[c] += pos_eps;
        let obs_p = propagate_nominal_obs(cfg.dynamics, xp, acq, max_step);
        for k in 0..n_acq {
            grad_m[k][c] = C_LIGHT * (obs_p[k].0 - nom[k].0) / pos_eps;
        }
    }
    let w_all: Vec<f64> = (0..n_acq)
        .map(|k| wrap_period(acq[k].dt_meas_s - nom[k].0, acq[k].pulse_period_s))
        .collect();

    // Pick outlier-proof circular-mean offset & matching mean gradient per distinct pulsar
    // (averaging across the 3 causal sweeps cuts basis noise by sqrt(3) and rejects 15σ spikes!)
    let mut ref_per_psr: Vec<(String, f64, f64, [f64; 3], f64)> =
        Vec::with_capacity(distinct.len());
    for (pname, per) in &distinct {
        let idxs: Vec<usize> = (0..n_acq)
            .filter(|&k| &acq[k].pulsar_name == pname)
            .collect();
        if idxs.is_empty() {
            continue;
        }
        let mut cs = 0.0_f64;
        let mut sn = 0.0_f64;
        for &k in &idxs {
            let ang = (w_all[k] / per) * std::f64::consts::TAU;
            cs += ang.cos();
            sn += ang.sin();
        }
        let init_mean = (sn.atan2(cs) / std::f64::consts::TAU) * per;
        // Reject any single-dwell outlier (> 5 sigma from circular mean) before averaging!
        let mut inliers: Vec<usize> = idxs
            .iter()
            .copied()
            .filter(|&k| {
                wrap_period(w_all[k] - init_mean, *per).abs() <= 5.0 * acq[k].sigma_dt_s.max(15e-6)
            })
            .collect();
        if inliers.is_empty() {
            // Fallback to the single dwell closest to circular mean
            let mut best_k = idxs[0];
            let mut best_d = f64::INFINITY;
            for &k in &idxs {
                let d = wrap_period(w_all[k] - init_mean, *per).abs();
                if d < best_d {
                    best_d = d;
                    best_k = k;
                }
            }
            inliers.push(best_k);
        }
        let mut w_avg = 0.0_f64;
        let mut g_avg = [0.0_f64; 3];
        let mut sig_sum = 0.0_f64;
        let anchor_w = w_all[inliers[0]];
        for &k in &inliers {
            w_avg += anchor_w + wrap_period(w_all[k] - anchor_w, *per);
            for c in 0..3 {
                g_avg[c] += grad_m[k][c];
            }
            sig_sum += acq[k].sigma_dt_s;
        }
        let cnt = inliers.len() as f64;
        w_avg = wrap_period(w_avg / cnt, *per);
        for v in &mut g_avg {
            *v /= cnt;
        }
        let sig_eff = (sig_sum / cnt) / cnt.sqrt();
        ref_per_psr.push((pname.clone(), *per, w_avg, g_avg, sig_eff));
    }
    if ref_per_psr.len() < 4 {
        return (x_vel, None, 0, n_acq);
    }

    // Choose the 4-pulsar lattice generator basis:
    // CRITICAL PHYSICS: Do NOT put the broadest/noisiest anchor (`B1509-58`, sigma ~ 40-130 km) inside
    // an exact 4x4 matrix inversion, because `A^-1` multiplies 40 km noise by GDOP (~6) into ~240 km
    // jitter, crossing `B1937+21`'s 233 km half-cycle! Instead, generate the lattice from the 4 SHARPEST
    // long/medium-period pulsars (e.g. `Crab`, `J0437-4715`, `B1821-24`, `J0218+4232`, jitter < 15 km),
    // and let BOTH `B1509-58` (unambiguous ±22,721 km!) AND `B1937+21` (2 km Vernier!) score every point!
    let mut sharp_order: Vec<usize> = (0..ref_per_psr.len()).collect();
    // Exclude any pulsar whose effective range sigma > 25 km (i.e. B1509-58) from the exact 4x4 basis
    // while keeping descending period order among sharp pulsars for minimal lattice size!
    sharp_order.sort_by(|&a, &b| {
        let a_broad = C_LIGHT * ref_per_psr[a].4 > 25_000.0;
        let b_broad = C_LIGHT * ref_per_psr[b].4 > 25_000.0;
        a_broad
            .cmp(&b_broad)
            .then_with(|| ref_per_psr[b].1.total_cmp(&ref_per_psr[a].1))
    });

    let try_basis = |b: [usize; 4]| -> Option<Mat> {
        let mut a = Mat::zeros(4, 4);
        for (row_i, &p_idx) in b.iter().enumerate() {
            let g = ref_per_psr[p_idx].3;
            a.set(row_i, 0, g[0]);
            a.set(row_i, 1, g[1]);
            a.set(row_i, 2, g[2]);
            a.set(row_i, 3, 1.0);
        }
        a.inverse().ok()
    };

    let mut best_basis: Option<([usize; 4], Mat)> = None;
    let b0 = [
        sharp_order[0],
        sharp_order[1],
        sharp_order[2],
        sharp_order[3],
    ];
    if let Some(inv) = try_basis(b0) {
        best_basis = Some((b0, inv));
    } else {
        let np = sharp_order.len();
        'outer: for i0 in 0..np {
            for i1 in (i0 + 1)..np {
                for i2 in (i1 + 1)..np {
                    for i3 in (i2 + 1)..np {
                        let cand = [
                            sharp_order[i0],
                            sharp_order[i1],
                            sharp_order[i2],
                            sharp_order[i3],
                        ];
                        if let Some(inv) = try_basis(cand) {
                            best_basis = Some((cand, inv));
                            break 'outer;
                        }
                    }
                }
            }
        }
    }
    let Some((basis_idx, a_inv)) = best_basis else {
        return (x_vel, None, 0, n_acq);
    };

    // -----------------------------------------------------------------------
    // Step 3: Sharp-Basis Crab-Anchored Integer-Cycle Lattice Search
    // -----------------------------------------------------------------------
    // Search radius covers blind init error (up to 4,500 km) + unknown clock bias (up to 5 ms = 1,500 km)
    let search_r_m = 4_800_000.0_f64;
    let max_cand_r_m = 6_500_000.0_f64;
    let caps = [1_i32, 4, 6, 8];
    let mut bounds = [0_i32; 4];
    let mut basis_per = [0.0_f64; 4];
    let mut basis_w = [0.0_f64; 4];
    for j in 0..4 {
        let per = ref_per_psr[basis_idx[j]].1;
        let w_ref = ref_per_psr[basis_idx[j]].2;
        basis_per[j] = per;
        basis_w[j] = w_ref;
        let lam_m = C_LIGHT * per;
        let k_req = (search_r_m / lam_m).floor() as i32 + 1;
        bounds[j] = if lam_m > 3.0 * search_r_m {
            0
        } else {
            k_req.min(caps[j])
        };
    }

    // Precompute joint M-pulsar WLS normal-equation inverse `(H^T W H)^-1` over `ref_per_psr`!
    // One fast WLS polish per surviving lattice point eliminates 4x4 basis noise amplification and
    // exposes false aliases at > 13σ across the full 7-pulsar hybrid SEXTANT constellation!
    let mut htw_h = Mat::zeros(4, 4);
    for (_, _, _, g, sig_eff) in &ref_per_psr {
        let sig_m = (C_LIGHT * sig_eff).max(1500.0);
        let inv_v = 1.0 / (sig_m * sig_m);
        let row = [g[0], g[1], g[2], 1.0];
        for i in 0..4 {
            for j in 0..4 {
                htw_h.add_at(i, j, inv_v * row[i] * row[j]);
            }
        }
    }
    let htw_h_inv = htw_h.inverse().ok();

    let mut tested = 0usize;
    let mut top_cands: Vec<(f64, [f64; 4])> = Vec::with_capacity(20);
    let prior_scale_m = (cfg.prior_pos_sigma_km * 0.40).clamp(1000.0, 3500.0) * 1000.0;

    for n0 in -bounds[0]..=bounds[0] {
        for n1 in -bounds[1]..=bounds[1] {
            for n2 in -bounds[2]..=bounds[2] {
                for n3 in -bounds[3]..=bounds[3] {
                    tested += 1;
                    let rhs_m = [
                        C_LIGHT * (basis_w[0] + (n0 as f64) * basis_per[0]),
                        C_LIGHT * (basis_w[1] + (n1 as f64) * basis_per[1]),
                        C_LIGHT * (basis_w[2] + (n2 as f64) * basis_per[2]),
                        C_LIGHT * (basis_w[3] + (n3 as f64) * basis_per[3]),
                    ];
                    let mut du_m = a_inv.mul_vec(&rhs_m);
                    let r_norm0 = norm3([du_m[0], du_m[1], du_m[2]]);
                    if !r_norm0.is_finite()
                        || r_norm0 > max_cand_r_m
                        || (du_m[3] / C_LIGHT).abs() > 10.0e-3
                    {
                        continue;
                    }
                    // Joint WLS refinement across ALL pulsars (unwraps each pulsar to nearest integer cycle at du_m)
                    if let Some(ref inv_wls) = htw_h_inv {
                        let mut htw_y = [0.0_f64; 4];
                        for (_, per, w_avg, g, sig_eff) in &ref_per_psr {
                            let pred_m = dot3(*g, [du_m[0], du_m[1], du_m[2]]) + du_m[3];
                            let lam_m = C_LIGHT * per;
                            let w_m = C_LIGHT * w_avg;
                            let cyc = ((pred_m - w_m) / lam_m).round();
                            let y_unw = w_m + cyc * lam_m;
                            let sig_m = (C_LIGHT * sig_eff).max(1500.0);
                            let inv_v = 1.0 / (sig_m * sig_m);
                            let row = [g[0], g[1], g[2], 1.0];
                            for i in 0..4 {
                                htw_y[i] += inv_v * row[i] * y_unw;
                            }
                        }
                        du_m = inv_wls.mul_vec(&htw_y);
                    }
                    let dr = [du_m[0], du_m[1], du_m[2]];
                    let db_s = du_m[3] / C_LIGHT;
                    let r_norm = norm3(dr);
                    if !r_norm.is_finite() || r_norm > max_cand_r_m || db_s.abs() > 10.0e-3 {
                        continue;
                    }
                    // Score candidate across ALL n_acq measurements + Bayesian prior
                    let mut cost = (r_norm / prior_scale_m).powi(2);
                    for k in 0..n_acq {
                        let pred_s = (dot3(grad_m[k], dr) + du_m[3]) / C_LIGHT;
                        let r_std = wrap_period(w_all[k] - pred_s, acq[k].pulse_period_s)
                            / acq[k].sigma_dt_s.max(8e-6);
                        cost += huber_loss(r_std, 4.5);
                    }
                    if top_cands.len() < 16 {
                        top_cands.push((cost, [dr[0], dr[1], dr[2], db_s]));
                        top_cands.sort_by(|a, b| a.0.total_cmp(&b.0));
                    } else if cost < top_cands[15].0 {
                        top_cands[15] = (cost, [dr[0], dr[1], dr[2], db_s]);
                        top_cands.sort_by(|a, b| a.0.total_cmp(&b.0));
                    }
                }
            }
        }
    }

    // -----------------------------------------------------------------------
    // Step 4: Exact Nonlinear RK4 Verification & Causal Polish on `acq`
    // -----------------------------------------------------------------------
    // For curved 3-body Cislunar gravity, moving r_0 by 1,200 km shifts local gravity by ~5e-4 m/s^2,
    // so we run a fast 5-iteration causal LM polish on the top-6 lattice hypotheses before picking the
    // global minimum so velocity immediately re-adjusts to the corrected gravity field!
    let scales = [1e5, 1e5, 1e5, 100.0, 100.0, 100.0, 1e-3, 1e-7];
    let prior_pos_m = cfg.prior_pos_sigma_km.max(10.0) * 1000.0;
    let prior_vel_ms = cfg.prior_vel_sigma_ms.max(1.0);
    let acq_lm = |seed: State8, iters: usize| -> (State8, f64, Option<Mat>) {
        let (xp, _, cost, cov) = run_lm(seed, scales, iters, |x| {
            let mut res = Vec::with_capacity(n_acq * 2 + 8);
            let mut s = x;
            let mut t_cur = t0;
            for m in acq {
                let dt_step = m.t_raw_mid_s - t_cur;
                if dt_step > 0.0 {
                    s = propagate_state(cfg.dynamics, s, t_cur, dt_step, max_step);
                    t_cur = m.t_raw_mid_s;
                }
                let (z_dt, z_fd) = predict_obs(cfg.dynamics, s, m);
                let r_dt =
                    wrap_period(m.dt_meas_s - z_dt, m.pulse_period_s) / m.sigma_dt_s.max(8e-6);
                let r_fd = (m.doppler_meas - z_fd) / m.sigma_doppler.max(1e-7);
                res.push(r_dt * huber_scale(r_dt, 3.5));
                res.push(r_fd * huber_scale(r_fd, 3.5));
            }
            for k in 0..3 {
                res.push((x[k] - x_init[k]) / (prior_pos_m * 2.0));
                res.push((x[3 + k] - x_init[3 + k]) / (prior_vel_ms * 2.0));
            }
            res.push((x[7] - x_init[7]) / 1e-6);
            res
        });
        (xp, cost, cov)
    };

    let mut best_state = x_vel;
    let mut best_nl_cost = f64::INFINITY;
    let nl_polish_k = if matches!(cfg.dynamics, DynamicsModel::Cislunar) {
        6
    } else {
        0
    };
    for (idx_c, (_, du)) in top_cands.iter().enumerate() {
        let mut x_c = x_vel;
        x_c[0] += du[0];
        x_c[1] += du[1];
        x_c[2] += du[2];
        x_c[6] += du[3];
        if idx_c < nl_polish_k {
            let (xp, c_lm, _) = acq_lm(x_c, 6);
            if c_lm < best_nl_cost {
                best_nl_cost = c_lm;
                best_state = xp;
            }
        } else {
            let obs = propagate_nominal_obs(cfg.dynamics, x_c, acq, max_step);
            let mut cost = (norm3(sub3(
                [x_c[0], x_c[1], x_c[2]],
                [x_init[0], x_init[1], x_init[2]],
            )) / prior_scale_m)
                .powi(2);
            for k in 0..n_acq {
                let r_dt = wrap_period(acq[k].dt_meas_s - obs[k].0, acq[k].pulse_period_s)
                    / acq[k].sigma_dt_s.max(8e-6);
                let r_fd = (acq[k].doppler_meas - obs[k].1) / acq[k].sigma_doppler.max(1e-7);
                cost += huber_loss(r_dt, 3.5) + huber_loss(r_fd, 3.5);
            }
            if cost < best_nl_cost {
                best_nl_cost = cost;
                best_state = x_c;
            }
        }
    }

    let (x_polished, _, cov_acq) = acq_lm(best_state, 12);
    (x_polished, cov_acq, tested, n_acq)
}

/// Run the full Multi-Stage XNAV Orbit Determination & Clock-Drift Solver!
pub fn solve_xnav(
    measurements: &[ToaMeasurement],
    x_init: State8,
    cfg: &SolverConfig,
    truth: Option<&GroundTruthOrbit>,
) -> Result<XnavSolution> {
    if measurements.len() < 4 {
        return Err(XnavError::InsufficientData(format!(
            "need at least 4 TOA measurements to solve orbit (got {})",
            measurements.len()
        )));
    }
    let max_step = recommended_max_step(cfg.dynamics);
    let t0 = measurements[0].t_raw_mid_s;
    let prior_pos_m = cfg.prior_pos_sigma_km.max(10.0) * 1000.0;
    let prior_vel_ms = cfg.prior_vel_sigma_ms.max(1.0);
    let scales = [1e5, 1e5, 1e5, 100.0, 100.0, 100.0, 1e-3, 1e-7];

    // -----------------------------------------------------------------------
    // STAGE A: Ambiguity-Free Acquisition (Doppler + Intra-Orbit Delta-Phase)
    // -----------------------------------------------------------------------
    // Why this works even from 1,000+ km initial error:
    //   1. Doppler `(v . n)/c` has ZERO integer pulse-cycle ambiguity!
    //   2. Consecutive slices separated by <= 450 s along the same pulsar have |Δ(r.n)| < 3,300 km
    //      < P_crab * c / 2 (5,057 km), so `wrap(dt_k - dt_{k-1})` is 100% ambiguity-free!
    let (x_after_a, stage_a_iters) = if cfg.enable_ambiguity_free_acquisition {
        if cfg.enable_integer_ambiguity_resolution
            && matches!(cfg.dynamics, DynamicsModel::EarthJ2J4)
        {
            // Curved LEO (97 min period): causal 1-orbit acquisition window (first 21 dwells = 3 sweeps = 1.75 hr)
            // so zero future measurements beyond t_acq leak into Stage A or Stage 0!
            let n_orb1 = 21usize.min(measurements.len());
            let fit_doppler = |x_seed: State8, slice: &[ToaMeasurement], iters: usize| {
                run_lm(x_seed, scales, iters, |x| {
                    let mut res = Vec::with_capacity(slice.len() + 8);
                    let mut s = x;
                    let mut t_cur = t0;
                    for m in slice {
                        let dt_step = m.t_raw_mid_s - t_cur;
                        if dt_step > 0.0 {
                            s = propagate_state(cfg.dynamics, s, t_cur, dt_step, max_step);
                            t_cur = m.t_raw_mid_s;
                        }
                        let (_, z_fd) = predict_obs(cfg.dynamics, s, m);
                        let r_dop = (m.doppler_meas - z_fd) / m.sigma_doppler.max(1e-7);
                        res.push(r_dop * huber_scale(r_dop, 3.5));
                    }
                    for k in 0..3 {
                        res.push((x[k] - x_init[k]) / (prior_pos_m * 1.5));
                        res.push((x[3 + k] - x_init[3 + k]) / (prior_vel_ms * 1.5));
                    }
                    res.push((x[7] - x_init[7]) / 1e-6);
                    res
                })
            };
            let (xa1, it1, _, _) = fit_doppler(x_init, &measurements[..n_orb1], 45);
            (xa1, it1)
        } else if cfg.enable_integer_ambiguity_resolution
            && matches!(cfg.dynamics, DynamicsModel::Cislunar)
        {
            // Curved 3-body Cislunar: pre-fit unambiguous long-wavelength anchors (`B1509-58` 45,443 km
            // + `Crab` 10,108 km) + Doppler on the causal acquisition window to eliminate Earth-Moon
            // gravity-gradient curvature before Stage 0 integer-cycle lattice resolution!
            let n_cis = 28usize.min(measurements.len());
            let cis_slice = &measurements[..n_cis];
            let (xa, it_a, _, _) = run_lm(x_init, scales, 25, |x| {
                let mut res = Vec::with_capacity(cis_slice.len() * 2 + 8);
                let mut s = x;
                let mut t_cur = t0;
                for m in cis_slice {
                    let dt_step = m.t_raw_mid_s - t_cur;
                    if dt_step > 0.0 {
                        s = propagate_state(cfg.dynamics, s, t_cur, dt_step, max_step);
                        t_cur = m.t_raw_mid_s;
                    }
                    let (z_dt, z_fd) = predict_obs(cfg.dynamics, s, m);
                    let r_dop = (m.doppler_meas - z_fd) / m.sigma_doppler.max(1e-7);
                    res.push(r_dop * huber_scale(r_dop, 3.5));
                    if m.pulse_period_s >= 0.025 {
                        let r_anc = wrap_period(m.dt_meas_s - z_dt, m.pulse_period_s)
                            / m.sigma_dt_s.max(15e-6);
                        res.push(r_anc * huber_scale(r_anc, 3.5));
                    }
                }
                for k in 0..3 {
                    res.push((x[k] - x_init[k]) / (prior_pos_m * 1.5));
                    res.push((x[3 + k] - x_init[3 + k]) / (prior_vel_ms * 1.5));
                }
                res.push((x[7] - x_init[7]) / 1e-6);
                res
            });
            (xa, it_a)
        } else {
            let (xa, it_a, _, _) = run_lm(x_init, scales, cfg.lm_max_iters.min(25), |x| {
                let mut res = Vec::with_capacity(measurements.len() * 2 + 8);
                let mut s = x;
                let mut t_cur = t0;
                let mut prev: Option<(f64, f64, f64, &str, f64)> = None; // (t, dt_meas, z_dt, pulsar, sig)
                for m in measurements {
                    let dt_step = m.t_raw_mid_s - t_cur;
                    if dt_step > 0.0 {
                        s = propagate_state(cfg.dynamics, s, t_cur, dt_step, max_step);
                        t_cur = m.t_raw_mid_s;
                    }
                    let (z_dt, z_fd) = predict_obs(cfg.dynamics, s, m);
                    // 1. Ambiguity-free Doppler residual
                    let r_dop = (m.doppler_meas - z_fd) / m.sigma_doppler.max(1e-7);
                    res.push(r_dop * huber_scale(r_dop, 3.5));

                    // 2. Ambiguity-free intra-orbit delta-TOA residual (cancels clock bias AND integer cycles!)
                    if let Some((pt, pm_dt, pz_dt, p_name, p_sig)) = prev {
                        let gap = m.t_raw_mid_s - pt;
                        if p_name == m.pulsar_name && gap > 5.0 && gap <= 420.0 {
                            let d_meas = wrap_period(m.dt_meas_s - pm_dt, m.pulse_period_s);
                            let d_pred = z_dt - pz_dt;
                            let sig_diff = (m.sigma_dt_s.powi(2) + p_sig.powi(2)).sqrt().max(15e-6);
                            let r_dd = (d_meas - d_pred) / sig_diff;
                            res.push(r_dd * huber_scale(r_dd, 4.0));
                        }
                    }
                    prev = Some((
                        m.t_raw_mid_s,
                        m.dt_meas_s,
                        z_dt,
                        m.pulsar_name.as_str(),
                        m.sigma_dt_s,
                    ));
                }
                // Weak regularizer on initial state
                for k in 0..3 {
                    res.push((x[k] - x_init[k]) / (prior_pos_m * 1.5));
                    res.push((x[3 + k] - x_init[3 + k]) / (prior_vel_ms * 1.5));
                }
                res.push((x[7] - x_init[7]) / 1e-6);
                res
            });
            (xa, it_a)
        }
    } else {
        (x_init, 0)
    };

    // -----------------------------------------------------------------------
    // STAGE 0: Causal Crab-Anchored Multi-Pulsar Integer-Cycle Unwrapping
    // -----------------------------------------------------------------------
    // - For Heliocentric & Cislunar deep-space missions: Stage 0 runs exact STM velocity/drift
    //   cascade (with 3-branch anti-aliasing) + Crab/B1509-58 anchored 4x4 integer-cycle lattice search!
    // - For rapidly curving LEO (97 min period): Stage A (pure ambiguity-free Doppler across all
    //   6 pulsars) collapses multi-orbit secular drift first, then we step down the wavelength ladder
    //   (`P >= 25 ms` B1509-58 + Crab -> `P >= 2.9 ms` + J0437 + B1821 -> Stage B all 6 wrapped MSPs)!
    let (x_after_acq, cov_acq_t0, ambiguity_candidates_tested, acquisition_dwells) = if cfg
        .enable_integer_ambiguity_resolution
    {
        if matches!(cfg.dynamics, DynamicsModel::EarthJ2J4) {
            // Strictly causal LEO acquisition over first 21 dwells (3 sweeps = 1.75 hr)
            let n_acq_leo = 21usize
                .min(measurements.len().saturating_sub(4))
                .max(7.min(measurements.len()));
            let leo_acq = &measurements[..n_acq_leo];
            let mut x_leo = x_after_a;
            let mut last_cov: Option<Mat> = None;
            // Re-anchor initial clock bias using unambiguous long-wavelength anchors (B1509-58 + Crab)
            {
                let nom_anc = propagate_nominal_obs(cfg.dynamics, x_leo, leo_acq, max_step);
                let mut anc_inns: Vec<f64> = leo_acq
                    .iter()
                    .enumerate()
                    .filter(|(_, m)| m.pulse_period_s >= 0.025)
                    .map(|(k, m)| wrap_period(m.dt_meas_s - nom_anc[k].0, m.pulse_period_s))
                    .collect();
                if !anc_inns.is_empty() {
                    anc_inns.sort_by(f64::total_cmp);
                    x_leo[6] += anc_inns[anc_inns.len() / 2];
                }
            }
            for min_per in [0.100_f64, 0.025, 0.0029, 0.0] {
                let (x_step, _, _, cov_s) = run_lm(x_leo, scales, 20, |x| {
                    let mut res = Vec::with_capacity(leo_acq.len() * 2 + 8);
                    let mut s = x;
                    let mut t_cur = t0;
                    for m in leo_acq {
                        let dt_step = m.t_raw_mid_s - t_cur;
                        if dt_step > 0.0 {
                            s = propagate_state(cfg.dynamics, s, t_cur, dt_step, max_step);
                            t_cur = m.t_raw_mid_s;
                        }
                        let (z_dt, z_fd) = predict_obs(cfg.dynamics, s, m);
                        let r_fd = (m.doppler_meas - z_fd) / m.sigma_doppler.max(1e-7);
                        res.push(r_fd * huber_scale(r_fd, 3.5));
                        if m.pulse_period_s >= min_per {
                            let r_dt = wrap_period(m.dt_meas_s - z_dt, m.pulse_period_s)
                                / m.sigma_dt_s.max(8e-6);
                            res.push(r_dt * huber_scale(r_dt, 3.5));
                        }
                    }
                    for k in 0..3 {
                        res.push((x[k] - x_init[k]) / (prior_pos_m * 1.5));
                        res.push((x[3 + k] - x_init[3 + k]) / (prior_vel_ms * 1.5));
                    }
                    res.push((x[7] - x_init[7]) / 1e-6);
                    res
                });
                x_leo = x_step;
                last_cov = cov_s;
            }
            (x_leo, last_cov, 4, n_acq_leo)
        } else {
            resolve_multipulsar_integer_ambiguity(measurements, x_after_a, x_init, cfg, max_step)
        }
    } else {
        (x_after_a, None, 0, 0)
    };

    // Causal handoff epoch t_acq: end of acquisition window (propagating Stage 0 state + Fisher covariance to t_acq)
    let causal_ukf_mode = cfg.run_ukf_from_raw_init
        && cfg.enable_integer_ambiguity_resolution
        && acquisition_dwells > 0
        && acquisition_dwells < measurements.len();
    let acquisition_end_t_s = if causal_ukf_mode {
        measurements[acquisition_dwells - 1].t_raw_mid_s
    } else {
        t0
    };
    let n = 8usize;
    let kappa = 2.0_f64;
    let gamma = (n as f64 + kappa).sqrt();
    let w0 = kappa / (n as f64 + kappa);
    let wi = 0.5 / (n as f64 + kappa);
    let wm0 = w0;
    let wc0 = w0;
    let wmi = wi;
    let wci = wi;

    let (x_at_acq, cov_at_acq) = if causal_ukf_mode {
        let dt_acq = acquisition_end_t_s - t0;
        let x_prop = propagate_state(cfg.dynamics, x_after_acq, t0, dt_acq, max_step);
        let p_prop = cov_acq_t0.and_then(|mut c0| {
            // Inflate Fisher covariance gently (2.0x) for nonlinear acquisition headroom, then propagate
            // via 17-point unscented transform from t0 to t_acq (preserving all cross-correlations!)
            for v in &mut c0.data {
                *v *= 2.0;
            }
            c0.symmetrize();
            let chol = c0.cholesky_robust().ok()?;
            let mut spts = Vec::with_capacity(2 * n + 1);
            spts.push(x_after_acq);
            for j in 0..n {
                let mut sp = x_after_acq;
                let mut sm = x_after_acq;
                for i in 0..n {
                    let delta = gamma * chol.get(i, j);
                    sp[i] += delta;
                    sm[i] -= delta;
                }
                spts.push(sp);
                spts.push(sm);
            }
            let sprop: Vec<State8> = spts
                .into_iter()
                .map(|s| propagate_state(cfg.dynamics, s, t0, dt_acq, max_step))
                .collect();
            let mut xb = [0.0_f64; 8];
            for (idx, sp) in sprop.iter().enumerate() {
                let w = if idx == 0 { wm0 } else { wmi };
                for i in 0..n {
                    xb[i] += w * sp[i];
                }
            }
            let mut pb = Mat::zeros(n, n);
            for (idx, sp) in sprop.iter().enumerate() {
                let w = if idx == 0 { wc0 } else { wci };
                let mut dx = [0.0_f64; 8];
                for i in 0..n {
                    dx[i] = sp[i] - xb[i];
                }
                add_outer_scaled(&mut pb, &dx, &dx, w);
            }
            pb.symmetrize();
            Some(pb)
        });
        (x_prop, p_prop)
    } else {
        (x_after_acq, None)
    };

    let post_acquisition_3d_km = if cfg.enable_integer_ambiguity_resolution {
        truth.and_then(|gt| {
            gt.state_at(acquisition_end_t_s).ok().map(|st_acq| {
                norm3(sub3([x_at_acq[0], x_at_acq[1], x_at_acq[2]], st_acq.pos_m)) / 1000.0
            })
        })
    } else {
        None
    };

    // -----------------------------------------------------------------------
    // STAGE B: Full Phase-Locked Precision Batch Levenberg–Marquardt
    //          (Skipped in strictly causal sequential UKF deep-space mode to prevent hindsight!)
    // -----------------------------------------------------------------------
    let (x_solved_0, stage_b_iters, lm_cov) = if causal_ukf_mode {
        (x_after_acq, 0usize, None)
    } else {
        // Re-anchor initial clock bias to median wrapped innovation after Stage A (only if Stage 0 didn't already lock it!)
        let mut x_b_seed = x_after_acq;
        if !cfg.enable_integer_ambiguity_resolution {
            let mut s = x_b_seed;
            let mut t_cur = t0;
            let mut wrapped_inns = Vec::with_capacity(measurements.len());
            for m in measurements {
                if m.t_raw_mid_s > t_cur {
                    s = propagate_state(cfg.dynamics, s, t_cur, m.t_raw_mid_s - t_cur, max_step);
                    t_cur = m.t_raw_mid_s;
                }
                let (z_dt, _) = predict_obs(cfg.dynamics, s, m);
                wrapped_inns.push(wrap_period(m.dt_meas_s - z_dt, m.pulse_period_s));
            }
            wrapped_inns.sort_by(f64::total_cmp);
            let med_bias = wrapped_inns[wrapped_inns.len() / 2];
            x_b_seed[6] += med_bias;
        }

        let (xs, sb_it, _, cov_lm) = run_lm(x_b_seed, scales, cfg.lm_max_iters, |x| {
            let mut res = Vec::with_capacity(measurements.len() * 2 + 8);
            let mut s = x;
            let mut t_cur = t0;
            for m in measurements {
                let dt_step = m.t_raw_mid_s - t_cur;
                if dt_step > 0.0 {
                    s = propagate_state(cfg.dynamics, s, t_cur, dt_step, max_step);
                    t_cur = m.t_raw_mid_s;
                }
                let (z_dt, z_fd) = predict_obs(cfg.dynamics, s, m);
                let innov_dt = wrap_period(m.dt_meas_s - z_dt, m.pulse_period_s);
                let r_dt = innov_dt / m.sigma_dt_s.max(8e-6);
                let r_fd = (m.doppler_meas - z_fd) / m.sigma_doppler.max(1e-7);
                res.push(r_dt * huber_scale(r_dt, 3.5));
                res.push(r_fd * huber_scale(r_fd, 3.5));
            }
            // Weak MAP prior around x_init (prevents axial null-space drift on 1-pulsar short arcs)
            for k in 0..3 {
                res.push((x[k] - x_init[k]) / prior_pos_m);
                res.push((x[3 + k] - x_init[3 + k]) / prior_vel_ms);
            }
            res.push((x[7] - x_init[7]) / 1e-6);
            res
        });
        (xs, sb_it, cov_lm)
    };

    // -----------------------------------------------------------------------
    // STAGE C: Strictly Causal 8-State Unscented Kalman Filter (UKF)
    //          (Or non-double-counted batch covariance propagation for single-pulsar batch OD)
    // -----------------------------------------------------------------------
    // Uses strictly POSITIVE sigma weights (Julier-Uhlmann kappa = 2.0, alpha = 1.0 =>
    // w0 = 2/10 = 0.20, wi = 1/20 = 0.05 > 0) so predicted covariance P_bar is mathematically
    // guaranteed positive-definite even across 40-minute LEO Earth-occultation gaps!
    let ukf_meas_slice: &[ToaMeasurement] = if causal_ukf_mode {
        &measurements[acquisition_dwells..]
    } else {
        measurements
    };
    let do_ukf_updates = cfg.run_ukf_from_raw_init;

    let x_ukf_start = if causal_ukf_mode {
        // Strictly causal handoff at t_acq (zero re-filtering of acquisition dwells!)
        x_at_acq
    } else if cfg.run_ukf_from_raw_init {
        x_init
    } else {
        x_solved_0
    };
    let mut p_cov = if causal_ukf_mode {
        if let Some(p_acq) = cov_at_acq {
            p_acq
        } else {
            let p_pos = (65_000.0_f64).powi(2);
            let p_vel = (15.0_f64).powi(2);
            Mat::diag(&[
                p_pos,
                p_pos,
                p_pos,
                p_vel,
                p_vel,
                p_vel,
                (2.5e-4_f64).powi(2),
                (3.0e-8_f64).powi(2),
            ])
        }
    } else if cfg.run_ukf_from_raw_init {
        let p_init_pos = (cfg.prior_pos_sigma_km * 1000.0).powi(2);
        let p_init_vel = cfg.prior_vel_sigma_ms.powi(2);
        Mat::diag(&[
            p_init_pos,
            p_init_pos,
            p_init_pos,
            p_init_vel,
            p_init_vel,
            p_init_vel,
            (5.0e-3_f64).powi(2),
            (1.0e-6_f64).powi(2),
        ])
    } else if let Some(cov_b) = lm_cov {
        // Exact Stage-B Fisher covariance (propagated prediction-only without double-counting!)
        cov_b
    } else {
        Mat::diag(&[
            (30_000.0_f64).powi(2),
            (30_000.0_f64).powi(2),
            (30_000.0_f64).powi(2),
            (25.0_f64).powi(2),
            (25.0_f64).powi(2),
            (25.0_f64).powi(2),
            (2.0e-4_f64).powi(2),
            (1.0e-7_f64).powi(2),
        ])
    };

    let mut x_cur = x_ukf_start;
    let mut t_cur = if causal_ukf_mode {
        acquisition_end_t_s
    } else {
        t0
    };
    let mut epochs = Vec::with_capacity(ukf_meas_slice.len());
    let mut n_outliers = 0usize;

    for m in ukf_meas_slice {
        let dt = m.t_raw_mid_s - t_cur;
        if dt > 0.0 {
            let chol = p_cov.cholesky_robust()?;
            let mut sig_pts = Vec::with_capacity(2 * n + 1);
            sig_pts.push(x_cur);
            for j in 0..n {
                let mut sp = x_cur;
                let mut sm = x_cur;
                for i in 0..n {
                    let delta = gamma * chol.get(i, j);
                    sp[i] += delta;
                    sm[i] -= delta;
                }
                sig_pts.push(sp);
                sig_pts.push(sm);
            }
            let sig_prop: Vec<State8> = sig_pts
                .into_iter()
                .map(|s| propagate_state(cfg.dynamics, s, t_cur, dt, max_step))
                .collect();

            // Reconstruct mean & covariance with strictly positive weights
            let mut x_bar = [0.0_f64; 8];
            for (idx, sp) in sig_prop.iter().enumerate() {
                let w = if idx == 0 { wm0 } else { wmi };
                for i in 0..n {
                    x_bar[i] += w * sp[i];
                }
            }
            let mut p_bar = Mat::zeros(n, n);
            for (idx, sp) in sig_prop.iter().enumerate() {
                let w = if idx == 0 { wc0 } else { wci };
                let mut dx = [0.0_f64; 8];
                for i in 0..n {
                    dx[i] = sp[i] - x_bar[i];
                }
                add_outer_scaled(&mut p_bar, &dx, &dx, w);
            }
            // Add discrete translational + exact two-state clock process noise Q (including bias-drift coupling!)
            if do_ukf_updates {
                let qa = cfg.ukf_process_accel_ms2.powi(2);
                let dt2 = dt * dt;
                let dt3 = dt2 * dt;
                let dt4 = dt2 * dt2;
                for k in 0..3 {
                    p_bar.add_at(k, k, 0.25 * qa * dt4);
                    p_bar.add_at(k, 3 + k, 0.5 * qa * dt3);
                    p_bar.add_at(3 + k, k, 0.5 * qa * dt3);
                    p_bar.add_at(3 + k, 3 + k, qa * dt2);
                }
                let qb2 = cfg.ukf_clock_bias_rw.powi(2);
                let qd2 = cfg.ukf_clock_drift_rw.powi(2);
                p_bar.add_at(6, 6, qb2 * dt + (1.0 / 3.0) * qd2 * dt3);
                p_bar.add_at(6, 7, 0.5 * qd2 * dt2);
                p_bar.add_at(7, 6, 0.5 * qd2 * dt2);
                p_bar.add_at(7, 7, qd2 * dt);
            }
            p_bar.symmetrize();

            // In batch-propagation mode (no re-filtering), keep exact deterministic RK4 trajectory
            x_cur = if do_ukf_updates {
                x_bar
            } else {
                propagate_state(cfg.dynamics, x_cur, t_cur, dt, max_step)
            };
            p_cov = p_bar;
            t_cur = m.t_raw_mid_s;
        }

        // Measurement evaluation & (in causal UKF mode) 2D linearized Kalman update
        let (z_dt_pred, z_fd_pred) = predict_obs(cfg.dynamics, x_cur, m);
        let innov_dt = wrap_period(m.dt_meas_s - z_dt_pred, m.pulse_period_s);
        let innov_fd = m.doppler_meas - z_fd_pred;
        let innov = [innov_dt, innov_fd];

        let mut h_mat = Mat::zeros(2, n);
        for k in 0..3 {
            h_mat.set(
                0,
                k,
                m.unit_vec[k] / C_LIGHT + m.earth_vel_ms[k] / (C_LIGHT * C_LIGHT),
            );
            h_mat.set(1, 3 + k, m.unit_vec[k] / C_LIGHT);
        }
        h_mat.set(0, 6, 1.0);
        h_mat.set(1, 7, 1.0);

        let r_mat = Mat::diag(&[
            m.sigma_dt_s.max(8e-6).powi(2),
            m.sigma_doppler.max(1e-7).powi(2),
        ]);
        let ht = h_mat.transpose();
        let s_mat = h_mat.mul(&p_cov).mul(&ht).add(&r_mat);
        let s_inv = s_mat.inverse()?;
        let s_inv_inn = s_inv.mul_vec(&innov);
        let maha = innov[0] * s_inv_inn[0] + innov[1] * s_inv_inn[1];

        let rejected = !maha.is_finite() || maha > cfg.mahalanobis_gate;
        if rejected {
            n_outliers += 1;
        } else if do_ukf_updates {
            let k_gain = p_cov.mul(&ht).mul(&s_inv);
            let dx = k_gain.mul_vec(&innov);
            for i in 0..n {
                x_cur[i] += dx[i];
            }
            // Joseph stabilized form: P = (I - K H) P (I - K H)^T + K R K^T
            let i_kh = Mat::identity(n).sub(&k_gain.mul(&h_mat));
            p_cov = i_kh
                .mul(&p_cov)
                .mul(&i_kh.transpose())
                .add(&k_gain.mul(&r_mat).mul(&k_gain.transpose()));
            p_cov.symmetrize();
        }

        // Post-update evaluation & ground-truth scoring
        let (z_dt_post, z_fd_post) = predict_obs(cfg.dynamics, x_cur, m);
        let post_res = wrap_period(m.dt_meas_s - z_dt_post, m.pulse_period_s);
        let pred_roemer_s = dot3([x_cur[0], x_cur[1], x_cur[2]], m.unit_vec) / C_LIGHT;
        let meas_roemer_unwrapped_s = pred_roemer_s + post_res;

        let pos_var = (p_cov.get(0, 0) + p_cov.get(1, 1) + p_cov.get(2, 2)).max(0.0);
        let sigma3_3d_km = 3.0 * pos_var.sqrt() / 1000.0;

        let (
            truth_pos_km,
            truth_roemer_ms,
            truth_doppler_kms,
            err_3d_km,
            err_los_km,
            err_radial_km,
            err_along_track_km,
            err_cross_track_km,
            err_vel_ms,
        ) = if let Some(gt) = truth {
            if let Ok(st) = gt.state_at(m.t_raw_mid_s) {
                let dr = sub3([x_cur[0], x_cur[1], x_cur[2]], st.pos_m);
                let dv = sub3([x_cur[3], x_cur[4], x_cur[5]], st.vel_ms);
                let (ru, tu, cu) = rtn_basis(st.pos_m, st.vel_ms);
                (
                    Some([
                        st.pos_m[0] / 1000.0,
                        st.pos_m[1] / 1000.0,
                        st.pos_m[2] / 1000.0,
                    ]),
                    Some(dot3(st.pos_m, m.unit_vec) / C_LIGHT * 1000.0),
                    Some(dot3(st.vel_ms, m.unit_vec) / 1000.0),
                    Some(norm3(dr) / 1000.0),
                    Some(dot3(dr, m.unit_vec).abs() / 1000.0),
                    Some(dot3(dr, ru).abs() / 1000.0),
                    Some(dot3(dr, tu).abs() / 1000.0),
                    Some(dot3(dr, cu).abs() / 1000.0),
                    Some(norm3(dv)),
                )
            } else {
                (None, None, None, None, None, None, None, None, None)
            }
        } else {
            (None, None, None, None, None, None, None, None, None)
        };

        epochs.push(NavEpochPoint {
            t_s: m.t_raw_mid_s,
            t_rel_min: (m.t_raw_mid_s - t0) / 60.0,
            pulsar_name: m.pulsar_name.clone(),
            est_pos_km: [x_cur[0] / 1000.0, x_cur[1] / 1000.0, x_cur[2] / 1000.0],
            est_vel_kms: [x_cur[3] / 1000.0, x_cur[4] / 1000.0, x_cur[5] / 1000.0],
            clock_bias_us: x_cur[6] * 1e6,
            clock_drift_ppb: x_cur[7] * 1e9,
            sigma3_pos_3d_km: sigma3_3d_km,
            pred_roemer_ms: pred_roemer_s * 1000.0,
            meas_roemer_ms: meas_roemer_unwrapped_s * 1000.0,
            post_fit_residual_us: post_res * 1e6,
            toa_sigma_us: m.sigma_dt_s * 1e6,
            meas_doppler_kms: (m.doppler_meas - x_cur[7]) * C_LIGHT / 1000.0,
            pred_doppler_kms: (z_fd_post - x_cur[7]) * C_LIGHT / 1000.0,
            mahalanobis: maha,
            rejected_outlier: rejected,
            truth_pos_km,
            truth_roemer_ms,
            truth_doppler_kms,
            err_3d_km,
            err_los_km,
            err_radial_km,
            err_along_track_km,
            err_cross_track_km,
            err_vel_ms,
        });
    }

    // Build dense 3D orbit polylines (~180 points) for crisp Mission Control rendering
    let t_end = measurements.last().unwrap().t_raw_mid_s;
    let n_track = 180usize;
    let track_dt = ((t_end - t0) / (n_track.saturating_sub(1).max(1) as f64)).max(1.0);
    let mut orbit_track_est_km = Vec::with_capacity(n_track);
    let mut orbit_track_init_km = Vec::with_capacity(n_track);
    let mut orbit_track_truth_km = Vec::with_capacity(n_track);
    let mut s_est_tr = x_solved_0;
    let mut s_ini_tr = x_init;
    let mut t_tr = t0;
    for k in 0..n_track {
        let tk = t0 + (k as f64) * track_dt;
        if tk > t_tr {
            s_est_tr = propagate_state(cfg.dynamics, s_est_tr, t_tr, tk - t_tr, max_step);
            s_ini_tr = propagate_state(cfg.dynamics, s_ini_tr, t_tr, tk - t_tr, max_step);
            t_tr = tk;
        }
        orbit_track_est_km.push([
            s_est_tr[0] / 1000.0,
            s_est_tr[1] / 1000.0,
            s_est_tr[2] / 1000.0,
        ]);
        orbit_track_init_km.push([
            s_ini_tr[0] / 1000.0,
            s_ini_tr[1] / 1000.0,
            s_ini_tr[2] / 1000.0,
        ]);
        if let Some(gt) = truth {
            if let Ok(st) = gt.state_at(tk) {
                orbit_track_truth_km.push([
                    st.pos_m[0] / 1000.0,
                    st.pos_m[1] / 1000.0,
                    st.pos_m[2] / 1000.0,
                ]);
            }
        }
    }

    // Aggregate metrics
    let post_fit_toa_rms_us = rms_iter(
        epochs
            .iter()
            .filter(|e| !e.rejected_outlier)
            .map(|e| e.post_fit_residual_us),
    );
    let mut crlbs: Vec<f64> = epochs.iter().map(|e| e.toa_sigma_us).collect();
    crlbs.sort_by(f64::total_cmp);
    let median_crlb_us = crlbs[crlbs.len() / 2];

    let r_min = epochs
        .iter()
        .map(|e| e.pred_roemer_ms)
        .fold(f64::INFINITY, f64::min);
    let r_max = epochs
        .iter()
        .map(|e| e.pred_roemer_ms)
        .fold(f64::NEG_INFINITY, f64::max);
    let roemer_amplitude_ms = 0.5 * (r_max - r_min);

    let (init_pos_err_km, init_vel_err_ms) = if let Some(gt) = truth {
        if let Ok(st0) = gt.state_at(t0) {
            (
                Some(norm3(sub3([x_init[0], x_init[1], x_init[2]], st0.pos_m)) / 1000.0),
                Some(norm3(sub3([x_init[3], x_init[4], x_init[5]], st0.vel_ms))),
            )
        } else {
            (None, None)
        }
    } else {
        (None, None)
    };

    let rms_opt = |f: fn(&NavEpochPoint) -> Option<f64>| -> Option<f64> {
        let vals: Vec<f64> = epochs.iter().filter_map(f).collect();
        if vals.is_empty() {
            None
        } else {
            Some(rms_iter(vals.into_iter()))
        }
    };
    let final_3d_km = epochs.last().and_then(|e| e.err_3d_km);
    let min_3d_km = epochs
        .iter()
        .filter_map(|e| e.err_3d_km)
        .fold(None, |acc: Option<f64>, v| {
            Some(acc.map_or(v, |a| a.min(v)))
        });

    let (mu, rad) = match cfg.dynamics {
        DynamicsModel::Heliocentric => (MU_SUN, 6.957e8),
        _ => (MU_EARTH, R_EARTH),
    };
    let final_keplerian = cartesian_to_keplerian(
        [x_cur[0], x_cur[1], x_cur[2]],
        [x_cur[3], x_cur[4], x_cur[5]],
        mu,
        rad,
    );

    Ok(XnavSolution {
        dynamics: cfg.dynamics,
        n_measurements: measurements.len(),
        n_outliers_rejected: n_outliers,
        stage_a_iters,
        stage_b_iters,
        ambiguity_candidates_tested,
        acquisition_dwells,
        acquisition_end_t_s,
        post_acquisition_3d_km,
        init_pos_err_km,
        init_vel_err_ms,
        post_fit_toa_rms_us,
        median_crlb_us,
        roemer_amplitude_ms,
        final_state: x_cur,
        solved_initial_state: x_solved_0,
        final_keplerian,
        final_clock_bias_us: x_cur[6] * 1e6,
        final_clock_drift_ppb: x_cur[7] * 1e9,
        rms_3d_km: rms_opt(|e| e.err_3d_km),
        final_3d_km,
        min_3d_km,
        rms_los_km: rms_opt(|e| e.err_los_km),
        rms_radial_km: rms_opt(|e| e.err_radial_km),
        rms_along_track_km: rms_opt(|e| e.err_along_track_km),
        rms_vel_ms: rms_opt(|e| e.err_vel_ms),
        orbit_track_est_km,
        orbit_track_init_km,
        orbit_track_truth_km,
        epochs,
    })
}

fn rms_iter(it: impl Iterator<Item = f64>) -> f64 {
    let mut sum_sq = 0.0;
    let mut n = 0usize;
    for v in it {
        if v.is_finite() {
            sum_sq += v * v;
            n += 1;
        }
    }
    if n == 0 {
        0.0
    } else {
        (sum_sq / n as f64).sqrt()
    }
}
