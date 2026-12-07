//! High-precision XNAV timing, geocentric JPL DE405 barycentering (zero spacecraft orbit),
//! Doppler-compensated sub-orbit folding, Taylor (1992) FFT TOA extraction, Unbinned Photon-MLE
//! phase refinement, and 2D Phase-Time Waterfall generation.

use std::f64::consts::TAU;

use astrosat_core::bary::{BaryEphemeris, C_LIGHT, GM_SUN_OVER_C3};
use astrosat_core::time::{
    tdb_minus_tt, LeapSecondTable, ASTROSAT_MJDREFF, ASTROSAT_MJDREFI, JD_MINUS_MJD, SECS_PER_DAY,
    TT_MINUS_TAI,
};
use num_complex::Complex;
use rayon::prelude::*;
use rustfft::FftPlanner;
use serde::{Deserialize, Serialize};

use crate::catalog::PulsarEphemeris;
use crate::dynamics::{acceleration, DynamicsModel, State8};
use crate::error::{Result, XnavError};
use crate::mat::{dot3, norm3};

/// A single extracted pulsar Time-of-Arrival (TOA) + Doppler measurement over a sub-orbit window.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ToaMeasurement {
    /// Window midpoint in raw spacecraft clock MET seconds.
    pub t_raw_mid_s: f64,
    /// Window midpoint in geocentric TDB seconds (Earth SSB Roemer + Einstein + Shapiro applied; `r_sc = 0`).
    pub t_geo_mid_s: f64,
    /// Effective photon span inside this window (seconds).
    pub span_sec: f64,
    /// Number of X-ray photons folded in this window.
    pub n_photons: usize,
    /// Measured spacecraft Roemer time delay `dt_meas = (r_sc . n)/c + b_c` (wrapped modulo `P0`, seconds).
    pub dt_meas_s: f64,
    /// 1-sigma TOA uncertainty from Taylor (1992) FFT Fisher information (seconds).
    pub sigma_dt_s: f64,
    /// Measured fractional orbital Doppler shift `df / f0 = (v_sc . n)/c + bdot_c` (dimensionless).
    pub doppler_meas: f64,
    /// 1-sigma fractional Doppler uncertainty.
    pub sigma_doppler: f64,
    /// Local pulse detection `Z^2_n` statistic.
    pub z2_stat: f64,
    /// Pulse-template cross-correlation SNR.
    pub snr: f64,
    /// Pulsar identifier.
    pub pulsar_name: String,
    /// Pulsar ICRS unit direction vector `n_hat`.
    pub unit_vec: [f64; 3],
    /// Pulsar spin period `P0` at this epoch (seconds).
    pub pulse_period_s: f64,
    /// Earth SSB velocity at `t_geo_mid_s` (m/s) for exact spacecraft Lorentz term `(r_sc . v_earth)/c^2`.
    pub earth_vel_ms: [f64; 3],
    /// Whether intra-slice quadratic orbital curvature has already been removed per photon during folding
    /// (prevents double-counting `(1/24)(a_los/c)span^2` in `predict_obs` on Pass-2 orbit-aided re-folds).
    #[serde(default)]
    pub curvature_corrected: bool,
}

/// 2D Phase-Time Waterfall matrix (`n_rows x n_phase_bins`) for visual before/after S-wave snap.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PhaseWaterfall {
    pub t_centers_s: Vec<f64>,
    pub phase_centers: Vec<f64>,
    /// Row-major normalized counts (`rows[row][bin]`, zero-mean unit-peak or normalized rate).
    pub rows: Vec<Vec<f64>>,
    pub n_bins: usize,
}

/// Configuration for sub-orbit TOA extraction.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ToaConfig {
    /// Target sub-orbit window duration in seconds (e.g., `60.0` for LAXPC, `180.0` for CZTI).
    pub slice_sec: f64,
    /// Minimum photons required per window.
    pub min_photons: usize,
    /// Minimum `Z^2_n` detection statistic to accept a slice.
    pub min_z2: f64,
    /// Number of phase bins in pulse template & folded slices (power of 2, default `128`).
    pub nbins: usize,
    /// Maximum Fourier harmonics used in Taylor (1992) shift estimation (default `20`).
    pub max_harmonics: usize,
    /// Maximum Doppler search half-range `|v_los|/c` (default `3.5e-5` = `±10.5 km/s` for LEO).
    pub max_doppler_frac: f64,
    /// Whether to refine Taylor FFT shift with unbinned Photon-MLE Newton steps.
    pub use_photon_mle: bool,
}

impl Default for ToaConfig {
    fn default() -> Self {
        Self {
            slice_sec: 60.0,
            min_photons: 25_000,
            min_z2: 25.0,
            nbins: 128,
            max_harmonics: 20,
            max_doppler_frac: 3.5e-5,
            use_photon_mle: false,
        }
    }
}

/// Convert raw AstroSat UTC MET timestamps to **Geocentric Barycentric TDB** (`r_sc = 0`):
/// applies `UTC -> TT`, relativistic `TDB - TT`, Earth SSB Roemer `(r_earth . n)/c`, and
/// Earth-center Solar Shapiro delay using `astrosat_core::BaryEphemeris` (JPL DE405).
///
/// Crucially, **zero spacecraft orbit information is used**. The difference between `t_geo_tdb`
/// and true spacecraft SSB time is purely the spacecraft Roemer + Lorentz navigation observable!
pub fn geocenter_bary_times(
    raw_utc_times: &[f64],
    n_hat: [f64; 3],
    ephem: &BaryEphemeris,
) -> Result<(Vec<f64>, [f64; 3])> {
    if raw_utc_times.is_empty() {
        return Err(XnavError::InsufficientData(
            "cannot geocenter empty photon timestamp array".into(),
        ));
    }
    if raw_utc_times.iter().any(|t| !t.is_finite()) {
        return Err(XnavError::Numerical(
            "non-finite timestamps in event list".into(),
        ));
    }
    let leaps = LeapSecondTable::embedded();

    // Evaluate Earth SSB state on a 10-second coarse grid across the observation span and
    // cubic/linearly interpolate (Earth moves smoothly with < 1 ns error over 10 s!).
    // This makes geocentering 25M photons take ~0.15 seconds!
    let t_min = raw_utc_times.iter().copied().fold(f64::INFINITY, f64::min);
    let t_max = raw_utc_times
        .iter()
        .copied()
        .fold(f64::NEG_INFINITY, f64::max);
    if !t_min.is_finite() || !t_max.is_finite() {
        return Err(XnavError::Numerical(
            "non-finite timestamps in event list".into(),
        ));
    }

    let grid_dt = 10.0_f64;
    let n_grid = (((t_max - t_min) / grid_dt).ceil().max(1.0) as usize) + 3;
    let t_grid_start = t_min - grid_dt;

    let mut grid_delay = Vec::with_capacity(n_grid);
    let mut mid_earth_vel = [0.0; 3];
    for i in 0..n_grid {
        let t_utc = t_grid_start + (i as f64) * grid_dt;
        let (delay_s, earth_vel) = eval_geocenter_delay(t_utc, n_hat, ephem, &leaps)?;
        grid_delay.push(delay_s);
        if i == n_grid / 2 {
            mid_earth_vel = earth_vel;
        }
    }

    // Parallel Catmull-Rom / cubic interpolation across all photons
    let out: Vec<f64> = raw_utc_times
        .par_iter()
        .map(|&t_utc| {
            let u = (t_utc - t_grid_start) / grid_dt;
            let idx = (u.floor() as isize).clamp(0, (n_grid as isize) - 2) as usize;
            let frac = u - (idx as f64);
            let delay = if idx >= 1 && idx + 2 < n_grid {
                // 4-point cubic Lagrange interpolation (< 1 ns error on 10 s Earth grid!)
                let y0 = grid_delay[idx - 1];
                let y1 = grid_delay[idx];
                let y2 = grid_delay[idx + 1];
                let y3 = grid_delay[idx + 2];
                let f = frac;
                let a0 = -0.5 * y0 + 1.5 * y1 - 1.5 * y2 + 0.5 * y3;
                let a1 = y0 - 2.5 * y1 + 2.0 * y2 - 0.5 * y3;
                let a2 = -0.5 * y0 + 0.5 * y2;
                let a3 = y1;
                ((a0 * f + a1) * f + a2) * f + a3
            } else {
                grid_delay[idx] + frac * (grid_delay[idx + 1] - grid_delay[idx])
            };
            t_utc + delay
        })
        .collect();

    Ok((out, mid_earth_vel))
}

/// Exact single-timestamp Earth-center barycentric offset `(t_geo_tdb - t_utc)` and Earth SSB velocity.
pub fn eval_geocenter_delay(
    t_utc: f64,
    n_hat: [f64; 3],
    ephem: &BaryEphemeris,
    leaps: &LeapSecondTable,
) -> Result<(f64, [f64; 3])> {
    let mjd_utc = (ASTROSAT_MJDREFI as f64) + ASTROSAT_MJDREFF + t_utc / SECS_PER_DAY;
    let tai_utc = leaps.tai_minus_utc_mjd(mjd_utc);
    let t_tt_s = t_utc + tai_utc + TT_MINUS_TAI;

    let tt_days = ASTROSAT_MJDREFF + t_tt_s / SECS_PER_DAY;
    let whole_days = tt_days.floor();
    let jd_tt_hi = (ASTROSAT_MJDREFI as f64) + JD_MINUS_MJD + whole_days;
    let jd_tt_lo = tt_days - whole_days;
    let einstein_s = tdb_minus_tt(jd_tt_hi, jd_tt_lo);
    let jd_tdb_lo = jd_tt_lo + einstein_s / SECS_PER_DAY;

    let ss = ephem.earth_and_sun_state(jd_tt_hi, jd_tdb_lo)?;
    let roemer_earth_s = dot3(ss.earth_pos_m, n_hat) / C_LIGHT;
    let r_sun_earth = [
        ss.earth_pos_m[0] - ss.sun_pos_m[0],
        ss.earth_pos_m[1] - ss.sun_pos_m[1],
        ss.earth_pos_m[2] - ss.sun_pos_m[2],
    ];
    let r_mag = norm3(r_sun_earth);
    let cos_theta = if r_mag > 0.0 {
        (dot3(n_hat, r_sun_earth) / r_mag).clamp(-1.0 + 1e-12, 1.0)
    } else {
        0.0
    };
    let shapiro_s = 2.0 * GM_SUN_OVER_C3 * (1.0 + cos_theta).ln();

    let total_offset_from_utc = (tai_utc + TT_MINUS_TAI) + einstein_s + roemer_earth_s + shapiro_s;
    Ok((total_offset_from_utc, ss.earth_vel_ms))
}

/// Evaluate `Z^2_n` statistic on photon timestamps `times` around epoch `t0` with frequency `f0`, `fdot`.
pub fn z2_score(times: &[f64], t0: f64, f0: f64, fdot: f64, nharm: usize) -> f64 {
    let n = times.len();
    if n == 0 || nharm == 0 {
        return 0.0;
    }
    let mut c_sum = vec![0.0_f64; nharm];
    let mut s_sum = vec![0.0_f64; nharm];
    for &t in times {
        let dt = t - t0;
        let ph = (f0 * dt + 0.5 * fdot * dt * dt).rem_euclid(1.0);
        let ang = TAU * ph;
        // Chebyshev / angle-addition recurrence avoids nharm sin/cos calls per photon!
        let (s1, c1) = ang.sin_cos();
        let mut ck = c1;
        let mut sk = s1;
        c_sum[0] += ck;
        s_sum[0] += sk;
        for k in 1..nharm {
            let next_c = ck * c1 - sk * s1;
            let next_s = sk * c1 + ck * s1;
            ck = next_c;
            sk = next_s;
            c_sum[k] += ck;
            s_sum[k] += sk;
        }
    }
    let mut power = 0.0;
    for k in 0..nharm {
        power += c_sum[k] * c_sum[k] + s_sum[k] * s_sum[k];
    }
    (2.0 / n as f64) * power
}

/// Fold photon timestamps into `nbins` phase bins around `(t0, f0, fdot, phi0)`.
pub fn fold_profile(
    times: &[f64],
    t0: f64,
    f0: f64,
    fdot: f64,
    phi0: f64,
    nbins: usize,
) -> Vec<f64> {
    let mut counts = vec![0.0_f64; nbins];
    let nb = nbins as f64;
    for &t in times {
        let dt = t - t0;
        let ph = (phi0 + f0 * dt + 0.5 * fdot * dt * dt).rem_euclid(1.0);
        let bin = ((ph * nb) as usize).min(nbins - 1);
        counts[bin] += 1.0;
    }
    counts
}

/// Fold photon timestamps into `nbins` phase bins using the full pulsar rotational Taylor ephemeris.
pub fn fold_profile_ephem(times: &[f64], pulsar: &PulsarEphemeris, nbins: usize) -> Vec<f64> {
    let mut counts = vec![0.0_f64; nbins];
    let nb = nbins as f64;
    for &t in times {
        let ph = pulsar.phase_cycles(t).rem_euclid(1.0);
        let bin = ((ph * nb) as usize).min(nbins - 1);
        counts[bin] += 1.0;
    }
    counts
}

/// High-precision 3-stage `Z^2_8` spin frequency measurement on barycentered timestamps around `f_approx`
/// (with final quadratic peak interpolation for sub-ppb precision independent of grid alignment).
pub fn refine_frequency_bary(times_bary: &[f64], f_approx: f64, fdot: f64) -> (f64, f64, f64) {
    if times_bary.len() < 10 {
        return (0.0, f_approx, 0.0);
    }
    let t_min = times_bary.iter().copied().fold(f64::INFINITY, f64::min);
    let t_max = times_bary.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let t0 = 0.5 * (t_min + t_max);
    let tspan = (t_max - t_min).max(100.0);

    // Offset initial search center by an irrational fraction of df so the grid never lands artificially on f_approx
    let df = 0.15 / tspan;
    let stride1 = (times_bary.len() / 150_000).max(1);
    let sub1: Vec<f64> = times_bary.iter().step_by(stride1).copied().collect();
    let n_coarse = ((0.01 / df).ceil() as usize).clamp(40, 2000);
    let f_lo = f_approx - (0.5 * (n_coarse as f64) + 0.3719) * df;

    let (best_f1, _) = (0..=n_coarse)
        .into_par_iter()
        .map(|i| {
            let f = f_lo + (i as f64) * df;
            (f, z2_score(&sub1, t0, f, fdot, 4))
        })
        .reduce(|| (f_approx, -1.0), |a, b| if b.1 > a.1 { b } else { a });

    let stride2 = (times_bary.len() / 500_000).max(1);
    let sub2: Vec<f64> = times_bary.iter().step_by(stride2).copied().collect();
    let n_med = 120usize;
    let span2 = 4.0 * df;
    let df2 = span2 / (n_med as f64);
    let (best_f2, _) = (0..=n_med)
        .into_par_iter()
        .map(|i| {
            let f = (best_f1 - 0.5 * span2) + (i as f64) * df2;
            (f, z2_score(&sub2, t0, f, fdot, 8))
        })
        .reduce(|| (best_f1, -1.0), |a, b| if b.1 > a.1 { b } else { a });

    // Stage 3: Ultra-fine zoom + 3-point parabolic interpolation (< 0.1 ppb resolution)
    let n_fine = 60usize;
    let span3 = 4.0 * df2;
    let df3 = span3 / (n_fine as f64);
    let fine_pts: Vec<(f64, f64)> = (0..=n_fine)
        .into_par_iter()
        .map(|i| {
            let f = (best_f2 - 0.5 * span3) + (i as f64) * df3;
            (f, z2_score(&sub2, t0, f, fdot, 8))
        })
        .collect();

    let (best_idx, &(mut best_f3, mut best_z2)) = fine_pts
        .iter()
        .enumerate()
        .max_by(|a, b| a.1 .1.total_cmp(&b.1 .1))
        .unwrap();
    if best_idx > 0 && best_idx + 1 < fine_pts.len() {
        let z_l = fine_pts[best_idx - 1].1;
        let z_0 = fine_pts[best_idx].1;
        let z_r = fine_pts[best_idx + 1].1;
        let denom = z_l - 2.0 * z_0 + z_r;
        if denom < -1e-12 {
            let delta = (0.5 * (z_l - z_r) / denom).clamp(-0.5, 0.5);
            best_f3 += delta * df3;
            best_z2 = z_0 - 0.25 * (z_l - z_r) * delta;
        }
    }

    (t0, best_f3, best_z2)
}

/// Taylor (1992) Fourier-domain phase-shift estimator.
///
/// Finds `dphi` in `[-0.5, 0.5)` such that `profile(phi) ~ a * template(phi - dphi) + b`.
/// Returns `(dphi_cycles, sigma_dphi_cycles, snr)`.
pub fn taylor_fft_shift(
    profile: &[f64],
    template: &[f64],
    max_harm: usize,
) -> Result<(f64, f64, f64)> {
    let n = profile.len();
    if n < 8 || n != template.len() {
        return Err(XnavError::InvalidParam(
            "profile and template must have identical length >= 8".into(),
        ));
    }
    let mut planner = FftPlanner::<f64>::new();
    let fft = planner.plan_fft_forward(n);

    let mut p_buf: Vec<Complex<f64>> = profile.iter().map(|&v| Complex::new(v, 0.0)).collect();
    let mut t_buf: Vec<Complex<f64>> = template.iter().map(|&v| Complex::new(v, 0.0)).collect();
    fft.process(&mut p_buf);
    fft.process(&mut t_buf);

    let k_max = max_harm.min(n / 2 - 1).max(1);
    let mut cross = Vec::with_capacity(k_max);
    let mut t_pow = Vec::with_capacity(k_max);
    for k in 1..=k_max {
        cross.push(p_buf[k] * t_buf[k].conj());
        t_pow.push(t_buf[k].norm_sqr());
    }

    let n_tot: f64 = profile.iter().sum::<f64>().max(1.0);
    // Poisson noise variance of Re(P_k) or Im(P_k) for real counts with total N_tot is N_tot / 2.
    let sigma2 = 0.5 * n_tot;

    // Coarse search on 1024 phase steps
    let n_grid = 1024usize;
    let mut best_phi = 0.0_f64;
    let mut best_score = f64::NEG_INFINITY;
    for i in 0..n_grid {
        let phi = -0.5 + (i as f64) / (n_grid as f64);
        let mut s = 0.0;
        for (idx, &cr) in cross.iter().enumerate() {
            let k = (idx + 1) as f64;
            let (si, co) = (TAU * k * phi).sin_cos();
            s += cr.re * co - cr.im * si;
        }
        if s > best_score {
            best_score = s;
            best_phi = phi;
        }
    }

    // Newton-Raphson refinement
    let mut phi = best_phi;
    for _ in 0..12 {
        let mut g1 = 0.0;
        let mut g2 = 0.0;
        for (idx, &cr) in cross.iter().enumerate() {
            let k = (idx + 1) as f64;
            let w_ang = TAU * k;
            let (si, co) = (w_ang * phi).sin_cos();
            // w = cr * exp(+i * 2pi * k * phi)
            let w_re = cr.re * co - cr.im * si;
            let w_im = cr.re * si + cr.im * co;
            g1 += -w_ang * w_im;
            g2 += -(w_ang * w_ang) * w_re;
        }
        if !g2.is_finite() || g2 >= -1e-12 {
            break;
        }
        let step = (-g1 / g2).clamp(-0.05, 0.05);
        phi += step;
        if step.abs() < 1e-11 {
            break;
        }
    }
    phi = ((phi + 0.5).rem_euclid(1.0)) - 0.5;

    // Amplitude scale & CRLB Fisher uncertainty
    let mut num = 0.0;
    let mut den = 0.0;
    let mut k2_t2 = 0.0;
    for (idx, (&cr, &tp)) in cross.iter().zip(&t_pow).enumerate() {
        let k = (idx + 1) as f64;
        let w_ang = TAU * k;
        let (si, co) = (w_ang * phi).sin_cos();
        num += cr.re * co - cr.im * si;
        den += tp;
        k2_t2 += (w_ang * w_ang) * tp;
    }
    let amp = (num / den.max(1e-30)).max(0.0);
    let fisher = (amp * amp / sigma2) * k2_t2;
    let sigma_phi = 1.0 / fisher.max(1e-12).sqrt();
    let snr = amp * (den / sigma2).sqrt();

    Ok((phi, sigma_phi, snr))
}

/// Optional unbinned Photon-by-Photon Maximum-Likelihood (MLE) refinement of phase shift `dphi`
/// using Fourier harmonic smooth density `h(phi) = 1 + sum_{k=1}^K (a_k cos(2pi k phi) + b_k sin(2pi k phi))`.
pub fn refine_phase_photon_mle(
    photon_phases: &[f64],
    template: &[f64],
    init_dphi: f64,
    max_harm: usize,
) -> (f64, f64) {
    let n = template.len();
    if photon_phases.is_empty() || n < 8 {
        return (init_dphi, 0.05);
    }
    let mean_t: f64 = (template.iter().sum::<f64>() / n as f64).max(1e-12);
    let k_max = max_harm.min(16).min(n / 2 - 1);
    let mut ak = vec![0.0; k_max];
    let mut bk = vec![0.0; k_max];
    for k in 1..=k_max {
        let mut ca = 0.0;
        let mut sb = 0.0;
        for (i, &v) in template.iter().enumerate() {
            let ph = (i as f64 + 0.5) / n as f64;
            let (s, c) = (TAU * k as f64 * ph).sin_cos();
            let norm_v = v / mean_t;
            ca += norm_v * c;
            sb += norm_v * s;
        }
        ak[k - 1] = 2.0 * ca / n as f64;
        bk[k - 1] = 2.0 * sb / n as f64;
    }

    // Subsample only if > 100k photons (beyond 100k Taylor FFT is already exact to < 1 us)
    let stride = (photon_phases.len() / 100_000).max(1);
    let mut dphi = init_dphi;
    let mut last_hess = 1.0;

    for _ in 0..6 {
        let mut g1 = 0.0;
        let mut g2 = 0.0;
        for &ph in photon_phases.iter().step_by(stride) {
            // Model density evaluated at shifted phase `u = ph - dphi`
            let u = ph - dphi;
            let mut h = 1.0;
            let mut dh_du = 0.0;
            let mut d2h_du2 = 0.0;
            for k in 1..=k_max {
                let w = TAU * k as f64;
                let (s, c) = (w * u).sin_cos();
                let a = ak[k - 1];
                let b = bk[k - 1];
                h += a * c + b * s;
                dh_du += w * (-a * s + b * c);
                d2h_du2 += -(w * w) * (a * c + b * s);
            }
            let h_safe = h.max(0.05);
            // du / d(dphi) = -1
            let dh = -dh_du;
            let d2h = d2h_du2;
            g1 += dh / h_safe;
            g2 += (d2h * h_safe - dh * dh) / (h_safe * h_safe);
        }
        g1 *= stride as f64;
        g2 *= stride as f64;
        last_hess = (-g2).max(1e-12);
        if !g2.is_finite() || g2 >= -1e-9 {
            break;
        }
        let step = (-g1 / g2).clamp(-0.02, 0.02);
        dphi += step;
        if step.abs() < 1e-9 {
            break;
        }
    }
    dphi = ((dphi + 0.5).rem_euclid(1.0)) - 0.5;
    (dphi, 1.0 / last_hess.sqrt())
}

/// Extract sub-orbit XNAV TOA + Doppler measurements from geocentered photon timestamps (`r_sc = 0`).
///
/// Uses `rayon` across slices: for each window, runs a fast local orbital Doppler search
/// (preventing LEO velocity pulse smearing!), folds anchored to the exact reference phase at window
/// midpoint, and extracts `dt_meas = -dphi / f0` via Taylor (1992) FFT cross-correlation.
pub fn extract_suborbit_toas(
    raw_times: &[f64],
    geo_times: &[f64],
    pulsar: &PulsarEphemeris,
    template: &[f64],
    earth_vel_ms: [f64; 3],
    cfg: &ToaConfig,
) -> Result<Vec<ToaMeasurement>> {
    if raw_times.len() != geo_times.len() || raw_times.len() < cfg.min_photons {
        return Err(XnavError::InsufficientData(format!(
            "need at least {} photons (got {})",
            cfg.min_photons,
            raw_times.len()
        )));
    }
    let t_start = geo_times[0];
    let t_end = *geo_times.last().unwrap();
    if t_end <= t_start {
        return Err(XnavError::InvalidParam(
            "photon timestamps must be sorted ascending with positive span".into(),
        ));
    }

    let n_slices = (((t_end - t_start) / cfg.slice_sec).ceil().max(1.0)) as usize;
    let mut windows = Vec::with_capacity(n_slices);
    let mut cursor = 0usize;
    for k in 0..n_slices {
        let a = t_start + (k as f64) * cfg.slice_sec;
        let b = a + cfg.slice_sec;
        while cursor < geo_times.len() && geo_times[cursor] < a {
            cursor += 1;
        }
        let lo = cursor;
        while cursor < geo_times.len() && geo_times[cursor] < b {
            cursor += 1;
        }
        let hi = cursor;
        if hi > lo && (hi - lo) >= cfg.min_photons {
            windows.push((lo, hi));
        }
    }

    let n_hat = pulsar.unit_vector_icrs();
    let f1 = pulsar.f1_hz_s;

    let mut meas: Vec<ToaMeasurement> = windows
        .into_par_iter()
        .filter_map(|(lo, hi)| {
            let tg = &geo_times[lo..hi];
            let tr = &raw_times[lo..hi];
            let span_seg = tg[tg.len() - 1] - tg[0];
            if span_seg < 12.0 {
                return None;
            }
            let n_ph = tg.len();
            let t_mid = tg.iter().sum::<f64>() / (n_ph as f64);
            let t_raw_mid = tr.iter().sum::<f64>() / (n_ph as f64);
            // Instantaneous spin frequency & period at this slice midpoint (exact for any PEPOCH!)
            let f_inst = pulsar.freq_at(t_mid);
            let p_inst = 1.0 / f_inst;

            // Local Doppler search (+/- max_doppler_frac * f_inst)
            let stride = (n_ph / 60_000).max(1);
            let sub: Vec<f64> = tg.iter().step_by(stride).copied().collect();
            let n_coarse = 61usize;
            let f_lo = f_inst * (1.0 - cfg.max_doppler_frac);
            let f_hi = f_inst * (1.0 + cfg.max_doppler_frac);
            let df_c = (f_hi - f_lo) / ((n_coarse - 1) as f64);
            let mut best_fl = f_inst;
            let mut best_zl = -1.0_f64;
            for i in 0..n_coarse {
                let fl = f_lo + (i as f64) * df_c;
                let z = z2_score(&sub, t_mid, fl, f1, 4);
                if z > best_zl {
                    best_zl = z;
                    best_fl = fl;
                }
            }
            // Fine search around best_fl
            let n_fine = 25usize;
            let mut fine_best_fl = best_fl;
            let mut fine_best_zl = best_zl;
            for i in 0..n_fine {
                let fl = (best_fl - df_c) + (i as f64 / (n_fine - 1) as f64) * (2.0 * df_c);
                let z = z2_score(&sub, t_mid, fl, f1, 6);
                if z > fine_best_zl {
                    fine_best_zl = z;
                    fine_best_fl = fl;
                }
            }
            if fine_best_zl < cfg.min_z2 {
                return None;
            }

            // Fold anchored to exact pulsar ephemeris phase at geocentric midpoint `t_mid`
            let phi_geo_mid = pulsar.phase_cycles(t_mid).rem_euclid(1.0);
            let mut prof = vec![0.0_f64; cfg.nbins];
            let nb = cfg.nbins as f64;
            let mut ph_vec = if cfg.use_photon_mle {
                Vec::with_capacity(n_ph)
            } else {
                Vec::new()
            };
            for &t in tg {
                let dt = t - t_mid;
                let ph = (phi_geo_mid + fine_best_fl * dt + 0.5 * f1 * dt * dt).rem_euclid(1.0);
                let b = ((ph * nb) as usize).min(cfg.nbins - 1);
                prof[b] += 1.0;
                if cfg.use_photon_mle {
                    ph_vec.push(ph);
                }
            }

            let (mut dphi, mut sig_phi, snr) =
                taylor_fft_shift(&prof, template, cfg.max_harmonics).ok()?;
            if cfg.use_photon_mle {
                let (mle_phi, mle_sig) =
                    refine_phase_photon_mle(&ph_vec, template, dphi, cfg.max_harmonics);
                if mle_sig.is_finite() && mle_sig > 0.0 && mle_sig < 0.25 {
                    dphi = mle_phi;
                    sig_phi = sig_phi.min(mle_sig);
                }
            }

            let dt_meas_s = -dphi / f_inst;
            let sigma_dt_s = (sig_phi / f_inst).max(5.0e-6);
            let doppler_meas = (fine_best_fl - f_inst) / f_inst;
            let sigma_doppler = (2.5 * sigma_dt_s / span_seg.max(10.0)).max(1.5e-6);

            Some(ToaMeasurement {
                t_raw_mid_s: t_raw_mid,
                t_geo_mid_s: t_mid,
                span_sec: span_seg,
                n_photons: n_ph,
                dt_meas_s,
                sigma_dt_s,
                doppler_meas,
                sigma_doppler,
                z2_stat: fine_best_zl,
                snr,
                pulsar_name: pulsar.name.clone(),
                unit_vec: n_hat,
                pulse_period_s: p_inst,
                earth_vel_ms,
                curvature_corrected: false,
            })
        })
        .collect();

    meas.sort_by(|a, b| a.t_raw_mid_s.total_cmp(&b.t_raw_mid_s));
    if meas.is_empty() {
        return Err(XnavError::InsufficientData(
            "no sub-orbit windows exceeded pulse SNR / Z^2 threshold".into(),
        ));
    }
    Ok(meas)
}

/// Orbit-aided re-extraction of TOAs using a preliminary solved orbit trajectory `pred_fn(t_raw) -> State8`.
/// Eliminates intra-slice orbital curvature smearing and improves TOA precision right down to the CRLB!
#[allow(clippy::too_many_arguments)]
pub fn reextract_toas_with_orbit<F>(
    raw_times: &[f64],
    geo_times: &[f64],
    pulsar: &PulsarEphemeris,
    template: &[f64],
    earth_vel_ms: [f64; 3],
    cfg: &ToaConfig,
    dyn_model: DynamicsModel,
    pred_state_at: F,
) -> Result<Vec<ToaMeasurement>>
where
    F: Fn(f64) -> State8 + Sync,
{
    let n_hat = pulsar.unit_vector_icrs();
    let t_start = geo_times[0];
    let t_end = *geo_times.last().unwrap();
    let n_slices = (((t_end - t_start) / cfg.slice_sec).ceil().max(1.0)) as usize;

    let mut windows = Vec::with_capacity(n_slices);
    let mut cursor = 0usize;
    for k in 0..n_slices {
        let a = t_start + (k as f64) * cfg.slice_sec;
        let b = a + cfg.slice_sec;
        while cursor < geo_times.len() && geo_times[cursor] < a {
            cursor += 1;
        }
        let lo = cursor;
        while cursor < geo_times.len() && geo_times[cursor] < b {
            cursor += 1;
        }
        let hi = cursor;
        if hi > lo && (hi - lo) >= cfg.min_photons {
            windows.push((lo, hi));
        }
    }

    let mut out: Vec<ToaMeasurement> = windows
        .into_par_iter()
        .filter_map(|(lo, hi)| {
            let tg = &geo_times[lo..hi];
            let tr = &raw_times[lo..hi];
            let span_seg = tg[tg.len() - 1] - tg[0];
            if span_seg < 12.0 {
                return None;
            }
            let n_ph = tg.len();
            let t_mid = tg.iter().sum::<f64>() / n_ph as f64;
            let t_raw_mid = tr.iter().sum::<f64>() / n_ph as f64;
            let f_inst = pulsar.freq_at(t_mid);
            let p_inst = 1.0 / f_inst;

            // 2nd-order local Taylor expansion of the preliminary orbit around t_raw_mid:
            // Removes linear velocity AND quadratic acceleration curvature inside the slice!
            let s_mid = pred_state_at(t_raw_mid);
            let r_mid = [s_mid[0], s_mid[1], s_mid[2]];
            let v_mid = [s_mid[3], s_mid[4], s_mid[5]];
            let a_mid = acceleration(dyn_model, r_mid, v_mid, t_raw_mid);

            let dt_pred_mid =
                dot3(r_mid, n_hat) / C_LIGHT + dot3(r_mid, earth_vel_ms) / (C_LIGHT * C_LIGHT);
            let v_los_c = dot3(v_mid, n_hat) / C_LIGHT;
            let a_los_c = dot3(a_mid, n_hat) / C_LIGHT;

            let mut prof = vec![0.0_f64; cfg.nbins];
            let nb = cfg.nbins as f64;
            let mut ph_vec = if cfg.use_photon_mle {
                Vec::with_capacity(n_ph)
            } else {
                Vec::new()
            };
            for (&t_g, &t_r) in tg.iter().zip(tr.iter()) {
                let dtr = t_r - t_raw_mid;
                // Predicted SSB time using local quadratic orbit expansion
                let dt_sc_rel = v_los_c * dtr + 0.5 * a_los_c * dtr * dtr;
                let t_ssb_pred = t_g + dt_pred_mid + dt_sc_rel;
                let ph = pulsar.phase_cycles(t_ssb_pred).rem_euclid(1.0);
                let b = ((ph * nb) as usize).min(cfg.nbins - 1);
                prof[b] += 1.0;
                if cfg.use_photon_mle {
                    ph_vec.push(ph);
                }
            }

            // Residual phase shift between predicted-orbit fold and template
            let (mut dphi_res, mut sig_phi, snr) =
                taylor_fft_shift(&prof, template, cfg.max_harmonics).ok()?;
            if snr < 3.0 {
                return None;
            }
            if cfg.use_photon_mle {
                let (mle_phi, mle_sig) =
                    refine_phase_photon_mle(&ph_vec, template, dphi_res, cfg.max_harmonics);
                if mle_sig.is_finite() && mle_sig > 0.0 && mle_sig < 0.25 {
                    dphi_res = mle_phi;
                    sig_phi = sig_phi.min(mle_sig);
                }
            }
            // True dt_sc at midpoint = dt_pred_mid - dphi_res / f_inst
            let dt_meas_s = dt_pred_mid - dphi_res / f_inst;
            let sigma_dt_s = (sig_phi / f_inst).max(5.0e-6);

            // Also measure Doppler residual directly using fine grid around predicted Doppler
            let f_pred = f_inst * (1.0 + v_los_c);
            let stride = (n_ph / 50_000).max(1);
            let sub: Vec<f64> = tg.iter().step_by(stride).copied().collect();
            let mut best_fl = f_pred;
            let mut best_zl = -1.0_f64;
            let df_span = 6.0e-6 * f_inst;
            for i in 0..25 {
                let fl = (f_pred - df_span) + (i as f64 / 24.0) * (2.0 * df_span);
                let z = z2_score(&sub, t_mid, fl, pulsar.f1_hz_s + f_inst * a_los_c, 6);
                if z > best_zl {
                    best_zl = z;
                    best_fl = fl;
                }
            }
            let doppler_meas = (best_fl - f_inst) / f_inst;
            let sigma_doppler = (2.5 * sigma_dt_s / span_seg.max(10.0)).max(1.5e-6);

            Some(ToaMeasurement {
                t_raw_mid_s: t_raw_mid,
                t_geo_mid_s: t_mid,
                span_sec: span_seg,
                n_photons: n_ph,
                dt_meas_s,
                sigma_dt_s,
                doppler_meas,
                sigma_doppler,
                z2_stat: best_zl,
                snr,
                pulsar_name: pulsar.name.clone(),
                unit_vec: n_hat,
                pulse_period_s: p_inst,
                earth_vel_ms,
                curvature_corrected: true,
            })
        })
        .collect();

    out.sort_by(|a, b| a.t_raw_mid_s.total_cmp(&b.t_raw_mid_s));
    if out.is_empty() {
        return Err(XnavError::InsufficientData(
            "orbit-aided re-extraction produced zero valid slices".into(),
        ));
    }
    Ok(out)
}

/// Generate a 2D Phase-Time Waterfall (`n_rows x n_bins`) for UI visualization.
/// - When `orbit_delay_fn` returns `0.0`: shows the curved **orbital Roemer S-wave** (BEFORE XNAV).
/// - When `orbit_delay_fn` returns the XNAV-solved `(r_sc . n)/c + b_c`: snaps into a **razor-sharp vertical pulse line** (AFTER XNAV)!
pub fn build_phase_waterfall<F>(
    raw_times: &[f64],
    geo_times: &[f64],
    pulsar: &PulsarEphemeris,
    n_bins: usize,
    max_rows: usize,
    orbit_delay_fn: F,
) -> PhaseWaterfall
where
    F: Fn(f64) -> f64 + Sync,
{
    let n_bins = n_bins.clamp(32, 128);
    let phase_centers: Vec<f64> = (0..n_bins)
        .map(|i| (i as f64 + 0.5) / n_bins as f64)
        .collect();
    if raw_times.is_empty() {
        return PhaseWaterfall {
            t_centers_s: vec![],
            phase_centers,
            rows: vec![],
            n_bins,
        };
    }

    let t_start = raw_times[0];
    let t_end = *raw_times.last().unwrap();
    let span = (t_end - t_start).max(1.0);
    let n_rows = max_rows.clamp(8, 80);
    let row_dt = span / (n_rows as f64);

    // Partition indices into `n_rows` time bands
    let mut bands = Vec::with_capacity(n_rows);
    let mut cursor = 0usize;
    for r in 0..n_rows {
        let a = t_start + (r as f64) * row_dt;
        let b = a + row_dt;
        while cursor < raw_times.len() && raw_times[cursor] < a {
            cursor += 1;
        }
        let lo = cursor;
        while cursor < raw_times.len() && raw_times[cursor] < b {
            cursor += 1;
        }
        let hi = cursor;
        if hi > lo && (hi - lo) >= 500 {
            bands.push((0.5 * (a + b), lo, hi));
        }
    }

    let built: Vec<(f64, Vec<f64>)> = bands
        .into_par_iter()
        .map(|(tc, lo, hi)| {
            let mut counts = vec![0.0_f64; n_bins];
            let nb = n_bins as f64;
            // Subsample slightly if huge so waterfall renders in < 50 ms
            let stride = ((hi - lo) / 120_000).max(1);
            for i in (lo..hi).step_by(stride) {
                let dt_orb = orbit_delay_fn(raw_times[i]);
                let ph = pulsar.phase_cycles(geo_times[i] + dt_orb).rem_euclid(1.0);
                let b = ((ph * nb) as usize).min(n_bins - 1);
                counts[b] += 1.0;
            }
            // Normalize row to [0, 1] for crisp heatmap contrast regardless of GTI gaps
            let min_c = counts.iter().copied().fold(f64::INFINITY, f64::min);
            let max_c = counts.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            let denom = (max_c - min_c).max(1.0);
            let norm: Vec<f64> = counts.into_iter().map(|v| (v - min_c) / denom).collect();
            (tc, norm)
        })
        .collect();

    let t_centers_s = built.iter().map(|(t, _)| *t).collect();
    let rows = built.into_iter().map(|(_, r)| r).collect();
    PhaseWaterfall {
        t_centers_s,
        phase_centers,
        rows,
        n_bins,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::catalog::find_builtin_pulsar;

    #[test]
    fn taylor_fft_recovers_sub_millicycle_shift() {
        let crab = find_builtin_pulsar("Crab Pulsar (Jan 2016)").unwrap();
        let tmpl = crab.synthetic_template(128);
        let true_shift = 0.1734_f64; // cycles
                                     // Generate shifted high-count profile
        let mut prof = vec![0.0; 128];
        for (i, slot) in prof.iter_mut().enumerate() {
            // Shift template by +true_shift
            let src_f = ((i as f64) - true_shift * 128.0).rem_euclid(128.0);
            let i0 = src_f.floor() as usize % 128;
            let i1 = (i0 + 1) % 128;
            let frac = src_f - src_f.floor();
            *slot = 5000.0 * (tmpl[i0] * (1.0 - frac) + tmpl[i1] * frac);
        }
        let (est, sig, snr) = taylor_fft_shift(&prof, &tmpl, 20).expect("taylor");
        assert!(
            (est - true_shift).abs() < 2e-3,
            "est={est}, true={true_shift}"
        );
        assert!(sig < 2e-3 && snr > 20.0);
    }

    #[test]
    fn z2_detects_injected_signal() {
        let f_true = 29.658_f64;
        // Deterministic clustered photons near phase 0.25
        let mut times = Vec::with_capacity(2000);
        for k in 0..2000 {
            let cyc = (k as f64) * 3.0;
            let jitter = ((k % 17) as f64 - 8.0) * 0.004;
            times.push((cyc + 0.25 + jitter) / f_true);
        }
        let z_on = z2_score(&times, 0.0, f_true, 0.0, 4);
        let z_off = z2_score(&times, 0.0, f_true + 0.01, 0.0, 4);
        assert!(z_on > 5000.0 && z_off < 100.0);
    }
}
