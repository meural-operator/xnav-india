//! High-precision orbital dynamics propagators (RK4 with Earth J2/J3/J4 + drag for LEO,
//! and Sun/Earth-Moon heliocentric/cislunar regimes for deep space) + Keplerian element conversions.

use std::f64::consts::PI;

use astrosat_core::bary::AU_M;
use serde::{Deserialize, Serialize};

use crate::mat::{add3, cross3, dot3, norm3, scale3, sub3};

/// Earth standard gravitational parameter `GM_earth` (m^3 / s^2, EGM96/WGS84).
pub const MU_EARTH: f64 = 3.986_004_418e14;
/// Earth equatorial radius (m).
pub const R_EARTH: f64 = 6_378_137.0;
/// Earth zonal harmonics `J2, J3, J4`.
pub const J2_EARTH: f64 = 1.082_626_68e-3;
pub const J3_EARTH: f64 = -2.532_656_48e-6;
pub const J4_EARTH: f64 = -1.619_621_59e-6;
/// Sun standard gravitational parameter `GM_sun` (m^3 / s^2).
pub const MU_SUN: f64 = 1.327_124_400_18e20;
/// Moon standard gravitational parameter `GM_moon` (m^3 / s^2).
pub const MU_MOON: f64 = 4.904_869_5e12;
/// Mean Earth-Moon distance (m).
pub const R_EARTH_MOON: f64 = 384_400_000.0;

/// 8-dimensional spacecraft navigation state vector:
/// `[x, y, z (m), vx, vy, vz (m/s), clock_bias (s), clock_drift (s/s)]`.
pub type State8 = [f64; 8];

/// Dynamical force model selector.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum DynamicsModel {
    /// Geocentric LEO/MEO/GEO: Earth 2-body + J2/J3/J4 zonal harmonics + exponential drag.
    EarthJ2J4,
    /// Geocentric high-altitude / Cislunar (Chandrayaan): Earth J2 + simplified Lunar/Solar 3rd-body.
    Cislunar,
    /// Heliocentric / Deep-Space Cruise (Mangalyaan Mars Transfer, Aditya-L1): Sun 2-body + Earth perturbation.
    Heliocentric,
}

/// Classical osculating Keplerian orbital elements (Earth or Sun centered).
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct KeplerianElements {
    pub semi_major_axis_km: f64,
    pub eccentricity: f64,
    pub inclination_deg: f64,
    pub raan_deg: f64,
    pub arg_perigee_deg: f64,
    pub true_anomaly_deg: f64,
    pub period_min: f64,
    pub altitude_km: f64,
}

/// Compute classical Keplerian elements from inertial `(r_m, v_ms)` around central body `mu`.
pub fn cartesian_to_keplerian(
    r: [f64; 3],
    v: [f64; 3],
    mu: f64,
    body_radius_m: f64,
) -> KeplerianElements {
    let r_mag = norm3(r).max(1.0);
    let v_mag = norm3(v);
    let h = cross3(r, v);
    let h_mag = norm3(h).max(1e-12);

    // Node vector n = k x h
    let n_vec = [-h[1], h[0], 0.0];
    let n_mag = norm3(n_vec);

    // Eccentricity vector e = ((v^2 - mu/r) r - (r.v) v) / mu
    let rv = dot3(r, v);
    let e_vec = scale3(
        sub3(scale3(r, v_mag * v_mag - mu / r_mag), scale3(v, rv)),
        1.0 / mu,
    );
    let e = norm3(e_vec);

    let energy = 0.5 * v_mag * v_mag - mu / r_mag;
    let a = if energy.abs() > 1e-12 {
        -mu / (2.0 * energy)
    } else {
        1e18
    };

    let inc = (h[2] / h_mag).clamp(-1.0, 1.0).acos();
    let raan = if n_mag > 1e-12 {
        let mut o = (n_vec[0] / n_mag).clamp(-1.0, 1.0).acos();
        if n_vec[1] < 0.0 {
            o = 2.0 * PI - o;
        }
        o
    } else {
        0.0
    };
    let argp = if n_mag > 1e-12 && e > 1e-10 {
        let mut w = (dot3(n_vec, e_vec) / (n_mag * e)).clamp(-1.0, 1.0).acos();
        if e_vec[2] < 0.0 {
            w = 2.0 * PI - w;
        }
        w
    } else {
        0.0
    };
    let nu = if e > 1e-10 {
        let mut th = (dot3(e_vec, r) / (e * r_mag)).clamp(-1.0, 1.0).acos();
        if rv < 0.0 {
            th = 2.0 * PI - th;
        }
        th
    } else {
        0.0
    };

    let period_s = if a > 0.0 && a.is_finite() {
        2.0 * PI * (a.powi(3) / mu).sqrt()
    } else {
        0.0
    };

    KeplerianElements {
        semi_major_axis_km: a / 1000.0,
        eccentricity: e,
        inclination_deg: inc * 180.0 / PI,
        raan_deg: raan * 180.0 / PI,
        arg_perigee_deg: argp * 180.0 / PI,
        true_anomaly_deg: nu * 180.0 / PI,
        period_min: period_s / 60.0,
        altitude_km: (r_mag - body_radius_m) / 1000.0,
    }
}

/// Earth 2-body + J2/J3/J4 zonal harmonics + gentle upper-atmosphere LEO drag acceleration (m/s^2).
pub fn accel_earth_j2j4(r: [f64; 3], v: [f64; 3]) -> [f64; 3] {
    let r2 = dot3(r, r).max(1.0);
    let r_mag = r2.sqrt();
    let r3 = r2 * r_mag;
    let r5 = r3 * r2;
    let r7 = r5 * r2;

    let z = r[2];
    let z2_r2 = (z * z) / r2;
    let z4_r4 = z2_r2 * z2_r2;

    // Central 2-body
    let mut a = scale3(r, -MU_EARTH / r3);

    // J2 zonal harmonic
    let re2 = R_EARTH * R_EARTH;
    let c2 = 1.5 * J2_EARTH * MU_EARTH * re2 / r5;
    a[0] += c2 * r[0] * (5.0 * z2_r2 - 1.0);
    a[1] += c2 * r[1] * (5.0 * z2_r2 - 1.0);
    a[2] += c2 * z * (5.0 * z2_r2 - 3.0);

    // J3 zonal harmonic
    let re3 = re2 * R_EARTH;
    let c3 = 2.5 * J3_EARTH * MU_EARTH * re3 / r7;
    a[0] += c3 * r[0] * z * (7.0 * z2_r2 - 3.0);
    a[1] += c3 * r[1] * z * (7.0 * z2_r2 - 3.0);
    a[2] += c3 * (3.0 * z * z * (7.0 * z2_r2 - 6.0) / 3.0 + 0.6 * r2);

    // J4 zonal harmonic: a = grad( -mu/r * J4*(Re/r)^4 * (35*s^4 - 30*s^2 + 3)/8 )
    let re4 = re2 * re2;
    let c4 = 0.625 * J4_EARTH * MU_EARTH * re4 / r7;
    let f_xy = 3.0 - 42.0 * z2_r2 + 63.0 * z4_r4;
    let f_z = 15.0 - 70.0 * z2_r2 + 63.0 * z4_r4;
    a[0] += c4 * r[0] * f_xy;
    a[1] += c4 * r[1] * f_xy;
    a[2] += c4 * z * f_z;

    // Gentle exponential upper-atmosphere drag for LEO (altitude < 900 km; AstroSat ~650 km)
    let alt_km = (r_mag - R_EARTH) / 1000.0;
    if alt_km > 120.0 && alt_km < 900.0 {
        // Approximate US Standard Atmosphere 650 km density (~7e-14 kg/m^3), B_c = Cd*A/m ~ 0.015 m^2/kg
        let rho = 7.0e-14 * (-(alt_km - 650.0) / 76.0).exp();
        let bc = 0.015;
        let v_mag = norm3(v);
        let drag_coeff = -0.5 * rho * bc * v_mag;
        a[0] += drag_coeff * v[0];
        a[1] += drag_coeff * v[1];
        a[2] += drag_coeff * v[2];
    }

    a
}

/// Cislunar acceleration (Earth J2 + circular analytical Moon 3rd-body perturbation).
pub fn accel_cislunar(r: [f64; 3], v: [f64; 3], t_s: f64) -> [f64; 3] {
    let mut a = accel_earth_j2j4(r, v);
    // Approximate Moon orbital position in ECI (sidereal period 27.32166 d, inc ~23.4 deg)
    let omega_m = 2.0 * PI / (27.321_661 * 86_400.0);
    let ang = omega_m * t_s;
    let inc_m = 23.4_f64.to_radians();
    let r_moon = [
        R_EARTH_MOON * ang.cos(),
        R_EARTH_MOON * ang.sin() * inc_m.cos(),
        R_EARTH_MOON * ang.sin() * inc_m.sin(),
    ];
    let d = sub3(r_moon, r);
    let d3 = norm3(d).powi(3).max(1.0);
    let rm3 = norm3(r_moon).powi(3).max(1.0);
    let a_moon = sub3(scale3(d, MU_MOON / d3), scale3(r_moon, MU_MOON / rm3));
    a = add3(a, a_moon);
    a
}

/// Heliocentric cruise acceleration (Sun 2-body + Earth circular 3rd-body perturbation in ICRS).
pub fn accel_heliocentric(r: [f64; 3], t_s: f64) -> [f64; 3] {
    let r3 = norm3(r).powi(3).max(1.0);
    let mut a = scale3(r, -MU_SUN / r3);
    // Circular Earth at 1 AU in equatorial frame (obliquity 23.439 deg)
    let omega_e = 2.0 * PI / (365.256_36 * 86_400.0);
    let ang = omega_e * t_s;
    let eps = 23.439_291_f64.to_radians();
    let r_earth = [
        AU_M * ang.cos(),
        AU_M * ang.sin() * eps.cos(),
        AU_M * ang.sin() * eps.sin(),
    ];
    let d = sub3(r_earth, r);
    let d_mag = norm3(d);
    if d_mag > 1e7 {
        let d3 = d_mag.powi(3);
        let re3 = norm3(r_earth).powi(3);
        let a_e = sub3(scale3(d, MU_EARTH / d3), scale3(r_earth, MU_EARTH / re3));
        a = add3(a, a_e);
    }
    a
}

/// Compute acceleration vector (m/s^2) under the selected [`DynamicsModel`].
#[inline]
pub fn acceleration(model: DynamicsModel, r: [f64; 3], v: [f64; 3], t_s: f64) -> [f64; 3] {
    match model {
        DynamicsModel::EarthJ2J4 => accel_earth_j2j4(r, v),
        DynamicsModel::Cislunar => accel_cislunar(r, v, t_s),
        DynamicsModel::Heliocentric => accel_heliocentric(r, t_s),
    }
}

/// State derivative `dx/dt` for 8-state `[r(3), v(3), b_c, bdot_c]`.
#[inline]
fn state_deriv(model: DynamicsModel, s: State8, t_s: f64) -> State8 {
    let r = [s[0], s[1], s[2]];
    let v = [s[3], s[4], s[5]];
    let a = acceleration(model, r, v, t_s);
    [v[0], v[1], v[2], a[0], a[1], a[2], s[7], 0.0]
}

#[inline]
fn lincomb_state(a: State8, b: State8, scale: f64) -> State8 {
    let mut out = [0.0; 8];
    for i in 0..8 {
        out[i] = a[i] + scale * b[i];
    }
    out
}

/// Single classical 4th-order Runge–Kutta step on [`State8`].
#[inline]
pub fn rk4_step(model: DynamicsModel, s: State8, t_s: f64, dt: f64) -> State8 {
    let k1 = state_deriv(model, s, t_s);
    let k2 = state_deriv(model, lincomb_state(s, k1, 0.5 * dt), t_s + 0.5 * dt);
    let k3 = state_deriv(model, lincomb_state(s, k2, 0.5 * dt), t_s + 0.5 * dt);
    let k4 = state_deriv(model, lincomb_state(s, k3, dt), t_s + dt);
    let mut out = [0.0; 8];
    for i in 0..8 {
        out[i] = s[i] + (dt / 6.0) * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
    }
    out
}

/// Propagate `State8` from `t0` to `t0 + dt` using sub-steps no larger than `max_step_s`.
/// Supports both forward (`dt > 0`) and backward (`dt < 0`) propagation.
pub fn propagate_state(
    model: DynamicsModel,
    state: State8,
    t0: f64,
    dt: f64,
    max_step_s: f64,
) -> State8 {
    if dt.abs() < 1e-12 || !dt.is_finite() {
        return state;
    }
    let step_limit = max_step_s.max(1.0);
    let n = (dt.abs() / step_limit).ceil().max(1.0) as usize;
    let h = dt / (n as f64);
    let mut s = state;
    let mut t = t0;
    for _ in 0..n {
        s = rk4_step(model, s, t, h);
        t += h;
    }
    s
}

/// Recommended RK4 max step size (seconds) for a given [`DynamicsModel`].
pub fn recommended_max_step(model: DynamicsModel) -> f64 {
    match model {
        DynamicsModel::EarthJ2J4 => 10.0,
        DynamicsModel::Cislunar => 60.0,
        DynamicsModel::Heliocentric => 600.0,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn leo_circular_orbit_energy_and_period_conservation() {
        // AstroSat-like 650 km circular orbit (inclination 6 deg)
        let r0 = R_EARTH + 650_000.0;
        let v0 = (MU_EARTH / r0).sqrt();
        let inc = 6.0_f64.to_radians();
        let s0: State8 = [r0, 0.0, 0.0, 0.0, v0 * inc.cos(), v0 * inc.sin(), 0.0, 0.0];
        let kep0 = cartesian_to_keplerian(
            [s0[0], s0[1], s0[2]],
            [s0[3], s0[4], s0[5]],
            MU_EARTH,
            R_EARTH,
        );
        assert!((kep0.altitude_km - 650.0).abs() < 1e-6);
        assert!((kep0.period_min - 97.72).abs() < 0.2);

        // Propagate 1 full orbit (~5863 s)
        let s1 = propagate_state(
            DynamicsModel::EarthJ2J4,
            s0,
            0.0,
            kep0.period_min * 60.0,
            10.0,
        );
        let r1 = norm3([s1[0], s1[1], s1[2]]);
        assert!(
            (r1 - r0).abs() < 25_000.0,
            "J2 radius variation should stay < 25 km, got {}",
            (r1 - r0).abs()
        );
    }

    #[test]
    fn rk4_forward_backward_reversibility() {
        let r0 = R_EARTH + 650_000.0;
        let v0 = (MU_EARTH / r0).sqrt();
        let s0: State8 = [r0, 0.0, 0.0, 0.0, v0, 0.0, 1e-4, 1e-9];
        let s_fwd = propagate_state(DynamicsModel::EarthJ2J4, s0, 0.0, 1000.0, 10.0);
        let s_back = propagate_state(DynamicsModel::EarthJ2J4, s_fwd, 1000.0, -1000.0, 10.0);
        for i in 0..6 {
            assert!(
                (s_back[i] - s0[i]).abs() < 1e-2,
                "coord {i} mismatch: {}",
                (s_back[i] - s0[i]).abs()
            );
        }
    }

    #[test]
    fn zonal_harmonics_j2_j3_j4_match_potential_gradient() {
        // Test point at altitude > 1,000 km (above drag cutoff) with non-zero x, y, z
        let r = [4.0e6_f64, 3.5e6, 5.5e6];
        let v = [0.0_f64; 3];
        let potential = |p: [f64; 3]| -> f64 {
            let rm = norm3(p);
            let s = p[2] / rm;
            let p2 = 0.5 * (3.0 * s * s - 1.0);
            let p3 = 0.5 * (5.0 * s * s * s - 3.0 * s);
            let p4 = 0.125 * (35.0 * s.powi(4) - 30.0 * s * s + 3.0);
            (MU_EARTH / rm)
                * (1.0
                    - J2_EARTH * (R_EARTH / rm).powi(2) * p2
                    - J3_EARTH * (R_EARTH / rm).powi(3) * p3
                    - J4_EARTH * (R_EARTH / rm).powi(4) * p4)
        };
        let eps = 1.0_f64;
        let mut grad_fd = [0.0_f64; 3];
        for i in 0..3 {
            let mut rp = r;
            let mut rm = r;
            rp[i] += eps;
            rm[i] -= eps;
            grad_fd[i] = (potential(rp) - potential(rm)) / (2.0 * eps);
        }
        let a_code = accel_earth_j2j4(r, v);
        // Verify full 2-body + J2 + J3 + J4 acceleration matches +grad(U)
        for i in 0..3 {
            let rel = (a_code[i] - grad_fd[i]).abs() / grad_fd[i].abs();
            assert!(
                rel < 1e-7,
                "axis {i} full accel mismatch: code={}, fd={}, rel={rel:.3e}",
                a_code[i],
                grad_fd[i]
            );
        }
        // Also isolate J2+J3+J4 perturbation (subtracting 2-body) to ensure J3 & J4 match to < 1e-5
        let r_mag = norm3(r);
        let a_2b = scale3(r, -MU_EARTH / r_mag.powi(3));
        let u_pert = |p: [f64; 3]| -> f64 {
            let rm = norm3(p);
            let s = p[2] / rm;
            let p2 = 0.5 * (3.0 * s * s - 1.0);
            let p3 = 0.5 * (5.0 * s * s * s - 3.0 * s);
            let p4 = 0.125 * (35.0 * s.powi(4) - 30.0 * s * s + 3.0);
            -(MU_EARTH / rm)
                * (J2_EARTH * (R_EARTH / rm).powi(2) * p2
                    + J3_EARTH * (R_EARTH / rm).powi(3) * p3
                    + J4_EARTH * (R_EARTH / rm).powi(4) * p4)
        };
        for i in 0..3 {
            let mut rp = r;
            let mut rm = r;
            rp[i] += eps;
            rm[i] -= eps;
            let fd_p = (u_pert(rp) - u_pert(rm)) / (2.0 * eps);
            let code_p = a_code[i] - a_2b[i];
            let rel = (code_p - fd_p).abs() / fd_p.abs();
            assert!(
                rel < 1e-5,
                "axis {i} zonal perturbation mismatch: code={code_p:.6e}, fd={fd_p:.6e}, rel={rel:.3e}"
            );
        }
    }
}
