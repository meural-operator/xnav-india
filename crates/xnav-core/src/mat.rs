//! Compact, zero-dependency, numerically robust dense linear algebra & 3-vector math
//! for 8-state Unscented Kalman Filtering, Levenberg–Marquardt orbit determination, and GDOP.

use crate::error::{Result, XnavError};

// ---------------------------------------------------------------------------
// 3-vector utilities
// ---------------------------------------------------------------------------

#[inline]
pub fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[inline]
pub fn norm3(a: [f64; 3]) -> f64 {
    dot3(a, a).sqrt()
}

#[inline]
pub fn add3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

#[inline]
pub fn sub3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

#[inline]
pub fn scale3(a: [f64; 3], s: f64) -> [f64; 3] {
    [a[0] * s, a[1] * s, a[2] * s]
}

#[inline]
pub fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

#[inline]
pub fn unit3(a: [f64; 3]) -> [f64; 3] {
    let n = norm3(a);
    if n > 0.0 && n.is_finite() {
        [a[0] / n, a[1] / n, a[2] / n]
    } else {
        [1.0, 0.0, 0.0]
    }
}

/// Build an orthonormal Radial-AlongTrack-CrossTrack (RTN / RIC) basis from inertial `(r, v)`.
pub fn rtn_basis(r: [f64; 3], v: [f64; 3]) -> ([f64; 3], [f64; 3], [f64; 3]) {
    let r_hat = unit3(r);
    let h = cross3(r, v);
    let n_hat = if norm3(h) > 1e-12 {
        unit3(h)
    } else {
        // Degenerate radial trajectory fallback
        let tmp = if r_hat[2].abs() < 0.9 {
            [0.0, 0.0, 1.0]
        } else {
            [1.0, 0.0, 0.0]
        };
        unit3(cross3(r_hat, tmp))
    };
    let t_hat = unit3(cross3(n_hat, r_hat));
    (r_hat, t_hat, n_hat)
}

// ---------------------------------------------------------------------------
// Dense row-major Matrix (heap allocated for clean arbitrary N x M operations)
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, PartialEq)]
pub struct Mat {
    pub rows: usize,
    pub cols: usize,
    pub data: Vec<f64>,
}

impl Mat {
    pub fn zeros(rows: usize, cols: usize) -> Self {
        Self {
            rows,
            cols,
            data: vec![0.0; rows * cols],
        }
    }

    pub fn identity(n: usize) -> Self {
        let mut m = Self::zeros(n, n);
        for i in 0..n {
            m.set(i, i, 1.0);
        }
        m
    }

    pub fn diag(vals: &[f64]) -> Self {
        let n = vals.len();
        let mut m = Self::zeros(n, n);
        for (i, &v) in vals.iter().enumerate() {
            m.set(i, i, v);
        }
        m
    }

    #[inline]
    pub fn get(&self, r: usize, c: usize) -> f64 {
        self.data[r * self.cols + c]
    }

    #[inline]
    pub fn set(&mut self, r: usize, c: usize, v: f64) {
        self.data[r * self.cols + c] = v;
    }

    #[inline]
    pub fn add_at(&mut self, r: usize, c: usize, dv: f64) {
        self.data[r * self.cols + c] += dv;
    }

    pub fn transpose(&self) -> Self {
        let mut out = Self::zeros(self.cols, self.rows);
        for r in 0..self.rows {
            for c in 0..self.cols {
                out.set(c, r, self.get(r, c));
            }
        }
        out
    }

    pub fn symmetrize(&mut self) {
        debug_assert_eq!(self.rows, self.cols);
        let n = self.rows;
        for r in 0..n {
            for c in (r + 1)..n {
                let avg = 0.5 * (self.get(r, c) + self.get(c, r));
                self.set(r, c, avg);
                self.set(c, r, avg);
            }
        }
    }

    pub fn add(&self, other: &Self) -> Self {
        debug_assert_eq!(self.rows, other.rows);
        debug_assert_eq!(self.cols, other.cols);
        let data = self
            .data
            .iter()
            .zip(&other.data)
            .map(|(a, b)| a + b)
            .collect();
        Self {
            rows: self.rows,
            cols: self.cols,
            data,
        }
    }

    pub fn sub(&self, other: &Self) -> Self {
        debug_assert_eq!(self.rows, other.rows);
        debug_assert_eq!(self.cols, other.cols);
        let data = self
            .data
            .iter()
            .zip(&other.data)
            .map(|(a, b)| a - b)
            .collect();
        Self {
            rows: self.rows,
            cols: self.cols,
            data,
        }
    }

    pub fn mul(&self, other: &Self) -> Self {
        debug_assert_eq!(self.cols, other.rows);
        let mut out = Self::zeros(self.rows, other.cols);
        for r in 0..self.rows {
            for k in 0..self.cols {
                let aik = self.get(r, k);
                if aik == 0.0 {
                    continue;
                }
                for c in 0..other.cols {
                    out.add_at(r, c, aik * other.get(k, c));
                }
            }
        }
        out
    }

    pub fn mul_vec(&self, v: &[f64]) -> Vec<f64> {
        debug_assert_eq!(self.cols, v.len());
        let mut out = vec![0.0; self.rows];
        for (r, slot) in out.iter_mut().enumerate() {
            let mut s = 0.0;
            for (c, &vc) in v.iter().enumerate() {
                s += self.get(r, c) * vc;
            }
            *slot = s;
        }
        out
    }

    /// Trace of a square matrix.
    pub fn trace(&self) -> f64 {
        let n = self.rows.min(self.cols);
        (0..n).map(|i| self.get(i, i)).sum()
    }

    /// Robust Cholesky decomposition `A = L * L^T` for symmetric positive-definite matrices.
    /// Automatically adds tiny adaptive diagonal jitter if near-semidefinite due to roundoff.
    pub fn cholesky_robust(&self) -> Result<Self> {
        if self.rows != self.cols {
            return Err(XnavError::Numerical(
                "Cholesky requires square matrix".into(),
            ));
        }
        let n = self.rows;
        let mut base = self.clone();
        base.symmetrize();

        // Scale jitter relative to diagonal magnitude
        let max_diag = (0..n).map(|i| base.get(i, i).abs()).fold(1.0_f64, f64::max);

        for attempt in 0..10 {
            let jitter = if attempt == 0 {
                0.0
            } else {
                max_diag * 10.0_f64.powi(-15 + 2 * attempt)
            };
            let mut l = Self::zeros(n, n);
            let mut ok = true;
            for i in 0..n {
                for j in 0..=i {
                    let mut sum = base.get(i, j);
                    if i == j {
                        sum += jitter;
                    }
                    for k in 0..j {
                        sum -= l.get(i, k) * l.get(j, k);
                    }
                    if i == j {
                        if !sum.is_finite() || sum <= 0.0 {
                            ok = false;
                            break;
                        }
                        l.set(i, j, sum.sqrt());
                    } else {
                        let d = l.get(j, j);
                        if d.abs() < 1e-30 {
                            ok = false;
                            break;
                        }
                        l.set(i, j, sum / d);
                    }
                }
                if !ok {
                    break;
                }
            }
            if ok {
                return Ok(l);
            }
        }
        Err(XnavError::Numerical(
            "covariance matrix is not positive definite even after regularization".into(),
        ))
    }

    /// Solve `A * x = b` via Gaussian elimination with partial pivoting.
    pub fn solve(&self, b: &[f64]) -> Result<Vec<f64>> {
        if self.rows != self.cols || self.rows != b.len() {
            return Err(XnavError::Numerical(
                "matrix/vector dimension mismatch in solve".into(),
            ));
        }
        let n = self.rows;
        let mut a = self.clone();
        let mut rhs = b.to_vec();

        for col in 0..n {
            // Partial pivot
            let mut pivot_row = col;
            let mut max_val = a.get(col, col).abs();
            for r in (col + 1)..n {
                let v = a.get(r, col).abs();
                if v > max_val {
                    max_val = v;
                    pivot_row = r;
                }
            }
            if !max_val.is_finite() || max_val < 1e-24 {
                return Err(XnavError::Numerical(format!(
                    "singular matrix at column {col} (pivot={max_val:.3e})"
                )));
            }
            if pivot_row != col {
                for c in col..n {
                    let tmp = a.get(col, c);
                    a.set(col, c, a.get(pivot_row, c));
                    a.set(pivot_row, c, tmp);
                }
                rhs.swap(col, pivot_row);
            }
            let piv = a.get(col, col);
            for r in (col + 1)..n {
                let factor = a.get(r, col) / piv;
                if factor == 0.0 {
                    continue;
                }
                a.set(r, col, 0.0);
                for c in (col + 1)..n {
                    let v = a.get(r, c) - factor * a.get(col, c);
                    a.set(r, c, v);
                }
                rhs[r] -= factor * rhs[col];
            }
        }

        // Back substitution
        let mut x = vec![0.0; n];
        for i in (0..n).rev() {
            let mut s = rhs[i];
            for (c, &xc) in x.iter().enumerate().skip(i + 1) {
                s -= a.get(i, c) * xc;
            }
            x[i] = s / a.get(i, i);
            if !x[i].is_finite() {
                return Err(XnavError::Numerical(
                    "non-finite solution in back substitution".into(),
                ));
            }
        }
        Ok(x)
    }

    /// Invert a small square matrix via Gauss–Jordan with partial pivoting.
    pub fn inverse(&self) -> Result<Self> {
        if self.rows != self.cols {
            return Err(XnavError::Numerical(
                "inverse requires a square matrix".into(),
            ));
        }
        let n = self.rows;
        let mut inv = Self::zeros(n, n);
        for c in 0..n {
            let mut e = vec![0.0; n];
            e[c] = 1.0;
            let col_sol = self.solve(&e)?;
            for (r, &val) in col_sol.iter().enumerate() {
                inv.set(r, c, val);
            }
        }
        Ok(inv)
    }
}

/// Outer product `a * b^T` scaled by `w` accumulated into `out`.
pub fn add_outer_scaled(out: &mut Mat, a: &[f64], b: &[f64], w: f64) {
    debug_assert_eq!(out.rows, a.len());
    debug_assert_eq!(out.cols, b.len());
    for (r, &ar) in a.iter().enumerate() {
        let war = w * ar;
        for (c, &bc) in b.iter().enumerate() {
            out.add_at(r, c, war * bc);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cholesky_and_inverse_roundtrip() {
        let mut a = Mat::zeros(3, 3);
        let vals = [4.0, 1.2, -0.5, 1.2, 3.0, 0.4, -0.5, 0.4, 2.5];
        a.data = vals.to_vec();
        let l = a.cholesky_robust().expect("cholesky");
        let rec = l.mul(&l.transpose());
        for (x, y) in a.data.iter().zip(&rec.data) {
            assert!((x - y).abs() < 1e-12);
        }
        let inv = a.inverse().expect("inv");
        let id = a.mul(&inv);
        for r in 0..3 {
            for c in 0..3 {
                let target = if r == c { 1.0 } else { 0.0 };
                assert!((id.get(r, c) - target).abs() < 1e-12);
            }
        }
    }

    #[test]
    fn singular_matrix_returns_err() {
        let mut a = Mat::zeros(2, 2);
        a.data = vec![1.0, 2.0, 2.0, 4.0];
        assert!(a.inverse().is_err());
    }
}
