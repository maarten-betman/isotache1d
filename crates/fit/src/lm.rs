//! Levenberg-Marquardt for small least-squares problems with box bounds.
//!
//! Minimises `sum r_i(x)^2`. The Jacobian comes from finite differences,
//! the damping follows Marquardt (scaled with the diagonal of `J^T J`), and
//! bounds are kept by projecting every trial point onto the box. A parameter
//! that does not change any residual is left out of the step.

// Matrix code reads best with explicit indices.
#![allow(clippy::needless_range_loop)]

/// Solve the dense system `a x = b` by Gaussian elimination with partial
/// pivoting. `None` when the matrix is singular to working precision.
pub fn solve(mut a: Vec<Vec<f64>>, mut b: Vec<f64>) -> Option<Vec<f64>> {
    let n = b.len();
    let scale = a.iter().flatten().fold(0.0f64, |m, v| m.max(v.abs()));
    for col in 0..n {
        let pivot = (col..n).max_by(|&i, &j| a[i][col].abs().total_cmp(&a[j][col].abs()))?;
        let size = a[pivot][col].abs();
        if size.is_nan() || size <= 1e-14 * scale {
            return None;
        }
        a.swap(col, pivot);
        b.swap(col, pivot);
        for row in col + 1..n {
            let f = a[row][col] / a[col][col];
            if f != 0.0 {
                for k in col..n {
                    a[row][k] -= f * a[col][k];
                }
                b[row] -= f * b[col];
            }
        }
    }
    let mut x = vec![0.0; n];
    for row in (0..n).rev() {
        let tail: f64 = (row + 1..n).map(|k| a[row][k] * x[k]).sum();
        x[row] = (b[row] - tail) / a[row][row];
    }
    x.iter().all(|v| v.is_finite()).then_some(x)
}

/// `J^T J` for a Jacobian stored by rows.
pub fn normal_matrix(jac: &[Vec<f64>], n: usize) -> Vec<Vec<f64>> {
    let mut a = vec![vec![0.0; n]; n];
    for row in jac {
        for i in 0..n {
            for j in 0..n {
                a[i][j] += row[i] * row[j];
            }
        }
    }
    a
}

/// Correlation matrix of the parameters from `(J^T J)^-1`. `None` when
/// `J^T J` is singular: the data cannot tell the parameters apart.
pub fn correlation(jac: &[Vec<f64>], n: usize) -> Option<Vec<Vec<f64>>> {
    let a = normal_matrix(jac, n);
    let mut cov = vec![vec![0.0; n]; n];
    for j in 0..n {
        let mut unit = vec![0.0; n];
        unit[j] = 1.0;
        let col = solve(a.clone(), unit)?;
        for i in 0..n {
            cov[i][j] = col[i];
        }
    }
    let sd: Vec<f64> = (0..n).map(|i| cov[i][i].sqrt()).collect();
    if !sd.iter().all(|s| s.is_finite() && *s > 0.0) {
        return None;
    }
    Some((0..n).map(|i| (0..n).map(|j| cov[i][j] / (sd[i] * sd[j])).collect()).collect())
}

#[derive(Clone, Copy, Debug)]
pub struct LmOptions {
    /// largest number of accepted steps
    pub max_iter: usize,
    /// stop when a step lowers the sum of squares by less than this fraction
    pub ftol: f64,
    /// stop when a step changes no parameter by more than this
    pub xtol: f64,
    /// finite-difference step for the Jacobian
    pub fd_step: f64,
}

impl Default for LmOptions {
    fn default() -> Self {
        LmOptions { max_iter: 50, ftol: 1e-10, xtol: 1e-7, fd_step: 1e-3 }
    }
}

#[derive(Clone, Debug)]
pub struct LmResult {
    pub x: Vec<f64>,
    /// residuals at `x`
    pub residuals: Vec<f64>,
    /// Jacobian of the residuals at `x`, one row per residual
    pub jacobian: Vec<Vec<f64>>,
    /// accepted steps
    pub iterations: usize,
    /// false when `max_iter` was reached first, or when no trial point
    /// could be evaluated at all
    pub converged: bool,
    /// per parameter: true when its column of the Jacobian at `x` is zero,
    /// so the residuals do not depend on it and it was not moved from there
    pub insensitive: Vec<bool>,
    /// number of residual evaluations
    pub evaluations: usize,
}

fn sum_sq(r: &[f64]) -> f64 {
    r.iter().map(|v| v * v).sum()
}

/// Parameters whose diagonal entry of `J^T J` is zero next to the largest
/// one: the residuals do not depend on them.
fn insensitive(a: &[Vec<f64>]) -> Vec<bool> {
    let largest = (0..a.len()).map(|i| a[i][i]).fold(0.0f64, f64::max);
    (0..a.len()).map(|i| a[i][i] <= 1e-14 * largest).collect()
}

/// Jacobian of the residuals by one-sided differences, turned inwards at
/// the upper bound or after a failed evaluation.
fn jacobian<E>(
    residuals: &mut impl FnMut(&[f64]) -> Result<Vec<f64>, E>,
    x: &[f64],
    r: &[f64],
    lower: &[f64],
    upper: &[f64],
    fd_step: f64,
    evaluations: &mut usize,
) -> Result<Vec<Vec<f64>>, E> {
    let n = x.len();
    let mut jac = vec![vec![0.0; n]; r.len()];
    for j in 0..n {
        let mut h = fd_step * x[j].abs().max(1.0);
        if x[j] + h > upper[j] && x[j] - h >= lower[j] {
            h = -h;
        }
        let mut xp = x.to_vec();
        xp[j] = x[j] + h;
        *evaluations += 1;
        let rp = match residuals(&xp) {
            Ok(rp) => rp,
            Err(_) => {
                h = -h;
                xp[j] = x[j] + h;
                *evaluations += 1;
                residuals(&xp)?
            }
        };
        for (row, (a, b)) in jac.iter_mut().zip(rp.iter().zip(r)) {
            row[j] = (a - b) / h;
        }
    }
    Ok(jac)
}

/// Minimise `sum r_i(x)^2` within `lower <= x <= upper`, starting at `x0`.
///
/// `residuals` may fail. A failure at the start, or on both sides of a
/// point when taking derivatives, ends the fit with that error; a failure
/// at a trial point only rejects the trial.
pub fn minimize<E>(
    mut residuals: impl FnMut(&[f64]) -> Result<Vec<f64>, E>,
    x0: &[f64],
    lower: &[f64],
    upper: &[f64],
    opts: &LmOptions,
) -> Result<LmResult, E> {
    let n = x0.len();
    let project = |x: &mut [f64]| {
        for i in 0..n {
            x[i] = x[i].max(lower[i]).min(upper[i]);
        }
    };
    let mut evaluations = 0;
    let mut x = x0.to_vec();
    project(&mut x);
    let mut r = residuals(&x)?;
    evaluations += 1;
    let mut cost = sum_sq(&r);

    let mut lambda = 1e-3;
    let mut iterations = 0;
    let mut converged = cost == 0.0;
    let mut jac = jacobian(&mut residuals, &x, &r, lower, upper, opts.fd_step, &mut evaluations)?;
    while !converged && iterations < opts.max_iter {
        let mut a = normal_matrix(&jac, n);
        let mut g: Vec<f64> = (0..n).map(|j| jac.iter().zip(&r).map(|(row, ri)| row[j] * ri).sum()).collect();

        // A parameter without effect has a zero row and column, which no
        // damping can repair: give it the equation `step = 0` instead.
        let dead = insensitive(&a);
        if dead.iter().all(|&d| d) {
            // nothing to move; `insensitive` in the result tells why
            break;
        }
        for i in (0..n).filter(|&i| dead[i]) {
            for k in 0..n {
                a[i][k] = 0.0;
                a[k][i] = 0.0;
            }
            a[i][i] = 1.0;
            g[i] = 0.0;
        }

        // raise the damping until a trial point lowers the sum of squares
        let mut accepted = None;
        let mut tried = false;
        while lambda < 1e12 {
            let mut damped = a.clone();
            for (i, row) in damped.iter_mut().enumerate().filter(|(i, _)| !dead[*i]) {
                row[i] += lambda * a[i][i];
            }
            let trial = solve(damped, g.iter().map(|v| -v).collect()).map(|step| {
                let mut xt: Vec<f64> = x.iter().zip(&step).map(|(a, b)| a + b).collect();
                project(&mut xt);
                xt
            });
            if let Some(xt) = trial {
                tried = true;
                evaluations += 1;
                if let Ok(rt) = residuals(&xt) {
                    let ct = sum_sq(&rt);
                    if ct.is_finite() && ct < cost {
                        accepted = Some((xt, rt, ct));
                        break;
                    }
                }
            }
            lambda *= 10.0;
        }
        let Some((xt, rt, ct)) = accepted else {
            // no direction lowers the sum of squares any further; without
            // a single trial point there is nothing to base that on
            converged = tried;
            break;
        };
        let small_step = x.iter().zip(&xt).all(|(a, b)| (a - b).abs() <= opts.xtol * (1.0 + a.abs()));
        let small_gain = cost - ct <= opts.ftol * cost;
        x = xt;
        r = rt;
        cost = ct;
        iterations += 1;
        lambda = (lambda / 10.0).max(1e-12);
        jac = jacobian(&mut residuals, &x, &r, lower, upper, opts.fd_step, &mut evaluations)?;
        converged = small_step || small_gain || cost == 0.0;
    }
    let insensitive = insensitive(&normal_matrix(&jac, n));
    Ok(LmResult { x, residuals: r, jacobian: jac, iterations, converged, insensitive, evaluations })
}

#[cfg(test)]
mod tests {
    use super::*;

    const FREE: [f64; 2] = [f64::NEG_INFINITY, f64::INFINITY];

    #[test]
    fn linear_solve() {
        let a = vec![vec![2.0, 1.0, -1.0], vec![-3.0, -1.0, 2.0], vec![-2.0, 1.0, 2.0]];
        let x = solve(a, vec![8.0, -11.0, -3.0]).unwrap();
        for (got, want) in x.iter().zip([2.0, 3.0, -1.0]) {
            assert!((got - want).abs() < 1e-12);
        }
        assert!(solve(vec![vec![1.0, 2.0], vec![2.0, 4.0]], vec![1.0, 2.0]).is_none());
    }

    /// Rosenbrock's valley as a least-squares problem: minimum at (1, 1).
    #[test]
    fn rosenbrock() {
        let f = |x: &[f64]| Ok::<_, ()>(vec![10.0 * (x[1] - x[0] * x[0]), 1.0 - x[0]]);
        let res = minimize(f, &[-1.2, 1.0], &[FREE[0]; 2], &[FREE[1]; 2], &LmOptions::default()).unwrap();
        assert!(res.converged);
        assert!((res.x[0] - 1.0).abs() < 1e-6 && (res.x[1] - 1.0).abs() < 1e-6, "{:?}", res.x);
    }

    /// Exponential decay y = A exp(-k t): recover A and k from exact data,
    /// and find the known strong positive correlation between them.
    #[test]
    fn exponential_decay() {
        let ts: Vec<f64> = (0..20).map(|i| 0.25 * i as f64).collect();
        let data: Vec<f64> = ts.iter().map(|t| 3.0 * (-0.7 * t).exp()).collect();
        let f = |x: &[f64]| Ok::<_, ()>(ts.iter().zip(&data).map(|(t, y)| y - x[0] * (-x[1] * t).exp()).collect());
        let res = minimize(f, &[1.0, 0.1], &[0.0; 2], &[10.0; 2], &LmOptions::default()).unwrap();
        assert!(res.converged);
        assert!((res.x[0] - 3.0).abs() < 1e-6 && (res.x[1] - 0.7).abs() < 1e-6, "{:?}", res.x);
        let corr = correlation(&res.jacobian, 2).unwrap();
        assert!((corr[0][0] - 1.0).abs() < 1e-12 && (corr[0][1] - corr[1][0]).abs() < 1e-12);
        assert!(corr[0][1] > 0.5 && corr[0][1] < 1.0, "{corr:?}");
    }

    /// The unconstrained minimum lies outside the box: the fit ends on the bound.
    #[test]
    fn bounds_are_kept() {
        let f = |x: &[f64]| Ok::<_, ()>(vec![x[0] - 5.0, x[1] + 2.0]);
        let res = minimize(f, &[0.0, 0.0], &[-1.0, -1.0], &[3.0, 1.0], &LmOptions::default()).unwrap();
        assert!(res.converged);
        assert!((res.x[0] - 3.0).abs() < 1e-9 && (res.x[1] + 1.0).abs() < 1e-9, "{:?}", res.x);
    }

    /// A failing trial point is rejected; a failing start is an error.
    #[test]
    fn failures() {
        let f = |x: &[f64]| if x[0] > 2.0 { Err("out of range") } else { Ok(vec![x[0] - 1.9]) };
        let res = minimize(f, &[-5.0], &[-10.0], &[10.0], &LmOptions::default()).unwrap();
        assert!((res.x[0] - 1.9).abs() < 1e-6, "{:?}", res.x);
        assert_eq!(minimize(f, &[3.0], &[-10.0], &[10.0], &LmOptions::default()).unwrap_err(), "out of range");
    }

    /// A parameter that no residual depends on stays where it started and
    /// is reported; the other one still reaches its minimum at 1.
    #[test]
    fn parameter_without_effect() {
        let f = |x: &[f64]| Ok::<_, ()>(vec![x[0] - 1.0, 2.0 * (x[0] - 1.0)]);
        let res = minimize(f, &[0.0, 0.3], &[FREE[0]; 2], &[FREE[1]; 2], &LmOptions::default()).unwrap();
        assert!(res.converged && res.iterations > 0, "{res:?}");
        assert!((res.x[0] - 1.0).abs() < 1e-9, "{:?}", res.x);
        assert_eq!(res.x[1], 0.3);
        assert_eq!(res.insensitive, [false, true]);
    }

    /// With no parameter that has an effect there is nothing to fit: not
    /// converged, and only the start and the Jacobian are evaluated.
    #[test]
    fn no_parameter_with_effect() {
        let f = |_: &[f64]| Ok::<_, ()>(vec![1.0, 2.0]);
        let res = minimize(f, &[0.0, 0.3], &[FREE[0]; 2], &[FREE[1]; 2], &LmOptions::default()).unwrap();
        assert!(!res.converged);
        assert_eq!((res.x.as_slice(), res.iterations, res.evaluations), ([0.0, 0.3].as_slice(), 0, 3));
        assert_eq!(res.insensitive, [true, true]);
    }

    /// A Jacobian that is not a number leaves no trial point: not converged.
    #[test]
    fn no_trial_point_is_not_converged() {
        let f = |x: &[f64]| Ok::<_, ()>(vec![if x[0] == 0.0 { 1.0 } else { f64::NAN }]);
        let res = minimize(f, &[0.0], &[FREE[0]], &[FREE[1]], &LmOptions::default()).unwrap();
        assert!(!res.converged && res.iterations == 0, "{res:?}");
    }

    /// Two parameters that only act through their sum cannot be separated.
    #[test]
    fn singular_problem_has_no_correlation() {
        let jac = vec![vec![1.0, 1.0], vec![2.0, 2.0], vec![3.0, 3.0]];
        assert!(correlation(&jac, 2).is_none());
    }
}
