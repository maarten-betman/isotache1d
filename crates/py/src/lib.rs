//! Python bindings: module `isotache_settlement`.
//!
//! A case is a path to a TOML file or a dict with the same layout (see
//! `examples/embankment.toml`). The solver runs without the GIL.

use isotache_cli::{plates, Case, CliError};
use isotache_fit::{FitParam, LmOptions, Observation, ParamKind, TimeGrid};
use numpy::{IntoPyArray, PyArray1, PyArray2};
use pyo3::exceptions::{PyOSError, PyRuntimeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::PyDict;
use std::path::PathBuf;

/// Bad input is a ValueError, a file problem an OSError, and a solver
/// that does not converge a RuntimeError.
fn py_err(e: CliError) -> PyErr {
    match e {
        CliError::Io { .. } => PyOSError::new_err(e.to_string()),
        CliError::Parse(_) | CliError::Model(isotache1d::Error::InvalidInput(_)) => {
            PyValueError::new_err(e.to_string())
        }
        CliError::Model(isotache1d::Error::NoConvergence { .. }) => PyRuntimeError::new_err(e.to_string()),
    }
}

fn model_err(e: isotache1d::Error) -> PyErr {
    py_err(CliError::Model(e))
}

/// A dict with the layout of the TOML file, or a path to such a file.
fn load_case(case: &Bound<'_, PyAny>) -> PyResult<Case> {
    if case.is_instance_of::<PyDict>() {
        Case::from_deserializer(&mut pythonize::Depythonizer::from_object(case)).map_err(py_err)
    } else {
        let path: PathBuf = case
            .extract()
            .map_err(|_| PyValueError::new_err("case must be a dict or the path of a TOML file"))?;
        Case::load(&path).map_err(py_err)
    }
}

fn matrix<'py>(py: Python<'py>, rows: &[Vec<f64>]) -> PyResult<Bound<'py, PyArray2<f64>>> {
    PyArray2::from_vec2(py, rows).map_err(|e| PyValueError::new_err(e.to_string()))
}

fn vector<'py>(py: Python<'py>, values: impl Iterator<Item = f64>) -> Bound<'py, PyArray1<f64>> {
    values.collect::<Vec<f64>>().into_pyarray(py)
}

/// Result of `run`: all verticals of a cross-section.
#[pyclass(frozen, module = "isotache_settlement")]
struct SectionResult {
    inner: isotache1d::SectionResult,
    section: isotache1d::Section,
}

/// All cells of all verticals as a dict of arrays, one value per cell.
fn state_dict<'py>(
    py: Python<'py>,
    section: &isotache1d::Section,
    state: &isotache1d::SectionState,
) -> PyResult<Bound<'py, PyDict>> {
    let rows = || state.verticals.iter().flat_map(|v| v.cells.iter().map(move |c| (v, c)));
    let d = PyDict::new(py);
    d.set_item("x", vector(py, rows().map(|(v, _)| v.x)))?;
    d.set_item("surface", vector(py, rows().map(|(v, _)| v.surface)))?;
    d.set_item("t", vector(py, rows().map(|(v, _)| v.t)))?;
    d.set_item("load", vector(py, rows().map(|(v, _)| v.load)))?;
    d.set_item("fill_height", vector(py, rows().map(|(v, _)| v.fill_height)))?;
    d.set_item("layer", rows().map(|(_, c)| c.layer as i64).collect::<Vec<i64>>().into_pyarray(py))?;
    let soil: Vec<&str> =
        rows().map(|(_, c)| section.layers.get(c.layer).map_or("", |l| l.soil.name.as_str())).collect();
    d.set_item("soil", soil)?;
    d.set_item("z0", vector(py, rows().map(|(_, c)| c.z0)))?;
    d.set_item("depth", vector(py, rows().map(|(_, c)| c.depth)))?;
    d.set_item("y", vector(py, rows().map(|(v, c)| v.surface - c.depth)))?;
    d.set_item("u_hydro", vector(py, rows().map(|(_, c)| c.u_hydro)))?;
    d.set_item("u", vector(py, rows().map(|(_, c)| c.u)))?;
    d.set_item("sig_tot", vector(py, rows().map(|(_, c)| c.sig_tot)))?;
    d.set_item("sig_eff", vector(py, rows().map(|(_, c)| c.sig_eff)))?;
    d.set_item("eps", vector(py, rows().map(|(_, c)| c.eps)))?;
    d.set_item("eps_vp", vector(py, rows().map(|(_, c)| c.eps_vp)))?;
    d.set_item("sig_yield", vector(py, rows().map(|(_, c)| c.sig_yield)))?;
    d.set_item("su", vector(py, rows().map(|(_, c)| c.su.unwrap_or(f64::NAN))))?;
    Ok(d)
}

#[pymethods]
impl SectionResult {
    /// x of the verticals [m]
    #[getter]
    fn xs<'py>(&self, py: Python<'py>) -> Bound<'py, PyArray1<f64>> {
        vector(py, self.inner.xs.iter().copied())
    }

    /// output times [day]
    #[getter]
    fn times<'py>(&self, py: Python<'py>) -> Bound<'py, PyArray1<f64>> {
        vector(py, self.inner.times.iter().copied())
    }

    /// settlement[ix, it] in m
    #[getter]
    fn settlement<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyArray2<f64>>> {
        matrix(py, &self.inner.settlement)
    }

    /// thickness-averaged excess pore pressure[ix, it] in kPa
    #[getter]
    fn u_avg<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyArray2<f64>>> {
        matrix(py, &self.inner.u_avg)
    }

    /// Every time step of vertical `ix`: dict of arrays t, settlement,
    /// u_avg, u_max.
    fn timeseries<'py>(&self, py: Python<'py>, ix: usize) -> PyResult<Bound<'py, PyDict>> {
        let recs = self
            .inner
            .series
            .get(ix)
            .ok_or_else(|| PyValueError::new_err(format!("no vertical {ix}, there are {}", self.inner.xs.len())))?;
        series_dict(py, recs)
    }

    /// All cells of vertical `ix` at output time `it`, top to bottom: dict
    /// of arrays z0, depth, u, sig_eff, eps, eps_vp. When a soil of the case
    /// has `shansep` also sig_yield and su, with NaN in su for the cells of
    /// a soil without it.
    fn profile<'py>(&self, py: Python<'py>, ix: usize, it: usize) -> PyResult<Bound<'py, PyDict>> {
        let cells = &self
            .inner
            .profiles
            .get(ix)
            .and_then(|p| p.get(it))
            .ok_or_else(|| PyValueError::new_err(format!("no profile for vertical {ix} at output time {it}")))?
            .cells;
        let d = PyDict::new(py);
        d.set_item("z0", vector(py, cells.iter().map(|c| c.z0)))?;
        d.set_item("depth", vector(py, cells.iter().map(|c| c.depth)))?;
        d.set_item("u", vector(py, cells.iter().map(|c| c.u)))?;
        d.set_item("sig_eff", vector(py, cells.iter().map(|c| c.sig_eff)))?;
        d.set_item("eps", vector(py, cells.iter().map(|c| c.eps)))?;
        d.set_item("eps_vp", vector(py, cells.iter().map(|c| c.eps_vp)))?;
        if self.inner.profiles.iter().flatten().any(|p| p.cells.iter().any(|c| c.su.is_some())) {
            d.set_item("sig_yield", vector(py, cells.iter().map(|c| c.sig_yield)))?;
            d.set_item("su", vector(py, cells.iter().map(|c| c.su.unwrap_or(f64::NAN))))?;
        }
        Ok(d)
    }

    /// All cells of all verticals at output time `it`, for a calculation
    /// that continues from this one: dict with one value per cell, the
    /// verticals after each other and the cells from top to bottom. Arrays
    /// x, surface (elevation of the original surface), t, load (on the
    /// surface, kPa), fill_height, layer (index of the layer in the case),
    /// z0, depth, y (elevation now), u_hydro (initial pore pressure), u,
    /// sig_tot, sig_eff, eps, eps_vp, sig_yield and su (NaN without
    /// `shansep`), and the list soil with the name of the soil.
    fn state<'py>(&self, py: Python<'py>, it: usize) -> PyResult<Bound<'py, PyDict>> {
        let state = self
            .inner
            .state(&self.section, it)
            .ok_or_else(|| PyValueError::new_err(format!("no output time {it}, there are {}", self.inner.times.len())))?;
        state_dict(py, &self.section, &state)
    }

    /// Times of the load steps [day]: the start and the end of every load
    /// before the end time.
    #[getter]
    fn load_step_times<'py>(&self, py: Python<'py>) -> Bound<'py, PyArray1<f64>> {
        vector(py, self.inner.load_step_times().into_iter())
    }

    /// As `state`, for load step `i`: the state at its time, before the
    /// load acts, or with `after=True` the state one time step later, with
    /// the load. Neither is interpolated.
    #[pyo3(signature = (i, after=false))]
    fn load_step_state<'py>(&self, py: Python<'py>, i: usize, after: bool) -> PyResult<Bound<'py, PyDict>> {
        let side = if after { isotache1d::Side::After } else { isotache1d::Side::Before };
        let state = self.inner.load_step_state(&self.section, i, side).ok_or_else(|| {
            PyValueError::new_err(format!("no load step {i}, there are {}", self.inner.load_step_times().len()))
        })?;
        state_dict(py, &self.section, &state)
    }

    fn __repr__(&self) -> String {
        format!("SectionResult({} verticals, {} output times)", self.inner.xs.len(), self.inner.times.len())
    }
}

fn series_dict<'py>(py: Python<'py>, recs: &[isotache1d::Record]) -> PyResult<Bound<'py, PyDict>> {
    let d = PyDict::new(py);
    d.set_item("t", vector(py, recs.iter().map(|r| r.t)))?;
    d.set_item("settlement", vector(py, recs.iter().map(|r| r.settlement)))?;
    d.set_item("u_avg", vector(py, recs.iter().map(|r| r.u_avg)))?;
    d.set_item("u_max", vector(py, recs.iter().map(|r| r.u_max)))?;
    Ok(d)
}

/// Result of `column`: the full time series of one vertical.
#[pyclass(frozen, module = "isotache_settlement")]
struct ColumnResult {
    x: f64,
    recs: Vec<isotache1d::Record>,
}

#[pymethods]
impl ColumnResult {
    /// x of the vertical [m]
    #[getter]
    fn x(&self) -> f64 {
        self.x
    }

    /// time of every step [day]
    #[getter]
    fn t<'py>(&self, py: Python<'py>) -> Bound<'py, PyArray1<f64>> {
        vector(py, self.recs.iter().map(|r| r.t))
    }

    /// settlement [m]
    #[getter]
    fn settlement<'py>(&self, py: Python<'py>) -> Bound<'py, PyArray1<f64>> {
        vector(py, self.recs.iter().map(|r| r.settlement))
    }

    /// thickness-averaged excess pore pressure [kPa]
    #[getter]
    fn u_avg<'py>(&self, py: Python<'py>) -> Bound<'py, PyArray1<f64>> {
        vector(py, self.recs.iter().map(|r| r.u_avg))
    }

    /// largest excess pore pressure in the vertical [kPa]
    #[getter]
    fn u_max<'py>(&self, py: Python<'py>) -> Bound<'py, PyArray1<f64>> {
        vector(py, self.recs.iter().map(|r| r.u_max))
    }

    fn __repr__(&self) -> String {
        format!("ColumnResult(x={}, {} time steps)", self.x, self.recs.len())
    }
}

/// Result of `fit`.
#[pyclass(frozen, module = "isotache_settlement")]
struct FitResult {
    inner: isotache_fit::FitResult,
}

#[pymethods]
impl FitResult {
    /// One dict per fitted parameter: soil, parameter ("k", "b", "c" or
    /// "pop"), start, value, lower, upper. k, b and c are multipliers;
    /// pop is a shift in kPa.
    #[getter]
    fn parameters<'py>(&self, py: Python<'py>) -> PyResult<Vec<Bound<'py, PyDict>>> {
        self.inner
            .params
            .iter()
            .zip(&self.inner.values)
            .map(|(p, v)| {
                let d = PyDict::new(py);
                d.set_item("soil", &p.soil)?;
                d.set_item("parameter", kind_name(p.kind))?;
                d.set_item("start", p.start)?;
                d.set_item("value", v)?;
                d.set_item("lower", p.lower)?;
                d.set_item("upper", p.upper)?;
                Ok(d)
            })
            .collect()
    }

    /// root mean square of measured minus computed settlement [m]
    #[getter]
    fn rms(&self) -> f64 {
        self.inner.rms
    }

    /// the same at the start values [m]
    #[getter]
    fn rms_start(&self) -> f64 {
        self.inner.rms_start
    }

    /// computed settlement per reading with the fitted values [m]
    #[getter]
    fn computed<'py>(&self, py: Python<'py>) -> Bound<'py, PyArray1<f64>> {
        vector(py, self.inner.computed.iter().copied())
    }

    /// Correlation between the fitted parameters (multipliers in log
    /// space), or None when the readings cannot tell them apart.
    #[getter]
    fn correlation<'py>(&self, py: Python<'py>) -> PyResult<Option<Bound<'py, PyArray2<f64>>>> {
        self.inner.correlation.as_ref().map(|c| matrix(py, c)).transpose()
    }

    /// Per parameter: True when it has no effect on any reading (a soil
    /// under no plate). Such a parameter keeps its start value.
    #[getter]
    fn no_effect(&self) -> Vec<bool> {
        self.inner.no_effect.clone()
    }

    #[getter]
    fn converged(&self) -> bool {
        self.inner.converged
    }

    #[getter]
    fn iterations(&self) -> usize {
        self.inner.iterations
    }

    /// number of model runs
    #[getter]
    fn evaluations(&self) -> usize {
        self.inner.evaluations
    }

    fn __repr__(&self) -> String {
        format!(
            "FitResult({} parameters, rms={:.4} m, converged={})",
            self.inner.values.len(),
            self.inner.rms,
            if self.inner.converged { "True" } else { "False" }
        )
    }
}

/// Result of `monte_carlo`: quantiles over the realisations.
#[pyclass(frozen, module = "isotache_settlement")]
struct MonteCarloResult {
    inner: isotache1d::McResult,
}

impl MonteCarloResult {
    fn settlement<'py>(
        &self,
        py: Python<'py>,
        pick: fn(&isotache1d::Percentiles) -> f64,
    ) -> PyResult<Bound<'py, PyArray2<f64>>> {
        let rows: Vec<Vec<f64>> = self.inner.settlement.iter().map(|r| r.iter().map(pick).collect()).collect();
        matrix(py, &rows)
    }

    fn residual<'py>(
        &self,
        py: Python<'py>,
        pick: fn(&isotache1d::Percentiles) -> f64,
    ) -> Option<Bound<'py, PyArray1<f64>>> {
        self.inner.residual.as_ref().map(|r| vector(py, r.iter().map(pick)))
    }
}

#[pymethods]
impl MonteCarloResult {
    /// x of the verticals [m]
    #[getter]
    fn xs<'py>(&self, py: Python<'py>) -> Bound<'py, PyArray1<f64>> {
        vector(py, self.inner.xs.iter().copied())
    }

    /// output times [day]
    #[getter]
    fn times<'py>(&self, py: Python<'py>) -> Bound<'py, PyArray1<f64>> {
        vector(py, self.inner.times.iter().copied())
    }

    /// 5% quantile of settlement[ix, it] in m
    #[getter]
    fn p5<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyArray2<f64>>> {
        self.settlement(py, |p| p.p5)
    }

    /// median of settlement[ix, it] in m
    #[getter]
    fn p50<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyArray2<f64>>> {
        self.settlement(py, |p| p.p50)
    }

    /// 95% quantile of settlement[ix, it] in m
    #[getter]
    fn p95<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyArray2<f64>>> {
        self.settlement(py, |p| p.p95)
    }

    /// 5% quantile of the residual settlement per vertical [m], or None
    /// when no residual period was asked for
    #[getter]
    fn residual_p5<'py>(&self, py: Python<'py>) -> Option<Bound<'py, PyArray1<f64>>> {
        self.residual(py, |p| p.p5)
    }

    /// median of the residual settlement per vertical [m], or None
    #[getter]
    fn residual_p50<'py>(&self, py: Python<'py>) -> Option<Bound<'py, PyArray1<f64>>> {
        self.residual(py, |p| p.p50)
    }

    /// 95% quantile of the residual settlement per vertical [m], or None
    #[getter]
    fn residual_p95<'py>(&self, py: Python<'py>) -> Option<Bound<'py, PyArray1<f64>>> {
        self.residual(py, |p| p.p95)
    }

    /// number of realisations
    #[getter]
    fn realisations(&self) -> usize {
        self.inner.realisations
    }

    /// realisations in which b or POP had to be held at its limit; more
    /// than a few means the variation is too wide for the distribution
    #[getter]
    fn clamped(&self) -> usize {
        self.inner.clamped
    }

    fn __repr__(&self) -> String {
        format!(
            "MonteCarloResult({} realisations, {} verticals, {} output times)",
            self.inner.realisations,
            self.inner.xs.len(),
            self.inner.times.len()
        )
    }
}

fn kind_name(kind: ParamKind) -> &'static str {
    match kind {
        ParamKind::Permeability => "k",
        ParamKind::B => "b",
        ParamKind::C => "c",
        ParamKind::Pop => "pop",
    }
}

fn kind_from(name: &str) -> PyResult<ParamKind> {
    match name {
        "k" => Ok(ParamKind::Permeability),
        "b" => Ok(ParamKind::B),
        "c" => Ok(ParamKind::C),
        "pop" => Ok(ParamKind::Pop),
        other => Err(PyValueError::new_err(format!("unknown fit parameter '{other}', use k, b, c or pop"))),
    }
}

/// Rows of x, t, settlement[, weight], or the path of a plates CSV file.
fn load_plates(plates_arg: &Bound<'_, PyAny>) -> PyResult<Vec<Observation>> {
    if let Ok(rows) = plates_arg.extract::<Vec<Vec<f64>>>() {
        return rows
            .iter()
            .map(|r| match r.as_slice() {
                [x, t, s] => Ok(Observation { x: *x, t: *t, settlement: *s, weight: 1.0 }),
                [x, t, s, w] => Ok(Observation { x: *x, t: *t, settlement: *s, weight: *w }),
                _ => Err(PyValueError::new_err("each plate reading needs x, t, settlement and optionally a weight")),
            })
            .collect();
    }
    let path: PathBuf = plates_arg
        .extract()
        .map_err(|_| PyValueError::new_err("plates must be rows of x, t, settlement[, weight] or the path of a CSV file"))?;
    plates::load(&path).map_err(py_err)
}

/// Settlement of soft soil under embankments: abc-isotache creep,
/// consolidation and vertical drains, solved as a row of verticals.
///
/// Units: m, day, kPa, kN/m3; permeability in m/day.
#[pymodule]
mod isotache_settlement {
    use super::*;

    #[pymodule_export]
    use super::{ColumnResult, FitResult, MonteCarloResult, SectionResult};

    /// Solve a cross-section.
    ///
    /// `case` is the path of a TOML case file or a dict with the same
    /// layout. Returns a SectionResult with `xs`, `times`,
    /// `settlement[ix, it]` and `u_avg[ix, it]` as NumPy arrays.
    #[pyfunction]
    fn run(py: Python<'_>, case: &Bound<'_, PyAny>) -> PyResult<SectionResult> {
        let case = load_case(case)?;
        let inner = py.detach(|| case.run()).map_err(py_err)?;
        Ok(SectionResult { inner, section: case.section })
    }

    /// Solve one vertical of the case at `x` and return every time step.
    ///
    /// Runs to `t_end` days, by default the end time of the case.
    #[pyfunction]
    #[pyo3(signature = (case, x, t_end=None))]
    fn column(py: Python<'_>, case: &Bound<'_, PyAny>, x: f64, t_end: Option<f64>) -> PyResult<ColumnResult> {
        let case = load_case(case)?;
        let t_end = t_end.unwrap_or(case.t_end);
        let recs = py
            .detach(|| case.section.column(x)?.run(t_end, case.dt0, case.growth, case.dt_max))
            .map_err(model_err)?;
        Ok(ColumnResult { x, recs })
    }

    /// The loads of a case as the model runs them, in order of their
    /// start: the loads with `points` as they are, and for every load
    /// with `level` the loads that the fit found for it. Each is a dict
    /// with `time`, `t_end` (or `None`), `points` (a list of `[x, q]`)
    /// and `fill` (a dict with the two unit weights, or `None`).
    #[pyfunction]
    fn loads<'py>(py: Python<'py>, case: &Bound<'py, PyAny>) -> PyResult<Vec<Bound<'py, PyDict>>> {
        let c = load_case(case)?;
        c.section
            .loads
            .iter()
            .map(|l| {
                let d = PyDict::new(py);
                d.set_item("time", l.time)?;
                d.set_item("t_end", l.t_end)?;
                d.set_item("points", l.points.iter().map(|p| vec![p.0, p.1]).collect::<Vec<_>>())?;
                match l.fill {
                    Some(f) => {
                        let fill = PyDict::new(py);
                        fill.set_item("gamma_unsat", f.gamma_unsat)?;
                        fill.set_item("gamma_sat", f.gamma_sat)?;
                        d.set_item("fill", fill)?;
                    }
                    None => d.set_item("fill", py.None())?,
                }
                Ok(d)
            })
            .collect()
    }

    /// Darcy parameters that give the consolidation coefficients of a case.
    ///
    /// `case` must have `consolidation = "terzaghi"`. Returns one dict per
    /// layer of the vertical at `x` (default: the first of `output.xs`)
    /// with `soil`, `z_top`, `z_base`, `sig_eff`, `sigp`, `kv`, `kh`, `ck`,
    /// `kv_top`, `kv_base` and `ck_rejected`. With `kv`, `kh` and `ck` and
    /// `consolidation = "darcy"` the layer has its `cv` and `ch` during
    /// virgin compression (D-Settlement user manual, equation 17.8). The
    /// values are for the middle of the layer.
    #[pyfunction]
    #[pyo3(signature = (case, x=None))]
    fn darcy_from_cv<'py>(py: Python<'py>, case: &Bound<'py, PyAny>, x: Option<f64>) -> PyResult<Vec<Bound<'py, PyDict>>> {
        let case = load_case(case)?;
        let x = x
            .or(case.xs.first().copied())
            .ok_or_else(|| pyo3::exceptions::PyValueError::new_err("give x or output.xs"))?;
        let rows = case.section.darcy_from_cv(x).map_err(model_err)?;
        rows.iter()
            .map(|r| {
                let d = PyDict::new(py);
                d.set_item("soil", &r.soil)?;
                for (key, value) in [
                    ("z_top", r.z_top),
                    ("z_base", r.z_base),
                    ("sig_eff", r.sig_eff),
                    ("sigp", r.sigp),
                    ("kv", r.kv),
                    ("kh", r.kh),
                    ("ck", r.ck),
                    ("kv_top", r.kv_top),
                    ("kv_base", r.kv_base),
                ] {
                    d.set_item(key, value)?;
                }
                d.set_item("ck_rejected", r.ck_rejected)?;
                Ok(d)
            })
            .collect()
    }

    /// Monte Carlo over the soils that have a `variation` table.
    ///
    /// Each soil's `variation` gives coefficients of variation for kv, kh
    /// (with Terzaghi consolidation they act on cv, ch), b, c and pop
    /// around the values in the case. `realisations`, `seed`
    /// and `residual` (a pair of times: also report the settlement between
    /// them) override the `[monte_carlo]` table of the case. The same seed
    /// gives the same result. Returns a MonteCarloResult with `p5`, `p50`
    /// and `p95` as arrays [ix, it].
    #[pyfunction]
    #[pyo3(signature = (case, realisations=None, seed=None, residual=None))]
    fn monte_carlo(
        py: Python<'_>,
        case: &Bound<'_, PyAny>,
        realisations: Option<usize>,
        seed: Option<u64>,
        residual: Option<(f64, f64)>,
    ) -> PyResult<MonteCarloResult> {
        let mut case = load_case(case)?;
        if let Some(n) = realisations {
            case.monte_carlo.realisations = n;
        }
        if let Some(s) = seed {
            case.monte_carlo.seed = s;
        }
        if residual.is_some() {
            case.monte_carlo.residual = residual;
        }
        let inner = py.detach(|| case.run_monte_carlo()).map_err(py_err)?;
        Ok(MonteCarloResult { inner })
    }

    /// Calibrate soil parameters on settlement plate readings.
    ///
    /// `plates`: rows of x, t, settlement[, weight] (list or 2D array), or
    /// the path of a CSV file. `soils`: names of the soils to fit, default
    /// all. `params`: any of "k" (kv and kh together; with
    /// Terzaghi consolidation cv and ch), "b", "c"
    /// (multipliers) and "pop" (shift in kPa) per soil, default k and pop.
    #[pyfunction]
    #[pyo3(signature = (case, plates, soils=None, params=None))]
    fn fit(
        py: Python<'_>,
        case: &Bound<'_, PyAny>,
        plates: &Bound<'_, PyAny>,
        soils: Option<Vec<String>>,
        params: Option<Vec<String>>,
    ) -> PyResult<FitResult> {
        let case = load_case(case)?;
        let obs = load_plates(plates)?;
        let soils = soils.unwrap_or_else(|| {
            let mut names: Vec<String> = Vec::new();
            for l in &case.section.layers {
                if !names.contains(&l.soil.name) {
                    names.push(l.soil.name.clone());
                }
            }
            names
        });
        let kinds = match params {
            Some(names) => names.iter().map(|n| kind_from(n)).collect::<PyResult<Vec<_>>>()?,
            None => vec![ParamKind::Permeability, ParamKind::Pop],
        };
        let mut fit_params = Vec::new();
        for soil in &soils {
            for &kind in &kinds {
                fit_params.push(FitParam::new(&case.section, soil, kind).map_err(model_err)?);
            }
        }
        let grid = TimeGrid { dt0: case.dt0, growth: case.growth, dt_max: case.dt_max };
        let inner = py
            .detach(|| isotache_fit::fit(&case.section, &obs, &fit_params, &grid, &LmOptions::default()))
            .map_err(model_err)?;
        Ok(FitResult { inner })
    }
}
