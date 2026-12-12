//! Optional raw-read fits. Exact bounded-memory knot selection and a second pass;
//! never regress interval means or retain an unbounded time/length/Q dataset.
use crate::record::Record;
use anyhow::Result;
use serde::Serialize;

const K: usize = 10;
type Matrix = [[f64; K]; K];

#[cfg(feature = "openblas")]
#[path = "gam_openblas.rs"]
mod openblas;

#[derive(Clone, Copy, Debug, PartialEq, Eq, clap::ValueEnum)]
pub enum GamBackend {
    Canonical,
    Openblas,
}

impl GamBackend {
    pub fn config(self) -> Result<Option<&'static str>> {
        match self {
            Self::Canonical => Ok(None),
            #[cfg(feature = "openblas")]
            Self::Openblas => openblas::config().map(Some),
            #[cfg(not(feature = "openblas"))]
            Self::Openblas => anyhow::bail!(
                "--minionqc-gam-backend openblas requires a build with --features openblas"
            ),
        }
    }
}

#[derive(Clone, Debug, Serialize)]
pub struct Trends {
    #[serde(skip_serializing_if = "Option::is_none")]
    pub openblas_config: Option<&'static str>,
    pub verification: &'static str,
    pub single: Vec<Curve>,
    pub combined: Vec<Curve>,
}
#[derive(Clone, Debug, Serialize)]
pub struct Curve {
    pub population: &'static str,
    pub metric: &'static str,
    pub method: &'static str,
    pub observations: u64,
    pub exact_knots: bool,
    pub knots_hours: Option<[f64; K]>,
    pub confidence_interval: Option<&'static str>,
    pub unavailable_reason: Option<&'static str>,
    pub points: Vec<Point>,
}
#[derive(Clone, Debug, Serialize)]
pub struct Point {
    pub hours: f64,
    pub value: f64,
    pub standard_error: Option<f64>,
    pub lower: Option<f64>,
    pub upper: Option<f64>,
}
#[derive(Clone, Copy)]
struct Observation {
    x: f64,
    length: f64,
    q: f64,
}
#[derive(Clone, Default)]
struct Population {
    count: u64,
    min: f64,
    max: f64,
    length_scale: f64,
    q_scale: f64,
    q_min: f64,
    q_max: f64,
    length_min: f64,
    length_max: f64,
    knots: Option<[f64; K]>,
    small: Vec<Observation>,
}
impl Population {
    fn add(&mut self, v: Observation) {
        if self.count == 0 {
            self.min = v.x;
            self.max = v.x;
            self.q_min = v.q;
            self.q_max = v.q;
            self.length_min = v.length;
            self.length_max = v.length;
        }
        self.q_min = self.q_min.min(v.q);
        self.q_max = self.q_max.max(v.q);
        self.length_min = self.length_min.min(v.length);
        self.length_max = self.length_max.max(v.length);
        self.count += 1;
        self.min = self.min.min(v.x);
        self.max = self.max.max(v.x);
        self.length_scale = self.length_scale.max(v.length.abs());
        self.q_scale = self.q_scale.max(v.q.abs());
        if self.count < 1000 {
            self.small.push(v);
        } else {
            self.small.clear();
        }
    }
}
#[derive(Default)]
pub struct Tracker {
    all: Population,
    positive_q: Population,
    selected: Population,
    times: crate::trend_knots::Times,
}
impl Tracker {
    pub fn add(&mut self, r: &Record<'_>, cutoff: f64) -> Result<()> {
        if r.is_control {
            return Ok(());
        }
        let v = Observation {
            x: r.start_time / 3600.0,
            length: r.length as f64,
            q: r.qscore,
        };
        self.times.add(
            v.x,
            1 | if v.q >= 0.0 { 2 } else { 0 } | if v.q >= cutoff { 4 } else { 0 },
        )?;
        self.all.add(v);
        if v.q >= 0.0 {
            self.positive_q.add(v);
        }
        if v.q >= cutoff {
            self.selected.add(v);
        }
        Ok(())
    }
    pub fn count(&self) -> u64 {
        self.all.count
    }
    pub fn prepare(mut self, combined_gam: bool, backend: GamBackend) -> Result<Plan> {
        let openblas_config = backend.config()?;
        let [all, positive, selected] = std::mem::take(&mut self.times).finish()?;
        self.all.knots = all;
        self.positive_q.knots = positive;
        self.selected.knots = selected;
        let single_gam = self.all.count >= 1000;
        let mut datasets = Vec::new();
        for (population, tracker, quality, single) in [
            ("all_summary_records", self.all.clone(), false, false),
            ("all_summary_records", self.all, true, false),
            ("all_summary_records", self.positive_q, true, true),
            (
                "qscore_selected_summary_records",
                self.selected.clone(),
                false,
                false,
            ),
            (
                "qscore_selected_summary_records",
                self.selected,
                true,
                false,
            ),
        ] {
            let backend = if single_gam || (combined_gam && !single) {
                backend
            } else {
                GamBackend::Canonical
            };
            datasets.push(Dataset::new(population, tracker, quality, single, backend)?);
        }
        Ok(Plan {
            openblas_config,
            datasets,
            single_gam,
            combined_gam,
        })
    }
}
pub struct Plan {
    openblas_config: Option<&'static str>,
    datasets: Vec<Dataset>,
    single_gam: bool,
    combined_gam: bool,
}
impl Plan {
    #[cfg(test)]
    pub fn audit(&self) -> serde_json::Value {
        serde_json::json!(self.datasets.iter().map(|d| {
            serde_json::json!({"population":d.population,"quality":d.quality,"single":d.single,
                "basis":d.basis.as_ref().map(|b| &b.audit),
                "basis_at_predictions":d.basis.as_ref().map(|b|(0..80).map(|i|
                    b.evaluate(d.tracker.min+(d.tracker.max-d.tracker.min)*i as f64/79.0)).collect::<Vec<_>>()),
                "nodal_rhs":d.rhs,"nodal_yy":d.yy,
                "fit":d.gam().map(|f| f.audit),
                "loess": if d.tracker.count < 1000 {
                    LoessSurface::new(&d.tracker.small, d.quality).and_then(|surface|
                        LoessUncertainty::new(&surface, &d.tracker.small, d.quality))
                        .map(|u| serde_json::json!({"trace_hat":u.trace,
                            "one_delta":u.deltas[0],"two_delta":u.deltas[1],
                            "residual_scale":u.residual_scale,
                            "df":u.deltas[0].powi(2)/u.deltas[1],
                            "critical_value":u.critical}))
                } else { None }})
        }).collect::<Vec<_>>())
    }
    pub fn add(&mut self, r: &Record<'_>, cutoff: f64) {
        if r.is_control {
            return;
        }
        for d in &mut self.datasets {
            if (d.population.starts_with("qscore") && r.qscore < cutoff)
                || (d.single && r.qscore < 0.0)
            {
                continue;
            }
            let Some(basis) = &d.basis else {
                continue;
            };
            let b = basis.evaluate(r.start_time / 3600.0);
            let y = ((if d.quality { r.qscore } else { r.length as f64 }) - d.offset) / d.scale;
            d.n += 1;
            d.yy += y * y;
            for i in 0..K {
                d.rhs[i] += b[i] * y;
                for j in 0..K {
                    d.xx[i][j] += b[i] * b[j];
                }
            }
        }
    }
    pub fn finish(self) -> Trends {
        let mut single = Vec::new();
        let mut combined = Vec::new();
        for (i, d) in self.datasets.iter().enumerate() {
            if i != 1 {
                single.push(d.fit(self.single_gam));
            }
            if i != 2 {
                combined.push(d.fit(self.combined_gam));
            }
        }
        Trends {
            openblas_config: self.openblas_config,
            verification: if self.openblas_config.is_some() {
                "backend_dependent; openblas_dsyevr_cs_null_space; pointwise_GAM_and_LOESS_intervals"
            } else {
                "R_differential_partial; canonical_cs_null_space; pointwise_GAM_and_LOESS_intervals"
            },
            single,
            combined,
        }
    }
}
struct Dataset {
    population: &'static str,
    tracker: Population,
    quality: bool,
    single: bool,
    basis: Option<Basis>,
    scale: f64,
    offset: f64,
    n: u64,
    xx: Matrix,
    rhs: [f64; K],
    yy: f64,
}
impl Dataset {
    fn new(
        population: &'static str,
        tracker: Population,
        quality: bool,
        single: bool,
        backend: GamBackend,
    ) -> Result<Self> {
        let basis = Basis::new(&tracker, backend)?;
        let scale = if quality {
            tracker.q_scale
        } else {
            tracker.length_scale
        }
        .max(1.0);
        let offset = if quality {
            tracker.q_min / 2.0 + tracker.q_max / 2.0
        } else {
            tracker.length_min / 2.0 + tracker.length_max / 2.0
        };
        Ok(Self {
            offset,
            population,
            tracker,
            quality,
            single,
            basis,
            scale,
            n: 0,
            xx: [[0.0; K]; K],
            rhs: [0.0; K],
            yy: 0.0,
        })
    }
    fn fit(&self, gam: bool) -> Curve {
        let mut curve = Curve {
            population: self.population,
            metric: if self.quality { "qscore" } else { "length_bp" },
            method: if gam {
                "cubic_shrinkage_spline_REML_k10"
            } else {
                "loess_degree2_span0.75_interpolate_cell0.2"
            },
            observations: self.tracker.count,
            exact_knots: true,
            knots_hours: if gam { self.tracker.knots } else { None },
            confidence_interval: None,
            unavailable_reason: None,
            points: Vec::new(),
        };
        if self.tracker.count < 3 || self.tracker.min == self.tracker.max {
            curve.unavailable_reason =
                Some("fewer than three observations or fewer than two distinct times");
            return curve;
        }
        let fitted = if gam { self.gam() } else { None };
        if gam && fitted.is_none() {
            curve.unavailable_reason =
                Some("GAM requires ten distinct times and a finite nonsingular fit");
            return curve;
        }
        let surface = if gam {
            None
        } else {
            LoessSurface::new(&self.tracker.small, self.quality)
        };
        if fitted.is_some() {
            curve.confidence_interval = Some("pointwise_95_percent_bayesian_normal");
        }
        let uncertainty = surface
            .as_ref()
            .and_then(|s| LoessUncertainty::new(s, &self.tracker.small, self.quality));
        if uncertainty.is_some() {
            curve.confidence_interval = Some("pointwise_95_percent_student_t");
        }
        let critical = uncertainty
            .as_ref()
            .map_or(1.959963984540054, |u| u.critical);
        for i in 0..80 {
            let x = self.tracker.min + (self.tracker.max - self.tracker.min) * i as f64 / 79.0;
            let value = if let Some(fitted) = &fitted {
                Some(
                    dot(
                        &self.basis.as_ref().unwrap().evaluate(x),
                        &fitted.coefficients,
                    ) * self.scale
                        + self.offset,
                )
            } else {
                surface.as_ref().map(|surface| surface.predict(x))
            };
            let Some(value) = value.filter(|v| v.is_finite()) else {
                curve.points.clear();
                curve.unavailable_reason =
                    Some("singular local fit or nonrepresentable prediction");
                return curve;
            };
            let standard_error = fitted
                .as_ref()
                .and_then(|fit| {
                    let b = self.basis.as_ref().unwrap().evaluate(x);
                    let variance: f64 = (0..K)
                        .map(|i| {
                            (0..K)
                                .map(|j| b[i] * fit.covariance[i][j] * b[j])
                                .sum::<f64>()
                        })
                        .sum();
                    if !variance.is_finite() {
                        return None;
                    }
                    let se = variance.max(0.0).sqrt() * self.scale;
                    se.is_finite().then_some(se)
                })
                .or_else(|| {
                    uncertainty
                        .as_ref()
                        .and_then(|u| u.standard_error(surface.as_ref()?, x))
                });
            curve.points.push(Point {
                hours: x,
                value,
                standard_error,
                lower: standard_error
                    .map(|s| value - critical * s)
                    .filter(|v| v.is_finite()),
                upper: standard_error
                    .map(|s| value + critical * s)
                    .filter(|v| v.is_finite()),
            });
        }
        curve
    }
    fn gam(&self) -> Option<GamFit> {
        let basis = self.basis.as_ref()?;
        let n = self.n as f64;
        if n <= K as f64 {
            return None;
        }
        // Absorb the sample-weighted centering constraint via a Householder
        // orthogonal complement; intercept remains completely unpenalized.
        let mean: [f64; K] = std::array::from_fn(|i| self.xx[i].iter().sum::<f64>() / n);
        let norm = dot(&mean, &mean).sqrt();
        let mut v = mean;
        v[0] += norm.copysign(v[0]);
        let vn = dot(&v, &v);
        if vn == 0.0 {
            return None;
        }
        let q: Matrix = std::array::from_fn(|i| {
            std::array::from_fn(|j| if i == j { 1.0 } else { 0.0 } - 2.0 * v[i] * v[j] / vn)
        });
        let mut xx = [[0.0; K]; K];
        let mut penalty = [[0.0; K]; K];
        let mut rhs = [0.0; K];
        let ymean = self.rhs.iter().sum::<f64>() / n;
        for a in 1..K {
            for i in 0..K {
                rhs[a - 1] += q[i][a] * (self.rhs[i] - mean[i] * ymean * n);
            }
            for b in 1..K {
                for i in 0..K {
                    for j in 0..K {
                        xx[a - 1][b - 1] +=
                            q[i][a] * (self.xx[i][j] - n * mean[i] * mean[j]) * q[j][b];
                        penalty[a - 1][b - 1] += q[i][a] * basis.penalty[i][j] * q[j][b];
                    }
                }
            }
        }
        let centered_yy = (self.yy - n * ymean * ymean).max(0.0);
        let reml = GaussianReml {
            xx,
            penalty,
            rhs,
            yy: centered_yy,
            n,
            scale: self.scale,
        };
        let (optimum, optimized, _iterations) = if centered_yy > 0.0 {
            reml.optimize().or_else(|| reml.profile_fallback())?
        } else {
            (
                [30.0, 0.0],
                RemlPoint {
                    score: 0.0,
                    gradient: [0.0; 2],
                    hessian: [[0.0; 2]; 2],
                    beta: [0.0; K],
                },
                0,
            )
        };
        let beta = optimized.beta;
        let coefficients =
            std::array::from_fn(|i| ymean + (1..K).map(|a| q[i][a] * beta[a - 1]).sum::<f64>());
        let mut a = xx;
        for i in 0..K - 1 {
            for j in 0..K - 1 {
                a[i][j] += optimum[0].exp() * penalty[i][j];
            }
        }
        let mut inverse = [[0.0; K]; K];
        for j in 0..K - 1 {
            let mut e = [0.0; K];
            e[j] = 1.0;
            let solution = solve(a, e, K - 1)?.0;
            for i in 0..K - 1 {
                inverse[i][j] = solution[i];
            }
        }
        let edf = 1.0
            + (0..K - 1)
                .map(|i| (0..K - 1).map(|j| inverse[i][j] * xx[j][i]).sum::<f64>())
                .sum::<f64>();
        let rss = (centered_yy - 2.0 * dot(&beta, &rhs)
            + (0..K - 1)
                .map(|i| {
                    (0..K - 1)
                        .map(|j| beta[i] * xx[i][j] * beta[j])
                        .sum::<f64>()
                })
                .sum::<f64>())
        .max(0.0);
        let variance = rss / (n - edf);
        let covariance = std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                variance
                    * (1.0 / n
                        + (1..K)
                            .map(|a| {
                                (1..K)
                                    .map(|b| q[i][a] * inverse[a - 1][b - 1] * q[j][b])
                                    .sum::<f64>()
                            })
                            .sum::<f64>())
            })
        });
        (variance.is_finite() && variance >= 0.0 && coefficients.iter().all(|c| c.is_finite()))
            .then_some(GamFit {
                coefficients,
                covariance,
                #[cfg(test)]
                audit: serde_json::json!({"n":self.n,"offset":self.offset,"response_scale":self.scale,
                    "nodal_crossproduct":self.xx,"centered_crossproduct":xx,
                    "centered_penalty":penalty,"centered_rhs":rhs,"centered_yy":centered_yy,
                    "transform":q,"mean":mean,"log_lambda":optimum[0],"optimized_log_variance":optimum[1]+2.0*self.scale.ln(),
                    "reml_gradient":optimized.gradient,"reml_hessian":optimized.hessian,"reml":optimized.score,"iterations":_iterations,"edf":edf,"residual_sum_squares":rss*self.scale*self.scale,
                    "residual_variance":variance*self.scale*self.scale,
                    "nodal_coefficients":coefficients.map(|v|v*self.scale+self.offset),
                    "nodal_covariance":covariance.map(|r|r.map(|v|v*self.scale*self.scale))}),
            })
    }
}
// Gaussian identity-link REML only: one cs penalty and one estimated variance.
// Match mgcv's joint log(lambda)/log(variance) Newton stopping rule; solving a
// profiled score to machine precision gives different finite-tolerance curves.
struct GaussianReml {
    xx: Matrix,
    penalty: Matrix,
    rhs: [f64; K],
    yy: f64,
    n: f64,
    scale: f64,
}
struct RemlPoint {
    score: f64,
    gradient: [f64; 2],
    hessian: [[f64; 2]; 2],
    beta: [f64; K],
}
impl GaussianReml {
    fn profile_fallback(&self) -> Option<([f64; 2], RemlPoint, usize)> {
        // Degenerate/noiseless responses can make the joint Hessian singular.
        // Retain a finite profiled REML fit rather than losing existing views.
        let at = |rho: f64| {
            let mut a = self.xx;
            for (i, row) in a.iter_mut().enumerate().take(K - 1) {
                for (j, value) in row.iter_mut().enumerate().take(K - 1) {
                    *value += rho.exp() * self.penalty[i][j];
                }
            }
            let beta = solve(a, self.rhs, K - 1)?.0;
            let rss = (self.yy - dot(&beta, &self.rhs)).max(1e-300);
            let parameters = [rho, (rss / (self.n - 1.0)).ln()];
            Some((parameters, self.evaluate(parameters)?))
        };
        let (mut lo, mut hi) = (-30.0, 30.0);
        let left = at(lo)?;
        let right = at(hi)?;
        if left.1.gradient[0] >= 0.0 {
            return Some((left.0, left.1, 0));
        }
        if right.1.gradient[0] <= 0.0 {
            return Some((right.0, right.1, 0));
        }
        for _ in 0..60 {
            let mid = (lo + hi) / 2.0;
            if at(mid)?.1.gradient[0] > 0.0 {
                hi = mid;
            } else {
                lo = mid;
            }
        }
        let result = at((lo + hi) / 2.0)?;
        Some((result.0, result.1, 0))
    }
    fn evaluate(&self, parameters: [f64; 2]) -> Option<RemlPoint> {
        let [rho, log_variance] = parameters;
        let lambda = rho.exp();
        let variance = log_variance.exp();
        let mut a = self.xx;
        for (i, row) in a.iter_mut().enumerate().take(K - 1) {
            for (j, value) in row.iter_mut().enumerate().take(K - 1) {
                *value += lambda * self.penalty[i][j];
            }
        }
        let (beta, logdet) = solve(a, self.rhs, K - 1)?;
        let rss = (self.yy - dot(&beta, &self.rhs)).max(1e-300);
        let mut inverse = [[0.0; K]; K];
        for j in 0..K - 1 {
            let mut e = [0.0; K];
            e[j] = 1.0;
            let column = solve(a, e, K - 1)?.0;
            for i in 0..K - 1 {
                inverse[i][j] = column[i];
            }
        }
        let h: Matrix = std::array::from_fn(|i| {
            std::array::from_fn(|j| (0..K - 1).map(|k| inverse[i][k] * self.xx[k][j]).sum())
        });
        let trace: f64 = (0..K - 1).map(|i| h[i][i]).sum();
        let trace2: f64 = (0..K - 1)
            .map(|i| (0..K - 1).map(|j| h[i][j] * h[j][i]).sum::<f64>())
            .sum();
        let pb: [f64; K] = std::array::from_fn(|i| dot(&self.penalty[i], &beta));
        let t = lambda * dot(&beta, &pb);
        let u = lambda * lambda * dot(&pb, &solve(a, pb, K - 1)?.0);
        let penalty_logdet = solve(self.penalty, [0.0; K], K - 1)?.1;
        let score = 0.5
            * (rss / variance
                + (self.n - 1.0)
                    * (log_variance + 2.0 * self.scale.ln() + (2.0 * std::f64::consts::PI).ln())
                + self.n.ln()
                + logdet
                - (K - 1) as f64 * rho
                - penalty_logdet);
        let gradient = [
            0.5 * (t / variance - trace),
            0.5 * (self.n - 1.0 - rss / variance),
        ];
        let cross = -0.5 * t / variance;
        let hessian = [
            [0.5 * ((t - 2.0 * u) / variance + trace - trace2), cross],
            [cross, 0.5 * rss / variance],
        ];
        (score.is_finite()
            && gradient.iter().all(|g| g.is_finite())
            && hessian.iter().flatten().all(|h| h.is_finite()))
        .then_some(RemlPoint {
            score,
            gradient,
            hessian,
            beta,
        })
    }
    fn optimize(&self) -> Option<([f64; 2], RemlPoint, usize)> {
        let mut lambda = (0..K - 1).map(|i| self.xx[i][i]).sum::<f64>()
            / (0..K - 1).map(|i| self.penalty[i][i]).sum::<f64>();
        if !lambda.is_finite() || lambda <= 0.0 {
            return None;
        }
        let fraction = |lambda: f64| {
            (0..K - 1)
                .map(|i| self.xx[i][i] / (self.xx[i][i] + lambda * self.penalty[i][i]))
                .sum::<f64>()
                / (K - 1) as f64
        };
        while fraction(lambda) > 0.4 {
            lambda *= 10.0;
            if !lambda.is_finite() {
                return None;
            }
        }
        while fraction(lambda) < 0.4 {
            lambda /= 10.0;
            if lambda == 0.0 {
                return None;
            }
        }
        let mut parameters = [lambda.ln(), (self.yy / self.n / 10.0).ln()];
        let mut point = self.evaluate(parameters)?;
        let scale =
            |p: &RemlPoint, x: [f64; 2]| p.score.abs() + (x[1] + 2.0 * self.scale.ln()).abs();
        let mut active = point
            .gradient
            .map(|g| g.abs() > scale(&point, parameters) * 1e-6);
        if !active.iter().any(|v| *v) {
            active = [true; 2];
        }
        for iteration in 0..200 {
            if !active.iter().any(|v| *v) {
                active[usize::from(point.gradient[1].abs() > point.gradient[0].abs())] = true;
            }
            let score_scale = scale(&point, parameters);
            let (mut step, positive) = newton_step(point.gradient, point.hessian, active);
            let maximum = step[0].abs().max(step[1].abs());
            if maximum > 5.0 {
                step = step.map(|v| v * 5.0 / maximum);
            }
            let grad_max = point.gradient[0].abs().max(point.gradient[1].abs());
            if grad_max == 0.0 {
                return Some((parameters, point, iteration));
            }
            let steepest = point.gradient.map(|g| -g / grad_max);
            let trial = |step: [f64; 2]| -> Option<([f64; 2], RemlPoint, f64)> {
                let x = std::array::from_fn(|i| parameters[i] + step[i]);
                let p = self.evaluate(x)?;
                let change = p.score - point.score;
                let predicted = (0..2).map(|i| point.gradient[i] * step[i]).sum::<f64>()
                    + 0.5
                        * (0..2)
                            .map(|i| {
                                (0..2)
                                    .map(|j| step[i] * point.hessian[i][j] * step[j])
                                    .sum::<f64>()
                            })
                            .sum::<f64>();
                let error = (predicted - change).abs()
                    / (predicted.abs().max(change.abs()) + score_scale * 1e-6);
                Some((x, p, error))
            };
            let mut candidate = trial(step)?;
            let mut halves = 0;
            let mut steepest_unused = true;
            while (candidate.1.score >= point.score || candidate.2 >= 0.8) && halves < 30 {
                if halves == 3 && iteration < 9 {
                    let length = (step[0] * step[0] + step[1] * step[1]).sqrt().min(2.0);
                    let norm = (steepest[0] * steepest[0] + steepest[1] * steepest[1]).sqrt();
                    step = steepest.map(|v| v * length / norm);
                    steepest_unused = false;
                } else {
                    step = step.map(|v| v / 2.0);
                }
                candidate = trial(step)?;
                if halves > 4 {
                    candidate.2 = 0.4;
                }
                if candidate.1.score < point.score && candidate.2 < 0.8 {
                    break;
                }
                halves += 1;
            }
            if !positive && steepest_unused {
                for k in 1..=40 {
                    let alternate = trial(steepest.map(|v| v * 2.0_f64.powi(1 - k)))?;
                    if alternate.2 < 0.8 && alternate.1.score <= candidate.1.score {
                        candidate = alternate;
                    } else if candidate.1.score < point.score
                        && alternate.1.score > candidate.1.score
                    {
                        break;
                    }
                }
            }
            let change = (point.score - candidate.1.score).abs();
            parameters = candidate.0;
            point = candidate.1;
            let score_scale = scale(&point, parameters);
            active = std::array::from_fn(|i| {
                point.gradient[i].abs() > score_scale * 1e-7
                    || point.hessian[i][i].abs() > score_scale * 1e-7
            });
            if (positive
                && change <= score_scale * 1e-6
                && point.gradient.iter().all(|g| g.abs() <= score_scale * 5e-6))
                || halves == 30
            {
                return Some((parameters, point, iteration + 1));
            }
        }
        None
    }
}
fn newton_step(g: [f64; 2], h: [[f64; 2]; 2], active: [bool; 2]) -> ([f64; 2], bool) {
    if !active[0] || !active[1] {
        let i = usize::from(!active[0]);
        let mut step = [0.0; 2];
        step[i] = -g[i] / h[i][i].abs();
        return (step, h[i][i] > 0.0);
    }
    let angle = 0.5 * (2.0 * h[0][1]).atan2(h[0][0] - h[1][1]);
    let (s, c) = angle.sin_cos();
    let eigen = [
        c * c * h[0][0] + 2.0 * c * s * h[0][1] + s * s * h[1][1],
        s * s * h[0][0] - 2.0 * c * s * h[0][1] + c * c * h[1][1],
    ];
    let floor = eigen[0].abs().max(eigen[1].abs()) * f64::EPSILON.powf(0.7);
    let a = -(c * g[0] + s * g[1]) / eigen[0].abs().max(floor);
    let b = -(-s * g[0] + c * g[1]) / eigen[1].abs().max(floor);
    (
        [c * a - s * b, s * a + c * b],
        eigen.iter().all(|e| *e > 0.0),
    )
}

struct GamFit {
    coefficients: [f64; K],
    covariance: Matrix,
    #[cfg(test)]
    audit: serde_json::Value,
}
fn dot(a: &[f64; K], b: &[f64; K]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}
// Small SPD solve for REML coefficients and posterior covariance.
fn solve(a: Matrix, b: [f64; K], size: usize) -> Option<([f64; K], f64)> {
    let mut l = [[0.0; K]; K];
    let mut logdet = 0.0;
    for i in 0..size {
        for j in 0..=i {
            let value = a[i][j] - (0..j).map(|k| l[i][k] * l[j][k]).sum::<f64>();
            l[i][j] = if i == j {
                if value <= 0.0 || !value.is_finite() {
                    return None;
                }
                logdet += value.ln();
                value.sqrt()
            } else {
                value / l[j][j]
            };
        }
    }
    let mut y = [0.0; K];
    for i in 0..size {
        y[i] = (b[i] - (0..i).map(|j| l[i][j] * y[j]).sum::<f64>()) / l[i][i];
    }
    let mut x = [0.0; K];
    for i in (0..size).rev() {
        x[i] = (y[i] - (i + 1..size).map(|j| l[j][i] * x[j]).sum::<f64>()) / l[i][i];
    }
    Some((x, logdet))
}
struct Basis {
    knots: [f64; K],
    second: Matrix,
    penalty: Matrix,
    #[cfg(test)]
    audit: serde_json::Value,
}
impl Basis {
    #[allow(clippy::needless_range_loop)] // Column-wise tridiagonal solves share neighboring rows.
    fn new(pop: &Population, backend: GamBackend) -> Result<Option<Self>> {
        let Some(knots) = pop.knots else {
            return Ok(None);
        };
        if knots.windows(2).any(|p| !p[0].is_finite() || p[1] <= p[0]) {
            return Ok(None);
        }
        let widths: [f64; K - 1] = std::array::from_fn(|i| knots[i + 1] - knots[i]);
        let difference: Matrix = std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                if i == 0 || i == K - 1 {
                    0.0
                } else if j == i - 1 {
                    1.0 / widths[i - 1]
                } else if j == i {
                    -1.0 / widths[i - 1] - 1.0 / widths[i]
                } else if j == i + 1 {
                    1.0 / widths[i]
                } else {
                    0.0
                }
            })
        });
        // LDL' solve of the natural cubic spline tridiagonal system B F = D,
        // followed by S = D' F. Keep original hour units, matching mgcv's
        // constructor rather than changing null-space rounding by rescaling.
        let mut diagonal: [f64; K] = std::array::from_fn(|i| {
            if i == 0 || i == K - 1 {
                0.0
            } else {
                (widths[i - 1] + widths[i]) / 3.0
            }
        });
        let mut lower = [0.0; K];
        for i in 1..K - 2 {
            let off = widths[i] / 6.0;
            lower[i] = off / diagonal[i];
            diagonal[i + 1] = (-lower[i]).mul_add(off, diagonal[i + 1]);
        }
        let mut second = [[0.0; K]; K];
        for column in 0..K {
            let mut rhs: [f64; K] = std::array::from_fn(|i| difference[i][column]);
            for i in 2..K - 1 {
                rhs[i] = (-lower[i - 1]).mul_add(rhs[i - 1], rhs[i]);
            }
            second[K - 2][column] = rhs[K - 2] / diagonal[K - 2];
            for i in (1..K - 2).rev() {
                second[i][column] =
                    (-lower[i]).mul_add(second[i + 1][column], rhs[i] / diagonal[i]);
            }
        }
        let raw: Matrix = std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                if i == 0 {
                    difference[1][i] * second[1][j]
                } else if i == K - 1 {
                    difference[K - 2][i] * second[K - 2][j]
                } else if i == 1 {
                    second[1][j].mul_add(difference[1][i], second[2][j] * difference[2][i])
                } else if i == K - 2 {
                    second[K - 3][j].mul_add(
                        difference[K - 3][i],
                        second[K - 2][j] * difference[K - 2][i],
                    )
                } else {
                    second[i + 1][j].mul_add(
                        difference[i + 1][i],
                        second[i - 1][j]
                            .mul_add(difference[i - 1][i], second[i][j] * difference[i][i]),
                    )
                }
            })
        });
        let penalty =
            std::array::from_fn(|i| std::array::from_fn(|j| (raw[i][j] + raw[j][i]) / 2.0));
        // Keep the same positive spectrum, scale and REML parameterization.
        // Only the ordering/orientation of the two null directions differs.
        if !penalty.iter().flatten().all(|v| v.is_finite()) {
            return Ok(None);
        }
        let (eigen, mut vectors) = symmetric_eigen(penalty);
        let maximum = eigen[K - 1];
        if maximum <= 0.0 {
            return Ok(None);
        }
        let [low, high] = match backend {
            GamBackend::Canonical => canonical_null_directions(knots),
            #[cfg(feature = "openblas")]
            GamBackend::Openblas => openblas::null_directions(penalty)?,
            #[cfg(not(feature = "openblas"))]
            GamBackend::Openblas => anyhow::bail!("OpenBLAS support is disabled"),
        };
        for i in 0..K {
            vectors[i][0] = low[i];
            vectors[i][1] = high[i];
        }
        let mut adjusted = eigen;
        adjusted[1] = eigen[2] * 0.1;
        adjusted[0] = eigen[2] * 0.01;
        let penalty = std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                (0..K)
                    .map(|k| vectors[i][k] * adjusted[k] / maximum * vectors[j][k])
                    .sum()
            })
        });
        Ok(Some(Self {
            knots,
            second,
            penalty,
            #[cfg(test)]
            audit: serde_json::json!({"knots":knots,"second":second,"raw_penalty":raw,
                "raw_eigenvalues":eigen,"shrink_eigenvectors":vectors,"null_space_convention":if backend==GamBackend::Canonical {"endpoint_zero_linear_high"} else {"openblas_dsyevr"},"normalized_shrink_penalty":penalty}),
        }))
    }
    fn evaluate(&self, x: f64) -> [f64; K] {
        let i = (self.knots.partition_point(|k| *k <= x).saturating_sub(1)).min(K - 2);
        let h = self.knots[i + 1] - self.knots[i];
        let a = (self.knots[i + 1] - x) / h;
        let b = (x - self.knots[i]) / h;
        std::array::from_fn(|j| {
            let linear = (if j == i { a } else { 0.0 }) + (if j == i + 1 { b } else { 0.0 });
            linear
                + h * h / 6.0
                    * ((a * a * a - a) * self.second[i][j]
                        + (b * b * b - b) * self.second[i + 1][j])
        })
    }
}
// Fix the higher weight on the endpoint-zero linear direction, independently
// of roundoff in the two near-zero eigenvalues.
fn canonical_null_directions(knots: [f64; K]) -> [[f64; K]; 2] {
    let mut linear = knots.map(|x| x - knots[0]);
    let linear_norm = dot(&linear, &linear).sqrt();
    for v in &mut linear {
        *v /= linear_norm;
    }
    let projection: f64 = linear.iter().sum();
    let constant = linear.map(|v| 1.0 - projection * v);
    let constant_norm = dot(&constant, &constant).sqrt();
    [constant.map(|v| v / constant_norm), linear]
}

#[allow(clippy::needless_range_loop)] // Coupled row/column rotations of a fixed 10×10 matrix.
fn symmetric_eigen(mut a: Matrix) -> ([f64; K], Matrix) {
    let mut v: Matrix =
        std::array::from_fn(|i| std::array::from_fn(|j| if i == j { 1.0 } else { 0.0 }));
    let tolerance = a.iter().flatten().fold(0.0_f64, |m, v| m.max(v.abs())) * f64::EPSILON;
    for _ in 0..2000 {
        let (mut p, mut q) = (0, 1);
        for i in 0..K {
            for j in i + 1..K {
                if a[i][j].abs() > a[p][q].abs() {
                    p = i;
                    q = j;
                }
            }
        }
        if a[p][q].abs() <= tolerance {
            break;
        }
        let angle = 0.5 * (2.0 * a[p][q]).atan2(a[q][q] - a[p][p]);
        let (c, s) = (angle.cos(), angle.sin());
        for row in &mut a {
            let (x, y) = (row[p], row[q]);
            row[p] = c * x - s * y;
            row[q] = s * x + c * y;
        }
        for j in 0..K {
            let (x, y) = (a[p][j], a[q][j]);
            a[p][j] = c * x - s * y;
            a[q][j] = s * x + c * y;
        }
        for row in &mut v {
            let (x, y) = (row[p], row[q]);
            row[p] = c * x - s * y;
            row[q] = s * x + c * y;
        }
    }
    let mut indices: Vec<_> = (0..K).collect();
    indices.sort_by(|&i, &j| a[i][i].total_cmp(&a[j][j]));
    (
        std::array::from_fn(|i| a[indices[i]][indices[i]]),
        std::array::from_fn(|i| std::array::from_fn(|j| v[i][indices[j]])),
    )
}
// One-dimensional LOESS interpolation: median-split cells, padded boundaries
// and cubic Hermite interpolation of vertex predictions/derivatives. Algorithm:
// R stats loessf.f ehg124/126/128, control(cell=0.2), span=0.75.
struct LoessSurface {
    vertices: Vec<(f64, f64, f64)>,
}
impl LoessSurface {
    fn new(rows: &[Observation], quality: bool) -> Option<Self> {
        let mut times: Vec<_> = rows.iter().map(|v| v.x).collect();
        times.sort_by(f64::total_cmp);
        let first = *times.first()?;
        let last = *times.last()?;
        if first == last {
            return None;
        }
        let padding = 0.005 * (last - first).max(1e-10 * first.abs().max(last.abs()) + 1e-30);
        let lower = first - padding;
        let upper = last + padding;
        let mut knots = vec![lower, upper];
        let cell = (rows.len() as f64 * 0.75 * 0.2).floor() as usize;
        fn split(times: &[f64], lower: f64, upper: f64, cell: usize, knots: &mut Vec<f64>) {
            if times.len() <= cell || times.is_empty() {
                return;
            }
            let middle = (times.len() - 1) / 2;
            // R searches alternately right and left when median times tie.
            let cut = (0..times.len())
                .filter_map(|i| {
                    let offset = i.div_ceil(2) as isize * if i % 2 == 1 { 1 } else { -1 };
                    middle.checked_add_signed(offset)
                })
                .take_while(|&i| i + 1 < times.len())
                .find(|&i| times[i] != times[i + 1]);
            // With cell=0 R also splits singleton leaves at their observation;
            // all-tied leaves retain the median until it meets a boundary.
            let i = cut.unwrap_or(middle);
            let point = times[i];
            if point <= lower || point >= upper {
                return;
            }
            knots.push(point);
            split(&times[..=i], lower, point, cell, knots);
            split(&times[i + 1..], point, upper, cell, knots);
        }
        split(&times, lower, upper, cell, &mut knots);
        knots.sort_by(f64::total_cmp);
        let vertices = knots
            .into_iter()
            .map(|x| local_quadratic(rows, x, quality).map(|(y, slope)| (x, y, slope)))
            .collect::<Option<Vec<_>>>()?;
        Some(Self { vertices })
    }
    fn predict(&self, x: f64) -> f64 {
        let i = self
            .vertices
            .partition_point(|v| v.0 <= x)
            .saturating_sub(1)
            .min(self.vertices.len() - 2);
        let (a, ya, da) = self.vertices[i];
        let (b, yb, db) = self.vertices[i + 1];
        let h = (x - a) / (b - a);
        (1.0 - h).powi(2) * (1.0 + 2.0 * h) * ya
            + h * h * (3.0 - 2.0 * h) * yb
            + (h * (1.0 - h).powi(2) * da + h * h * (h - 1.0) * db) * (b - a)
    }
}

// Only LOESS populations (<1000 observations) retain these bounded influence
// vectors. Interpolate the value AND derivative weights, just like the fitted
// surface; fitting a fresh polynomial at each prediction would give wrong SEs.
struct LoessUncertainty {
    weights: Vec<Vec<[f64; 2]>>,
    residual_scale: f64,
    critical: f64,
    #[cfg(test)]
    trace: f64,
    #[cfg(test)]
    deltas: [f64; 2],
}
impl LoessUncertainty {
    fn new(surface: &LoessSurface, rows: &[Observation], quality: bool) -> Option<Self> {
        let weights = surface
            .vertices
            .iter()
            .map(|v| local_influence(rows, v.0))
            .collect::<Option<Vec<_>>>()?;
        let mut result = Self {
            weights,
            residual_scale: 0.0,
            critical: 0.0,
            #[cfg(test)]
            trace: 0.0,
            #[cfg(test)]
            deltas: [0.0; 2],
        };
        let trace = rows
            .iter()
            .enumerate()
            .map(|(i, row)| result.influence(surface, row.x, i))
            .sum();
        let deltas = loess_deltas(rows.len(), trace)?;
        let rss: f64 = rows
            .iter()
            .map(|row| {
                let y = if quality { row.q } else { row.length };
                (y - surface.predict(row.x)).powi(2)
            })
            .sum();
        result.residual_scale = (rss / deltas[0]).sqrt();
        result.critical = student_t_975(deltas[0].powi(2) / deltas[1])?;
        #[cfg(test)]
        {
            result.trace = trace;
            result.deltas = deltas;
        }
        result.residual_scale.is_finite().then_some(result)
    }
    fn influence(&self, surface: &LoessSurface, x: f64, observation: usize) -> f64 {
        let i = surface
            .vertices
            .partition_point(|v| v.0 <= x)
            .saturating_sub(1)
            .min(surface.vertices.len() - 2);
        let (a, b) = (surface.vertices[i].0, surface.vertices[i + 1].0);
        let h = (x - a) / (b - a);
        let [ya, da] = self.weights[i][observation];
        let [yb, db] = self.weights[i + 1][observation];
        (1.0 - h).powi(2) * (1.0 + 2.0 * h) * ya
            + h * h * (3.0 - 2.0 * h) * yb
            + (h * (1.0 - h).powi(2) * da + h * h * (h - 1.0) * db) * (b - a)
    }
    fn standard_error(&self, surface: &LoessSurface, x: f64) -> Option<f64> {
        let norm = (0..self.weights[0].len())
            .map(|i| self.influence(surface, x, i).powi(2))
            .sum::<f64>()
            .sqrt();
        let se = self.residual_scale * norm;
        se.is_finite().then_some(se)
    }
}
fn local_influence(rows: &[Observation], x: f64) -> Option<Vec<[f64; 2]>> {
    let mut distances: Vec<_> = rows.iter().map(|v| (v.x - x).powi(2)).collect();
    distances.sort_by(f64::total_cmp);
    let neighbors = (rows.len() as f64 * 0.75).floor() as usize;
    let radius = *distances.get(neighbors.checked_sub(1)?)?;
    if radius <= 0.0 {
        return None;
    }
    let weights: Vec<_> = rows
        .iter()
        .map(|r| {
            let u = ((r.x - x).powi(2) / radius).sqrt();
            if u < 1.0 {
                (1.0 - u.powi(3)).powi(3).sqrt()
            } else {
                0.0
            }
        })
        .collect();
    let mut design: Vec<_> = rows
        .iter()
        .zip(&weights)
        .map(|(r, &w)| [w, w * (r.x - x), w * (r.x - x).powi(2)])
        .collect();
    let norms: [f64; 3] =
        std::array::from_fn(|j| design.iter().map(|r| r[j] * r[j]).sum::<f64>().sqrt());
    for row in &mut design {
        for j in 0..3 {
            row[j] /= norms[j].max(f64::MIN_POSITIVE);
        }
    }
    let vectors = local_svd(&mut design);
    let squares: [f64; 3] = std::array::from_fn(|j| design.iter().map(|r| r[j] * r[j]).sum());
    let cutoff = squares.into_iter().fold(0.0, f64::max) * (100.0 * f64::EPSILON).powi(2);
    if cutoff == 0.0 {
        return None;
    }
    let influence: Vec<_> = design
        .iter()
        .zip(weights)
        .map(|(r, w)| {
            std::array::from_fn(|j| {
                (0..3)
                    .filter(|&k| squares[k] > cutoff)
                    .map(|k| vectors[j][k] * r[k] / squares[k])
                    .sum::<f64>()
                    * w
                    / norms[j].max(f64::MIN_POSITIVE)
            })
        })
        .collect();
    influence
        .iter()
        .flatten()
        .all(|v| v.is_finite())
        .then_some(influence)
}

// Cleveland/Grosse/Shyu's approximate delta calibration (R stats loessf.f,
// ehg141/176), specialized to one predictor, degree 2, tau=3. It is NOT the
// exact hat-matrix residual df: R's default uses this approximation even when
// trace.hat is exact. Hermite table and calibration constants are attributed
// in tests/reference/README.md with the original permission notice.
fn loess_deltas(n: usize, trace: f64) -> Option<[f64; 2]> {
    let n = n as f64;
    let root = (3.0 / n).sqrt();
    let z = (((3.0 / trace).sqrt() - root) / (1.0 - root)).clamp(0.0, 1.0);
    let calibration = [
        (-0.005, -0.090572, 4.4844),
        (0.1204, 0.095807, -0.7978),
        (0.2017, 0.026152, -0.7286),
        (0.2815, -0.031926, -0.4457),
        (0.3705, -0.053718, -0.3495),
        (0.4536, -0.064170, 0.032813),
        (0.5591, -0.058387, 0.1611),
        (0.7132, -0.020636, 0.3350),
        (0.8751, 0.040172, -0.041032),
        (1.005, -0.010856, -0.7736),
    ];
    let correction = LoessSurface {
        vertices: calibration.to_vec(),
    }
    .predict(z)
    .exp();
    let deltas = [
        (0.1611761, 0.3091323, 0.4401023),
        (0.2075670, 0.2822574, 0.2369957),
    ]
    .map(|(a, b, c)| n - trace * (a * z.powf(b) * (1.0 - z).powf(c) * correction).exp());
    deltas
        .iter()
        .all(|d| d.is_finite() && *d > 0.0)
        .then_some(deltas)
}

// Invert the Student-t upper tail through the regularized beta continued
// fraction. Only p=.975 is needed by ggplot2's default LOESS pointwise bands.
fn student_t_975(df: f64) -> Option<f64> {
    if !df.is_finite() || df <= 0.0 {
        return None;
    }
    let tail = |t: f64| {
        let x = df / (df + t * t);
        0.5 * regularized_beta(x, df / 2.0, 0.5)
    };
    let (mut lo, mut hi) = (0.0, 2.0);
    while tail(hi) > 0.025 && hi < 1e100 {
        hi *= 2.0;
    }
    if !tail(hi).is_finite() || tail(hi) > 0.025 {
        return None;
    }
    for _ in 0..100 {
        let mid = (lo + hi) / 2.0;
        if tail(mid) > 0.025 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    Some((lo + hi) / 2.0)
}
fn regularized_beta(x: f64, a: f64, b: f64) -> f64 {
    if x <= 0.0 {
        return 0.0;
    }
    if x >= 1.0 {
        return 1.0;
    }
    if x > (a + 1.0) / (a + b + 2.0) {
        return 1.0 - regularized_beta(1.0 - x, b, a);
    }
    let front =
        (log_gamma(a + b) - log_gamma(a) - log_gamma(b) + a * x.ln() + b * (-x).ln_1p()).exp() / a;
    let floor = |v: f64| {
        if v.abs() < 1e-300 {
            1e-300_f64.copysign(v)
        } else {
            v
        }
    };
    let mut c = 1.0;
    let mut d = 1.0 / floor(1.0 - (a + b) * x / (a + 1.0));
    let mut h = d;
    for m in 1..=300 {
        let m = m as f64;
        for coefficient in [
            m * (b - m) * x / ((a + 2.0 * m - 1.0) * (a + 2.0 * m)),
            -(a + m) * (a + b + m) * x / ((a + 2.0 * m) * (a + 2.0 * m + 1.0)),
        ] {
            d = 1.0 / floor(1.0 + coefficient * d);
            c = floor(1.0 + coefficient / c);
            let ratio = c * d;
            h *= ratio;
        }
        if (c * d - 1.0).abs() < 4.0 * f64::EPSILON {
            break;
        }
    }
    front * h
}
fn log_gamma(x: f64) -> f64 {
    // Lanczos g=7, positive arguments; reflection avoids loss near zero.
    if x < 0.5 {
        return std::f64::consts::PI.ln()
            - (std::f64::consts::PI * x).sin().ln()
            - log_gamma(1.0 - x);
    }
    let z = x - 1.0;
    let coefficients = [
        676.5203681218851,
        -1259.1392167224028,
        771.3234287776531,
        -176.6150291621406,
        12.507343278686905,
        -0.13857109526572012,
        9.984369578019572e-6,
        1.5056327351493116e-7,
    ];
    let sum = 0.9999999999998099
        + coefficients
            .iter()
            .enumerate()
            .map(|(i, c)| c / (z + i as f64 + 1.0))
            .sum::<f64>();
    0.9189385332046727 + (z + 0.5) * (z + 7.5).ln() - (z + 7.5) + sum.ln()
}
fn local_quadratic(rows: &[Observation], x: f64, quality: bool) -> Option<(f64, f64)> {
    let mut distances: Vec<_> = rows.iter().map(|v| (v.x - x).powi(2)).collect();
    distances.sort_by(f64::total_cmp);
    let neighbors = (rows.len() as f64 * 0.75).floor() as usize;
    if neighbors < 2 {
        return None;
    }
    let radius_squared = distances[neighbors.min(rows.len()) - 1];
    if radius_squared <= 0.0 {
        return None;
    }
    let scale = rows
        .iter()
        .map(|v| if quality { v.q.abs() } else { v.length })
        .fold(1.0, f64::max);
    // R equilibrates weighted columns and solves by SVD. Working directly on
    // the <=999-by-3 design also handles rank-deficient local quadratics;
    // normal equations can appear nonsingular after roundoff in these cases.
    let mut design = Vec::new();
    let mut response = Vec::new();
    for row in rows {
        let dx = row.x - x;
        let u = (dx * dx / radius_squared).sqrt();
        if u >= 1.0 {
            continue;
        }
        let w = (1.0 - u.powi(3)).powi(3).sqrt();
        design.push([w, w * dx, w * dx * dx]);
        response.push(w * (if quality { row.q } else { row.length }) / scale);
    }
    if design.len() < 3 {
        design.resize(3, [0.0; 3]);
        response.resize(3, 0.0);
    }
    let coefficients = local_pseudoinverse(&mut design, &mut response)?;
    Some((coefficients[0] * scale, coefficients[1] * scale))
}

fn local_pseudoinverse(design: &mut [[f64; 3]], response: &mut [f64]) -> Option<[f64; K]> {
    let norms: [f64; 3] =
        std::array::from_fn(|j| design.iter().map(|r| r[j] * r[j]).sum::<f64>().sqrt());
    for row in design.iter_mut() {
        for j in 0..3 {
            row[j] /= norms[j].max(f64::MIN_POSITIVE);
        }
    }
    let active: Vec<_> = design
        .iter()
        .zip(response.iter())
        .filter(|(r, _)| r.iter().any(|v| *v != 0.0))
        .collect();
    if let [(r0, y0), (r1, y1)] = active.as_slice() {
        // The small-span edge case has two weighted equations for three
        // coefficients. Solve its row-space minimum-norm problem directly.
        // QR of a row with weight ~1e-24 followed by an O(1) row otherwise
        // loses its response by cancellation, corrupting vertex derivatives.
        let a: f64 = r0.iter().map(|v| v * v).sum();
        let b: f64 = r0.iter().zip(r1.iter()).map(|(a, b)| a * b).sum();
        let c: f64 = r1.iter().map(|v| v * v).sum();
        let remainder = c - b * b / a;
        if a > 0.0 && remainder > c * f64::EPSILON {
            let second = (**y1 - b * **y0 / a) / remainder;
            let first = **y0 / a - b * second / a;
            let mut solution = [0.0; K];
            for j in 0..3 {
                solution[j] = (r0[j] * first + r1[j] * second) / norms[j].max(f64::MIN_POSITIVE);
            }
            if solution.iter().all(|v| v.is_finite()) {
                return Some(solution);
            }
        }
    }
    // Householder QR before the small SVD, as in R's dqrdc/dqrsl path.
    // This preserves tiny weighted responses near singular neighborhoods;
    // applying SVD rotations to the full design loses them by cancellation.
    let mut reduced = [[0.0; 3]; 3];
    for j in 0..3 {
        let norm = design[j..].iter().fold(0.0_f64, |n, r| n.hypot(r[j]));
        if norm > 0.0 {
            let norm = norm.copysign(design[j][j]);
            for row in &mut design[j..] {
                row[j] /= norm;
            }
            design[j][j] += 1.0;
            for k in j + 1..3 {
                let t = -design[j..].iter().map(|r| r[j] * r[k]).sum::<f64>() / design[j][j];
                for row in &mut design[j..] {
                    row[k] += t * row[j];
                }
            }
            let t = -design[j..]
                .iter()
                .zip(&response[j..])
                .map(|(r, y)| r[j] * y)
                .sum::<f64>()
                / design[j][j];
            for (row, y) in design[j..].iter().zip(&mut response[j..]) {
                *y += t * row[j];
            }
            design[j][j] = -norm;
        }
        for i in 0..=j {
            reduced[i][j] = design[i][j];
        }
    }
    let design = &mut reduced;
    let vectors = local_svd(design);
    let sigma: [f64; 3] =
        std::array::from_fn(|j| design.iter().map(|r| r[j] * r[j]).sum::<f64>().sqrt());
    let cutoff = sigma.into_iter().fold(0.0, f64::max) * 100.0 * f64::EPSILON;
    if cutoff == 0.0 {
        return None;
    }
    let mut coefficients = [0.0; K];
    for k in 0..3 {
        if sigma[k] <= cutoff {
            continue;
        }
        let component = design
            .iter()
            .zip(response.iter())
            .map(|(r, y)| r[k] * y)
            .sum::<f64>()
            / sigma[k].powi(2);
        for j in 0..3 {
            coefficients[j] += vectors[j][k] * component / norms[j].max(f64::MIN_POSITIVE);
        }
    }
    coefficients
        .iter()
        .all(|v| v.is_finite())
        .then_some(coefficients)
}

// Three-column one-sided Jacobi SVD; shared by the local solve and its linear
// influence weights. The latter depend only on times, never on the response.
fn local_svd(design: &mut [[f64; 3]]) -> [[f64; 3]; 3] {
    let mut vectors = std::array::from_fn(|i| std::array::from_fn(|j| f64::from(i == j)));
    // One-sided Jacobi SVD of three equilibrated columns. The singular-value
    // cutoff is R loess's 100*epsilon; no ridge or invented observations.
    for _ in 0..50 {
        let mut changed = false;
        for p in 0..3 {
            for q in p + 1..3 {
                let a = design.iter().map(|r| r[p] * r[p]).sum::<f64>();
                let b = design.iter().map(|r| r[q] * r[q]).sum::<f64>();
                let c = design.iter().map(|r| r[p] * r[q]).sum::<f64>();
                if c.abs() <= f64::EPSILON * (a * b).sqrt() {
                    continue;
                }
                let (s, c) = (0.5 * (2.0 * c).atan2(b - a)).sin_cos();
                for row in design.iter_mut().chain(vectors.iter_mut()) {
                    let (a, b) = (row[p], row[q]);
                    row[p] = c * a - s * b;
                    row[q] = s * a + c * b;
                }
                changed = true;
            }
        }
        if !changed {
            break;
        }
    }
    vectors
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn nearly_null_eigenspaces_remain_stable_without_requiring_vector_order_or_signs() {
        let knots = [0.0, 0.7, 1.9, 3.2, 5.0, 8.3, 12.0, 18.0, 27.0, 40.0];
        let basis = Basis::new(
            &Population {
                knots: Some(knots),
                ..Population::default()
            },
            GamBackend::Canonical,
        )
        .unwrap()
        .unwrap();
        let raw: Matrix = serde_json::from_value(basis.audit["raw_penalty"].clone()).unwrap();
        let reference: Matrix =
            serde_json::from_value(basis.audit["shrink_eigenvectors"].clone()).unwrap();
        for scale in [1e-12, 1.0, 1e12] {
            for perturb in [-1.0, 0.0, 1.0] {
                let mut matrix = raw.map(|r| r.map(|v| v * scale));
                let norm = matrix.iter().flatten().fold(0.0_f64, |m, v| m.max(v.abs()));
                matrix[3][4] += perturb * norm * f64::EPSILON;
                matrix[4][3] = matrix[3][4];
                let (values, vectors) = symmetric_eigen(matrix);
                assert!(values[2] > norm * 1e-12);
                assert!(values[0].abs().max(values[1].abs()) < norm * 1e-12);
                // Compare the 2D projector, never individual nearly-null vectors.
                let condition = values[9] / values[2];
                let projector_bound = 200.0 * f64::EPSILON * condition;
                for i in 0..K {
                    for j in 0..K {
                        let actual = vectors[i][0] * vectors[j][0] + vectors[i][1] * vectors[j][1];
                        let expected =
                            reference[i][0] * reference[j][0] + reference[i][1] * reference[j][1];
                        assert!((actual - expected).abs() < projector_bound);
                    }
                }
            }
        }
    }

    #[test]
    fn canonical_penalty_is_continuous_and_reversed_accumulation_preserves_predictions() {
        let mut p = population(1500);
        let baseline = Basis::new(&p, GamBackend::Canonical).unwrap().unwrap();
        let original = p.knots.unwrap();
        for j in 1..K - 1 {
            for direction in [-1_i64, 1] {
                let mut changed = original;
                // All synthetic knots are positive: adjacent positive bit patterns.
                changed[j] = f64::from_bits((changed[j].to_bits() as i64 + direction) as u64);
                p.knots = Some(changed);
                let perturbed = Basis::new(&p, GamBackend::Canonical).unwrap().unwrap();
                for i in 0..K {
                    for k in 0..K {
                        assert!((baseline.penalty[i][k] - perturbed.penalty[i][k]).abs() < 1e-12);
                    }
                }
            }
        }
        // Reverse input order through the actual accumulator, without a second
        // fit engine or fixed fitted-value corrections.
        let data: Vec<_> = (0..1500)
            .map(|i| {
                let x = i as f64 / 1499.0;
                Observation {
                    x,
                    length: 1000.0 + 50.0 * x + 10.0 * (x * 17.0).sin(),
                    q: 9.0 + x,
                }
            })
            .collect();
        let fit = |reverse: bool| {
            let records: Vec<_> = data
                .iter()
                .map(|row| Record {
                    line: 1,
                    is_control: false,
                    num_events_template: None,
                    flow_cell_id: None,
                    run_id: None,
                    channel: 1,
                    mux: None,
                    start_time: row.x * 3600.0,
                    template_duration: None,
                    passed: None,
                    length: row.length.round() as u64,
                    qscore: row.q,
                    end_reason: None,
                })
                .collect();
            let mut tracker = Tracker::default();
            for record in &records {
                tracker.add(record, 7.0).unwrap();
            }
            let mut plan = tracker.prepare(true, GamBackend::Canonical).unwrap();
            if reverse {
                for record in records.iter().rev() {
                    plan.add(record, 7.0);
                }
            } else {
                for record in &records {
                    plan.add(record, 7.0);
                }
            }
            plan.finish().single.remove(0)
        };
        let a = fit(false);
        let b = fit(true);
        assert_eq!(a.points.len(), 80);
        for (a, b) in a.points.iter().zip(b.points) {
            assert!((a.value - b.value).abs() <= 1e-6 + 1e-6 * a.value.abs());
        }
    }

    #[test]
    fn reml_derivatives_and_descent_directions_cover_scaled_and_nearly_singular_cases() {
        let (mut gradient_error, mut hessian_error) = (0.0_f64, 0.0_f64);
        for scale in [0.001, 1.0, 1000.0] {
            let reml = GaussianReml {
                xx: std::array::from_fn(|i| {
                    std::array::from_fn(|j| if i == j { 100.0 + i as f64 } else { 5.0 })
                }),
                penalty: std::array::from_fn(|i| {
                    std::array::from_fn(|j| scale * if i == j { 1.0 + i as f64 } else { 0.05 })
                }),
                rhs: std::array::from_fn(|i| 3.0 + i as f64),
                yy: 500.0,
                n: 1500.0,
                scale: 100.0,
            };
            for parameters in [[-3.0, -2.0], [0.0, 1.0], [3.0, 2.0]] {
                let p = reml.evaluate(parameters).unwrap();
                for i in 0..2 {
                    let mut left = parameters;
                    let mut right = parameters;
                    left[i] -= 1e-4;
                    right[i] += 1e-4;
                    let a = reml.evaluate(left).unwrap();
                    let b = reml.evaluate(right).unwrap();
                    gradient_error = gradient_error.max(
                        ((b.score - a.score) / 2e-4 - p.gradient[i]).abs()
                            / (1.0 + p.gradient[i].abs()),
                    );
                    assert!(
                        ((b.score - a.score) / 2e-4 - p.gradient[i]).abs()
                            < 1e-5 * (1.0 + p.gradient[i].abs())
                    );
                    for j in 0..2 {
                        hessian_error = hessian_error.max(
                            ((b.gradient[j] - a.gradient[j]) / 2e-4 - p.hessian[j][i]).abs()
                                / (1.0 + p.hessian[j][i].abs()),
                        );
                        assert!(
                            ((b.gradient[j] - a.gradient[j]) / 2e-4 - p.hessian[j][i]).abs()
                                < 1e-5 * (1.0 + p.hessian[j][i].abs())
                        );
                    }
                }
            }
            let (_, optimum, iterations) = reml.optimize().unwrap();
            assert!(iterations <= 200);
            assert!(optimum.score <= reml.evaluate([0.0, 0.0]).unwrap().score);
        }
        for h in [
            [[2.0, 0.3], [0.3, 3.0]],
            [[-1.0, 0.5], [0.5, 2.0]],
            [[1e-15, 0.0], [0.0, 1.0]],
        ] {
            let g = [5.0, -2.0];
            let (step, _) = newton_step(g, h, [true; 2]);
            assert!(step.iter().all(|x| x.is_finite()));
            assert!(g[0] * step[0] + g[1] * step[1] < 0.0);
        }
        eprintln!(
            "REML finite-difference maximum errors / (1+|analytic|): gradient={gradient_error:e}, Hessian={hessian_error:e}"
        );
    }
    #[test]
    fn actual_r_loess_uncertainty_including_sparse_and_degenerate_cases() {
        let golden: serde_json::Value =
            serde_json::from_str(include_str!("../tests/reference/loess-golden.json")).unwrap();
        let mut compared = 0;
        for case in golden["cases"].as_array().unwrap() {
            let mut reader =
                crate::input::SummaryReader::new(case["input"].as_str().unwrap().as_bytes())
                    .unwrap();
            let mut tracker = Tracker::default();
            while let Some(r) = reader.next_record().unwrap() {
                tracker.add(&r, 7.0).unwrap();
            }
            let plan = tracker.prepare(false, GamBackend::Canonical).unwrap();
            for expected in case["fits"].as_array().unwrap() {
                let d = plan
                    .datasets
                    .iter()
                    .find(|d| {
                        !d.single
                            && d.quality == expected["quality"].as_bool().unwrap()
                            && d.population.starts_with("qscore")
                                == expected["selected"].as_bool().unwrap()
                    })
                    .unwrap();
                let actual = d.fit(false);
                let reference = &expected["reference"];
                if reference.is_null() {
                    assert!(
                        actual.points.is_empty(),
                        "{} {}",
                        case["name"],
                        expected["error"]
                    );
                    continue;
                }
                let surface = LoessSurface::new(&d.tracker.small, d.quality).unwrap();
                let uncertainty = LoessUncertainty::new(&surface, &d.tracker.small, d.quality);
                if let Some(u) = uncertainty {
                    for (field, value) in [
                        ("trace_hat", u.trace),
                        ("one_delta", u.deltas[0]),
                        ("two_delta", u.deltas[1]),
                        ("residual_scale", u.residual_scale),
                        ("df", u.deltas[0].powi(2) / u.deltas[1]),
                        ("critical_value", u.critical),
                    ] {
                        let r = reference[field].as_f64().unwrap();
                        assert!(
                            (value - r).abs() <= 1e-6 + 1e-6 * r.abs(),
                            "{} {}: {value} != {r}",
                            case["name"],
                            field
                        );
                    }
                }
                let points = reference["points"].as_array().unwrap();
                assert_eq!(actual.points.len(), points.len(), "{}", case["name"]);
                for (p, r) in actual.points.iter().zip(points) {
                    for (field, value) in [
                        ("y", Some(p.value)),
                        ("se", p.standard_error),
                        ("ymin", p.lower),
                        ("ymax", p.upper),
                    ] {
                        if let Some(rv) = r[field].as_f64() {
                            let v =
                                value.unwrap_or_else(|| panic!("{} {field} missing", case["name"]));
                            assert!(
                                (v - rv).abs() <= 1e-6 + 1e-6 * rv.abs(),
                                "{} {field} at {}: {v} != {rv}",
                                case["name"],
                                p.hours
                            );
                            compared += 1;
                        } else {
                            assert!(
                                value.is_none(),
                                "{} {field}: fabricated finite interval",
                                case["name"]
                            );
                        }
                    }
                }
            }
        }
        eprintln!("Actual R LOESS fitted/uncertainty values compared: {compared}");
    }
    #[test]
    fn student_t_critical_values_and_invalid_degrees_of_freedom() {
        // Actual R 4.4.1 qt(.975, df), independent of local-regression code.
        for (df, r) in [
            (1.0, 12.706204736432095),
            (2.0, 4.302652729696142),
            (10.0, 2.228138851986274),
            (100.0, 1.983971518449634),
        ] {
            assert!((student_t_975(df).unwrap() - r).abs() < 1e-9);
        }
        for df in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            assert!(student_t_975(df).is_none());
        }
    }
    #[test]
    fn actual_r_synthetic_loess_and_gam_predictions() {
        use crate::input::SummaryReader;
        let golden: serde_json::Value =
            serde_json::from_str(include_str!("../tests/reference/trends-golden.json")).unwrap();
        let (mut compared, mut maximum_error) = (0, 0.0_f64);
        for case in golden["cases"].as_array().unwrap() {
            let input = case["input"].as_str().unwrap().as_bytes();
            let mut tracker = Tracker::default();
            let mut reader = SummaryReader::new(input).unwrap();
            while let Some(record) = reader.next_record().unwrap() {
                tracker.add(&record, 7.0).unwrap();
            }
            let mut plan = tracker.prepare(false, GamBackend::Canonical).unwrap();
            let mut reader = SummaryReader::new(input).unwrap();
            while let Some(record) = reader.next_record().unwrap() {
                plan.add(&record, 7.0);
            }
            let trends = plan.finish();
            for reference in case["fits"].as_array().unwrap() {
                let curve = trends
                    .single
                    .iter()
                    .find(|c| {
                        (c.metric == "qscore") == reference["quality"].as_bool().unwrap()
                            && c.population.starts_with("qscore")
                                == reference["selected"].as_bool().unwrap()
                    })
                    .unwrap();
                let points = reference["points"].as_array().unwrap();
                assert_eq!(
                    curve.points.len(),
                    points.len(),
                    "{} {:?}",
                    case["name"],
                    curve
                );
                for (actual, expected) in curve.points.iter().zip(points) {
                    assert!((actual.hours - expected[0].as_f64().unwrap()).abs() < 1e-10);
                    if let Some(y) = expected[1].as_f64() {
                        compared += 1;
                        maximum_error = maximum_error.max((actual.value - y).abs());
                        assert!(
                            (actual.value - y).abs() <= 1e-6 + 1e-6 * y.abs(),
                            "{} {} {} at {}: {} != {}",
                            case["name"],
                            curve.population,
                            curve.metric,
                            actual.hours,
                            actual.value,
                            y
                        );
                    }
                    if expected.as_array().unwrap().len() == 5 {
                        for (value, reference) in
                            [actual.standard_error, actual.lower, actual.upper]
                                .iter()
                                .zip(&expected.as_array().unwrap()[2..])
                        {
                            let r = reference.as_f64().unwrap();
                            assert!((value.unwrap() - r).abs() <= 1e-6 + r.abs() * 1e-6);
                        }
                    }
                }
            }
        }
        eprintln!(
            "Actual R fitted values compared: {compared}; max absolute error: {maximum_error:e}"
        );
    }
    #[test]
    fn actual_r_promethion_gam_endpoint_basis_and_uncertainty_regression() {
        let golden: serde_json::Value =
            serde_json::from_str(include_str!("../tests/reference/gam-golden.json")).unwrap();
        for case in golden["cases"].as_array().unwrap() {
            let knots: [f64; K] = serde_json::from_value(case["knots"].clone()).unwrap();
            let population = Population {
                count: case["n"].as_u64().unwrap(),
                min: knots[0],
                max: knots[K - 1],
                knots: Some(knots),
                ..Population::default()
            };
            let selected = case["selected"].as_bool().unwrap();
            let quality = case["quality"].as_bool().unwrap();
            let mut dataset = Dataset::new(
                if selected {
                    "qscore_selected_summary_records"
                } else {
                    "all_summary_records"
                },
                population,
                quality,
                quality && !selected,
                GamBackend::Canonical,
            )
            .unwrap();
            dataset.n = case["n"].as_u64().unwrap();
            dataset.scale = case["scale"].as_f64().unwrap();
            dataset.offset = case["offset"].as_f64().unwrap();
            dataset.xx = serde_json::from_value(case["xx"].clone()).unwrap();
            dataset.rhs = serde_json::from_value(case["rhs"].clone()).unwrap();
            dataset.yy = case["yy"].as_f64().unwrap();
            let basis = dataset.basis.as_ref().unwrap();
            for (field, actual) in [
                ("second", basis.second),
                ("normalized_shrink_penalty", basis.penalty),
            ] {
                let reference: Matrix = serde_json::from_value(case[field].clone()).unwrap();
                for (a, r) in actual.iter().flatten().zip(reference.iter().flatten()) {
                    assert!(
                        (a - r).abs() <= 1e-12 + 1e-10 * r.abs(),
                        "{field}: {a} != {r}"
                    );
                }
            }
            let curve = dataset.fit(true);
            let reference = case["points"].as_array().unwrap();
            assert_eq!(curve.points.len(), 80);
            for (point, row) in curve.points.iter().zip(reference) {
                assert!((point.hours - row[0].as_f64().unwrap()).abs() < 1e-10);
                for (actual, expected) in [
                    Some(point.value),
                    point.standard_error,
                    point.lower,
                    point.upper,
                ]
                .iter()
                .zip(&row.as_array().unwrap()[1..])
                {
                    let (a, r) = (actual.unwrap(), expected.as_f64().unwrap());
                    assert!(
                        (a - r).abs() <= 1e-6 + 1e-6 * r.abs(),
                        "quality={quality}, selected={selected}, time={}: {a} != {r}",
                        point.hours
                    );
                }
            }
            if selected && !quality {
                // Previously 11961.667995 bp versus actual R 11750.650904 bp.
                let reference = 11750.65090436984_f64;
                assert!((curve.points[79].value - reference).abs() <= 1e-6 + 1e-6 * reference);
            }
        }
    }
    #[test]
    fn canonical_null_space_matches_controlled_r_without_hiding_original_difference() {
        let golden: serde_json::Value =
            serde_json::from_str(include_str!("../tests/reference/gam-canonical-golden.json"))
                .unwrap();
        for case in golden["cases"].as_array().unwrap() {
            let knots: [f64; K] = serde_json::from_value(case["knots"].clone()).unwrap();
            let population = Population {
                count: case["n"].as_u64().unwrap(),
                min: knots[0],
                max: knots[K - 1],
                knots: Some(knots),
                ..Population::default()
            };
            let quality = case["quality"].as_bool().unwrap();
            let mut d = Dataset::new(
                "qscore_selected_summary_records",
                population,
                quality,
                false,
                GamBackend::Canonical,
            )
            .unwrap();
            d.n = case["n"].as_u64().unwrap();
            d.scale = case["scale"].as_f64().unwrap();
            d.offset = case["offset"].as_f64().unwrap();
            d.yy = case["yy"].as_f64().unwrap();
            d.xx = serde_json::from_value(case["xx"].clone()).unwrap();
            d.rhs = serde_json::from_value(case["rhs"].clone()).unwrap();
            let fit = d.gam().unwrap();
            for (field, actual) in [
                ("log_lambda", fit.audit["log_lambda"].as_f64().unwrap()),
                ("reml", fit.audit["reml"].as_f64().unwrap()),
                ("edf", fit.audit["edf"].as_f64().unwrap()),
                ("variance", fit.audit["residual_variance"].as_f64().unwrap()),
            ] {
                let expected = case[field].as_f64().unwrap();
                assert!(
                    (actual - expected).abs() <= 1e-6 + 1e-6 * expected.abs(),
                    "{field}: {actual} != {expected}"
                );
            }
            let curve = d.fit(true);
            for (point, reference) in curve.points.iter().zip(case["points"].as_array().unwrap()) {
                for (value, r) in [
                    Some(point.value),
                    point.standard_error,
                    point.lower,
                    point.upper,
                ]
                .into_iter()
                .zip(&reference.as_array().unwrap()[1..])
                {
                    let r = r.as_f64().unwrap();
                    assert!((value.unwrap() - r).abs() <= 1e-6 + 1e-6 * r.abs());
                }
            }
            // A controlled convention is not a replacement reference target.
            let original = case["original_endpoint"].as_f64().unwrap();
            let native = curve.points.last().unwrap().value;
            assert!((native - original).abs() > if quality { 1e-4 } else { 1.0 });
        }
    }
    #[test]
    fn gaussian_reml_gradient_and_hessian_match_finite_differences() {
        let xx = std::array::from_fn(|i| {
            std::array::from_fn(|j| if i == j { 100.0 + i as f64 } else { 5.0 })
        });
        let penalty = std::array::from_fn(|i| {
            std::array::from_fn(|j| if i == j { 1.0 + i as f64 } else { 0.05 })
        });
        let reml = GaussianReml {
            xx,
            penalty,
            rhs: std::array::from_fn(|i| 3.0 + i as f64),
            yy: 500.0,
            n: 1500.0,
            scale: 100.0,
        };
        let parameters = [2.0, -1.0];
        let point = reml.evaluate(parameters).unwrap();
        let step = 1e-4;
        for i in 0..2 {
            let mut left = parameters;
            let mut right = parameters;
            left[i] -= step;
            right[i] += step;
            let a = reml.evaluate(left).unwrap();
            let b = reml.evaluate(right).unwrap();
            assert!(((b.score - a.score) / (2.0 * step) - point.gradient[i]).abs() < 1e-5);
            for j in 0..2 {
                assert!(
                    ((b.gradient[j] - a.gradient[j]) / (2.0 * step) - point.hessian[j][i]).abs()
                        < 1e-5
                );
            }
        }
    }
    fn population(n: usize) -> Population {
        let mut p = Population::default();
        let mut times = crate::trend_knots::Times::default();
        for i in 0..n {
            let x = i as f64 / (n - 1).max(1) as f64;
            times.add(x, 7).unwrap();
            p.add(Observation {
                x,
                length: 100.0 + 50.0 * x * x,
                q: 8.0 + 2.0 * x,
            });
        }
        p.knots = times.finish().unwrap()[0];
        p
    }
    #[test]
    fn direct_loess_reproduces_quadratics_including_boundaries() {
        let p = population(99);
        for x in [0.0, 0.01, 0.3, 0.9, 1.0] {
            assert!(
                (local_quadratic(&p.small, x, false).unwrap().0 - (100.0 + 50.0 * x * x)).abs()
                    < 1e-9
            );
        }
    }
    #[test]
    fn interpolated_loess_preserves_quadratics_and_handles_tied_times() {
        let mut p = population(99);
        let fit = LoessSurface::new(&p.small, false).unwrap();
        for i in 0..80 {
            let x = i as f64 / 79.0;
            assert!((fit.predict(x) - (100.0 + 50.0 * x * x)).abs() < 1e-8);
        }
        // Replicating observations must preserve predictions, not create
        // zero-width cells at repeated median times.
        let originals = p.small.clone();
        for v in originals {
            p.small.push(v);
        }
        let tied = LoessSurface::new(&p.small, false).unwrap();
        assert!(tied.vertices.windows(2).all(|p| p[0].0 < p[1].0));
        for i in 0..80 {
            let x = i as f64 / 79.0;
            assert!((tied.predict(x) - (100.0 + 50.0 * x * x)).abs() < 1e-8);
        }
    }
    #[test]
    fn natural_basis_interpolates_knots_and_partitions_unity() {
        let p = population(100);
        let b = Basis::new(&p, GamBackend::Canonical).unwrap().unwrap();
        for (j, &x) in b.knots.iter().enumerate() {
            let values = b.evaluate(x);
            for (i, v) in values.iter().enumerate() {
                assert!((v - if i == j { 1.0 } else { 0.0 }).abs() < 1e-10);
            }
        }
        for i in 0..100 {
            assert!((b.evaluate(i as f64 / 99.0).iter().sum::<f64>() - 1.0).abs() < 1e-10);
        }
    }
    #[test]
    fn gam_uses_all_raw_observations_and_preserves_constant_intercept() {
        let mut p = population(1500);
        for row in &mut p.small {
            row.length = 42.0;
        }
        let mut d = Dataset::new(
            "all_summary_records",
            p,
            false,
            false,
            GamBackend::Canonical,
        )
        .unwrap();
        for i in 0..1500 {
            let b = d.basis.as_ref().unwrap().evaluate(i as f64 / 1499.0);
            let y = (42.0 - d.offset) / d.scale;
            d.n += 1;
            d.yy += y * y;
            for j in 0..K {
                d.rhs[j] += b[j] * y;
                for k in 0..K {
                    d.xx[j][k] += b[j] * b[k];
                }
            }
        }
        let curve = d.fit(true);
        assert_eq!(curve.points.len(), 80);
        assert!(curve.points.iter().all(|p| (p.value - 42.0).abs() < 1e-7));
        assert!(curve.confidence_interval.is_some());
        assert!(
            curve
                .points
                .iter()
                .all(|p| p.standard_error.unwrap() < 1e-6)
        );
    }
    #[test]
    fn gam_is_stable_under_large_response_offsets() {
        let fit = |offset: f64| {
            let mut pop = Population::default();
            let mut times = crate::trend_knots::Times::default();
            for i in 0..1200 {
                let x = i as f64 / 1199.0;
                times.add(x, 7).unwrap();
                pop.add(Observation {
                    x,
                    length: 100.0,
                    q: offset + 8.0 + 2.0 * x,
                });
            }
            pop.knots = times.finish().unwrap()[0];
            let mut d = Dataset::new(
                "all_summary_records",
                pop,
                true,
                false,
                GamBackend::Canonical,
            )
            .unwrap();
            for i in 0..1200 {
                let x = i as f64 / 1199.0;
                let b = d.basis.as_ref().unwrap().evaluate(x);
                let y = (offset + 8.0 + 2.0 * x - d.offset) / d.scale;
                d.n += 1;
                d.yy += y * y;
                for j in 0..K {
                    d.rhs[j] += b[j] * y;
                    for k in 0..K {
                        d.xx[j][k] += b[j] * b[k];
                    }
                }
            }
            d.fit(true)
        };
        let a = fit(0.0);
        let b = fit(1e6);
        assert_eq!(a.points.len(), 80);
        assert_eq!(b.points.len(), 80);
        for (a, b) in a.points.iter().zip(&b.points) {
            assert!((b.value - a.value - 1e6).abs() < 1e-7);
        }
    }
    #[test]
    fn unique_time_storage_is_bounded_and_method_switch_is_global() {
        let p = population(20_000);
        assert!(p.knots.is_some());
        assert!(p.small.is_empty());
        let tracker = Tracker {
            all: population(99),
            positive_q: population(99),
            selected: population(60),
            times: crate::trend_knots::Times::default(),
        };
        let plan = tracker.prepare(true, GamBackend::Canonical).unwrap();
        assert!(!plan.single_gam);
        assert!(plan.combined_gam);
        let result = plan.finish();
        assert!(result.single.iter().all(|c| c.method.starts_with("loess")));
        assert!(result.combined.iter().all(|c| c.method.contains("REML")));
    }
}
