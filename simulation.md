---
title: "Simulation Studies"
header-includes:
  - \usepackage{amsmath}
  - \usepackage{amssymb}
  - \usepackage{mathtools}
  - \usepackage{enumitem}
  - \setlist{nosep}
---

# 3. Simulation Studies

This section evaluates whether the two-stage workflow recovers recurring active periods and selects macro-horizon and micro-window pairs that are stable, interpretable, and useful for forecasting. The simulations are designed to test components of the Section 2 methodology rather than to assume that the Fano criterion or a selected model family identifies the true point-process mechanism.

Three questions are addressed. First, does the active-window screen distinguish repeated operational activity from deterministic overnight inactivity? Second, do the rolling horizon and window-selection rules avoid both under-powered short histories and non-stationary long histories? Third, do out-of-sample predictions remain calibrated under stationary, drifting, and sparse generating processes?

The simulation study does not assume that the GPy Poisson-Laplace count GP is a generative count-likelihood model. It uses controlled count-generating processes to assess the package's implemented selection and reporting behavior. The GP is subsequently evaluated only through the Monte Carlo predictive procedure in Section 2.4.1. Acceptance by a chi-square Fano interval or by the model-validation gates is therefore a designational result, not evidence of Poisson homogeneity, independent increments, or a gamma-mixture mechanism.

## 3.1 Synthetic data-generating processes

### 3.1.1 Common discretization and active period

All synthetic datasets are represented on a regular base-resolution grid $\Delta$, normally one hour. For simulation replicate $s$, day $d$, and active-window slot $j=0,\ldots,K_A-1$, define a known true base-resolution mean

$$
\mu^{(s)}_{d,j}=\lambda^{(s)}_{d,j}\Delta,
$$

where $\lambda^{(s)}_{d,j}$ is an arrival intensity on $A=[a_0,a_1)$ and $\mu^{(s)}_{d,j}=0$ outside $A$. Counts outside the active period are fixed at zero; they are not drawn from a hurdle or overdispersed off-hour process. This formulation makes the true recurring active period explicit and isolates the distinction between deterministic operational inactivity and stochastic count zeros within the active period.

Counts are generated using one of the following conditional distributions:

$$
C^{(s)}_{d,j}\sim \operatorname{Poisson}(\mu^{(s)}_{d,j}),
$$

for the equidispersed regime, or

$$
C^{(s)}_{d,j}\sim \operatorname{NB}\left(r,\frac{r}{r+\mu^{(s)}_{d,j}}\right),
$$

for a specified overdispersed regime. The NB parameterization has mean $\mu^{(s)}_{d,j}$ and variance $\mu^{(s)}_{d,j}+\mu^{(s),2}_{d,j}/r$. In a simulation, $r$ is a known parameter even though $\alpha=1/r$ is the operational dispersion parameter estimated from residuals.

A micro-window count for width $W=q\Delta$ is

$$
Y^{(s)}_{d,k}=\sum_{j=kq}^{(k+1)q-1}C^{(s)}_{d,j},
$$

provided $q$ divides $K_A$. Candidate widths include both too-wide windows that may erase shape and sufficiently narrow windows that preserve multimodal peaks.

Every design has a fixed random seed. The simulation reports $S$ replicate streams, with $S$ chosen from the Monte Carlo uncertainty of the study metric rather than presented as a single representative realization. Recommended reporting is $S=500$ for boundary screening and $S=200$ or more for rolling-model validation, subject to available computation.

### 3.1.2 Stationary multimodal regime

The stationary regime is a fixed active-period intensity with two or more within-day modes. Let $x_j=(j+1/2)/K_A$ denote the normalized midpoint of slot $j$. A base example is

$$
\lambda_j
=
\lambda_0
+
\lambda_1
\exp\left\{-\frac{(x_j-m_1)^2}{2v_1^2}\right\}
+
\lambda_2
\exp\left\{-\frac{(x_j-m_2)^2}{2v_2^2}\right\},
$$

where $m_1$ and $m_2$ define morning and evening peaks and $v_1,v_2$ control their width. Scaling should maintain moderate count means, for example $5\leq E(Y_{d,k})\leq50$ for every active micro-window. The intensity and all active-boundary parameters remain constant across dates.

This scenario has two variants:

1. independent Poisson counts in every base slot; and
2. NB counts with known $\alpha>0$ and the same mean intensity.

The Poisson variant supplies a benchmark in which raw and residual equidispersion are compatible with the first-difference modeling assumptions. It does not imply that the GP or Fano screen is perfect. The NB variant tests whether positive residual dispersion is retained and whether the finite-sample variance report remains stable.

### 3.1.3 Step and gradual regime drift

The drifting regime retains the same multimodal shape but changes its daily level. In the step-drift variant,

$$
\mu^{(s)}_{d,j}=u_d\lambda_j,
\qquad
u_d=
\begin{cases}
1, & d<d_0,\\
\rho, & d\ge d_0,
\end{cases}
$$

where $\rho>1$ denotes a sustained increase or $0<\rho<1$ denotes a sustained decrease.

In the gradual-drift variant,

$$
\mu^{(s)}_{d,j}=\lambda_j\exp\{\gamma(d-d_c)\},
$$

or, for a bounded slow drift,

$$
\mu^{(s)}_{d,j}=\lambda_j\left\{1+\gamma(d-d_c)/(D-1)\right\},
$$

with $d_c$ the central date and $\gamma$ selected to keep the active counts within the moderate-count range. Both formulations introduce between-day variance $\operatorname{Var}_d(\mu_d)$ and increasingly inflate the pooled Fano factor as the horizon expands across regimes.

This design tests the central trade-off in Section 2.2.2. Short horizons provide fewer pooled observations and weaker Fano power, while long horizons mix different levels and may be rejected even when each local block is approximately equidispersed. Candidate horizons should include values below, near, and above the true local-stationarity interval.

### 3.1.4 Sparse and zero-heavy regime

The sparse regime preserves an informed candidate active period but places low or zero means inside many active slots. Let

$$
\lambda_j=\lambda_0 v_j,
\qquad
0<v_j\leq1,
$$

and scale $\lambda_0$ so that the overall active-period mean is below the Section 2.2.1 suitability threshold in a pre-specified fraction of replicates. Active slots are also allowed to be zero on a specified proportion of days.

A zero-heavy regime may be generated as

$$
C_{d,j}\sim
\begin{cases}
0,& U_{d,j}<\pi_{d,j},\\
\operatorname{Poisson}(\mu_{d,j}/(1-\pi_{d,j})),& U_{d,j}\geq\pi_{d,j},
\end{cases}
$$

but for the routing experiment it is useful to distinguish latent stochastic zeros from deterministic inactive hours. Only the former are counted as a genuinely hurdle-like or zero-inflated process; deterministic zeros outside $A$ are excluded from $C_{d,j}$ before screening.

The sparse scenario has two expected outcomes. Some replicates should fail the active-period suitability gates and be referred to hurdle or zero-inflated methods. Replicates in which a recurring window remains detectible should retain rejection or no-reliable-pair outcomes in the method audit rather than being silently converted to a Poisson or NB result.

## 3.2 Stage-1 boundary recovery and gate calibration

### 3.2.1 Active-window estimation

For each replicate, the active-window screen is applied with complete calendar days only. The proposed interval is compared with the known $A_0=[a_0,a_1)$ using:

$$
\operatorname{Overlap}(\widehat A,A_0)
=
\frac{|\widehat A\cap A_0|}{|\widehat A\cup A_0|},
$$

$$
\operatorname{StartError}=|\widehat a_0-a_0|,
\qquad
\operatorname{EndError}=|\widehat a_1-a_1|,
$$

and a boundary-exact recovery indicator $I\{\widehat A=A_0\}$.

If $A_0$ is fixed and the screen proposes no qualifying run, the replicate is recorded as a no-qualifying-window result. It must not be counted as a false start or false end estimate unless the study separately distinguishes failed screening from boundary displacement.

### 3.2.2 Outside activity and suitability audit

Each replicate reports the true and estimated outside-window event counts. The outside-window false-inclusion fraction is

$$
\mathrm{FI}
=
\frac{\sum_{j\notin \widehat A}\sum_dC_{d,j}}
     {\sum_{j}\sum_dC_{d,j}},
$$

and the false-exclusion fraction is

$$
\mathrm{FE}
=
\frac{\sum_{j\in A_0\setminus\widehat A}\sum_dC_{d,j}}
     {\sum_{j\in A_0}\sum_dC_{d,j}}.
$$

The resulting audit should also report $z_{\widehat A}$, $\bar C_{\widehat A}$, $D$, and the complete-day count.

For the event-rate gate,

$$
\bar C_{H,r}\geq\bar C_{\min},
\qquad
z_{H,r}\leq z_{\max},
$$

the study estimates Type I and Type II routing errors by comparing the method decision with the generating regime. A Type I event is a fit-rejected suitable process that was incorrectly routed outside the count-model workflow. A Type II event is a sparse or zero-heavy process that passed the suitability gate and was subsequently misclassified as model-valid.

### 3.2.3 Gate sensitivity

The simulation repeats the screening analysis over prespecified values of $\pi_{\min}^{+}$, $z_{A,\max}$, $\bar C_{\min}$, and $z_{\max}$. Defaults in Section 2 remain the primary benchmark: $\pi_{\min}^{+}=0.80$, $z_{A,\max}=0.10$, $\bar C_{\min}=5$, $z_{\max}=0.10$, and $n_{\min}=30$. Sensitivity plots show overlap and false-inclusion/exclusion fractions against these thresholds.

The sparse design should be analyzed separately from the parameter sweep. Gate calibration in a sparse process has no unique optimum because the study is choosing the cost of false model entry relative to the cost of route-to-hurdle misclassification.

## 3.3 Stage-2 horizon and window selection

### 3.3.1 Candidate grids and truthful outcomes

For each rolling origin $b_r$, the study supplies

$$
\mathcal H=\{2,7,14,28,60\}\quad\text{days},
\qquad
\mathcal W=\{1,2,4,6,8\}\quad\text{base intervals},
$$

unless a smaller or larger grid is the subject of a sensitivity comparison. The candidate grid must be identical across replicates and must include at least one known stationary block in the drifting designs.

The true stationarity horizon is defined locally. In the stationary regime, every complete horizon is a stationarity-valid block. In the step-drift regime, candidate horizons ending on either side of $d_0$ define the pre-change and post-change regions. In the gradual-drift regime, stationarity is operationally defined by a maximum allowable change in daily level over $H$ days.

This definition is needed because no simulation can observe a unique $H^*$ when drift is gradual and acceptable change is not specified. The true local horizon is therefore reported as an interval or tolerance-based quantity, not a single unexplained oracle.

### 3.3.2 Fano coverage and selection accuracy

For candidate $(H,W)$, the simulation calculates

$$
F_{H,W}=S^2_{H,W}/\bar Y_{H,W},
$$

and

$$
\mathcal I_F(c,n)=\left[L_F(c,n-1),U_F(c,n-1)\right].
$$

For each replicate and candidate pair, the study records whether the pair is:

1. rejected at boundary or suitability gates;
2. eligible for coverage but Fano rejected;
3. equidispersed before GP fitting;
4. Poisson after residual validation;
5. negative binomial after residual overdispersion and variance gates; or
6. underdispersed or assigned `no_reliable_pair` for the increment.

The Fano acceptance probability is

$$
A_{H,W}=\frac1S\sum_{s=1}^{S}I\{F_{H,W}^{(s)}\in\mathcal I_F(c,n^{(s)})\}.
$$

It is reported with Monte Carlo binomial confidence intervals. Coverage is evaluated separately for the raw Fano stage and the post-GP residual-Pearson stage, because an accepted raw Fano interval does not guarantee residual equidispersion.

Selection accuracy is summarized by:

$$
\operatorname{Bias}_H=\operatorname{mean}(\widehat H-H^*),
\qquad
\operatorname{MAE}_H=\operatorname{mean}|\widehat H-H^*|,
$$

and, for $W$,

$$
\operatorname{ExactMatch}_W=
\frac1S\sum_{s=1}^{S}I\{\widehat W^{(s)}=W^*\}.
$$

For the rolling objective, $W^*$ is the narrowest model-valid width and $H^*$ is the configured tie-break among horizons supporting that width. The study does not rank all candidates by closeness of $F$ to one. It records how many increments recover a known stable pair and how many are returned as `no_reliable_pair`.

### 3.3.3 Estimation variance and regime-mixing inflation

The simulations assess $H$ selection by comparing the selected block mean and variance with a stationary reference block. For selected horizon $\widehat H$, define

$$
\widehat F_{\widehat H,W}
=
S^2_{\widehat H,W}/\bar Y_{\widehat H,W},
$$

and compare it to $F$ for a single true stationary block. Regime mixing is considered present when the selected block spans a known level change and the Fano factor exceeds the upper acceptance bound more often than in the stationary benchmark.

Short-horizon under-power is measured using the fraction of candidates rejected despite membership in a stationary block. The observed rejection fraction is decomposed into boundary, coverage, suitability, GP validation, residual dispersion, and variance-fit categories. This decomposition prevents $\chi^2$ sample size behavior from being conflated with model-fitting failure.

The same study reports:

* probability that $\widehat H$ includes both sides of a step change;
* mean selected $H$ conditional on stationarity-valid and regime-mixed blocks;
* probability that `no_reliable_pair` occurs despite a known valid stationary block;
* fraction of NB or quasi-Poisson classifications produced by overdispersed residuals;
* proportion of NB candidates whose tail correction remains stable across bootstrap replicates.

A small $H$ can be preferable for reducing regime mixing but may fail held-out validation. A large $H$ can improve GP training but may mix levels and create overdispersion. The target is not an unconditional minimum or maximum horizon; it is the frequency with which the method returns the prespecified narrowest valid window and shorter supported horizon under the study's stationarity and drift rules.

## 3.4 Out-of-sample simulation validation

### 3.4.1 Prequential evaluation

For every increment, the next complete day is held out and used only to evaluate predictive calibration. The origin advances by $s_R$ and the method re-estimates $H$, $W$, the Markov order, GP hyperparameters, and variance designation. The previous increment's parameters are not carried as authority.

Predictions are placed on a common base-resolution grid. This step prevents micro-window widths of differing length from producing incommensurate scores. If a selected $W$ differs across origins, each prediction is redistributed or recombined without changing the active-period boundaries or the held-out true counts.

### 3.4.2 Predictive distribution construction

At held-out base or selected-window position $i$, the GPy Poisson-Laplace posterior supplies the count-scale latent mean $
\hat f_i$ and latent variance $
\hat\sigma_{f,i}^{2}$. For $M$ Monte Carlo draws,

$$
f_i^{(m)}\sim\mathcal N(\hat f_i,\hat\sigma_{f,i}^{2}),
\qquad
\mu_i^{(m)}=\exp(f_i^{(m)}),
$$

and

$$
Y_i^{(m)}\sim\operatorname{Poisson}(\mu_i^{(m)})
$$

or

$$
Y_i^{(m)}\sim\operatorname{NB}(\mu_i^{(m)},\hat r)
$$

according to the selected branch. The Monte Carlo empirical CDF defines $F_Y$, and the empirical probability mass defines $p_i(Y_i)$.

A single sequence of latent draws should be retained per replicate for PIT and proper-scoring reproducibility. Different model branches in the same simulation must not use incompatible count support or an artificial Gaussian CDF for integer outcomes.

### 3.4.3 Calibration and predictive scores

For each held-out count $Y_i$, the randomized PIT is

$$
U_i=F_Y(Y_i-1)+V_i\{F_Y(Y_i)-F_Y(Y_i-1)\},
$$

with $V_i\sim\operatorname{Unif}(0,1)$. Pooled PIT histograms should be accompanied by histograms stratified by stationary, step-drift, gradual-drift, sparse, Poisson, negative-binomial, and no-reliable-pair regimes.

The study reports empirical 50% and 90% interval coverage and mean interval width. Coverage is defined only over observations with a valid predictive distribution. Rejections are counted separately and are not silently assigned broad intervals.

The base-grid logarithmic score is

$$
\operatorname{LogS}_i=-\log p_i(Y_i),
$$

and the multivariate energy score is

$$
\operatorname{ES}(P,y)
=
\operatorname E_P\|Y-y\|
-
\frac12\operatorname E_P\|Y-Y'\|.
$$

Benchmarks are compared using differences in mean rolling scores. Diebold-Mariano tests use Newey-West HAC standard errors because consecutive rolling origins produce overlapping evaluation blocks. Confidence intervals and $p$-values are reported with the estimated effective sample size.

### 3.4.4 Shape diagnostics

Posterior predictive draws are summarized by:

* absolute peak-timing error;
* absolute or relative peak-height error;
* peak-to-trough contrast error;
* out-of-sample Pearson residual autocorrelation at lag one; and
* the fraction of true curves covered by 50% and 90% interval bands.

Peak timing is compared on the common base-resolution grid. If no true peak is distinguishable under a flat or sparse intensity, the observation is marked undefined rather than assigned a peak location arbitrarily.

Lag-one residual autocorrelation is calculated within each complete held-out day. Across-day residual dependence is not used to remove the serial structure of a daily cycle from the simulation score. This distinction prevents an apparent day-to-day drift from being misclassified as within-day Markov dependence.

## 3.5 Monte Carlo design and reproducibility

For replicate $s$, all dates, random seeds, true active boundaries, candidate grids, confidence level, and true intensity parameters are fixed in one metadata record. The record includes:

* base resolution and approved active window;
* complete and incomplete day boundaries;
* candidate $H$ and $W$ grids;
* minimum event rate and maximum zero proportion;
* Fano confidence level;
* maximum Markov order;
* GP kernel and optimization configuration;
* Monte Carlo latent-draw count;
* bootstrap replicate count and day-resampling seed.

Replicates use non-overlapping random streams. Public execution scripts should store a versioned manifest and package-configuration hash so that a later software change can be distinguished from a change in the simulation-generating process.

The reported analysis is based on replicate-level summaries, not a single seeded example. Each table includes point estimates and Monte Carlo uncertainty. Forest or line plots should display the median and an empirical interval across replicates. No table should present `no_reliable_pair` as a model family and no table should count a failed increment as a Poisson or NB observation.

## 3.6 Prespecified reporting tables

The primary results include the following tables.

| Result group | Metrics |
|:--|:--|
| Stage 1 boundary recovery | interval-overlap mean, start/end error, exact recovery rate, false inclusion, false exclusion |
| Stage 1 routing gates | active-window recovery, Type I gate error, Type II gate error, outside-event audit |
| Raw Fano stage | acceptance probability, $F$ mean, lower/upper interval coverage, under/over-rejection counts |
| Post-fit residual stage | Pearson dispersion, Poisson/NB/underdispersion proportions, held-out validation RMSE |
| Horizon selection | $\widehat H$ bias and MAE, stationarity-block agreement, regime-mixing fraction |
| Window selection | exact $W^*$ agreement, narrowest-valid-$W$ stability, coverage failure fraction |
| Variance reporting | NB $\hat\alpha$ bias, tight-bound and conservative-bound stability, tail support |
| Prequential calibration | PIT uniformity, 50%/90% coverage, interval width |
| Predictive scoring | base-grid log score, energy score, rolling HAC confidence interval and DM comparison |
| Shape diagnostics | peak timing error, peak magnitude error, contrast error, lag-1 residual autocorrelation |

Each simulation regime is reported separately and in stratified pooled summaries. The sparse regime is evaluated against the hurdle/zero-inflated routing outcome as well as within the count-model result, while the stationary and drifting regimes are compared against all valid model families.

## 3.7 Interpretation limits

The simulations test coverage of the proposed pipeline under controlled regimes. They do not establish that a Fano-compatible raw sample is a homogeneous Poisson process or that a positive NB estimate proves a gamma-Poisson mechanism. They also do not identify a population tail bound without a tail-assumption sensitivity analysis.

The GPy Poisson-Laplace count GP is evaluated as an operational functional approximation. Exact count-likelihood GP behavior, mutual-information lag selection, quasi-Poisson as a separately selectable family, and complete row-level residual export should be described as extensions rather than outcomes of the present simulation study. Inferences should be restricted to the implemented pipeline and to the prespecified DGP and candidate-grid settings.
