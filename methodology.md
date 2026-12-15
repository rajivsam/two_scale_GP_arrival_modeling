---
title: "Methodology"
header-includes:
  - \usepackage{amsmath}
  - \usepackage{amssymb}
  - \usepackage{mathtools}
  - \usepackage[ruled,vlined,linesnumbered]{algorithm2e}
  - \usepackage{enumitem}
  - \setlist{nosep}
---

# 2. Methodology

This section describes a reproducible workflow for selecting and modeling count observations from timestamp streams. The workflow separates two questions that are often conflated: when is an operational series active, and at what temporal scale should its future counts be represented? We first identify a recurring daily active period. We then select, independently at each rolling origin, a macro-horizon $H$ over which historical days are pooled and a micro-window width $W$ over which within-day counts are aggregated. The selected pair $(H,W)$ is used to fit a functional count model and to report uncertainty.

The units of $H$ and $W$ differ. A horizon $H$ is a number of complete calendar days used for pooling. A micro-window width $W$ is an integer number of equal base-resolution intervals. For example, with an hourly base grid, $W=10$ denotes ten consecutive hours, not ten calendar days. The base resolution is denoted by $\Delta$, and $q=W/\Delta$ is the corresponding positive integer number of base intervals.

The method is intended for moderate-count operational series in which Gaussian approximations are not reliable and in which arrival activity is concentrated into a recurring portion of each day. It does not assume that inactivity means a stochastic count of zero: outside the approved active period, events are omitted rather than modeled as part of the count process.

## 2.1 Temporal discretization and active-window localization

### 2.1.1 Timestamp grid and interval convention

Let $T=(t_1,\ldots,t_n)$ be a timestamp stream. Let $\Delta$ denote the fixed base resolution. Every time interval in this methodology is half-open, $[a,b)$, so that an event belongs to exactly one interval and no boundary is double-counted. The timestamp stream must be ordered and assigned one consistent timezone convention. Repeated timestamps are allowed because they represent multiple arrivals recorded at the same instant.

At base resolution $\Delta$, define the count in slot $j$ on date $d$ as

$$
C_{d,j}
=
\sum_{i=1}^{n}
\mathbf 1\!
\left\{
 d+a_0+j\Delta
 \le t_i
 <d+a_0+(j+1)\Delta
\right\},
$$

where $j \in \{0, \dots, K_A - 1\}$ indexes base-resolution slots from the start $a_0$ of the approved active period. Complete grid slots with no arrivals are retained as explicit zeros. Missing, incomplete, or duplicate intervals are handled by the boundary policy rather than silently interpolated.

A complete day covers the full interval $[00\text{:}00,24\text{:}00)$. The first and last calendar days are eligible for analysis only when the configured boundary policy confirms that all required observations are present. The default policy rejects an incomplete horizon. This prevents a short partial day at the beginning or end of the available record from receiving the same weight as a complete day.

### 2.1.2 Recurring active-window screen

A recurring active window is a daily interval

$$
A=[a_0,a_1),
\qquad 0\le a_0<a_1\le24\ \text{hours},
$$

during which the process exhibits repeated activity. The active-window screen does not require the series to have zero arrivals outside $A$. Instead, it records outside-window events and asks whether a stable contiguous period can be identified inside the daily cycle.

For complete calendar date $d$ and base slot $j$, the slot-level non-zero proportion and mean count are

$$
\pi_j^{+}
=
\frac1D\sum_{d=1}^{D}\mathbf 1\{C_{d,j}>0\},
\qquad
\bar C_j
=
\frac1D\sum_{d=1}^{D}C_{d,j},
$$

where $D$ is the number of complete screening days. A slot is eligible for a proposed active period when

$$
\pi_j^{+}\ge\pi_{\min}^{+}
\qquad\text{and}\qquad
\bar C_j\ge\bar C_{\min,\text{slot}}.
$$

The default support threshold is $\pi_{\min}^{+}=0.80$. Thus, at least 80% of complete days must contain at least one arrival in an eligible slot. The production active-window screen also uses a minimum slot rate and a maximum active-window zero proportion. A proposed window $A$ is rejected as unsuitable if

$$
z_A
=
\frac1{D K_A}
\sum_{d=1}^{D}\sum_{j=1}^{K_A}\mathbf 1\{C_{d,j}=0\}
>z_{A,\max},
$$

where $K_A$ is the number of base intervals in $A$ and $z_{A,\max}=0.10$ by default.

The result of this stage is an advised active window and an audit containing the screening slot support, outside-window event count, inside/outside event rates, and inside/outside zero proportions. The proposed window is an advisory result that requires explicit approval by the caller. It is subsequently supplied to the rolling workflow as a fixed, recurring boundary for the current increment.

### 2.1.3 Daily reset and boundary rules

Every complete calendar day starts a new micro-window partition. Micro-windows and same-day autoregressive histories are never allowed to cross midnight or an inactive period. If $A=[a_0,a_1)$ has $K_A$ base intervals and $W=q\Delta$, the complete micro-window count on day $d$ is

$$
Y_{d,k}^{(W)}
=
\sum_{j=kq}^{(k+1)q-1}C_{d,j},
\qquad k=0,\ldots,\left\lfloor K_A/q\right\rfloor-1.
$$

The retained policy requires $W$ to divide $A$ evenly. Other policies may explicitly discard only a trailing remainder, but must return the discarded duration and the revised coverage audit. A candidate is not silently made complete by partial interpolation.

For a macro-horizon $H$, the concrete block is

$$
B_{H,r}=[b_r,b_r+H),
$$

where $b_r$ is the calendar date of rolling increment $r$. The corresponding pooled sample contains

$$
n_{H,W}=H\left\lfloor K_A/q\right\rfloor
$$

complete micro-window observations, provided that every calendar day is complete. The pooled sample is

$$
\mathcal Y_{H,W,r}
=
\{Y_{d,k}^{(W)}:d\in B_{H,r},\ k=0,\ldots,K_A/q-1\}.
$$

The active-period reset means that the autoregressive history at $k=0$ is unavailable. A lagged feature is used only within the same date and only when its previous micro-window exists.

## 2.2 Fano-guided horizon and window selection

### 2.2.1 Candidate sample and suitability gates

The caller supplies a finite set of candidate horizons $\mathcal H$, in whole calendar days, and micro-window widths $\mathcal W$, in integer multiples of $\Delta$. At each increment, all pairs $(H,W)$ are evaluated independently. A candidate is rejected before Fano or GP modeling if the interval is incomplete, the active-window suitability check fails, $W$ is invalid or unaligned, or the sample is too small for the configured validation and minimum-window thresholds.

For the active base grid in $B_{H,r}$, the mean event rate and zero proportion are

$$
\bar C_{H,r}
=
\frac{1}{HK_A}
\sum_{d}\sum_j C_{d,j},
\qquad
z_{H,r}
=
\frac{1}{HK_A}
\sum_d\sum_j\mathbf 1\{C_{d,j}=0\}.
$$

The candidate passes the suitability gate only if

$$
\bar C_{H,r}\ge\bar C_{\min}
\quad\text{and}\quad
z_{H,r}\le z_{\max},
$$

with default production values $\bar C_{\min}=5.0$ and $z_{\max}=0.10$. Lower coverage thresholds may be used only for explicitly labeled exploratory analysis. Suitability failure is separate from model failure: a genuinely sparse or zero-heavy series is routed outside the count-modeling workflow rather than being forced into a Poisson or negative-binomial branch.

### 2.2.2 Law of total variance

Let $Y$ be an aggregated count from a candidate $H,W$ block. Total observed variance can be decomposed conceptually as

$$
\operatorname{Var}(Y)
=
\operatorname{E}_d\{\operatorname{Var}(Y\mid d)\}
+
\operatorname{Var}_d\{\operatorname{E}(Y\mid d)\},
$$

where $d$ denotes the calendar day. The first term describes variation within the daily active process; the second describes variation in daily levels or regime changes. Expanding the within-day term into time-of-day and functional components gives a conceptual decomposition:

$$
\operatorname{Var}(Y)
=
\underbrace{\operatorname{Var}_{\text{Poisson}}}_{\text{local count variance}}
+
\underbrace{\operatorname{Var}_{\text{shape}}}_{\text{within-day multimodality}}
+
\underbrace{\operatorname{Var}_d(\mu_d)}_{\text{between-day drift}}.
$$

This decomposition is explanatory rather than a unique statistical estimate. A small $H$ may have insufficient observations to estimate intra-day shape, while a large $H$ may mix materially different operating regimes. A small $W$ preserves fine intra-day resolution but produces more serially dependent observations and can expose sparse micro-count behavior. A large $W$ may improve sampling stability but lose temporal shape information.

### 2.2.3 Fano equidispersion criterion

For $n=n_{H,W}$ pooled observations $Y_1,\ldots,Y_n$, define the sample mean, unbiased sample variance, and Fano factor as

$$
\bar Y=\frac1n\sum_{i=1}^{n}Y_i,
\qquad
S^2_Y=\frac1{n-1}\sum_{i=1}^{n}(Y_i-\bar Y)^2,
\qquad
F=\frac{S^2_Y}{\bar Y}.
$$

A Poisson count has conditional variance equal to its mean. Consequently, an independent homogeneous-Poisson sample has $F\approx1$, with finite-sample sampling uncertainty. If $Y_i$ is approximately homogeneous Poisson, then

$$
(n-1)F\ \dot\sim\ \chi^2_{n-1}.
$$

At confidence level $c$, define the lower and upper chi-square factor functions

$$
L_F(c,m)=\frac{\chi^2_{(1-c)/2,\,m}}{m},
\qquad
U_F(c,m)=\frac{\chi^2_{(1+c)/2,\,m}}{m},
$$

and the two-sided equidispersion interval

$$
\mathcal I_F(c,n)
=
\left[L_F(c,n-1),U_F(c,n-1)\right].
$$

The screening decision is

$$
\begin{aligned}
F\in\mathcal I_F(c,n)&:\quad \text{equidispersed},\\
F>U_F(c,n)&:\quad \text{overdispersed},\\
F<L_F(c,n)&:\quad \text{underdispersed}.
\end{aligned}
$$

Equidispersion permits the candidate to continue to the Poisson branch. Overdispersion sends the candidate to functional and Markov modeling followed by residual dispersion estimation. Underdispersion is reported explicitly; because the present implementation does not fit an underdispersed likelihood, the candidate is rejected unless a future configured underdispersion model is added.

The Fano interval is a scale-level diagnostic, not proof of a homogeneous Poisson process or independent increments. Serial dependence, regime drift, or intra-day functional variation can coexist with Poisson-compatible pooled dispersion. Conversely, acceptance of the pooled Fano criterion does not establish independent increments.

### 2.2.4 Candidate ranking

At every increment, model-valid candidates are first pooled by window width. The native policy chooses the narrowest model-valid $W$. Among candidate horizons supporting that width, the configured horizon tie-break is applied. The default prefers the shorter horizon. If required, $H$ can instead be preferred longer, or ranked by an explicitly configured tie-break. A valid overdispersed candidate is not ranked as if it were equidispersed: model family and the associated variance report remain part of the candidate audit.

This policy is intended to balance variance estimation and regime mixing. It does not assert that the smallest $W$ and shortest $H$ are always statistically optimal. It is a deterministic operational policy constrained by coverage, held-out-day validation, model stability, and variance gates.

## 2.3 Functional count model and adaptive variance bounding

### 2.3.1 Feature construction

After a candidate pair $(H,W)$ passes coverage and suitability, each complete observation receives a feature vector containing:

1. normalized time of day within the active window;
2. sine and cosine coordinates of the time position;
3. centered position within the macro-horizon;
4. weekday indicators;
5. same-day autoregressive lag values $\log(1+Y_{d,k-\ell})$, $\ell=1,\ldots,p$; and
6. lag availability indicators for the first observations of each day.

Let $p$ denote the Markov order. The autoregressive history is reset at the start of every approved active period. Lag feature $Y_{d,k-p}$ is never copied from day $d-1$ to day $d$.

For a candidate observation $i=(d,k)$, a conceptual mean model is

$$
\log \mu_{d,k}
=
g(x_{d,k})
+
\sum_{\ell=1}^{p}\beta_{\ell}\log(1+Y_{d,k-\ell}),
$$

where $g(x)$ represents the smooth intra-day and between-day functional relationship. The implementation uses GPy for the count-scale GP candidate with same-day Markov features. The feature matrix and covariance are candidate-local: $H$, $W$, and $p$ are re-estimated for every rolling increment, and no previous increment's parameters are carried forward.

### 2.3.2 Gaussian-process approximation

A standard Gaussian-process prior for a latent function is

$$
f(x)\sim\mathcal{GP}(m(x),k(x,x')),
$$

where $m(x)$ is a mean function and $k(x,x')$ is a covariance function. The current implementation uses GPy's isotropic Matérn-3/2 covariance

$$
k_{\text{M32}}(r)
=
\sigma_f^2
\left(1+\frac{\sqrt{3}r}{\ell}\right)
\exp\left(-\frac{\sqrt{3}r}{\ell}\right),
$$

where $r$ is the scaled Euclidean distance between feature vectors. GPy evaluates a Poisson count likelihood with a log link and Laplace latent-function inference. The fitted count-scale means and predictive variances are returned by the GPy posterior.

This is a GPy Poisson-Laplace GP for count observations, not a log-plus-one Gaussian regression and not an exact negative-binomial-likelihood GP. Held-out Pearson dispersion determines whether the candidate remains in the Poisson branch or routes to the current moment-estimated NB fallback; that NB branch does not claim exact GPy NB-likelihood inference.

### 2.3.3 Markov-order selection

For $p=0,1,\ldots,p_{\max}$, a candidate model is fit using only complete days. Individual micro-windows are not randomly split for validation, because that would leak adjacent serial observations into both training and validation. Blocked-day validation holds out complete operational dates.

The selected order minimizes or otherwise applies the configured validation criterion, for example held-out-day count-scale RMSE. Convergence warnings, held-out error, residual autocorrelation, and sample size are included in the model audit. The smallest order is used when two candidate orders have the same score. The candidate order is limited by the number of within-day micro-windows and the amount of training data.

Optional mutual-information tests may profile nonlinear lag dependence, but mutual information is not used as a substitute for predictive blocked-day validation in the present implementation. A future implementation would need an explicit estimator, lag policy, finite-sample bias correction, and minimum-sample rule.

### 2.3.4 Residual dispersion classification

After fitting the candidate GP and selecting $p$, complete held-out-day counts $Y_i$ are compared with held-out predicted means $\widehat\mu_i$. The Pearson dispersion statistic is

$$
\widehat\phi_P
=
\frac1\nu
\sum_i
\frac{(Y_i-\widehat\mu_i)^2}{\widehat\mu_i},
$$

where $\nu$ is the residual degrees of freedom computed on the held-out validation folds. For the implemented blocked-day validation, a simple convention is $\nu=n_{\text{val}}-(p^*+1)$, where $n_{\text{val}}$ is the number of held-out observations and $p^*$ is the selected Markov order; when a smoother effective parameter count is reported instead, $\nu=n_{\text{val}}-\operatorname{tr}(\mathbf S)$, where $\mathbf S$ is the GP smoother matrix. If

$$
\chi^2_{\nu, (1-c)/2}/\nu
\le\widehat\phi_P\le
\chi^2_{\nu,(1+c)/2}/\nu,
$$

the residual dispersion is classified as equidispersed. Values above the upper bound are overdispersed, and values below the lower bound are underdispersed.

The outcome determines the candidate model branch:

* **Equidispersed:** retain a Poisson model-family designation.
* **Overdispersed:** estimate quasi-Poisson and negative-binomial dispersion and pass finite-sample variance gates.
* **Underdispersed:** report the result and reject the candidate in the present package.

The residual classification is conditional on the fitted functional and Markov structure. It is therefore more specific than the raw Fano factor, although both remain subject to the uncertainty created by short horizons and serial dependence. In applied operational streams, the overdispersed NB branch is expected to be the most frequently triggered route, while the equidispersed Poisson branch acts as a precision tightening mechanism whenever covariates and autoregressive lags fully account for local count variance.

### 2.3.5 Negative-binomial variance estimate

For overdispersed residuals and fitted means $\widehat\mu_i$, the moment dispersion estimate is

$$
\widehat\alpha
=
\frac{
\sum_i\{(Y_i-\widehat\mu_i)^2-\widehat\mu_i\}
}{
\sum_i\widehat\mu_i^2
}.
$$

Here $\alpha>0$ is an estimated dispersion parameter. It is not a dispersion parameter that has been proved to arise from a true gamma-mixture process. It can be used operationally as the NB shape parameter

$$
\widehat r=1/\widehat\alpha,
\qquad
\widehat p_i=\frac{\widehat r}{\widehat r+\widehat\mu_i},
$$

which gives

$$
\operatorname{Var}(Y_i\mid\mu_i)
=
\mu_i+\alpha\mu_i^2
=
(1+\alpha\mu_i)\mu_i.
$$

A positive moment estimate is necessary but not sufficient for an NB fit. The candidate is accepted only if $\widehat\alpha$ is finite and positive, the held-out validation passes, the uncertainty is identifiable, and the finite-sample variance checks are stable.

The model-based total variance estimate with varying fitted means is

$$
\widehat V_{NB}
=
\frac1n\sum_i
\left(\widehat\mu_i+\widehat\alpha\widehat\mu_i^2\right)
+
\widehat{\operatorname{Var}}(\widehat\mu).
$$

The first term is mean conditional variance, and the second is the variation of fitted intensities across observations. These quantities must not be confused with the direct sample variance

$$
S_Y^2=\frac1{n-1}\sum_i(Y_i-\bar Y)^2.
$$

### 2.3.6 Finite-sample tail correction

An NB conditional variance factor is linear in $\mu$ only with respect to the observation-specific factor $1+\alpha\mu$. It can exceed a constant factor as $\mu$ grows. For finite-sample reporting, define a threshold $M$ and split observations into a bulk set and a tail set:

$$
B_M=\{i:\widehat\mu_i\le M\},
\qquad
T_M=\{i:\widehat\mu_i>M\}.
$$

For all bulk observations,

$$
\widehat\mu_i+\widehat\alpha\widehat\mu_i^2
\le
(1+\widehat\alpha M)\widehat\mu_i.
$$

The bulk quasi-Poisson bound is therefore

$$
\widehat V_{bulk,QP}(M)
=
\frac{1+\widehat\alpha M}{n}
\sum_{i\in B_M}\widehat\mu_i.
$$

The exact empirical tail term retains the NB contribution for observations above $M$:

$$
\widehat V_{tail,exact}(M)
=
\frac1n\sum_{i\in T_M}
\left(\widehat\mu_i+\widehat\alpha\widehat\mu_i^2\right).
$$

The tight tail-corrected bound reported for the current sample is

$$
\widehat V_{tight}(M)
=
\widehat V_{bulk,QP}(M)
+
\widehat V_{tail,exact}(M)
+
\widehat{\operatorname{Var}}(\widehat\mu).
$$

A looser conservative tail correction may also be reported. Both forms are conditional on the observed sample and fitted mean distribution.

The default threshold is an empirical 99th percentile of the fitted means. That threshold does not make the resulting statement a population guarantee. The report must identify the observed tail count and distinguish

* direct sample variance;
* NB conditional variance;
* exact empirical tail-corrected variance;
* conservative tail-corrected variance; and
* population-tail coverage, which remains unidentified without defensible tail assumptions.

Complete operational days, rather than individual windows, are resampled for uncertainty assessment. Bootstrap validation preserves within-day ordering and reselects $M$ in each replicate where configured. A candidate is rejected if dispersion, tail support, threshold stability, or variance bounds are non-identifiable or unstable.

## 2.4 Prequential out-of-sample validation

### 2.4.1 Rolling origin and target grid

Let $r$ denote a rolling increment with origin $b_r$. At that origin, the method evaluates every $(H,W)$ candidate and returns a model-valid result only after all gates pass. The next origin is

$$
b_{r+1}=b_r+s_R,
$$

with $s_R$ a positive whole-calendar-day roll step. No selected $H$, $W$, Markov order, GP kernel, model family, or dispersion estimate is carried into increment $r+1$.

Predictions are eventually evaluated on a common base-resolution grid. This resolution-invariant target grid prevents widths $W$ of different lengths from producing incomparable predictive scores. If the selected width changes across increments, the base-grid evaluation recombines or redistributes the window-scale predictions while preserving the original active window.

Discrete count distributions are evaluated from the GPy Laplace-posterior latent intensity $(\hat f_i,\hat\sigma_{f,i}^{2})$ by Monte Carlo simulation. For $M$ latent draws, $f_i^{(m)}\sim\mathcal N(\hat f_i,\hat\sigma_{f,i}^{2})$ and $\mu_i^{(m)}=\exp(f_i^{(m)})$. Synthetic counts are drawn from $Y_i^{(m)}\sim\operatorname{Poisson}(\mu_i^{(m)})$ for the Poisson branch or $Y_i^{(m)}\sim\operatorname{NB}(\mu_i^{(m)},\hat r)$ for the moment-based Negative Binomial branch. The empirical CDFs and probability mass functions from these draws provide the $F_Y$ and $p_i(Y_i)$ used in the Randomized PIT and Log/Energy Scores.

### 2.4.2 Calibration

For an out-of-sample count $Y$, let $F_Y$ denote the predictive cumulative distribution function. The randomized probability integral transform is

$$
U
=
F_Y(Y-1)+V\{F_Y(Y)-F_Y(Y-1)\},
$$

where $V\sim\operatorname{Uniform}(0,1)$. For count observations, $U$ is uniform if $F_Y$ is the correct predictive distribution. Deviations are assessed using pooled and regime-stratified histograms.

Empirical 50% and 90% prediction interval coverage should also be reported:

$$
\widehat C_{\eta}
=
\frac1N\sum_{i=1}^{N}
\mathbf 1\{L_{i,\eta}\le Y_i\le U_{i,\eta}\},
$$

where $L_{i,\eta}$ and $U_{i,\eta}$ are lower and upper predictive limits for nominal coverage $\eta$.

### 2.4.3 Proper scoring rules

The base-grid logarithmic score for observation $i$ is

$$
\operatorname{LogS}_i=-\log p_i(Y_i),
$$

where $p_i$ is the predictive probability mass under the selected model family. Lower values indicate better probabilistic calibration. If the current GP approximation does not provide an exact count predictive distribution, the implemented count-scale summary must be clearly identified rather than represented as an exact ELPD.

For multivariate predictive vectors $y$ and $y^{\rm pred}$, the energy score is

$$
\operatorname{ES}(P,y)
=
\operatorname{E}_P\|Y-y\|
-
\frac12\operatorname{E}_{P}\|Y-Y'\|,
$$

where $Y,Y'$ are independent draws from the predictive distribution $P$. It evaluates joint shape and magnitude across a daily trajectory, rather than only marginal bins.

Differences between benchmark scores are assessed by rolling-origin comparisons. Newey-West heteroskedasticity and autocorrelation-consistent standard errors should be used for overlapping increment scores, and Diebold-Mariano tests should be reported as comparative diagnostics rather than treated as independent replicates.

### 2.4.4 Shape diagnostics and benchmarks

At each held-out day, posterior predictive samples may be summarized by:

* peak magnitude and peak timing;
* peak-to-trough contrast;
* the proportion of bins covered by 50% and 90% intervals;
* lag-one Pearson residual autocorrelation;
* calibration pooled across all increments; and
* calibration stratified by Poisson, negative-binomial, and no-reliable-pair increments.

Useful benchmark comparisons are an empirical bin-wise Poisson or negative-binomial baseline, a penalized spline or GAM count model, a fixed-horizon/fixed-window GP, and an adaptive rolling pair without NB fallback. The benchmarks should be trained on the same approved active window and evaluated on the same base-resolution grid.

## 2.5 Rolling selection algorithm

Algorithm 1 summarizes increment-local selection. It uses `no_reliable_pair` only after every configured candidate is rejected by a documented gate. Overdispersion alone is not a failure and does not justify that status.

\begin{algorithm}[H]
\DontPrintSemicolon
\SetAlgoLined
\caption{Increment-local rolling count-window selection}
\KwIn{Arrival stream $T$, approved active window $A$, base resolution $\Delta$, candidate horizons $\mathcal H$, candidate widths $\mathcal W$, roll step $s_R$, configuration thresholds}
\KwOut{One auditable result for every requested increment}
$b_0 \gets$ first requested calendar date\;
\While{the requested start and candidate horizon bounds can be evaluated}{
  $\mathcal P_r \gets \varnothing$\;
  $\mathcal A_r \gets \varnothing$\;
  \ForEach{$H\in\mathcal H$}{
    Form $B_{H,r}=[b_r,b_r+H)$\;
    \uIf{$B_{H,r}$ is incomplete}{
      Append boundary rejection for $(H,\cdot)$ to $\mathcal A_r$\;
      \textbf{continue}\;
    }
    Construct the zero-filled active-window grid for every complete day\;
    \uIf{the event-rate or zero-proportion suitability gate fails}{
      Append suitability rejection for $(H,\cdot)$ to $\mathcal A_r$\;
      \textbf{continue}\;
    }
    \ForEach{$W\in\mathcal W$}{
      Aggregate complete $W$ buckets independently within each day\;
      $n\gets H\lfloor K_A/(W/\Delta)\rfloor$\;
      \uIf{$W$ is misaligned or $n<n_{\min}$}{Append coverage rejection for $(H,W)$ and \textbf{continue}\;}
      Compute $\bar Y$, $S_Y^2$, $F=S_Y^2/\bar Y$, and $\mathcal I_F(c,n)$\;
      \For{$p=0$ \KwTo $p_{\max}$}{
        Build same-day lag features and blocked held-out-day folds\;
        Fit the GPy Poisson/Laplace GP candidate\;
      }
      Select $p^*$ by the configured held-out-day criterion\;
      \uIf{GP fitting or held-out-day validation fails}{Append fit rejection and \textbf{continue}\;}
      Obtain $\widehat\mu_i$, GP uncertainty, residuals, and Pearson dispersion $\widehat\phi_P$\;
      \uIf{$\widehat\phi_P<L_F(c,\nu)$ or $\widehat\phi_P>U_F(c,\nu)$}{
        \uIf{$\widehat\phi_P<L_F(c,\nu)$}{Report underdispersion and reject the candidate\;}
        \Else{
          Estimate $\widehat\alpha$ and $\widehat r$\;
          Bootstrap complete operational days\;
          \uIf{dispersion or uncertainty is non-identifiable}{Append dispersion rejection and \textbf{continue}\;}
          Select $M$, split bulk and tail observations, and calculate $\widehat V_{tight}$ and $\widehat V_{conservative}$\;
          \uIf{tail or variance validation fails}{Append variance rejection and \textbf{continue}\;}
          $family\gets$ negative binomial or quasi-Poisson\;
        }
      }
      \Else{$family\gets$ Poisson\;}
      $\mathcal P_r\gets\mathcal P_r\cup\{(H,W,family,\widehat\mu,\widehat\alpha,\text{variance report})\}$\;
    }
  }
  \uIf{$\mathcal P_r=\varnothing$}{
    Return $\texttt{no\_reliable\_pair}$ with $\mathcal A_r$ and all diagnostics\;
  }
  \Else{
    $W_r^*\gets\min\{W:(H,W)\in\mathcal P_r\}$\;
    $H_r^*\gets$ configured tie-break among $\{H:(H,W_r^*)\in\mathcal P_r\}$\;
    Return $(H_r^*,W_r^*)$, model family, GP/AR diagnostics, fitted means, residual export, and variance report\;
  }
  $b_{r+1}\gets b_r+s_R$\;
}
\end{algorithm}

The algorithm is stateless between increments. Rejection of one increment does not invalidate the next increment, and a model-valid pair does not carry a historical $H$, $W$, $p$, GP, or dispersion value forward.

## 2.6 Statistical reporting invariants

The implementation is conceptually organized around four reporting modules. An active-period module identifies and audits the recurring daily active period. A rolling-selection module evaluates candidates independently at each increment and applies the final $(H,W)$ selection rule. A count-model module fits the GPy Poisson/Laplace GP and same-day autoregressive representation for an aggregated candidate block. A variance-report module separates direct sample variance from conditional model variance and finite-sample tail corrections.

Every increment should expose:

* requested and realized date bounds;
* candidate $(H,W)$ audit entries;
* model-valid pairs;
* selected $H^*$ and $W^*$;
* model family and classification diagnostics;
* selected Markov order and GP fit metadata;
* observed and fitted means;
* residual and Pearson residuals;
* complete-day fold membership;
* direct sample variance and model-adjusted variance; and
* the explicit status of any population-tail bound.

Post-GP residual plots and client-specific influence, calibration, heteroscedasticity, nonlinear dependence, or domain diagnostics are independent of package selection. They may refine interpretation but must not silently modify the returned $H^*$, $W^*$, model family, or variance report.

## 2.7 Limitations of the methodology

The Fano criterion is sensitive to serial dependence, small samples, and within-day multimodality. It should therefore be interpreted as a candidate screening rule, not as an identifiability result. The present GPy model uses Poisson likelihood with Laplace latent-function inference; the NB branch is a moment-based variance fallback, not exact NB-likelihood inference. Quasi-Poisson and exact GPy NB likelihood fitting remain future extensions.

Population-tail statements require assumptions beyond the finite sample. If the empirical data do not support the assumed tail probability or moment bound, only the sample-conditional report is valid. Bootstrap complete days, not individual windows, to preserve the hierarchy of the observations.

## 5. Discussion and conclusion

### 5.1 Practical guidelines for practitioner judgment

Practitioners should govern the recurring active window $A=[a_0,a_1)$ and the candidate macro-horizon grid $H$, while the candidate micro-window grid $W$ is constrained by coverage and dispersion diagnostics. Hard facility boundaries, behavioral cutoffs, and continuous 24-hour operations require separate domain justification. The active-window audit should preserve outside-event, inside-zero-slot, and complete-day evidence rather than using a preferred width to redefine the operational period.

Candidate horizons should span relevant calendar cycles. Integer multiples of the dominant weekly cycle reduce avoidable day-of-week imbalance, while the upper horizon is limited by likely regime drift and the lower horizon by coverage. The lower bound $n_{H,W}=H\lfloor K_A/q\rfloor\ge30$ is a statistical sample gate, not a guarantee of stable GP or dispersion estimates. Where 14- and 30-day horizons are both valid, `prefer_shorter_horizon=True` allows faster adaptation to changing conditions.

For $W$, analysts should supply operationally allowable bins on the base-resolution grid. Coverage, Fano equidispersion, GPy fitting, and residual dispersion then determine model validity. The native narrowest-valid-$W$ rule preserves within-day resolution; larger widths are valid only for an explicitly labeled operational or exploratory illustration.

### 5.2 Limitations and extensions

GPy provides Poisson-likelihood Laplace inference in the equidispersed branch. The NB branch is a moment-based operational representation with tail-corrected variance accounting, not exact GPy NB-likelihood inference. Fano and Pearson-dispersion decisions remain screening diagnostics for serial and multimodal observations. Rolling origins overlap, so HAC/HLN comparisons are diagnostic rather than independent-replicate inference.

Future work may add exact count-likelihood NB fitting, quasi-Poisson as a separate family, mutual-information lag selection, broader active-window sensitivity, and automatic population-tail assumptions. These extensions should retain increment-local refitting and complete-day blocked validation.

### 5.3 Conclusion

The workflow separates operational boundary and horizon judgment from statistically constrained micro-window selection. GPy count-Laplace fitting supplies the equidispersed GP branch, while held-out Pearson dispersion supports a moment-based NB fallback and explicit underdispersion reporting. The method should be interpreted as an increment-local planning and variance-auditing workflow, not as proof of independent increments or a mechanistic Poisson or gamma-Poisson process.

### 5.4 Data and software availability

The open-source Python package is distributed as `count_ts_window_selector`. Its public interfaces include `select_active_window` for recurring active-period screening, `roll_macro_window` for increment-local rolling selection, `fit_window_count_model` for GPy Poisson/Laplace GP/AR fitting, and `report_window_variance` for direct and model-adjusted variance reporting. Reproducible instructions, configuration defaults, source data, and public package or repository locations will be supplied in the final manuscript software appendix.
