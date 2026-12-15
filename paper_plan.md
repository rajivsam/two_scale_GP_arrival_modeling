# Manuscript Plan: Fano-Guided Time-Window Selection and Multi-Modal Gaussian Process Intensity Modeling for Moderate-Count Operational Series

## Title & Abstract
* **Title:** Concise, emphasizing moderate-count operational planning, Fano-guided window selection, and multi-modal Poisson/Negative Binomial Gaussian Process intensity modeling.
* **Abstract (~200 words):**
  * **Problem:** Moderate-count arrival processes ($\mu < 100$ per planning interval) break Gaussian approximations, while predictable off-hours and non-stationary regime drift distort standard Poisson models.
  * **Method:** A reproducible two-stage workflow separating recurring active-window localization from rolling, Fano-guided selection of macro-horizon $H^*$ and micro-window width $W^*$, coupled with a GPy Poisson Gaussian-process model using Laplace latent-function inference and adaptive moment-based Negative Binomial variance fallback.
  * **Validation:** Evaluated via controlled simulations and rolling out-of-sample probabilistic scoring (Log Score, Energy Score, Randomized PIT) across real-world operational datasets.

---

## 1. Introduction
* **1.1 Operational Motivation & The Moderate-Count Regime:**
  * Integer demand for personnel, units, and capacity; why standard Gaussian approximations ($\mu > 100$) fail when interval counts fall below 100 (skewness, discrete jumps, intra-day multi-modality).
  * The pooling dilemma: single operational days lack sample power to resolve multi-modal intensity curves, whereas pooling across long histories mixes non-stationary regimes and masks predictable off-hour inactivity.
* **1.2 Positioning Against Existing Literature:**
  * *GLMs:* Rigid parametric assumptions for intra-day temporal dependencies.
  * *Splines / GAMs / Standard GPs:* Non-parametric flexibility (with LGCPs as the generative primitive), but typically rely on fixed discretization grids and static training horizons.
  * *Zero-Inflated & Hurdle Models:* Designed for stochastic zeros inside active regimes rather than deterministic off-hour operational boundaries (explicitly integrated via Stage-1 screening).
  * *Continuous-Time Point Processes (Continuous LGCPs, Hawkes):* Computationally heavy for daily rolling updates and misaligned with discrete operational scheduling intervals $W$.
* **1.3 Variance-Bounding Principle & Paper Roadmap:**
  * Constrained variance-bounding intuition: selecting the narrowest $W^*$ and shortest $H^*$ achieving $\chi^2_{k-1}$ Fano equidispersion bounds variance linearly ($\text{Var}(N) \le F_{\text{upper}}(k)\mu$), while falling back to a sample Negative Binomial dispersion bound ($\hat{\alpha} > 0$) when equidispersion is unattainable (cross-referencing **Appendix A**).
  * Overview of Sections 2–5.

---

## 2. Methodology

### 2.1 Temporal Discretization & Active-Window Localization (Stage 1)
* **Formal Definitions:** Timestamped arrivals vs. base-resolution count grid; half-open daily active interval $[t_{\text{start}}, t_{\text{end}})$; boundary completeness policies; mandatory **day-reset policy** preventing micro-windows from spanning inactive overnight gaps.
* **Screening & Suitability Gates:**
  * Slot-level non-zero proportion and mean rate rules to propose contiguous active intervals while auditing outside-window events.
  * Pre-Fano suitability checks (`min_event_rate`, `max_zero_window_proportion`) that halt and route genuinely sparse/zero-heavy series to hurdle or zero-inflated modeling.

### 2.2 Fano-Guided Macro-Horizon ($H$) and Micro-Window ($W$) Selection (Stage 2)
* **Law of Total Variance Decomposition:** Formalizing how pooling across $H$ days decomposes total variance into within-day Poisson variance, intra-day multi-modal shape variation, and between-day regime drift $\text{Var}_d(\mu_d)$.
* **Coverage & $\chi^2_{k-1}$ Equidispersion Criterion:**
  * Candidate grid over macro-horizons $H$ (whole calendar days) and micro-widths $W$ (integer multiples of base resolution), requiring $k = H k_d \ge k_{\min}$.
  * Exact $\chi^2_{k-1}$ acceptance bounds $[F_{\text{lower}}(k), F_{\text{upper}}(k)]$ at confidence level $c$.
* **Two-Stage Tuning vs. Rolling Pair Re-estimation:**
  * *Global Tuning Mode:* Horizon diagnostics (conditional Poisson acceptance rate, suitability-valid horizon proportion, mean confidence-band width, median $|F - 1|$) and multi-stage tie-breaking (`prefer_shorter_horizon = True`, `prefer_shorter_window = True`).
  * *Operational Rolling Mode:* Stateless local re-estimation of $(H^*_t, W^*_t)$ at each roll step (aligned to weekly cycles where appropriate), returning `no_reliable_pair` when local equidispersion fails.

### 2.3 Multi-Modal Gaussian Process Intensity Model & Adaptive Variance Bounding
  * **GPy Count-Likelihood Discretization:** Modeling window counts $Y_{d,b}$ over bin midpoints $x_b$ inside $[t_{\text{start}}, t_{\text{end}})$ with latent intensity $\lambda(x)=\exp(f(x))$ and GP prior $f\sim\mathcal{GP}(m(x),k_\theta(x,x'))$, implemented with GPy, an isotropic Matérn-3/2 covariance, Poisson likelihood, and Laplace latent-function inference.
  * **Two-Regime Variance Bounding:**
    * *Equidispersed Regime ($(H^*_t, W^*_t)$ accepted):* Conditional Poisson likelihood $Y_{d,b}\mid f(x_b)\sim\text{Poisson}(\lambda(x_b))$ with GPy Laplace posterior uncertainty and linear conditional variance.
    * *Overdispersed Fallback Regime:* Held-out Pearson dispersion routes the candidate to a moment-estimated Negative Binomial representation with tail-corrected variance bounds. GPy supplies the fitted count-scale GP means and uncertainty; the NB branch is not described as exact GPy NB-likelihood Laplace inference.

### 2.4 Out-of-Sample Prequential Validation Framework
* **Resolution-Invariant Scoring:** Evaluating adaptive $(H^*_t, W^*_t)$ predictions on a common base-resolution test grid for day $t+1$ so scores remain comparable across varying micro-window widths $W^*_t$.
* **Three-Pillar Validation Suite:**
  1. *Calibration:* Pooled and regime-stratified **Randomized PIT histograms** (Czado et al., 2009) and empirical 50%/90% prediction interval coverage.
  2. *Proper Scoring Rules:* Base-grid **Logarithmic Score (ELPD)** and multivariate **Energy Score** (Gneiting & Raftery, 2007), compared via **Diebold–Mariano tests** with Newey–West HAC standard errors.
  3. *Multi-Modal Shape Diagnostics:* Out-of-sample Posterior Predictive Checks (PPCs) on peak-to-trough contrast, peak timing accuracy, and lag-1 Pearson residual autocorrelation.

---

## 3. Simulation Studies
* **3.1 Synthetic Data Generating Processes (DGPs):**
  * Multi-modal intra-day intensity curves embedded within known active hours $[t_{\text{start}}, t_{\text{end}})$ with deterministic overnight inactivity, tested across three regimes: (A) stationary moderate-count Poisson, (B) non-stationary step/gradual regime drift, and (C) sparse/zero-heavy regimes.
* **3.2 Stage-1 Boundary Recovery & Gate Calibration:**
  * Accuracy of active-window recovery, outside-window event auditing, and Type I/II error rates of the hurdle-model routing gate.
* **3.3 Stage-2 Selection Accuracy & Variance-Bounding Performance:**
  * Ability of $(H^*, W^*)$ selection to track true stationarity horizons under drift, avoiding both small-$H$ estimation variance and large-$H$ regime-mixing inflation.

---

## 4. Empirical Application & Rolling Validation
* **4.1 Operational Datasets & Exploratory Screening Audits:**
  * Description of real-world arrival datasets (e.g., emergency dispatch / hospital admissions / service arrivals), reporting full-day vs. active-window rates, zero proportions, and TSEDA-style intensity trajectories.
* **4.2 Rolling $(H^*, W^*)$ Dynamics & Regime Diagnostics:**
  * Trajectories of selected $H^*_t$ and $W^*_t$ over time, reporting the proportion of increments classified as suitability-failed, Poisson-regime, moment-based NB-fallback, underdispersed, and `no_reliable_pair` candidates.
* **4.3 Out-of-Sample Benchmark Comparison:**
  * Formal comparison inside the approved active window against:
    1. *Empirical Bin-wise Poisson/NB Baseline* (tests value of GP functional smoothing across bins).
    2. *Penalized Spline / GAM Count Model* (tests GP covariance & Laplace uncertainty quantification).
    3. *Fixed-$(H_0, W_0)$ GP* (tests value of rolling adaptive $(H^*_t, W^*_t)$ selection).
    4. *Adaptive $(H^*_t, W^*_t)$ Poisson-Only GP* (isolates coverage loss when NB fallback is omitted).
  * Reporting Log Score, Energy Score, Newey–West DM test $p$-values, and stratified Randomized PIT plots.
* **4.4 Sensitivity & Robustness Checks:**
  * Sensitivity to candidate $H$ grids, confidence level $c \in \{0.85, 0.90, 0.95\}$, and base-resolution grid spacing.

---

## 5. Discussion & Conclusion
* **5.1 Practical Guidelines for Practitioners:** How to set candidate $(H, W)$ grids, align $W$ with operational scheduling intervals, and interpret `no_reliable_pair` alerts.
* **5.2 Limitations & Extensions:** Handling circular/overnight active windows, extending to 2D spatio-temporal kernels across multiple service locations, and coupling with downstream staffing optimization.
* **Data and Software Availability:** Reproducibility statement referencing the open-source Python package (`count_ts_window_selector`) and its GPy Poisson/Laplace implementation with moment-based NB fallback.

---

## Appendix A: Numerical Illustration of Fano-Guided Variance Bounding
* Self-contained numerical table and analytical takeaways comparing $H \in \{2, 7, 14, 28, 60\}$ days and global Negative Binomial pooling ($\mu = 20, k_d = 8, c = 0.90$), demonstrating the 77.8% variance reduction at $H^* = 7$.
