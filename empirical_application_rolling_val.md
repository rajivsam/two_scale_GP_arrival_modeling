---
title: "Empirical Application and Rolling Validation"
header-includes:
  - \usepackage{amsmath}
  - \usepackage{amssymb}
  - \usepackage{mathtools}
  - \usepackage{enumitem}
  - \setlist{nosep}
---

# 4. Empirical Application and Rolling Validation

This section describes the application of the Section 2 workflow to real operational arrival streams and specifies the rolling validation design used to compare candidate models. The principal empirical examples are three timestamp datasets: Seattle Public Library physical checkouts from January-June 2019, Olist Brazilian e-commerce orders from January-June 2018, and London Fire Brigade incident arrivals for January-June 2024. All three streams contain repeated timestamps, satisfy the requirement for a consistent timezone convention, and can be resolved on an hourly base grid.

The empirical analysis has two separate purposes. The first is to demonstrate active-window localization, rolling $(H,W)$ selection, model-family reporting, and variance auditing under a validated recurring active period. The second is to evaluate whether adaptive model selection improves held-out probabilistic prediction relative to fixed or purely Poisson alternatives. The latter requires out-of-sample benchmark scores and is reported only after the corresponding predictive implementation and Monte Carlo run have been completed.

Throughout this section, a selected model is not interpreted as evidence for a particular underlying point-process mechanism. An NB designation means that the residual variance structure was stable enough to route the candidate to an operational NB variance representation. A Poisson designation means that residual dispersion was compatible with the Poisson variance reference. Neither designation proves homogeneity, independence, or a gamma-Poisson mechanism.

## 4.1 Operational datasets and exploratory screening audits

### 4.1.1 Data preprocessing

Each source is converted to a normalized timestamp stream with a single `timestamp` column. The base-resolution grid is $\Delta=1$ hour. An interval is half-open, $[a,b)$, and repeated timestamps remain multiple arrivals. Complete and incomplete calendar days are distinguished before extraction. Missing boundary days are rejected or reported rather than silently interpolated.

For each approved active window $A=[a_0,a_1)$, the hourly active-period grid is constructed using explicit zero counts. Counts outside $A$ are audited but are not copied into micro-window partitions or same-day autoregressive lag features. The resulting active-period screen provides the proposed window, complete-day count, inside zero-slot proportion, outside-event proportion, and slot-level support audit.

The Seattle, Olist, and London screening results are summarized in Table 1.

| Dataset | Observation period | Hourly active window $A$ | Complete days | Inside zero-slot proportion | Outside-event proportion |
|:--|:--|:--|--:|--:|--:|
| Seattle Public Library physical checkouts | January-June 2019 | [09:00,19:00) | 178 | 0.0433 | 0.0395 |
| Olist Brazilian e-commerce orders | January-June 2018 | [07:00,24:00) | 179 | 0.00756 | 0.0496 |
| London Fire Brigade incident arrivals | January-June 2024 | [00:00,24:00) | 180 | 0.00116 | 0.0000 |

Table 1 gives an exploratory description of the recurring activity support. Olist and London cover more of the daily clock than the 10-hour Seattle window, while Seattle and London have different event bases and dispersion behavior. The London approved interval is the full day, so it does not isolate a specific recurring partial-day operational window.

No zero-inflated or hurdle model is fitted in these examples. The active-window screening is used to localize the operational daily period rather than to infer a latent zero-generating process outside the approved window.

### 4.1.2 TSEDA-style intensity inspection

The normalized counts are represented on the approved active-period grid before micro-window pooling. A base-grid count trajectory separates three quantities that should not be interchanged:

1. the direct hourly count;
2. the mean active-period intensity aggregated to a candidate $W$; and
3. the fitted count-scale mean $\hat\mu_i$ returned by the GPy Poisson-Laplace GP.

For candidate micro-window width $W=q\Delta$, the empirical table reports

$$
Y_{d,k}^{(W)}=\sum_{j=kq}^{(k+1)q-1}C_{d,j},
$$

with no micro-window or lag crossing an inactive overnight period. Time series of the active-period counts can be exported as TSEDA-style daily tables or as midpoint-versus-intensity series. The complete-day export begins at the first full day and ends at the last full day in the selected horizon. Omitted prefix or suffix days are retained as boundary metadata.

In subsequent manuscript figures, plots should preserve the hour-of-day coordinate and identify any change in $W$ with its effective operational unit. A table or figure should not appear to compare hourly residuals directly with 10-hour or 17-hour counts unless it has first aggregated or redistributed the predictions to the common base-resolution grid described in Section 2.4.

## 4.2 Rolling $(H^*,W^*)$ dynamics and regime diagnostics

### 4.2.1 Native rolling recommendation

At each rolling origin, every candidate horizon $H$ and candidate width $W$ is evaluated independently. Candidate pairs first pass boundary, event-rate, zero-proportion, alignment, and coverage gates. They are then fitted and validated through the selected Markov order and GPy Poisson-Laplace GP. Residual Pearson dispersion determines the Poisson or moment-based NB branch.

The native operational policy selects the narrowest model-valid $W$. Among horizons supporting that width, it applies the configured shorter-horizon preference. A previous increment's selected $H$, $W$, Markov order, GP hyperparameters, or model family is not carried into the next increment.

The Seattle and Olist overview used candidate horizons of 14 and 30 days and candidate widths of 1,2,5, and 10 hours. The London H1 run used the same two horizons and an expanded candidate-width grid that included 1,2,5,10,12, and 17 hours. It evaluated the first two one-day increments beginning on February 16 and February 17 for each dataset.

| Dataset | Increment start | Native $H^*$ | Native $W^*$ | Model family | Selected Markov order | Status |
|:--|:--|:--|--:|:--|--:|:--|
| Seattle Public Library | 2019-02-16 | 14 days | 1 hour | Negative Binomial | 2 | Recommended |
| Seattle Public Library | 2019-02-17 | 14 days | 1 hour | Negative Binomial | 1 | Recommended |
| Olist Retail | 2018-02-16 | 14 days | 1 hour | Negative Binomial | 2 | Recommended |
| Olist Retail | 2018-02-17 | 14 days | 1 hour | Negative Binomial | 1 | Recommended |
| London Fire Brigade | 2024-02-16 | 14 days | 1 hour | Poisson | 2 | Recommended |
| London Fire Brigade | 2024-02-17 | 14 days | 1 hour | Poisson | 0 | Recommended |

The last column is an execution-status field and should remain separated from model-family reporting. The Olist increment returned a recommended result with model family `negative_binomial` and a selected Markov order of 1. In a final typeset table, both model family and status should contain a single unambiguous value; no extra question-marked or placeholder text should remain.

These first two increments demonstrate the central rolling behavior. Although the same $H^*$ and $W^*$ were selected on adjacent origins, the Markov order changed across increments and the fitted model was re-estimated rather than inherited. Overlapping increments are observations in a prequential operational series, not independent replicates.

### 4.2.2 Largest-valid-$W$ illustration

The package-native policy is not identical to an exploratory largest-window ranking. For illustration, the overview notebook re-evaluates the model-valid candidate pairs and selects the largest valid width. At tied widths, the shorter-horizon preference is applied.

| Dataset | Increment start | Illustrative $H$ | Largest valid $W$ | Model family | Selected Markov order |
|:--|:--|:--|--:|:--|--:|
| Seattle Public Library | 2019-02-16 | 30 days | 10 hours | Negative Binomial | 0 |
| Seattle Public Library | 2019-02-17 | 30 days | 10 hours | Negative Binomial | 0 |
| Olist Retail | 2018-02-16 | 30 days | 17 hours | Negative Binomial | 0 |
| Olist Retail | 2018-02-17 | 30 days | 17 hours | Negative Binomial | 0 |
| London Fire Brigade | 2024-02-16 | 30 days | 12 hours | Poisson | 0 |
| London Fire Brigade | 2024-02-17 | 30 days | 12 hours | Poisson | 0 |

The Seattle valid widths were 1, 2, 5, and 10 hours. The Olist valid widths were 1 and 17 hours. For London, valid model candidates in the executed grid included 1, 2, and 12 hours. The largest valid choices must be labeled as notebook illustrations rather than as package-native recommendations. The native recommendation for these examples remained $W=1$ hour under $H=14$ days for all three datasets.

### 4.2.3 Audit proportions

For a longer rolling application, the increment audit should report the proportions of:

* suitability-failed increments;
* boundary or coverage-failed increments;
* Fano-equidispersed Poisson increments;
* residual-overdispersed negative-binomial increments;
* underdispersed increments; and
* `no_reliable_pair` increments.

A no-reliable-pair fraction is not the same as an NB-fallback fraction. It is present only if every candidate fails all required boundary, suitability, coverage, fit, residual, tail, or variance-validation gates. The corresponding rejection audit should remain paired with its increment origin.

With only two consecutive examples, a stable model-family proportion cannot be estimated. The first empirical application reports change in the Markov order and model-valid width, while longer rolling runs provide the denominator needed for valid proportions.

## 4.3 Out-of-sample benchmark comparison

### 4.3.1 Prequential evaluation horizon, predictive simulation, and benchmark set

Each 6-month dataset supplies an initial historical burn-in pool ensuring full support for $H_{\max}=30$ days from origin $r=1$. It is followed by a pre-specified contiguous $R=30$-day ($s_R=1$) out-of-sample evaluation block. Each rolling benchmark experiment evaluates $R = 30$ consecutive daily increments ($s_R = 1$) per dataset, yielding 30 held-out operational days and $30 \times |A|/\Delta$ base-grid observations (300 hourly slots for Seattle, 510 for Olist, and 720 for London). This one-month daily-stepping design is motivated by three considerations:

1. **Tracking per-block regime and dispersion switching:** Because every origin $b_r$ re-evaluates candidate $(H,W)$ gates, blocked-day Markov lag selection, and post-GP Pearson dispersion $\hat\phi_P$ from scratch---testing for equidispersion first before falling back to negative-binomial dispersion---an individual stream is not locked into a single model family across time. Advancing by $s_R = 1$ captures exact day-by-day transitions in $(H_r^*, W_r^*)$, lag order $p_r^*$, and switches between tighter Poisson variance bounds ($\widehat V_{\mathrm{Poisson}}$) during calm periods and tail-corrected NB bounds ($\widehat V_{\mathrm{tight}}(M)$) during volatile bursts across four full weekly cycles.
2. **Computational tractability under stateless re-estimation:** Re-estimating GP hyperparameters, blocked-day cross-validation, and conditional complete-day bootstrap variance bounds at every origin incurs cubic GP training cost; $R = 30$ consecutive origins per dataset preserves full daily selection fidelity without prohibitive runtime.
3. **Cross-stream and within-stream stratification:** Evaluating Seattle Public Library, Olist, and London Fire Brigade across 30 origins each provides natural contrast between predominantly NB-routed and predominantly Poisson-routed operational streams while generating empirical branch-switching proportions for stratified PIT and coverage diagnostics.

Because consecutive rolling origins overlap by $H_r^* - 1$ days, daily Energy Score differentials $d_r = \operatorname{ES}_r^{(A)} - \operatorname{ES}_r^{(B)}$ exhibit serial correlation. Pairwise Diebold--Mariano statistics are therefore computed using Newey--West heteroskedasticity- and autocorrelation-consistent (HAC) variance estimators combined with the Harvey--Leybourne--Newbold (HLN) small-sample modification for $R = 30$ origins, serving as comparative diagnostics rather than independent-replicate $p$-values.

Finally, predictive intervals and discrete scoring rules cannot be evaluated from the GPy latent posterior alone. The latent posterior omits discrete count sampling noise ($\operatorname{Var}(Y_i \mid \mu_i)=\mu_i$) and excess quadratic dispersion ($\alpha\mu_i^2$) when the NB branch is active. Separating the single GPy Poisson-Laplace fit per origin from vectorized Monte Carlo sampling ($f_i^{(m)}\rightarrow\mu_i^{(m)}\rightarrow Y_i^{(m)}$) yields discrete predictive PMFs and CDFs for Randomized PIT, Logarithmic Score, and multivariate Energy Score evaluation.

A benchmark study must train each method only through increment origin $b_r$ and evaluate it on the next held-out complete day. The day advances by $s_R = 1$, and all methods use the same approved active window and common base-resolution target grid.

The benchmark set is:

1. an empirical bin-wise Poisson or NB baseline, which tests the value of GP functional smoothing inside the approved active window;
2. a penalized spline or generalized additive count model, which tests the non-parametric intra-day comparison while requiring its own count or dispersion specification;
3. a fixed-horizon/fixed-window GP, which isolates the value of adaptive $(H,W)$ selection; and
4. an adaptive $(H,W)$ Poisson-only GP, which omits NB residual fallback and tests the coverage cost of forcing equidispersion.

The empirical bin-wise baseline can be fit as a Poisson or NB distribution in each active-period bin. It is not the same as the package's raw Fano statistic. The spline or GAM baseline provides a separately parameterized smooth intensity and uncertainty representation. The fixed GP holds $H_0$ and $W_0$ constant while still fitting the rolling Markov and GP structure. The Poisson-only variant retains model-valid Poisson candidates and forces or excludes overdispersed candidates according to a prespecified rule.

Each benchmark should use the same first and last full-day exclusions and the same base-resolution held-out observations. The benchmark's $H$ and $W$ must not be silently borrowed from a future held-out day.

### 4.3.2 Monte Carlo predictive evaluation

For a held-out count at position $i$, GPy provides the Laplace-posterior latent intensity $\hat f_i$ and uncertainty $\hat\sigma_{f,i}^{2}$. For $M$ Monte Carlo draws,

$$
f_i^{(m)}\sim\mathcal N(\hat f_i,\hat\sigma_{f,i}^{2}),
\qquad
\mu_i^{(m)}=\exp(f_i^{(m)}),
$$

and

$$
Y_i^{(m)}\sim\operatorname{Poisson}(\mu_i^{(m)})
$$

for an equidispersed candidate or

$$
Y_i^{(m)}\sim\operatorname{NB}(\mu_i^{(m)},\hat r)
$$

for an moment-based NB candidate. The empirical predictive CDF $F_Y$ and probability mass $p_i(Y_i)$ are then defined from the Monte Carlo count draws.

This procedure is necessary for Randomized PIT and discrete probabilistic scores. The implementation should not use a Gaussian CDF as a count predictive distribution. It should retain a fixed Monte Carlo draw seed for reproducible score comparisons and vary no model-selection parameter after the origin.

### 4.3.3 Calibration and proper scores

For held-out count $Y_i$, the randomized PIT is

$$
U_i=F_Y(Y_i-1)+V_i\{F_Y(Y_i)-F_Y(Y_i-1)\},
\qquad V_i\sim\operatorname{Uniform}(0,1).
$$

PIT histograms are reported both pooled and stratified by model branch: Poisson, negative binomial, underdispersed, and no-reliable-pair. A no-reliable-pair origin is reported in an exclusion/rejection table rather than assigned an artificial predictive distribution.

Empirical prediction interval coverage is

$$
\widehat C_{\eta}
=
\frac1N\sum_{i=1}^{N}
\mathbf 1\{L_{i,\eta}\le Y_i\le U_{i,\eta}\},
$$

for nominal $50\%$ and $90\%$ intervals. Coverage should be accompanied by mean interval width and the count of excluded predictions.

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

Rolling score differences are evaluated with Diebold-Mariano tests and Newey-West HAC standard errors. For score differences $d_r$, let $\hat V_{NW}=R^{-1}\hat\gamma_0+2R^{-1}\sum_{j=1}^{h}(1-j/(h+1))\hat\gamma_j$, $t_{DM}=\bar d/\sqrt{\hat V_{NW}}$, and $t_{HLN}=\sqrt{(R+1-2h)/R}\,t_{DM}$, with $h=1$ and $R=30$. Because consecutive increments overlap, these adjusted statistics are calibrated comparative diagnostics rather than independent-replicate $p$-values. Scores should be reported with the effective number of origins and the Monte Carlo run count.

### 4.3.4 Multimodal shape and variance reporting

Held-out days should be summarized by peak magnitude, peak timing, peak-to-trough contrast, lag-one Pearson residual autocorrelation, and 50%/90% curve coverage. Peak timing should be compared on the common hourly grid and should be declared undefined for a flat or sparse regime rather than assigned arbitrarily.

Variance reporting separates quantities by model branch. For a negative-binomial candidate, report:

* direct sample variance $S_Y^2$;
* NB conditional variance;
* NB total variance including functional mean variation;
* exact empirical tail-corrected bound;
* conservative tail-corrected bound; and
* population-bound status.

For a Poisson candidate, the model-adjusted total variance is

$$
\widehat V_{\mathrm{Poisson}}
=
\frac1n\sum_i\widehat\mu_i
+
\widehat{\operatorname{Var}}(\widehat\mu).
$$

The first term is the conditional Poisson variance and the second retains variation in the fitted intensity. No negative-binomial dispersion parameter or tail correction is applicable in this branch.

**Table 3A: Negative-Binomial variance reports.** The following largest-valid-$W$ illustrations are NB candidates.

| Dataset | Increment | $H$ | $W$ | Raw $F$ | Direct $S_Y^2$ | NB $\widehat V$ | Tight bound | Conservative bound | Tail count | Bootstrap status |
|:--|--:|:--|--:|--:|--:|--:|--:|--:|--:|:--|
| Seattle | 0 | 30 days | 10 h | 1361.69 | 22263613.90 | 125131196.36 | 179326903.37 | 188111251.60 | 1 | Computed |
| Seattle | 1 | 30 days | 10 h | 1202.77 | 19270871.68 | 156100490.60 | 223855996.48 | 235490963.95 | 1 | Computed |
| Olist | 0 | 30 days | 17 h | 5.842 | 1356.42 | 2906.96 | 3281.12 | 3361.08 | 1 | No positive dispersion replicates |
| Olist | 1 | 30 days | 17 h | 5.826 | 1352.94 | 2145.28 | 2349.70 | 2395.73 | 1 | No positive dispersion replicates |

The NB illustrations differ materially in scale, and therefore the values are not directly comparable across datasets or increments. The Seattle direct sample variance is many orders of magnitude larger than the Olist value. This reflects the dataset and window count scale, not a more or less severe dispersion mechanism by itself.

The raw Fano factors are overdispersed in all four NB rows. The NB total variance estimates and tail-corrected bounds exceed the direct sample variance because they include fitted conditional variation and, for NB candidates, an explicit tail/mean contribution. The two Olist bootstrap results did not produce positive-dispersion replicates, so those bound intervals must not be described as stable until the bootstrap behavior is investigated.

**Table 3B: Poisson variance reports.** London is reported under its native narrowest model-valid result, $H=14$ days and $W=1$ hour.

| Dataset | Increment | $H$ | $W$ | Raw $F$ | Direct $S_Y^2$ | Conditional Poisson variance $n^{-1}\sum_i\widehat\mu_i$ | Fitted-mean variance $\widehat{\operatorname{Var}}(\widehat\mu)$ | Total Poisson variance $\widehat V_{\mathrm{Poisson}}$ | Bootstrap status |
|:--|--:|:--|--:|--:|--:|--:|--:|--:|:--|
| London | 0 | 14 days | 1 h | 2.548 | 35.896 | 14.602 | 26.461 | 41.062 | Not computed |
| London | 1 | 14 days | 1 h | 2.559 | 36.131 | 14.284 | 26.006 | 40.290 | Not computed |

The London raw Fano factors are overdispersed, but the post-fit residual branch is Poisson. Thus the raw Fano statistic is not used as a Poisson variance bound. The model-adjusted Poisson variance is a conditional plus fitted-intensity decomposition and should not be replaced by a tail-corrected NB bound. The NB quadratic term $\alpha\mu^2$ is absent in this branch, so the Poisson variance construction is structurally tighter than a comparably parameterized NB construction when both are valid.

These tables are descriptive for their respective illustrative or native windows. They are not interchangeable: Table 3A uses largest-valid-$W$ Seattle/Olist examples, while Table 3B uses London's native narrowest-$W$ result. In final manuscript results, all variance rows should retain their original increment identity and should not silently substitute a largest-window estimate for the package-native $H^*,W^*$ recommendation.

### 4.3.5 Benchmark result status

The executed real-data increments establish active-window and rolling-selection behavior, but they do not yet provide a complete out-of-sample benchmark suite across all three datasets. In particular, Randomized PIT values, base-grid log scores, energy scores, benchmark Diebold-Mariano tests, and stratified shape diagnostics are not reported in the executed overview. These results should remain as outstanding validation requirements rather than inferred estimates.

A final benchmark table should include sample size, mean log score, mean energy score, 50%/90% coverage, interval width, PIT uniformity diagnostic, and score differences with HAC intervals for all four benchmark families. It should also include the proportion of no-reliable-pair origins and any candidate-specific rejection audit.

## 4.4 Sensitivity and robustness checks

### 4.4.1 Candidate horizon and width grids

The sensitivity analysis should repeat the real-data rolling workflow under:

* expanded and contracted candidate horizon grids;
* candidate widths aligned to administrative planning units;
* production minimum coverage $n_{\min}=30$ and explicit exploratory lower coverage; and
* fixed-horizon and fixed-window controls.

Changes in $H^*$ or $W^*$ should be reported as selection results, not as evidence that one grid is universally optimal. The candidate horizon grid is part of the statistical design and may exclude a true stable horizon that is not supplied.

For each dataset, the table should report the native $H^*$, $W^*$, model family, Markov order, direct sample variance, and tail-corrected bound. Grid changes should be evaluated using out-of-sample performance rather than in-sample Fano closeness alone.

### 4.4.2 Fano confidence level

The Fano confidence level should be varied over $c\in\{0.85,0.90,0.95\}$ while keeping the same active window, horizon grid, width grid, validation folds, and rolling origin. Lower confidence produces a wider or narrower acceptance funnel depending on the parameter convention and should be interpreted consistently with $L_F(c,n)$ and $U_F(c,n)$.

The sensitivity outputs should include:

* Poisson, NB, underdispersion, and no-reliable-pair proportions;
* selected $H^*$ and $W^*$ trajectories;
* average held-out RMSE or proper score when available;
* variance-bound stability; and
* bootstrap positive-dispersion support.

A sensitivity result is robust only if model family and selection changes are accompanied by predictive or variance-audit consequences. A change in Fano acceptance by itself is not sufficient evidence that the model should be relabeled.

### 4.4.3 Base-resolution and active-window sensitivity

The base-resolution analysis should assess whether one-hour and larger-hour grids lead to materially different results after the same active period is preserved. Counts at a coarser grid may merge within-day peaks, alter serial lag structure, and change the minimum number of complete windows.

The study should also vary the start and end time within explicitly justified uncertainty margins. Because the active-window screen is a proposal that requires approval, sensitivity at nearby boundaries should report event capture, outside-event inclusion, inside zero proportion, and downstream $H^*$ and $W^*$ changes.

### 4.4.4 Robustness and reporting

The final robustness report should distinguish:

* fixed seed and Monte Carlo uncertainty;
* complete-day versus window-level bootstrap results;
* active-window approval decisions;
* rolling origin overlap;
* confidence-level sensitivity; and
* population-tail assumptions.

Complete-day bootstrap estimates should be retained for variance uncertainty. Window-level bootstrap is inappropriate when it breaks within-day serial structure. Population tail bounds should not be reported as identified unless explicit assumptions have been supplied and examined.

## 4.5 Consolidated empirical interpretation

The empirical application demonstrates the implemented workflow on operational streams with recurring active periods and moderate-to-high daily count levels. It also exposes the distinction between the native selection policy and a coarser exploratory micro-window ranking. Seattle and Olist select an hourly native window and return NB model families in their first two executed increments. London also selects an hourly native window, but returns a Poisson designation. These are short two-increment illustrations rather than a characterization of long-run model stability.

The Seattle, Olist, and London results should be described as operational examples of the complete pipeline: active-window localization, independent candidate evaluation, GPy Poisson-Laplace GP/AR fitting, residual dispersion routing, tail-corrected variance reporting, and increment-local re-estimation. They should not be generalized to every operational domain or to exact mechanistic Poisson or gamma-Poisson interpretations.

The next empirical deliverable is a prequential benchmark run that is large enough to estimate PIT, proper-score, shape, and regime-stratified differences. Until that run is complete, the benchmark section is a validation protocol and the simulation and manuscript statements should not claim a measured empirical benchmark improvement.
