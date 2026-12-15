## Appendix A: Numerical Illustration of Fano-Guided Variance Bounding

This table is an idealized local-stationarity benchmark in which the short horizon $H^*=7$ achieves raw Fano equidispersion. It shows the upper-bound variance savings available when equidispersion holds relative to global NB pooling; empirical streams with persistent within-block burstiness additionally invoke the post-GP NB tail-corrected bound $\widehat V_{\mathrm{tight}}(M)$ from Section 2.3.6. To illustrate why selecting a locally equidispersed macro-horizon $H$ yields a strictly tighter variance bound than pooling across non-stationary regimes under an overdispersed specification, consider an operational active interval of 16 hours per day (e.g., $[07:00, 23:00)$) with $K_A=8$ complete base-resolution slots of width $W = 2$ hours. Suppose the local expected demand is $\mu = 20$ arrivals per micro-window—squarely within the moderate-count regime ($\mu < 100$) where Gaussian approximations degrade—and the Fano acceptance test is evaluated at confidence level $c = 0.90$ ($\alpha_{\text{test}} = 0.10$) with minimum window coverage $n_{\min}=30$.

Across a multi-month observation period, gradual non-stationary drift in daily arrival rates induces global overdispersion when all operational days are pooled together. Under a global Negative Binomial specification with dispersion parameter $\alpha = 0.25$, the population Fano factor and variance inflate quadratically with $\mu$:

$$F_{\text{OD}} = 1 + \alpha\mu = 1 + 0.25(20) = 6.00, \qquad \text{Var}_{\text{OD}}(N) = \mu(1 + \alpha\mu) = 120.00 \quad (\text{SD} = 10.95).$$

Now consider evaluating candidate macro-horizons $H \in \{2, 7, 14, 28, 60\}$ days, yielding $n=H\lfloor K_A/q\rfloor$ pooled observations per candidate block:

* **When $F = S^2/\bar{N} \in [L_F(c,n-1), U_F(c,n-1)]$ (Poisson Equidispersion Accepted):** Excess dispersion is statistically indistinguishable from zero ($\hat{\alpha} = 0$), and count variance at scale $W$ is bounded linearly by the upper $\chi_{n-1}^{2}$ acceptance limit, $\text{Var}_{\text{Pois}}(N) \le U_F(c,n-1)\mu$.
* **When $F > U_F(c,n-1)$ (Poisson Rejected $\rightarrow$ Overdispersed NB Regime):** Between-day regime mixing inflates empirical variance, requiring an explicit Negative Binomial dispersion estimate $\hat{\alpha}=\frac{\sum_i\{(Y_i-\hat\mu_i)^2-\hat\mu_i\}}{\sum_i\hat\mu_i^2}$. This yields a point variance estimate $\widehat{\text{Var}}_{\text{NB}}(N) = \mu(1 + \hat{\alpha}\mu) = F\mu$ and an upper 90% sampling bound of $F \cdot U_F(c,n-1)\mu$.

| Candidate Horizon ($H$) | Pooled Windows ($n=H\lfloor K_A/q\rfloor$) | 90% $\chi_{n-1}^{2}$ Band $[L_F(c,n-1), U_F(c,n-1)]$ | Sample Fano ($F$) | Active Variance Regime | Implied $\hat{\alpha}$ | Valid Variance Bound | Implied SD ($\sqrt{\text{Var}}$) |
| :--- | :---: | :---: | :---: | :--- | :---: | :---: | :---: |
| $H = 2$ days | 16 | $[0.484,\; 1.666]$ | 1.02 | **Rejected** ($n<n_{\min}=30$) | — | 33.33 *(under-powered)* | 5.77 |
| **$H = 7$ days** | **56** | **$[0.708,\; 1.333]$** | **1.05** | **Accepted ($H^*$): Poisson** ($U_F(c,n-1)\mu$) | **0** | **26.66** | **5.16** |
| $H = 14$ days | 112 | $[0.790,\; 1.231]$ | 1.08 | **Accepted: Poisson** ($U_F(c,n-1)\mu$) | 0 | 24.61 | 4.96 |
| $H = 28$ days | 224 | $[0.849,\; 1.161]$ | 1.35 | **Rejected $\rightarrow$ Overdispersed NB** | 0.0175 | 27.00 *(point)* / 31.02 *(90% upper)* | 5.20 / 5.57 |
| $H = 60$ days | 480 | $[0.896,\; 1.109]$ | 2.40 | **Rejected $\rightarrow$ Overdispersed NB** | 0.0700 | 48.00 *(point)* / 53.23 *(90% upper)* | 6.93 / 7.30 |
| Full Pool | All | — | 6.00 | **Global Overdispersed NB** | 0.2500 | 120.00 | 10.95 |

### Key Takeaways

1. **Insufficient Sample Power ($H = 2$):** Although the arrival process is locally stationary over two days ($F = 1.02$), the small sample count ($n=16<n_{\min}=30$) fails the coverage threshold and produces a wide $\chi_{15}^{2}$ upper bound ($U_F(c,15)=1.666$), leaving insufficient observations to resolve a multi-modal intensity curve.
2. **Regime-Mixing Inflation ($H \ge 28$):** Expanding $H$ across multi-week demand shifts introduces between-day variance $\text{Var}_d(\mu_d) > 0$, pushing $F$ above the tightening $\chi_{n-1}^{2}$ acceptance funnel ($1.35 > 1.161$ at $H = 28$; $2.40 > 1.109$ at $H = 60$). Modeling these blocks requires estimating $\hat{\alpha} > 0$, driving the variance bound sharply upward toward the global overdispersed baseline ($120.00$).
3. **Optimality of the Fano-Selected Horizon ($H^* = 7$):** Applying the shortest-horizon tie-break among Fano-accepted candidates selects $H^* = 7$ days, bounding micro-window variance at $26.66$ ($\text{SD} = 5.16$). This achieves a **77.8% variance reduction** (and a **52.9% reduction in predictive standard deviation**) relative to the global overdispersed model without introducing nuisance dispersion parameters, while preserving the Negative Binomial fallback ($\hat{\alpha} > 0$) for increments where no equidispersed horizon exists.
