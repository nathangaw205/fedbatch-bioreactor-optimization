# Fed-Batch Bioreactor Feed Optimization (MATLAB)

Modeling an *E. coli* fed-batch bioreactor and optimizing its glucose feeding schedule to maximize product yield under glucose and dissolved-oxygen constraints.

## Summary

Fed-batch operation is the standard way to produce biologics (recombinant proteins, vaccines, antibodies), and the feeding strategy strongly affects yield. This project builds an ODE model of a fed-batch culture with substrate inhibition and oxygen limitation, then uses numerical optimization to find the feed profile that maximizes total product over 24 hours.

**Key result:** under the same glucose and oxygen limits, the optimized feed produced about **112 g** of product, compared with about **76 g** for the best exponential feed (+47%) and about **42 g** for the best constant feed (+165%). The optimized feed works by keeping dissolved oxygen near its limit for most of the run, while the simpler strategies leave much of the oxygen transfer capacity unused.

> All parameters are illustrative (typical order-of-magnitude values for *E. coli*) and were **not fitted to experimental data**. The results demonstrate the method, not predictions for a real reactor.

## Model

Five states: biomass X, glucose S, product P, dissolved oxygen DO, and liquid volume V.

| Process | Equation |
|---|---|
| Growth (Haldane substrate inhibition x oxygen limitation) | mu = mu_max * S / (Ks + S + S^2/Ki) * DO / (Ko + DO) |
| Product formation (Luedeking-Piret) | dP/dt = (alpha*mu + beta)*X - (F/V)*P |
| Biomass | dX/dt = mu*X - (F/V)*X |
| Glucose (growth + maintenance, feed, dilution) | dS/dt = -(mu/Yxs + ms)*X + (F/V)*(Sf - S) |
| Oxygen (transfer - uptake - dilution) | dDO/dt = kLa*(DOsat - DO) - (mu/Yxo)*X*1000 - (F/V)*DO |
| Volume | dV/dt = F |

Main parameter values: mu_max = 0.5 1/h, Ks = 0.1 g/L, Ki = 50 g/L, Ko = 0.2 mg/L, Yxs = 0.5 g/g, alpha = 0.3, beta = 0.01, kLa = 400 1/h, feed glucose Sf = 300 g/L. Initial state: X = 0.5 g/L, S = 5 g/L, V = 5 L. See the script for the full list.

## Optimization method

- **Decision variables:** 10 piecewise-constant feed rates over 24 h (one per 2.4 h interval), each between 0 and 1 L/h, with total feed volume limited by the reactor's free volume.
- **Objective:** maximize total product (P x V, in grams) at 24 h.
- **Constraints:** glucose S <= 20 g/L and DO >= 1 mg/L, enforced as smooth quadratic penalties on the time integral of the violation (weights 20 and 300).
- **Solver:** `fminsearch` (base MATLAB, no toolbox) on a sine-transformed variable that keeps feed rates inside their bounds, with 3 starting points and one restart each. The best start is kept. Loose ODE tolerances are used during the search (`ode15s`, RelTol 1e-4) and tight ones for the final simulation (RelTol 1e-6).
- **Baselines:** the best constant feed (a 1-D scan refined with `fminbnd`) and the best exponential feed F(t) = F0*exp(g*t) (2 parameters, `fminsearch`). Both are scored with the same penalized objective as the optimized profile, so the comparison uses identical rules.
- **Runtime:** about 25 s for the main optimization; the full script, including the DOmin sweep, takes a few minutes.

## Results

| Strategy | Total product (g) | Max glucose (g/L) | Min DO (mg/L) |
|---|---|---|---|
| Batch (all 5 g/L glucose at the start) | 6.89 | n/a | n/a |
| Constant feed, limits ignored (0.8x free volume) | 111.20 | 75.7 | 0.12 |
| Best constant feed (0.024 L/h) | 42.25 | 6.6 | 0.89 |
| Best exponential feed (F0 = 0.019 L/h, g = 0.072 1/h) | 76.15 | 6.1 | 0.90 |
| **Optimized piecewise feed** | **111.87** | **5.5** | **0.97** |

Gain of the optimized feed: +165% over the best constant feed and +47% over the best exponential feed. The optimized run used 1.83 L of the 5 L free volume.

![Main results](Figure_1%20biofed%20reactor%20final.png)
![Dissolved oxygen](Figure_2%20biofedreactor%20final.png)
![Sensitivity](Figure_3%20biofedreactor%20final.png)
![DOmin trade-off](Figure_4%20biofed%20reactor%20final.png)
### Yield vs. oxygen limit

The optimization was repeated for several minimum-DO limits (glucose still capped at 20 g/L):

| DOmin (mg/L) | 0 | 0.5 | 1 | 2 |
|---|---|---|---|---|
| Best total product (g) | 141.2 | 122.3 | 111.9 | 94.1 |

![DOmin trade-off](fig4_DOmin_tradeoff.png)

Requiring DO >= 1 mg/L costs about 21% of the yield compared with no oxygen limit, and raising the limit from 1 to 2 mg/L costs a further 16%. The curve flattens, so the first part of the oxygen margin is the most expensive. Each point comes from only 2 optimizer starts and the starts differed by up to about 6% at DOmin = 0.5, so each value is uncertain by a few percent.

### Interpretation

- **Oxygen is the bottleneck.** Biomass grows, so oxygen demand rises, but oxygen transfer (kLa) is fixed. After about 8 h the optimized run sits close to the 1 mg/L limit, meaning it uses nearly all available oxygen transfer capacity. The glucose limit never binds.
- **The baselines leave oxygen unused.** With the best constant feed, DO stays around 5 mg/L after 7 h; with the best exponential feed it drifts from about 5 down to 2 mg/L. Both are held back by having too few degrees of freedom to feed gently early and harder later.
- **Why exponential feeding underperforms here (a likely explanation, not tested directly).** Exponential feeding suits a culture growing at a roughly constant specific rate. Here oxygen transfer caps total consumption, so biomass grows roughly linearly after about 7 h, which matches the gentle ramp the optimizer chose.
- **The early oxygen dip is shared.** All strategies dip to about 0.9-1.0 mg/L near 6.3 h. This comes from the initial 5 g/L glucose charge consuming oxygen quickly, not from the feed, so the baselines' minimum DO values reflect this dip.
- **Glucose stays near zero** after about 7 h: the process is carbon-limited, with cells consuming glucose as fast as it is added.
- **Sensitivity (fixed optimal profile, +/-20% per parameter):** product is most sensitive to the yield coefficients Yxs (about -19% / +15%) and alpha (about +/-15%), moderately to beta (about +/-5%) and kLa (about -6% on the low side), and essentially insensitive to Ks, Ki and maintenance, since glucose stays far below the inhibition range. This tests the robustness of one fixed profile, not how the true optimum would shift if the parameters changed and the feed were re-optimized.

## Limitations

- Parameters are illustrative and not fitted to experimental data.
- Constraints are soft penalties, so they are slightly violated: the optimized run reaches a minimum DO of 0.97 mg/L (limit 1.0), and the baselines reach about 0.9 mg/L. Raising the penalty weights tightens this at some cost in yield.
- The optimized profile has 10 free parameters, while the baselines have 1 or 2, so part of its advantage is simply flexibility. A fairer test would give the baselines more freedom (for example, a delayed start or a two-stage feed).
- `fminsearch` is derivative-free and sensitive to its starting point: one of the three random starts ended in a heavily penalized region (objective -2567), and the other two differed by about 5%. Multi-start reduces but does not eliminate the risk of a local optimum, so the reported value is a good solution rather than a proven global optimum.
- The DOmin sweep uses only 2 starts per point, so individual points are uncertain by a few percent.
- The model has no acetate overflow, temperature or pH effects, cell death, or dependence of oxygen transfer on volume and agitation.

## Future work

- Fit the kinetic parameters to published *E. coli* or CHO fed-batch data (`lsqnonlin`).
- Add acetate overflow metabolism, a major real-world limit in *E. coli* processes.
- Use a finer feed grid (20 intervals) and, with the Optimization Toolbox, `fmincon` with hard nonlinear constraints.
- Test richer baselines (two-stage or delayed exponential feeds) and more optimizer starts.
- Cross-check the model in a second tool (Python or COPASI).

## How to run

1. Requires MATLAB R2018b or newer. No toolboxes needed.
2. Put `fedbatch_optimization.m` in a folder and run it.
3. It prints the comparison values, shows figures, and saves PNG files and `fedbatch_results.mat` to the current folder.
4. Settings at the top: `nStarts` (1 for quick tests, 3 for final runs), `runDOsweep` (set to `false` to skip the DOmin study and shorten the run), the constraint limits `Smax` and `DOmin`, and the penalty weights `wS` and `wDO`.

## Files

- `fedbatch_optimization.m`: model, optimizer, baselines, plots, sensitivity analysis, DOmin sweep
- `phase_a_batch.m`: batch-only baseline simulation
- `fig1_fedbatch_optimization.png`, `fig2_oxygen.png`, `fig3_sensitivity.png`, `fig4_DOmin_tradeoff.png`: result figures
