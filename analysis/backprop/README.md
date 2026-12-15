# Backpropagation as an SEM estimator: analysis scripts

Supporting analyses for `demo("seminr-pls-backprop", package = "seminrExtras")`.
This folder is excluded from the package build. Run every script with this
folder as the working directory (`Rscript <script>.R`); `machinery.R` loads the
demo's functions so that there is one implementation.

## Files

| File | Purpose |
| --- | --- |
| `machinery.R`, `specs.R` | Demo functions; ECSI and corporate reputation specifications |
| `losses.R` | Trainer with pluggable losses: structural, measurement, log-det, indicator prediction (DA, EA, PLSpredict-consistent) |
| `losses2.R` | Second set of loadings used only for prediction; cross-validated loss weight |
| `harness.R` | Repeated k-fold cross-validation for any fitter |
| `audit1.R`, `audit1f.R`, `audit2.R`, `diag.R`, `chk2.R` | Gradient checks, multi-start checks, fixed-point equations, CB-SEM resample audit |
| `cbsem_bp.R` | CB-SEM maximum likelihood by backprop, compared with lavaan |
| `lam.R` | Sweep of the weight on the measurement loss (structural + lambda * measurement) |
| `multi.R`, `multi2.R`, `multi3.R`, `recal.R` | Multi-outcome losses on the two data sets |
| `cbsem_losses.R`, `factor_losses.R`, `factor_chk.R`, `factor.R`, `sim3.R`, `sim3tab.R` | Composite backprop vs factor backprop: indicator-variance objectives, checks, data-set comparison, simulation |
| `hidden.R`, `hidden_hoc.R` | An unmeasured construct (no indicators) learned by composite and factor backprop; comparison with a higher-order construct |
| `cmb_endo.R` | Simulations: unmeasured method factor, blind and anchored by marker items (common method bias), and unmeasured confounder (endogeneity) |
| `graph_losses.R`, `graph.R`, `graph_sim.R` | Graphs of empty constructs (hidden units, linear or nonlinear, fed by constructs or indicators); cross-validation and planted-effect simulation |
| `ecsi_iq.R` | ECSI with Image -> Quality added: full method comparison, original vs revised |
| `net_engine.R` | Cheap estimator for composite networks with empty constructs: paths and loadings solved in closed form inside the loss, BFGS on the weights only, all weights free in every fit; generator of data in which a fitted network is exactly true |
| `net_search.R` | The structured search: candidate places for an empty construct (between constructs, inside a block, product, tanh), the search-adjusted test, the mediator-reliability check, the report |
| `search_check.R` | Checks of the engine: gradient, same optimum as the demo's gradient descent, timing, generator, starting values |
| `search_sim.R`, `search_sim_tab.R` | Simulation of the search: false additions when nothing is there, recovery of planted structures |
| `search_data.R` | The search on ECSI and corporate reputation (`Rscript search_data.R 999 1`; `0` instead of `999` prints the saved reports again) |
| `search_confirm.R` | Added paths checked with standard PLS-SEM tools (seminr bootstrap, BIC, CVPAT) |
| `search_cv.R`, `search_cv_tab.R`, `search_figs.R` | Structure versus data: nested cross-validation of a ladder of models from the theory structure to models without constructs; forced additions; two figures |
| `sim_population.R` | Populations and specifications shared by the simulations |
| `sim.R`, `sim_cb.R`, `simsum.R` | First simulation (composite vs common-factor population) |
| `sim2.R`, `sim2sum.R`, `sim2tab.R` | Extended simulation (heavy tails, omitted path, collinear blocks) |
| `results/` | Saved outputs and logs of the runs reported below |
| `audit_checks/` | Scripts and outputs of five independent audits (code, statistics, theory, literature, insights). They were written in a scratch folder: some contain absolute paths that must be changed before they run |

## Findings

These findings were audited after they were first written (see
`audit_checks/`). Where an audit changed a statement, the corrected statement
is given here and the change is listed under "Corrections".

1. **Backprop is an engine, not an estimator.** With the matching loss it
   computes GSCA, a Mode-B-like solution (structural loss), a close
   approximation of Mode A and CB-SEM maximum likelihood (identical to lavaan
   on corporate reputation). Which loss to use is the same modelling decision
   as which SEM method to use. This is known: SEM by gradient methods and
   automatic differentiation is established, and GSCA is defined by this loss.
   The weight lambda = 1 on the measurement loss is not special. The
   solution satisfies `(theta_j S_jj - lambda S_jj^2) w_j = cov(X_j, z_j)`
   per block; lambda -> 0 gives a Mode-B-like solution and lambda -> infinity
   the first principal component of each block. Because the blocks here are
   close to one-dimensional, any lambda from about 0.25 to 4 gives almost the
   same weights and the same cross-validated error.
2. **Composite or factor remains a real choice.** In a composite population
   the composite losses are close to unbiased (mean absolute error of the
   median path 0.002 to 0.012 at n = 1000; GSCA's small bias does not vanish)
   and the factor-model estimators (PLSc, CB-SEM) are biased at every sample
   size. In a common-factor population the reverse holds (composites off by
   about 0.07, PLSc / CB-SEM about 0.004 at n = 1000). The same holds under
   heavy tails. With collinear blocks all methods are close. The bias of a
   factor-model estimator in a composite population is not a uniform
   inflation: per path the ratio to the truth runs from 0.07 to 1.63 (see
   finding 6). For the omitted-path scenario the statement is supported for
   PLSc only; CB-SEM converged in too few samples to say anything (see
   Cautions).
3. **Prediction barely separates the methods.** Every method is within about
   3.5% of the population-optimal rule at n = 100 and within about 1.7% from
   n = 300. Small samples favour Mode A and a GSCA-type loss; large samples
   favour the structural loss and Mode B. The excess error follows `a + b/n`
   closely: Mode B has a lower floor `a` and 1.4 to 1.9 times the variance
   term `b`, so the crossover is near n = 150 in a clean composite population
   and from about 470 to 1600 under a factor population or heavy tails
   (`audit_checks/insight/t4_crossover.R`). Bias and prediction are decoupled:
   PLSc has a path bias of 0.17 in the composite population and predicts
   within 0.02 points of the best method, so prediction cannot choose between
   a composite and a factor model.
4. **A cross-validated loss weight is not worth it.** Tuning lambda by inner
   cross-validation did not beat lambda = 1 on either data set. The choice of
   lambda among 0.25, 1 and 4 is noise on a flat curve (corporate reputation:
   1.2230, 1.2228, 1.2233). The only real effect is at lambda = 0 (structural
   loss alone) on corporate reputation (1.2365), and lambda = 0.05 already
   removes most of it.
5. **Simultaneous multi-outcome training.** The standard losses already train
   all outcomes jointly through shared weights. Explicit multi-outcome
   prediction losses help only for earliest-antecedent prediction on ECSI, and
   that gain is reproduced by re-estimating the prediction loadings of an
   ordinary PLS fit (`recal.R`), with no retraining. The gain has a simple
   source: it equals the squared total effects that the structural model
   omits. On ECSI that is Image -> Quality; once that path is in the model
   the gain disappears (finding 9).

6. **Composite backprop and factor backprop.** *Composite backprop* is the
   GSCA-type loss (constructs are weighted sums of indicators). *Factor
   backprop* is a common-factor model with unique variances fitted by least
   squares on the indicator covariances. It is ULS-SEM computed by gradients,
   not a new estimator: it equals lavaan's ULS solution on corporate
   reputation. Maximising indicator variance with a composite (own block, or
   own block plus downstream indicators) does not give factor estimates:
   paths stay attenuated in a factor population (per-path ratio to the truth
   0.77 to 1.02, mean 0.84), exactly like PLS and GSCA. Only methods that
   remove unique variance, by modelling it (factor backprop, CB-SEM) or by
   correcting for it (PLSc), recover the paths (ratio 0.98 to 1.02). In a
   composite population these methods are badly wrong path by path
   (`results/sim3tab.log`, n = 1000, truth 0.5, 0.3, 0.4, 0.2, 0.5):

   | Path | PLS Mode A | Composite backprop | Factor backprop | PLSc |
   | --- | --- | --- | --- | --- |
   | C1 -> C2 | 0.98 | 0.95 | 1.38 | 1.39 |
   | C1 -> C3 | 0.99 | 0.98 | 0.76 | 1.05 |
   | C2 -> C3 | 0.98 | 0.97 | 1.52 | 1.35 |
   | C2 -> C4 | 1.00 | 1.00 | 0.07 | 0.17 |
   | C3 -> C4 | 0.98 | 0.96 | 1.62 | 1.63 |

   (ratio of the median estimate to the truth). A true path of 0.2 is almost
   erased. On the two data sets the likelihood version was less stable under
   cross-validation than the least-squares version; in the simulation at
   n = 100 it is the other way round (least squares hit the iteration limit
   in 9.5% of composite-population samples, likelihood in none), so neither
   is uniformly the more stable.

7. **Unmeasured constructs.** A construct with no indicators can be included
   and its values learned, provided it sits between antecedents and at least
   two outcomes (with one outcome it is only a relabelled regression). This
   is reduced-rank regression (also known as extended redundancy analysis, and
   close to a MIMIC model without a disturbance); the rule that such a
   construct needs two or more emitted paths is known. The solution is
   identified up to scale and sign when the first singular value of the
   drivers-to-outcomes map is larger than the second. On corporate
   reputation a single unmeasured construct between the four drivers and
   COMP / LIKE gives one solution from eight starts, replaces eight paths by
   six, and loses almost no fit or predictive accuracy. Its values are a
   learned combination of measured scores: it carries no information beyond
   the measured indicators, and its meaning is fixed by the outcomes chosen
   (interpretational confounding). Compared with a higher-order construct:
   with the first-stage scores held fixed, it is exactly the second stage of
   a two-stage Mode B higher-order construct; the fitted versions differ only
   because composite backprop trains the lower-order weights at the same
   time. The correlation of 0.99 between the two is weak evidence on its own
   (an equal-weight sum of the drivers correlates 0.987, and random positive
   weights give a median of 0.96); the weights are the informative comparison
   (0.49 / 0.34 / 0.13 / 0.18 learned, close to Mode B), and so is the
   correlation after removing the equal-weight sum (0.79 to 0.91). A single
   construct is a mild simplification, not the truth: the test of rank one
   rejects at p = 0.033 (second canonical correlation 0.16).

8. **Common method bias and endogeneity.** Both need the factor version; a
   composite cannot separate what it has no separate information about.

   *Method bias* (`results/cmb_endo.log`, 200 replications, 6 starts per fit).
   A *blind* method factor (loads on every substantive item, nothing else
   measures it) is not a usable correction. With no method variance it is
   not identified at all: it still reports an average method loading of 0.27
   to 0.30 where the truth is 0. With method variance it is close to
   unbiased in the median, but 9 to 13% of path estimates have the wrong
   sign, 12 to 21% of samples end at a boundary, and its median absolute
   error (0.07 to 0.12) is worse than PLS with no correction (0.04 to 0.07)
   in five of six cells. It is only reasonable with unequal method loadings
   at n = 1000. A method factor anchored by four *marker* items (items that
   measure only the method) works: ratio to the truth 0.99 to 1.01, no
   wrong signs, the method loading is recovered (0.03 to 0.06 at truth 0;
   0.40 at 0.40; 0.375 at 0.375), the precision equals that of the plain
   factor model, and it has the smallest or equal-smallest error in five of
   six cells (0.026 to 0.051; at n = 300 with unequal loadings PLS is
   smaller, 0.037 against 0.051). So the information has to come from the
   design (marker items), not from the estimator.

   PLS with no correction looks good under method variance in this
   simulation (ratio 1.04 to 1.09) only because attenuation and inflation
   nearly cancel at these loadings; per path the ratios run from 0.94 to
   1.27, and with smaller true paths the inflation reaches 1.6
   (`audit_checks/insight/t1_cmb.R`).

   *Endogeneity.* An unmeasured confounder (a covariance between the
   disturbances of X and Y) recovers the true effect only when an instrument
   is in the model: with a strong instrument the median is 0.30 (truth
   0.30) against 0.39 for PLS and 0.46 for the plain factor model, but the
   estimate is two to four times as variable, so at n = 300 its absolute
   error is about the same as PLS and the correction pays only in larger
   samples. With a weak instrument it is very imprecise. Without an
   instrument the effect is not identified by any loss that uses only
   covariances (same loss, X -> Y anywhere from -0.02 to 0.63).
   Instrument-free approaches that use non-normality (Gaussian copula) exist
   and were not tested here; they are known to be fragile.

9. **Graphs of empty constructs.** A planted interaction and a planted omitted
   path are both found out of sample in simulation, with no false gain under a
   correct linear model. Linear hidden units cannot add anything beyond
   direct paths (this can be proved); only nonlinear units can. On the real
   data nonlinear hidden constructs add nothing, but this is a weak
   statement: the weight decay shrinks the hidden units to almost zero, and
   the smallest effect the comparison could detect is about 0.04 in R2 per
   outcome. With less decay they overfit. The extra information is in
   unspecified linear paths, above all Image -> Quality in ECSI (out-of-sample
   R2 of Quality 0.28 -> 0.57; far beyond what searching nine candidate paths
   produces by chance: |t| 13.5 against a largest null value of 4.1). Hidden
   units fed by raw indicators overfit badly on both data sets. Three
   qualifications apply to Image -> Quality:
   - It was found by searching, so it is exploratory. The standard ECSI
     model has no such path.
   - Image and Quality are barely distinct in these data (HTMT 0.93), and
     Expectation, the specified mediator, is poorly measured (alpha 0.45).
     With a mediator this unreliable a direct path appears even under full
     mediation: it would vanish at a mediator reliability of 0.375, and the
     estimate is 0.46. The path is a solid predictive fact for composites,
     and not an established structural claim.
   - The factor-model methods do not confirm it (CB-SEM scaled difference
     test p = 0.36; PLSc bootstrap interval -1.45 to 3.24), because the
     factor model already has these three constructs correlated above 0.98.

   "Upstream" inputs include constructs at the same level, so the direction
   of some reported unspecified paths (corporate reputation COMP -> LIKE) is
   arbitrary. The corporate reputation path QUAL -> CUSA (0.31) halves under
   the published Mode B weights (0.15, t = 1.6) and should not be reported
   as a finding.

## Corrections made after the audits

- **Withdrawn:** "an unmeasured method factor attenuates paths by about 10%
  when there is no method variance". The model is not identified in that
  case; the 10% was produced by the starting values.
- **Withdrawn:** "factor backprop overstates paths by 7 to 9% in a composite
  population". That was an average of large errors with opposite signs; see
  the table in finding 6.
- **Withdrawn:** "PLS is unbiased under common method variance". At the
  simulated loading (0.4) attenuation from measurement error and inflation
  from the shared method nearly cancel on average (per-path ratios 0.94 to
  1.27). With other loadings or path sizes they do not.
- **Weakened:** the unmeasured construct "is" a higher-order construct
  (finding 7), nonlinear constructs "add nothing" (finding 9), and Image ->
  Quality as a model improvement (finding 9).
- **Code:** `hidden.R` ordered its gradient correctly only in the C locale
  (fixed; results unchanged); `fit_reflective` trained twice (fixed; results
  unchanged).

## Cautions

- **Many tests.** The logs contain about 860 p-values. After a Holm
  correction only the Image -> Quality improvement on ECSI survives; no
  improvement over PLS survives on corporate reputation. The paired
  cross-validated test is conservative for "better" and has very little
  power to detect a small real path (power 0.06 where an in-sample t-test has
  0.46), so "no gain out of sample" is weak evidence of absence. Differences
  below about 0.1 to 0.4% of RMSE (ECSI) or 1% (corporate reputation) cannot
  be detected.
- Under the log-det, earliest-antecedent and single-target losses some paths
  are not identified (different starts give the same loss and different
  paths). Their direct-antecedent results in `results/multi.log` are artefacts;
  use `multi3.R` (paths refitted by OLS) and the EA results only.
- `sim.R` scores every replication of a cell on one shared test set, so its
  small prediction differences are not reliable; `sim2.R` draws a fresh test
  set per replication and supersedes it for prediction.
- The ECSI common-factor model is empirically under-identified on `mobi`
  (factor correlations near 1, standardized paths outside +/-1, a nearly flat
  likelihood). Neither lavaan's nor the backprop solution is admissible there.
- CB-SEM and PLSc results are conditional on usable fits. With an omitted path
  in a composite population CB-SEM gave a usable fit in at most 10% of
  samples, and the share falls as n grows (10%, 4.5%, 1%). This is not a
  small-sample problem: the population itself has no admissible factor
  solution (a factor correlation of 1.03). PLSc predictions are missing in
  many replications of the same cells.
- The default gradient-descent trainer does not converge at lambda = 25; use
  BFGS there. One of 20 starts in `results/cbsem_bp.log` reached a degenerate
  likelihood (F = -2.5e10) and is reported there as "best"; ignore the
  min/max rows of that table.
- The simulation uses one structural model with four constructs.

## Related work

Most of what is here is known in another form. GSCA and GSCA_M / IGSCA
(Hwang and Takane; Hwang et al.) for the composite loss and its factor
extension; PLSc (Dijkstra and Henseler) and factor-based PLS (Kock) for
disattenuation; reduced-rank regression, extended redundancy analysis
(Takane and Hwang) and MIMIC for the unmeasured construct; Richardson et al.
(2009) and Chin et al. (2012) on the unmeasured method factor; Maydeu-Olivares
et al. (2019) and MIIV-2SLS on instruments in SEM; Cho et al. (2022) on
prediction-oriented specification search in GSCA; universal structure
modelling (2008) and neural-network ERA (2022) for nonlinear structural
parts; Henseler and Schuberth (2024) on composite models. These references
were collected by a literature search and should be verified before they are
cited.
