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
| `cbsem_losses.R`, `factor_losses.R`, `factor_chk.R`, `factor.R`, `sim3.R` | Composite backprop vs factor backprop: indicator-variance objectives, checks, data-set comparison, simulation |
| `hidden.R`, `hidden_hoc.R` | An unmeasured construct (no indicators) learned by composite and factor backprop; comparison with a higher-order construct |
| `cmb_endo.R` | Simulations: unmeasured method factor (common method bias) and unmeasured confounder (endogeneity) |
| `graph_losses.R`, `graph.R`, `graph_sim.R` | Graphs of empty constructs (hidden units, linear or nonlinear, fed by constructs or indicators); cross-validation and planted-effect simulation |
| `ecsi_iq.R` | ECSI with Image -> Quality added: full method comparison, original vs revised |
| `sim_population.R` | Populations and specifications shared by the simulations |
| `sim.R`, `sim_cb.R`, `simsum.R` | First simulation (composite vs common-factor population) |
| `sim2.R`, `sim2sum.R`, `sim2tab.R` | Extended simulation (heavy tails, omitted path, collinear blocks) |
| `results/` | Saved outputs and logs of the runs reported below |

## Findings

1. **Backprop is an engine, not an estimator.** With the matching loss it
   computes GSCA, a Mode-B-like solution (structural loss), a close
   approximation of Mode A (covariance criterion) and CB-SEM maximum
   likelihood (identical to lavaan on corporate reputation). Which loss to use
   is the same modelling decision as which SEM method to use.
2. **Composite or factor remains a real choice.** In a composite population
   the composite losses are nearly unbiased and PLSc / CB-SEM are biased at
   every sample size (about 0.13 to 0.19 per path); in a common-factor
   population the reverse holds (composites off by about 0.07, PLSc / CB-SEM
   about 0.004 at n = 1000). This holds under heavy tails (multivariate t,
   5 df) and with an omitted structural path. With collinear blocks all
   methods are close.
3. **Prediction barely separates the methods.** Every method is within about
   3.5% of the population-optimal rule at n = 100 and within about 1.7% from
   n = 300. Small samples favour Mode A and a GSCA-type loss; large samples
   favour the structural loss and Mode B.
4. **A cross-validated loss weight is not worth it.** Tuning lambda by inner
   cross-validation did not beat lambda = 1 (GSCA) on either data set.
5. **Simultaneous multi-outcome training.** The standard losses already train
   all outcomes jointly through shared weights. Explicit multi-outcome
   prediction losses help only for earliest-antecedent prediction on ECSI, and
   that gain is reproduced by re-estimating the prediction loadings of an
   ordinary PLS fit (`recal.R`), with no retraining.

6. **Composite backprop and factor backprop.** *Composite backprop* is the
   GSCA-type loss (constructs are weighted sums of indicators). *Factor
   backprop* is a common-factor model with unique variances fitted by least
   squares on the indicator covariances; it equals lavaan's ULS solution on
   corporate reputation. Maximising indicator variance with a composite
   (own block, or own block plus downstream indicators) does not give factor
   estimates: paths stay attenuated to about 0.84 of the truth in a factor
   population, exactly like PLS and GSCA. Only the model with unique variances
   recovers them (ratio 1.00), and it overstates paths by 7 to 9% when the
   population is a composite. The likelihood version is less stable under
   cross-validation than the least-squares version.

7. **Unmeasured constructs.** A construct with no indicators can be included
   and its values learned, provided it sits between antecedents and at least
   two outcomes (with one outcome it is only a relabelled regression). On
   corporate reputation a single unmeasured construct between the four
   drivers and COMP / LIKE is identified (one solution from eight starts),
   replaces eight paths by six, and loses almost no fit or predictive
   accuracy. Its values are a learned combination of measured scores: it
   carries no information beyond the measured indicators.

8. **Common method bias and endogeneity.** Both need the factor version; a
   composite cannot separate what it has no separate information about. An
   unmeasured method factor removes most of the bias when method variance is
   present and n is large, but it attenuates paths by about 10% when there is
   no method variance, and is noisier than no correction at n = 300. An
   unmeasured confounder recovers the true effect only when an instrument is
   in the model; without one the effect is not identified (same loss, any
   path value), and with a weak instrument it is very imprecise.

9. **Graphs of empty constructs.** A planted interaction and a planted omitted
   path are both found out of sample in simulation, with no false gain under a
   correct linear model. On the real data nonlinear hidden constructs add
   nothing (and overfit when less regularised); the extra information is in
   unspecified linear paths, above all Image -> Quality in ECSI (out-of-sample
   R2 of Quality 0.28 -> 0.57). Hidden units fed by raw indicators overfit
   badly on both data sets.

## Cautions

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
  in a composite population CB-SEM gave a usable fit in at most 10% of samples.
- The simulation uses one structural model with four constructs.
