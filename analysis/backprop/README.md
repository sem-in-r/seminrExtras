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
| `net_search.R` | The structured search: candidate places for an empty construct (between constructs, inside a block, product, tanh), the heteroskedasticity-robust and search-adjusted test, the mediator-reliability check, the report |
| `search_check.R` | Checks of the engine: gradient, same optimum as the demo's gradient descent, timing, generator, starting values, heteroskedasticity factor |
| `search_tanh.R` | How well a tanh construct is fitted: what two informed starting points miss, on the real data and on simulated data |
| `search_sim.R`, `search_sim_tab.R` | Simulation of the search: false additions when nothing is there (also with unequal residual variance, with common factors, with coarse skewed items), recovery of planted structures (paths, a construct without indicators, an undirected link, a second dimension, an interaction, a saturating effect) |
| `search_sim_recheck.R` | Re-runs chosen data sets of a finished simulation with the current code and the same seeds (used after the correction of the heteroskedasticity factor) |
| `search_data.R` | The search on ECSI and corporate reputation (`Rscript search_data.R 999 1`; `0` instead of `999` prints the saved reports again); switches for the sensitivity runs are described in the file. The sensitivity runs are kept as logs (`results/search_data_*.log`) |
| `search_confirm.R` | Additions checked with standard PLS-SEM tools (seminr bootstrap, BIC, CVPAT): added paths, and a second dimension as a split of its block |
| `search_cv.R`, `search_cv_tab.R`, `search_figs.R` | Structure versus data: nested cross-validation of a ladder of models from the theory structure to models without constructs; forced additions; the figures |
| `search_cv_parts.R` | What each addition chosen by the search is worth out of sample, one at a time (same folds) |
| `sim_population.R` | Populations and specifications shared by the simulations |
| `sim.R`, `sim_cb.R`, `simsum.R` | First simulation (composite vs common-factor population) |
| `sim2.R`, `sim2sum.R`, `sim2tab.R` | Extended simulation (heavy tails, omitted path, collinear blocks) |
| `results/` | Saved outputs and logs of the runs reported below |
| `audit_checks/` | Scripts and outputs of five independent audits (code, statistics, theory, literature, insights). They were written in a scratch folder: some contain absolute paths that must be changed before they run |

### Commands behind findings 10 and 11

```sh
Rscript search_check.R       > results/search_check.log     # checks of the engine
Rscript search_data.R 999 1  > results/search_data.log      # the search on both data sets, 5 to 10 minutes each
Rscript search_confirm.R 1   > results/search_confirm.log   # cross-checks with seminr's tools
Rscript search_tanh.R        > results/search_tanh.log      # starting points of a tanh construct
Rscript search_sim.R 80 3 79 > results/search_sim.log       # simulation, about 3.5 hours on three cores
SIM_OUT=results/search_sim_ordinal.rds    Rscript search_sim.R 80 3 79 null_ordinal
SIM_OUT=results/search_sim_saturation.rds Rscript search_sim.R 80 3 79 saturation
SIM_TANH_STARTS=10 SIM_N=250 SIM_OUT=results/search_sim_saturation_tanh10.rds Rscript search_sim.R 40 1 79 saturation
Rscript search_sim_tab.R [results file]   # tables of a simulation file (results/search_sim*_tab.log)
Rscript search_cv.R 3 1 239 10 ecsi > results/search_cv_ecsi.log   # 45 to 60 minutes per data set on one core
Rscript search_cv.R 3 1 239 10 corp > results/search_cv_corp.log
Rscript search_cv_tab.R   > results/search_cv_tab.log
Rscript search_cv_parts.R > results/search_cv_parts.log
Rscript search_figs.R                     # the three figures in results/
```

The search itself needs base R and seminr only. `search_cv.R` also needs the
`ranger` package for the random forest. The results of the search, of its
simulation and of the cross-validation do not depend on the number of cores
(every data set and every generated data set has its own seed).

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
   arbitrary. The size of the corporate reputation path QUAL -> CUSA depends
   on how QUAL is weighted: 0.31 with Mode A weights; with the published
   Mode B weights 0.15 (t = 1.6) when the weights are held at the theory
   model's values and all four drivers are controlled, and 0.28 (t = 3.2)
   when PLS re-estimates the weights with the path in the model. Finding 10
   shows why: the QUAL indicators that drive CUSA are not the ones that
   drive COMP and LIKE.

10. **A structured search for empty constructs: how many does the data
    support, and where?** (`net_engine.R`, `net_search.R`, `search_*.R`)

    *Answer.* ECSI: one, a direct path Image -> Quality. Corporate
    reputation: two, a direct path QUAL -> CUSA and a second dimension
    inside the QUAL block, and the two describe one thing. No construct
    without indicators, no product term and no other nonlinear construct is
    supported on either data set. In sample, the theory's own structure
    delivers 88.7% (ECSI) and 94.5% (corporate reputation) of the variance
    that the final models explain. Finding 11 has the out-of-sample
    account.

    *Question.* Finding 9 put a fixed graph of empty constructs into the
    model. Here they are added one at a time, in a fixed order of places, and
    every addition has to pass a test. The result is a count and a location:
    this many empty constructs, in these places, carry systematic variance.

    *Places.* Four stages, from the most to the least interpretable.

    | Stage | Place | What is tried | In SEM terms |
    | --- | --- | --- | --- |
    | A | between constructs | a missing path; one construct without indicators that is fed by upstream constructs and feeds two or more outcomes; an undirected link between two outcomes of the same level | omitted path; omitted mediator; correlated disturbances |
    | B | inside a block | a second weighted sum of the block's indicators | the block does not act through one dimension (the proportionality constraint of a composite fails) |
    | C1 | nonlinear, named | product or square of two predictors of an outcome | moderation, quadratic effect |
    | C2 | nonlinear, general | a tanh construct fed by the predictors of an outcome | any other smooth nonlinearity |

    *Estimation: all weights free, and cheap.* Every candidate network is
    estimated with all weights free; nothing is held at the scores of the
    previous model. Paths and loadings are least-squares solutions, so they
    are solved in closed form inside the loss, and the optimiser (BFGS with
    the exact gradient) only moves the weights. Without product or tanh
    constructs the data enter only through the correlation matrix of the
    indicators, so a fit costs the same at any sample size. The estimator
    ends at the same loss as the demo's gradient descent (13.46759508 on
    ECSI, 14.01413563 on corporate reputation, equal to all printed digits;
    scores within 3e-5).
    Gradient descent needs 0.3 to 0.4 s; a re-estimation of the whole network
    after a modification needs 7 to 9 ms (`results/search_check.log`). One
    search on real data is 26,000 to 29,000 such re-estimations and takes 5
    to 10 minutes on one core.

    *Test.* The gain of a candidate is n times the drop of the fitted
    criterion, in units of the residual variance of the outcomes it feeds.
    For one new path at fixed scores this is n times the squared partial
    correlation, the usual score statistic. Three steps turn it into a test
    that is valid for a search.

    1. *Robust to unequal residual variance.* Every gain is divided by its
       own heteroskedasticity factor: the mean squared residual with every
       case weighted by its leverage in the new directions, over the plain
       mean (the ratio of White's robust variance to the usual one; 1 if the
       residual variance is constant). On ECSI the factors of the candidate
       paths run from 1.1 to 5.3: plain gains overstate the evidence by up
       to that much.
    2. *Chance level from data in which the current model is exactly true.*
       Such data are generated from the fitted network by a wild bootstrap
       of the whole network: residuals keep their size and get random signs,
       and the endogenous constructs and their indicators are rebuilt from
       them. The network and every candidate are re-estimated, weights free,
       on every generated data set.
    3. *One p-value per stage, adjusted for the search.* The best candidate
       of a stage is ranked among the best candidates of the same stage in
       the generated data sets. Before that, every candidate is put on a
       common scale by its own chance level, with a BIC penalty per
       parameter (stages A and C1) or by its own chance mean and standard
       deviation (stages B and C2). A stage adds its best candidate if this
       p-value is at most 0.0125 (0.05 / 4 stages) and then looks again. So
       the whole search adds anything at all to a true model in at most 5%
       of data sets. A best candidate with 0.0125 < p <= 0.05 is reported as
       "suggestive only" and is not added.

    *Does the test keep its promise?* (`search_sim.R`: five constructs with
    four indicators each, theory C1 -> C2, {C1, C2} -> C3, C3 -> C4, C3 -> C5;
    79 generated data sets per test; `results/search_sim*_tab.log`.)

    Nothing is there to find. How often does the whole search add anything?
    The target is at most 5%.

    | Population | n = 250 | n = 500 | With 5% per stage instead: n = 250 | n = 500 |
    | --- | --- | --- | --- | --- |
    | The theory is exactly true | 3.4% (SE 1.0) | 5.6% (1.8) | 16.6% | 18.1% |
    | ... and the residual variance depends on an exogenous construct | 5.0% (1.7) | 2.5% (1.7) | 18.1% | 16.2% |
    | ... and the residual variance depends on the outcome's own predictor | 5.6% (1.8) | 1.2% (1.2) | 17.5% | 13.8% |
    | ... and every item is recorded on a skewed 10-point scale | 8.1% (2.2) | 5.0% (2.4) | 20.6% | 22.5% |

    The search keeps its 5% for continuous items, with and without unequal
    residual variance: over these three populations and both sample sizes
    it added something in 40 of 960 data sets (4.2%). With coarse items it
    is at 5 to 8%; the excess is squares, which pick up the small curvature
    that a bounded scale produces. A rule of 5% per stage, which looks
    natural, adds something to a true model in 14 to 23% of data sets.

    One population is different in kind: the theory is true for common
    factors, and the composites carry measurement error. A composite model
    then *must* show direct paths around a mediator, and the search finds
    them more often the worse the mediator is measured: in 10.0% (SE 2.4)
    of data sets when every block has a reliability of 0.74, and in 35.0%
    (5.3) when the mediator's is 0.46 (n = 250). At n = 500 it is 13.8%
    (3.9) and 71.2% (5.1): the rate grows with the sample size, because
    for the composites these paths are real. They are true statements
    about the composites and false ones about the constructs; the mediator
    check below is for telling them apart.

    Something is there to find (80 data sets each at n = 250 and 40 at
    n = 500; planted effects of 0.25 to 0.3 in standardized units, roughly
    5 to 9% of the variance of an outcome). The first four columns are for
    n = 250.

    | Planted structure | Found | Found, and nothing else added | Found or "suggestive" | Nothing added | Found at n = 500 |
    | --- | --- | --- | --- | --- | --- |
    | A missing path | 71% | 70% | 91% | 28% | 100% |
    | A construct without indicators, fed by two constructs, feeding two outcomes | 76% | 74% | 76% | 3% | 98% |
    | An undirected link between two outcomes | 80% | 78% | 91% | 19% | 95% |
    | A second dimension inside a block | 64% | 64% | 79% | 34% | 95% |
    | An interaction | 74% | 71% | 88% | 14% | 93% |
    | A saturating effect (only the tanh stage can find it), two starting points | 28% | 28% | 38% | 71% | 50% |
    | The same, twelve starting points (40 of the same data sets) | 40% | 40% | 65% | 58% | not run |

    At n = 250 the stages for paths, dimensions and products find a
    planted structure in 64 to 80% of data sets, and at n = 500 in 93 to
    100% (in the right place and alone in 83 to 98%). When the construct
    without indicators is missed at n = 250, the search adds one or two of
    the single paths it is made of (21% of data sets). With the planted
    interaction in the model at n = 500, something else was added as well
    in 4 of 40 data sets, mostly a square. The tanh stage is far weaker
    than the others; see below. These rates are a lower bound for the
    applications, which use 999 generated data sets per test instead of 79
    (with 79, an addition needs a statistic larger than in every generated
    data set).

    *Result on ECSI: one addition, between constructs*
    (`results/search_data.log`; 999 generated data sets per test).

    | Stage | Best candidate | Gain | Robust gain | Chance level | p, search-adjusted | Decision |
    | --- | --- | --- | --- | --- | --- | --- |
    | A, step 1 | Image -> Quality | 106.6 | 46.2 | 1.0 | .001 | added |
    | A, step 2 | Quality -> Complaints | 11.2 | 7.8 | 1.1 | .035 | suggestive only |
    | B | second dimension of Quality | 13.4 | 10.5 | 5.9 | .343 | nothing |
    | C1 | Image x Satisfaction -> Loyalty | 7.1 | 6.6 | 1.2 | .218 | nothing |
    | C2 | tanh construct -> Loyalty | 26.4 | 16.7 | 9.3 | .353 | nothing |

    The data support exactly one addition, the direct path Image -> Quality
    (R2 of Quality 0.309 -> 0.606; sum of R2 over the six outcomes 2.345 ->
    2.643). No block needs a second dimension and nothing nonlinear is
    supported. Started from a theory that already contains Image -> Quality,
    the search adds nothing (Quality -> Complaints again suggestive only,
    p = .034).

    The best construct without indicators (fed by Image, Expectation and
    Quality, feeding Value, Complaints and Loyalty) has a robust gain of
    14.0 against a chance level of 5.8, which is p = .02 on its own, before
    the adjustment for the search. It costs 5 parameters, and it is an echo
    of the suggestive path: with Quality -> Complaints in the model, the
    best remaining candidate of this kind is at chance (6.2 against 5.7,
    p = .41; `results/search_data_lenient.log`). The same happens on
    corporate reputation (see "Calibrated or naive?" below).

    *Result on corporate reputation: two additions, both about the QUAL
    block.*

    | Stage | Best candidate | Gain | Robust gain | Chance level | p, search-adjusted | Decision |
    | --- | --- | --- | --- | --- | --- | --- |
    | A, step 1 | QUAL -> CUSA | 18.2 | 11.7 | 1.0 | .004 | added |
    | A, step 2 | COMP <-> LIKE | 8.7 | 5.3 | 1.0 | .140 | nothing |
    | B, step 1 | second dimension of QUAL | 47.0 | 36.8 | 11.1 | .001 | added |
    | B, step 2 | second dimension of CSOR | 6.2 | 5.0 | 3.7 | .756 | nothing |
    | C1 | LIKE x CUSA -> CUSL | 10.5 | 11.4 | 1.1 | .240 | nothing |
    | C2 | tanh construct -> COMP | 30.6 | 23.1 | 14.5 | .163 | nothing |

    The data support two additions: the direct path QUAL -> CUSA (R2 of CUSA
    0.293 -> 0.331) and a second dimension inside the QUAL block (R2 of COMP
    +0.035, of CUSA +0.046; sum of R2 over the four outcomes 2.028 ->
    2.146). Nothing nonlinear is supported.

    The two additions describe one thing. The two weighted sums of a block
    are not identified one by one. What is identified is the weighted sum of
    the QUAL indicators that each outcome's equation uses. For COMP and LIKE
    these are nearly the same variable (correlation 0.92). For CUSA it is a
    different one (correlation 0.41 with the sum for COMP):

    | Indicator (wording from `?corp_rep_data`) | Weight for COMP | for LIKE | for CUSA |
    | --- | --- | --- | --- |
    | qual_1 products/services are of high quality | 0.37 | 0.11 | -0.39 |
    | qual_6 a reliable partner for customers | 0.56 | 0.31 | -0.27 |
    | qual_7 a trustworthy company | 0.24 | 0.14 | -0.10 |
    | qual_8 I have a lot of respect for the company | 0.16 | 0.09 | -0.07 |
    | qual_2 an innovator rather than an imitator | -0.04 | 0.08 | 0.25 |
    | qual_3 good quality for money | 0.04 | 0.26 | 0.52 |
    | qual_4 the services offered are good | -0.22 | 0.04 | 0.48 |
    | qual_5 customer concerns are held in high regard | 0.10 | 0.28 | 0.49 |

    Perceived competence follows the reputation items (quality, reliability,
    trust). Satisfaction follows the items about what the customer gets
    (value for money, service, being listened to). One composite cannot
    carry both. This is the proportionality constraint of a composite
    (Franke, Preacher and Rigdon 2008) failing for this block. It is also
    why the size of QUAL -> CUSA depends on how QUAL is weighted (finding 9).
    The second dimension exists only together with the path: tested from the
    theory model, where QUAL feeds only COMP and LIKE, it is not significant
    (p = .17 on its own, .64 search-adjusted; `results/search_data_stagesB.log`).

    *How much do the decisions depend on choices in the procedure?*
    (`results/search_data*.log`; 999 generated data sets per test.)

    | Variant | ECSI | Corporate reputation |
    | --- | --- | --- |
    | As reported | Image -> Quality | QUAL -> CUSA and a second dimension of QUAL |
    | Products and squares of all upstream constructs, not only of an outcome's own predictors | the same | the same |
    | Weight of the measurement part of the loss 0.25 instead of 1 (weights tied less to their block) | the same; Quality -> Complaints is no longer suggestive (p = .060) | the same; QUAL -> CUSA passes with p = .011, close to the limit of .0125 |
    | 5% per stage instead of 1.25% | Quality -> Complaints is added as well (p = .035) | the same |
    | The theory already contains the added path | nothing is added | the second dimension of QUAL is added (p = .001) |
    | tanh stage with 12 starting points per fit instead of 2 | nothing is added (p = .35) | nothing is added (p = .38) |

    Every variant gives the same count and the same places, with one
    exception that the rule is designed to produce: at 5% per stage the
    suggestive path of ECSI is added. The simulation above shows what that
    rule costs (a false addition in 14 to 23% of data sets when the theory
    is exactly true).

    *The tanh stage is the weak one, and it needs many starting points.*
    (`search_tanh.R`, `results/search_tanh.log`.) A network with a tanh
    construct has several local optima, and the search fits such a construct
    from two informed starting points. That is not enough:
    - On the final models, 30 random starts find a better fit than the two
      informed starts for 3 of the 6 tanh candidates on ECSI (for example a
      gain of 9.0 against 3.1 for Value) and for 2 of the 4 on corporate
      reputation (17.1 against 9.5 for CUSA).
    - The final corporate reputation model was reached by two routes (with
      QUAL -> CUSA found by the search, or given in the theory). The same
      tanh construct for COMP got a gain of 30.6 on one route and 21.7 on the
      other, because the starting points depend on how the two weighted sums
      of QUAL happen to be rotated.
    - In simulated data with a planted saturating effect (n = 250, expected
      gain 19.9) the two informed starts reach a mean gain of 9.9. Ten more
      random starts reach 16.5, exactly what a start at the truth reaches, in
      30 of 30 data sets.

    The test is valid with any number of starts, because the generated data
    sets are fitted in the same way as the observed data. What two starts
    cost is power. On the same 40 simulated data sets (n = 250) the planted
    saturating effect is added in 9 with two starts and in 16 with twelve
    (22.5% against 40%; added or suggestive: 15 against 26). The price is
    time: such a search takes 78 s instead of 14 s.
    `run_search(..., tanh_starts = 10)` adds ten random starts to every fit
    of a tanh construct, on the observed and on the generated data. On the
    real data the stage was run both ways and adds nothing either way (last
    row of the table above). The simulation of false additions and the
    cross-validation of finding 11 used two starts.

    *Free weights or fixed scores?* For a single path both can be computed.
    Letting all weights move adds 1 to 7% to the gain (Image -> Quality 106.6
    against 105.5 at fixed scores; Image -> Value 4.20 against 3.93; QUAL ->
    CUSA 18.2 against 17.5), and no construct's scores move by more than a
    correlation of 0.9997 with their former values. On these data a
    fixed-score test of single paths would have decided the same. The free
    weights are still the right default. They cost 7 to 9 ms per fit. The
    generated data sets get the same treatment, so the test is valid either
    way. And a shared construct or a second dimension has no fixed-score
    version, because there the weights are what is estimated. With weights
    that are less tied to their block the difference is larger: under the
    published Mode B weighting of corporate reputation, QUAL -> CUSA is 0.20
    with the weights held at the theory model's values and 0.28 when PLS
    re-estimates them with the path in the model.

    *Calibrated or naive?* Read against the usual chi-square limits, the plain
    gains flag 7 of the 11 between-construct candidates on ECSI and 4 of 10 on
    corporate reputation. The search-adjusted test adds one each. Two
    examples of what the difference is made of:
    - ECSI, Value -> Loyalty: gain 8.8, a naive p of .003. Its
      heteroskedasticity factor is 5.25, so the robust gain is 1.7, and 1.0
      is the chance level. The residuals of Loyalty are simply much larger
      where Value is extreme.
    - Corporate reputation: a construct without indicators, fed by the four
      drivers and feeding CUSA and CUSL, has a gain of 27.4 with 5
      parameters (p = .002 on its own), and ATTR -> CUSA one of 5.2. Once
      QUAL -> CUSA is in the model these fall to 7.8 (p = .35) and 1.2.
      They were echoes of one signal.

    *A missing path, or a poorly measured mediator?* A composite model shows
    a direct path around a mediator that is measured with error, even when
    the mediation is complete. For every added or suggested path the report
    gives the reliability of the mediator at which the path would vanish, and
    the coefficient that remains when the mediator is corrected at its
    estimated reliability (rho_A).

    | Path | Coefficient | Mediator: reliability at which the path vanishes / its rho_A | Coefficient after correction |
    | --- | --- | --- | --- |
    | Image -> Quality (added) | 0.63 | Expectation: 0.38 / 0.46 | 0.31 |
    | Quality -> Complaints (suggestive) | 0.29 | Satisfaction: 0.80 / 0.79 | -0.04 |
    | QUAL -> CUSA (added) | 0.31 | COMP: no possible value / 0.79; LIKE: 0.70 / 0.84 | 0.24 |

    Measurement error in Satisfaction accounts for all of the suggestive path
    Quality -> Complaints, for about half of Image -> Quality and for about a
    quarter of QUAL -> CUSA. The check corrects the mediators only and takes
    source and target as measured. It can clear a path; it cannot convict
    one. In the simulation with common factors and complete mediation
    the check errs on the cautious side. At n = 250 the added paths had
    vanishing reliabilities of 0.50 on average where the mediator's alpha
    was 0.73, and of 0.31 where it was 0.43 (at n = 500: 0.59 against 0.72,
    and 0.40 against 0.48). So the check cleared few of them: a path that
    gets added is one that came out large. Correcting the mediator at its
    alpha still shrank them, from 0.19 and 0.21 to 0.13 at n = 250 and from
    0.14 and 0.17 to 0.07 and 0.06 at n = 500. The correction removes a
    third to two thirds of a path that is not there for the constructs,
    and not all of it.

    *Do the standard PLS-SEM tools agree?* (`results/search_confirm.log`:
    seminr bootstrap with 2000 resamples, BIC of the outcome's equation,
    CVPAT with 10 folds x 10.)

    | Addition | PLS coefficient (t) | BIC of the outcome, without -> with | CVPAT loss of the outcome, without -> with (p) |
    | --- | --- | --- | --- |
    | ECSI: Image -> Quality | 0.63 (11.7) | -82.7 -> -216.6 | 2.39 -> 1.91 (< .001) |
    | ECSI: Quality -> Complaints (suggestive) | 0.31 (3.2) | -71.7 -> -78.4 | 3.79 -> 3.64 (.21) |
    | Corporate reputation: QUAL -> CUSA | 0.32 (4.0) | -102.2 -> -114.6 | 0.99 -> 0.95 (.16) |

    All three tools agree on Image -> Quality. For the two weaker paths the
    in-sample tools (t, BIC) say yes and CVPAT does not confirm, which is
    what a small effect looks like (CVPAT has little power for small paths,
    see Cautions). QUAL -> CUSA has a side effect that shows what the second
    dimension means: with the path in the model the prediction of COMP gets
    worse (CVPAT loss 1.208 -> 1.214, p < .001). One QUAL composite now has
    to serve COMP, LIKE and CUSA, and leaning towards CUSA costs COMP.

    The second dimension has a PLS-SEM form: split the block along the
    profile. QUALa = qual_2 to qual_5 (what the customer gets), QUALb =
    qual_1 and qual_6 to qual_8 (reputation); the two parts correlate 0.78.

    | PLS path (bootstrap t) | to COMP | to LIKE | to CUSA |
    | --- | --- | --- | --- |
    | QUALa, what the customer gets | -0.01 (-0.2) | 0.21 (2.8) | 0.47 (6.3) |
    | QUALb, reputation | 0.44 (5.9) | 0.19 (2.5) | -0.21 (-2.3) |

    R2 of COMP 0.609 -> 0.629 and of CUSA 0.328 -> 0.372. BIC improves for
    COMP and CUSA and worsens for LIKE. The CVPAT loss over all outcomes
    falls from 1.401 to 1.383 (p = .040). The split was chosen on the same
    data, so these numbers are optimistic. But an ordinary PLS-SEM model with
    the block split reproduces almost all of what the two weighted sums found
    (R2 of CUSA 0.372 against 0.377, of COMP 0.629 against 0.637).

    *Does it fit the current method?* Yes, as an evaluation step after
    `estimate_pls()`, in the role that modification indices have in CB-SEM,
    with three differences: it works for composites, it re-estimates the
    weights for every candidate, and its p-value is for the whole search.
    - A path or a product found by the search is ordinary PLS-SEM. It can be
      written in the seminr syntax (`paths()`, `interaction_term()`),
      re-estimated, and checked with the usual tools as above.
    - A second dimension has a PLS-SEM counterpart: the block split into two
      constructs along the reported profile.
    - A construct without indicators and a tanh construct have no PLS-SEM
      counterpart. They need the gradient-based estimator. Neither was
      supported on these data.
    - The search needs only base R (`optim`; `parallel` for more than one
      core): 180 lines for the estimator (`net_engine.R`) and about 390 for
      the search (`net_search.R`). seminr supplies the data and the two
      model specifications. It exists as the scripts in this folder; nothing
      was added to the package.

11. **Structure versus data: what does the theory's structure cost in
    prediction, and what do more empty constructs buy?** (`search_cv.R`,
    `search_cv_tab.R`, `search_cv_parts.R`, `search_figs.R`;
    `results/search_cv_tab.log`, `results/search_cv_parts.log`)

    *Answer.* The structure costs almost nothing. Out of sample, the
    theory's 12 or 13 paths predict the outcomes about as well as models
    with no structure at all (every possible path, every indicator on its
    own, a random forest). On corporate reputation they are level (mean R2
    0.488 against 0.492, 0.487 and 0.486). On ECSI the theory falls short in
    exactly one place, the one the search finds: 0.348, and 0.397 with Image
    -> Quality, against 0.397, 0.397 and 0.388. More empty constructs buy
    little. The first forced addition on ECSI and the first two on corporate
    reputation help out of sample; every further one raises the in-sample R2
    and lowers the out-of-sample R2.

    *Design: a ladder from structure to data.* Every rung predicts each
    outcome's scale score (the mean of its indicators) from observed data
    measured upstream of it, and every rung drops one restriction of the
    theory. All rungs are scored by 10-fold cross-validation, repeated 3
    times. The search is not run once and then scored: it is repeated from
    the start inside each of the 30 training folds (239 generated data sets
    per test), so its out-of-sample R2 is an honest number for the
    procedure.

    | Rung | What predicts an outcome | Size of the predictor side, ECSI / corporate reputation |
    | --- | --- | --- |
    | Theory | the constructs the theory names, one weighted sum per block | 12 / 13 paths |
    | Theory + search | the same, plus what the search adds in the training fold | on all cases: 13 paths / 14 paths and a second weighted sum of QUAL |
    | All paths | every upstream construct | 21 / 21 paths |
    | All paths, predictive weights | every upstream construct, and a block's weights no longer have to represent the block | 21 / 21 paths and a second set of weights |
    | Indicators, ridge | every upstream indicator on its own (no constructs) | 86 / 97 coefficients |
    | Indicators, random forest | the same indicators, no linearity | not countable |

    *Result: mean R2 over the outcomes.*

    | Rung | ECSI, out of sample | ECSI, in sample | Corporate reputation, out of sample | Corporate reputation, in sample |
    | --- | --- | --- | --- | --- |
    | PLS-SEM (Mode A), theory structure | 0.346 | 0.363 | 0.488 | 0.501 |
    | Theory (composite network, free weights) | 0.348 | 0.365 | 0.488 | 0.502 |
    | Theory + search (search repeated in every fold) | 0.392 | 0.413 | 0.490 | 0.532 |
    | Theory + the additions of finding 10, kept fixed | 0.397 | 0.413 | 0.500 | 0.532 |
    | All paths | 0.397 | 0.427 | 0.492 | 0.515 |
    | All paths, predictive weights | 0.396 | 0.440 | 0.468 | 0.524 |
    | Indicators, ridge | 0.397 | 0.451 | 0.487 | 0.539 |
    | Indicators, random forest | 0.388 | 0.848 | 0.486 | 0.895 |

    Read the in-sample and the out-of-sample column of a data set against
    each other. In sample, every step down the ladder looks better (ECSI:
    0.365 for the theory, 0.413 with the search, then 0.427, 0.440, 0.451
    and 0.848). Out of sample
    the ladder is flat. On ECSI it is flat from the second rung on (0.392
    to 0.397, forest 0.388): the 12 paths of the theory plus one added path
    predict exactly as well as a ridge regression with 86 coefficients. On
    corporate reputation it is flat from the first rung on: 0.488 for the
    theory and 0.487 for the ridge regression with 97 coefficients. The
    best rung there is the theory with the two additions of finding 10
    (0.500). That row is optimistic by construction, because the test cases
    helped to choose its additions; it shows what exactly these additions
    are worth.

    *What each addition is worth, one at a time* (kept fixed and re-estimated
    in every training fold; `results/search_cv_parts.log`).

    | Addition, in the order added | Gain in mean R2, in sample | out of sample | The outcomes it changes, in sample -> out of sample |
    | --- | --- | --- | --- |
    | ECSI: Image -> Quality | +0.048 | +0.049 | Quality +0.289 -> +0.294 |
    | Corporate reputation: QUAL -> CUSA | +0.009 | +0.007 | CUSA +0.038 -> +0.032 |
    | Corporate reputation: second dimension of QUAL | +0.021 | +0.005 | COMP +0.036 -> +0.018; CUSA +0.046 -> +0.012; LIKE +0.004 -> -0.012 |

    The two paths keep out of sample what they show in sample. The second
    dimension of QUAL keeps a quarter: half of its gain for COMP, a quarter
    for CUSA, and it costs LIKE a little. It passed its test at p = .001
    (finding 10). Significant and useful are different questions.

    As a procedure the search does well on ECSI (+0.044 over the theory) and
    gains almost nothing on corporate reputation (+0.002). The reason is
    power, not error. With 310 training cases instead of 344 it adds QUAL ->
    CUSA in 18 of the 30 folds and lists it as "suggestive only" in 11 more.

    *Where the theory falls short* (out-of-sample R2 per outcome).

    ![ECSI: out-of-sample R2 of every outcome under the theory, the theory plus the search, and the best model without constructs](results/search_ledger_ecsi.png)

    ![Corporate reputation: out-of-sample R2 of every outcome under the theory, the theory plus the search, and the best model without constructs](results/search_ledger_corp.png)

    In the figures the dark dot is the search as a procedure (repeated in
    every training fold). The table adds the additions of finding 10 kept
    fixed.

    | Outcome | Theory | Theory + search | Theory + additions of finding 10, fixed | Best model without constructs |
    | --- | --- | --- | --- | --- |
    | ECSI: Expectation | 0.235 | 0.214 | 0.236 | 0.290 (forest) |
    | Quality | 0.280 | 0.574 | 0.574 | 0.568 (ridge) |
    | Value | 0.307 | 0.309 | 0.308 | 0.316 (ridge) |
    | Satisfaction | 0.664 | 0.663 | 0.663 | 0.676 (ridge) |
    | Complaints | 0.278 | 0.270 | 0.278 | 0.284 (ridge) |
    | Loyalty | 0.322 | 0.322 | 0.322 | 0.333 (forest) |
    | Corporate reputation: COMP | 0.582 | 0.590 | 0.598 | 0.627 (forest) |
    | LIKE | 0.537 | 0.535 | 0.525 | 0.533 (forest) |
    | CUSA | 0.282 | 0.286 | 0.326 | 0.310 (ridge) |
    | CUSL | 0.550 | 0.549 | 0.550 | 0.511 (ridge) |

    The last column takes the better of ridge and forest for every outcome,
    which favours it. Against this benchmark the theory delivers 85% on ECSI
    (49% for Quality, 81% for Expectation, 97 to 98% for the other four
    outcomes) and 98% on corporate reputation. With the additions of finding
    10 it delivers 97% and 101%. Three places deserve a remark.
    - *ECSI, Expectation.* A random forest is ahead of every linear rung
      (0.290 against 0.21 to 0.24). The difference is not distinguishable
      from noise (p = .25, paired over cases). The tanh stage of the search
      looks for exactly this: with twelve starting points its best candidate
      on ECSI is a tanh construct from Image to Expectation, and it is not
      supported (p = .35, finding 10).
    - *Corporate reputation, COMP.* A random forest on the 21 indicators of
      the drivers is ahead of the theory by 0.046 (p = .005, approximate,
      and one of 28 such comparisons). This is the one place in either data
      set where a model without constructs is clearly ahead. The tanh stage
      pointed to the same outcome and could not confirm it (p = .16; .38
      with twelve starting points). If these data hold something nonlinear,
      it is here, and the weakest stage of the search is the one that would
      have to find it.
    - *Corporate reputation, CUSL.* Here the models without constructs are
      behind the theory, by 0.04 (ridge) and 0.055 (forest). The constructs
      help prediction.

    *The price of each restriction* (out-of-sample R2 gained by removing it,
    mean over the outcomes; negative means the restriction helps).

    | Restriction removed | ECSI | Corporate reputation |
    | --- | --- | --- |
    | Only the theory's paths -> every upstream construct predicts every outcome | +0.049 (Quality +0.294, every other outcome within 0.01) | +0.004 (CUSA +0.021) |
    | Weights must represent their block -> weights chosen for prediction | 0.000 | -0.024 (all four outcomes; LIKE -0.042) |
    | One weighted sum per block -> every indicator on its own | +0.001 | -0.005 (COMP +0.020, CUSL -0.037) |
    | Linear -> random forest | -0.010 (Expectation +0.079, four outcomes -0.02 to -0.04) | -0.001 (COMP +0.027, CUSA -0.021) |

    The only restriction with a price is the list of paths, and its price
    sits in one outcome per data set. The other three are free or pay for
    themselves. Tying the weights to their block is a regulariser: on
    corporate reputation, weights that only have to predict do worse out of
    sample than weights that also have to represent their indicators.
    Summarising a block by one weighted sum removes 65 and 76 coefficients
    at no cost.

    *Is the search stable across the training folds?*

    | Added inside how many of the 30 training folds | Added | "Suggestive only" in further folds |
    | --- | --- | --- |
    | ECSI: Image -> Quality (added on all cases) | 30 | 0 |
    | ECSI: Quality -> Complaints (suggestive on all cases) | 4 | 9 |
    | ECSI: square of Image -> Expectation | 2 | 1 |
    | Corporate reputation: QUAL -> CUSA (added on all cases) | 18 | 11 |
    | Corporate reputation: second dimension of QUAL (added on all cases) | 14 | 3 |
    | Corporate reputation: LIKE x CUSA -> CUSL | 2 | 8 |
    | Corporate reputation: COMP <-> LIKE | 1 | 0 |

    Image -> Quality is added in every fold. The corporate reputation
    additions are borderline at this sample size: found in about half of the
    folds, at least suggestive in 29 and 17 of 30.

    What else the search adds in a fold does not hold up, and one respondent
    shows why. The respondent with the lowest Image score of the ECSI sample
    (3.4; the next lowest is 4.4 and the mean 7.5) is among the test cases
    three times, once per repetition. In exactly these three folds, and in
    no other, the search added the square of Image to the equation of
    Expectation (twice) or listed it as suggestive (once). Fitted without
    this respondent, the square predicted an Expectation of 7.4 for them
    where the straight line predicted 5.4 to 5.5 and the answer was 3.3.
    This one prediction is 86 to 90% of what the square cost in those two
    folds, and those two folds are the whole deficit of the search rung on
    Expectation (0.214 against 0.235 for the theory). One respondent decides
    whether the curve is "there": with them in the data it is not (a robust
    gain of 3.7 on all cases), without them it passes the test.

    *More and more empty constructs.*

    ![Mean R2 in sample and out of sample when additions are forced in, and for the calibrated search](results/search_forced.png)

    The forced path ignores the test. Starting from the theory it adds the
    best remaining empty construct of any kind (largest robust gain after a
    BIC penalty), six times, supported or not. It is rebuilt in every
    training fold; the additions listed are those on all cases.

    | Forced additions | ECSI: added on all cases | in sample | out of sample | Corporate reputation: added on all cases | in sample | out of sample |
    | --- | --- | --- | --- | --- | --- | --- |
    | 0 | (theory) | 0.365 | 0.348 | (theory) | 0.502 | 0.488 |
    | 1 | Image -> Quality | 0.413 | 0.397 | QUAL -> CUSA | 0.511 | 0.485 |
    | 2 | Quality -> Complaints | 0.418 | 0.392 | LIKE x CUSA -> CUSL | 0.514 | 0.496 |
    | 3 | Image x Satisfaction -> Loyalty | 0.419 | 0.390 | CSOR x ATTR -> LIKE | 0.515 | 0.496 |
    | 4 | square of Image -> Loyalty | 0.420 | 0.388 | PERF x ATTR -> LIKE | 0.517 | 0.492 |
    | 5 | square of Image -> Expectation | 0.423 | 0.386 | QUAL -> CUSL | 0.518 | 0.490 |
    | 6 | Value -> Loyalty | 0.427 | 0.383 | CSOR -> CUSL | 0.520 | 0.486 |
    | Calibrated search | 1 addition | 0.413 | 0.392 | 2 additions | 0.532 | 0.490 |

    On ECSI the first forced addition is the search's own, and it is the
    last one that helps. From the second on, the in-sample R2 rises at every
    step (0.413 to 0.427) and the out-of-sample R2 falls at every step
    (0.397 to 0.383). The second forced addition is the path that the search
    called "suggestive only" (p = .035). Not adding it was right.

    On corporate reputation the two best candidates are the path QUAL ->
    CUSA and the product LIKE x CUSA -> CUSL. Their penalised gains are
    almost equal (5.9 and 5.5), and they come first and second in either
    order (14 folds each). With both in the model the out-of-sample R2 is
    0.496, against 0.488 for the theory. The third addition leaves it there.
    The fourth to sixth take it down to 0.486, below the theory, while the
    in-sample R2 rises at every step (0.502 to 0.520). The dip at the first
    step is a selection effect: a fold puts QUAL -> CUSA first when its
    training cases favour the path most, and its test cases then favour it
    least (in those 14 folds the path lowers the out-of-sample R2 of CUSA by
    0.011; in the 14 folds that add it second it raises it by 0.062).

    Two readings of this table are worth keeping apart.
    - The test stops in the right place or close to it. On ECSI it stops
      exactly where out-of-sample prediction peaks. On corporate reputation
      its two additions, kept fixed, give 0.500, more than any point of the
      forced path. A rule that keeps adding while the BIC-penalised gain is
      positive would have stopped after four additions on ECSI (0.388, with
      the peak of 0.397 at one) and after three on corporate reputation
      (0.496, at the peak).
    - The test is not built to maximise prediction. In the training folds of
      corporate reputation the strict rule leaves QUAL -> CUSA out twelve
      times, and forcing in the two best candidates predicts slightly better
      (0.496) than the search as a procedure (0.490). The strict rule buys
      protection against structure that is not there (finding 10). For
      prediction alone a more lenient rule would do as well or better here;
      the differences are within the noise of the cross-validation.

    *What this says about structure and data.*
    - The theory's structure is not a handicap that a flexible model
      overcomes. It is a compression that loses almost nothing: 12 or 13
      paths do the work of 86 or 97 coefficients, and of a forest.
    - What the data hold beyond the theory is local, linear, and expressible
      in ordinary PLS-SEM terms. On ECSI it is one path, large for one
      outcome (+0.29 for Quality) and found in every fold. On corporate
      reputation it is one block that serves its outcomes through two
      dimensions, worth +0.04 for one outcome at best and found in about
      half of the folds: a real refinement and a minor one.
    - Parts of the structure that look like pure restrictions help
      prediction. Weights tied to their block and one weighted sum per block
      regularise.
    - In-sample fit is no guide to any of this. It improves with every
      addition and with every restriction that is dropped. The calibrated
      test and the out-of-sample scores are what agree on where to stop.

    *Limits.* Two data sets with 250 and 344 cases. The score is the R2 of
    scale scores predicted from observed upstream data; other targets
    (indicators, predictions from the exogenous constructs only) were not
    scored here. The forest ran with default settings and the ridge penalty
    was chosen by leave-one-out error, so "the best model without
    constructs" is a reasonable benchmark and not a ceiling. Differences of
    0.01 between rungs are within the noise of the cross-validation (largest
    standard deviation of an entry across the three repetitions: 0.026 on
    ECSI, 0.016 on corporate reputation). The p-values in this finding
    compare squared errors paired over cases; the folds share training
    cases, so they are a guide and not exact tests.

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
- **Refined:** "the corporate reputation path QUAL -> CUSA halves under the
  published Mode B weights and should not be reported as a finding"
  (finding 9). The 0.15 was computed with the weights held at the theory
  model's values. Re-estimated with the path in the model it is 0.28
  (t = 3.2). The structured search adds the path (p = .004) and explains the
  dependence on the weighting by a second dimension of the QUAL block.
- **The search (findings 10 and 11) was reviewed independently before any
  result was written here.** The review confirmed the estimator, the data
  generator and the validity of the p-value, and found three defects, all
  fixed before the reported runs. (1) The first test statistic, the plain
  gain, rejected too often for squares and products when the residual
  variance depends on an endogenous predictor (29.5% at a nominal 10% in a
  designed case, n = 500), because the generated data cannot keep that
  dependence in full. Every gain is now divided by its heteroskedasticity
  factor (10.5% in the same case). On the two data sets the decisions are
  the same with either statistic. (2) With more than one core every batch of
  generated data sets repeated the random numbers of the batch before; every
  generated data set now gets its own seed, and results are identical for
  any number of cores. All reported runs used one core for this step and
  were not affected. (3) The mediator check used a formula that is exact
  only for one mediator that is the target's only predictor; it now solves
  the general case (this changed the corporate reputation numbers). Smaller
  points: generated data sets that cannot be fitted count against the
  candidate; candidates that are the same model are merged; estimations that
  stop at the iteration limit are counted and reported (none in the
  reported runs).
- **Two more defects were found after that review, by reading the output.**
  (1) One forced addition of finding 11, a tanh construct of a predictor
  whose square was already in the equation, showed a "robust gain" of 57.8
  for a gain of 5. Its heteroskedasticity factor had been computed from a
  regressor that the equation already contained, that is, from rounding
  error. Such a regressor is no longer counted as new. A search that adds no
  product or square is identical under both versions, so the searches on the
  two data sets are not affected. The cross-validation of finding 11 was run
  again. In the simulation the correction can matter only after a product or
  square was added: the 22 data sets with such an addition that had been
  computed before the correction were run again with it, and none changed
  its additions; 7 data sets without one were reproduced in every stored
  number, which checks the seeds (`search_sim_recheck.R`,
  `results/search_sim_recheck.log`). All other cells used the corrected
  code. (2) The tanh stage gave two different fits of the same construct in
  the same model (gains of 30.6 and 21.7). Two starting points are not enough
  for a tanh construct (finding 10). The stage was run again on both data
  sets with twelve starting points per fit; the decisions did not change.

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
- The simulations of findings 2 to 6 use one structural model with four
  constructs, and the simulation of the search (finding 10) one with five.
- **The search (findings 10 and 11) is exploratory.** An addition is a place
  where these data depart from the theory, found by looking. It needs a
  reason and new data before it is a structural claim. The test controls one
  thing: how often anything at all is added when the starting model is
  exactly true (5% for the whole search). Coefficients and R2 gains of added
  pieces are optimistic because the pieces were selected; the honest numbers
  are the out-of-sample ones in finding 11.
- **What the search test assumes.** The generated data keep the exogenous
  blocks as observed and give the residuals random signs. The test is
  therefore valid if residuals are symmetric around zero given the
  predictors. Unequal residual variance is allowed and handled. Skewed
  residuals in small samples make the level approximate.
- **Forward steps only, in a fixed order.** A later stage is conditional on
  what earlier stages added, and the theory's own paths are never tested or
  dropped. On corporate reputation the second dimension of QUAL is found only
  because QUAL -> CUSA was added first.
- **A composite model with a poorly measured mediator shows direct paths that
  a factor model does not.** The search finds them, correctly for composites,
  and more often in larger samples: with complete mediation among the factors
  and a mediator reliability of 0.46 it added a direct path in 25% of data
  sets at n = 250 and in 54% at n = 500 (finding 10). The mediator of ECSI
  that Image -> Quality bypasses, Expectation, has this reliability (rho_A
  0.46). Whether such a path is structural is a separate question. The
  mediator check gives a first answer; in the simulation it removed a third
  to two thirds of a path that is not there for the constructs, not all of
  it.
- **Significant is not the same as large or useful.** The second dimension of
  QUAL passes at p = .001 with 8 additional parameters, and out of sample it
  keeps a quarter of its in-sample gain (finding 11).
- **The strict rule protects against false structure; it does not maximise
  prediction.** With 310 training cases instead of 344 the search adds QUAL
  -> CUSA in 18 of 30 training folds and the second dimension in 14, so as a
  procedure it gains almost nothing out of sample on corporate reputation,
  although the two additions, kept fixed, are the best-predicting model of
  the ladder (finding 11).
- The BIC penalty inside the stage A statistic works against a construct
  without indicators (5 parameters here) whenever single paths explain the
  same variance. This preference for the simpler reading is deliberate.
- A second dimension and a tanh construct are not regular additions: some of
  their parameters do not exist when the addition is not needed. Their
  chance levels come from the generated data alone, and the
  heteroskedasticity factor is an approximation for them.
- **"Nothing nonlinear" has limited reach.** Products and squares of an
  outcome's predictors are tested with good power. Any other smooth
  nonlinearity is left to the tanh stage, which is weak: with the two
  starting points used in the simulation it finds a planted saturating
  effect (6% of the outcome's variance) in 27.5% of data sets at n = 250 and
  50% at n = 500. With twelve starting points it finds it in 40% against
  22.5% of the same 40 data sets at n = 250, which is still the lowest
  detection rate in the simulation. The false-addition rate of the whole
  search was simulated with two starting points only; with twelve the test
  is the same and the fits are better on both sides, but that variant has
  no simulation of its own. On corporate reputation a random forest
  predicts COMP better out of sample than every model with constructs
  (finding 11), and the tanh stage did not confirm a nonlinear construct
  for COMP.
- **Coarse items.** With every indicator recorded on a skewed 10-point scale
  (the category shares of the ECSI items) the search added something to a
  true model in 8.1% (n = 250) and 5.0% (n = 500) of data sets, against 3.4%
  and 5.6% for continuous items. The excess is squares (added in 9 of 240
  data sets, against 5 of 960 with continuous items): a bounded scale bends
  the relations between composites a little, and the search finds that.
- The search simulation used 79 generated data sets per test (the smallest
  number that can reach p = 0.0125); the applications used 999. With 79 a
  real structure is added only if no generated data set beats it, so the
  detection rates of the simulation understate what the applications detect.
- `seminrExtras::assess_cvpat_compare()` sets its seed once and then
  cross-validates the two models one after the other, so the two models are
  scored on different random folds. The comparison stays valid but is
  noisier than a comparison on identical folds would be. This was noticed
  while cross-checking and was not changed.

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

For the structured search (findings 10 and 11): MacCallum, Roznowski and
Necowitz (1992) on specification searches that capitalise on chance, and
Saris, Satorra and van der Veld (2009) on modification indices; Franke,
Preacher and Rigdon (2008) on the proportionality constraint that stage B
tests, and Bollen and Diamantopoulos (2017) for the opposing view of
formative indicators; White (1980) for the robust variance behind the
heteroskedasticity factor; Goncalves and Kilian (2004) on the recursive wild
bootstrap and Davidson and Flachaire (2008) on random signs as its
multiplier; Westfall and Young (1993) on adjusting for a search by the
largest statistic under resampling; Besag and Clifford (1991) on stopping a
Monte Carlo test early; Lee, White and Granger (1993) and Terasvirta, Lin
and Granger (1993) on neural-network tests of neglected nonlinearity;
cascade-correlation (Fahlman and Lebiere 1989), which also grows a network
one unit at a time but freezes the weights it has, and projection pursuit
regression (Friedman and Stuetzle 1981); Sharma et al. (2019) and Danks,
Sharma and Sarstedt (2020) on model selection in PLS-SEM by BIC. For the
cross-validation of finding 11: Varma and Simon (2006) and Cawley and Talbot
(2010) on why a selection step has to be repeated inside every training
fold; Bates, Hastie and Tibshirani (2023) on what cross-validation estimates
and why tests built on it are approximate; Sharma et al. (2018, Decision
Sciences) on BIC as a substitute for out-of-sample criteria in PLS path
models; Liengaard et al. (2020) and Sharma et al. (2022) on CVPAT; Shmueli
et al. (2019) on PLSpredict. Titles, authors, years and journals of these
were checked in a literature database; the texts were not read in full.
