# Does HDCompass see a restoring force?

**Phase II · exploratory analysis of 23 recordings and 40 simulated populations**

A compass has to allow a turn while correcting damage to the pattern that represents the direction. These recordings show fast loss of memory of deviations from a fitted curve. They leave open whether a biological circuit repairs those deviations. The strongest reason for caution is predictive. In 59 of 64 eligible external session and state combinations, a model that kept the estimated residual without exponential decay matched or beat the proposed joint model. Both used the same correction for measurement noise.

The angular evidence is mixed too. Increasing the movement allowed by the angular decoder helped explain slow-wave sleep spikes. Direct changes between projected angles gave a much weaker state contrast. Neither method isolated the movement that would remain if sensory input, turns and changes in firing were controlled.

## What was measured

The existing [pipeline](../../src/hdcompass/cli.py#L105) tests wake loop geometry with a density filter, fits Isomap, learns tuning curves and decodes 20 ms counts with a wrapped Gaussian hidden Markov model (HMM). Its topology filter removes sparse observations, precisely where large deviations might occur. Phase II keeps them. Original reports remain under docs/results. The motivating distinction between motion along and toward the ring is discussed by [Chaudhuri et al.](https://doi.org/10.1038/s41593-019-0460-x). The wake and sleep comparison follows the question posed by [Peyrache et al.](https://pubmed.ncbi.nlm.nih.gov/25730672/).

Each session uses the existing loader and state labels. The 22 cached DANDI assets were each matched to a unique archived session by unit count and total NREM duration. The asset IDs are recorded in primary JSON files. The label SWS denotes the supplied NREM intervals there. Mouse32 is reported separately. No session was selected by the previous loop verdict. Only 12 of 22 previously passed, so a fitted closed curve remains a hypothesis for many sessions.

Within each state, groups of five successive blocks assign three to geometry, one to dynamics fitting and one to evaluation. Sleep geometry blocks are unused in the primary fit. Blocks last up to 20 seconds, drop tails under five seconds and lose half a second at both ends. No differences cross boundaries. This tests interpolation across a recording. Slow changes can persist across blocks. It is not prospective validation on a new animal.

Wake geometry blocks alone select cells averaging at least 1 Hz and determine the mean and standard deviation of square-root counts in 100 ms windows. The primary fit has no temporal averaging. PCA retains up to ten components. Isomap with 15 neighbors on up to 1,500 training rows initializes the angle. A periodic regression fits each cell's expected activity as a constant plus sine and cosine terms through harmonic three. Inverse occupancy weights in 36 sectors reduce the influence of frequent headings. A small penalty increases with the fourth power of harmonic number. Two further fits update angles by nearest projection. The PCA version fits its own curve in retained coordinates.

For each observation x, minimize squared distance to the curve F over 360 positions and refine the best candidate by five bounded Newton steps. The normalized derivative T gives the local tangent. Remove T times the dot product of T with x − F to obtain the normal vector e. The discarded component should be near zero at a smooth minimum. The JSON records maximum numerical error. The tangential movement is the change of the nearest angle. Projection can change branches, especially in noisy data. A smooth curve can also fold or cross itself.

Training-only sign and rotation against tracking, with nearest samples within 50 ms, gave held-out mean absolute wake errors of 0.417 radians in Mouse32 and a median 0.592 radians across PoSub. These errors include fast count fluctuations. The camera provides no comparable check for internal sleep angles.

## Synthetic validation comes first

Each condition uses four seeds, 32 neurons and 50 independent 20 s blocks. The continuous attractor is a stochastic normal form. With noise and drive disabled, every angle with both transverse coordinates zero is a fixed point. The angle advances by a drift times 0.1 s plus Gaussian noise with standard deviation σ√0.1. Drift is w − p sin(4θ). Two independent normal coordinates decay by exp(−κΔt) with Gaussian innovation variance q²[1 − exp(−2κΔt)]/(2κ). At zero κ they wander freely with variance q²Δt, restarting at each block. The external control supplies the angle to independent Poisson cells with no transverse process. It can also be understood as replaying a prerecorded angular sequence.

Mean rates in Hz are 35 + 22 cos(θ − preference) plus 14 times the two normal coordinates weighted by cosine and sine of twice the preferred angle, floored at 0.1. The gain and retuning tests change the observation rule only after geometry training. The gain multiplier is 0.45. Preferred angles shift by up to 0.6 radians in the retuning condition. Simulation begins at binned counts, bypassing experimental spike sorting and timestamp loading.

| Condition | True σ | True κ per s | Median σ estimate | Median apparent κ per s |
|---|---:|---:|---:|---:|
| Continuous ring | 1 | 2 | 1.03 | 2.82 |
| Slow recovery | 1 | 0.5 | 1.03 | 0.72 |
| Fast recovery | 1 | 6 | 1.04 | 11.85 |
| Free transverse walk | 1 | 0 | 1.02 | 0.21 |
| External angle alone | 1 | absent | 1.02 | 20.81 |
| Constant drift | 1 | 2 | 1.04 | 2.44 |
| Four preferred angles | 1 | 2 | 0.87 | 3.19 |
| Higher angular and transverse noise | 2 | 2 | 1.51 | 2.84 |
| Reduced firing | 1 | 2 | 1.03 | 1.30 |
| Changed preferences | 1 | 2 | 1.03 | 1.22 |

![Recovery calibration and false recovery under external drive](controls.png)

The external estimate is physically meaningless. A finite search grid returns a number even when the decay amplitude is effectively zero. Median fractions of suspect bootstrap fits were 97.5% for external drive and 73.5% even for the standard ring. The flag catches weak information but misses some biases, including changed preferences. The method cannot reliably classify a single recording. The positive controls also vary q with κ to approximately match stationary spread. Free walks are only local controls because block resets prevent indefinite wandering.

A separate one-step fourth-harmonic regression on aligned projections recovered a median constant drift of 0.75 rad/s for imposed 0.7 and a fourth sine coefficient of −1.79 for imposed −2. The neutral control gave 0.022 and −0.23 respectively. The primary two-harmonic analysis would miss this particular pinning pattern. The calibration file includes known-angle estimates for comparison. Four seeds per case establish failure examples and provide limited precision for estimating error rates.

## Movement along the curve

For each lag h, the signed increment is the shortest angular difference in [−π,π]. Each JSON includes mean squared displacement, its centered version, the mean of 2(1 − cos increment), and the fraction exceeding a quarter turn. Training regression at 0.2 s estimates mean angular velocity as a constant plus two Fourier harmonics. Subtract predicted drift times h and wrap again. Fit an intercept and slope to mean squared remaining changes at 0.2, 0.5 and 1 s. σ is the square root of the nonnegative part of the slope. D is half the raw slope. Negative slopes are flagged. A constant intercept can absorb independent measurement noise only approximately.

This is a finite-lag summary. Angle wrapping caps displacement, fast movement can saturate it, and extrapolating local drift over one second can be inaccurate. The median fraction of one-second steps above 90° rose from 13% awake to 22% in SWS. The simulated σ of 2 was already underestimated. The lack of a clear displacement contrast cannot establish equal underlying diffusion.

## Movement toward the curve

The scalar model dr/dt = −κ(r − r₀) predicts a one-step slope exp(−κΔt) for distance r. We fit an intercept and slope and retain this naive estimate for comparison. With noisy observations an unusually large distance tends to shrink on the next measurement even when nothing repairs the pattern.

The main estimate instead measures the average dot product of normal vectors separated by h, after the shortest rotation aligning their tangents. Nearly opposite tangent pairs are omitted when their dot product is below −0.95. This is a transported second moment. A fitted offset accommodates persistent differences. It does not remove all angle-dependent mean errors.

Fit C(h) ≈ A exp(−κh) + B over positive lags 0.1, 0.2, 0.5, 1 and 2 seconds. The implementation profiles 160 rates from 0.02 to 40 per second with nonnegative amplitude and offset, scaling down when their sum exceeds C(0). The remaining zero-lag variance is assigned to measurement noise. The implied total transverse noise power is 2κA. Report τ = 1/κ. Boundary fits or A below 5% of total variance are flagged. The cap and the single decay assumption make this an approximate fit. Multiple normal modes can have different rates.

An event begins at an upward crossing of the training 90th percentile of distance. Events have two seconds of context on each side and at least four seconds between centers. The plots show distance before and after, with pointwise block intervals. The JSON also tracks displacement along the original deviation direction. Phase-sector permutation within each block disrupts residual timing while retaining local phase and the distribution of magnitudes. Reversing time preserves symmetric covariance by construction. Neither control identifies a causal arrow.

![Mouse32 angular fields, natural crossing averages and local transverse response](fields.png)

The last column shows the fitted change caused by an offset along the leading residual principal component. We regress one-step changes in angle and three residual coordinates on their local starting values in overlapping angular neighborhoods of ±30°, requiring 40 observations. The four by four matrices and real parts of their eigenvalues describe the sampled regression. The arrows show the first two components of its response with baseline motion removed. The coordinates use a fixed residual basis learned on dynamics training blocks. They need not span all local normal directions. Measurement noise itself makes slopes negative. Median session averages of the angular diagonal were −0.148, −0.304 and −0.121 per second in wake, REM and SWS. There is no calibrated equivalence margin for intrinsic neutrality.

## Recording estimates and uncertainty

| Mouse32 | Test blocks | Effective σ with 95% interval | Apparent κ per second with 95% interval | τ in seconds | Events |
|---|---:|---|---|---:|---:|
| Wake | 19 | 0.824 [0.684, 0.944] | 2.17 [1.79, 2.62] | 0.462 | 63 |
| REM | 27 | 0.928 [0.783, 1.051] | 1.63 [1.22, 2.17] | 0.615 | 70 |
| SWS | 127 | 0.871 [0.819, 0.919] | 14.66 [13.32, 16.13] | 0.068 | 376 |

**The SWS time constant is shorter than a single primary window.** Its numerical precision depends heavily on the assumed exponential form. It should not be quoted as an established biological recovery time.

Intervals use 200 block resamples for primary fits and 40 for most sensitivities. They condition on geometry and training parameters. Additional intervals merge successive evaluation blocks in acquisition order. Those blocks are separated by other roles, so this differs from the actual 40 s refit on Mouse32. Two PoSub sessions lack an evaluable REM split. Fourteen of the remaining twenty have fewer than five REM evaluation blocks. A one-block interval collapses and provides no usable uncertainty. See [limitations](limitations.csv). Local Jacobians and noise decompositions are exploratory point estimates. The intervals for drift, σ, κ, τ and forecast errors do not capture structural bias.

![Paired PoSub measurements including poorly resolved estimates](cohort.png)

The PoSub median apparent κ was 2.62 awake, 2.06 in REM and 15.39 in SWS. SWS exceeded wake in 22/22 and REM in 20/20. Two-sided paired Wilcoxon tests with Holm correction across the [comparison table](paired.csv) gave adjusted p about 0.0019 and 0.00011. The unit is a session. These are exploratory contrasts on previously studied recordings. Smoothing with a 100 ms Gaussian reduced median SWS κ to 3.66. PCA10 gave 13.32, spike thinning 14.32 and a state-specific curve refit 13.97. Ordering survived, absolute rate did not. Thinning uses training-only mean rates and can change cell selection. State-specific refitting uses projected angles and cannot reconstruct unknown sleep tuning independently.

## Joint prediction and alternative models

The joint model uses the nearest projected angle as a point estimate of latent phase. It advances by the fitted drift with wrapped Gaussian variance proportional to time. The forecast integrates each Fourier term analytically by multiplying harmonic m by exp(−m² variance/2). Add the observed normal vector multiplied by A/C(0) and exp(−κΔt). This approximates a noisy observation of an isotropic restoring process in the ambient coordinates. The normal noise is summarized through its trace. The model omits the persistent offset in forecasting and does not perform full Bayesian filtering of coupled hidden states.

The comparison uses one-step mean squared error per normalized feature in evaluation blocks. A causal 60-state HMM uses the existing transition kernel and sigma grid with a forward recursion, Poisson tuning from training counts and the same curve to convert probabilities into a feature forecast. At matched 100 ms resolution it fitted higher SWS sigma in 20/22 sessions. The original 20 ms report gave 21/22. Mouse32's separate 20 ms likelihood check recovered 0.545, 0.958 and 2.966. In contrast, displacement σ was higher in only 9/22, with medians 0.916 SWS and 0.938 wake, adjusted p = 1. PCA gave 10/22, smoothing 12/22, thinning 9/22 and curve adjustment 11/22.

The joint forecast beat the HMM in 22/22 wake, 19/20 REM and 21/22 SWS comparisons. It beat dropping residuals entirely in all 64. But it beat retaining the same noise-attenuated residual without decay in just 1/22, 0/20 and 4/22. The forecast advantage primarily supports short-term residual information. The finite decay term did poorly against that stronger control. These are descriptive win counts. The joint forecast and HMM use different state estimators, so their difference cannot isolate one model component.

In held-out angular log scores a wrapped Laplace alternative beat the drift Gaussian in 22/22 wake, 20/20 REM and 21/22 SWS. Fitted drift improved Gaussian scores in 18/22, 10/20 and 22/22 respectively. Scores use a shared training second moment and finite wrap sums. They test projected increments and do not directly reject the hidden Gaussian HMM. Conditioning on a noisy starting angle can induce apparent position-dependent drift even in a neutral system.

## Reproducing the experiment

Run from the repository root with the project environment and the same cached recordings. The main runner skips existing per-session files. For a fresh replication use a separate checkout containing the phase II source and an empty experiments/stability output directory. The calibration and Mouse32 scripts refuse to overwrite their JSON. The report script regenerates the CSV and PNG products.

~~~bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
.venv/bin/python scripts/run_stability.py synthetic
.venv/bin/python scripts/run_stability.py primary fine coarse long h2 h5 pc5 wide smooth thin adapt
.venv/bin/python scripts/stability_mouse20.py
.venv/bin/python scripts/stability_checks.py
.venv/bin/python scripts/stability_report.py
.venv/bin/pytest -q
~~~

The [protocol](PROTOCOL.md) describes the starting plan. The 200 ms bin sensitivity uses representable lags 0.2, 0.4, 0.6, 1 and 2 s and a two-bin drift fit. The fourth harmonic and camera checks were added for calibration. Read [estimates.csv](estimates.csv) for all fitted conditions and each session JSON for angular fields, covariance, time reversal, events, bootstrap limits and local matrices. The [implementation](../../src/hdcompass/stability/) separates feature construction, projection and estimation. The [runner](../../scripts/run_stability.py) contains the simulation and joint forecast.

A stronger experiment would independently vary the position and shape of activity, measure recovery with separate neurons, and control common drive. The current evidence supports structured temporal dependence. It does not establish neutral intrinsic motion, a reliable biological recovery rate or recurrent circuit causation.
