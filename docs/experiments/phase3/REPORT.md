# Can HDCompass distinguish genuine attractor stability from apparent recovery?

**Phase III · 23 recordings, 66 simulations and three additional geometry fits per dataset**

We can distinguish some sources of apparent recovery in controlled examples. We cannot reliably identify a biological attractor from these observations. A model can forecast activity well even when an outside signal supplies every change. In this experiment an externally replayed trajectory produced exactly the same spike counts as the internally generated trajectory. No statistic of those counts could separate them.

The practical improvement is a way to test whether an apparent return survives changes in firing strength, projection and the time window. The main remaining weakness is timing. The better control missed most recoveries near the 68 ms time scale previously estimated for Mouse32 during slow-wave sleep.

## How well did the test work when we knew the answer?

A pass means exponential decay with a persistent component improved predictions over **each** of three alternatives on held-out blocks. A pass is evidence of predictable decay under the scoring rule. It does not identify the physical cause.

| Simulated population, six seeds each | Adjust directional strength | Also condition on total spikes and refit tuning |
|---|---:|---:|
| Outside angle and independent spike noise | 0 | 0 |
| Free wandering away from ring | 2 | 0 |
| Fluctuating shared firing strength | 6 | 0 |
| Shared bursts and silence | 5 | 0 |
| Changed firing preferences | 4 | 0 |
| Four preferred angles without transverse restoration | 0 | 1 |
| True recovery in 30 ms | 1 | 0 |
| True recovery in 70 ms | 6 | 2 |
| True recovery in 150 ms | 6 | 6 |
| True recovery in 500 ms | 6 | 6 |
| Externally replayed 150 ms process | 6 | 6 |

![Forecast checks by known mechanism](validation.png)

The first six controls gave 17 passes out of 36 with the first method and 1 out of 36 with the second. The four positive conditions gave 19/24 and 14/24. These are descriptive counts across deliberately different cases. The same seeds recur across conditions. The second method was developed after seeing the first failures and needs new independent simulations before quoting a general false-positive rate. Treating external replay as a test of local recurrence gives six additional false positives with either procedure.

The 100 ms directional correction also produced poorly calibrated rates. In each positive condition only one of six nominal 95% rate intervals included the true rate. Those intervals condition on the fitted geometry. The search cannot resolve arbitrarily fast decay. A precise-looking time constant is particularly unsafe here.

## What changed in the recordings?

| PoSub state | Forecast passes after directional adjustment | Passes after counting relative firing and refitting tuning |
|---|---:|---:|
| Awake | 22/22 | 22/22 |
| REM with at least five test blocks | 3/6 | 4/6 |
| Slow-wave sleep | 18/22 | 20/22 |

Mouse32 passed in wake and slow-wave sleep with both approaches. Its REM passed only with the second approach. The first analysis had 20 external REM splits, of which 14 lacked five test blocks. The additional tuning fit required two fitting blocks, leaving 17 REM splits before the test-block rule. Missing and underpowered comparisons must be distinguished from forecast losses. The underlying [summary](summary.csv) includes short sessions in n and sets wins to false when ineligible. Use [estimates](estimates.csv) to check block counts and [gain results](gain.csv) for the second method.

In slow-wave sleep the first method passed in 19, 19, 18 and 13 of 22 sessions at 20, 50, 100 and 200 ms. At 100 ms the unadjusted full-space test passed 18 times, ten principal components passed 18 times, and two components passed 13 times. Each projection refits the nearest position. Compression changes what the test can see. Agreement in aggregate counts need not mean the same sessions passed.

The corrected forecast had lower average error than the formula omitting the persistent offset in every one of the 64 PoSub session-state combinations at 100 ms after directional adjustment. This is a within-Phase-III comparison on residual vectors. Phase II used a different prediction target and horizon. These numbers cannot replace its published win counts.

## What happened to the angular result?

On 20 ms observations the slope of squared angular displacement was larger in slow-wave sleep than wake in **21/22** sessions over 20–200 ms. Over 200–1,000 ms it was larger in **0/22**. Both paired comparisons survived Holm adjustment in the [exploratory comparison table](paired.csv). The median early slopes were 3.23 versus 0.74 rad²/s. The late slopes were 0.11 versus 0.50. These slopes measure the growth of shortest-angle displacement. A noisy or fast angle can already be far from its starting point at the first lag and have little room left to spread. Neither slope alone is an intrinsic diffusion constant.

At 100 ms, using the refitted conditional firing profiles, the Gaussian plus uniform jump model outscored a single Gaussian and the tested persistent-turn model in all 61 available external comparisons. This can reflect decoder errors or jumps. It does not identify actual discontinuous motion. A fourth-harmonic drift fit improved median one-step squared error in SWS by 0.142 rad², versus 0.0036 awake and −0.0015 in REM. Position dependence can arise from uneven sampling and projection error. We have no biological equivalence margin for neutral drift.

![Mouse32 movement, displacement and split-cell measurements](mouse.png)

The left panels average forward velocities on a 30 by 30 Isomap grid. The middle panels show why the choice of lag matters. At right, one group of cells identifies a disturbance at zero and the other reports its signed activity before and after. The separate-angle traces also use resampled geometry fits, so differences between lines cannot be attributed solely to angle sharing.

## Why the forecast changed

Write the observed residual covariance as C(h) = B + A exp(−κh) for positive lags. B describes a persistent component, A the changing component and C(0) includes independent measurement noise. The least-squares scalar forecast of a future residual from the current residual multiplies it by C(h)/C(0). Phase II omitted B in that multiplication. Phase III keeps it and separately measures how much the omission costs.

We fit the pooled uncentered residual dot product per feature with equal weight per block. Search 100 logarithmic rates from 0.05 to 100 per second. At each rate solve the constrained least-squares problem for A and B, including all edges of the triangle A ≥ 0, B ≥ 0, A+B ≤ C(0). A fitted offset may reflect a persistent mismatch to wake. The scalar model assumes the same memory in all coordinates and compares vectors in fixed cell coordinates. It does not transport normal vectors or infer a full latent circuit.

The three controls predict zero residual, fit a constant memory coefficient across lags, or estimate an attenuated free walk. The walk estimates independent observation variance from the negative product of consecutive increments and clips the resulting reliability to [0,1]. That assumption fails for correlated noise and persistent motion. The measurement-error idea is related to [Vestergaard et al.](https://pubmed.ncbi.nlm.nih.gov/25353527/). This is a finite-window approximation to a walk, not a full Kalman filter.

Forecast errors are averaged equally over distinct horizons of one bin, two bins, 200, 400, 600 and 1,000 ms. Resample complete evaluation blocks 300 times. Require five test blocks and an upper 97.5th percentile below zero for the mean paired error difference against each control. This is an exploratory screening rule. The rate intervals use 100 test-block resamples. Three additional fits resample wake geometry blocks and change the landmark seed. They are sensitivity checks, not independent experiments. In the first method all 22 waking and 18 SWS external sessions passed all three refits in aggregate.

## Measurement and controls

- The original session loaders supply assigned spike timestamps and time intervals. Count at 10 ms, aggregate to each width within block, drop incomplete tails and retain Phase II role assignments. Use up to 20 evenly spaced blocks per role and state to bound runtime. This samples each recording. It does not exhaust every second. The primary held-out counts have no smoothing.
- Select neurons averaging at least one spike per second on wake geometry blocks. Standardize square roots of 100 ms counts smoothed separately within blocks at 100 ms. Initialize angle using 550 sampled training rows, 15-neighbor Isomap and a fitted center. At each resolution fit three Fourier harmonics to standardized unsmoothed activity at corresponding times. Choose the nearest of 120 curve points. Reusing training data for initialization is intentional. A direction is assigned even in sparse or silent windows in the primary analysis.
- First estimate directional strength by projecting onto the nearest centered template and clipping the multiplier to 0–4. Subtract that scaled template. The [Ajabi study](https://pubmed.ncbi.nlm.nih.gov/36949190/) motivates examining gain separately. This operational measure is specific to HDCompass. The subsequent control learns positive expected cell counts, normalizes each angle to probabilities across cells and maximizes the conditional multinomial score. Holding total count fixed cancels a common multiplicative rate change under independent Poisson firing. Score residual counts divided by the square root of total count, with silent windows set to zero. Half the fitting blocks recalibrate the profiles and the rest fit dynamics. Compare with fixed profiles using the same reduced fitting budget. The second approach changes representation, training budget and tuning, so its improvement cannot be assigned to gain alone.
- For three preference-balanced cell partitions and both directions, learn the strongest shared residual pattern by singular value decomposition on fitting blocks. Flag crossings of the training 90th percentile of absolute group A score separated by four seconds. Orient group B by A's sign and average ±2 seconds. The refits estimate phase and gain separately per group at evaluation time. Training geometry is still shared. The median SWS score rose from 0.91 one bin before to 3.54 at the event and fell to 1.79 one bin after. Shared inputs still produce coincident changes.
- Following [Chaudhuri et al., Fig. 3 and 4](https://mcgovern.mit.edu/wp-content/uploads/2024/05/s41593-019-0460-x.pdf), the benchmark uses 30² and 20³ velocity grids, distances to a fitted curve and early displacement slopes. Bins require three observations. Three-dimensional inward flow is measured toward the nearest curve point from each bin center. The other component is divided by √2. All six external-only simulations gave positive mean inward flow in the farther half of occupied bins. We use Fourier curves, held-out blocks, smoothed flow and unsmoothed angular estimates. This is a methodological adaptation, not an exact replication of their figures, spline, sampling or significance procedures.
- Each JSON also records first and second circular moments, mean squared increments, zero/constant/two/four harmonic drift errors and wake movement strata below or above 0.3 rad/s with tracking within 50 ms. Conditional angular model scores exclude silent gaps and use uninterrupted runs of at least four bins. Gaussian variance and jump weight are selected on fitting data. Persistent turning uses a clipped first-order increment coefficient. The three models score identical evaluation increments.
- Simulations use 30 separate 20 s blocks, 32 cells, 10 ms Poisson observations, cosine tuning and angular Brownian motion with σ = 1. Two normal modes follow exact Gaussian exponential transitions, a free walk or no disturbance. Other controls add correlated gain, bursts, retuning or four preferred directions. External replay intentionally uses identical inputs and random draws. It is an equivalence demonstration, not additional independent validation. The synthetic controls are simpler than real sleep.

## Files and reproduction

[Main analysis](../../scripts/phase3.py) · [Conditional firing and angular models](../../scripts/phase3_gain.py) · [Tables and figures](../../scripts/phase3_summary.py) · [Phase II comparison](../stability/REPORT.md)

Run from the repository root with the existing environment, cached recordings and Phase II asset manifest. Per-session JSON jobs skip completed outputs. Use a clean output directory to recompute. The primary JSON keys 2, 5, 10 and 20 count 10 ms bins. Forecast MSE columns are corrected, omitted offset, white, constant and walk. The gain directory stores conditional results and the repeat directory stores geometry refits. The paired table repeats angular values for multiple representations because the same angle series is used for those diagnostics. It applies Holm correction to the full list, including those duplicates.

~~~bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
.venv/bin/python scripts/phase3.py sim
.venv/bin/python scripts/phase3.py real
.venv/bin/python scripts/phase3.py repeat
.venv/bin/python scripts/phase3_gain.py
.venv/bin/python scripts/phase3_summary.py
.venv/bin/pytest -q
~~~

**Scientific conclusion.** Held-out activity contains predictable changes that survive several measurement controls. A gain-sensitive false positive can be reduced, but the current tests have low sensitivity to fast restoration and cannot identify the source of shared dynamics. An intervention that independently changes activity shape and direction, followed by recording after release, would provide a stronger test of local recurrence, as illustrated in [Kim et al.](https://doi.org/10.1126/science.aal4835).
