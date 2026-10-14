# Phase II: observational ring dynamics

Written before running this extension. Existing phase-I code and outputs are read-only.
This is an exploratory analysis of previously studied recordings, not a prospective biological
preregistration. Synthetic parameter sweeps precede biological interpretation.

## Primary choices

- 100 ms counts; square-root transform; no temporal smoothing in primary analysis.
- Split each state into nonoverlapping 20 s blocks, dropping tails shorter than 5 s.
  Block roles cycle: manifold, manifold, manifold, dynamics-training, evaluation.
  Only wake manifold blocks select cells (>=1 Hz), learn normalization/PCA/Isomap and curve.
  Remove 0.5 s at both ends of every block, including unsmoothed primary, to match sensitivities.
- Isomap trains on <=1500 wake rows after training-only PCA10. Three-harmonic periodic
  regression fits a smooth closed curve in full normalized cell space, and separately PCA10.
  Two projection/refit iterations on training rows. No density filter discards deviations.
- Nearest point: dense 360-point grid, bounded Newton refinement, global-grid fallback.
  Residual is a full vector; local tangent and orthogonal part are saved explicitly.
- Lags: 0.1, 0.2, 0.5, 1, 2 seconds; pairs never cross block/epoch boundaries.
- Angular drift: constant plus two sine/cosine harmonics, fitted at 0.2 s (or >=2 bins).
  MSD and centered MSD at all lags; diffusion from intercept-plus-slope fit at 0.2–1 s.
  Report wrapping/large-increment diagnostics; do not call this intrinsic diffusion unconditionally.
- Transverse: radial distance AR(1), vector residual covariance versus lag with tangent-frame
  transport, exponential covariance plus constant offset and independent observation variance.
  Compare finite recovery, constant covariance (no return), and white residuals.
  Rates beyond temporal resolution/boundaries are flagged, not accepted as precise estimates.
- Bootstrap contiguous blocks (200 replicates, conditional on learned manifold); repeat with
  merged 40 s clusters. These intervals do not include manifold-fitting uncertainty.
- Local joint drift Jacobians use phase plus 3 training residual-PC coordinates; empirical
  regression slopes include measurement and coordinate effects and are not circuit eigenmodes.
- Joint projected-state stochastic model has angular drift/diffusion and transverse OU noise;
  compare held-out feature forecasts with nonrestoring and memoryless alternatives.
  Legacy circular HMM is refit with training-only tuning at matched 100 ms bins; include a
  separately labeled 20 ms Mouse32 sensitivity. Compare population forecasts on the same held-out
  normalized features; do not compare unlike likelihoods as if they used identical observations.

## Controls and synthetic cases

Autonomous continuous-attractor normal form; no transverse return; externally supplied angle
plus memoryless emissions; deterministic angular drift; four preferred directions; known recovery
rates; noise changes; firing gain and tuning changes. Also compare oracle latent trajectories with
spike-derived estimates. A synthetic attractor is a dynamical normal form, not a biophysical
connectivity reconstruction. Matched externally supplied latent trajectories are observationally
indistinguishable from autonomous trajectories; this nonidentifiability must be reported.

Recovery event threshold is learned on dynamics-training blocks. Evaluation events are separated
by >=4 s. Show pre-event and post-event curves and phase-matched temporally scrambled controls.
Repeat covariance/forecast analyses after within-block temporal permutation and reversal.
These expose regression-to-mean; they cannot by themselves resolve a reversible OU process.

Sensitivities: smoothing 0.1/0.2 s; bins 0.05/0.2 s; PCA5; curve harmonics 2/5;
state-specific mean-curve adjustment on dynamics-training data; count-rate matching by thinning;
40 s blocks. Primary analyses on all 23 sessions; full sensitivity panel on Mouse32, with
selected smoothing/rate controls on cohort. All failures are retained in a machine-readable ledger.

## Interpretation and reporting

Report parameter/CI tables, local vector fields, recovery curves, held-out forecasts, Gaussian
increment diagnostics, null controls, failures, and session-paired tests with Holm adjustment.
Sessions with <60 s REM are excluded from cross-session REM comparisons, as in phase I.
No sign of a restoring regression alone warrants claiming a recurrent attractor. No nonsignificant
angular drift estimate establishes neutrality. Biological outputs remain descriptive if synthetic
negative controls cannot distinguish return from observation noise.
