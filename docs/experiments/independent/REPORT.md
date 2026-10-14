# Independent validation of the Phase III recovery test

**Verdict — failed the planned specificity criterion for intrinsic attraction.** The test often detects real temporal structure. The source of that structure remains unidentified.

## What was independent?

The [local plan](PLAN.md) and file hashes were saved before execution. This was internal validation with independent draws and an alternative data generator, without an independent research team or new animals. The frozen [analysis](../../scripts/phase3_gain.py) received substituted input blocks and a new output directory. The 100 ms adaptive profile and original pass rule were unchanged. A filename parsing error in the wrapper was corrected before completing the runs. No thresholds were adjusted. See the [340-run summary](summary.csv) for Wilson 95% intervals, fixed-profile comparisons and time calibration.

A pass requires at least five test blocks. A forecast combining an offset and exponential decay must beat each of three controls on average across lags, with an upper bootstrap bound below zero for each error difference. These controls represent no memory, constant memory and an attenuated random walk. They do not include a model of a changing common input.

## Replication versus generalization

With fresh seeds under the original simulator, only one of 120 negative cases passed, a free walk. The test detected 2/20, 15/20, 19/20 and 20/20 true recoveries at 30, 70, 150 and 500 ms respectively. The original result generalizes reasonably within that simulator family, except for fast recovery.

The [alternative generator](../../scripts/independent.py) uses 36 cells with uneven preferences, peaked tuning, temporally correlated turns, and spike counts with more variation than a simple Poisson model. Each trial has 30 independent 20-second blocks. Ten build the geometry, five recalibrate tuning, five fit dynamics and ten evaluate forecasts. Each condition uses 20 distinct seeds.

| Alternative generator | Passes | Wilson 95% interval |
|---|---:|---:|
| Direction and count noise only | 1/20 | 1–24% |
| All firing rates scaled together | 1/20 | 1–24% |
| Outside signal affects two cell groups oppositely | 20/20 | 84–100% |
| Outside signal switches between two patterns | 20/20 | 84–100% |
| Known 70 ms decay | 13/20 | 43–82% |
| Known 150 ms decay | 18/20 | 70–97% |
| Known 500 ms decay | 20/20 | 84–100% |

The planned point threshold was at most 10% passes in each negative condition and at least 80% detection at 150 and 500 ms. Both slow positive cases met that threshold. Two negative cases failed it decisively. With only 20 trials even zero passes cannot tightly bound rare errors.

Why did the method fail? Conditioning on the total number of spikes removes a common multiplier. It leaves changes in the relative contributions of different cells. In the two failures an outside process had its own memory, lasting hundreds of milliseconds. The simulated cells had no feedback to repair their activity. Those observations contain predictable decay, so the passes are errors only if interpreted as evidence of intrinsic attraction. The known positive cases likewise model statistical relaxation rather than synaptic wiring.

Timing is unreliable. In the new generator the median estimated times were 100, 131 and 317 ms for true 70, 150 and 500 ms. Nominal 95% rate intervals included the true value in 15, 16 and 10 of 20 trials respectively, counting all trials. The earlier 68 ms sleep time should remain a model-dependent descriptive estimate.

## Recording check

Excluded every block selected by the primary Phase III gain analysis, then rebuilt geometry, tuning and forecasts from the remainder with the same selection procedure. Earlier phases had used these recordings. Among eligible comparisons, 20/21 slow-wave sleep, 3/3 wake and 0/1 REM passed. Mouse32 passed in slow-wave sleep and failed in REM. No eligible Mouse32 wake split remained. These are different subsets by state and cannot support a paired state comparison. [Temporal results](temporal.csv) include available shorter splits, which must be excluded when n is below five. Block totals use the archived 20 s partition with the same 5 s minimum duration.

This supports repeatability of a forecast in sleep. A new animal could test generalization further, but even perfect replication of this forecast would leave the external-input explanation open. A stronger experiment would independently perturb the candidate circuit and measure upstream activity during recovery. Before that, compare an explicit model of changing group-specific inputs against the recovery model on fresh data and report where they are indistinguishable.

## Reproduction

From the repository root with the cached recordings and Phase II session manifest, use a fresh output subdirectory for the gain files when rerunning. Existing per-trial JSON files are skipped.

~~~bash
sha256sum -c experiments/independent/frozen.sha256
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python scripts/independent.py
.venv/bin/python scripts/independent_summary.py
~~~
