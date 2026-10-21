# Pynapple in HDCompass

Pynapple is a required dependency and the shared format for time-stamped data. It is directly imported in **9 of the 14 package modules**, plus the validation script. It also computes the initial firing-rate tuning curves. The topology, embedding and HMM use other libraries and project code.

## What the objects mean

| Object | Think of it as | Example |
|---|---|---|
| `Ts` | A list of event times | The instants one neuron fired |
| `TsGroup` | A named collection of event lists, with optional metadata | Spike times for all selected neurons |
| `Tsd` | One measured or estimated value per timestamp | Tracked angle, decoded angle or posterior variance |
| `TsdFrame` | A table with time on the rows | One column per unit’s firing feature, or one per embedding coordinate |
| `IntervalSet` | A list of start/end pairs | The periods scored as REM, even if separated by other states |

`time_support` marks valid intervals. `restrict` keeps samples inside chosen intervals. `value_from` matches a timestamp to a source sample, which is how the decode and tracking streams are compared even if their clocks sample at different rates. For example, if the estimate is stamped at 10.05 s and the nearest available tracked sample is 10.04 s, the validation uses that tracked angle. Long gaps can make nearest-sample matching unreliable if the support does not mark them as missing.

## Where the work happens

| Step | Pynapple’s role | Who does the rest? |
|---|---|---|
| Load the recording | `nap.load_file` reads Mouse32 NWB. Both loaders return Pynapple objects. [Mouse32 loader](../src/hdcompass/datasets.py#L72), [PoSub loader](../src/hdcompass/datasets.py#L134) | PoSub data extraction reads HDF5 via h5py and can stream via remfile. |
| Make spike-count rows | Holds the spike times, identifies which epochs to use, and stores the output feature table. [Feature construction](../src/hdcompass/features.py#L27) | HDCompass computes bins with NumPy and applies SciPy Gaussian smoothing. |
| Find a ring or assign phase | Holds the input features and adds timestamps back to the embedding and phase. [Manifold](../src/hdcompass/manifold.py#L34) | scikit-learn performs PCA/Isomap and nearest-neighbor search. Ripser computes persistent homology. HDCompass fits the circle, constructs the shuffle null and tests the ratio. |
| Learn firing rates at each angle | `nap.compute_tuning_curves` estimates rates from spikes and time spent in angular bins. [Tuning](../src/hdcompass/tuning.py#L31) | HDCompass fills empty bins, calls SciPy for circular smoothing and applies a 0.05 Hz floor. The same routine can take recovered ring phase or tracked heading as the angle input. |
| Track angle over time | Supplies input spike/epoch objects and wraps the output angle and variance in `Tsd`. [HMM](../src/hdcompass/decode.py#L189) | HDCompass implements the Poisson HMM, diffusion kernel, epoch resets and independent-bin comparison, using JAX for fast numerical computation. `nap.decode_bayes` appears in a docstring as a comparison, with no call in this pipeline. |
| Validate against physical heading | Restricts the comparison to valid times and matches timestamps. [Validation](../src/hdcompass/align.py#L30) | HDCompass fits sign and rotation, calculates circular MAE and checks coverage. |

**Interview version.** “Pynapple is our time-series layer. It loads Mouse32, keeps spike times and epochs organized, matches timestamps, and estimates occupancy-normalized tuning curves. The ring test and the temporal decoder use Ripser, scikit-learn, NumPy/SciPy and a custom JAX HMM.”
