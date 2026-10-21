# HDCompass · From a ring to an attractor

**A complete research walkthrough and Caltech SURF interview guide**

Start with this question: **If I find a ring in neural activity, what would convince me that the brain actively keeps its state on that ring?** You can answer it only by separating the shape of the data, the movement of the inferred state, and the mechanism that produces that movement. This guide follows those three questions from the original spike times through the experiments and into the interview.

> **Your strongest framing.** “HDCompass is a way to measure a candidate attractor coordinate in real neural data. It recovers a compass-like phase, estimates how that phase behaves across brain states, and exposes a hard next question: did the phase dynamics actually change, or did the way neurons express that phase change?”

| Read in this order | What you should be able to explain |
|---|---|
| **1–9 · Attractor foundations** | How a point, line and ring attractor differ. Why a loop in a plot can come from an external input. |
| **10–20 · Repository walkthrough** | How spikes become two geometry outputs, how the HMM works and exactly where validation enters. |
| **21–26 · Evidence and experiments** | What the results establish, how a simulation could falsify the interpretation, and what would count as a stability test. |
| **27–32 · Towner and SURF** | What is public, where the work overlaps, how to transfer the analysis, and how to discuss it clearly. |

**Study sequence through December 17.** On Dec 13, draw a bump and explain the two kinds of push in §4. On Dec 14, trace the pipeline and work the HMM example in §17. On Dec 15, summarize Mouse32, PoSub, and the firing-rate confound. On Dec 16, practice §§27–31 aloud and choose one proposal to defend. On Dec 17, use the rehearsal sheet at the end.

The technical claims refer to the current repository and its archived results. Worked numbers labeled *toy* are illustrations. Proposed analyses and potential applications to Dr. Towner’s work are hypotheses.

## 1. What an attractor means before any neuroscience

Imagine that a system has one measuring dial, \(x\), with values from −2 to +2. Its rule is \(\dot x=-x\). The dot over \(x\) means “change per unit time.” If \(x\) is positive, the change is negative. If \(x\) is negative, the change is positive. If \(x=0\), the change is zero.

Start at \(x=2\). A moment later the value is smaller. Start at \(x=-1\). It rises toward zero. Starting values on both sides approach the same state. Zero is a **stable fixed point**. A fixed point is a state that stays where it is under the current rules and inputs. Stability says nearby states move back toward it. A fixed point can also be unstable: in \(\dot x=x\), zero stays at zero if you start there exactly, but a small deviation grows. The set of starting states that end up at an attractor is its **basin of attraction**.

Now translate that idea to a brain recording. The state is a list of activities across neurons. A rule describing how the list changes could arise from interactions among neurons, inputs from other brain areas, and noise. We usually observe only a subset of cells, so any statement about the underlying rule has to account for what we did not record.

| Question | Plain meaning |
|---|---|
| What state is it in? | What pattern of activity is present now? |
| Where will it go? | Given the current activity and inputs, what change comes next? |
| Is something attracting it? | If nearby states are displaced, do they come back? |

**Interview check.** If you see ten observations near zero, have you demonstrated stability? No. They could all be near zero because the experiment repeatedly started there. Stability concerns the direction of motion after a deviation, which a static cluster alone cannot tell you.

## 2. Point, line and ring attractors

Each kind of attractor can represent a different kind of memory. A **point attractor** brings many nearby states to one solution. With two stable points, the system can remember a binary choice by settling near either. A **line attractor** can remember a continuously varying number. A **ring attractor** can remember a continuously varying angle.

Consider a toy two-coordinate rule: \(\dot x=0\) and \(\dot y=-y\). Start at \((2,1)\). The \(x\)-coordinate stays at 2 while the \(y\)-coordinate falls toward zero. Start at \((5,1)\) and the same rule takes you toward \((5,0)\). The entire \(x\)-axis is a line of fixed points. Along the line the system retains the number you gave it. Away from the line nearby states return. This distinction between **motion along** a family of states and **return toward** the family carries straight over to a ring.

| Shape | What can persist? | What would a perturbation reveal? |
|---|---|---|
| One point | A single stable pattern | Small pushes return to the same pattern. |
| Two points | Choice A or choice B | Small pushes return locally. A large enough push can switch the state. |
| Line | A number such as accumulated evidence | Push along and the stored number changes. Push off and it returns toward the line. |
| Ring | Anything periodic, such as heading | Shift the phase and it can stay shifted. Distort the pattern and it returns toward the ring. |

The last two rows describe ideal continuous attractors. A real circuit may drift slowly or prefer some headings. That can make a ring an **approximate** attractor. Within a brief interval it may behave like a smooth compass, while over a longer interval it settles toward a few favored angles.

**Why it matters for Towner.** If her system has a small set of enduring interpretations, a discrete model may be appropriate. If it stores a continuously graded value, try a continuous state. The real question is which geometry and dynamics the measurements support.

## 3. How neurons could make a moving bump

Order neurons by their **preferred heading** on paper. Think of a neuron that fires most toward north, and put cells preferring northwest and northeast beside it. This order describes what the cells encode. It can be drawn even when the cells are dispersed biologically.

Suppose the neurons near north support one another when active, while broader inhibition limits firing elsewhere. After a north cue, the group around north becomes prominent and can remain active for a while. Plot firing rate against each cell’s preferred angle and this looks like a hill. That hill is the **activity bump**. Bump *height* is how strong the pattern is, *width* is how many nearby preferences participate, and *phase* is where the peak is centered. As the animal turns, the set of most active neurons changes. Their physical positions do not move.

A simplified circuit equation keeps track of all three ingredients:

$$
\tau \frac{\partial r(x,t)}{\partial t}
=-r(x,t)+\phi\left[\int W(x-y)r(y,t)\,dy+I(x,t)\right].
$$

Read it from right to left. \(r(y,t)\) is the activity of a contributing cell at preferred angle \(y\). \(W(x-y)\) weights its effect on the cell at \(x\). The integral adds contributions from the other angles. \(I\) represents outside input. The function \(\phi\) converts total drive into firing. The first term, \(-r\), makes current activity decay unless there is supporting input. \(\tau\) sets the timescale.

If interactions depend on the **difference** of preferred angles and the background is symmetric, a bump at north and an otherwise identical bump at east satisfy the same rule. This is **rotational symmetry**. It gives a reason for a circle of equivalent states. It does not prove that each state is stable to changes in bump shape. To establish that, test how the model or circuit responds to a disturbance. Also, direct excitation among HD cells is one possible design, with other inhibitory and distributed implementations in the literature. [Zhang’s theory](https://pmc.ncbi.nlm.nih.gov/articles/PMC6578512/), [comparative mechanisms review](https://pubmed.ncbi.nlm.nih.gov/31874068/).

## 4. Along the ring versus away from it

Take a two-dimensional toy picture. An angle describes where you are around a ring and the radius describes how far you are from its center. Let the ideal radius be 1. Consider

$$
\dot r=-\kappa(r-1), \qquad \dot\theta=0,\qquad \kappa>0.
$$

Start with \(r=1.3\). The radius moves down toward 1. Start at \(r=0.7\). It moves up toward 1. At the same time, the phase \(\theta\) stays wherever it started. If you push along the ring by 30°, the state can remain at its new angle. If you push outward without changing the angle, it moves back toward its earlier radius. The technical names for the two directions are **tangential** and **transverse**.

![Toy ring with arrows showing a shift along the ring and a return toward it.](attractor-figures/ring-along-versus-away.png)

An investigator can estimate how quickly the transverse displacement decays. In the toy equation, \(r(t)-1=(r(0)-1)e^{-\kappa t}\). If \(\kappa=5\) per second, the displacement is multiplied by \(e^{-1}\), about 0.37, after 0.2 s. A roughly constant phase with fast bump-shape recovery is a characteristic prediction of the ideal model. You may hear “neutral mode” for the angle, meaning a small phase shift does not experience a force back to the old phase.

**How this maps onto your data.** HDCompass estimates motion of the phase coordinate. It does not measure a transverse return constant. The radius of a fitted Isomap circle is also an imperfect stand-in for bump shape because Isomap distorts distances. A stronger analysis would estimate distance to the learned curve in neural feature space, using held-out data and a control for noise.

**Answer aloud.** If an angle estimate becomes more variable in sleep, does that mean the bump no longer returns after a disturbance? No. Faster motion around the ring and weaker recovery toward it are different properties.

## 5. How the compass updates and corrects mistakes

Suppose the animal turns at 20° per second for three seconds in darkness. If the system keeps an internal phase and adds the measured angular velocity over that time, phase should move about 60°. That is **angular path integration**. It lets the animal update heading without seeing a familiar landmark. Noise in the turn estimate accumulates, and a visual cue can pull the internal estimate back toward a useful reference when it reappears.

One research model for phase is

$$
d\theta = [v(t)+b(\theta)+a\sin(\psi-\theta)]\,dt+\sigma\,dW_t.
$$

Think of this as a small-step recipe. \(v(t)\) is the turning input. \(b(\theta)\) is a possible bias toward some headings. The sine term draws the estimate toward cue angle \(\psi\), with strength \(a\). The last term contributes a small, randomly signed change, and \(W_t\) denotes Brownian motion. The entire phase wraps around after one revolution.

| Situation | Prediction from this model |
|---|---|
| Turn in darkness | Integration input moves the bump. Errors may accumulate. |
| Cue anchors the state | The phase gets pulled toward a familiar direction. |
| Competing cue and self-motion | The phase may follow one source or compromise, depending on strengths and timing. |
| Imperfect symmetry | Phase can drift toward certain sectors even with no commanded turning. |

**What your HMM uses.** It takes only a restricted part of this recipe: symmetric random spread around the previous angle, and an optional uniform jump. The main analyses leave the jump component off. The model does not explicitly observe turn rate or cue location. If wake behavior contains turns and cue corrections, one fitted σ summarizes some of that variation. If sleep firing looks different, the HMM can assign some of the mismatch to σ as well.

**Why this is a useful distinction in the interview.** You can discuss a path-integrating circuit as a biological theory while describing your decoder as a practical tool for tracking phase. The theory suggests interventions. The decoder lets you extract candidate phase trajectories to evaluate them. [Head-direction mechanisms review](https://pubmed.ncbi.nlm.nih.gov/31874068/).

## 6. What sigma can tell you about an attractor

**σ (sigma) measures scale of random phase motion in the fitted model.** A step lasting \(\Delta t\) seconds has a typical random size proportional to \(\sigma\sqrt{\Delta t}\) before wrapping and discretizing. The square root appears because the variance of independent random increments adds. Four equal time steps give four times the variance of one step and twice the standard deviation.

Take the Mouse32 wake fit \(\sigma=0.545\) rad/√s. At 20 ms the modeled spread is \(0.545\sqrt{0.02}\approx0.077\) radians, about 4.4°. For the SWS fit, \(\sigma=2.966\) gives \(0.419\) radians, about 24°. These are spreads of one modeled transition, independent of any one decoded step. The grid of candidate headings is 6° wide, which makes the wake spread particularly sensitive to the grid approximation.

| Quantity | What it concerns |
|---|---|
| Fitted σ | How wide a prior transition the model needs to explain spikes. |
| Speed of decoded angles | How quickly a particular reported trajectory changes at a chosen time resolution. |
| Transverse recovery | How quickly a changed bump shape comes back to typical activity. |
| Noise in measured spike counts | How variable the spike data are for a given underlying angle. |

The first quantity can change even if transverse recovery stays strong. It can also change because noise or tuning shifts cause the decoder to prefer more flexible phase motion. Suppose both states have the same actual phase trajectory, but some cells that prefer east stop firing regularly in sleep. An unchanged wake tuning curve will try to account for the missing spikes by shifting phase or increasing uncertainty. It cannot identify the true cause by construction.

**Interview wording.** “The fitted phase transition spread increased in SWS. That could reflect changes in the internal phase, changes in firing around it, or both. I would separate these with a matched simulation and a richer spike model.” This is a stronger answer than presenting σ as a measurement of synaptic attraction.

## 7. A ring can appear with no circuit feedback

Imagine an outside device broadcasts an angle every 20 ms. For neuron E, the device generates a high firing rate around east. For neuron N, it generates a high rate around north. None of the neurons communicate. All receive a common angle. When the input sweeps around the circle, you still see a low-dimensional ring in their firing patterns. An HMM can recover its phase. A shuffle test can find that the neurons’ coordinated timing matters. Every one of those observations is possible without recurrent attraction in the measured population.

That device is close to how the **HDCompass simulator** works. The code generates the hidden angle first and then samples spikes from tuning curves. It is useful for checking recovery because you know the right answer. It also gives you a precise counterexample to the inference “a ring proves a ring attractor.”

| Competing explanation | Could give a ring? | Evidence that helps tell it apart |
|---|---|---|
| Common sensory or upstream drive | Yes | Remove or change the common input and measure whether local dynamics sustain the phase. |
| A recurrent bump in the measured population | Yes | Actively alter phase and bump shape and compare the release response. |
| A network with several favored headings and rapid transitions | Potentially | Inspect phase occupancy and transition paths at matched inputs. Test for preferred phases and waiting times. |
| A projection that makes a noisy cloud look ring-like | Potentially | Compare with topology in processed population space, alternative projections and held-out neurons. |

Sleep is informative because ordinary movement and visual cues differ from wake. It is still possible that an upstream or distributed brain circuit drives the shared direction signal during sleep. Data can support **internally organized activity** without telling you exactly where the organization is generated. [Peyrache et al. 2015](https://www.nature.com/articles/nn.3968), [simulator implementation](../src/hdcompass/synth.py#L31).

**Say it back.** “My ring test concerns observed geometry. My decoder concerns an inferred angle. Proving that a circuit attracts requires evidence about trajectories after a disturbance.”

## 8. An evidence ladder for attractor claims

Use this page to keep the strength of your statement matched to your experiment. Each row introduces evidence that answers a distinct question.

| Evidence | Claim you can support | What would move you further |
|---|---|---|
| Wake decoder tracks camera heading | Population activity contains usable heading information. | Train and validate across independent periods and cell groups. |
| A dominant wake loop relative to controls | The processed cloud has detectable loop structure. | Show robust topology across representations, controls, states and recordings. |
| Phase persists in sleep and covaries across cells | The same type of directional activity may be maintained under different external inputs. | Estimate sleep structure independently and show agreement across populations. |
| Nearby off-ring states move back toward the curve | Dynamics are compatible with attraction in the measured coordinates. | Compare with noise, filtering and common-input controls. |
| A targeted perturbation produces predicted phase and shape responses | Stronger causal evidence for the proposed dynamics. | Compare alternative circuit mechanisms and input/output pathways. |

HDCompass is strongest on the first two rows and estimates phase under a model for the third. The topology test is on wake. The sleep decoder transfers wake tuning and assumes a meaningful angle. It produces a trajectory even if the sleep activity is occasionally off the assumed ring. The model may return a broad posterior, but it does not have an explicit state labeled “currently off the ring.”

A second important distinction is **topology versus metric**. A rubber loop can be stretched and remain a loop. If a small physical turn maps to a large phase step in one sector and a small step in another, the loop remains but the coordinate scale is uneven. A physical angle comparison across headings is needed for claims about metric accuracy. For comparing σ across states, check whether those states spend time in sectors with different phase distortion.

**Use this sentence under pressure.** “The strongest direct claim from this pipeline is a useful wake phase estimate and a repeatable state difference in the fitted phase model. I’d test dynamics off the manifold before claiming I localized the attractor mechanism.”

## 9. The papers to read for an attractor interview

Read the abstracts first, then follow this order. For each, write one sentence describing what they observed and one describing the mechanism they inferred or tested.

| Paper | Read for | Link to HDCompass |
|---|---|---|
| Taube, Muller & Ranck (1990) | How direction tuning was established from recordings. | The relation between spike counts and heading is the starting assumption. [Quantitative description](https://doi.org/10.1523/JNEUROSCI.10-02-00420.1990). |
| Zhang (1996) | Why a bump can stay stable and translate under turning input. | Gives a circuit theory; your transition models only a reduced phase. [Theory paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC6578512/). |
| Peyrache et al. (2015) | How ensembles behave across wake and sleep, including faster SWS trajectories. | Source of Mouse32 and the qualitative cross-state comparison. [Original recording study](https://www.nature.com/articles/nn.3968). |
| Chaudhuri et al. (2019) | Geometry of a ring in wake/REM and evidence about motion on and off the manifold. | Closest conceptual ancestor. Their direct geometry and flow analyses go further than transferring wake tuning. [Full paper](https://mcgovern.mit.edu/wp-content/uploads/2024/05/s41593-019-0460-x.pdf). |
| Kim et al. (2017) | A perturbation approach in flies linking bump dynamics to a ring mechanism. | Example of the kind of causal evidence complementary to your passive recordings. [Perturbation paper](https://doi.org/10.1126/science.aal4835). |
| Wang (2002) and Mante et al. (2013) | How recurrent dynamics can support decisions and integrate evidence depending on context. | Bridges to cognition without assuming a circular latent variable. [Decision model](https://pubmed.ncbi.nlm.nih.gov/12467598/), [context-dependent dynamics](https://www.nature.com/articles/nature12742). |

**Your contribution.** Credit the recordings and the general ring hypothesis to earlier work. Own the specific chain you assembled: spike-only phase, separately tested wake topology, a time-dependent circular decoder, calibration and synthetic ground truth, and a fixed-settings comparison on another dataset. This is a transparent contribution even without a new theory of connectivity.

## 10. Follow the code through one recording

The project takes two kinds of input: **timed spike events** and **recording context**. The context includes which times belong to wake, REM and slow-wave sleep, and a tracked angle in wake. The output contains a wake geometry test, decoded angle and uncertainty, and summaries of their changes across brain states.

~~~text
Assigned spike times + state intervals
  → 100 ms wake feature rows
      ├→ persistent homology → loop score + shuffle comparison
      └→ Isomap + circle center → phase estimated from wake spikes
                                  → learn each cell's tuning vs phase
Original spike times → 20 ms counts → circular HMM → angle + uncertainty
Tracked wake angle → orient and score estimates, train supervised baseline
~~~

Start in [run_pipeline](../src/hdcompass/cli.py#L50). Read these calls in order as a guided code trace. At line 107, `population_rates` takes the spike group and wake intervals. At lines 112–114, the topology functions reduce the cloud to a barcode and a verdict. At lines 115–116, the same feature rows go into Isomap and the fitted phase. At line 120, the phase and spike trains become rate curves. At line 121, the decoder produces a result separately for each supplied state. Lines 124–129 add the wake comparisons. Lines 131–174 assemble output values and figures.

**Locate it in your mind.** The topology verdict does not control whether a phase is calculated. The HMM does not take the barcode as an input. The camera angle is used for validation, plotted colors and the supervised baseline. Recording support is partly defined by tracking availability, and state labels are supplied. The primary claim is **no tracked angle values in the neural geometry and ring-tuning fit**.

**Follow one item.** A spike at 2.014 s contributes to an appropriate 100 ms feature window during wake and to an appropriate 20 ms count window in the decoder. A barcode point may reflect several neighboring bins through smoothing. A decoding count represents a single bin. Keeping those clocks separate prevents you from interpreting a smoothed neural feature as a Poisson spike count. [Pipeline and figure construction](../src/hdcompass/cli.py#L105).

## 11. What the inputs really contain

**Mouse32.** The code opens an existing NWB recording, selects units whose recorded location is anterodorsal thalamus (ADn), reads the tracked angle as `ry`, and intersects tagged wake with its valid tracking time. The archive reports 31 ADn units, 19 kept. Use roughly 1,959 s of wake, 2,565 s of REM and 12,402 s of SWS as the scale of the raw input. The repository works from assigned spike timestamps, downstream of acquisition and spike sorting. It does not infer state labels from electrical traces. [Mouse32 loader](../src/hdcompass/datasets.py#L54), [frozen session report](../docs/results/mouse32_frozen/report.json).

**PoSub.** The second set is 22 non-optogenetic postsubiculum sessions in a pinned release of DANDI 000939. The runner chooses the first square arena label for wake. The loader reads the NWB’s spike-time arrays and tracking data, and retains metadata such as whether a unit was originally flagged as head-direction tuned. The pipeline does not use that flag to select the cells. REM under 60 s is excluded from cohort REM comparisons. Here the archive calls the slow-state intervals NREM; the output uses the shorthand SWS. [PoSub loader](../src/hdcompass/datasets.py#L82), [cohort plan](../scripts/run_dandi000939.py#L1), [dataset release](https://doi.org/10.48324/dandi.000939/0.260512.1701).

**Pynapple’s role.** A spike group stores event times by neuron. A timestamped series stores values such as tracked or decoded angle. An interval set stores one or more valid periods; it can represent REM fragmented by gaps. Pynapple supplies those objects, loads Mouse32, matches timestamps, and computes initial tuning. NumPy does the binning, SciPy the Gaussian smoothing, scikit-learn the embedding, Ripser the topology calculation, and JAX the numerical HMM. [Pynapple code map](pynapple-in-hdcompass.md).

**Check the matching step.** If a prediction occurs at 10.05 s, matched tracking could be the nearest available value at 10.04 s. That approximation is generally better for dense tracking. In PoSub the audit found gaps inside wake, so adding a time tolerance is a concrete sensitivity check. Cameras measure physical direction, an imperfect reference for an internal direction estimate. [Error matching](../src/hdcompass/align.py#L46).

## 12. Make one usable row of population activity

Given spikes at 0.010, 0.045 and 0.100 s, the interval \([0,0.100)\) contains two. The last goes in the next bin. Repeat for every cell and stack the counts side by side. With 19 neurons, one time bin begins as a 19-number row. Repeat through wake and you have a matrix. Rows with similar patterns are candidates for nearby neural states.

Here is why the code changes the raw counts before comparing distances:

| Operation | Example or reason | Risk |
|---|---|---|
| Keep cells with mean wake rate ≥1 Hz | A unit with 40 spikes in 100 s fails. | A wake-quiet unit could be useful during sleep. |
| Square root counts | 0, 1, 4, 9 become 0, 1, 2, 3. | The resulting distances reflect the transform. |
| Gaussian smoothing, SD 100 ms | Nearby bins get greater weight. Work inside each epoch. | Can blur fast shifts and use future counts. |
| Guard roughly 200 ms at edges | Reduces influence of artificial padding. | Discards real behavior around transitions. |
| Z-score each unit | Subtract its mean and divide by its SD. | Elevates noisy cells that have little heading information. |

Use [bin_counts](../src/hdcompass/features.py#L8), then [population_rates](../src/hdcompass/features.py#L44). Binning drops incomplete tails. The smoothing window uses nearest-value padding with 3 SD truncation. The edge guard is 2 SD, so it reduces edge effects without erasing all padding influence. The returned table keeps the valid time intervals. PCA and Isomap see these processed values. The HMM uses **untransformed 20 ms integer counts** and resets between epochs.

**Attractor concern.** Smoothing can make trajectories look continuous even when firing switches abruptly. Z-scoring changes the apparent distance away from a curve. Neither is automatically wrong; both improve some tasks at a cost. If the goal is to measure return speed to a manifold, compare recovery under several smoothing scales and pass simulated sharp changes through the same feature code.

**Quick check.** If a heading is sampled more often, does it mean the animal has an attractor there? No. The concentration could come from room layout or task behavior. Compare physical occupancy and inputs before calling a preferred phase an intrinsic stable point.

## 13. Test for a hole without trusting the scatterplot

A dot is one wake population pattern. Set a distance cutoff. At each cutoff connect dots that differ by less than or equal to it. Fill a triangular face when all three sides are present. A loop that appears as neighbors connect and lasts until much longer links fill it receives a long bar. **Persistent homology** records those lifetimes. The symbol \(H_1\) simply denotes the kind of feature we are tracking: a loop that has not become the boundary of filled pieces.

![Six-point example of loop birth and death as the permitted distance increases.](lesson-03-figures/02-distance-thresholds.png)

In your implementation [Ripser’s call](../src/hdcompass/topology.py#L54) follows PCA to at most ten directions when needed, optional density filtering, and farthest-point sampling to up to 800 landmarks. Farthest-point sampling tries to cover the cloud, but can select stray points too. The distance to a point’s 15th nearest neighbor ranks sparsity in the frozen density variant. A point far from every local group has a large distance. The rule keeps the denser half, including boundary ties.

Calculate each lifetime \(d-b\), then take the longest divided by the second-longest. If \(d-b=0.73\) for the top and \(0.18\) for the second, the ratio is about 4.1. A ratio near one means the top two are similar. The code uses zero when there are no bars and infinity when only one survives. A good audit can check absolute bar lengths as well, since a tiny denominator can inflate the ratio.

**Attractor link.** The hole test is valuable because a two-dimensional picture can create or obscure visual gaps. It still uses a particular distance after preprocessing. A loop says how states are arranged; the calculation ignores the direction in which they were visited, which is precisely what you would need to show where states flow. [Topology functions](../src/hdcompass/topology.py#L18), [Ripser](https://doi.org/10.1007/s41468-021-00071-5).

## 14. Read the shuffle test and the density decision

Make another version of the feature table in which each cell’s values are shifted by its own random amount with wrap-around. For instance, one column changes from \([0,1,5,2]\) to \([2,0,1,5]\). Its values are intact, but they now line up with different rows of the other cells. Refit preprocessing specific to the topology stage and recompute the ratio for each shuffled cloud. If the original usually beats the shuffles, the real coordination provides stronger loop evidence than this control preserves.

![Real Mouse32 score and the 20 independently shifted controls.](lesson-03-figures/06-mouse32-shuffle-comparison.png)

In the full unfiltered Mouse32 run the score was **1.04** and the p-value was **0.476**. With the frozen density filter the score was **4.92** and the largest of the 20 shifted scores **1.48**. The p-value is \((1+0)/(20+1)=0.0476\). The extra 1 prevents reporting p=0 from a limited sample. A separate 200-shuffle diagnostic at the frozen setting yielded 1/201. Under a 20-shuffle test the score has to beat all shuffles for the code’s strict percentile rule. Five-shuffle quick results are smoke checks; their p-value cannot get under 1/6.

Why can the filter help? Points in the center can let the filled triangles span the hole early, so a robust outer loop can lose its dominance. Removing sparse points can also delete a rarely visited arc and break a true loop. Mouse32’s filter was chosen on development data, and the full external PoSub cohort gave 12/22 passes. A better statistical control would also preserve shared firing-rate changes where possible and avoid creating joins across unrelated intervals. Both can affect whether a shift is a fair stand-in for absent coordination. [Original Mouse32](../docs/results/mouse32/report.json), [frozen Mouse32](../docs/results/mouse32_frozen/report.json), [decision grid](../docs/results/validation/decisions.json), [shuffle code](../src/hdcompass/topology.py#L95).

## 15. Give each state an angle with Isomap

Imagine hiking around a lake. The far shore looks close on a straight-line map, but going around the trail takes longer. Isomap estimates that kind of distance. First it connects nearby population patterns. Then it adds up the shortest route along those links. Finally it finds two plotting coordinates that approximate these along-route distances. HDCompass uses up to ten PCA directions before Isomap, 15 neighbors, and up to 4,000 seeded fit points. Clustered or irregular coverage can produce a shortcut across the “lake” or disconnect a path.

![Mouse32 wake Isomap, colored by the observed heading after fitting.](lesson-03-figures/03-mouse32-wake-embedding.png)

The code estimates a circle center by finding coefficients \(a,b,c\) for \(x^2+y^2+ax+by+c\approx0\). Rearrange the squared terms and the center is \((-a/2,-b/2)\). Imagine placing the end of an arrow at each plotted point and its tail at that center. The arrow’s angle, given by \(\mathrm{atan2}\), is the recovered phase. The radius is unused. A cloud with missing arcs, points near its center, or strong shape distortions can still return angles, so check that those angles predict behavior.

**Why align to the camera?** The neural coordinate can call east 120° and can change in the opposite orientation. For each sign \(+1\) or \(-1\), fit a constant angular offset and choose the sign with lower angular error. This is a rotation and possible reflection fitted for validation. If 180° of real heading is mapped to 30°, neither operation fixes that stretch. In an attractor interpretation, local coordinate stretch could masquerade as changes in fitted phase speed across sectors or states.

**Code sequence.** [Isomap fit](../src/hdcompass/manifold.py#L11) → [circle and phase](../src/hdcompass/manifold.py#L46) → [sign and offset](../src/hdcompass/align.py#L8). For algorithm background, read [Tenenbaum et al.](https://doi.org/10.1126/science.290.5500.2319). [Rybakken et al.](https://pubmed.ncbi.nlm.nih.gov/30462582/) provides a different method that derives the circular coordinate from topology itself.

## 16. Learn what each angle should sound like in spikes

Given time in each phase bin and the spike times, estimate **tuning**, the expected firing rate of each unit at each phase. If a cell fired 20 times during 4 seconds centered on east, its estimated rate there is 5 Hz. A count on its own would confuse long visits with high firing. This division by time is **occupancy normalization**.

The pipeline takes the wake phase just assigned by Isomap and uses it as the tuning predictor. It makes 60 bins of 6° around the full turn. Pynapple estimates the initial rates. The code fills unvisited bins from the unit’s mean, applies a circular Gaussian with a 2-bin standard deviation and floors rates at 0.05 Hz. Smoothing wraps at 360°. A positive floor avoids assigning an impossible likelihood to a spike in a locally empty bin. This is a pragmatic choice; sparse headings and irregular tracking still make some rates unreliable. [Tuning implementation](../src/hdcompass/tuning.py#L10).

There are three comparisons worth memorizing.

| Pipeline | Tuning uses | Time prior |
|---|---|---|
| Main ring-based HMM | Recovered neural phase | Nearby phases are more plausible next. |
| Ring-based independent bins | Exactly the same ring tuning | Every bin starts flat. |
| Supervised HMM | Tracked wake angle | Same family of time model, with its own fitted parameter. |

Comparing the first and second asks whether nearby time bins help. Comparing the first and third changes the information used to learn tuning. It asks what accuracy you may lose by using a self-derived coordinate. The camera-trained decoder is a useful comparator, without guaranteeing the best possible performance.

**Why validate across neurons too?** The phase used to teach the tuning was created from the same group of cells. A cell can partly predict a target it helped define. A time split addresses access to new times. A separate held-out group of neurons asks whether the learned phase can explain spikes that did not participate in constructing it. Both matter if you want evidence of a shared attractor coordinate rather than an easily decoded feature of one fitted group.

## 17. Decode two time bins by hand

Use just two headings for a toy calculation: east and west. A neuron fires at a predicted 20 Hz if facing east, 5 Hz if west. A 20 ms window means expected counts \(20\times0.02=0.40\) east and \(5\times0.02=0.10\) west. Observe exactly one spike. A Poisson count model says the probability of one spike at expected count \(\lambda\) is \(\lambda e^{-\lambda}\).

| Quantity | East | West |
|---|---:|---:|
| Prior probability | 0.5000 | 0.5000 |
| Probability of observing one spike | 0.2681 | 0.0905 |
| Product of prior and likelihood | 0.1341 | 0.0452 |
| Posterior, after dividing by total | 0.7477 | 0.2523 |

The posterior is your new distribution over heading. Suppose the next-step rule stays at the same heading with probability 0.90. Before the next spike arrives, the predicted chance of east is \(0.90(0.7477)+0.10(0.2523)=0.6981\). That is the prior for the next bin. When the new counts arrive, multiply and normalize again. An independent-bin decoder would have gone back to 0.50. The real system repeats this recipe across 60 states with a circular kernel that spreads probability most strongly to nearby angles.

With a population, multiply the likelihood contribution from each neuron at each candidate angle. This assumes that once you know the angle, the counts have no additional shared cause in the model. If a sleep-wide burst changes many cells together, that assumption can make the model overly certain or change which phase seems likely.

**Filtering versus smoothing.** The worked example filters, meaning it uses data up to the current bin. HDCompass also passes information backward. If several later bins strongly favor west, the estimate for an earlier ambiguous bin can move toward west. That gives an offline smoother, with no use of future data across epoch boundaries. For an experiment about real-time predictions, evaluate the filtering result separately. [Likelihood and epoch resets](../src/hdcompass/decode.py#L98).

## 18. Derive the real HMM without losing the intuition

Use \(j\) for a candidate angle and \(i\) for a neuron. At bin \(t\), the actual count is \(C_{ti}\). Given candidate angle \(\theta_j\), the rate model predicts \(f_i(\theta_j)\) spikes per second and therefore \(\lambda_{ij}=f_i(\theta_j)\Delta t\) spikes per bin. For independent Poisson counts, the log likelihood is

$$
\log p(C_t\mid j)=\sum_i [C_{ti}\log\lambda_{ij}-\lambda_{ij}-\log(C_{ti}!)].
$$

The first part rewards angles under which counted spikes are plausible. The second part penalizes predicting too many spikes, so silence has information. The third part makes it a true count probability and does not depend on angle. In the actual implementation the term independent of angle is restored for the overall log likelihood. [Emission calculation](../src/hdcompass/decode.py#L124).

Let \(k\) be the probability of moving by a given angle step. The forward prediction adds the probability of arriving at each angle from all previous angles. Because the same step weights apply after every rotation, this is **circular convolution**. An FFT evaluates the sum efficiently. The prediction is multiplied by the current count likelihood and normalized to form \(\alpha_t\). Backward messages \(\beta_t\) summarize later spikes. Multiplying \(\alpha_t\beta_t\) and normalizing gives the smoothed distribution. The numerical code rescales each time step so tiny probabilities do not vanish during long recordings, uses float64, and restarts uniformly at each epoch. [FFT and recursions](../src/hdcompass/decode.py#L67).

**How σ is picked.** Try 12 possible values from 0.1 to 50 rad/√s on a multiplicative grid. For each, add up the probability of producing the observed count series over all possible paths. That is the **marginal likelihood**. Winner takes the estimated σ. The default fixes jump probability to zero. The independent baseline sets an exactly uniform transition.

**Why this is useful for attractor work.** The decoder connects noisy measurements to a state with a physical candidate meaning. Its latent variable is already on a circle. Therefore you need evidence outside the decoder to show the actual population is attracted toward one. [Transition kernel](../src/hdcompass/decode.py#L32), [grid fit](../src/hdcompass/decode.py#L176).

## 19. Read uncertainty, speed and jumps correctly

The model returns a probability over all angles at each moment. Draw one arrow for each angle, with length equal to its probability. Add the arrows. The direction of their sum is the **circular mean** and \(1-\lvert\text{sum}\rvert\) is **circular variance**. When every arrow points in the same direction the total has length 1 and variance 0. A uniform spread or two opposing peaks can cancel toward zero and give variance near 1. That cancellation can make the mean angle a poor description of a two-peaked distribution.

| Output | Computation | Interpret it as |
|---|---|---|
| Circular MAE | Take the shortest difference for each matched wake pair, then average its absolute size. | Typical magnitude of point error. From 358° to 2° is 4°. |
| Median absolute speed | Unwrap estimated phase within each epoch, take the numerical gradient, then take median magnitude. | Speed of the estimated time series at this chosen scaling. |
| Jump fraction | Fraction of successive estimated angles with shortest step greater than 90°. | A threshold summary, strongly affected by smoothing and resolution. |
| Circular variance | Average concentration loss across model posteriors. | How uncertain the model looks under its assumptions. |
| 90% coverage | Take the most probable bins until 90% mass, then count how often the reference falls inside. | A check on whether reported probability matches observed outcomes. |

A finite-difference speed on a noisy path can change if you halve the bin width even with the same true diffusion, and the reported HMM mean can blur real jumps into ramps. Do not use the reported jump fraction as a count of biological resets.

**The striking calibration result.** In the real wake check with head-angle tuning, nominal 90% regions contained tracked heading only **64%** of the time. Their mean width was about 0.43 rad. The model can make good angle estimates and still be too confident. Bursts, shared variability, unnoticed drift in tuning, and camera error are possible contributors. Their relative roles were not established. Real sleep coverage has no independent reference here. [State metrics](../src/hdcompass/dynamics.py#L8), [coverage calculation](../scripts/validate.py#L69), [saved calibration result](../docs/results/validation/real.json).

## 20. Mouse32: the essential performance story

At a 0.406 rad average error the ring-based HMM is roughly 23° off on average. The average is a useful scale, with substantial variation in individual bins. The measurements that matter together are the ring-angle estimate, the decoder comparison, and the independent camera check.

| Mouse32 wake model | Archived two-fold MAE | Comparison |
|---|---:|---|
| Coordinate from Isomap and a circle | 0.420 rad | Can the phase alone track heading? |
| HMM tuned on neural phase | **0.406 rad** | Does the pipeline recover a useful phase from spikes? |
| Independent bins, same neural tuning | 0.581 rad | Does time help with the same tuning? |
| HMM tuned on tracked heading | 0.207 rad | How much extra accuracy comes with a supervised reference fit? |

![Mouse32 wake: tracked angle, decoded phase after alignment and model circular variance.](../docs/results/mouse32_frozen/decode_wake.png)

**Follow the validation split.** The archived test alternated 60-second wake blocks. Each fold fit tuning, transition spread and alignment on training blocks. However, it built the feature scaling and manifold with neural data from the entire wake before selecting folds. Test data had entered the representation fit. You can accurately call this a blocked assessment with a shared manifold fit. The audit repeated the analysis with preprocessing, unit selection, PCA, Isomap and circle center learned only from training blocks. The HMM got **0.401 rad** in that independent check on the same recording. That supports the result in this recording while leaving independent-animal generalization open.

**Why this matters beyond HD.** An attractor plot can be trained on all trajectories and later appear to predict them. Separate the construction of the coordinate from validation of its dynamics. In a human task, fit the representation without the held-out trials or participants appropriate to the claim. [Archived validation](../docs/results/validation/real.json), [validation code](../scripts/validate.py#L224), [train-only audit details](hdcompass-research.md).

## 21. Mouse32: explain the sleep story with care

Wake, REM and slow-wave sleep all use firing-rate tuning estimated from wake. The project asks what phase path each state’s spike counts imply under that common measurement rule. Remember that a sleeping animal’s actual head direction does not supply a reference for its changing internal compass.

| Quantity | Wake | REM | SWS |
|---|---:|---:|---:|
| Fitted σ (rad/√s) | 0.545 | 0.958 | 2.966 |
| Median absolute decoded speed (rad/s) | 0.66 | 1.26 | 5.16 |
| Mean circular variance | 0.0058 | 0.0137 | 0.0676 |

![Mouse32 four-panel state comparison. All four panels describe outputs of the same fitted decoder.](../docs/results/mouse32_frozen/dynamics.png)

The qualitative pattern resembles faster SWS head-direction dynamics reported in the original recordings. The numbers in the table are **properties of an inferred trajectory and model**, not three independently measured physiological variables. A larger standard deviation in the prior can permit a faster posterior trajectory. Lower information in each bin can increase posterior variance. The same firing changes can influence every column.

The article-style description “global gain tested” means the following. Compare total spikes per second in each sleep state to wake. Multiply every tuning curve by that ratio, approximately 0.864 in REM and 0.763 in SWS, then rerun the model. The fitted grid σ stays the same and the tested rescaling worsens the spike likelihood. That one correction did not explain the effect. Rate changes specific to certain cells, tuning widths, silent periods, shared bursts and stronger correlations were left open.

**What should you say if asked whether the attractor got weaker?** “The data show that the fitted phase behavior changes in SWS. The model did not measure how quickly the circuit returns toward the ring after a perturbation, so I cannot infer weakened attraction from σ alone.” [Frozen result](../docs/results/mouse32_frozen/report.json), [gain code](../scripts/validate.py#L274), [original study](https://www.nature.com/articles/nn.3968).

## 22. Simulations: known truth and honest failure modes

The simulator first makes a hidden angle that diffuses and can reset. Then it samples spikes from a peaked rate curve for each cell. The cell preferences spread around the ring. A curve looks like a raised bell on a circular axis. Wake and REM use σ=1 with no resets. Synthetic SWS uses σ=4, a reset rate of 0.3 per second and a lower peak firing-rate setting. The long validation has 20 cells and two random seeds. Since the generator stores the true angle all the way through simulated sleep, it can test errors that are unavailable in real sleep. [Simulator](../src/hdcompass/synth.py#L101), [long validation](../scripts/validate.py#L102).

| Question | What the archive shows |
|---|---|
| Does neural-only phase work when the model’s assumptions are close? | Full-session ring HMM within 0.012 rad of the truth-tuned comparator across the reported seeds and states. |
| Do the 90% sets cover? | Near nominal in simulated wake and REM, about 82% in simulated SWS for the ring HMM. |
| Can we count SWS jumps from the displayed trajectory? | The default’s >90° step frequency was roughly 23–24 times smaller than in the sampled truth. |
| Does giving the correct jump term fix fitted σ? | A separate oracle grid fit with true tuning and jump probability still chose 2.966 instead of the generating 4.0. Grid resolution and within-bin motion remain plausible causes. |

A second sweep varied how many cells were available (8 to 64), how narrow their tuning was (three settings), and three random seeds, for 36 runs. Frozen topology passed 36/36, compared with 33/36 before filtering. The original misses were all eight-cell, narrow-tuning conditions. The sweep’s HMM uses true tuning, while the long synthetic experiments run the complete ring-derived tuning chain. [Seed 0](../docs/results/validation/synthetic_seed0.json), [seed 1](../docs/results/validation/synthetic_seed1.json), [sweep](../docs/results/sweep_frozen/report.json).

**How to defend it.** The simulations show the pipeline can recover a clean circular code, and expose where it undercounts fast changes. A validation on a generated angle close to the decoder family cannot establish that a real attractor works the same way.

## 23. PoSub: what actually generalized

The strongest external check applied preset choices to **22 PoSub sessions**. The pipeline trained a new phase map and decoder in each session. This tests robustness of the **procedure and settings** in another recording collection and region. It does not transfer trained neural weights across animals. The dataset’s original HD cell flags can be used afterward to describe recordings, but are not the main unit-selection rule.

| Planned comparison | Predicted direction occurred | Median within-session ratio | One-sided paired p |
|---|---:|---:|---:|
| SWS σ > wake σ | 21/22 | 3.10× | \(1.8\times10^{-5}\) |
| SWS σ > REM σ | 19/20 | 3.10× | \(4.4\times10^{-5}\) |
| SWS circular variance > wake | 21/22 | 6.50× | \(4.8\times10^{-7}\) |

The paired signed-rank calculation first takes the difference between two conditions in each session. It ranks magnitudes and asks how the signs fall across those ranks. The statistical unit is the session. The fitted σ has many exact ties because the parameter grid is coarse. These tests show a repeatable contrast under the pipeline and do not determine its cause. REM and wake can fall on the same grid point even when underlying dynamics are different.

Median wake error was 0.357 rad for the ring HMM, 0.568 for the independent bins and 0.190 for head-tuned HMM, **in sample**. The HMM beat independent bins in all sessions. Ring topology passed 12/22. A3723 reverses the SWS σ ordering and is a good case to investigate. A3728 has no REM in the analysis. One additional session has under 60 s of REM and is excluded from the REM statistic. Evidence for the SWS effect is stronger than evidence for universally clean wake rings.

**Attractor angle.** This study generalizes a pattern in a **readout model**, even in some recordings where the loop detector fails. That can happen when a few neurons provide heading information and the time model helps. It keeps “state changes,” “loop detection” and “local attraction” as separate claims. [Cohort data provenance](https://doi.org/10.48324/dandi.000939/0.260512.1701), [cohort summary](../docs/results/dandi000939/summary.json), [paired code](../scripts/run_dandi000939.py#L65).

## 24. The most important follow-up: can firing changes fake faster phase?

**Research question.** If two datasets have identical true phase trajectories, can differences in how cells express those trajectories cause the current decoder to fit different σ values? This tests the central ambiguity directly. The answer is knowable in a simulation because you control both the angle and spike generator.

| Simulation world | Change phase dynamics? | Change firing? |
|---|---|---|
| A. Baseline | No | No |
| B. Firing only | No | Yes |
| C. Motion only | Yes | No |
| D. Both | Yes | Yes |

Start with the current synthetic generator and wake tuning. Use matched phase paths or matched dynamics in worlds A and B. Change one observation property in B: vary peak rates by cell, introduce shared gain bursts or insert low-information intervals. Repeat across many seeds. Match duration and number of units across worlds. Run both the current decoder and an extended one in which the firing model can depend on state or shared gain. Fit parameters on training epochs and compare predictions on held-out epochs or neurons.

**What you score.** Report how often B gives a false difference in σ, how often C recovers the true difference, and accuracy and uncertainty where true phase is known. An improvement must recover real changes and avoid inventing them. A very flexible firing model might hide genuine motion, so C and D protect against that failure. Use posterior predictive checks to see whether the model reproduces simple features of the count data, such as shared silences or bursting.

**How to interpret outcomes.** If B alone produces a ~3× σ shift, the external effect remains an observed result, but the proposed interpretation becomes weaker. If improved modeling removes that bias in simulations while preserving the effect on real unused recordings, phase change gains support. Both outcomes teach you something.

**Interview sound bite.** “I can build two synthetic worlds that look similar to the decoder but have different causes. The goal is to find which extra measurements or model features tell them apart.” [Current simulation and gain tests](../scripts/validate.py#L102).

## 25. Add attraction as a variable you can actually test

Your current HMM has one hidden coordinate, angle. To measure recovery toward a ring, give activity a second coordinate describing how far it lies from a normal heading-shaped pattern. Fit a curve \(F(\theta)\) on training data. When you encounter a new population vector \(X_t\), locate the closest point on the learned curve. Record its phase and the residual vector \(X_t-F(\hat\theta_t)\). The residual norm is a candidate measure of **off-ring deviation**. Also record total rate; global low activity can raise the residual without indicating a meaningful circuit perturbation.

**A feasible passive analysis.** First use co-recorded groups or disjoint time blocks so the same noise does not define the curve and its deviations. Select naturally occurring high-residual moments with matched phase and firing rate. Track the mean residual before and after. Then create comparison datasets with no attraction, including a shared external angle and noise run through the same preprocessing. Selecting unusually high measurements can make the next value smaller even with no restoring force. This statistical effect is regression to the mean. A comparison model and a matched pre-event timeline are essential.

**A stronger perturbation experiment.** Apply a change intended to shift phase while leaving bump shape mostly intact, and another intended to alter shape. Check what happens after the input ends. A recurrent attracting system should show quick off-ring return while allowing a phase shift to persist under weak cue anchoring. Shared upstream inputs can produce similar trajectories, so record or control them if possible. In a human task, a controlled cue interruption or instruction change is an ethical behavioral analogue for testing resilience and switching, with a very different measurement model.

**Where to be precise.** The return is a return of firing *shape* to the allowed family. It need not return to the previous exact angle. If the field is strongly anchored by an external cue, the phase may return too. Carefully distinguish cue-driven restoration from intrinsic ring dynamics. [On-/off-manifold precedent](https://mcgovern.mit.edu/wp-content/uploads/2024/05/s41593-019-0460-x.pdf), [direct circuit perturbation example](https://doi.org/10.1126/science.aal4835).

## 26. Make alternative models earn an interpretation

Start simple and introduce only one new degree of freedom at a time. A better-looking trajectory alone gives you little reason to trust the inferred mechanism. Before fitting, write the prediction that separates each pair of models.

| Candidate | What it permits | How to challenge it |
|---|---|---|
| Same phase process, varying firing | Sleep changes measurement or gain, with the same underlying diffusion. | Hold true σ fixed in synthetic data. Ask whether it predicts held-out counts across states. |
| Varying phase, same firing | The current main model. | Check residual spike correlations and coverage, especially during shared low- or high-rate events. |
| Varying phase and shared gain | Allow joint firing changes and state-dependent motion. | Check whether phase inference still works in simulations designed to confound these parameters. Compare out-of-sample likelihood and calibration. |
| Phase with occasional discrete resets | A state sometimes relocates faster than Brownian steps predict. | Score inferred reset probability against known reset times, and check sensitivity to bin width and grid spacing. |
| Pinned or cue-driven dynamics | Different parts of the ring have different expected motion. | Condition on actual behavior and cue timing. Test preferred sectors with matched occupancy. |

A simple shared gain extension multiplies all phase tuning rates by a time-varying factor. Add per-cell variation later if the residual errors demand it. A simple motion extension adds a preferred direction of phase change or a hazard of jumps. Very strong flexibility can fit everything after the fact, so compare models on time intervals and neurons withheld from fitting. Be clear which comparison tests observation prediction, which tests state inference, and which supports a circuit mechanism.

**Useful model check.** For a strong diffusion claim, compare how phase memory decays with time lag. Under pure Brownian phase motion the \(m\)-th circular frequency decays at rate \(m^2\sigma^2/2\). Uniform resets add a decay component shared across nonzero frequencies. Higher-frequency information can help separate these effects if it is well measured. Treat it as a testable prediction rather than another output to quote. [Advanced derivations and alternatives](hdcompass-research.md).

## 27. Dr. Emily Towner: verified work and the overlap to discuss

**What is publicly documented.** Caltech lists Dr. Towner as a postdoctoral scholar in computational neuroscience of social media and emotion. Her research profile and thesis describe adolescent social isolation, threat and reward learning, and digital social interaction. She led a within-participant study of threat learning after social isolation and coauthored a study of reward seeking and reward learning. In the reward study, participants make repeated choices and receive probabilistic feedback, with changes in which option is favorable. A fitted learning model distinguishes updating internal values from how consistently those values predict choices. [Caltech profile](https://www.hss.caltech.edu/people/emily-towner), [Cambridge thesis](https://www.repository.cam.ac.uk/items/20a88c3f-1df1-49c6-a4f0-10d1635369f0), [threat-learning paper](https://doi.org/10.1098/rsos.240101), [reward-learning paper](https://www.nature.com/articles/s44271-025-00306-6).

**What you know from your conversation.** She identified an overlap with attractor dynamics. That is a clear reason to discuss state-space and stability ideas. I did not find a public description identifying the specific attractor project, model, data or task she meant. Take your meeting as the best way to establish those details. Do not introduce the published threat or reward studies as if they already demonstrated a fitted attractor.

**The concrete methodological overlap.** In her published reward work, a choice can change because an internal value was updated more strongly, or because the same value difference produces a different choice probability. In HDCompass, spikes can change because phase moves faster, or because the same phase produces a different firing pattern. These are parallel problems of **separating the hidden process from the way you observe it**. The comparison is about model structure, not biological equivalence.

**Your opening question.** “I saw how your reward-learning paper distinguishes how inferred values update from how they translate into choices. In my project I face the parallel problem of phase dynamics versus the firing model. In the attractor project you mentioned, what candidate state is supposed to persist, and what observation would tell us that its dynamics changed?”

## 28. Translate the attractor questions into a cognitive task

Suppose a task presents a series of messages with ambiguous intent. A participant rates how threatening each message feels. Imagine a candidate internal state ranging from trusting to vigilant. This is a **hypothetical example** for discussion. It does not assert how Dr. Towner currently models threat or what data her lab has.

| Your HDCompass experiment | Possible analogy in a cognitive task |
|---|---|
| Hidden phase describes represented heading. | A hidden belief or vigilance level could describe how the person interprets evidence. |
| Spikes are noisy observations of phase. | Ratings, choices or response times are noisy observations of an inferred internal state. |
| A landmark or turn can move phase. | A reassuring or threatening cue can move the inferred belief. |
| Compare wake and sleep fitted dynamics. | Compare effects of conditions on updating, switching and observation variability. |
| Ask whether the system returns after a bump-shape disturbance. | After changing the input briefly, ask whether the inferred state persists, recovers or switches after the cue is gone. |

A few possible state shapes have different predictions. If there are two stable interpretations, small contradictory inputs may leave the current interpretation intact and a stronger input may switch it. If vigilance is a graded quantity with a single preferred baseline, you may see a smooth return after stimulation. If participants accumulate evidence until they respond, behavior may be captured by a leaky or nearly perfect integrator. None requires a ring, since trust and threat are not the two ends of a periodic angle.

**Concrete experiment to propose.** Vary cue strength and then present the same neutral evidence. If responses for the same evidence depend systematically on recent history, that can motivate state persistence or multiple basins. Learn the alternatives and test them: slow updating, perseveration, fatigue, individual differences and reward learning can all produce history dependence. Use randomized cue order, enough reversals or interruptions, and held-out trajectories. An observational model can describe persistence without locating its neural mechanism.

**What you would contribute.** Your skill is to derive competing predictions, fit the hidden process and observation rule separately, and test them on known synthetic cases and held-out measurements.

## 29. Compare a learning model with an attractor model

**A model to beat.** Let \(V_t\) be the estimated value of an option on trial \(t\). A simple update is \(V_{t+1}=V_t+\eta(R_t-V_t)\), where \(R_t\) is the reward just seen and \(\eta\) tells you how much the participant learns from the surprise. With \(\eta=0.2\), a value of 0.4 and a reward of 1, the new value is \(0.4+0.2(0.6)=0.52\). A separate number, often called inverse temperature, determines how strongly value differences influence choices. The same internal value can yield different choices if that parameter changes. Towner and colleagues used a richer learning model including distinct response to reward and non-reward. [Reward model and task](https://www.nature.com/articles/s44271-025-00306-6).

**An alternative hypothesis.** A system with two stable basins may recover toward its current interpretation after weak conflicting evidence and switch only after sufficiently strong or sustained evidence. A useful toy equation is \(\dot x=ax-bx^3+u(t)\), with \(a,b>0\). With zero input, two stable points sit at \(\pm\sqrt{a/b}\), with an unstable boundary at zero. A cue \(u(t)\) temporarily pushes toward one side. In a task, \(x\) could represent a candidate bias or interpretation. Test it directly against the learning baseline.

![Toy landscapes for a single stable state and two stable states. These curves illustrate candidate models only.](attractor-figures/toy-attractor-landscapes.png)

**How to decide between them.** Fit both on some cue sequences, then predict the timing of reversals on other sequences. Inspect whether the two-basin model accounts for history-dependent recovery or switching that the simpler learner misses. Simulate trials from both fitted models and ask whether your comparison would choose the generator correctly. With too few reversals or noisy outcomes, the evidence can be insufficient to identify the difference. Report that limitation.

**Interview payoff.** You can show that you know an attractor is an explanation that earns its place by predicting trajectories. Neither a sharp reaction nor a run of persistent choices is by itself proof of a basin. [Decision attractor model](https://pubmed.ncbi.nlm.nih.gov/12467598/), [context-dependent dynamics](https://www.nature.com/articles/nature12742).

## 30. A SURF-sized proposal you can defend

**Question.** “What evidence distinguishes a change in a latent state’s stability from a change in how that state is measured?” This question is narrow enough to start using your current code. If her lab has a relevant dataset, you can agree on the observed behavior and model together rather than promising a novel analysis on data you have not seen.

| Stage | Work | Concrete output |
|---|---|---|
| 1. Set a baseline | Reproduce the archived Mouse32 result and document which settings define the phase and observations. | A runnable benchmark, a diagram of fit versus test, and one known output report. |
| 2. Establish the ambiguity in simulation | Keep true phase dynamics fixed and vary firing gain or burstiness. Then vary true dynamics with matched firing. | Plot of false-positive and recovery rates across seeds. |
| 3. Compare observation and dynamics models | Add shared gain to the spike model, or add the equivalent choice-noise parameter to a toy cognitive model. | Held-out predictive errors, uncertainty checks and examples of where the models disagree. |
| 4. Apply with agreement about data | In a lab task, identify the time unit, cues, proposed hidden state and validation unit. Start with a simple learning or autoregressive baseline. | A falsifiable model comparison with a clear limit on what can be inferred. |

**Success condition.** A small project succeeds if it shows when two mechanisms can be distinguished and when they cannot. It does not need to find an attractor in an existing task. For example, if short trials make state persistence and response noise impossible to separate, you can quantify which additional reversals or perturbations would help. That informs the next experiment.

**What to ask about scope.** “Is there already a time series or task you’d like to model? Is the main hypothesis about how a state persists, how it responds to a cue, or which measurements reveal it?” Then ask what held-out data is feasible and whether an intervention exists. This shows you can take the theory seriously and deliver a tractable analysis.

**What to avoid promising.** You would begin with simulations and existing approved data. A new human experiment, new neural perturbation or suitable multimodal recording requires a different scope and resources.

## 31. Interview defense: answer the next question too

**“Why bring me a head-direction project?”** “It gives me a clear test bed for a hidden state. Heading is circular, and camera measurements let me check wake predictions. I can measure where inference breaks even in this favorable case, then carry those validation ideas to a task with a less obvious state.”

**“Where exactly are the attractor dynamics in your code?”** “The topology test is static. The dynamics enter through the HMM transition across phase and the decoded trajectories. The model stays on a circular grid. It does not estimate recovery off the ring. That makes phase diffusion a useful readout while leaving transverse stability as a new measurement.”

**“Why trust results if your HMM already assumes a circle?”** “I use a separate topology test on population activity, before decoding. The phase is also compared with tracked wake heading. The HMM is evidence about prediction conditional on a circular model, and the shuffle test supplies its own comparison for loop structure.”

**“If the two models predict the same spikes, how will you know which is right?”** “I need a measurement or intervention where their predictions differ. I would start with simulations where I independently change latent dynamics and the observation process. Then I’d look for a controlled cue, an independent group of neurons, or a task condition that constrains one of those mechanisms.”

**“Why is the uncertainty result important?”** “The decoder’s 90% sets covered only 64% in the camera-tuned wake check. A seemingly sharp trajectory can hide missing sources of variability. This matters for interpreting a swing in phase as a state switch or attributing stronger certainty to an attractor basin.”

**“What if my work has no ring?”** “I’d carry over the method of separating state, time dynamics and observations. I’d start with a geometry supported by your task: perhaps two candidate stable states, a graded variable or a simple learning rule. The ring is suitable for a compass and provides a known validation target, while the transfer is the model-comparison workflow.”

**Practice pattern.** Answer in one sentence first. If she asks for evidence, give one number and the condition under which you measured it. If she asks for a mechanism, give a competing explanation and a test.

## 32. Rehearse a complete 90-second research explanation

> “My project starts with an idea from attractor dynamics. If a population maintains an internal compass, different directions should correspond to different positions around a ring of firing patterns. I asked whether I could recover that ring coordinate from spikes alone.
>
> “I built two wake analyses. Persistent homology asks if the firing cloud has a dominant loop. Isomap gives me a coordinate, even when the loop test fails. I estimate each cell’s firing rate versus the recovered angle and run a circular probability model on 20 ms spike counts. The model uses nearby times to resolve ambiguous counts and tells me how dispersed its angle estimate is.
>
> “In Mouse32, the ring-tuned HMM had about 0.41 radians of archived blocked wake error, compared with 0.58 for independent bins. A train-only audit produced a similar result in that recording. In 21 of 22 postsubiculum sessions the model fitted higher diffusion during slow-wave sleep than wake. That pattern could come from faster phase or from changes in firing the observation model did not capture.
>
> “The part I’d build on is separating those mechanisms. A ring gives me a candidate state space. For an attractor claim, I would want to measure whether a push across it relaxes back while a push along it persists. When you mentioned your attractor work, I wondered what intervention or task history could serve the same role for the cognitive state you’re studying.”

**Three warnings to keep in your notebook.** Wake tuning transfers to sleep, which leaves real sleep ground truth unknown. Mouse32 topology settings were developed on that recording. Archived PoSub wake errors are in sample. These limits make your proposals more specific.

**Three good questions to bring.** Which measurements currently constrain the state in her model? What two explanations are hard to tell apart? Would an existing trial structure, reversal or interruption help distinguish them? The strongest conversation may start with her answer to the first question. Adjust the model to her data, rather than using the research vocabulary to guess her question.

## 33. Last-page reference: open the evidence during practice

Use this page if an interview question sends you to the exact function or report. The fuller research companion includes the exhaustive source and artifact index.

| If asked about… | Open… |
|---|---|
| NWB fields and state intervals | [Mouse32 loader](../src/hdcompass/datasets.py#L54) and [PoSub loader](../src/hdcompass/datasets.py#L111). |
| Which spikes are counted, and when | [NumPy binning and features](../src/hdcompass/features.py#L8). |
| What the topology detector compares | [Persistence calculation](../src/hdcompass/topology.py#L29), [null test](../src/hdcompass/topology.py#L145), [frozen settings](../docs/results/validation/decisions.json). |
| How phase and tuning are learned | [Isomap and circle](../src/hdcompass/manifold.py#L11), [rate curves](../src/hdcompass/tuning.py#L10). |
| Why JAX, an FFT and resets are used | [Forward–backward](../src/hdcompass/decode.py#L67), [transition and σ search](../src/hdcompass/decode.py#L32). |
| The true limits of the results | [Frozen Mouse32](../docs/results/mouse32_frozen/report.json), [wake checks and coverage](../docs/results/validation/real.json), [PoSub paired tests](../docs/results/dandi000939/summary.json). |
| The full code audit and per-session lookup | [Complete research companion](hdcompass-research.pdf), [archive](../docs/archive.html). |

**Evidence levels.** “The saved report shows…” for numerical results. “My audit checked…” for the train-only Mouse32 rerun. “My interpretation is…” for why firing or phase may differ in sleep. “I would test…” for recurrence, transverse attraction and a possible collaboration.

**One line to remember.** The ring is where activity can lie. The decoder estimates how a coordinate moves. An attractor explains why displaced activity comes back.

**Version context.** Walkthrough grounded in the HDCompass snapshot audited at commit 82a5d38d146d01533cd614a8a6a5838edfe99ff0 and its archived reports. Illustrations marked toy describe example models. The underlying code and prior study guides were left intact.
