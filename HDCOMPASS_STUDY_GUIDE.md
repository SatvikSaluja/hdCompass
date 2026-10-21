# HDCompass research audit and SURF study guide

Baseline commit `82a5d38d146d01533cd614a8a6a5838edfe99ff0`. Source references give repository paths and exact lines at that revision. Numerical results refer to saved artifacts unless identified as an audit check. Mechanistic explanations and proposed extensions are hypotheses.

## Contents

- [Part I · Learn HDCompass from scratch](#part-i--learn-hdcompass-from-scratch)
- [Part II · Research-level audit](#part-ii--research-level-audit-and-interview-reference)
- [Data and preprocessing](#3-data-and-preprocessing)
- [Persistent homology](#4-persistent-homology-and-codensity)
- [Isomap, angles and tuning](#5-isomap-angle-coordinates-and-tuning)
- [Circular HMM and uncertainty](#6-derive-the-circular-hmm)
- [Experiments and saved results](#7-experiments-and-what-the-artifacts-establish)
- [Independent audit checks and figures](#8-audit-checks-and-how-to-read-the-figures)
- [Methods critique and proposed experiments](#9-prioritized-methods-critique-and-next-experiments)
- [Towner connection](#10-connecting-the-interview-to-computational-cognitive-neuroscience)
- [Interview questions](#11-difficult-questions-with-defensible-answers)
- [Repository and artifact index](#appendix--artifact-and-source-index)

## Part I — Learn HDCompass from scratch

**Start with Lesson 1 and go in order.** Each lesson gives you a picture, a small calculation and a question you can answer aloud. You only need addition, division and the idea that an angle wraps around. Whenever a new equation appears, read the sentence immediately before it. The real repository uses many more neurons, time bins and possible angles than the example. The small example is here so you can see every step.

[1–2 · Start with spikes](#lesson-1--what-are-we-trying-to-recover) · [3–4 · Find the ring and read its angle](#lesson-3--how-can-a-cloud-of-points-have-a-hole) · [5–7 · Decode a heading by hand](#lesson-5--learn-what-a-firing-rate-says-about-an-angle) · [8–10 · Read results and practice your defense](#lesson-8--read-the-real-project-results-one-question-at-a-time)

### Your plan through December 17

| Day | Read | Finish with |
|---|---|---|
| Dec 12 | Lessons 1–2 | Explain how five spike times become a row with four numbers. |
| Dec 13 | Lessons 3–4 | Draw a loop, explain the barcode, and say where a decoded angle comes from. |
| Dec 14 | Lessons 5–7 | Calculate one firing rate, update a probability by hand, and explain σ and uncertainty. |
| Dec 15 | Lessons 8–9 | Read the real Mouse32 figures. Explain what the sleep results show and where the validation is limited. |
| Dec 16 | Lesson 10 and Part II | Practice the interview questions and use the audit to look up the points you cannot yet defend. |
| Dec 17 | Review | Give the one-minute explanation from memory, then answer the three hard questions at the end of Lesson 10. |

### Lesson 1 — What are we trying to recover?

Imagine a mouse in a square room. It is standing in the same spot the whole time, but it first faces east, then north, then west. Its **position** stayed the same. Its **head direction** changed. For this guide, east is 0°, north 90°, west 180° and south 270°. One full turn brings you back to the same heading. The data’s actual reference frame depends on the tracking setup. Python does most angle arithmetic in **radians**. A full turn is 360° or $2\pi$ radians, so 1 radian is about 57°.

Some neurons are **head-direction cells**. An east-preferring neuron tends to fire frequently when the mouse faces east. It can still fire when the mouse faces north or west. A neuron fires a brief electrical event called a **spike**. Scientists collect those events, associate them with recorded units and turn them into lists of timestamps. HDCompass begins with these lists in files called **NWB** files. It also receives time intervals labeled wake, REM and slow-wave sleep. An interval is just a start and an end time.

Suppose we have four neurons. Call them E, N, W and S for the directions in which they generally fire most. If E fires much more than W, that is a clue about heading. If N and E both fire, several headings remain plausible. The project asks two things.

1. Can we find a compass-like structure in the **joint** activity of these cells without showing the algorithm the measured heading?
2. Can we use that structure to estimate the neural compass during both waking and sleep and measure how its activity changes?

To check the first answer, we have a camera-derived heading during wake. That recorded heading is the **reference** for validation. During sleep we can estimate which wake-like activity pattern the neurons resemble. There is no independent camera measurement of an internal, possibly changing, compass when the physical head lies still.

**Code stop.** Open [the Session definition](src/hdcompass/datasets.py#L20). Read only the five fields first. Explain which field contains events, which contains measured heading, and which three delimit the periods of interest.

**Say it back.** “A spike tells me that one neuron fired at one instant. Direction is something I infer from which neurons fired together and how strongly.”

### Lesson 2 — What does one data point look like?

Take a 100-millisecond window beginning at 0.00 seconds. One millisecond is one thousandth of a second, so the window ends at 0.10 s. Suppose the event lists for E, N, W and S contain these timestamps.

| Unit | Spike timestamps in seconds | Count in [0.00, 0.10) |
|---|---|---:|
| E | 0.012, 0.045, 0.064, 0.100 | 3 |
| N | 0.030 | 1 |
| W | none | 0 |
| S | 0.077 | 1 |

The bracket on the right is open. A spike at 0.100 s goes in the **next** bin. The first row is therefore **[3, 1, 0, 1]**. One column per cell. One row per time window. A row is often called a **vector**, which here just means a list of numbers in a fixed order. Matching that order matters throughout the code.

Even if the mouse stays facing east, the next row could be [1, 0, 0, 2]. Spike counts fluctuate. The geometry branch makes four adjustments so those fluctuations are less likely to dominate.

1. **Exclude very quiet neurons.** A unit with 40 spikes over 100 seconds averages 0.4 spikes/s, or 0.4 Hz, so it misses the 1 Hz default floor. The cutoff uses the whole chosen wake interval in the main run.
2. **Take square roots.** Counts 0, 1, 4 and 9 become 0, 1, 2 and 3. This compresses large counts and makes comparisons less dominated by firing magnitude.
3. **Smooth each neuron through time.** Replace each value by a weighted average of nearby values, giving the closest bins the most weight. For a simple illustration, if three values are 0, 2, 0 and their weights are ¼, ½, ¼, the averaged middle value is 1. The real code uses a Gaussian, a bell-shaped set of weights, and processes each epoch separately.
4. **Standardize each column.** Subtract the cell’s own average and divide by the amount the cell typically varies, its **standard deviation**. If average is 2 and SD is 0.5, a value of 3 becomes $(3-2)/0.5=2$. This is a **z-score**. A z-score is an adjusted number and can be negative.

The result is a table of processed features that describes population patterns. Later, the decoder goes back to original spike timestamps and builds **20 ms raw counts**. The two bin widths serve different purposes: stable geometry versus fast time resolution. The decoder’s count probability model expects whole spike counts.

**Code stop.** Read [bin_counts](src/hdcompass/features.py#L8) for the time-window rule, then [population_rates](src/hdcompass/features.py#L44) for the four adjustments. Trace the first row through the timeline diagram below.

**Check.** A unit has eight spikes in one 100 ms bin. Is its rate for that bin 8 Hz or 80 Hz? It is 80 Hz, because $8/0.1=80$. The raw count supplied to the decoder in a bin is a count, while tuning curves are in Hz.

### Lesson 3 — How can a cloud of points have a hole?

Picture the rows before noise and feature scaling. Facing east gives strong E. Gradually turning north raises N and reduces E. West raises W. After south, E rises again. A simple way to **look** at these four-neuron patterns is to plot the difference E − W horizontally and N − S vertically. East lands on the right, north at the top, west on the left, south at the bottom. Intermediate directions fill the gaps. The points trace a loop in that picture. The actual software discovers directions from the data without being handed this E − W trick.

The four firing rates live in **four-dimensional activity space** because four numbers describe each point. The ideal heading curve has **one intrinsic dimension** because one number, phase around the loop, specifies a point. Bumpy firing and extra variables make the cloud thicker. **Topology** asks questions about the shape, such as whether it has a hole. **Geometry** also cares about distances and angles. A circle and a squashed oval both have one hole, even if measuring angles around them gives different results.

Here is how **persistent homology** turns a hole into something we can measure.

1. Draw six dots equally spaced on a circle with consecutive dots 1 unit apart. Choose a maximum distance of 0.9. Nothing connects.
2. Raise the cutoff to 1. Neighboring dots connect and form one closed chain. The hole has appeared. This cutoff is its **birth** in the idealized example.
3. Raise the cutoff again. More edges and groups of three mutually connected dots appear. The method includes a filled triangular face for such a group. Once the original loop can be filled by faces, it stops representing a hole. For these six ideal dots the first hole dies at the next-nearest neighbor distance, about 1.73.
4. Draw a bar from 1 to 1.73. Its length tells you how long the hole survives as the distance threshold changes. A **barcode** draws all the bars of interest. **H1** is the label for one-dimensional holes.

HDCompass takes the longest bar length divided by the second-longest. If they are 0.72 and 0.18, the ratio is 4. A big ratio becomes evidence only relative to a control. To make a control, the code shifts each neuron’s sequence forward by a random offset and wraps the end around. Imagine your original columns were aligned to one clock. Shifting one column changes which rate values sit beside values in other columns, while each neuron retains its own sequence on a circular clock. If none of 20 shuffled ratios reaches the observed ratio, the reported p-value is $(1+0)/(20+1)$, or 0.0476. This is a statement about that shuffle procedure, not a 95.2% probability the circuit is a ring.

The code often retains the denser half of the cloud before measuring shape. A stray point in the middle can supply new short connections and fill the hole earlier. A density filter can help in that case. It can also remove sparsely visited headings and leave an incomplete ring. Both outcomes occur in the recorded project checks.

**Code stop.** In [h1_persistence](src/hdcompass/topology.py#L29), locate the library call to Ripser and the division of the top two lifetimes. In [is_ring](src/hdcompass/topology.py#L145), locate the separate Boolean verdict and p-value.

**Say it back.** “The barcode tests the shape of the processed spike cloud. It does not assign each time point a heading. A ring-shaped cloud can come from a shared circular input even in a population without recurrent connections.”

### Lesson 4 — How does the software put a number on the loop?

Imagine a hiking trail that loops around a lake. Two points on opposite shores may be close on a straight-line map, but walking along the trail takes longer. The **graph** in Isomap is like a map of allowable local steps: each recorded point connects to nearby points in population space. The distance between two faraway points means the total length of the shortest path along those local connections. Isomap then finds two plotting coordinates for all the points that approximate those path distances.

The code first uses **PCA**, principal component analysis. Imagine viewing a stretched football-shaped cloud. The direction along its longest axis explains more variation than one across its narrow side. PCA finds directions like that from the data, keeping up to 10 before Isomap. PCA is a linear change of coordinates. Isomap uses the neighbor graph to capture curves.

On the resulting two-dimensional plot, the software fits a circle center and computes the angle of each dot from that center. For a center at (0,0), (1,0) is 0°, (0,1) is 90°, and (−1,0) is 180°. The code calls this angle function **atan2** because it uses both coordinates and can distinguish opposite quadrants. The resulting direction is called **phase**. A badly distorted plot can still return an angle, so a number alone tells you nothing about how good it is.

The plotting algorithm might place the cluster corresponding to physical east at 120°, or put clockwise and anticlockwise in reverse order. This is normal because the neural data alone have no printed compass labels. **Alignment** uses tracked wake angle to fit one constant rotation and, if needed, a reflection. For example, estimated [120°, 210°] aligned to measured [0°, 90°] needs a rotation of −120°. This can fix a rotated picture. It cannot repair a map that squeezes 180° of headings into 30° in one part of the ring.

**Code stop.** Read [embed](src/hdcompass/manifold.py#L11), then [ring_angle](src/hdcompass/manifold.py#L46), then [align](src/hdcompass/align.py#L8). Return to the [pipeline](src/hdcompass/cli.py#L105), where topology and Isomap run independently.

**Check.** If the density filter makes the barcode pass, must it make angle estimates better? No. The pipeline never sends the filtered cloud into Isomap. Those are independent branches.

### Lesson 5 — Learn what a firing rate says about an angle

After Lesson 4 the software has a time series of wake phase estimates. To learn **tuning**, count a neuron’s spikes at each candidate phase and divide by the amount of time spent there. Suppose E fires 30 times during 1 second at east, and 40 times during 4 seconds at north. E fired *more actual spikes* during north because north was visited longer. Its estimated rate is still higher at east, 30 Hz versus 10 Hz.

Use the following rates for our four neurons. Our toy data have four angle bins. The real code uses 60. Since real phase bins are visited unevenly, it fills unvisited directions and averages over neighboring angles to stabilize estimates. North and south are both next to east on a circle, so smoothing wraps around the seam.

| Angle being considered | E rate | N rate | W rate | S rate |
|---|---:|---:|---:|---:|
| East | 30 Hz | 10 Hz | 1 Hz | 10 Hz |
| North | 10 Hz | 30 Hz | 10 Hz | 1 Hz |
| West | 1 Hz | 10 Hz | 30 Hz | 10 Hz |
| South | 10 Hz | 1 Hz | 10 Hz | 30 Hz |

This table is a **model from angle to spikes**. Decoding asks the inverse question: given the spikes, which angle most likely produced them?

**Code stop.** See [fit_tuning](src/hdcompass/tuning.py#L10). Read the comments on bins, smoothing and the 0.05 Hz floor. That floor keeps a model from assigning impossible zero probability to a spike just because it observed no spikes in one training category.

### Lesson 6 — Decode two moments with pencil and paper

First decode one 20 ms bin in which E fires once and all the other cells are silent: **[1, 0, 0, 0]**. Our rate table predicts, for east, expected counts **[0.60, 0.20, 0.02, 0.20]**, because 20 ms is 0.02 s. Expected counts can be fractional even though observed counts are whole numbers.

The **Poisson** model gives a probability to each possible number of spikes from an expected count. For our example, you only need two rules. At an expected count of $\lambda$, the probability of zero is $e^{-\lambda}$ and of one is $\lambda e^{-\lambda}$. The superscript is just the exponential function. It produces a number between zero and one when the input is negative. Assuming the four counts are independent once we know the angle, multiply the four probabilities. For east that gives $0.60e^{-1.02}$. Every angle in our toy table has the same total expected count, 1.02, so the exponential is the same for all angles and cancels when calculating relative probabilities. All four likelihoods are therefore proportional to **0.60, 0.20, 0.02, 0.20**.

Suppose the four angles were equally plausible before the bin. Multiply by that equal **prior**, then divide each weight by the sum so they add to 1. This gives your **posterior**, the angle probabilities after seeing the spikes.

| Heading | Probability after one E spike | Prediction for next bin | Probability after one N spike in next bin |
|---|---:|---:|---:|
| East | 0.588 | 0.467 | 0.374 |
| North | 0.196 | 0.226 | 0.544 |
| West | 0.020 | 0.080 | 0.064 |
| South | 0.196 | 0.226 | 0.018 |

The middle column is how the **hidden Markov model**, or HMM, uses time. “Hidden” means we do not observe the neural phase. “Markov” means the next phase has a probability distribution determined by the current one under this model. Use a toy rule: 70% stay where you are, 14% go to either neighbor, 2% go to the opposite heading. The prediction for east is $0.70(0.588)+0.14(0.196)+0.14(0.196)+0.02(0.020)\approx0.467$. The other angles get their own weighted sums. When N fires once in the new bin, multiply each predicted probability by its relative likelihood **[0.20, 0.60, 0.20, 0.02]** and renormalize. North wins, but east is still plausible because the last bin strongly favored it. An independent-bin decoder starts over with a uniform prior and gives east about 0.196 here.

The real transition kernel spreads phase around the circle like a wrapped bell curve. Its spread depends on a parameter called **σ**, pronounced sigma. In this model a larger σ makes a larger step away from the current phase more plausible. It does not mean that phase usually steps in a specific direction. During fitting, the code tries 12 σ values and chooses the one under which the observed spike sequence has greatest probability. The **FFT** speeds up the repeated weighted sums. Because east and west use the same neighbor weights in rotated order, the same calculation can be applied around the whole ring efficiently.

So far we read forward in time. **Smoothing** also uses later spikes to refine earlier probabilities, within each epoch. If several later bins favor north, the model may revise its first east-heavy estimate toward north. **Filtering** would keep the original estimate of the first bin because the future was unavailable at that time. HDCompass uses smoothing.

**Code stop.** In [forward_backward](src/hdcompass/decode.py#L98), find the line that builds the count likelihood and calls the numerical recursion. In [_fb](src/hdcompass/decode.py#L67), identify the forward and backward passes, then look at [fit_sigma](src/hdcompass/decode.py#L176).

**Practice.** Explain why the same rates can be used in the independent and HMM decoders even though their answers differ. They have the same evidence for the current counts. They use different predictions before those counts arrive.

### Lesson 7 — Report an angle, an error and uncertainty

A **posterior** gives probabilities over all angles, but a results plot usually needs one angle per time bin. Draw each angle as a unit arrow. Give each arrow a length equal to its probability and add the arrows. The direction of the sum is the **circular mean**. For the first E-spike row, the north and south arrows cancel, and east overwhelms west. The estimate points east. The sum has length about 0.568, and **circular variance** is $1-0.568=0.432$. If all probability were on east, the resultant length would be 1 and the variance 0. If equal probability were on east and west, the arrows would cancel and variance would be 1 even though both peaks are narrow. An average angle from near-canceling arrows can be misleading.

To compare an estimate with tracked heading, use the **shortest** distance around a circle. If the estimate is 2° and truth is 358°, the error is 4°. **Mean absolute error**, or MAE, averages those errors over time. For three errors of 4°, 8° and 12°, MAE is 8°. In the real Mouse32 archived blocked validation, the ring-tuned HMM got about 0.406 rad, which is about 23°. It is an average direction error. Some predictions were better and others worse.

To test **calibration**, ask how often reality falls inside the sets the model calls likely. For each time point, take the most probable angle bins until they hold at least 90% of the posterior probability. Then check whether the measured angle was in that set. If the model is calibrated at that level, the set should contain the measured angle about 90 times per 100 comparable predictions. The archived real wake check contained it only about 64 times per 100. This example used the decoder tuned to measured heading, so its coverage does not establish calibration for neural-only phase in sleep.

**Code stop.** Compare the point and variance computation in [decode](src/hdcompass/decode.py#L210) with the empirical check in [hpd_coverage](scripts/validate.py#L69).

**Check.** Could a model declare one narrow distribution every time and still miss often? Yes. Narrowness says how confident the model is. Coverage checks whether that confidence is deserved.

### Lesson 8 — Read the real project results one question at a time

**Mouse32 asks whether we can recover a meaningful phase in a real thalamic recording.** Think of the thalamus as one region in the broader head-direction system. Mouse32 provided 31 units from anterodorsal thalamus; 19 passed the normal wake firing filter. The archived blocked comparison uses the same held-out 60 s time blocks for the different decoders. The neural-phase HMM’s average error was 0.406 rad, versus 0.581 rad when decoding each bin independently. Using the actual tracked angle to train tuning improved the benchmark to 0.207 rad. That supervised benchmark has information the label-free fit intentionally does not use. The comparisons suggest both time continuity and good tuning matter.

**How to catch the validation issue.** A training set teaches the algorithm. A test set checks how it works on fresh observations. In the archived blocked check, the tuning curves, diffusion and alignment were trained per fold, but the wake manifold had already seen neural observations from both folds. The audit recomputed the pipeline with the feature and manifold fits restricted to training data; the error was 0.401 rad for the ring-tuned HMM in that check. It is one recording, so the audit cannot infer that there is no leakage problem in every use or guarantee performance on other animals.

**PoSub asks whether the analysis pattern transfers.** PoSub is another brain region in this circuit. On 22 sessions the code used the same settings but fitted a new model for each session. SWS σ exceeded wake σ in 21 of 22. This supports a repeatable difference in how the fitted phase behaves across states. The wake topology detector passed in 12 of 22, and wake decoding errors in this cohort were calculated in sample. The inference unit for the comparisons is the session, not each of the hundreds of thousands of time bins.

**Simulation asks what happens when we know the true answer.** The code invents a phase, generates spiking from it, and checks the recovered phase against the original. This makes it possible to measure sleep errors and test whether the decoder misses sudden changes. In the simulation, the default decoder missed many large SWS steps. That experiment shows how the model can blur fast changes. The simulations use deliberately simplified neurons, so a successful check there has a narrower scope than direct validation in real sleep.

**Read a figure with me.** In the Mouse32 embedding, find two clusters along the color gradient and trace how the color changes around the cloud. Then examine the barcode and compare its longest blue bar with the others. The picture on the left is the coordinate fit. The barcode on the right uses distances from the separate topology branch. The plots can agree, but they use different procedures.

### Lesson 9 — How does this become a neuroscience question?

Suppose a group of cells that prefer north are all firing together, forming a **bump** of high activity among neurons ordered by preferred heading. A **ring attractor** is a theory for how that bump is maintained and moved. Cells with similar preferred angles can support each other. The circuit limits activity elsewhere, keeping the bump concentrated. Signals about the animal’s turn or cues about the environment can move the bump around the ring.

Make two thought experiments.

1. Push activity **along** the ring from north toward east. In a perfectly symmetric continuous attractor, it can stay at a new phase when you stop pushing.
2. Change the bump shape **away** from the ring, for example by temporarily spreading activity across many directions. An attracting circuit should relax back to a concentrated bump.

A circular input is enough to create ring-shaped activity in the four-neuron example without any neuron feeding back to any other. Thus HDCompass can detect the ring and measure an apparent phase change even in a model with no recurrent dynamics. To test the attractor idea directly, compare different mechanisms or observe how the state responds to perturbation. That is the scientific gap you can discuss in the interview.

**Do not confuse three numbers.** σ governs the model’s allowed step sizes. Decoded speed measures how fast the reported mean angle changes over a chosen time bin. Circular variance measures how spread out the model’s inferred angle is. They can all increase in SWS because the phase actually moves faster, because firing becomes less informative, or because both happen. Existing uniform-rate rescaling was a limited check. A research extension would build state-specific spike models and test whether the diffusion difference survives after accounting for those changes.

### Lesson 10 — Defend one claim before adding the next

Build the interview explanation in three passes.

**Pass 1, one sentence.** “I used spikes from groups of head-direction neurons to recover an internal compass and compare its phase during waking and sleep.”

**Pass 2, four sentences.** “I turn spike times into population activity patterns, and a ring is the expected shape because heading wraps around. I test for a loop with persistent homology and use Isomap to estimate where the activity lies around it. I learn how neurons fire at each recovered phase and use a circular HMM to track that phase in noisier 20 ms bins. Across a second dataset the model usually fitted faster SWS phase motion, but the sleep heading has no independent ground truth and the model was overconfident in a wake calibration test.”

**Pass 3, name one question you can test.** “Does the SWS diffusion difference survive a model that also permits state-dependent firing rates and correlated activity?” Explain what you would hold fixed in a simulation, what you would vary, and which held-out score would make you change your mind.

Practice the questions below before reading the technical answers in Part II.

- **“Why isn’t the ring itself proof of an attractor?”** A feedforward code receiving a common circular input gives a ring. Attraction predicts return after a push away from the ring. They are distinguishable only by additional evidence.
- **“If your best decoder is overconfident, can it still be useful?”** Yes. Point error and calibration ask different questions. The HMM can give a good mean angle while giving too much probability to angles near it. I can compare point errors and report the undercoverage without pretending to know sleep error bars.
- **“What will you bring to my project?”** I can model latent states from noisy signals, test whether an apparent change comes from dynamics or from the measurement process, and audit how validation choices affect claims. Ask which kind of attractor and measurements Dr. Towner had in mind rather than guessing. The public-source context is in Part II §10.

**You are ready for Part II when you can follow a spike through binning, phase recovery, tuning, decoding and validation aloud.** Read the technical chapter for one step at a time. Keep the toy example beside it. You do not need to learn every derivative before you can explain a result.

### Quick reference for unfamiliar words

| If you see… | Read it as… |
|---|---|
| Unit, spike, rate, Hz | A recorded neuron’s candidate identity, one firing event, expected events per unit time, events per second |
| Vector, dimension, population state | List of measurements, number of coordinates, one simultaneous set of neural measurements |
| Manifold, embedding, latent phase | Organized shape traced by points, coordinates for displaying that shape, inferred angle hidden from the recording |
| Topology, barcode, H1, shuffle | Hole/connection structure, list of feature lifetimes, loop features, a comparison that disrupts simultaneous patterns |
| Tuning, occupancy, emission | Rate versus angle, time spent near an angle, probability of spikes given the angle |
| Prior, likelihood, posterior | Probabilities before new spikes, how plausible those spikes are given each angle, probabilities after the update |
| Transition, diffusion, reset | Probabilities of changing state, spread of phase from step to step, restarting an epoch with a fresh prior |
| MAE, σ, credible set, coverage | Average absolute angle error, model diffusion scale, a region holding stated posterior mass, frequency that reality lies in that region |
| Held out, in sample, leakage | Excluded from relevant model fitting, scored on fitted observations, test information entering a fit |
| ADn, PoSub, REM, SWS | Anterodorsal thalamus, postsubiculum, rapid-eye-movement sleep, slow-wave sleep |

## Part II — Research-level audit and interview reference

Use these chapters as lookups while you revise. The audit follows the same order as the lessons and includes equations, source-line references, observations from the archived reports and unresolved interpretations.

## 1. The project in 90 seconds

> An animal’s heading is circular. I asked whether simultaneous spikes were sufficient to recover a compass coordinate without tracked angles in the fit, and whether that coordinate supported a probabilistic comparison of wake, REM and slow-wave sleep. I used independent analyses for wake topology and phase estimation. Persistent homology tests for a dominant loop. Isomap and a circle fit estimate phase, which becomes the predictor for spike tuning. A circular Poisson HMM decodes the phase and its uncertainty in each state. Mouse32 gave 0.406 rad wake error under blocked validation with a shared manifold fit. In 22 postsubiculum sessions the in-sample median was 0.357 rad, and the fitted SWS diffusion scale exceeded wake in 21 of 22. Wake topology passed in 12 of 22. The major caveat is that nominal 90% credible sets covered only 64% of tracked headings for the head-tuned wake benchmark. My next experiment would separate state-dependent spike statistics from changes in phase dynamics.

Keep four questions separate. Representation asks whether spikes encode heading. Topology asks whether the activity space contains a loop. Geometry asks whether distances along it correspond to physical angle. Dynamics and mechanism ask whether activity returns to the ring after perturbation and which circuits produce that attraction. The project estimates representation, wake topology and effective phase dynamics. Testing isometry, transverse stability and causal mechanisms requires further observations.

## 2. Neuroscience and research lineage

**Single cells and populations.** Heading refers to orientation of the head in an external reference frame. Position, head direction, travel direction and body orientation can vary independently. A tuned neuron has a firing-rate function $f_i(\theta)$ and a preferred heading. $F(\theta)=(f_1(\theta),\ldots,f_N(\theta))$ traces a circle in $N$-dimensional rate space if it is continuous and distinct across angles. Its intrinsic dimension is one. Count noise, other encoded variables, shared gain and transient states give the cloud thickness. ADn is anterodorsal thalamus. PoSub is postsubiculum, also called dorsal presubiculum. Vestibular and other self-motion cues can update phase by path integration. Visual landmarks anchor phase and correct drift. Rotating a landmark probes the balance between those information sources. Sleep decoding assigns the phase of a wake-like firing pattern. Tracked physical heading does not give sleep ground truth. [Taube, Muller and Ranck 1990, quantitative description](https://doi.org/10.1523/JNEUROSCI.10-02-00420.1990), [environmental manipulations](https://doi.org/10.1523/JNEUROSCI.10-02-00436.1990), [mechanisms review](https://pubmed.ncbi.nlm.nih.gov/31874068/).

**Derive the attractor.** A canonical rate field for cells indexed by preferred angle $x$ follows

```math
\tau\partial_t r(x,t)=-r(x,t)+\phi\left[\int_0^{2\pi}W(x-y)r(y,t)\,dy+I(x,t)\right].
```

If the dynamics respect rotational symmetry and a stable bump $r_0(x)$ exists, all shifts $r_\theta(x)=r_0(x-\theta)$ satisfy $G(r_\theta)=0$. Differentiate to get $DG(r_\theta)\partial_\theta r_\theta=0$. The tangent mode is neutral. An attracting ring also requires transverse perturbations to decay. Local excitation with broader inhibition can stabilize the bump, and odd or velocity-dependent connectivity can move it. Finite-size disorder can pin phase and produce preferred locations. A reduced model could be $d\theta=[v(t)+b(\theta)+k_c\sin(\psi-\theta)]dt+\sigma\,dW_t$, where $v$ is self-motion drive, $b$ intrinsic drift, $\psi$ a cue and $W_t$ Brownian motion. The implemented kernel includes zero-drift diffusion and optional uniform jumps. It estimates neither the rate field nor its Jacobian. A feedforward population driven by a common circular input produces comparable geometry. The simulator is exactly such a counterexample. Candidate tests include persistence in darkness, faster transverse than tangential relaxation, and targeted perturbations that shift phase or disrupt bump shape. [Zhang 1996](https://pmc.ncbi.nlm.nih.gov/articles/PMC6578512/), [Kim et al. 2017, targeted perturbation in flies](https://doi.org/10.1126/science.aal4835), [Turner-Evans et al. 2020, anatomy and physiology](https://pmc.ncbi.nlm.nih.gov/articles/PMC8356802/).

| Reading | What to learn | What HDCompass repeats or changes |
|---|---|---|
| [Peyrache et al. 2015](https://www.nature.com/articles/nn.3968) | Ensemble organization in ADn/PoSub during sleep, and accelerated decoded signal in SWS | Reanalyzes Mouse32 from this work. Qualitatively reproduces faster SWS phase under a different decoder. The original pairwise correlations and circuit analyses are outside this implementation. |
| [Chaudhuri et al. 2019](https://doi.org/10.1038/s41593-019-0460-x) | Intrinsic population ring, blind phase, isometry and wake–REM comparison | Closest conceptual predecessor. This repo estimates a polar Isomap coordinate and a separate lifetime-ratio statistic. Its PH operates in wake only. Chaudhuri et al. used density thresholding, periodic spline coordinates in population space and direct on-/off-manifold dynamics, so neither density filtering nor neural-only phase is new in principle. Direct wake–sleep manifold invariance and isometry are untested here. |
| [Rybakken, Baas and Dunn 2019](https://pubmed.ncbi.nlm.nih.gov/30462582/) | Decode heading from population activity using cohomological features | Particularly close prior art. Their circular coordinate is explicitly derived from the persistent class; HDCompass decouples that diagnostic from its coordinate fit. |
| [Rubin et al. 2019](https://doi.org/10.1038/s41467-019-12724-2) | Recover variables from neural recordings without measured behavior as training labels | Prior art for label-free recovery. Persistent cohomological coordinates are an alternative to the polar coordinate. |
| [Carlsson et al. 2008](https://redwood.berkeley.edu/wp-content/uploads/2018/08/carlsson-ijcv08.pdf), [Bauer, Ripser](https://doi.org/10.1007/s41468-021-00071-5), [Tenenbaum et al. 2000](https://doi.org/10.1126/science.290.5500.2319) | Codensity, persistent homology computation, graph geodesics | Established algorithms assembled for this application. |
| [Zhang et al. 1998](https://doi.org/10.1152/jn.1998.79.2.1017), [Rabiner 1989](https://doi.org/10.1109/5.18626) | Poisson population decoding, state-space filtering and smoothing | Predecessors for the independent-bin benchmark and HMM. |
| [DANDI 000939, analyzed version](https://doi.org/10.48324/dandi.000939/0.260512.1701), [Duszkiewicz et al., sleep sequences](https://www.sciencedirect.com/science/article/pii/S0960982224006912) | PoSub recordings and NREM-dependent changes in spiking | External region/dataset evaluation. Stable phase during some UP transitions can coexist with rapid or uncertain phase elsewhere. |

**What you can own.** The executable integration, FFT grid smoother and epoch resets, alternative baselines, calibration and synthetic experiments, development rules, and cross-region evaluation are contributions of this repository. The broad theory, datasets and constituent methods are credited to prior work. Git records the initial topology/phase work at `5c3ba77`, decoder at `83c4c17`, PoSub runner at `1c9ceb8` and frozen default at `6b49e03`.

## 3. Data and preprocessing

Input is NWB with **sorted spike trains**, tracked angle and annotated state intervals. The repository starts downstream of electrode acquisition, spike sorting, pose tracking, cluster quality control and sleep scoring.

- **Mouse32-140822.** `src/hdcompass/datasets.py:15` names the OSF source. `_download` at line 41 streams with a 60 s timeout to a unique temporary file, then atomically replaces the target. `load_mouse32` at line 54 uses an explicit path or the local cache, then Pynapple reads NWB. Lines 74–79 select `location == "adn"`, `ry` for tracking, tagged wake intersected with tracking support, plus `rem` and `sws`. It assumes the source angle is already in the expected convention. Saved full run has 31 ADn units, 19 selected, and 1958.861/2565/12402 seconds of wake/REM/SWS. [Mouse32 NWB source](https://osf.io/jb2gd/).
- **PoSub.** `_read_000939` at `src/hdcompass/datasets.py:82` reads the ragged spike values and end indices, unit IDs and metadata, epoch tags with end indices, sleep-state names/intervals, and `processing/behavior/CompassDirection/head-direction`. `load_dandi000939` at line 111 uses HDF5 locally or remfile streaming, then saves an NPZ cache atomically via a temporary filename. The key is only the asset or path stem, which can collide for same-named local files, and concurrent writes share the temporary name. Lines 157–181 reconstruct trains and keep all units. HD, excitatory and fast-spiking flags are metadata. Exact joined tag `wake_square` selects the first arena without pooling rotated arenas. Finite tracking values are wrapped. Support is clipped at the first and last finite timestamp, so interior dropouts remain possible. `rem` and `nrem` map to REM and SWS. NREM/SWS naming does not establish identical scoring protocols in both datasets. The `Session` “ADn units only” comment at line 27 applies to Mouse32. [Pinned archive](https://dandiarchive.org/dandiset/000939/0.260512.1701).
- **Cohort.** `scripts/run_dandi000939.py:29` pins version `0.260512.1701`; `assets` at line 34 filters paths containing `ogen` on one API page requesting 200 entries. No pagination or checked-in asset-ID manifest. The 22 archived names have unique subject prefixes. The statistics are session-level and would need grouping for repeated subjects. `main` at line 118 reloads input metadata before resuming from any existing per-session reports, so old outputs can mix settings. Sleep shorter than 1 s is skipped by `cli.py:100`, while REM below 60 s is excluded from cohort comparisons (`scripts/run_dandi000939.py:57`).

```text
NWB spikes + wake intervals
  -> 100 ms count, sqrt, smooth, trim, z-score
     -> topology: PCA, codensity, landmarks, Rips H1, shuffle
     -> phase: PCA, Isomap, circle fit
        -> estimate wake tuning from phase
           -> 20 ms raw counts by state, Poisson HMM, posterior, dynamics
Tracking -> validation alignment, scatter colors, separate head-tuned baseline
```

`src/hdcompass/cli.py:50` orchestrates this flow. Lines 105–129 show independent branches. Topology neither gates decoding nor changes which points enter Isomap. The main phase and tuning use no tracked angle values, but tracking availability helps define wake support and supplied state labels are essential. `first_seconds` (line 24) takes cumulative time across intervals. Quick mode uses 120 s/state, five shuffles, four diffusion values. Full mode uses 20 shuffles and 12 values. Decoder units default to the feature units, with a separately configurable wake rate floor.

**Count bins.** For an interval $[s,e)$, `bin_counts` at `src/hdcompass/features.py:8` uses $n=\lfloor(e-s)/\Delta+10^{-9}\rfloor$, drops tails and computes $C_{ti}$ by differences of left insertion indices at successive edges. Spikes on an internal edge enter the bin to its right. Rows are timestamped at centers and columns follow spike keys. `units_above` (line 38) uses wake spike count divided by wake seconds; units at or above 1 Hz pass by default.

**Features.** `population_rates` at line 44 applies square root to counts, then a Gaussian with 100 ms SD on 100 ms bins, nearest padding and 3 SD truncation. The square root approximately stabilizes moderate-count Poisson variance because $\operatorname{Var}(\sqrt C)\approx (1/(2\sqrt\lambda))^2\lambda=1/4$. Guard out centers within 200 ms of each epoch edge. The guard is smaller than the filter support, so it reduces rather than eliminates reliance on padding. Standardize each unit over all retained rows using its population SD. If SD is at most $10^{-9}(|\mu|+1)$, divide by 1 to avoid amplifying roundoff (line 93). Z-scoring can amplify uninformative units relative to HD cells. Smoothing uses future samples, and in existing blocked validation crosses train/test boundaries because fitting precedes splitting.

## 4. Persistent homology and codensity

At threshold $a$, a Vietoris–Rips complex adds an edge when point distance is at most $a$ and fills each clique by its corresponding simplex. A triangular edge cycle can be the boundary of a face, so graph cycles alone overcount holes. Over the field with two elements, $H_1=\ker\partial_1/\operatorname{im}\partial_2$, with XOR arithmetic. As threshold increases, loops are born at $b$, die at $d$, and have lifetimes $\ell=d-b$. One dominant bar is compatible with a well-covered ring. A disc may contain transient cycles, several loops can have similar lifetimes, and sparse sampling or central outliers can obscure a genuine loop. [Ripser](https://doi.org/10.1007/s41468-021-00071-5), [persistent cohomology and circular coordinates](https://arxiv.org/abs/0905.4887).

`h1_persistence` at `src/hdcompass/topology.py:29` uses Euclidean distances, PCA only if dimensionality exceeds 10, and optional codensity after PCA. `density_filter` (line 18) takes distance to the $k$-th other neighbor and retains points at or below the specified quantile, including ties. Frozen pipelines use $k=15,q=0.5$; standalone topology defaults to unfiltered. Codensity favors coverage-dense points and can discard rare headings as well as off-ring transients. Seed 0 rolls the cloud to select a starting row. Ripser greedily chooses up to 800 landmarks by repeatedly maximizing distance to the closest selected point. This improves spatial coverage but emphasizes outliers. It computes through $H_1$; rank lifetimes and use $S=\ell_1/\ell_2$ (0 if no bars, infinity if only one or runner-up lifetime zero). The ratio is invariant to uniform distance rescaling but may be large with small absolute persistence. A complete interpretation should retain absolute lifetimes and covering radius of landmarks. Barcode coordinates are distance thresholds in feature space.

`shuffle_null` (line 95) independently rolls each unit's feature series by a random integer, preserving marginals and circular autocorrelation but breaking joint timing. It reruns PCA, codensity and landmark selection per shuffle. Concatenated epochs and finite recording trends can violate exchangeability, and shared gain or non-heading coactivation can yield effects relative to this null. Use epochwise shifts, nuisance-matched nulls and replicated alternative latent models for stronger controls. Spawn workers are initialized with the input and kwargs and read shifts generated in the parent, which keeps seeded output independent of worker count and avoids forking JAX threads (lines 84–142).

`is_ring` (line 145) computes $p=(1+\#\{S_j\ge S\})/(B+1)$, but returns a Boolean using the strict condition $S>Q^{\mathrm{higher}}_{.95}$. With 20 shuffles it must beat the maximum and the smallest p is $1/21$. With five, even a pass has p at least $1/6$. With 200, the minimum is $1/201$; the default Boolean threshold there differs from the corrected p-value rule applied by `validate.py`. The surrogate setup, parameter selection and multiple comparisons determine whether a small p is scientifically persuasive.

## 5. Isomap, angle coordinates and tuning

**Isomap.** In `src/hdcompass/manifold.py:11`, PCA projects onto up to ten high-variance directions (without whitening). Optional `method="pca"` returns leading PCs. Isomap chooses 4,000 rows at most, uniformly without replacement using seed 0. It forms a 15-nearest-neighbor graph with Euclidean edge costs. For shortest-path matrix $D$, classical scaling uses $B=-J(D\circ D)J/2$ with $J=I-\mathbf1\mathbf1^\top/m$. Coordinates are top eigenvectors scaled by square roots of their positive eigenvalues. For a new row, scikit-learn estimates each fitted-node distance by $\min_j[d(x,x_j)+D_{ji}]$ over its fitted neighbors and projects the centered distance kernel into the learned embedding. Here it transforms all rows, including training rows. Distance storage scales as $m^2$. Too few neighbors can disconnect the graph. Too many can shortcut across the ring. Nonuniform sampling, disconnection repair and noise change geometry. PCA before split is a source of transductive information in the blocked experiment. [Original Isomap](https://doi.org/10.1126/science.290.5500.2319), [scikit-learn Isomap](https://scikit-learn.org/stable/modules/generated/sklearn.manifold.Isomap.html).

**Circle fit.** `ring_angle` at line 46 recenters the first two embedding dimensions and solves $\min_{a,b,c}\sum_j(x_j^2+y_j^2+a x_j+b y_j+c)^2$. The Kåsa center is $(-a/2,-b/2)$ and squared radius $(a^2+b^2)/4-c$. It returns $\operatorname{atan2}(y+b/2,x+a/2)\bmod 2\pi$. Radius is unused. This minimizes algebraic residuals; partial arcs, ellipses and points near the fitted center can distort phase. A gauge ambiguity includes origin and orientation, and potentially smooth nonlinear reparameterization. If $\eta=h(\theta)$ and $d\theta=b\,dt+\sigma\,dW_t$, Itô’s rule yields $d\eta=(h'b+\tfrac12 h''\sigma^2)dt+h'\sigma dW_t$. Thus phase-space diffusion and speed depend on metric distortion and sampled sectors even for the same underlying physical phase law.

**Circular validation.** `src/hdcompass/circular.py:9` wraps angles to $[0,2\pi)$; line 26 computes shortest signed difference $(a-b+\pi)\bmod 2\pi-\pi$. The antipodal sign is convention-dependent. `circ_mean` (line 42) takes the phase of the weighted complex mean, which is ill-defined as resultant approaches zero. `circ_mae` (line 60) averages shortest absolute errors. Uniform independent angles give expected MAE $\pi/2$, but a biased heading occupancy can give a stronger constant baseline. `circ_corr` (line 65) computes Fisher–Lee circular correlation without a quadratic pair loop. The cross-product sum $\sum_{i<j}\sin(a_i-a_j)\sin(b_i-b_j)$ equals $S_{ss}S_{cc}-S_{sc}S_{cs}$, with $S_{uv}=\sum_i u(a_i)v(b_i)$; normalize by square root of the self terms. Constant vectors make it undefined. Tested, unused in main reports.

`align` at `src/hdcompass/align.py:8` tries two signs. For each, $\delta_s=\arg\sum_t e^{i(\theta_t-s\hat\theta_t)}$; select the smaller circular MAE, then transform all recovered samples using that sign and offset. The offset minimizes cosine loss for the sign, while a circular median minimizes absolute geodesic loss. `angle_error` (line 46) takes the nearest tracked sample at estimate times within reference support. Equal MAE doesn’t imply equal geometry or trajectory accuracy. Main comparisons align each estimated series separately.

**Tuning.** Conditional Poisson MLE rate is number of spikes in angular bin divided by exposure time there. For evenly sampled features with frequency $f_s$, $\hat f_{ij}=f_s C_{ij}/O_j$, where $O_j$ counts samples in angle bin $j$. Pynapple matches spikes to features and normalizes by occupancy. Irregular sampling and long tracking gaps can bias this approximation. `src/hdcompass/tuning.py:10` uses 60 bins (6°), smooths rates with a circular Gaussian of 2 bins SD (12°), fills unvisited bins by mean across visited angular bins before smoothing, and floors rates at 0.05 Hz. All-NaN rows can propagate. Smoothing rates treats poorly occupied bins like well-sampled bins; smooth numerator and exposure jointly or use a regularized periodic GLM. `tuning_from_ring` at line 46 uses computed neural phase as predictor. These pseudo-labels share noise with spikes used to estimate tuning. Time splits and held-unit predictions probe different aspects of this dependence. [Pynapple source](https://pynapple.org/_modules/pynapple/process/tuning_curves.html).

## 6. Derive the circular HMM

### 6.1 The generative model

Let $\Delta=0.02$ s and $M=60$. The model’s angle states are $\theta_j=(j+1/2)2\pi/M$. Within each annotated interval, the initial state is uniform and the subsequent transition is translation-invariant around the grid. The transition probability for grid step $j$ is

```math
k_j=(1-\epsilon)\frac{\sum_m\exp[-(d_j+2\pi m)^2/(2\sigma^2\Delta)]}
{\sum_l\sum_m\exp[-(d_l+2\pi m)^2/(2\sigma^2\Delta)]}+\frac{\epsilon}{M},
\qquad d_j=\operatorname{wrap}_{[-\pi,\pi]}(2\pi j/M).
```

`transition_kernel` at `src/hdcompass/decode.py:32` sums wraps from $-w$ to $w$ with $w=\lceil4\sigma\sqrt\Delta/(2\pi)\rceil+1$, samples the wrapped density at grid offsets and renormalizes rather than integrating over each destination bin. $\sigma$ has units rad/√s, the increment SD is $\sigma\sqrt\Delta$, and the Brownian coefficient in $\partial_t p=D\partial_\theta^2p$ would be $D=\sigma^2/2$. $\epsilon$ is probability per bin, default 0 in all main sessions. A constant reset hazard $\rho$ implies $\epsilon=1-e^{-\rho\Delta}$. $\sigma=\infty$ gives an exactly uniform transition and a uniform-prior independent-bin baseline. The $\sigma>0$ check exists. Bounds on $\epsilon$, finite inputs and positive tuning are assumptions of this API. For example, at wake $\sigma=0.545$ the modeled SD per 20 ms is 0.077 rad versus 0.105 rad grid spacing. At the lowest allowed $\sigma$, the Gaussian is much narrower than one grid step, so resolution matters.

Independent Poisson emissions give

```math
\lambda_{ij}=f_i(\theta_j)\Delta,\qquad
\log p(C_t\mid j)=
\sum_i[C_{ti}\log\lambda_{ij}-\lambda_{ij}-\log\Gamma(C_{ti}+1)].
```

The likelihood treats angle as constant within a bin and cells as conditionally independent given angle. It imposes Poisson mean = variance and omits spike history, shared gain, speed, drift and state-varying tuning. Counts are rebuilt from original timestamps within their respective states, and `_counts` retains only complete bins, marking first bins as resets (`src/hdcompass/decode.py:161`). Unit rows must match the key order. `forward_backward` checks neither unit IDs nor explicit tuning positivity. It handles empty count arrays separately and forces the first reset (line 98).

### 6.2 Forward, backward and the FFT

Define $m_t=\max_j \log p(C_t\mid j)$ omitting the factorial term shared across $j$, and $e_t(j)=\exp(\log p(C_t\mid j)-m_t)$ under the same convention. At reset use uniform prior; otherwise prior $q_t=k*\alpha_{t-1}$. Then

```math
c_t=\sum_j e_t(j)q_t(j),\quad
\alpha_t(j)=e_t(j)q_t(j)/c_t,\quad
\beta_t(j)=(k*(e_{t+1}\beta_{t+1}))(j)/c_{t+1},\quad
\gamma_t(j)\propto\alpha_t(j)\beta_t(j).
```

Backward messages equal ones at epoch ends. The backward convolution uses the same kernel because it is symmetric; a drift transition would require the adjoint kernel. $\alpha_t$ conditions on spikes up to time $t$. $\gamma_t$ smooths using future and past spikes in the same epoch. Neither is the Viterbi most probable path. The output angle is the sequence of marginal means. $\log p(C)=\sum_t[\log c_t+m_t]-\sum_{ti}\log\Gamma(C_{ti}+1)$. Because the transition is circulant, one FFT of the kernel and real FFT convolution replace a dense $O(M^2)$ multiply with $O(M\log M)$ per bin. Count-by-tuning emission multiplication costs $O(TNM)$, and arrays for messages/posteriors use $O(TM)$ memory. `_fb` at line 67 is JAX JIT with forward and reverse scans. Line 18 enables float64 process-wide. Convolution clips negative rounding errors, and forward predictions floor tiny priors at $10^{-300}$. These conventions approximate the ideal discrete model within numerical precision. FFT rounding may dominate extremely small true tail probabilities. `fit_sigma` at line 176 evaluates time-series marginal likelihood on 12 geometric points from 0.1 to 50, spacing factor $500^{1/11}\approx1.759$. It does not report uncertainty on the minimizer or fit $\epsilon$. It runs smoothing even during the likelihood search, then `decode` recomputes at the winning parameter (line 189). A forward-only objective with batched likelihood evaluations could reduce cost.

### 6.3 Posterior, dynamics and calibration

`decode` returns the timestamps, posterior circular mean $\arg z_t$ and circular variance $1-|z_t|$, where $z_t=\sum_j\gamma_t(j)e^{i\theta_j}$, plus log evidence and settings (line 215). The mean minimizes expected $1-\cos$ loss. For small unimodal errors $1-|z|\approx \operatorname{Var}(\theta)/2$. A symmetric two-mode posterior can yield $z\approx0$ despite having two narrow modes, and the mean can lie between modes. A value such as 0.068 is dimensionless and depends on likelihood, data volume per bin and smoothness prior. It carries no stated frequentist confidence level. The model conditions on point estimates of tuning and diffusion, ignoring uncertainty in both and in the embedding.

`state_dynamics` at `src/hdcompass/dynamics.py:8` reports fitted $\sigma,\epsilon$, median absolute gradient speed (rad/s), fraction of shortest consecutive steps exceeding $\pi/2$, mean posterior circular variance, and number of bins. `epoch_diffs` and `unwrap_speed` in `src/hdcompass/circular.py:90` and `:110` work per interval. `np.unwrap` chooses the shortest branch and `np.gradient` gives centered interior and one-sided endpoint differences; epochs with <2 samples contribute no speed. Sampling aliases increments above π. A large apparent step can come from a continuous process or ambiguous marginal moments. A genuine reset can be suppressed by smoothing or remain below the threshold. The simulation quantifies a large undercount in that setting, not a mathematical lower bound for arbitrary latent trajectories. Brownian sample paths have no finite instantaneous speed. Finite-difference speeds depend strongly on bin width and chosen smoother. Even median increments in an ideal unwrapped random walk scale as $0.6745\,\sigma\sqrt\Delta$, so dividing by $\Delta$ yields scaling $1/\sqrt\Delta$. Gradient speeds are further affected by temporal correlations. Compare matched binning and estimators.

`scripts/validate.py:69` ranks posterior bins and takes the smallest set of highest-mass bins covering at least 90%. A truth angle falls in its containing bin. Width counts selected bins times $2\pi/M$, the measure of a possibly disconnected set. Discrete bins can overshoot 90%, particularly when concentrated. The code uses `max(1,len(post)//150_000)` stride, so it can exceed the advertised cap for lengths near a multiple. Ties can make set membership order-sensitive. Coverage tests are timestamp fractions, with temporal dependence. The main real check is for the **head-tuned** wake decoder; confidence for the ring-tuned decoder during real sleep is unvalidated. For improved assessment, report width and reliability across nominal levels, stratify by rate, angle and speed, and assess predictive log likelihood on held-out neurons. Block bootstrap intervals should respect epochs and animals.

## 7. Experiments and what the artifacts establish

### 7.1 Mouse32 development and final rerun

Source `src/hdcompass/cli.py:94`; evidence `docs/results/mouse32/report.json`, `docs/results/mouse32_frozen/report.json`, `docs/results/validation/real.json`. Frozen parameters change only the topology stage from the initial exact configuration.

| Measure | Result | Evaluation |
|---|---:|---|
| Ring phase MAE | 0.41665 rad in sample, 0.41957 blocked | ISOMAP coordinate assessed by sign/offset |
| Ring-tuned HMM MAE | 0.40087 rad in sample, 0.40621 blocked (~23.3°) | Smoothing with the temporal prior |
| Independent-bin ring MAE | 0.57559 rad in sample, 0.58100 blocked | Same tuning, uniform transition |
| Head-tuned HMM MAE | 0.20460 rad in sample, 0.20737 blocked | Supervised reference, not a theoretical lower bound |
| H1 original | Score 1.0388, p=0.47619, fail | Unfiltered and 20 shuffles |
| H1 frozen | Score 4.9186, null max 1.4825, p=1/21, pass | Codensity and 20 shuffles |
| H1 focused diagnostic | p=1/201 | Separate 200-shuffle run on development data |
| 90% HPD coverage | 0.64262, mean width 0.43113 rad | Head-tuned HMM, test blocks |

| State | $\sigma$ rad/√s | Median absolute speed rad/s | Jump fraction | Mean circular variance | 20 ms bins |
|---|---:|---:|---:|---:|---:|
| Wake | 0.54461 | 0.65844 | 0 | 0.005839 | 97,943 |
| REM | 0.95817 | 1.26254 | 0.0001248 | 0.013742 | 128,250 |
| SWS | 2.96596 | 5.15539 | 0.0018708 | 0.067609 | 620,100 |

Terms such as “10× less certain” should be expressed as a ratio of the recorded metric (SWS/wake circular variance ≈11.58×). No grid endpoint selected; discrete spacing still dominates reported precision. Total log evidence is in the JSON and naturally grows in magnitude with bin count. Compare models on the same observations or use per-bin scores; do not rank brain states by total evidence.

**Blocked split and leakage.** `scripts/validate.py:224` divides wake intervals into alternating 60 s blocks (a final shorter block allowed). In each direction tuning, diffusion and alignment are trained on one fold and the other gets independently smoothed posterior inference with epoch resets. Fold scores are averaged equally (`:245`, `:272`). The unit filter, scaling, centered smoothing, PCA, Isomap and circle center are fitted/computed on all wake spikes **before** the split (`:239`). Therefore the ring MAE assesses extrapolation of the sign/offset, and the ring decoder evaluates emissions/transition fit conditional on a shared data-dependent coordinate. It does not estimate end-to-end inductive generalization. Head-tuned fitting also uses the same globally selected unit subset, but it avoids the shared manifold. DANDI report errors use in-sample tuning, alignment and state fit (`src/hdcompass/cli.py:117` and `:124`). A clean split puts every preprocessing fit, circle fit, unit selection, tuning and alignment inside the train fold. Use fold-specific smoothing with a buffer and an independent session/animal analysis when testing transfer.

**Other Mouse32 checks.** The Isomap in-sample sensitivity run tried neighbor/seed pairs (10,0), (15,0), (30,0), (15,1), (15,2), with MAEs 0.41657, 0.41665, 0.41381, 0.43863, 0.40983 rad (`validate.py:298`). This is a modest sensitivity sweep in one session. Gain check multiplies each curve by state-to-wake mean population rate ratio, measured in the target epoch. REM multiplier 0.86376 changes log likelihood by −1377.51; SWS 0.76256 changes it by −12320.23. Grid optima unchanged. The exact tested rescaling is worse on those data. Optimizing a gain parameter, modeling time-varying shared gain, state-dependent width or baseline, and testing on held-out spikes would be distinct experiments. Gain correction does not show that rates and uncertainty are unrelated. (`validate.py:274`).

### 7.2 Exploratory detector diagnosis and frozen rules

`scripts/validate.py:381` compares unfiltered, first 600 s, random 6,000 points with shared seed-0 indices, and dense 50%, with 10 matched shuffles. In 19,585 Mouse32 points, scores were 1.039, 1.298, 1.053, 4.919 (only dense passes the Boolean, p=1/11). A 20-cell, 2000 s, κ=4 control with 19,996 retained rows scored 6.274, 6.342, 7.314, 13.630 (all Boolean passes). First-600 and random variants apply the same point indices after shifts of the entire feature series. See `docs/results/validation/topology.json`.

`DECISION_RULES` at `scripts/validate.py:442` compares $k=10,15,30$ and keep $0.3,0.5,0.7$ on Mouse32, shared-phase simulation and a single independent-cell simulation (seed family 7). Conditions were ≥7/9 positive on Mouse32, 9/9 on shared-phase, ≤1/9 on control, and 200-shuffle p <0.0125 (=0.05/4 variants previously inspected). Observed 8/9, 9/9, 1/9, p=0.004975. Grid calls share observations and seeds, so the 1/9 is not an empirical population false-positive rate. The rule was developed after exploratory Mouse32 results; frame it as a locally documented freeze before external evaluation, with no independent public preregistration established by the repo.

Contamination (`validate.py:466`, `:544`) substitutes quiet baseline (0.5 Hz) or independent-latent patterns in Bernoulli-selected 2 s blocks (expected 30%, not exact). Unfiltered scores 1.21 and 1.02 miss; frozen scores 2.13 and 10.5 pass. Dropped real bins have mean population z-score +0.09 vs −0.09 kept and median observed speed 0.55 vs 0.49 rad/s. This descriptive comparison neither identifies dropped states nor establishes physiology; code differentiates a concatenated tracking series there (`:563`). In the separate 60 s blocked rate-floor test (`:505`), 1/0.3/0.1 Hz keeps 19/24/28 units, gives ring-HMM MAE 0.4062/0.4064/0.4062, and head-HMM 0.2074/0.2070/0.2065. Required improvement >0.005 rad to change default; none met it. Quick frozen Mouse32 has score 1.035 and fails, so length and density interact; sample size matters beyond simply observing a loop in a scatter plot. Evidence `docs/results/validation/decisions.json` and `docs/figures/quick/mouse32/report.json`.

### 7.3 Simulations and oracle comparisons

`src/hdcompass/synth.py:10` defines $f_i(\theta)=f_{\rm base}+(f_{\rm peak}-f_{\rm base})e^{\kappa[\cos(\theta-\phi_i)-1]}$, a von Mises-shaped rate (peak 30 Hz, baseline 0.5 Hz, κ=4 by default). Baseline is an additive floor, and the actual anti-preferred rate is slightly above it. With equally spaced preferred headings plus uniform jitter up to a quarter of the spacing, the population covers the circle. `simulate_hd` (line 31) uses dt=1 ms, a uniform initial angle plus Gaussian step sums with SD $\sigma\sqrt{dt}$, Bernoulli resets at probability $\rho dt$ to independent uniform angle, wraps into $[0,2\pi)$, draws independent Poisson counts $f_i(\theta)dt$ and puts spike times uniformly within each step. Brownian motion is programmed as a latent driver. `simulate_session` (line 108) fixes preferred directions across epochs, puts one 2000 s wake block first, then alternates SWS blocks up to 300 s and REM blocks up to 90 s until quotas (12000 and 2500 s). Gaps are 10 s. Epoch seeds use $\text{seed}\cdot100003+i$. Wake/REM $\sigma=1,\rho=0,\mathrm{peak}=30$; SWS $\sigma=4,\rho=0.3/\mathrm{s},\mathrm{peak}=26$. This is 16,500 s of labeled time, plus gaps, often rounded to ~17,000 s in repository copy. Default 20 cells. True phase is held in a separate `Tsd` for validation. Each epoch starts afresh. Session assumes usable durations for each state when constructing supports.

`run_synthetic` at `scripts/validate.py:102` runs the full pipeline at seeds 0 and 1. Maps truth into the learned frame using the inverse of the wake alignment. Evaluates sleep MAE, width/coverage, jumps, gain and $\sigma$. Oracle uses true tuning and true $\sigma$ with jump probability $1-e^{-\rho\Delta}$ for decoding. A separate search estimates $\sigma$ with true tuning **and the matching nonzero** $\epsilon$ in SWS; it still picks 2.966. Hence fixing $\epsilon=0$ cannot explain the oracle’s grid optimum. Coarse spacing, within-bin motion and mismatched discrete transition/emission aggregation are alternatives. Even “oracle” generates HMM observations at 20 ms from a model whose truth varies inside that bin, with nearest-sample labels for the bin center (`:153`).

| State | Ring HMM MAE seeds 0/1 | Oracle MAE | Ring HMM 90% coverage | Oracle coverage | Fit $\sigma$ vs generator |
|---|---|---|---|---|---|
| Wake | .13580/.14285 | .13063/.13175 | .9134/.8969 | .9203/.9180 | .958 / 1 |
| REM | .13516/.14179 | .13077/.13092 | .9155/.9006 | .9194/.9201 | .958 / 1 |
| SWS | .31494/.31735 | .30847/.30867 | .8221/.8201 | .8640/.8660 | 2.966 / 4 |

Both seeds pass frozen topology (scores 5.867 and 4.684). The maximum MAE gap to oracle is <0.012 rad, conditional on this generative family and regime. SWS threshold fraction of truth .00860–.00862 vs decoder .000355–.000367, a ~23–24× discrepancy using unrounded values. Threshold events are not counts of latent resets. At $\rho=.3/\mathrm{s}$, each 20 ms bin resets with probability ~.006, and only about half of uniform resets would exceed π/2 on their own. The simulator’s $\sigma=4$ diffusive steps also sometimes exceed the threshold. Thus test precision and recall against simulator reset times if the target is event detection. See both `docs/results/validation/synthetic_seed*.json` and `fig_synthetic` at line 185.

### 7.4 Benchmark sweep and quick smoke tests

`src/hdcompass/benchmark.py:43` takes cells {8,16,32,64} × κ {2,4,8} × seeds {0,1,2}, 36 runs, 600 s each, default $\sigma=1$, no jumps. Fits phase on all rows, aligns to truth on the same rows, and tests a separate HMM with **true tuning**, rather than ring-derived tuning. Nominal axis is cell count, with any per-run unit filtering still applied to features. Saves each config’s ring ratio, p, decision, manifold/decoder MAE, σ and runtime. Config SHA-256 on sorted JSON is shortened to 12 hex characters. It does not capture commit, data, dependencies or every implicit hyperparameter. `run_sweep_summary` at `scripts/validate.py:324` summarizes archived original sweep by mean and population SD across seeds, median ratio, fraction, monotonicity tolerance $10^{-9}$ and log ratio within one grid step. SD over three seeds is not a confidence interval. Truth-tuned error falls as cell count rises for each κ. Ring MAE falls except κ=8 from 32 to 64. Original filter-free hash `9da486d98730` detects 33/36; the three misses all have 8 cells and κ=8. Frozen hash `c3f139c596c9` detects 36/36, with otherwise unchanged errors. This could reflect removal of sparse off-manifold points and is conditional on the simulator. Quick sweep uses 32 cells, κ=4, seed 0, 60 s, five shuffles and a four-value σ grid (hash `d420e003f769`). Quick Mouse32 and quick sweep evidence belong in smoke-test performance, separate from scientific inference.

### 7.5 External PoSub cohort

`scripts/run_dandi000939.py:1` records three directional comparisons before the published run. `paired` (line 65) constructs within-session differences, reports greater/equal/less, median of within-session ratios and one-sided Wilcoxon signed-rank p. Wilcoxon uses ranks of magnitude, averaged for ties per SciPy’s behavior, and default zero method drops exact zeros. Automatic inference method is version-dependent. A location-shift interpretation requires symmetric paired differences and independence across animals. Grid-quantized $\sigma$ creates many ties. The table below uses exact saved values from `docs/results/dandi000939/summary.json`.

| Contrast | Pair counts greater/equal/less | Median ratio | One-sided p |
|---|---:|---:|---:|
| SWS vs wake σ | 21/0/1 | 3.0954 | 0.00001809 |
| SWS vs REM σ | 19/0/1 | 3.0954 | 0.00004358 |
| SWS vs wake circular variance | 21/0/1 | 6.4971 | 0.0000004768 |
| REM vs wake σ (additional comparison) | 0/15/5 | 1.0000 | 0.9831 for REM greater |

The three planned p-values survive simple Bonferroni multiplication by three. A conservative independent check of direction alone gives one-sided sign-test p of $23/2^{22}$ and $21/2^{20}$ respectively for the σ contrasts. No evidence for REM > wake is different from equivalence within a biologically meaningful margin. A3723 is the σ reversal (SWS .176, wake .545, REM .309 approximately); its failure mechanism is untested. A3707 has short REM and A3728 has none; 20 qualify. The 22 sessions show median error .39846 ring phase, .35705 ring HMM, .56848 independent and .18971 head-tuned HMM, all in-sample. HMM beats independent bins for every session. Topology passes 12/22. Reported exploratory Spearman correlation between HD count and ring-HMM MAE is about −.58 (p≈.004), with median flagged counts 72 for detections and 31.5 for misses. The joint effects of total units, fraction selective, sampling duration and anatomy can confound this association. It is a post hoc summary, not executed by the main cohort runner. Cross-region transfer here means applying the same pipeline and default choices to new recordings, fitting a fresh model in each one. There is no shared set of trained weights across animals.

The archive’s primary related paper is [Duszkiewicz et al. 2024, Local origin of excitatory–inhibitory tuning equivalence in a cortical network](https://doi.org/10.1038/s41593-024-01588-5). Its population tuning comparison gives an additional explanation to test for why heterogeneous inhibitory and excitatory units may reshape manifold distances. The metadata cite that article. [Institutional dataset record](https://research.manchester.ac.uk/en/publications/large-scale-recordings-of-head-direction-cells-in-mouse-postsubic/).

## 8. Audit checks and how to read the figures

**Independent checks.** Ran the 29-test suite with a local Mouse32 NWB (all passed in 28.22 s, 10 dependency warnings) and Ruff (passed). Reran the full frozen Mouse32 analysis with four shuffle workers into temporary storage. Ring score and classification reproduced exactly, all four PNGs were byte-identical, and maximum absolute difference across reported floating-point leaves was $9.1\times10^{-7}$. Recomputed the three Wilcoxon tests on archived rows (rank sums 252, 209, 252, matching p-values) and the exploratory Spearman (−0.58442, p=0.004287). I did not regenerate the entire historical sweep, synthetic or PoSub cohort. Checked published file sizes, strict JSON readability, PNG integrity and ZIP CRCs, and byte-compared all 162 manifest-listed artifacts with their local copies. All matched. The working ZIP has a preexisting Git modification, but its 165 members match the corresponding publication files. A small independent four-state, four-bin brute-force check with an epoch reset matched the FFT HMM at posterior absolute error below $9\times10^{-16}$ and log evidence error below $2\times10^{-15}$, including finite diffusion with jumps and the uniform kernel. Direct HDF5 inspection showed Mouse32 spike arrays under units, CompassDirection under acquisition, and separate epochs, position support, REM and SWS interval tables. In the 22 PoSub extracted caches each selected square epoch had at least one gap over 100 ms between finite tracking samples, with longest observed gap 1.18 s. Tracking-gap handling is a concrete sensitivity analysis for ground-truth metrics.

**New two-fold Mouse32 check.** Independently ran the same alternating blocks while selecting units and fitting feature standardization, PCA, nearest-neighbor graph, circle center, ring tuning, σ and alignment strictly on train data. Binned and smoothed the two folds separately, with the same edge guard, transformed test rows using fitted PCA and Isomap, and reset the decoder at each test block. Head angle only fixed training-frame gauge and scored test. Same hyperparameters were reused after prior development on this recording, and this audit did not add an independent animal. Results are exploratory and should not replace the archived values.

| Audit fold | Units | σ | Ring MAE | Ring HMM MAE | Independent ring MAE |
|---|---:|---:|---:|---:|---:|
| Train even, test odd | 19 | .54461 | .42636 | .40114 | .58871 |
| Train odd, test even | 19 | .54461 | .41782 | .40127 | .56341 |
| Equal-weight mean | 19 | .54461 | .42209 | .40121 | .57606 |

This check shows the ring-tuned decoder’s wake performance survived removing sample-level manifold leakage in Mouse32. It leaves session-level selection, whole-epoch smoothing and generalization across animals open.

| Artifact | How to read it | Limits and examples |
|---|---|---|
| `ring.png` in each session directory | 2-D Isomap, equal aspect, twilight color shows **tracked** heading, point size 3 | Colors validate the coordinate and are supplied after fitting. Clear loops occur in Mouse32, A3706 and A3716. A3701 and A3709 look branched in 2-D yet pass the independently calculated PH test. A3728 is a weak recovery example. |
| `barcode.png` | Up to 30 longest $H_1$ bars, top bar blue, from PCA feature-space PH | Look for separation between first and second lifetimes, then check the shuffle values in JSON. A plot alone cannot identify the surrogate p-value. Mouse32 frozen has a visibly isolated first bar. |
| `decode_wake.png` | First cumulative 60 s of wake, aligned ring-HMM angle vs tracked heading, circular variance below | An angle crossing the plot seam can appear to jump. The lower axis is circular variance (0–1), not error or a credible interval. One window is illustrative and can overstate or understate full-session accuracy. |
| `dynamics.png` | Four state panels: σ, median speed, jump fraction, variance | Correlated model outputs with separate scales per panel. A missing REM panel position can change SWS color because the code slices a palette by number of states. Read categorical labels, especially A3728. State bars have no confidence intervals. |
| Original, frozen and quick `sweep.png` | Log cell count, separate κ traces, mean ± seed SD, ring and true-tuned HMM MAE | Ring significance is in the JSON, so density rerun can change detection while leaving the plot visually identical. Quick is a single configuration. |
| `validation/synthetic_seed0.png`, `synthetic_seed1.png` | Truth/fitted σ (log), threshold jump fraction, MAE and coverage with 90% reference line | The gray bars represent truth or oracle according to panel. “Gain corrected” repeats wake data for plotting fallback; only sleep is gain-corrected. |
| `dandi000939/summary.png` | Paired state trajectories for σ and variance (log y) and seeded horizontal jitter for four wake errors | Points are individual sessions, no inferential overlay. Graph skips missing/short REM under the cohort rule. |

Figure implementation is in `src/hdcompass/plots.py:12` (ring), `:28` (barcode), `:41` (trajectory), `:62` (dynamics), `:81` (sweep), and `cli.py:160` (window and inputs). Figures use Matplotlib’s `Figure` directly, without pyplot; exported at 120 DPI (`cli.py:37`). Cohort plots are in `scripts/run_dandi000939.py:83`, synthetic validation plots in `scripts/validate.py:185`. The notebook at `notebooks/figures.py:1` is a percent-format Python notebook, default `QUICK=True`, not an executed `.ipynb`. Its sections run Mouse32 and plot/read the sweep (`:18`, `:25`, `:42`); dedicated validation and DANDI figures are built by their scripts. This distinction matters when reproducing the claims.

## 9. Prioritized methods critique and next experiments

1. **Separate emission mismatch from dynamics.** Simulate equal diffusion across states but vary rate gain, tuning width, shared gain, history, burst/pause modes, latent drift and correlated spikes. Then simulate true diffusion changes with the same nuisances. Quantify bias and false positive rate over many seeds and epoch structures. Fit a nested family with $\log f_{it}=a_i+g_t+h_i(\theta_t)+u_{i,s}(\theta_t)+\boldsymbol\beta_i^\top\mathrm{history}_{it}$. Shared gain $g_t$ can track NREM UP/DOWN dynamics, and partial pooling of $u_{i,s}$ can prevent flexible sleep tuning absorbing the trajectory. A negative binomial model alone addresses marginal overdispersion but not shared cross-unit residual correlations. Compare held-neuron predictive log likelihood, coverage, latent recovery and ratio uncertainty, not marginal likelihood fit only on each state.
2. **Fit phase dynamics and jumps on a grid where they are identifiable.** Use finer angular bins and compare $\Delta$ values. A transition with drift, Brownian diffusion and reset hazard can fit σ and ε jointly. For wrapped Brownian motion plus uniform resets, under a uniform reference the nonzero Fourier harmonic autocorrelation is $E[e^{im(\theta_{t+u}-\theta_t)}]=\exp[-(m^2\sigma^2/2+\rho)u]$. Diffusion changes the slope with $m^2$, while Poisson uniform resets add a harmonic-independent decay. Observation noise and poor higher harmonic SNR limit identifiability. Compare profile likelihood surfaces, fit longitudinally, and estimate jump probabilities from pairwise transition posteriors $p(z_t,z_{t+1}\mid C)$, not only marginal means. Allow alternative discontinuities such as rapid sweeps or regime switches.
3. **Test wake/sleep topology directly.** Match durations and neuron numbers, resample headings and rates, compare phase-independent gain-normalized and variance-whitened features, run persistent cohomology and assess held-out-neuron tuning. Estimate sleep topology independently and compare phase maps or representational distances with a fixed wake frame. Examine component/loop persistence under many landmark seeds, bootstrap intervals and preregistered multiple comparisons. Use cocycle-based circular coordinates if Rips identifies a robust loop: choose a persistent class, lift its representative, smooth with a least-squares coboundary, and integrate modulo one. This supplies a phase connected to the detected topology, though reliable metric calibration still requires validation. [de Silva et al.](https://arxiv.org/abs/0905.4887).
4. **Test causal predictions of an attractor.** Compare a recurrent bump model with a feedforward latent-drive model given the same tuning and behavior. Use simultaneous upstream/downstream recordings, sensory cue conflicts and identifiable perturbations if data permit. A recurrent model predicts rapid transverse return and slow tangential relaxation or diffusion. Measure radial distance in cross-validated neural state space, account for normalization noise and behavioral inputs, and estimate recovery time constants. Off-manifold observation noise and regression to the mean can mimic recovery, so simulated controls and well-defined perturbations matter. Coordinate drift and collective phase change under cue manipulations are complementary to speed.
5. **Generalize and quantify effect sizes.** Extend the ADn sample with sleep-scored, region-annotated sessions, matching inclusion across laboratories. Existing docs point to CRCNS th-1 and note missing needed labels in the open DANDI copy used for comparison (`RESULTS.md:348`). For PoSub, do blocked and animal-level validation, apply an explicit track-gap policy, and quantify sensitivity to HD/non-HD unit composition through matched downsampling on held-out sets. Infer subject-level uncertainty with bootstrap or a hierarchical model of log diffusion; use an equivalence margin for REM vs wake. Additional density or rate-floor tuning belongs in the inner training split or a separate development cohort.

## 10. Connecting the interview to computational cognitive neuroscience

Dr. Emily Towner’s Caltech profile identifies computational neuroscience of social media and emotion; her public research describes social isolation, threat/reward learning and adolescent cognition, and Caltech lists the Mobbs Lab affiliation. Her reported comment to you establishes a direct lead for the meeting. I did not find a public attractor-dynamics paper under her name in the institutional profile or publication list. Treat the exact application, experimental task and attractor type as open interview context. [Caltech profile](https://www.hss.caltech.edu/people/emily-towner), [Caltech HSS lab announcement](https://www.hss.caltech.edu/documents/7100/HSS_New_Faces_2025-2026_hi_res.pdf#page=4), [Towner’s publication list](https://emilytowner.com/publications/).

A bridge grounded in those publications is latent-state inference under changing context. For example, isolation-related changes in reward learning might motivate questions about persistence, transition rates and observation noise in a cognitive model. A discrete social or affective context state would naturally use a switching state-space model or multistable landscape. A circular model is justified only if the underlying variable is periodic. Threat-related behavior and neural activity can change because transitions changed, because observed responses changed conditional on a state, or both. This parallels the central HDCompass identifiability problem. Treat nonlinear dynamics as a hypothesis with model comparisons and perturbation predictions. Human fMRI or behavioral task data would require a different observation model, time scale and held-participant design. [Tomova, Towner et al., reward learning](https://doi.org/10.1038/s44271-025-00306-6).

**Interview opening.** “You mentioned overlap with your work on attractor dynamics. In HDCompass, the heading variable gives me a known topology and a clear starting model. The result I’m most interested in following up is how to tell a genuine change in latent dynamics from changing spike statistics. In the system you have in mind, which observations constrain the latent state, and what intervention or task transition could distinguish the competing dynamics?”

## 11. Difficult questions with defensible answers

1. **Does a dominant H1 class prove a continuous attractor?** It measures a loop in the processed sample relative to a chosen null. A common input can trace that loop with no recurrence. My simulator has exactly that construction. Attraction additionally predicts relaxation toward the manifold, and the mechanism requires causal or comparative evidence beyond topology.
2. **Why track wake angles at all if the method is label-free?** Direction in the neural phase has an arbitrary origin and reflection, so I use measured angle to put performance in a physical frame and to compare with a supervised emission fit. I fit neural phase and spike tuning without angle values. Wake/support and sleep-state labels are supplied. The archived DANDI MAEs also use in-sample alignment and tuning.
3. **Where does leakage occur in Mouse32 and how much does it matter?** The code computes rates, PCA, Isomap and circle center across both folds. Tuning, σ and alignment are fold-specific. I reran with train-only preprocessing and geometry and got 0.401 rad ring-HMM versus the archived 0.406. That single check suggests sample-level leakage was not driving the headline decoder error in that recording. It leaves between-recording generalization and development choices open.
4. **How can a detector fail if an HMM decodes heading?** A heterogeneous cloud can encode angle while holes are filled or obscured. PH examines global geometry of a filtered point cloud with stringent finite-shuffle thresholds. Isomap phase relies on local distances, and the HMM also uses temporal continuity. A decoder can exploit structure that falls short of a significant persistent bar. Accuracy alone cannot prove the input geometry is a circle.
5. **Why use an FFT?** The next-heading kernel depends on angle difference modulo the grid, so matrix multiplication is circular convolution. Fourier modes diagonalize this operator. A symmetric kernel also gives the same backward convolution; a directed drift changes that detail. A 60-state HMM makes exact grid smoothing tractable. A particle method helps when latent dimension grows, at the cost of Monte Carlo variability.
6. **Why not decode the MAP or Viterbi trajectory?** The output uses the circular moment, optimal for mean cosine loss, and is easy to interpret for unimodal distributions. MAP might select one mode, and Viterbi imposes joint path consistency. Neither solves calibration or wrong transitions. In SWS, broad or multimodal posteriors make moment derivatives a poor proxy for true jumps.
7. **What distinguishes σ, speed and a jump?** σ is the square root of Brownian increment variance per second in the fitted model. Speed is a finite-difference statistic on marginal posterior means. Jump fraction is a threshold statistic on successive means. Fitted σ, gradients and uncertainty are all shaped by the observation model and smoothing; they are not three independent mechanistic tests.
8. **Why trust an HMM with 64% empirical coverage for a nominal 90% interval?** Its point prediction and ranking of model-based concentration can still be informative. It is overconfident on the measured wake outcome. Correlation, overdispersion, head tracking, nonstationarity and plug-in tuning can contribute. I would show a calibration curve, compare models with shared gain/history and check predictive scores. I would not quote sleep error bars as calibrated.
9. **What does the synthetic oracle establish?** For this near-model-matched family the neural phase loses at most 0.012 rad against true tuning and transition parameters across two seeds. Ground truth demonstrates major jump undercount and SWS undercoverage even with oracle parameters. It is a sanity check under known conditions and cannot identify why real spiking departs from the model. The matched-jump oracle’s discrete fit of 2.966 versus truth 4 motivates resolution and within-bin checks.
10. **How would you distinguish gain from diffusion?** Jointly fit rate and dynamics alternatives using held-out epochs and neurons. Generate data with fixed ground-truth σ and state-specific gain/width/history, and see whether the analysis produces an artificial ratio. Simple global rescaling tried here loses evidence and keeps σ fixed. That result is specific to one scaling rule.
11. **Why Wilcoxon and what is your statistical unit?** Each session supplies a paired state estimate, and the directional signed-rank test uses ranks of within-session differences. Treating 20 ms bins as independent replicates would inflate evidence. Report ties, ratios, multiplicity and directional counts. The simplest sensitivity check is a sign test. With multiple sessions per mouse, aggregate or model mouse-level dependence. Fifteen exact REM/wake grid ties don’t demonstrate equivalence.
12. **How would you challenge the density filter?** Run many independent simulations with known topology, match nuisance covariates, use epochwise shuffles, report sensitivity and specificity with confidence intervals, inspect which sectors are removed, and precommit the density and landmark settings on a separate dataset. The frozen detector recovered all sweep rings but only 12 PoSub sessions, and failed on the 120 s Mouse32 quick slice.
13. **What would falsify your favored biological interpretation?** A feedforward model with identical cross-state dynamics but changing gain/correlation that reproduces posterior, topology and σ contrasts would undercut a diffusion claim. Direct perturbations showing no return to a ring under controlled inputs would undercut the attractor claim itself. Evidence that only particular UP/DOWN transitions account for changes would support a switching dynamics account.
14. **What did you actually build?** Reproducible machinery linking neural population geometry to statewise probabilistic decoding, with explicit tests of scope and calibration. I can point to the feature, topology, transform, tuning, HMM and validation code and explain where prior art ends and my particular experiment begins.

**Suggested oral drill.** Draw the rate cloud and two independent branches in a minute, derive the HMM update and its reset condition without notes, explain the synthetic oracle discrepancy, then name one result, one confound and one experiment that would resolve it. Keep the comparison of PoSub and ADn grounded in recording and sampling differences.

## Appendix — artifact and source index

### Source files and execution entry points

| File | Line entry points and role |
|---|---|
| [src/hdcompass/__init__.py](src/hdcompass/__init__.py#L1) | Package docstring only. |
| [src/hdcompass/datasets.py](src/hdcompass/datasets.py#L20) | `Session` 20, `_download` 41, `load_mouse32` 54, `_read_000939` 82, `load_dandi000939` 111. |
| [src/hdcompass/features.py](src/hdcompass/features.py#L8) | `bin_counts` 8, `units_above` 38, `population_rates` 44. |
| [src/hdcompass/circular.py](src/hdcompass/circular.py#L9) | `wrap` 9, `circ_diff` 26, `circ_mean` 42, `circ_mae` 60, `circ_corr` 65, `epoch_diffs` 90, `unwrap_speed` 110. [Fisher and Lee 1983](https://doi.org/10.1093/biomet/70.2.327). |
| [src/hdcompass/topology.py](src/hdcompass/topology.py#L15) | Defaults 15; `density_filter` 18, `h1_persistence` 29, `ring_score` 74, `_shuffled_score` 79, worker functions 87 and 91, `shuffle_null` 95, `is_ring` 145. |
| [src/hdcompass/manifold.py](src/hdcompass/manifold.py#L11) | `embed` 11, `ring_angle` 46. |
| [src/hdcompass/align.py](src/hdcompass/align.py#L8) | `align` 8, `angle_error` 46. |
| [src/hdcompass/tuning.py](src/hdcompass/tuning.py#L10) | `fit_tuning` 10, `tuning_from_ring` 46. |
| [src/hdcompass/decode.py](src/hdcompass/decode.py#L28) | `SIGMA_GRID` 28, `transition_kernel` 32, `_fb` 68, `forward_backward` 98, `DecodeResult` 138, `_counts` 161, `fit_sigma` 176, `decode` 189. |
| [src/hdcompass/dynamics.py](src/hdcompass/dynamics.py#L8) | `state_dynamics` 8, computes metrics and empty-speed NaN / empty-steps zero conventions. |
| [src/hdcompass/synth.py](src/hdcompass/synth.py#L10) | `tuning_curves` 10, `simulate_hd` 31, defaults 101, `simulate_session` 108. |
| [src/hdcompass/benchmark.py](src/hdcompass/benchmark.py#L19) | `jsonable` 19 recursively maps NumPy types, NaN and infinity to strict JSON-compatible values; `save_json` 34 checks overwrite, creates parents and writes direct to final path; `recovery_sweep` 43 sets configs, hashes, loops and scores. |
| [src/hdcompass/cli.py](src/hdcompass/cli.py#L24) | `first_seconds` 24, `_save_figs` 37, `run_mouse32` 42, `run_pipeline` 50 and report schema at 131, `run_sweep` 188, `main` 199. CLI defaults jobs to OS CPU count, Python function defaults one. A failed sweep can leave JSON without PNG because sweep JSON is saved first. Mouse32 writes figures before report. |
| [src/hdcompass/plots.py](src/hdcompass/plots.py#L12) | Functions at 12, 28, 41, 62 and 81, described in §8. |
| [scripts/run_mouse32.py](scripts/run_mouse32.py#L10), [scripts/run_synthetic_sweep.py](scripts/run_synthetic_sweep.py#L10) | Thin wrappers adding CLI subcommand and an output path when missing. |
| [scripts/run_dandi000939.py](scripts/run_dandi000939.py#L29) | Plan 1, version 29, threshold 30, `assets` 34, `summarize` 41, `paired` 65, `figure` 83, `main` 118. [Published byte-identical script copy](docs/scripts/run_dandi000939.py). |
| [scripts/validate.py](scripts/validate.py#L49) | Grid and coverage settings 49; helpers `pop_rate` 54, `apply_tf` 58, `values_at` 64, `hpd_coverage` 69, `posterior` 85, `on_edge` 90, `jump_fraction` 94; `run_synthetic` 102, `fig_synthetic` 185, `blocks` 224, `run_real` 235, `run_sweep_summary` 324; topology helpers 381/388/401 and mode 420; rule and controls 439/442/457/466/489/496/505, `run_decisions` 528, `main` 607. `real` and `sweep` read baseline reports from hard-coded local paths. [Published byte-identical script copy](docs/scripts/validate.py). |
| [notebooks/figures.py](notebooks/figures.py#L1) | Percent notebook, quick flag 18, Mouse32 25, four figure displays 27/30/33/36, sweep 42. |
| [scripts/build_results_site.py](scripts/build_results_site.py#L12) | Inline stylesheet from root page (15), `page` template (24), CommonMark render and Markdown copies (41), copies JSON/PNG/log results and validation scripts (54), archive index and manifest (70), ZIP (96), mirrored overview (118), `.nojekyll` (120). Builder validates JSON parses but does not hash artifacts or clear stale files. |
| [pyproject.toml](pyproject.toml#L1), [constraints.txt](constraints.txt#L1) | Hatchling package 0.1.0, Python ≥3.11, NumPy/SciPy/Pynapple/JAX CPU/scikit-learn/Ripser/Matplotlib, dev pytest/Ruff, DANDI remfile, console entry point, Ruff E/F/I/B/UP and pytest paths. Constraints record e.g. Pynapple 0.11.4, SciPy 1.18.1, JAX 0.11.2, Ripser 0.6.15, scikit-learn 1.9.1. Optional remfile lacks a listed pin and site Markdown renderer is not a declared project dependency. |
| [.github/workflows/ci.yml](.github/workflows/ci.yml#L1), [.gitignore](.gitignore#L1) | Push/PR CI across Python 3.11/3.12, CPU JAX, editable dev install, lint and pytest, no constraints applied. Ignores virtualenv/cache/local generated results and figures, with published snapshots explicitly included. |

### Test files

| File | What is exercised |
|---|---|
| [tests/conftest.py](tests/conftest.py#L3) | CPU JAX default, session fixture at 14, 40 cells and 300 s plus analytic tuning. |
| [tests/test_circular.py](tests/test_circular.py#L16) | Wrap, shortest-difference properties, statistics and epoch-gap isolation at 16/22/31/40. |
| [tests/test_align.py](tests/test_align.py#L8) | Exact offset/reflection and reference-support-only alignment at 8/19. |
| [tests/test_features.py](tests/test_features.py#L8) | Regular spiking helper and tests for constants, bin edges, rate floor at 14/26/35. |
| [tests/test_manifold.py](tests/test_manifold.py#L6) | Synthetic Isomap phase accuracy, single favorable fixture. |
| [tests/test_topology.py](tests/test_topology.py#L11) | Noisy circle, Gaussian blob, few-shuffle rule and identical serial/parallel density-filter null at 11/22/29/35. |
| [tests/test_synth.py](tests/test_synth.py#L6) | Determinism, empirical tuning and multi-state session structure at 6/17/30. |
| [tests/test_decode.py](tests/test_decode.py#L9) | Posterior row normalization and resets, kernel, HMM vs independent, fitted tuning and likelihood σ recovery at 9/26/33/42/48. |
| [tests/test_dynamics.py](tests/test_dynamics.py#L8) | Synthetic jumps raise threshold statistic under test conditions. |
| [tests/test_datasets.py](tests/test_datasets.py#L12) | Cached real Mouse32 region/count/support; local mock DANDI-style NWB, leading tracking NaNs, states, disk-only reload after deleting mock file at 21. Real cache test skips in clean CI and remote asset fetching is untested there. |
| [tests/test_cli.py](tests/test_cli.py#L8) | Quick sweep, synthetic pipeline, skipped sleep and persisted/returned JSON equality at 8/19/33/46. |

CI does not establish scientific validity. Useful missing regression coverage includes train-only fitting, generalized transition-kernel validation, tracking gaps in the middle of an epoch, likelihood comparison against explicit state enumeration, sensitivity to grid and bin width and provenance checking when resuming reports.

### Documentation and publication files

| File | Role |
|---|---|
| [README.md](README.md#L1) and [docs/README.md](docs/README.md#L1) | Entry-point overview, install and run guide, reported claims and references. See limitations above for how to qualify those claims. |
| [PLAN.md](PLAN.md#L15) | Original phases, environment and source design at 31 onward, acceptance at 185 and out-of-scope items at 197. Historical plan, especially around original topology and state dynamics. |
| [HANDOFF.md](HANDOFF.md#L28) | Earlier work state and executed-vs-pending commands at line 49. Historical compared with the later run artifacts. |
| [CODE_REVIEW.md](CODE_REVIEW.md#L275) | Historical review and handoff. Treat recommendations and early smoke values as dated, and verify repaired behavior against current code. |
| [RESULTS.md](RESULTS.md#L1) and [docs/RESULTS.md](docs/RESULTS.md#L1) | Narrative of all full results. Lines 35, 90, 113, 153, 174 and 243 lead to the main experiments. This audit qualifies “held-out” and “lower bound,” resolves the true-model SWS σ interpretation and distinguishes 16,500 s labeled time from rounded total. |
| [results.html](results.html#L18), [docs/index.html](docs/index.html), [docs/results.html](docs/results.html) | Static overview with lead Mouse32 ring, results/validation/terms and source records. Root page feeds the builder; both published overviews use the same template content. |
| [docs/guide.html](docs/guide.html), [docs/report.html](docs/report.html), [docs/archive.html](docs/archive.html) | Rendered README, rendered results report, and artifact directory index. |
| [docs/manifest.json](docs/manifest.json), [docs/results.zip](docs/results.zip), [docs/.nojekyll](docs/.nojekyll) | Manifest of 162 published deliverables, ZIP adds Markdown copies and manifest, empty marker disables Jekyll processing. Ignored local `results/` and `figures/` mirror the published outputs. `.venv`, pycache, Ruff/pytest caches and Git internals are tooling state rather than project analysis files. |

### Output families

Every named session directory holds `report.json`, `ring.png`, `barcode.png`, `decode_wake.png`, and `dynamics.png`. Reports contain settings where supported by their historical schema, duration, topology score/null/p/Boolean, transforms and errors, per-state log likelihood and dynamics. They generally do not store full posteriors, phase trajectories, bar endpoints, per-angle tuning or fit surfaces, so those require the original recording and rerun. Use the [full path manifest](docs/manifest.json) for every individual PNG, JSON and log.

| Published path (relative to `docs/`) | Evidence and corresponding producer |
|---|---|
| `results/mouse32/`, `results/mouse32_frozen/`, `figures/quick/mouse32/` | Three generations of the four session figures and JSON. `cli.run_pipeline` at 50. The original report stores legacy `n_adn_units`; frozen/current use `n_units_total`. |
| `results/sweep/`, `results/sweep_frozen/`, `figures/quick/sweep/`, `figures/quick/sweep.png` | Benchmark JSON plus curves and notebook convenience copy. `benchmark.recovery_sweep` and `plots.plot_sweep`. |
| `results/validation/real.json`, `decisions.json`, `topology.json`, `sweep_summary.json` | Blocked, gain, robustness and decision details, variant tables and all κ × cell summary statistics. `scripts/validate.py:235`, `:528`, `:420`, `:324`. |
| `results/validation/synthetic_seed0.json`, `synthetic_seed1.json`, same-stem PNGs and subdirectories | Both seeds, per-state truth/estimated metrics and oracle/gain alternatives, standard per-session figures and four-panel validation plots. `scripts/validate.py:102`, `:185`. |
| `results/dandi000939/summary.json`, `summary.png`, 22 `sub-*/` directories | Statistics, plotted paired dynamics and each session’s detailed report and four plots. `scripts/run_dandi000939.py:41`, `:83`, `:148`. |
| `results/*.log` | Ten captured successful runs. Mouse32 original/frozen elapsed 12:00/3:11, sweep original/frozen 1:04:51/18:59, cohort 52:41 and max RSS 4,044,896 KiB, validation real 3:37, synthetic seeds 8:34/8:40, topology 5:23, decisions 32:49 external elapsed. The decision JSON’s 30.8 min refers to in-script time. Timing and memory describe the recorded environment. |

### Reproduction checklist

1. Read `README.md:42` and pin the environment as far as available. Use local cache or explicit NWB path and output to a fresh directory.
2. Reproduce current Mouse32 with `.venv/bin/python scripts/run_mouse32.py --out /tmp/hdcompass-mouse32 --jobs 4`. The archived original unfiltered experiment requires historical settings/commit or explicitly passing `density_keep=None` to `run_pipeline`.
3. Run from the repository root for scripts with fixed `results/` inputs. `scripts/validate.py real|synthetic|topology|sweep|decisions` denotes alternative subcommands. Use particular `--seed`, `--jobs` and a fresh validation output directory. Sampling coverage in sleep requires synthetic truth or independent proxy measurements.
4. Run `scripts/run_dandi000939.py --out /tmp/hdcompass-posub --jobs 8` to reproduce the cohort with the pinned version and optional streaming dependency or existing caches. Record package versions, data asset IDs/checksums, input path, code commit and analysis settings to resolve ambiguities in the existing snapshot.

### Numeric lookup tables from saved reports

Each session link opens its original JSON, including every saved null score, likelihood and dynamical metric. All errors below are in radians. σ is rad/√s.

| PoSub session report | Total / used / HD flagged | H1 score / pass | MAE ring / HMM / independent / head | σ wake / REM / SWS |
|---|---:|---:|---:|---:|
| [sub-A3701_ses-191119](docs/results/dandi000939/sub-A3701_ses-191119/report.json) | 102 / 88 / 71 | 1.316 / yes | 0.420 / 0.332 / 0.572 / 0.236 | 0.545 / 0.545 / 1.686 |
| [sub-A3702_ses-191126](docs/results/dandi000939/sub-A3702_ses-191126/report.json) | 90 / 84 / 61 | 1.406 / yes | 0.395 / 0.355 / 0.494 / 0.168 | 0.545 / 0.545 / 1.686 |
| [sub-A3703_ses-191215](docs/results/dandi000939/sub-A3703_ses-191215/report.json) | 103 / 90 / 65 | 1.162 / no | 0.402 / 0.359 / 0.532 / 0.208 | 0.545 / 0.545 / 1.686 |
| [sub-A3705_ses-200306](docs/results/dandi000939/sub-A3705_ses-200306/report.json) | 117 / 108 / 66 | 2.108 / yes | 0.212 / 0.205 / 0.297 / 0.176 | 0.545 / 0.545 / 2.966 |
| [sub-A3706_ses-200313](docs/results/dandi000939/sub-A3706_ses-200313/report.json) | 126 / 121 / 86 | 2.783 / yes | 0.329 / 0.318 / 0.357 / 0.157 | 0.545 / 0.310 / 1.686 |
| [sub-A3707_ses-200317](docs/results/dandi000939/sub-A3707_ses-200317/report.json) | 185 / 156 / 117 | 2.330 / yes | 0.380 / 0.391 / 0.485 / 0.222 | 0.545 / 0.545† / 2.966 |
| [sub-A3708_ses-200317b](docs/results/dandi000939/sub-A3708_ses-200317b/report.json) | 78 / 70 / 44 | 1.168 / no | 0.368 / 0.301 / 0.565 / 0.145 | 0.545 / 0.545 / 2.966 |
| [sub-A3709_ses-200601](docs/results/dandi000939/sub-A3709_ses-200601/report.json) | 64 / 59 / 21 | 2.347 / yes | 0.596 / 0.529 / 0.761 / 0.182 | 0.545 / 0.545 / 1.686 |
| [sub-A3710_ses-200609](docs/results/dandi000939/sub-A3710_ses-200609/report.json) | 107 / 94 / 80 | 1.613 / yes | 0.528 / 0.501 / 0.595 / 0.162 | 0.545 / 0.545 / 0.958 |
| [sub-A3711_ses-200810b](docs/results/dandi000939/sub-A3711_ses-200810b/report.json) | 142 / 121 / 90 | 1.879 / yes | 0.294 / 0.288 / 0.359 / 0.217 | 0.545 / 0.310 / 0.958 |
| [sub-A3712_ses-200903a](docs/results/dandi000939/sub-A3712_ses-200903a/report.json) | 126 / 119 / 73 | 2.276 / yes | 0.310 / 0.304 / 0.389 / 0.269 | 0.545 / 0.545 / 2.966 |
| [sub-A3713_ses-200909a](docs/results/dandi000939/sub-A3713_ses-200909a/report.json) | 88 / 82 / 25 | 1.010 / no | 0.391 / 0.352 / 0.528 / 0.213 | 0.545 / 0.545 / 1.686 |
| [sub-A3716_ses-201015b](docs/results/dandi000939/sub-A3716_ses-201015b/report.json) | 147 / 126 / 93 | 3.015 / yes | 0.249 / 0.213 / 0.304 / 0.185 | 0.545 / 0.545 / 1.686 |
| [sub-A3717_ses-201021](docs/results/dandi000939/sub-A3717_ses-201021/report.json) | 98 / 92 / 59 | 3.710 / yes | 0.325 / 0.308 / 0.385 / 0.184 | 0.545 / 0.310 / 1.686 |
| [sub-A3723_ses-201115](docs/results/dandi000939/sub-A3723_ses-201115/report.json) | 68 / 49 / 37 | 1.091 / no | 0.532 / 0.430 / 0.912 / 0.167 | 0.545 / 0.310 / 0.176 |
| [sub-A3728_ses-210309b](docs/results/dandi000939/sub-A3728_ses-210309b/report.json) | 42 / 40 / 27 | 1.105 / no | 0.850 / 0.786 / 1.093 / 0.333 | 0.958 / — / 2.966 |
| [sub-A3730_ses-210323b](docs/results/dandi000939/sub-A3730_ses-210323b/report.json) | 77 / 70 / 47 | 1.167 / no | 0.626 / 0.577 / 0.759 / 0.189 | 0.545 / 0.545 / 2.966 |
| [sub-A5505_ses-200831](docs/results/dandi000939/sub-A5505_ses-200831/report.json) | 55 / 50 / 30 | 1.098 / no | 0.389 / 0.336 / 0.738 / 0.188 | 0.545 / 0.545 / 1.686 |
| [sub-A5506_ses-200914a](docs/results/dandi000939/sub-A5506_ses-200914a/report.json) | 49 / 45 / 24 | 1.029 / no | 0.759 / 0.746 / 1.055 / 0.242 | 0.958 / 0.545 / 2.966 |
| [sub-A5507_ses-200920](docs/results/dandi000939/sub-A5507_ses-200920/report.json) | 96 / 85 / 43 | 1.630 / yes | 0.488 / 0.460 / 0.586 / 0.191 | 0.545 / 0.545 / 2.966 |
| [sub-A5508_ses-200930](docs/results/dandi000939/sub-A5508_ses-200930/report.json) | 52 / 49 / 33 | 1.012 / no | 0.650 / 0.619 / 0.837 / 0.198 | 0.958 / 0.958 / 2.966 |
| [sub-A5801_ses-200924](docs/results/dandi000939/sub-A5801_ses-200924/report.json) | 46 / 40 / 26 | 1.019 / no | 0.588 / 0.498 / 0.931 / 0.230 | 0.545 / 0.545 / 1.686 |

† REM shorter than 60 s. A dash denotes absent REM. HD count is a dataset flag and may include units below the analysis floor.

| κ | Cells | Ring passes original / frozen (of 3 each) | Ring MAE mean ± SD | True-tuned HMM MAE mean ± SD | Median H1 score original / frozen |
|---:|---:|---:|---:|---:|---:|
| 2 | 8 | 3 / 3 | 0.2027 ± 0.0013 | 0.1846 ± 0.0014 | 2.723 / 8.563 |
| 2 | 16 | 3 / 3 | 0.1703 ± 0.0005 | 0.1541 ± 0.0005 | 5.060 / 11.263 |
| 2 | 32 | 3 / 3 | 0.1466 ± 0.0013 | 0.1290 ± 0.0008 | 9.398 / 16.822 |
| 2 | 64 | 3 / 3 | 0.1360 ± 0.0007 | 0.1089 ± 0.0000 | 12.789 / 21.145 |
| 4 | 8 | 3 / 3 | 0.1936 ± 0.0062 | 0.1671 ± 0.0014 | 1.936 / 8.975 |
| 4 | 16 | 3 / 3 | 0.1559 ± 0.0021 | 0.1387 ± 0.0001 | 5.017 / 11.636 |
| 4 | 32 | 3 / 3 | 0.1536 ± 0.0105 | 0.1155 ± 0.0011 | 10.839 / 17.770 |
| 4 | 64 | 3 / 3 | 0.1371 ± 0.0070 | 0.0970 ± 0.0004 | 14.382 / 25.582 |
| 8 | 8 | 0 / 3 | 0.2061 ± 0.0093 | 0.1567 ± 0.0005 | 1.062 / 5.347 |
| 8 | 16 | 3 / 3 | 0.1583 ± 0.0111 | 0.1277 ± 0.0005 | 2.961 / 10.631 |
| 8 | 32 | 3 / 3 | 0.1467 ± 0.0042 | 0.1059 ± 0.0004 | 6.973 / 15.870 |
| 8 | 64 | 3 / 3 | 0.1567 ± 0.0245 | 0.0885 ± 0.0004 | 11.085 / 22.245 |

Original sweep [report](docs/results/sweep/report.json) and frozen sweep [report](docs/results/sweep_frozen/report.json) give the per-seed values.

| Codensity setting | Mouse32 score / pass | Shared synthetic score / pass | Independent synthetic score / pass |
|---|---:|---:|---:|
| None | 1.039 / no | 6.274 / yes | 1.110 / no |
| 10 / 0.3 | 3.846 / yes | 17.682 / yes | 1.072 / no |
| 10 / 0.5 | 4.184 / yes | 13.205 / yes | 1.273 / yes |
| 10 / 0.7 | 2.891 / yes | 12.437 / yes | 1.010 / no |
| 15 / 0.3 | 1.025 / no | 15.621 / yes | 1.038 / no |
| 15 / 0.5 | 4.919 / yes | 13.630 / yes | 1.020 / no |
| 15 / 0.7 | 4.952 / yes | 11.455 / yes | 1.040 / no |
| 30 / 0.3 | 1.623 / yes | 16.534 / yes | 1.128 / no |
| 30 / 0.5 | 5.175 / yes | 14.924 / yes | 1.018 / no |
| 30 / 0.7 | 4.329 / yes | 11.248 / yes | 1.001 / no |

See the [decision log and full statistics](docs/results/validation/decisions.json) for null maxima, p-values and ancillary tests. All σ grid values appear in the sweep reports.
