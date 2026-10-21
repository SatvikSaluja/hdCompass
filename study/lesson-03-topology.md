# Lesson 3 · How can spike recordings have a hole?

**Start with this idea.** A dot represents what several neurons did at one instant. Collect enough dots while the mouse looks in different directions and the dots can form a loop. The topology test asks how long that loop survives as we change the distance allowed between connected dots.

## 1. Get from four spike counts to one dot

In Lesson 2, the row **[3, 1, 0, 1]** meant the east-, north-, west-, and south-preferring neurons fired 3, 1, 0, and 1 times in one window. Those four numbers together locate a point in a space with four axes. To draw something you can see on a page, build two simple measurements from that row:

- **Horizontal position** is east-cell count minus west-cell count. Here it is **3 − 0 = 3**. Put the dot 3 steps to the right.
- **Vertical position** is north-cell count minus south-cell count. Here it is **1 − 1 = 0**. Put the dot on the horizontal axis.

Do that for four made-up *average* firing patterns, one for each direction.

| Mouse faces | Counts ordered E, N, W, S | Horizontal E − W | Vertical N − S | Dot goes |
|---|---|---:|---:|---|
| East | [4, 2, 0, 2] | 4 | 0 | Right |
| North | [2, 4, 2, 0] | 0 | 4 | Up |
| West | [0, 2, 4, 2] | −4 | 0 | Left |
| South | [2, 0, 2, 4] | 0 | −4 | Down |

![Illustration with a circular cloud. Heading east puts activity on the right and heading north at the top.](lesson-03-figures/01-toy-activity-cloud.png)

If the mouse can face between those four directions, you can get patterns between those points too. After one full turn, the heading and average pattern return to where they started. That closes the loop. If all four cells fire equally, both differences are zero, at the center. The **hole is a region of activity space with relatively few points**. It is unrelated to whether the mouse walked in a circle or left an empty spot in the room.

**What about the next noisy row [1, 0, 0, 2]?** It would land at **(1, −2)**, below and to the right, even if the mouse kept facing east. The neat ring in the picture is for intuition. Real data are a thick, imperfect cloud. The repository reduces counting noise with smoothing and other preprocessing, but some points still land away from the ideal curve.

**What’s real here?** Subtracting opposite-preferring neurons is a teaching shortcut. In Mouse32 the shape test starts with features from 19 selected neurons, uses PCA to reduce the number of coordinates and computes distances in that processed population space. The code never labels four neurons E, N, W and S.

## 2. Discover the hole by turning one knob

Take six points around a hexagon. Adjacent points are **1 distance unit** apart. Every time you turn up the threshold, connect any pair whose distance is at most that threshold. If three points are all connected to one another, include their **filled triangle** too. Here is what happens.

![Six points at three distance thresholds. They are disconnected at 0.90, form an unfilled loop at 1.00, and acquire enough triangles to fill the hole by 1.73.](lesson-03-figures/02-distance-thresholds.png)

1. **Threshold 0.90.** No pair is close enough. Nothing connects yet.
2. **Threshold 1.00.** Each point links to its two nearest neighbors. You can go all the way around, and the interior has no filled faces. One hole has appeared. Its **birth** is 1.00.
3. **Threshold about 1.73.** More edges and filled triangles are allowed. There is now a collection of triangles whose outside boundary is the original loop. In this method that loop has become the boundary of a filled surface, so it stops counting as a hole. Its **death** is about 1.73.

**Why the filled triangle rule?** Three mutually joined dots draw a triangular outline. If edges were all we added, even a densely sampled solid patch would contain many little triangular loops on paper. Filling triangles lets the method distinguish holes that survive from loops that just outline already-filled pieces.

In mathematical language, each threshold builds a **Vietoris–Rips complex**, the collection of edges, triangles and higher groups allowed by that distance rule. Increasing the threshold produces a **filtration**, a nested sequence of complexes. **H1** is the part of homology that keeps track of loops that are still unfilled. **Persistent homology** records the range of thresholds over which each survives. Most importantly, “birth” and “death” refer to **distance thresholds**, not the recording times when the mouse looked somewhere.

### Do the barcode arithmetic

For the toy loop, draw one horizontal bar from **1.00 to 1.73**. Its length is **1.73 − 1.00 = 0.73**. If a little noise loop has birth 0.65 and death 0.83, its length is **0.18**. If those are the two longest bars, the ring score is **0.73 ÷ 0.18 ≈ 4.1**. You can read the score as “the longest loop lasts about four times as many distance units as the next one.” Lifetimes are lengths of the bars, not their right endpoints. One dominant loop is compatible with a ring. To say how unusual that score is, make a comparison.

## 3. Compare the observed loop with shuffled recordings

Imagine the activity table has timestamps down the rows and neurons across the columns. If a column reads **[0, 1, 5, 2]**, shifting it forward one row with wrap-around gives **[2, 0, 1, 5]**. The same four numbers and their cyclic order remain. They are now paired with different values from the other neurons. HDCompass picks a separate shift for each neuron, recomputes the point cloud’s topology, and repeats this for the shuffled runs. The shifts change simultaneous population patterns while preserving each column’s values.

On the frozen full Mouse32 run, the **real ratio was 4.92**. The **largest of 20 shuffled ratios was 1.48**. If zero of 20 shuffled scores tie or exceed the real score, the reported p-value uses the plus-one rule: **(0 + 1) ÷ (20 + 1) ≈ 0.0476**. That is the smallest reportable p-value with 20 shuffles. The Boolean rule in this run passes when the real score exceeds the largest shuffled score. The comparison depends on the particular control and counts as evidence for a dominant loop relative to it. Shifts also disrupt other forms of coordination, so the test by itself cannot establish what produced the loop.

![Twenty shuffled scores cluster near one. The real Mouse32 score is a separate diamond at 4.92.](lesson-03-figures/06-mouse32-shuffle-comparison.png)

## 4. Read the actual Mouse32 pictures

### Picture A · Where the activity patterns landed

![Real Mouse32 wake Isomap embedding, colored by tracked head angle.](lesson-03-figures/03-mouse32-wake-embedding.png)

This is the **two-dimensional Isomap display**. Each dot is one processed wake activity pattern. Colors show the **tracked head angle** after the embedding is fitted. Follow the colors around the cloud to see how the neural patterns relate to recorded heading. The topology test below uses a separate representation of the same recording, so a visible hole in this display does not automatically determine the barcode.

### Picture B · The first Mouse32 topology attempt

![Original Mouse32 barcode before density filtering. Several longer bars are similar in length.](lesson-03-figures/05-mouse32-original-barcode.png)

Read a horizontal bar from its start to its end. The original, unfiltered run gave a longest-to-second ratio of **1.04**, a shuffle p-value of **0.476**, and a **fail** verdict. The top two features survived over almost the same range of thresholds. The topology test did not isolate one loop under those settings.

### Picture C · The frozen Mouse32 topology configuration

![Frozen Mouse32 barcode after density filtering, with a separated long blue bar.](lesson-03-figures/04-mouse32-frozen-barcode.png)

Now the longest bar is visibly separated from the others. The **density filter** asks, for each activity point, how far away its 15th-nearest neighboring point is. Then it keeps the half with the smallest such distances, up to any boundary ties. A lone point in the middle can provide shortcuts and let triangles fill the hole early. Filtering sparse points can remove such shortcuts. It can also throw away rarely visited parts of a real ring, so a short recording can still fail. The detector reruns the same density rule on each shuffled cloud so the observed and comparison scores both receive that treatment. The Mouse32 filter was developed on this recording, so regard the improvement here as a development result. The fixed detector later passed in 12 of 22 external PoSub sessions.

**Keep the two questions separate.** This lesson asks **“Is there evidence for a loop?”** Lesson 4 asks **“Where around the loop does this activity pattern fall?”** The first uses persistent homology. The second uses Isomap and a fitted circle. In HDCompass, changing the density filter changes the first analysis, while the Isomap and decoding branch still receives the original preprocessed features.

## 5. Map the idea to your actual repository

| What you just learned | Where to see it |
|---|---|
| One time bin gives a row of unit counts | [bin_counts, features.py line 8](../src/hdcompass/features.py#L8) |
| The two paths split after the wake features | [run_pipeline, cli.py line 105](../src/hdcompass/cli.py#L105) |
| Near-neighbor distances define which points to keep | [density_filter, topology.py line 18](../src/hdcompass/topology.py#L18) |
| Ripser computes H1, then the code sorts lifetimes and takes the ratio | [h1_persistence, topology.py line 54](../src/hdcompass/topology.py#L54) |
| Each neuron’s feature column is rolled independently | [_shuffled_score, topology.py line 79](../src/hdcompass/topology.py#L79) |
| The code computes the Boolean test and p-value | [is_ring, topology.py line 145](../src/hdcompass/topology.py#L145) |
| Barcode lines show up to the 30 longest features | [plot_barcode, plots.py line 28](../src/hdcompass/plots.py#L28) |
| Full null scores, ratios and decisions | [Original Mouse32 report](../docs/results/mouse32/report.json), [frozen Mouse32 report](../docs/results/mouse32_frozen/report.json) |

## 6. Read the references in this order

1. **Closest neuroscience paper.** Start with the abstract and the first ring figures. Look at how the authors relate population shape to a variable they can measure. The full paper then studies a stronger question about attractor dynamics across wake and sleep. [Chaudhuri et al. 2019, The intrinsic attractor manifold and population dynamics of a canonical cognitive circuit across waking and sleep](https://mcgovern.mit.edu/wp-content/uploads/2024/05/s41593-019-0460-x.pdf).
2. **Original experimental background.** Read the abstract to see what simultaneously recorded head-direction ensembles reveal about wake and sleep. [Peyrache et al. 2015, Internally organized mechanisms of the head direction sense](https://www.nature.com/articles/nn.3968).
3. **Algorithm reference.** Read the Ripser documentation to see what `dgms[1]` returns. The underlying paper explains how the software computes a barcode efficiently. You can come back to that paper after mastering the pictures. [Ripser Python API](https://ripser.scikit-tda.org/en/latest/reference/stubs/ripser.ripser.html), [Bauer 2021, Ripser](https://doi.org/10.1007/s41468-021-00071-5).
4. **Why use neighbor distances?** The project adapts a density idea used in a different scientific setting. Read the section on density or codensity if you want to follow that choice. [Carlsson et al. 2008, On the local behavior of spaces of natural images](https://redwood.berkeley.edu/wp-content/uploads/2018/08/carlsson-ijcv08.pdf).

## 7. Check that it clicked

- **The mouse stays in one corner but turns toward every wall. Can its neural points still form a ring?** Yes. The relevant variable is facing direction, even when physical location stays fixed.
- **A hole is born at 2.0 and dies at 3.5. What goes in the ratio?** Its lifetime of 1.5. The values 2.0 and 3.5 locate the ends of the bar.
- **The Isomap plot looks circular but two equally long H1 bars appear. What should you say?** The display looks ring-like. The topology ratio is near 1, so this statistic gives little evidence of one dominant hole. Check against the shuffle scores before reporting a verdict.
- **Can a loop prove neurons excite each other around a ring?** No. Our four-cell example already makes a loop using a common heading input. Proving attraction requires evidence about how activity responds when pushed away from the ring.

**Interview answer.** “I treat each simultaneous spike pattern as a point. I connect nearby points and gradually increase the distance allowed. A loop that survives across many distances gets a long bar. Mouse32’s filtered cloud had one dominant bar compared with independently shuffled neural activity. That tells me about the geometry of the recorded activity. To test a recurrent attractor mechanism, I would need evidence about how the circuit responds to perturbation.”
