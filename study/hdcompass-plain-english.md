# Understanding HDCompass

**A plain-English walkthrough, from the first spike to your attractor-dynamics interview**

Start here. You do not need to know neuroscience, topology, or probability before reading this guide. We will begin with a mouse facing east and a few brain cells making electrical signals. Each lesson adds one part of the project.

The question running through the guide is simple: **How does the brain keep track of a direction, and what keeps that internal direction from falling apart?**

A specialist calls the second part *attractor dynamics*. You will understand the idea before being asked to use the name. When the code or a paper needs a technical word, the explanation comes first.

**How to read this book.** Read lessons 1–9 first, in order. They explain the biological question and the meaning of attraction. Lessons 10–23 walk through the computer analysis. Lessons 24–27 explain what the results do and do not show. Lessons 28–33 help you connect the project to Dr. Emily Towner’s interests and discuss it in an interview.

Small examples are marked **made-up example**. They are teaching examples, not results from your experiment. Numerical findings are linked to saved reports. Suggested experiments are clearly described as future work.

**Three questions to keep beside you:**

1. What was actually measured?
2. What did the computer estimate from it?
3. What extra evidence would explain why the brain behaves that way?

Those questions are more useful than memorizing research vocabulary.

**About this version.** This is the new starting guide. The earlier technical documents remain available for looking up additional equations and files. The implementation has not been changed. This guide explains the saved analyses; it does not claim that new experiments have been run.

## 1. What is your project trying to find out?

Imagine a mouse facing east. It turns left by a quarter turn and now faces north. Even with the lights off, its brain needs some way to keep track of that change. Otherwise it could know where food was a moment ago but lose track of which way to turn toward it.

Your project studies recordings from brain cells involved in this sense of direction. Some cells tend to be more active when the animal faces one direction. Others prefer another direction. Taken together, their activities can tell us something about the direction represented by the brain.

HDCompass asks three related questions. First, can we recover a compass-like organization from the cells’ activity without using the camera’s direction measurements to build that organization? Second, can we use the recovered organization to estimate a direction at each moment? Third, how do those estimates behave during waking and different kinds of sleep?

**An everyday comparison:** imagine listening to a room full of people, where each group speaks more loudly for a particular direction. You do not initially know which group means east. You try to discover the order of the groups from their changing sounds. Later, you compare your guesses with an independent compass.

The comparison has a limit: neurons are not people announcing directions deliberately. Their electrical activity varies, and the computer must combine uncertain clues.

The project therefore produces estimates, not direct access to what the mouse experiences. During wake, recorded head direction provides a useful check. During sleep, physical head direction does not tell us which direction the brain might be representing internally.

**Say it in your own words:** “I use activity from many brain cells to estimate an internal compass, then study how that estimate changes between waking and sleep.”

Code entry point: `run_pipeline`, [src/hdcompass/cli.py, line 50](../src/hdcompass/cli.py#L50).

## 2. What does a brain recording actually give you?

A brain cell, or **neuron**, can produce a brief electrical event called a **spike**. The word “fires” means that the cell produces one of these events. It does not mean that it is continuously switched on like a lamp.

**Made-up example:** the recording for cell A might list spikes at 0.010 seconds, 0.045 seconds, and 0.132 seconds after the start. The recording for cell B has its own list. Your project begins with lists of this kind, already assigned to individual recorded cells.

Earlier experimental work collected electrical signals and decided which events belonged to which cells. That assignment is commonly called *spike sorting*. HDCompass does not perform that earlier step. Consequently, an error in those assignments can affect this project even if your own code runs correctly.

To make the lists easier to use, choose a short time window and count how many spikes each cell produced inside it. A window lasting 0.1 seconds is also called a 100-millisecond window. A millisecond is one thousandth of a second.

For four cells, a window might contain:

| Cell | A | B | C | D |
|---|---:|---:|---:|---:|
| Number of spikes | 2 | 0 | 1 | 3 |

The row `[2, 0, 1, 3]` is a compact description of what those four cells did during that window. It is not a list of directions. It is not four measurements of the mouse’s position. Each column belongs to one cell.

Now make another row for the next window, and repeat. The resulting table has time windows down the page and cells across it. This table is the starting point for discovering patterns across cells.

**Check:** if there are 19 cells, each row has 19 numbers. More time windows add rows, not columns.

The counting code is `bin_counts`, [src/hdcompass/features.py, line 8](../src/hdcompass/features.py#L8).

## 3. Why can the numbers change while the mouse stays still?

Suppose the mouse keeps facing east. You count spikes from four cells in one short window and get `[2, 0, 1, 3]`. In the next window you get `[1, 0, 0, 2]`.

This does **not** require the mouse to have turned. A cell that tends to fire more toward east does not produce exactly the same number of spikes every time the mouse faces east. Its activity also depends on other inputs and on variation in when individual spikes occur.

Think about counting cars passing a road over successive ten-second periods. Traffic conditions can be roughly unchanged while one period contains six cars and the next contains four. A count over a short interval is an imperfect measurement of an underlying tendency.

We describe a cell’s average tendency using its **firing rate**: the average number of spikes per second under specified conditions. A rate of 10 spikes per second is written 10 Hz. Over a 0.1-second window, the expected count is:

**10 spikes per second × 0.1 seconds = 1 spike on average.**

“On average” is essential. Some windows contain zero, some one, and some two or more. The computer must avoid mistaking every change in counts for a change in direction.

That is why your project uses several cells and information from neighboring times. If one cell happens to be quiet, the others may still give useful evidence. If one time window is ambiguous, nearby windows can help interpret it.

There is a cost: using neighboring times can hide a genuinely abrupt change. Your project therefore needs tests with known, sudden changes as well as smooth movement.

**Check:** does `[1, 0, 0, 2]` mean “less east” than `[2, 0, 1, 3]`? Not by itself. You need to know what each cell usually does at different headings.

This distinction underlies both `population_rates` in [features.py:44](../src/hdcompass/features.py#L44) and the count model in [decode.py:98](../src/hdcompass/decode.py#L98).

## 4. How can cells represent a direction?

Suppose cell A averages 20 spikes per second near east and only 3 near west. We say that A **prefers east**. This describes a measured tendency; it does not mean A fires only at east or understands the word “east.”

Another cell might prefer northeast. A third might prefer north. Their preferred directions overlap: several cells can be active at the same heading. The combined pattern can distinguish directions more reliably than one cell can.

To see why one cell is insufficient, imagine A fires moderately at both southeast and northeast. Looking at A alone cannot tell you which side of east the mouse faces. A second cell that prefers north can help resolve that ambiguity.

A graph of a cell’s average firing rate against direction is called its **tuning curve**. Read it as a lookup chart: “If the represented direction is here, how active do I expect this cell to be?” We will learn how the code constructs these charts in lesson 17.

The biological recordings include the anterodorsal thalamus, abbreviated ADn, and the postsubiculum, abbreviated PoSub. These are brain regions involved in the wider direction system. Knowing the names helps locate the datasets. The central idea is that the recordings contain cells whose activity can carry directional information.

There is also an important distinction between **where the head points** and **what direction the brain represents**. During ordinary wake these often agree well enough to test a decoder. They need not agree perfectly at every instant. During sleep, the brain’s activity can change even while the physical head remains still.

**Interview sentence:** “The relevant signal is the pattern across cells with different preferred directions, rather than a single cell reporting the answer.”

For the experimental foundation, see [Taube, Muller and Ranck, 1990](https://doi.org/10.1523/JNEUROSCI.10-02-00420.1990). For the actual data-loading choices, see [datasets.py:54](../src/hdcompass/datasets.py#L54) and [datasets.py:111](../src/hdcompass/datasets.py#L111).

## 5. Why does a circle appear in this project?

A direction comes back to its starting point after a full turn. East, northeast, north, and so on eventually lead back to east. That makes direction different from a number such as height, which does not wrap around.

Imagine collecting the typical firing pattern for every heading. Nearby headings should often produce similar patterns. As the animal gradually turns, the pattern changes gradually. After one full turn, it returns near the starting pattern.

If you could arrange all these patterns according to their similarities, they might form a loop. Each point on that loop would represent a whole pattern across cells, not the physical location of one cell.

This is the first major picture to keep clear: **a ring of activity patterns is not a ring of neurons inside the brain.** Nor does it mean that the animal walked around a circular arena. It concerns how recorded activities relate to one another.

For example, the east pattern might be `[8, 3, 1, 2]` and the northeast pattern `[5, 6, 2, 1]`. These are made-up rows. A large table containing such rows is difficult to draw directly because every cell adds another number. The project uses mathematical tools to inspect its organization and make a two-dimensional picture.

A loop is plausible, but not guaranteed. Some headings may be poorly sampled. Cells may respond to other things. Their activity may change during the session. The analysis must test whether the data actually support the proposed organization.

Also, a circle in a picture does not explain what keeps that organization working. The shape tells you which patterns resemble one another. The next lessons ask what makes the system return to a usable pattern when disturbed.

**Check:** when a dot moves around the plotted ring, what moved? The measured activity pattern changed. The cells themselves did not move around the brain.

The plotting calculation begins in `embed`, [manifold.py:11](../src/hdcompass/manifold.py#L11).

## 6. What does “attractor” mean in ordinary language?

Place a marble near the bottom of a bowl. Push it a little up the side and let go. It rolls back toward the bottom. The shape of the bowl makes nearby positions lead toward a resting position.

That return is the central idea of an **attractor**. A system has some pattern or set of patterns that nearby starting conditions move toward. “Attractor dynamics” means studying how that return happens and how the system moves over time.

The brain is not literally a marble in a bowl. Its changing quantities include how active different cells are. The analogy helps us ask a question: if the activity is disturbed, do interactions in the system bring it back toward a recognizable pattern?

Here is a small numerical example. Suppose a quantity should settle near zero. Each second it moves halfway from its current value toward zero. Starting from 8, it becomes 4, then 2, then 1. Starting from −8, it becomes −4, then −2, then −1. Both approach zero.

That rule can be written as:

**next value = current value × 0.5.**

Zero is a stable resting value in this example. “Stable” means small departures get corrected over time. It does not mean nothing ever changes or that the system cannot be pushed far away.

Now imagine only being shown ten measurements close to zero. Could you conclude that the return rule exists? No. Someone might have repeatedly placed the system near zero. To show attraction, you need information about what happens after a departure.

This is a crucial limit for your project. A tidy ring-shaped plot shows organization. To demonstrate attraction, you would also want to observe recovery after activity departs from its usual organization.

**Interview sentence:** “An attractor is a pattern the system tends to recover after a small disturbance. Finding the pattern and showing recovery are separate tasks.”

A major theory paper for the direction system is [Zhang, 1996](https://pmc.ncbi.nlm.nih.gov/articles/PMC6578512/).

## 7. How could a compass have many stable directions?

The bowl example has one preferred resting place. A compass needs something different. It must be able to maintain east, north, west, or any direction between them. If every heading immediately returned to east, it would be a poor compass.

Imagine a circular groove in a flat surface. A marble can rest at many positions around the groove. If you push it slightly across the groove, its sloping sides guide it back into the groove. If you move it along the groove, it can remain near the new position.

This is an analogy for a **ring attractor**: a whole circle of possible activity patterns, with recovery toward that family of patterns. Each position around the circle represents a different direction.

There are therefore two different kinds of change:

- **Change the represented direction:** shift the activity from an east-like pattern to a north-like pattern. This moves along the family of valid patterns.
- **Disrupt the pattern:** make the activities inconsistent with any normal heading pattern. Recovery would bring the system back toward some valid pattern.

The distinction matters because recovery need not mean returning to the previous direction. A compass can keep its newly updated heading while repairing a disturbance to the pattern that represents it.

Real brains need not behave like perfect circular grooves. Familiar visual cues may favor one alignment. Some directions may be easier to maintain. Random activity can make the estimate wander. The ring idea is a useful model to test, not a guarantee that every direction is equally stable.

**Made-up example:** after a normal turn, the pattern switches from east to north and stays north. After a brief disruption of several cells, the north-like pattern reappears. The first event updates the compass. The second provides evidence of recovery.

**Check:** if your estimated angle moves faster during sleep, have you shown weaker recovery after disruption? No. Motion along the circle and recovery toward the circle are different measurements.

This distinction guides the proposed experiment in lesson 30.

## 8. What is the “bump” people talk about?

Draw cells in order of preferred direction: east, northeast, north, northwest, and onward around a circle. This is an order on your page. It need not match the cells’ physical arrangement in the brain.

Now imagine the represented direction is north. Cells preferring north and nearby directions tend to be more active. Cells preferring south tend to be less active. If you draw activity above the ordered cells, you get a hill centered near north.

Researchers call this hill an **activity bump**. Its position tells you the represented direction. Its height tells you how strong the activity is. Its width tells you how broadly it spreads across preferred directions.

When the animal turns toward east, different cells become more active and the hill shifts toward east. Again, the cells have not moved. The high part of the activity pattern has moved across the ordered list.

One proposed explanation is that cells or groups of cells with similar preferences help sustain compatible activity, while other interactions stop the whole population from becoming equally active. Connections that feed activity back through the circuit could keep a pattern alive after the original cue disappears.

That explanation is a biological hypothesis. Your code does not measure all those connections or simulate a complete connected brain circuit. It starts with recorded spikes and tries to recover the changing direction they may represent.

Consider a disruption that makes the hill flatter or splits it into two peaks. If the circuit restores a normal single hill after the disruption ends, that supports the recovery idea from lesson 7. Simply finding a hill in undisturbed activity is less decisive.

**Interview sentence:** “The bump is a way of drawing which direction-preferring cells are active. My analysis estimates its possible position; it does not directly establish how the circuit restores its shape.”

For theory, [Zhang, 1996](https://pmc.ncbi.nlm.nih.gov/articles/PMC6578512/). For a causal experiment in a different animal system, [Kim and colleagues, 2017](https://doi.org/10.1126/science.aal4835).

## 9. How could there be a ring without an attractor?

Imagine a computer sends the same angle to many artificial cells. Each cell has a different preferred direction. When the computer sends east, east-preferring cells are active. When it sends north, north-preferring cells are active.

The artificial cells never communicate with one another. They simply respond to the supplied angle. Across a full turn, their activity patterns can still form a loop. A direction decoder can still work well.

This example shows why a loop alone cannot prove that the recorded cells maintain a direction through their own interactions. Their shared input could organize them. The real brain could also use a combination of local interactions and inputs from elsewhere.

Your simulator provides a related example: it first generates a changing angle, then generates spikes according to that angle. It is useful because the correct answer is known. It is not a full demonstration that interacting neurons build and repair a compass.

Think of three levels of evidence:

**First:** the cells contain information about heading. You support this by predicting wake direction and comparing with tracking.

**Second:** the recorded patterns have a loop-like organization. You test this with the loop analysis introduced later.

**Third:** the system actively restores a valid direction pattern after a disturbance. This requires additional evidence about recovery and possible causes.

Success at the first two levels makes the third question worth investigating. It does not automatically answer it.

Sleep is interesting because ordinary waking visual input and movement differ. Organized activity during sleep can support the idea of internally maintained representations. But an unrecorded brain area could still help drive the recorded cells. Sleep does not isolate every connection.

**Check:** “The loop survived a shuffle comparison, so I proved recurrent attraction.” Is that valid? No. The comparison tests a particular kind of organization, not the existence of feedback connections.

See `simulate_hd`, [synth.py:31](../src/hdcompass/synth.py#L31), and the recording study [Peyrache and colleagues, 2015](https://www.nature.com/articles/nn.3968).

## 10. What data does HDCompass start with?

A recording session contains more than spikes. It also provides timing information about waking and sleep, and measurements of head direction while the animal is awake.

The project uses a file format called **NWB**, short for Neurodata Without Borders. For this guide, think of it as a container with named sections for recorded events, measurements, and experimental information. The loader opens the relevant sections and puts them into usable Python objects.

The Mouse32 analysis selects recorded cells labeled as belonging to ADn. Its saved report lists 31 available cells and 19 retained after the main activity-rate selection. It lists about 1,959 seconds of wake, 2,565 seconds of REM sleep, and 12,402 seconds of slow-wave sleep.

REM and slow-wave sleep are different sleep categories supplied with the data. HDCompass does not discover those categories from the spikes. It uses the provided time intervals to decide which observations belong in each comparison.

The second collection contains 22 selected PoSub sessions. The code uses an identified waking arena period and provided sleep intervals. A setting decided in advance excludes very short REM recordings from the across-session REM comparison.

What about the camera? The analysis reads recorded angular values associated with tracking; it does not process raw video frames. These values provide the **reference**, meaning the comparison measurement used to check wake predictions. In Mouse32, the tracked angle is read from the field named `ry`.

A camera-derived angle is useful, but can have missing times or measurement error. The loader and matching rules therefore matter. “Compare with the camera” means match the estimated direction to a recorded tracking value at an appropriate time, not visually inspect footage for every prediction.

**Check:** are sleep labels and spike assignments newly discovered by your algorithm? No. They are upstream information that your algorithm relies on.

Sources: [datasets.py:54](../src/hdcompass/datasets.py#L54), [datasets.py:82](../src/hdcompass/datasets.py#L82), and the [Mouse32 report](../docs/results/mouse32_frozen/report.json).

## 11. See the whole computer analysis before its details

Follow one recording through five steps.

**Step 1: count and prepare wake activity.** Turn the spike-time lists into a table of counts. Adjust the table to make comparisons less dominated by large counts or moment-to-moment variation. These prepared rows summarize 100-millisecond windows.

**Step 2: ask whether those rows contain a strong loop.** This gives a score and a comparison with altered versions of the data. It is a check on organization, not a direction estimate.

**Step 3: arrange the rows in a picture and assign an angle.** A separate calculation tries to place similar patterns near one another. The angle of each plotted point around a fitted center becomes an estimated compass position.

**Step 4: learn each cell’s expected activity at each position.** Use the angle from step 3 to build the lookup charts introduced in lesson 4.

**Step 5: estimate a direction over time.** Return to the original spikes, now counted in shorter, 20-millisecond windows. Compare the counts with the lookup charts and use neighboring times to handle ambiguity. Repeat for wake and the available sleep states.

The tracked wake angle is used to orient and evaluate the predictions. A separate comparison method also uses the tracked angle to build its lookup charts. Keep that comparison method distinct from the main method, which learns its charts using the recovered neural angle.

The two window lengths have different purposes. Longer windows help reveal the broad organization of firing patterns. Shorter windows allow a more detailed time course. The decoder receives integer counts, not the adjusted numbers used to draw the initial picture.

Also, the loop test does not act as a gate. The software can assign angles and run the decoder even when the loop test fails. A produced angle is therefore not, by itself, evidence of a validated ring.

**Checkpoint:** the output of the loop test is evidence about shape. The output of the decoder is an estimated direction and its uncertainty.

Follow the calls in [cli.py:105](../src/hdcompass/cli.py#L105).

## 12. Why change the count table before comparing rows?

The original counts contain useful direction information mixed with other variation. Before looking for shape, `population_rates` makes several adjustments. Each adjustment helps with one problem and introduces a choice you should be able to explain.

First, it keeps cells that average at least one spike per second during the selected wake period. A cell producing only 40 spikes in 100 seconds averages 0.4 and is excluded. This avoids building the picture from very sparse activity. It can also discard a cell that would be useful in sleep.

Second, it takes square roots. Counts of 0, 1, 4, and 9 become 0, 1, 2, and 3. This compresses large values, so a high-count cell or window has less opportunity to dominate differences between rows. The resulting numbers are no longer spike counts.

Third, it averages across nearby times, giving closer times more weight. This is **smoothing**. Its spread is 100 milliseconds. The code processes each continuous recording interval separately, so it does not average across a gap in the recording. It removes about 200 milliseconds near interval edges, where the averaging has less genuine data on one side.

Fourth, it puts each cell on a comparable scale. It subtracts that cell’s average and divides by its usual spread. A value of +1 then means roughly “one usual amount above this cell’s average,” not “one spike.” This operation is called **standardization**, or a z-score.

These choices make the shape easier to inspect. They do not remove all noise or guarantee a correct answer. Smoothing can blur a real fast change. Giving cells comparable scales can give an uninformative cell more influence than it deserves.

For an attractor question, that matters: some apparent smoothness or apparent recovery could be introduced by preparation. A future recovery analysis should test whether the conclusion survives different averaging settings.

**Check:** does the decoder later treat these adjusted values as literal spike counts? No. It goes back to unmodified counts in shorter windows.

Source: [features.py:44](../src/hdcompass/features.py#L44).

## 13. What does a distance threshold mean?

To ask whether activity patterns form a loop, first imagine a set of dots. Each dot represents one prepared row of cell activity. A distance between two dots measures how different those rows are under the chosen calculation.

A **threshold** is simply a cutoff. Say the cutoff is 0.9. Connect two dots only if their distance is no greater than 0.9. Raise the cutoff to 1.1 and more pairs may connect. Raise it further and eventually even distant pairs connect.

Here is an exact made-up picture: six evenly spaced dots on a circle of radius 1. Neighboring dots are distance 1 apart. Dots separated by one intermediate dot are about 1.73 apart. Opposite dots are distance 2 apart.

- At 0.9, neighboring dots are still too far apart to connect.
- At 1.1, neighbors connect, making a six-sided loop.
- Near 1.73, longer links and filled triangles close the central opening.

The numbers 0.9, 1.1, and 1.73 are distances in this teaching diagram. They are **not probabilities, firing rates, or universal settings for your neural data**. The meaningful numbers depend on the scale of the dots.

![A teaching example: increasing the distance cutoff first connects neighbors and then fills the opening. The distances belong to the example, not a recorded brain.](lesson-03-figures/02-distance-thresholds.png)

Why fill triangles? The method treats three mutually connected dots as a filled triangular piece. It then asks which loops remain unfilled as the cutoff changes. Without that filling rule, simply adding links would leave a misleading collection of graph cycles.

The useful observation is how long a loop remains visible across cutoffs. A loop that survives a wide range is more convincing than a tiny opening that appears and disappears almost immediately.

This tracking-across-cutoffs method is called **persistent homology**. The name is less important than the construction you just followed.

Source: `h1_persistence`, [topology.py:29](../src/hdcompass/topology.py#L29).

## 14. How does the project turn loops into a score?

Each detected loop has a beginning and an end: the distance cutoff where it appears, and the cutoff where filled pieces remove it. The difference is its lifetime. A “long-lived” loop survives across many cutoff values; this is not a duration in seconds.

**Made-up example:** one loop appears at 1.0 and disappears at 1.8. Its lifetime is 0.8. Another lasts from 1.1 to 1.3, giving 0.2. Your project divides the longest lifetime by the second-longest:

**loop score = 0.8 ÷ 0.2 = 4.**

This asks whether one loop stands out from the others. A score near 1 means the two largest lifetimes are similar. A large score can mean one dominant loop, but can also arise when the second lifetime is extremely small. It is worth inspecting the lifetimes themselves.

To keep the calculation manageable, the code first summarizes the activity using up to ten combined directions of variation. This summarizing method is called PCA. It then chooses at most 800 representative points spread across the cloud. These are computational choices, not biological constants.

The saved main setting also removes the sparsest half of the points for this test. To judge sparsity, the code measures the distance to a point’s fifteenth nearest neighbor. A larger distance suggests the point is relatively isolated.

This filtering can help if scattered points obscure an otherwise clear loop. It can hurt if a genuine but rarely visited heading is removed. Mouse32’s conclusion changes substantially with this choice, which is why you must mention it when defending the result.

The code calls the loop type `H1`. Read that label as “the unfilled-loop features being measured.” The program returns zero if none are found, and an infinite score if only one eligible lifetime remains.

**Attractor connection:** this test uses how patterns are arranged. It does not ask which pattern followed which in time. Consequently, it does not measure return after a disturbance.

Sources: [topology.py:18](../src/hdcompass/topology.py#L18), [topology.py:29](../src/hdcompass/topology.py#L29), [topology.py:74](../src/hdcompass/topology.py#L74).

## 15. How do you know the score is unusually large?

A score is hard to interpret on its own. Your project compares the real score with scores from deliberately altered data.

Imagine one cell’s values over four times are `[0, 1, 5, 2]`. Shift them one place, wrapping the last value to the beginning, and obtain `[2, 0, 1, 5]`. The values remain, but their timing relative to other cells changes. Give each cell its own random shift, then repeat the loop calculation.

These shifted datasets provide a comparison: what loop score appears after disrupting the original timing relationships between cells? The comparison is useful because direction is represented by coordinated activity across cells.

In the saved Mouse32 analysis with the density filter, the real score is about **4.92**. The largest score among 20 shifted datasets is about **1.48**. None reaches the real score.

The reported probability calculation is:

**p = (1 + number of shifted scores at least as large) ÷ (1 + number of shifts).**

Here it gives `(1 + 0) ÷ (1 + 20) = 1/21`, or about **0.0476**. The added ones avoid declaring a probability of zero just because only a limited number of comparisons were tried.

A p-value is **not** the probability that the ring hypothesis is false. Here it describes how extreme the real result looks under this particular shifted-data comparison. It also does not prove an attractor.

The unfiltered Mouse32 analysis gave a score near **1.04** and p near **0.476**. That failed to show a similarly exceptional loop. Since filtering choices were developed using Mouse32, the filtered result should be presented as a developed analysis, not an untouched confirmation from a new recording.

Shifting also changes more than direction coding. It can disrupt other shared fluctuations. Better comparisons could preserve those while disrupting the specific organization under study.

Sources: [shuffle_null, topology.py:95](../src/hdcompass/topology.py#L95), [filtered report](../docs/results/mouse32_frozen/report.json), [unfiltered report](../docs/results/mouse32/report.json).

## 16. How does a table with many columns become a picture?

A row with 19 cell values needs 19 coordinates to describe it directly. We cannot conveniently draw that on a page. The project uses **Isomap**, a method that tries to preserve relationships among nearby rows when placing them in two plotting coordinates.

Imagine a walking trail around a lake. Two locations on opposite shores might be close in a straight line but far apart along the trail. Isomap connects nearby points and measures the shortest available route through those connections. It then builds a simpler picture that tries to respect those route lengths.

In your code, the calculation first uses PCA to summarize up to ten directions of variation. Isomap then uses 15 neighbors per point and fits on up to 4,000 randomly selected points. The random seed makes that selection repeatable.

The result is a picture, not a perfect reconstruction of every original distance. Too many connections can create shortcuts across a loop. Too few can leave parts poorly connected. Sparse sampling can distort either choice.

![Saved Mouse32 wake picture. Each dot represents a pattern across cells. The colors show tracked heading for comparison; they are not needed to fit the arrangement.](lesson-03-figures/03-mouse32-wake-embedding.png)

The code next estimates a circle center. Draw an arrow from that center to each dot. Its angle becomes that row’s estimated compass position. Researchers often call this angle **phase**. In this project, read “phase” as “position around the recovered compass circle.”

The computer has no reason to label the starting direction east or to choose the correct clockwise orientation. For comparison with tracking, the code allows a rotation and a reversal. This corrects labeling, but cannot repair a badly distorted arrangement.

**Important:** a center and angles can be assigned even to a poor cloud. The independent loop test and wake-direction comparison help determine whether those angles are useful.

Sources: `embed`, [manifold.py:11](../src/hdcompass/manifold.py#L11); `ring_angle`, [manifold.py:46](../src/hdcompass/manifold.py#L46); `align`, [align.py:8](../src/hdcompass/align.py#L8).

## 17. How does the computer learn what east should look like?

Once a direction has been assigned to wake times, the program can learn what each cell tends to do near each direction. These are the tuning curves from lesson 4.

**Made-up example:** the mouse spends 4 seconds near east, during which cell A fires 20 spikes. Its estimated east rate is `20 ÷ 4 = 5` spikes per second. Near west it spends 10 seconds and produces 30 spikes, giving `30 ÷ 10 = 3` spikes per second.

Although there are more west spikes in total, the cell fires more rapidly near east. Dividing by time spent at each direction prevents longer visits from being mistaken for stronger preference.

The main method uses the direction recovered from neural activity. The comparison method uses the tracked wake direction. That difference matters: the comparison method receives a useful teaching signal that the main method avoids at this stage.

The code divides a full turn into **60 angle bins**. Each covers 6 degrees because `360 ÷ 60 = 6`. For each cell, the result is a lookup chart with 60 estimated rates.

To reduce accidental irregularities, the code averages across nearby angle bins with a spread of two bins, or 12 degrees. This averaging wraps around: a direction near 359 degrees neighbors one near 1 degree. An unvisited bin is filled using the average of that cell’s available tuning estimates. Finally, rates are kept at least 0.05 spikes per second.

Why avoid exactly zero? If the model says a cell can never spike at a direction, one observed spike would rule that direction out completely. A small positive minimum avoids that brittle conclusion from limited data.

These are practical choices. More bins give finer detail but fewer observations per bin. More averaging gives smoother charts but can erase sharp preferences. In sleep, using the wake charts assumes their relationship to the internal direction remains useful.

**Check:** the chart predicts an average rate, not an exact count for every window.

Source: `fit_tuning`, [tuning.py:10](../src/hdcompass/tuning.py#L10).

## 18. How can one spike change a direction estimate?

Let us use a small, made-up problem with only two candidate directions, east and west. One cell is expected to fire at 20 spikes per second for east and 5 for west. We count spikes over 0.02 seconds, which is 20 milliseconds.

The expected counts are therefore `20 × 0.02 = 0.4` for east and `5 × 0.02 = 0.1` for west. Neither value says that fractional spikes occur. They are averages over many such windows.

Suppose we observe one spike. The count rule used by the project is called the **Poisson model**. For exactly one spike, it assigns probability `expected count × exp(−expected count)`. Here `exp(−x)` is a mathematical function that decreases as x increases; you can check its value with a calculator.

| Calculation | East | West |
|---|---:|---:|
| Expected count | 0.4 | 0.1 |
| Chance of exactly one spike | 0.2681 | 0.0905 |
| Starting belief | 0.5 | 0.5 |
| Multiply the two rows above | 0.1341 | 0.0452 |

Add the last row: about 0.1793. Divide each entry by that total. The updated belief is approximately **75% east and 25% west**. The spike favors east, but does not prove it.

The starting belief is called the **prior**. The chance of the observation under each candidate is the **likelihood**. The updated belief is the **posterior**. These names describe the three steps you just performed.

The real program repeats this reasoning with many cells and 60 candidate angles. Silence also matters: a direction that predicts lots of spikes becomes less plausible when those spikes fail to occur.

Its count model assumes that, once direction is given, the cells’ remaining count variations are independent. Shared bursts or silences can violate that assumption and make the model too confident.

**Interview sentence:** “The decoder compares how plausible the observed spikes would be at each candidate direction, then updates its probabilities.”

Source: `forward_backward`, [decode.py:98](../src/hdcompass/decode.py#L98).

## 19. Why use the previous moment as well?

After lesson 18, our made-up belief was 75% east and 25% west. Suppose a simple movement rule says the direction remains the same with probability 90% during the next time step.

Before seeing the next spike count, the predicted chance of east is:

**0.90 × 0.75 + 0.10 × 0.25 = 0.70.**

The first term means “previously east and stayed east.” The second means “previously west and changed to east.” Add both routes to get the new starting belief. Then use the next observation to update it again.

This helps during a quiet or ambiguous window. The computer does not forget everything it learned one moment earlier. Your independent-window comparison deliberately removes this help by giving every angle equal starting probability each time.

The real model uses 60 directions arranged around a circle. Small moves are generally more likely than large ones. Directions at the two ends of the numbered list are neighbors because the circle wraps around.

The full name is a **hidden Markov model**, or HMM. “Hidden” means the internal direction is not directly observed in the spikes. “Markov” means that the model’s next-direction rule depends on the current direction, without separately storing the entire earlier history. The observations can still carry information accumulated over many steps.

The project also uses later spikes to refine earlier estimates. This is reasonable for analyzing a completed recording, but it means the result is not automatically a live, real-time prediction. A real-time version would only use information already available.

Finally, a gap between recording intervals is treated as a restart. The model does not pretend the last moment before a long gap immediately precedes the first moment after it.

**Attractor caution:** the model allows only directions on its chosen circle. It therefore cannot discover a completely different kind of hidden state merely by returning a direction estimate.

Sources: `_fb`, [decode.py:67](../src/hdcompass/decode.py#L67); interval restarts, [decode.py:160](../src/hdcompass/decode.py#L160).

## 20. What does sigma mean, and why is it important?

The previous lesson needs a rule for how far the direction may move between two windows. Your model has a setting called **sigma**, written σ, that controls how widely it spreads the next possible directions.

Small sigma means the next angle is expected to remain fairly close. Large sigma allows a wider range of changes. The program tries 12 possible values, from 0.1 to 50, and selects the one that makes the recorded spike sequence most plausible under its assumptions.

Here is how the scale works:

**typical spread in one step = sigma × square root of the step duration.**

The duration is measured in seconds. The angle spread is measured in radians. A full turn is about 6.283 radians, so one radian is about 57.3 degrees.

For the saved Mouse32 wake fit, sigma is about 0.545. A step lasts 0.02 seconds, whose square root is about 0.141. Multiplying gives `0.545 × 0.141 ≈ 0.077` radians, or about **4.4 degrees**.

For slow-wave sleep, sigma is about 2.966. The same calculation gives about **24 degrees**. These numbers describe the spread allowed by the fitted movement rule. They are not a claim that every estimated step is exactly that size.

Why a square root? Independent random changes add their variances, a measure of squared spread. Four equal time steps have four times the variance, but only twice the usual spread. This is the ideal random-walk reasoning behind the rule.

**The key limitation:** sigma is selected to explain spikes using fixed lookup charts. If the charts become inaccurate during sleep, the model may compensate by allowing more movement. A larger fitted sigma therefore does not automatically prove that the brain’s internal compass really moves faster.

It also does not measure recovery after a distorted activity pattern. Calling it “attractor strength” would overstate what was measured.

Sources: `transition_kernel`, [decode.py:32](../src/hdcompass/decode.py#L32); `fit_sigma`, [decode.py:176](../src/hdcompass/decode.py#L176).

## 21. How do you read the reported direction and uncertainty?

The decoder first produces a set of probabilities over directions, not just one answer. Perhaps most probability lies near east. Perhaps it spreads across a broad arc. Perhaps there are two separate plausible directions.

The program summarizes these probabilities by imagining an arrow for every angle. Each arrow’s length equals that angle’s probability. Add the arrows. The direction of the resulting arrow becomes the reported estimate.

This method respects the circle. Estimates near 359 and 1 degrees combine near 0 degrees. An ordinary arithmetic average would incorrectly put them near 180 degrees.

The length of the combined arrow tells us how much the probabilities agree. If they mostly point the same way, the length is near 1. If they spread around the circle or cancel in opposite directions, the length is nearer zero. Your reported **circular variance** is `1 − that length`. Larger values mean less agreement.

It is not an error in degrees. It is also not a complete description of uncertainty. Equal probability at east and west can cancel the arrows even though the model does not consider north or south likely. A very small resulting arrow makes the single reported direction unreliable.

A separate validation asks whether a region containing 90% of the model’s probability actually contains the recorded wake heading about 90% of the time. This is called a coverage check. In the saved Mouse32 camera-trained, held-out wake check, coverage was only about **64%**. The uncertainty was too narrow for that comparison.

The dynamics summary also reports typical absolute speed and the fraction of consecutive estimates moving more than 90 degrees. That fraction counts big changes in the displayed estimates. It is not automatically the true rate of abrupt changes inside the brain, because smoothing can hide them and uncertainty can create apparent movement.

**Interview sentence:** “I check both how close the estimate is and whether the model is appropriately cautious.”

Sources: [decode.py:193](../src/hdcompass/decode.py#L193), [dynamics.py:8](../src/hdcompass/dynamics.py#L8), [validation report](../docs/results/validation/real.json).

## 22. What does Mouse32 actually show?

The saved main Mouse32 analysis keeps 19 of 31 available ADn cells. With the chosen density filter, its loop score is about 4.92 and exceeds all 20 shifted comparisons. As lesson 15 explained, this result depends substantially on the filtering choice.

For direction accuracy, the project measures the shortest angular distance between estimate and recorded heading, then averages those distances. This is called **mean absolute angular error**. The shortest-distance rule prevents 359 versus 1 degrees from becoming a false 358-degree error.

The archived blocked wake check reports:

| Method | Average error | Approximate degrees |
|---|---:|---:|
| Recovered-angle charts, using neighboring times | 0.406 radians | 23.3° |
| Same charts, each window considered separately | 0.581 radians | 33.3° |
| Camera-trained charts, using neighboring times | 0.207 radians | 11.9° |

The first comparison supports the usefulness of neighboring times. The camera-trained method performs better here, showing that discovering the direction coordinate from spikes carries a cost in this recording.

There is an important qualification: the archived blocked check used a shared arrangement of wake activity constructed before the split. It does not fully isolate every learning step from the test period. Lesson 25 explains why that matters. Do not describe these numbers as a completely untouched end-to-end test.

Across states, the saved sigma values are about 0.545 for wake, 0.958 for REM, and 2.966 for slow-wave sleep. The estimated sleep activity therefore requires more allowed movement under this model, especially in slow-wave sleep.

That result is compatible with faster movement of the represented direction. Other explanations remain possible, including changes in how cells fire for a given direction. Multiplying all sleep rates by a single adjustment did not change the selected sigma, but that does not test every possible firing change.

**What you can defend:** useful wake information, a filtering-dependent loop result, and a state difference in the fitted movement setting.

Sources: [saved main report](../docs/results/mouse32_frozen/report.json), [blocked checks and rate adjustment](../docs/results/validation/real.json).

## 23. What changed when you tried more recordings?

A method can work well on the recording used to develop it and fail elsewhere. Your second dataset addresses that concern by applying preset choices to 22 selected PoSub sessions from DANDI 000939, a public recording collection.

The program learns new activity patterns and new cell lookup charts for each session. It does not use one mouse’s trained cell weights to predict another mouse. What carries across is the analysis procedure and its settings.

In **21 of the 22 sessions**, the fitted sigma is higher during slow-wave sleep than wake. The median within-session ratio is about **3.10**. “Median” means the middle value after ordering the session ratios. It reduces the influence of a few extreme ratios.

The loop test passes in **12 of 22 sessions**. That is a different result: the consistent sleep contrast does not mean every session has equally convincing loop evidence. Remember that the decoder runs even when the loop test fails.

The median wake error for the main decoder is about **0.357 radians**, or **20.5 degrees**. The independent-window comparison is about 0.568 radians, and the camera-trained comparison about 0.190. These are **in-sample** results: the same recording contributes to learning and evaluation. They are useful descriptions, but should not be advertised as accuracy on fully untouched data.

The across-session statistical test compares sleep with wake inside each session, then asks whether the differences consistently favor the predicted direction. The named test is a **one-sided paired Wilcoxon signed-rank test**. In plain language, it uses the signs and ranked sizes of those paired differences. For the slow-wave-sleep sigma comparison with wake, the saved p-value is about 0.000018.

A small p-value supports a repeatable difference under the stated analysis. It does not explain the biological cause. The session is the comparison unit; it is not legitimate to treat every neighboring 20-millisecond window as an independent animal.

**Interview sentence:** “The fitted sleep difference repeated across recordings more consistently than the loop detector passed. I keep those two findings separate.”

Sources: [cohort summary](../docs/results/dandi000939/summary.json), [run_dandi000939.py:65](../scripts/run_dandi000939.py#L65).

## 24. Why invent data when you already have real recordings?

With real sleeping animals, you do not know the correct internal direction at every moment. A wrong estimate can still look smooth and convincing. Artificial data let you create a case where the answer is known before the analysis begins.

The simulator first generates a changing angle. It assigns cells preferred directions and generates random spikes using their expected rates. It stores the true angle, so the estimated direction can later be compared with the exact answer.

The saved longer checks use 20 cells and two different random starting seeds. A seed is a number that makes the sequence of random draws repeatable. Different seeds help reveal whether a result depends on one lucky simulated recording.

The generator uses slower movement for wake and REM, and faster movement plus occasional resets for synthetic slow-wave sleep. A reset means the generated angle can relocate suddenly rather than move through neighboring directions.

The results expose strengths and weaknesses. Direction estimates work well when the artificial data resemble the model’s assumptions. However, the default decoder misses many abrupt changes: its large-step count was roughly 23–24 times smaller than the count in the known synthetic truth. Its nominal 90% uncertainty regions covered about 82% during simulated slow-wave sleep.

A separate set of 36 runs varies the number of cells, how narrowly they prefer directions, and random seed. The frozen loop test passes all 36. That is useful evidence under the tested artificial conditions, not a guarantee for every real recording. Also, that sweep’s decoder is given true tuning charts, so it does not test every learning step in the same way as the longer complete runs.

Most importantly, this simulator supplies the angle from outside the artificial cells. It does not establish that interactions among cells create a stable compass. Its job is to test the analysis against known answers.

**Check:** can a simulator validate a causal brain mechanism it never actually models? No. It can validate specific recovery and measurement tasks.

Sources: [synth.py:31](../src/hdcompass/synth.py#L31), [seed-0 report](../docs/results/validation/synthetic_seed0.json), [seed-1 report](../docs/results/validation/synthetic_seed1.json), [36-run report](../docs/results/sweep_frozen/report.json).

## 25. What would make a test unfairly easy?

Imagine preparing for an examination using a practice sheet that secretly contains the final exam answers. A high score would no longer measure performance on unfamiliar questions. A similar problem can occur when testing a data-analysis method.

The problem is called **data leakage**: information from the test portion influences choices that were supposed to be learned only from the training portion. It can happen without directly using the correct heading labels.

For example, suppose you use the entire recording to decide how to arrange the activity patterns, then split time into training and test periods for the decoder. The test-period activity has already helped shape the arrangement. That is not equivalent to building everything on training data and applying it to a new period.

This qualification applies to the archived Mouse32 blocked check. The later tuning and evaluation steps are split, but the shared activity arrangement was learned earlier. The number remains informative if described accurately; its interpretation is narrower than a fully independent pipeline test.

A stricter test would choose cells, learn scaling, fit the picture, estimate its center, build tuning charts, choose sigma, and fit alignment using training data only. It would then apply those learned choices to the held-out period. Time blocks need separation because neighboring windows can share smoothed information.

There is another useful split: build the direction estimate using one group of cells and ask whether it explains a different group. Otherwise a cell partly helps define the angle against which its own activity is judged. Holding out cells asks whether the shared explanation extends beyond the cells used to construct it.

Finally, testing many settings and reporting only the best one can create an optimistic picture. That is why applying frozen settings to the second collection is valuable, even though the within-session accuracy there is still in sample.

**Interview sentence:** “I distinguish an independent test of the entire learning procedure from a test that holds out only the final decoding stage.”

Sources: [validate.py](../scripts/validate.py), [archived wake checks](../docs/results/validation/real.json).

## 26. Which parts are established science, and which are yours?

Your project belongs to a line of research. Presenting that history clearly makes your contribution easier to understand.

Earlier work established that certain cells change firing with head direction. Theory proposed that interacting cells could maintain a movable activity pattern. Recording studies examined organized direction-related activity across waking and sleep. Other work recovered a ring-like organization and studied changes toward and along that organization.

Your repository uses existing methods such as Isomap, persistent homology, and probability-based decoding. Using them together does not mean you invented each method or discovered head-direction cells.

What you can describe as the work embodied in this repository is the specific analysis chain: organize activity without using tracked angle values to learn the main coordinate, test for a loop separately, learn cell-rate charts, decode with a time-dependent circular model, check uncertainty and simulated failures, and apply chosen settings to a second recording collection.

There are different meanings of “reproduced.” Re-running your own saved analysis and matching a result shows computational repeatability. Recovering a previously reported qualitative pattern with your method is a reproduction of that pattern. Repeating every analysis and numerical result of an original paper is a much stronger claim, which this project should not make casually.

For example, a higher fitted sleep sigma is related to the earlier finding of faster direction-related activity during slow-wave sleep. It is not the same measurement as the original study’s speed analysis. The numerical ratios should not be treated as interchangeable.

A sensible reading order is:

1. [Taube and colleagues, 1990](https://doi.org/10.1523/JNEUROSCI.10-02-00420.1990): what direction preference means experimentally.
2. [Zhang, 1996](https://pmc.ncbi.nlm.nih.gov/articles/PMC6578512/): how a circuit might maintain and move a direction pattern.
3. [Peyrache and colleagues, 2015](https://pubmed.ncbi.nlm.nih.gov/25730672/): activity across wake and sleep.
4. [Chaudhuri and colleagues, 2019](https://www.nature.com/articles/s41593-019-0460-x): the closest link between recovered organization and attractor questions.

**Interview sentence:** “My contribution is a tested analysis workflow and a careful account of what its outputs establish. The broader compass and attractor ideas come from prior research.”

## 27. What are the biggest unanswered questions?

The most important uncertainty is whether the sleep result reflects **a changing internal direction**, **a changing relationship between direction and spikes**, or both.

Imagine a radio broadcasting the same song in two rooms. In one room, the loudspeaker crackles and its volume fluctuates. A listener could mistakenly conclude that the song itself changed. In your project, the internal direction is like the song; the spike pattern is the signal through which you infer it.

The analogy is limited, but the distinction is exact. The model learns cell-rate charts in wake and carries them into sleep. If sleep changes a cell’s strength, preference, or tendency to burst, the old chart may interpret those changes as direction movement.

Other limitations matter too. The picture-making step can stretch some angles more than others. Smoothing can erase abrupt changes. The loop test depends on how points are prepared and filtered. Camera matching can be unreliable near missing tracking. Cells can share unexplained bursts, violating the simple count model. A narrow probability distribution can therefore look more certain than the real evidence warrants.

Your model also has no explicit option meaning “these spikes currently do not resemble any normal compass pattern.” It must distribute probability over its angle choices. That is a serious limitation if you want to measure activity moving away from the usual family of patterns.

Different alternatives answer different problems. Allowing all cells’ rates to rise and fall together could handle shared changes in strength. Allowing occasional sudden resets could handle abrupt direction changes. Adding a measure of departure from the usual pattern would help investigate recovery.

No alternative automatically solves everything. Each adds choices that must be tested on data withheld from fitting and on simulations where the truth is known.

**Interview sentence:** “The current result is a difference in what the model needs to explain the recordings. My next step is to determine which underlying changes could produce that difference.”

Evidence: [wake uncertainty and simple rate correction](../docs/results/validation/real.json); assumptions in [decode.py:98](../src/hdcompass/decode.py#L98).

## 28. How does this connect to Emily Towner’s work?

The connection starts with a general question: **how does a brain maintain an internal condition, and what makes that condition change?** In your project the candidate condition is a represented direction. In another project it could be a belief, interpretation, expectation, or emotional condition.

These are possible connections, not claims that all those quantities use a compass ring. A direction wraps around after a full turn. Trust, threat expectation, and reward value do not automatically have that structure.

Dr. Towner’s public Caltech profile lists work in computational neuroscience of social media and emotion. A published study she coauthored examines reward seeking and learning after short-term social isolation. Its computational analysis separates how estimated values change with feedback from how those values influence choices. [Caltech profile](https://www.hss.caltech.edu/people/emily-towner); [Tomova, Towner and colleagues, 2025](https://orca.cardiff.ac.uk/id/eprint/180712/1/s44271-025-00306-6.pdf).

Here is the overlap in plain English. A person can make a different choice because their expectations changed, or because the same expectations now lead to more variable choices. Likewise, your spike recordings can change because the internal direction changed, or because the same internal direction now produces different firing.

Both problems require separating **what is happening inside the model** from **how that hidden process appears in the measurements**. The phrase “hidden state” simply names a quantity you estimate rather than directly observe. In your project, that quantity is the internal angle.

You told me she specifically identified attractor dynamics as an overlap. That is a strong reason to discuss persistence, disruption, and recovery. The public material checked here does not establish exactly which current attractor project she meant. Do not assume her published reward study itself demonstrated a ring attractor.

A useful question for the interview is: **“In the attractor project you mentioned, what is supposed to persist, and what observation would show that it recovers after being disturbed?”**

Your value in that discussion is a concrete example of how to infer a hidden process, check the estimate, and avoid confusing measurement changes with changes in the process itself.

## 29. What could an attractor mean in a human task?

Consider a hypothetical experiment. A person reads messages whose meaning is ambiguous. After one sequence of reassuring messages, they tend to interpret a neutral message as friendly. After another sequence, they interpret the same message as threatening.

This is a teaching example, not a description of Dr. Towner’s current experiment. It lets us ask how an interpretation might persist and what would change it.

Imagine two possible resting tendencies: a relatively trusting interpretation and a relatively wary one. A small conflicting message might briefly shift the response, after which the previous tendency returns. A stronger or longer sequence might cause a lasting switch.

That behavior could be compatible with two attractors. The bowl analogy now has two valleys. A small push keeps the system in the same valley; a large enough push can move it into the other one.

But the same broad pattern could have other explanations. The person might simply update beliefs slowly. They might repeat the previous response out of habit. They might be tired, distracted, or responding to a cue the researcher did not measure.

To make the attractor explanation useful, write down a prediction that distinguishes it from these alternatives. For example: after a weak conflicting cue ends, does the response reliably return toward the earlier tendency even when the later evidence is held the same? How does that depend on cue strength and prior history?

Randomize the order of conditions, compare multiple cue strengths, and test predictions on sequences not used to fit the model. A model that only explains the exact sequence used to build it has not yet shown that it captures the relevant process.

**How your project helps:** it teaches you to separate the internal quantity from the noisy observation and to ask whether persistence comes from the proposed mechanism or from inputs and analysis choices.

**Interview sentence:** “I would transfer the questions about persistence and recovery. I would first establish what kind of state fits your task, rather than assume it has a circular structure.”

For a classical decision-making example, see [Wang, 2002](https://pubmed.ncbi.nlm.nih.gov/12467598/).

## 30. What experiment would test attraction more directly?

Return to the activity hill from lesson 8. Your current decoder estimates where its center might be. A stronger attractor investigation would also ask whether a damaged hill repairs itself.

First, learn what usual heading-related patterns look like using one part of the data. For a new pattern, find the closest usual pattern and measure the remaining difference. In plain terms: **how unusual is the shape, after allowing the represented heading to vary?**

This is different from distance to the center of the two-dimensional plot. The plotting method can distort distances. A better starting point is the original prepared cell-activity table, with careful checks of how preparation affects the measurement.

Then examine moments when the activity departs from the usual pattern. Does the departure shrink afterward? Does the estimated direction remain near its shifted value while the shape recovers? Those are the two kinds of movement distinguished in lesson 7.

A trap remains. If you select moments only because their measured error is unusually large, the next measurement will often be smaller even without any restoring mechanism. Random noise alone can create that appearance. Researchers call this **regression to the mean**. Your comparison data must go through the same selection rule and processing.

A controlled disruption would be stronger evidence: change the direction position in one condition and disrupt the pattern’s shape in another, then observe what happens after the imposed change ends. Existing recordings may not contain such an intervention, and new experiments require appropriate expertise and resources.

Even clear recovery would not automatically locate the mechanism in the recorded cells. Inputs from another area might restore the pattern. Additional recordings or interventions would help separate those possibilities.

**Interview proposal:** “I would add a measurement of departure from normal heading patterns and test recovery against matched noise and smoothing controls. If an intervention is available, I would distinguish a shift in direction from a disruption of pattern shape.”

Relevant precedents: [Chaudhuri and colleagues, 2019](https://www.nature.com/articles/s41593-019-0460-x) and [Kim and colleagues, 2017](https://doi.org/10.1126/science.aal4835).

## 31. What is a realistic follow-up you could do first?

A practical first project is to ask whether changes in firing can fool the decoder into reporting faster movement. You can begin with artificial recordings, so no new animal experiment is required to establish the basic issue.

Create four situations:

| Situation | Does true direction movement change? | Does firing for a given direction change? |
|---|---|---|
| A | No | No |
| B | No | Yes |
| C | Yes | No |
| D | Yes | Yes |

In B, keep the same angle path as A but change how the cells express it. You could lower some cells’ rates, add shared bursts, or add quiet intervals. Start with one change at a time so you can identify its effect.

Run the current decoder on all four situations. If sigma rises in B, you have demonstrated a false movement interpretation under that tested condition. If sigma rises appropriately in C, you have shown that it can detect a real movement change. D asks whether it can still do so when both causes are present.

Repeat with many random seeds and report how often each outcome occurs. Match recording duration and cell count so those differences do not explain the result. Keep some artificial recordings aside for final evaluation.

Then compare a modestly improved model that allows shared firing strength to change. It should reduce false detections in B without erasing real movement changes in C. A model that explains everything by changing firing could hide the very movement you want to measure.

Only after these checks would you interpret changes on unused real recordings more confidently. The result could be positive or negative: discovering that the available data cannot separate the causes is still useful, because it identifies the additional measurement needed.

**Connection to Towner:** the same experimental logic can test whether changing behavior reflects changed internal beliefs or a changed relationship between beliefs and responses. The details would depend on her task and data.

**One-sentence proposal:** “I want to establish when a model can distinguish a changing internal state from a changing way of observing that state.”

Starting code: [synth.py:31](../src/hdcompass/synth.py#L31) and [decode.py:176](../src/hdcompass/decode.py#L176).

## 32. Answer the difficult interview questions plainly

**“Did you prove a ring attractor?”**

“No. I recovered useful direction information and tested for loop organization. The decoder estimates movement around a circle. Showing attraction would additionally require evidence that disturbed activity returns toward the normal family of patterns.”

**“Why is your project relevant to attractor dynamics?”**

“It provides a way to estimate a candidate internal state from noisy recordings and compare its behavior across conditions. It also makes clear which missing measurement matters: recovery after a disturbance.”

**“Why does larger sigma not mean weaker attraction?”**

“Sigma controls allowed movement around the circle in my model. Attraction concerns return toward the circle after a pattern disturbance. A system could move quickly around the circle and still repair its pattern strongly.”

**“What if the cells simply fire differently in sleep?”**

“That is a serious alternative. The decoder carries wake firing charts into sleep. I would test artificial recordings with unchanged true angles and changed firing, then check whether the decoder falsely reports faster movement.”

**“Why bother with the camera if you call the method spike-based?”**

“The main organization and tuning charts use the spikes. The camera provides an independent wake reference for interpreting and checking the recovered angle, and it trains a separate comparison method. Tracking availability also helps define usable wake time.”

**“What is your strongest result?”**

“The higher fitted slow-wave-sleep sigma repeated in 21 of 22 external sessions using preset analysis choices. I would describe that as a repeatable model result, while keeping its biological cause open.”

**“What is the main weakness of your uncertainty estimate?”**

“In the camera-trained held-out wake check, nominal 90% regions covered the reference only about 64% of the time. The model was more certain than that comparison justified.”

**“What if my project does not involve a circle?”**

“The transferable part is separating the internal process, its change over time, and the measurements. I would use the structure appropriate to your task, perhaps two stable interpretations or a gradually changing value.”

Practice each answer aloud. If a phrase feels unnatural, replace it with the explanation you would give a friend. The goal is to know what you mean, not to sound technical.

## 33. Your project explanation and where to look next

Here is a short explanation you can actually say:

> “I study the brain’s internal compass using recordings from direction-related cells. Each short time window gives me a pattern of spike counts. I ask whether those patterns form a loop, then estimate a direction from the pattern without using the tracked heading to teach the main method.
>
> “I use neighboring times to help with noisy counts and compare the estimates with recorded heading during wake. I then apply the wake firing relationships during sleep. The model usually needs to allow more movement during slow-wave sleep, and that difference repeats across recordings.
>
> “The attractor question is what keeps the compass pattern organized. My current analysis does not directly test how a disrupted pattern recovers. I would like to add that test and separate real changes in the internal direction from changes in how cells express it. That is the connection I wanted to explore with the attractor work you mentioned.”

Keep these source locations nearby when you study:

| Question | File and starting function |
|---|---|
| Where do spikes and tracking enter? | [datasets.py:54](../src/hdcompass/datasets.py#L54), `load_mouse32` |
| How are rows counted and adjusted? | [features.py:8](../src/hdcompass/features.py#L8), `bin_counts`; line 44, `population_rates` |
| How is a loop tested? | [topology.py:29](../src/hdcompass/topology.py#L29), `h1_persistence`; line 95, `shuffle_null` |
| How are the picture and angle made? | [manifold.py:11](../src/hdcompass/manifold.py#L11), `embed`; line 46, `ring_angle` |
| How are cell-rate charts learned? | [tuning.py:10](../src/hdcompass/tuning.py#L10), `fit_tuning` |
| How are probabilities and sigma calculated? | [decode.py:98](../src/hdcompass/decode.py#L98), `forward_backward`; line 176, `fit_sigma` |
| Where are the reported numbers? | [Mouse32](../docs/results/mouse32_frozen/report.json), [validation](../docs/results/validation/real.json), [22-session summary](../docs/results/dandi000939/summary.json) |

Pynapple stores spike lists, timed values, and recording intervals, and helps estimate tuning. It does not implement every analysis: other libraries handle the picture, loop calculation, and decoder. The [Pynapple note](pynapple-in-hdcompass.md) explains that division of work.

For further lookup, keep the [complete technical research companion](hdcompass-research.pdf). This plain-English guide is the starting point; that companion is a reference when you want additional derivations and the broader file audit.
