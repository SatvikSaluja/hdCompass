# Lesson 3 quick note · What is a threshold?

A **distance threshold** is the longest distance at which you are allowed to connect two dots. If the threshold is **1.00**, two dots exactly 1.00 unit apart get an edge. Dots 1.20 units apart do not.

In our picture, the same six dots sit at the corners of a hexagon. The dots stay still. We change only the maximum length of an allowed connection.

| Distance threshold | Which dots can connect? | What do you see? |
|---|---|---|
| 0.90 | Even the nearest dots are too far apart. They are 1.00 unit apart. | Six separate dots |
| 1.00 | Nearest neighbors now qualify. | Six edges forming a loop |
| 1.10 | The same neighbors qualify. All other pairs are farther than 1.10. | The same loop |
| About 1.73 (exactly √3) | Pairs with one corner between them also qualify. The new edges allow filled triangles. | The original hole is filled |

The middle panel uses **1.00**. Choosing **1.10** would draw the same edges in this ideal example. The last critical distance is √3 ≈ 1.73205, displayed as **1.73** after rounding.

Here, distance means how far apart **dots representing neural activity patterns** are. The numbers are toy distance units.

[See the distance-threshold diagram](lesson-03-figures/02-distance-thresholds.png) · [Return to the illustrated lesson](lesson-03-topology.html)
