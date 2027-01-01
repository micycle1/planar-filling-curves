[![](https://jitpack.io/v/micycle1/planar-filling-curves.svg)](https://jitpack.io/#micycle1/planar-filling-curves)

# Planar Filling Curves

Evenly spaced curves that grow to fill 2D shapes, in Java.

![Eight filled shapes, each showing a different setting](gallery.png)

## Overview

*Planar Filling Curves* fills a shape with a winding curve that never crosses itself. The curve starts as a small loop and lengthens step by step, folding back and forth until the shape is full. It can also be grown from your own linework, such as a path that enters a shape at one point and leaves at another.

The library is a 2D port of [Surface-Filling Curve Flows via Implicit Medial Axes](https://www.dgp.toronto.edu/projects/surface-filling-curves/) by *Noma et al.*, based on the authors' [C++ implementation](https://github.com/yutanoma/surface-filling-curve-flows).

The *medial axis* of a curve is the set of points midway between its strands. If every strand is the same distance from the medial axis, then the strands are evenly spaced. Computing the axis itself is awkward, so the paper measures this distance indirectly. Each step works as follows:

1. At each point on the curve, the largest empty disc that touches the curve there is found on either side. Its radius is the distance to the medial axis.
2. The curve is moved to lower an energy that penalises both large discs and overall length. Large discs draw the curve into open space, while the length term stops strands from packing too tightly.
3. If the move would cause a crossing, it is shortened until it doesn't.
4. The curve is divided again to keep its segments a similar length.

### Features

* Supports polygons with holes, multipolygons, and growth without a boundary
* Open, closed and branching curves
* Pinned points, including on the boundary
* Spacing that varies across the shape
* Alignment with a vector field
* [JTS](https://github.com/locationtech/jts) geometry as input and output

## Quick Start

```java
Geometry polygon = ...
double radius = 8; // half the distance between strands

FillingCurve filler = new FillingCurve(polygon, radius);
filler.run(150); // up to 150 steps
Geometry curve = filler.getCurve();
```

To animate the process, call `filler.step()` once per frame.

A starting curve can be given too. Here, a path is pinned at both ends to the polygon's boundary:

```java
Coordinate in = ...
Coordinate out = ...
LineString path = ... // from in to out, with at least one bend

FillingCurve filler = new FillingCurve(polygon, path, radius, in, out);
```

[`Gallery.java`](src/test/java/com/github/micycle1/planarfillingcurves/Gallery.java) contains the code for each of the pictures above.

## Options

Options can be changed between steps. Distances are in the units of the input geometry.

| Method | Default | Description |
| --- | --- | --- |
| `setRadius(radius)` | | Neighbouring strands settle about 2 × `radius` apart, and the same distance from the boundary. |
| `setLocalRadius((x, y) -> ...)` | | Vary the radius across the shape. |
| `setAlignment((x, y) -> ..., weight)` | | Align strands with a vector field, given as JTS `Vector2D`s. Weights of 1 to 5 work well. |
| `setBending(weight)` | 0 | Penalise bending, giving longer, smoother strands that are further apart. Try 5 to 100. |
| `setPowers(p, q)` | (2, 2) | Exponents of the length and medial axis terms. A lower `p` and higher `q` give rounder bends, such as (1.5, 4). |
| `setSegmentLength(length)` | 0.16 × `radius` | Resolution of the curve. Larger values are faster, up to about 0.4 × `radius`. |
| `setMaxRadius(radius)` | 5 × `radius` | How far a strand can sense open space. Lower values give fewer wriggles. |

### Tips

* To fill closer to the edge, pass `polygon.buffer(radius)`. The outer strands then lie one radius inside the original outline.
* For longer sweeps, start with a large radius and some bending, then reduce the radius as the curve grows.
* To grow without a boundary, pass `null` as the domain along with a starting curve.
* The ends of an open line retract unless they're pinned.
* A loop needs room to turn, so it will shrink to almost nothing in a shape that is only a few radii wide.

## Differences from the original

Working in the plane removes the need for a surface mesh: paths between points are straight lines, and polygon boundaries take the place of mesh boundaries. There are also a few deliberate changes:

* When two strands almost touch, only the part of the curve near them is held back. The original shortens the step for the whole curve, which can bring growth to a halt.
* Energies are measured relative to the radius, so results don't depend on the units of the input.
* The default starting curve is a small loop in the middle of each polygon, rather than a mesh triangle.

The rest of the algorithm is unchanged, and is tested against output from the C++ version.
