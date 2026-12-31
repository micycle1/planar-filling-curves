# planar-filling-curves

Grows a curve until it fills a 2D shape at an even spacing, never crossing itself. Java 17+, on
[JTS](https://github.com/locationtech/jts) geometry.

It is a port of [Surface-Filling Curve Flows via Implicit Medial Axes](https://www.dgp.toronto.edu/projects/surface-filling-curves/)
(Noma, Sellán, Sharp, Singh, Jacobson; SIGGRAPH 2024) from [the authors' C++](https://github.com/yutanoma/surface-filling-curve-flows),
cut down from surfaces to the plane.

![Gallery](gallery.png)

```java
FillingCurve f = new FillingCurve(polygon, 8);   // any valid Polygon or MultiPolygon, holes and all
f.run(150);
Geometry curve = f.getCurve();                   // a LinearRing here
```

To animate, call `step()` once a frame instead:

```java
f.step();
for (LineString line : f.getLines()) {
    beginShape();
    for (Coordinate c : line.getCoordinates()) vertex((float) c.x, (float) c.y);
    endShape();
}
```

[`Gallery.java`](src/test/java/com/github/micycle1/planarfillingcurves/Gallery.java) has the code for each picture above.

## Settings

Everything can be changed between steps. Lengths are in your drawing's units; the other numbers don't depend on them.

| | |
|---|---|
| `radius` | Neighbouring strands settle about **2 × radius** apart. They keep the same distance from walls. |
| `new FillingCurve(domain, curve, radius, pins...)` | Start from your own linework: open, closed, several pieces, or branching. Pinned vertices stay put, and may be on the boundary, for a path that enters and leaves. |
| `setLocalRadius((x, y) -> ...)` | Spacing that varies over the plane. |
| `setAlignment((x, y) -> vector, weight)` | Strands follow a vector field. Try 1 to 5. |
| `setBending(weight)` | Longer, smoother, wider-set strands. Try 5 to 100. |
| `setPowers(p, q)` | Rounder bends with low p, high q: try (1.5, 4). |
| `setSegmentLength(h)` | Resolution, by default 0.16 × radius. At 0.3 × radius it runs about twice as fast. |
| `setMaxRadius(r)` | How far a strand senses open space, by default 5 × radius. |

Some recipes:

- **Closer to the edge:** pass `polygon.buffer(radius)`; the outer strands then sit one radius inside the original outline.
- **Bigger sweeps, fewer kinks:** start with a large radius and some bending, and step the radius down as it goes (the paper's figure 25).
- **No boundary:** pass `null` for the domain and stop when you like the look of it.

Worth knowing:

- A loop needs room to turn. In a domain only a few radii wide it shrinks to a speck, silently.
- An open line's loose ends retract, so pin them. A straight, unpinned one only gets shorter.
- Speed: a 1000 × 1000 square at radius 10 is 21,000 nodes, and takes about 5 s for 120 steps on four cores.

## What changed from the original

The algorithm is the same: implicit medial axis by tangent discs, quadratic energy, one Newton step, backtracking, remeshing.
In the plane much of the machinery falls away:

- Geodesics are straight lines, so there is no mesh, tracing, or MMP. The rigid transforms of eq. 3 cancel.
- With the default powers and no vector field, x and y decouple: one n × n sparse solve instead of 3n × 3n.
- Derivatives are written out, so no autodiff.
- Polygon rings take the place of mesh boundaries. They are subdivided to the curve's resolution, since the discs only see nodes.
- The geodesic medial axis is gone. It stops discs leaking between nearby sheets of a surface; here the walls do that.

Three deliberate differences:

- **Jams.** The original uses one step size for the whole curve, so two strands almost touching can stall everything (and
  after 100 tries it falls off the end of a function and aborts). Here, once the shared step is down to a tenth, only the
  nodes near the contact are held back.
- **Units.** Energies are computed in units of the radius. This makes no difference at p = q = 2. At other powers the
  original's result depends on whether you draw in pixels or metres.
- **Seed.** With no starting curve, the original uses a mesh triangle. This uses a small egg in the middle of each polygon.

Where paper and code disagree, this follows the code: for q ≠ 2 the two disc radii are combined before taking the power, and
the alignment term penalises each end's vector separately, so a field's sign doesn't matter.

## Tests

`mvn test`. `ReferenceTest` compares the port with the C++ run on flat meshes, over ten cases: disc radii and descent
direction at each node, and the state after each step, agree to 10⁻⁶ radii. Left to run freely for up to 58 steps, it keeps
the same nodes to within 10⁻³ radii.

## Licence

MIT, as the original.
