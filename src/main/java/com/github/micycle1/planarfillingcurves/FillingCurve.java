package com.github.micycle1.planarfillingcurves;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.function.DoubleBinaryOperator;

import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.Geometry;
import org.locationtech.jts.geom.GeometryFactory;
import org.locationtech.jts.geom.LineString;

/**
 * Grows a curve until it fills a planar region at an even spacing, without ever
 * crossing itself.
 * <p>
 * A 2D specialisation of Noma, Sell&aacute;n, Sharp, Singh and Jacobson,
 * <i>Surface-Filling Curve Flows via Implicit Medial Axes</i>, ACM Trans. Graph.
 * 43(4), 2024.
 *
 * <pre>{@code
 * FillingCurve f = new FillingCurve(polygon, 8);
 * f.run(200);                   // or f.step() once per frame
 * Geometry curve = f.getCurve();
 * }</pre>
 *
 * All settings may be changed between steps. Not thread-safe.
 */
public final class FillingCurve {

	private static final double SHRINK = 0.8;
	private static final int MAX_BACKTRACKS = 11; // down to a tenth of the full step
	private static final int MAX_LOCAL_BACKTRACKS = 60;
	/** Table 2 of the paper: converged when the mean move per node is below this many radii. */
	private static final double CONVERGED = 3e-4;

	/**
	 * What one step did.
	 *
	 * @param iteration steps taken so far, this one included
	 * @param energy    curve length plus weighted medial-axis energy, before the step
	 * @param meanMove  mean distance per free node that the step called for, before
	 *                  backtracking
	 * @param fraction  how much of that could be taken without a crossing, averaged
	 *                  over nodes; 0 if none could, and the curve is unchanged
	 * @param nodes     nodes in the curve after the step
	 */
	public record Step(int iteration, double energy, double meanMove, double fraction, int nodes) {
	}

	private final Energy.Workspace workspace = new Energy.Workspace();
	private final GeometryFactory factory;
	private final Network.Walls outline; // walls before division
	private Network net;
	private double dividedAt = Double.NaN; // segment length that `net` was last prepared for
	private int iteration;

	private double radius;
	private double segmentLength; // 0: derive from radius
	private double maxRadius; // 0: derive from radius
	private double p = 2, q = 2;
	private double bending;
	private double alignment;
	private VectorField field;
	private DoubleBinaryOperator density;

	/** Fills each polygon of a domain with a closed curve grown from a small seed at its middle. */
	public FillingCurve(Geometry domain, double radius) {
		this(domain, NetworkBuilder.seed(domain, radius), radius);
	}

	/**
	 * Grows a given curve.
	 *
	 * @param domain Polygon or MultiPolygon to stay inside, holes included; null for
	 *               the open plane, where the curve grows for as long as you step it
	 * @param curve  any linework, open or closed, in one piece or several (a polygon
	 *               counts as its rings). It must lie inside the domain and not cross
	 *               itself. Lines that share a vertex are joined there for good. The
	 *               loose ends of an open line retract as it grows, so pin them, or
	 *               at least don't start from a straight one, which has no side to
	 *               grow to and only shortens.
	 * @param radius target distance from the curve to its medial axis: neighbouring
	 *               strands settle around twice this far apart
	 * @param pins   curve vertices to hold still. A pin may lie on the domain's
	 *               boundary, which is how to make a path enter at one point of a
	 *               shape and leave at another.
	 */
	public FillingCurve(Geometry domain, Geometry curve, double radius, Coordinate... pins) {
		setRadius(radius);
		factory = curve.getFactory();
		net = NetworkBuilder.build(domain, curve, pins);
		outline = net.walls;
		final Coordinate crossing = Crossings.first(net);
		if (crossing != null) {
			throw new IllegalArgumentException("curve crosses itself or the domain's boundary near " + crossing);
		}
	}

	/** For tests. */
	FillingCurve(Network net, double radius) {
		setRadius(radius);
		factory = new GeometryFactory();
		this.net = net;
		outline = net.walls;
	}

	/** For tests: takes the network's current resolution to be the right one. */
	FillingCurve resume() {
		dividedAt = segmentLength();
		return this;
	}

	/** One iteration of the flow: descend the energy, back off until nothing crosses, redivide the curve. */
	public Step step() {
		prepare();
		final Energy.Descent d = Energy.descend(net, params(), workspace);

		int free = 0;
		double sum = 0;
		for (int i = net.walls.count; i < net.n; i++) {
			if (!net.fixed[i]) {
				free++;
				sum += Network.norm(d.dx()[i], d.dy()[i]);
			}
		}
		final double meanMove = free == 0 ? 0 : sum / free;
		iteration++;

		double fraction = backtrackTogether(d);
		if (fraction == 0) {
			fraction = backtrackLocally(d);
		}
		return new Step(iteration, d.energy(), meanMove, fraction, nodeCount());
	}

	/** The paper's line search (section 3.3.1): one step size for all, reduced until nothing crosses. */
	private double backtrackTogether(Energy.Descent d) {
		final double[] t = new double[net.n];
		double step = 1;
		for (int k = 0; k < MAX_BACKTRACKS; k++, step *= SHRINK) {
			Arrays.fill(t, step);
			final Move m = new Move(d, t);
			if (!Crossings.anyThroughWalls(net, m.x, m.y) && !Crossings.any(m.result())) {
				net = m.result();
				return step;
			}
		}
		return 0;
	}

	/**
	 * Not in the paper. With one step size for all, two strands about to touch hold
	 * back the entire curve, by more at every step: the flow freezes, and the
	 * original program aborts. So past a point, hold back only what's in the way.
	 *
	 * @return mean step size
	 */
	private double backtrackLocally(Energy.Descent d) {
		final double h = segmentLength();
		final double[] t = new double[net.n];
		Arrays.fill(t, 1);
		for (int k = 0; k < MAX_LOCAL_BACKTRACKS; k++) {
			final Move m = new Move(d, t);
			final int[] throughWalls = Crossings.throughWalls(net, m.x, m.y);
			for (int i : throughWalls) {
				t[i] /= 2;
			}
			if (throughWalls.length > 0) {
				continue;
			}
			final List<Coordinate> crossings = Crossings.all(m.result());
			if (crossings.isEmpty()) {
				net = m.result();
				double sum = 0;
				for (int i = m.first; i < t.length; i++) {
					sum += t[i];
				}
				return sum / (t.length - m.first);
			}
			// a widening neighbourhood, by where nodes are now or would have gone
			final double reach = (2 + k / 6.0) * h, reach2 = reach * reach;
			for (int i = m.first; i < t.length; i++) {
				for (Coordinate c : crossings) {
					if (within(net.x[i], net.y[i], c, reach2) || within(m.x[i], m.y[i], c, reach2)) {
						t[i] /= 2;
						break;
					}
				}
			}
		}
		return 0;
	}

	private static boolean within(double x, double y, Coordinate c, double reach2) {
		final double dx = x - c.x, dy = y - c.y;
		return dx * dx + dy * dy < reach2;
	}

	/** The current curve displaced by d, each node scaled by its t. */
	private final class Move {
		final int first = net.walls.count;
		final double[] x = net.x.clone(), y = net.y.clone();
		private Network result;

		Move(Energy.Descent d, double[] t) {
			for (int i = first; i < net.n; i++) {
				x[i] += t[i] * d.dx()[i];
				y[i] += t[i] * d.dy()[i];
			}
		}

		Network result() {
			if (result == null) {
				result = Remesher.remesh(at(x, y), segmentLength());
			}
			return result;
		}
	}

	/**
	 * Steps until the curve settles by the paper's measure, can't move, or has taken
	 * {@code maxSteps}. Expect to use all of them: it goes on fidgeting, as redividing
	 * nudges it, at some 0.3% of the radius per step. It has visibly settled a few
	 * dozen steps after it fills the domain.
	 *
	 * @return the last step taken, or null if maxSteps is zero
	 */
	public Step run(int maxSteps) {
		Step s = null;
		for (int i = 0; i < maxSteps; i++) {
			s = step();
			if (s.fraction == 0 || s.meanMove < CONVERGED * radius) {
				break;
			}
		}
		return s;
	}

	/** Brings the network's resolution into line with the current segment length. */
	private void prepare() {
		final double h = segmentLength();
		if (h == dividedAt) {
			return;
		}
		dividedAt = h;
		final Network n = net.withWalls(outline.split(2 * h));
		final Network remeshed = Remesher.remesh(n, h);
		// collapsing can cut a corner off a coarse input, and so cross something; dividing can't
		net = Crossings.any(remeshed) ? Remesher.divide(n, h) : remeshed;
	}

	private Network at(double[] x, double[] y) {
		final Network out = new Network(net.walls, net.n, net.m);
		for (int i = net.walls.count; i < net.n; i++) {
			out.addNode(x[i], y[i], net.fixed[i]);
		}
		for (int s = 0; s < net.m; s++) {
			out.addSegment(net.a[s], net.b[s], net.chain[s]);
		}
		out.minSegments = net.minSegments;
		return out;
	}

	private Energy.Params params() {
		return new Energy.Params(radius, maxRadius(), p, q, bending, alignment, field, density);
	}

	private int nodeCount() {
		return net.n - net.walls.count;
	}

	/**
	 * The curve as it stands: a LinearRing if it is one loop, a LineString if one
	 * open line, else a MultiLineString. The boundary isn't included.
	 */
	public Geometry getCurve() {
		final List<LineString> lines = getLines();
		return lines.size() == 1 ? lines.get(0) : factory.createMultiLineString(lines.toArray(new LineString[0]));
	}

	/** The parts of the curve: closed ones as LinearRings, others as LineStrings. */
	public List<LineString> getLines() {
		final List<LineString> out = new ArrayList<>();
		for (int[] path : net.chains(net.incidence())) {
			final Coordinate[] cs = new Coordinate[path.length];
			for (int i = 0; i < path.length; i++) {
				cs[i] = new Coordinate(net.x[path[i]], net.y[path[i]]);
			}
			out.add(path[0] == path[path.length - 1] ? factory.createLinearRing(cs) : factory.createLineString(cs));
		}
		return out;
	}

	public double getRadius() {
		return radius;
	}

	/** Changes the target spacing. Segment length and maximum radius follow, unless set explicitly. */
	public FillingCurve setRadius(double radius) {
		this.radius = positive(radius, "radius");
		return this;
	}

	/**
	 * The curve's resolution, h: its segments are kept between h and 2h long. Keep it
	 * below radius / 2.5; larger is faster. Default is pi * radius / 20.
	 */
	public FillingCurve setSegmentLength(double h) {
		segmentLength = positive(h, "segment length");
		return this;
	}

	private double segmentLength() {
		return segmentLength > 0 ? segmentLength : Math.PI * radius / 20;
	}

	/**
	 * Caps how much open space a strand can sense, r<sub>max</sub>. From 2 to 10
	 * radii, lower means fewer wriggles; past 10 it matters little. Default is 5
	 * radii.
	 */
	public FillingCurve setMaxRadius(double maxRadius) {
		this.maxRadius = positive(maxRadius, "max radius");
		return this;
	}

	private double maxRadius() {
		return maxRadius > 0 ? maxRadius : 5 * radius;
	}

	/**
	 * Exponents of the length and medial-axis terms, both 2 by default. Both must
	 * exceed 1; p from 1.25 to 3 and q from 1.5 to 8 are known to behave. Lower p and
	 * higher q make for rounder bends. Other than at 2, the spacing drifts from
	 * {@code radius} (raising either packs strands closer) and depends on segment
	 * length.
	 */
	public FillingCurve setPowers(double p, double q) {
		if (!(p > 1 && q > 1) || Double.isInfinite(p) || Double.isInfinite(q)) {
			throw new IllegalArgumentException("p and q must exceed 1");
		}
		this.p = p;
		this.q = q;
		return this;
	}

	/**
	 * Penalises bending, for longer, smoother strands, also set further apart. The
	 * paper uses weights from 10 to 1000; 0 turns it off. Weights much over 100 will
	 * shrink a small loop to nothing, the default seed included, before it can grow:
	 * let it grow first.
	 */
	public FillingCurve setBending(double weight) {
		if (!(weight >= 0)) {
			throw new IllegalArgumentException("weight must not be negative");
		}
		bending = weight;
		return this;
	}

	/**
	 * Pulls strands parallel to a field; weight 0 turns it off. For unit vectors the
	 * paper uses weights from 0.5 to 1. Around 3 follows the field more closely; from
	 * 10 or so, strands spread well beyond the target spacing.
	 */
	public FillingCurve setAlignment(VectorField field, double weight) {
		if (!(weight >= 0) || weight > 0 && field == null) {
			throw new IllegalArgumentException("need a field, and a weight that isn't negative");
		}
		this.field = field;
		alignment = weight;
		return this;
	}

	/**
	 * Varies the density over the plane: a positive multiplier on the medial-axis
	 * weight, alpha. The local radius goes as 1 / sqrt(density). Null for uniform.
	 */
	public FillingCurve setDensity(DoubleBinaryOperator density) {
		this.density = density;
		return this;
	}

	/**
	 * Varies the radius over the plane: {@link #setDensity} in more convenient units.
	 * Set the overall radius near the smallest value the function takes, so that the
	 * default resolution suits it.
	 */
	public FillingCurve setLocalRadius(DoubleBinaryOperator localRadius) {
		return setDensity(localRadius == null ? null : (x, y) -> {
			final double ratio = radius / localRadius.applyAsDouble(x, y);
			return ratio * ratio;
		});
	}

	private static double positive(double v, String what) {
		if (!(v > 0) || Double.isInfinite(v)) {
			throw new IllegalArgumentException(what + " must be positive");
		}
		return v;
	}

	Network network() {
		prepare();
		return net;
	}

	Energy.Params parameters() {
		return params();
	}
}
