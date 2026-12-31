package com.github.micycle1.planarfillingcurves;

import java.util.Arrays;
import java.util.List;
import java.util.function.DoubleBinaryOperator;
import java.util.stream.IntStream;

import org.locationtech.jts.math.Vector2D;

/**
 * Curve length plus medial-axis energy (section 3.2), and the Newton direction
 * that descends it.
 * <p>
 * What the plane buys, relative to the surface version:
 * <ul>
 * <li>Unrolling a geodesic segment is the identity, so the rigid transforms
 * R<sub>i</sub>, Q<sub>i</sub> of eq. 3 cancel and the length term is just
 * |x<sub>i+1</sub> - x<sub>i</sub>|<sup>2</sup> / l<sub>i</sub>.
 * <li>With p = q = 2 and no alignment field, every term's Hessian is a multiple
 * of the 2x2 identity. x and y decouple: one n-by-n factorisation serves both,
 * instead of one of size 3n.
 * <li>All terms have short closed-form derivatives, so no autodiff; and for
 * p, q &gt; 1 all are convex, so no projection to keep the Hessian definite.
 * </ul>
 * Lengths are measured in units of the target radius throughout. At p = q = 2
 * that changes nothing; at other powers it stops the result depending on
 * whether the drawing is in pixels or metres.
 */
final class Energy {

	/** alpha * radius^2, from the reference code: the paper's empirical r = 1.68 / sqrt(alpha). */
	private static final double ALPHA = 4 / Math.sqrt(2);

	/** Shortest segment length, in radii, to take at face value. Only collapsing chains get near it. */
	private static final double TINY = 1e-6;

	/** Below this many free nodes, scheduling the disc queries costs more than it saves. */
	private static final int PARALLEL_THRESHOLD = 64;

	record Params(double radius, double maxRadius, double p, double q, double bending, double alignment, VectorField field,
			DoubleBinaryOperator density) {
	}

	/** Displacement per node, and the energy (in drawing units of length) before taking it. */
	record Descent(double[] dx, double[] dy, double energy) {
	}

	/** Storage owned by one FillingCurve. Geometry and coefficients are recomputed each step. */
	static final class Workspace {
		private final KdTree tree = new KdTree();
		private final TridiagonalLdl band = new TridiagonalLdl();
		private double[] lengths = {};
		private int[] unknown, offsets = {};
		private double[] nx, ny, weight, rMinus, rPlus, dx, dy;
		private double[] gx = {}, gy = {}, rhs = {};

		private void prepare(int n, int m) {
			if (lengths.length < m) {
				lengths = new double[Math.max(m, 2 * lengths.length)];
			}
			if (unknown == null || unknown.length < n) {
				final int capacity = unknown == null ? n : Math.max(n, 2 * unknown.length);
				unknown = new int[capacity];
				nx = new double[capacity];
				ny = new double[capacity];
				weight = new double[capacity];
				rMinus = new double[capacity];
				rPlus = new double[capacity];
				dx = new double[capacity];
				dy = new double[capacity];
			} else {
				// Only these three are accumulated. Free nodes overwrite both radii.
				Arrays.fill(nx, 0, n, 0);
				Arrays.fill(ny, 0, n, 0);
				Arrays.fill(weight, 0, n, 0);
			}
		}

		private void prepareGradients(int n, boolean coupled) {
			if (gx.length < n) {
				final int capacity = Math.max(n, 2 * gx.length);
				gx = new double[capacity];
				gy = new double[capacity];
			} else {
				Arrays.fill(gx, 0, n, 0);
				Arrays.fill(gy, 0, n, 0);
			}
			if (coupled && rhs.length < 2 * n) {
				rhs = new double[2 * gx.length];
			}
		}
	}

	private final Workspace work;
	private final Network net;
	private final Params par;
	private final double scale; // drawing units -> radii
	private final Network.Incidence inc;
	private final double[] lengths; // per segment, in drawing units

	private final int[] unknown; // node -> its index in the linear system, or -1
	private final int unknowns;
	private final boolean coupled;
	private final Ldl hessian;
	private final double[] gx, gy; // gradient, by unknown
	private double energy;

	// per node
	private final double[] nx, ny, weight;
	/** Disc radius on the side of -normal and +normal. */
	final double[] rMinus, rPlus;

	private Energy(Network net, Params par, Workspace work) {
		this.net = net;
		this.par = par;
		this.work = work;
		work.prepare(net.n, net.m);
		scale = 1 / par.radius;
		inc = net.incidence();
		lengths = work.lengths;
		for (int s = 0; s < net.m; s++) {
			lengths[s] = net.length(s);
		}
		unknown = work.unknown;
		coupled = par.p != 2 || par.q != 2 || par.alignment > 0;
		final List<int[]> chains = net.chains(inc);
		final boolean banded = !coupled && par.bending == 0;
		if (banded && work.offsets.length != chains.size() + 1) {
			work.offsets = new int[chains.size() + 1];
		}
		final int[] offsets = banded ? work.offsets : null;
		unknowns = number(chains, offsets);
		// A free junction is numbered after the chain ranges and couples them.
		if (offsets != null && offsets[chains.size()] == unknowns) {
			work.band.reset(offsets);
			hessian = work.band;
		} else {
			hessian = sparseHessian();
		}
		work.prepareGradients(unknowns, coupled);
		gx = work.gx;
		gy = work.gy;
		nx = work.nx;
		ny = work.ny;
		weight = work.weight;
		rMinus = work.rMinus;
		rPlus = work.rPlus;
	}

	private SparseLdl sparseHessian() {
		// Upper triangle for two endpoints per segment, then one block per free node.
		int capacity = coupled ? 10 * net.m + 3 * unknowns : 3 * net.m + unknowns;
		if (par.bending > 0) {
			// Six scalar blocks per bend, each diagonal even in a coupled system.
			capacity += (coupled ? 12 : 6) * net.m;
		}
		return new SparseLdl(coupled ? 2 * unknowns : unknowns, capacity);
	}

	static Descent descend(Network net, Params par) {
		return descend(net, par, new Workspace());
	}

	/** The first net.n displacements are valid until this workspace is used again. */
	static Descent descend(Network net, Params par, Workspace work) {
		final Energy e = new Energy(net, par, work);
		e.measure();
		e.addLength();
		if (par.bending > 0) {
			e.addBending();
		}
		e.addMedialAxis();
		return e.solve();
	}

	/** Normals, weights and medial discs only. */
	static Energy measured(Network net, Params par) {
		final Energy e = new Energy(net, par, new Workspace());
		e.measure();
		return e;
	}

	/**
	 * Numbers the free nodes along the curve, leaving junctions until last, to keep
	 * the factor sparse. Chains that have shrunk to a speck are left out, i.e.
	 * frozen: they won't grow back, and would end in division by zero.
	 */
	private int number(List<int[]> chains, int[] offsets) {
		Arrays.fill(unknown, 0, net.n, -1);
		int k = 0;
		for (int chain = 0; chain < chains.size(); chain++) {
			if (offsets != null) {
				offsets[chain] = k;
			}
			final int[] c = chains.get(chain);
			if (collapsed(c)) {
				continue;
			}
			for (int i : c) {
				if (!net.fixed[i] && unknown[i] == -1 && inc.degree(i) <= 2) {
					unknown[i] = k++;
				}
			}
		}
		if (offsets != null) {
			offsets[chains.size()] = k;
		}
		for (int i = net.walls.count; i < net.n; i++) {
			if (!net.fixed[i] && inc.degree(i) > 2) {
				unknown[i] = k++;
			}
		}
		return k;
	}

	private boolean collapsed(int[] c) {
		final double threshold = 1e-3 * par.radius;
		if (c.length == 2) {
			// A lone segment can only contribute a loose end here. Junctions are numbered separately.
			final int end = inc.degree(c[0]) == 1 ? c[0] : c[1];
			return inc.degree(end) == 1 && lengths[inc.seg()[inc.start()[end]]] < threshold;
		}
		// Find the first segment from the degree-two interior, avoiding a scan at a junction.
		int s = inc.seg()[inc.start()[c[1]]];
		if (net.a[s] != c[0] && net.b[s] != c[0]) {
			s = inc.other(c[1], s);
		}
		double sum = lengths[s];
		for (int i = 1; i < c.length - 1 && sum < threshold; i++) {
			s = inc.other(c[i], s);
			sum += lengths[s];
		}
		return sum < threshold;
	}

	private void measure() {
		for (int s = 0; s < net.m; s++) {
			final double len = lengths[s];
			if (len * scale < TINY) {
				continue; // no direction to speak of
			}
			final double tx = (net.x[net.b[s]] - net.x[net.a[s]]) / len, ty = (net.y[net.b[s]] - net.y[net.a[s]]) / len;
			for (int side = 0; side < 2; side++) {
				final int v = side == 0 ? net.a[s] : net.b[s];
				weight[v] += len / 2;
				nx[v] -= ty;
				ny[v] += tx;
				if (nx[v] * nx[v] + ny[v] * ny[v] < 1e-10) {
					// the tip of a closed fold: look along the strand instead of across it
					nx[v] -= .01 * tx;
					ny[v] -= .01 * ty;
				}
			}
		}
		final KdTree tree = work.tree;
		tree.rebuild(net.x, net.y, net.n);
		if (unknowns < PARALLEL_THRESHOLD) {
			for (int i = net.walls.count; i < net.n; i++) {
				measureDiscs(tree, i);
			}
		} else {
			IntStream.range(net.walls.count, net.n).parallel().forEach(i -> measureDiscs(tree, i));
		}
	}

	private void measureDiscs(KdTree tree, int i) {
		if (unknown[i] < 0) {
			return;
		}
		final double l = Math.sqrt(nx[i] * nx[i] + ny[i] * ny[i]);
		if (l > 0) {
			nx[i] /= l;
			ny[i] /= l;
		}
		rMinus[i] = MedialAxis.ballRadius(tree, net.x, net.y, i, -nx[i], -ny[i], par.maxRadius);
		rPlus[i] = MedialAxis.ballRadius(tree, net.x, net.y, i, nx[i], ny[i], par.maxRadius);
	}

	/** Eq. 5, generalised to |d|^p / l, plus the field-alignment term |d x X|^2 / l. */
	private void addLength() {
		final Vector2D[] directions = par.alignment > 0 ? new Vector2D[net.n] : null;
		for (int s = 0; s < net.m; s++) {
			final int i = net.a[s], j = net.b[s], ui = unknown[i], uj = unknown[j];
			if (ui < 0 && uj < 0) {
				continue;
			}
			final double dx = (net.x[j] - net.x[i]) * scale, dy = (net.y[j] - net.y[i]) * scale;
			final double len = Math.max(lengths[s] * scale, TINY);

			// f(d) = |d|^p / len: gradient c d, Hessian c (I + (p - 2) d d' / |d|^2)
			final double c;
			double hxx, hxy, hyy;
			if (par.p == 2) {
				c = 2 / len;
				energy += len;
				hxx = hyy = c;
				hxy = 0;
			} else {
				c = par.p * Math.pow(len, par.p - 3);
				energy += Math.pow(len, par.p - 1);
				final double k = c * (par.p - 2) / (len * len);
				hxx = c + k * dx * dx;
				hxy = k * dx * dy;
				hyy = c + k * dy * dy;
			}
			double fx = c * dx, fy = c * dy;

			if (directions != null) {
				final double w = par.alignment / len;
				for (int side = 0; side < 2; side++) {
					final int v = side == 0 ? i : j;
					if (directions[v] == null) {
						directions[v] = par.field.at(net.x[v], net.y[v]);
					}
					final Vector2D dir = directions[v];
					final double cross = dx * dir.getY() - dy * dir.getX();
					energy += w * cross * cross / 2;
					fx += w * cross * dir.getY();
					fy -= w * cross * dir.getX();
					hxx += w * dir.getY() * dir.getY();
					hxy -= w * dir.getY() * dir.getX();
					hyy += w * dir.getX() * dir.getX();
				}
			}
			if (ui >= 0) {
				gx[ui] -= fx;
				gy[ui] -= fy;
				addBlock(ui, ui, hxx, hxy, hyy);
			}
			if (uj >= 0) {
				gx[uj] += fx;
				gy[uj] += fy;
				addBlock(uj, uj, hxx, hxy, hyy);
			}
			if (ui >= 0 && uj >= 0) {
				addBlock(ui, uj, -hxx, -hxy, -hyy);
			}
		}
	}

	/** Eq. 12: squared change of direction at each node, weighted by length. */
	private void addBending() {
		final int[] u = new int[3];
		final double[] k = new double[3];
		for (int i = net.walls.count; i < net.n; i++) {
			if (unknown[i] < 0 || inc.degree(i) != 2) {
				continue;
			}
			final int s0 = inc.seg()[inc.start()[i]], s1 = inc.other(i, s0);
			final int h = net.a[s0] == i ? net.b[s0] : net.a[s0], j = net.a[s1] == i ? net.b[s1] : net.a[s1];
			final double l0 = Math.max(lengths[s0] * scale, TINY), l1 = Math.max(lengths[s1] * scale, TINY);
			u[0] = unknown[h];
			u[1] = unknown[i];
			u[2] = unknown[j];
			k[0] = 1 / l0;
			k[1] = -1 / l0 - 1 / l1;
			k[2] = 1 / l1;
			// differences first: the coordinates themselves may be large
			final double dx = ((net.x[h] - net.x[i]) * k[0] + (net.x[j] - net.x[i]) * k[2]) * scale;
			final double dy = ((net.y[h] - net.y[i]) * k[0] + (net.y[j] - net.y[i]) * k[2]) * scale;
			final double w = par.bending * (l0 + l1) / 2;
			energy += w * (dx * dx + dy * dy);
			for (int a = 0; a < 3; a++) {
				if (u[a] < 0) {
					continue;
				}
				gx[u[a]] += 2 * w * k[a] * dx;
				gy[u[a]] += 2 * w * k[a] * dy;
				for (int b = a; b < 3; b++) {
					if (u[b] >= 0) {
						final double v = 2 * w * k[a] * k[b];
						addBlock(u[a], u[b], v, 0, v);
					}
				}
			}
		}
	}

	/** Eq. 7, with the disc centres held still for the step. */
	private void addMedialAxis() {
		for (int i = net.walls.count; i < net.n; i++) {
			final int u = unknown[i];
			if (u < 0) {
				continue;
			}
			final double rm = rMinus[i] * scale, rp = rPlus[i] * scale;
			final double alpha = par.density == null ? ALPHA : ALPHA * par.density.applyAsDouble(net.x[i], net.y[i]);
			final double w = alpha * weight[i] * scale;

			// f(x) = w Q^(q/2), Q = |x - c0|^2 + |x - c1|^2, dQ/dx = 2 e
			final double sum = rm * rm + rp * rp;
			final double ex = (rm - rp) * nx[i], ey = (rm - rp) * ny[i];
			if (par.q == 2) {
				final double c = 2 * w;
				energy += w * sum;
				gx[u] += c * ex;
				gy[u] += c * ey;
				addBlock(u, u, 2 * c, 0, 2 * c);
				continue;
			}
			final double c = w * par.q * Math.pow(sum, par.q / 2 - 1);
			energy += w * Math.pow(sum, par.q / 2);
			gx[u] += c * ex;
			gy[u] += c * ey;
			// Hessian c (2 I + (q - 2) e e' / Q)
			final double k = (par.q - 2) / sum;
			addBlock(u, u, c * (2 + k * ex * ex), c * k * ex * ey, c * (2 + k * ey * ey));
		}
	}

	private void addBlock(int i, int j, double xx, double xy, double yy) {
		if (!coupled) {
			hessian.add(i, j, xx);
			return;
		}
		hessian.add(2 * i, 2 * j, xx);
		hessian.add(2 * i + 1, 2 * j + 1, yy);
		if (xy != 0) {
			hessian.add(2 * i, 2 * j + 1, xy);
			if (i != j) {
				hessian.add(2 * i + 1, 2 * j, xy);
			}
		}
	}

	/** Eq. 10: H d = -g. */
	private Descent solve() {
		final double[] d;
		if (coupled) {
			d = work.rhs;
			for (int u = 0; u < unknowns; u++) {
				d[2 * u] = -gx[u];
				d[2 * u + 1] = -gy[u];
			}
			hessian.solve(d);
		} else {
			d = null;
			hessian.solve(gx, gy);
		}
		final double[] dx = work.dx, dy = work.dy;
		for (int i = 0; i < net.n; i++) {
			final int u = unknown[i];
			if (u >= 0) {
				dx[i] = (coupled ? d[2 * u] : -gx[u]) * par.radius;
				dy[i] = (coupled ? d[2 * u + 1] : -gy[u]) * par.radius;
			} else {
				dx[i] = dy[i] = 0;
			}
		}
		return new Descent(dx, dy, energy * par.radius);
	}
}
