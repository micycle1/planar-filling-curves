package com.github.micycle1.planarfillingcurves;

import java.util.ArrayList;
import java.util.List;

import org.locationtech.jts.algorithm.Distance;
import org.locationtech.jts.geom.Coordinate;

/**
 * Self-intersection test (section 3.3.1). The original compares segments that
 * share a mesh triangle; with no mesh to do the bucketing, a uniform grid does.
 */
final class Crossings {

	private static final double EPS = 1e-6;

	private final Network net;
	private final int m, total; // segments [0, m) are curve, [m, total) are wall
	private boolean wallsOnly;
	private double tolerance;

	// grid, over the curve's extent only: walls elsewhere can't be crossed
	private double gx, gy, cell;
	private int nx, ny;
	private int[] start, items;

	private Crossings(Network net) {
		this.net = net;
		this.m = net.m;
		this.total = net.m + net.walls.a.length;
	}

	/** Whether the curve touches itself or a wall anywhere but at shared nodes. */
	static boolean any(Network net) {
		return !new Crossings(net).find(true).isEmpty();
	}

	/** Everywhere the curve touches itself or a wall, give or take a segment. Places may repeat. */
	static List<Coordinate> all(Network net) {
		final List<Coordinate> out = new ArrayList<>();
		for (int s : new Crossings(net).find(false)) {
			final int p = net.a[s], q = net.b[s];
			out.add(new Coordinate((net.x[p] + net.x[q]) / 2, (net.y[p] + net.y[q]) / 2));
		}
		return out;
	}

	/**
	 * Nodes that would meet a wall, moving in a straight line from their place in
	 * {@code net} to (x, y). Catches what testing the final position can't: a small
	 * loop stepping over a wall whole.
	 */
	static int[] throughWalls(Network net, double[] x, double[] y) {
		final Network.Walls w = net.walls;
		if (w.a.length == 0) {
			return new int[0];
		}
		final Network paths = new Network(w, 2 * net.n, net.n);
		final int[] mover = new int[net.n];
		for (int i = w.count; i < net.n; i++) {
			if (!net.fixed[i]) {
				mover[paths.m] = i;
				paths.addSegment(paths.addNode(net.x[i], net.y[i], false), paths.addNode(x[i], y[i], false), 0);
			}
		}
		final Crossings c = new Crossings(paths);
		c.wallsOnly = true;
		return c.find(false).stream().mapToInt(s -> mover[s]).toArray();
	}

	private int from(int s) {
		return s < m ? net.a[s] : net.walls.a[s - m];
	}

	private int to(int s) {
		return s < m ? net.b[s] : net.walls.b[s - m];
	}

	/** Curve segments that meet something, once per meeting (or more, if it spans cells). */
	private List<Integer> find(boolean firstOnly) {
		final List<Integer> hits = new ArrayList<>();
		if (m == 0) {
			return hits;
		}
		buildGrid();
		for (int c = 0; c < nx * ny; c++) {
			// segments are in order within a cell, so walls come last
			for (int p = start[c]; p < start[c + 1] && items[p] < m; p++) {
				for (int q = p + 1; q < start[c + 1]; q++) {
					if (!(wallsOnly && items[q] < m) && meet(items[p], items[q])) {
						hits.add(items[p]);
						if (firstOnly) {
							return hits;
						}
					}
				}
			}
		}
		return hits;
	}

	private void buildGrid() {
		double x0 = Double.POSITIVE_INFINITY, y0 = x0, x1 = Double.NEGATIVE_INFINITY, y1 = x1, length = 0, longest = 0;
		for (int s = 0; s < m; s++) {
			final double ax = net.x[net.a[s]], ay = net.y[net.a[s]], bx = net.x[net.b[s]], by = net.y[net.b[s]];
			x0 = Math.min(x0, Math.min(ax, bx));
			x1 = Math.max(x1, Math.max(ax, bx));
			y0 = Math.min(y0, Math.min(ay, by));
			y1 = Math.max(y1, Math.max(ay, by));
			final double l = net.length(s);
			length += l;
			longest = Math.max(longest, l);
		}
		final double mean = length / m;
		tolerance = EPS * mean * mean;
		final double pad = Math.max(longest * 1e-3, Double.MIN_NORMAL);
		x0 -= pad;
		y0 -= pad;
		x1 += pad;
		y1 += pad;
		gx = x0;
		gy = y0;
		// cells about a segment wide, but never many more of them than there are segments
		final double w = x1 - x0, h = y1 - y0, budget = 4.0 * total + 16;
		cell = Math.max(longest, Math.max(Math.sqrt(w * h / budget), Math.max(w, h) / budget));
		nx = (int) (w / cell) + 1;
		ny = (int) (h / cell) + 1;

		start = new int[nx * ny + 1];
		for (int pass = 0; pass < 2; pass++) {
			for (int s = 0; s < total; s++) {
				final double ax = net.x[from(s)], ay = net.y[from(s)], bx = net.x[to(s)], by = net.y[to(s)];
				final double lx = Math.min(ax, bx), hx = Math.max(ax, bx), ly = Math.min(ay, by), hy = Math.max(ay, by);
				if (hx < x0 || lx > x1 || hy < y0 || ly > y1) {
					continue;
				}
				// padded, so that segments within tolerance of each other always share a cell
				final int c0 = cellX(lx - pad), c1 = cellX(hx + pad), r0 = cellY(ly - pad), r1 = cellY(hy + pad);
				for (int r = r0; r <= r1; r++) {
					for (int c = c0; c <= c1; c++) {
						if (pass == 0) {
							start[r * nx + c]++;
						} else {
							items[start[r * nx + c]++] = s;
						}
					}
				}
			}
			if (pass == 0) {
				int sum = 0;
				for (int c = 0; c < start.length; c++) {
					final int k = start[c];
					start[c] = sum;
					sum += k;
				}
				items = new int[sum];
			}
		}
		// filling advanced each start to its cell's end; shift back
		System.arraycopy(start, 0, start, 1, start.length - 1);
		start[0] = 0;
	}

	private int cellX(double x) {
		return Math.max(0, Math.min(nx - 1, (int) ((x - gx) / cell)));
	}

	private int cellY(double y) {
		return Math.max(0, Math.min(ny - 1, (int) ((y - gy) / cell)));
	}

	private boolean meet(int s, int t) {
		final int p0 = from(s), p1 = to(s), q0 = from(t), q1 = to(t);
		final double px = net.x[p0], py = net.y[p0], qx = net.x[q0], qy = net.y[q0];
		final double d1x = net.x[p1] - px, d1y = net.y[p1] - py, d2x = net.x[q1] - qx, d2y = net.y[q1] - qy;
		final double cross = d1x * d2y - d1y * d2x;
		final boolean parallel = Math.abs(cross) < tolerance;

		if (p0 == q0 || p1 == q1 || p0 == q1 || p1 == q0) {
			// neighbours meet at their node; anything more means one is folded onto the other
			final double dot = d1x * d2x + d1y * d2y;
			return parallel && (p0 == q0 || p1 == q1 ? dot > 0 : dot < 0);
		}
		if (parallel) {
			return Distance.segmentToSegment(new Coordinate(px, py), new Coordinate(net.x[p1], net.y[p1]), new Coordinate(qx, qy),
					new Coordinate(net.x[q1], net.y[q1])) < Math.sqrt(tolerance * EPS);
		}
		final double ex = qx - px, ey = qy - py;
		final double t1 = (ex * d2y - ey * d2x) / cross, t2 = (ex * d1y - ey * d1x) / cross;
		return t1 > -EPS && t1 < 1 + EPS && t2 > -EPS && t2 < 1 + EPS;
	}
}
