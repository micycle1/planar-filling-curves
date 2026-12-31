package com.github.micycle1.planarfillingcurves;

/** Static 2D k-d tree over a point array. Safe for concurrent reads. */
final class KdTree {

	private static final int LEAF = 8;

	private final double[] px, py; // points, in tree order
	private final int[] id; // tree order -> caller's index
	private final boolean[] splitOnY; // indexed by the range's middle element
	private final int n;

	KdTree(double[] x, double[] y, int n) {
		this.n = n;
		px = java.util.Arrays.copyOf(x, n);
		py = java.util.Arrays.copyOf(y, n);
		id = new int[n];
		splitOnY = new boolean[n];
		for (int i = 0; i < n; i++) {
			id[i] = i;
		}
		build(0, n);
	}

	/** Largest empty disc tangent at (x, y) with centre along the unit vector (bx, by). */
	double tangentRadius(double x, double y, double bx, double by, double maxRadius) {
		return tangentRadius(0, n, x, y, bx, by, maxRadius);
	}

	private double tangentRadius(int lo, int hi, double x, double y, double bx, double by, double r) {
		while (hi - lo > LEAF) {
			final int mid = (lo + hi) >>> 1;
			final double split = splitOnY[mid] ? py[mid] - y : px[mid] - x;
			final double axis = splitOnY[mid] ? by : bx;
			// Visit the side containing the tangent point first. The smaller disc
			// spans [r * (axis - 1), r * (axis + 1)] relative to that point.
			if (split > 0) {
				r = tangentRadius(lo, mid, x, y, bx, by, r);
				if (split >= r * (axis + 1)) {
					return r;
				}
				lo = mid + 1;
			} else {
				r = tangentRadius(mid + 1, hi, x, y, bx, by, r);
				if (split <= r * (axis - 1)) {
					return r;
				}
				hi = mid;
			}
			// The disc still crosses the split. Test the pivot and continue on the far side.
			r = shrink(px[mid] - x, py[mid] - y, bx, by, r);
		}
		for (int i = lo; i < hi; i++) {
			r = shrink(px[i] - x, py[i] - y, bx, by, r);
		}
		return r;
	}

	private static double shrink(double dx, double dy, double bx, double by, double r) {
		// Only points inside the disc can limit it. This also excludes the
		// tangent point, coincident nodes and points behind the tangent.
		final double d2 = dx * dx + dy * dy, projection = 2 * (dx * bx + dy * by);
		return d2 < r * projection && d2 > 0 ? d2 / projection : r;
	}

	/** Index of the point nearest to (qx, qy). */
	int nearest(double qx, double qy) {
		final Query q = new Query(qx, qy);
		search(0, n, q);
		return id[q.best];
	}

	private static final class Query {
		final double x, y;
		double d2 = Double.POSITIVE_INFINITY;
		int best = 0;

		Query(double x, double y) {
			this.x = x;
			this.y = y;
		}
	}

	/** A range [lo, hi) wider than LEAF is split at its middle element, along its longer side. */
	private void build(int lo, int hi) {
		if (hi - lo <= LEAF) {
			return;
		}
		double x0 = Double.POSITIVE_INFINITY, x1 = Double.NEGATIVE_INFINITY, y0 = x0, y1 = x1;
		for (int i = lo; i < hi; i++) {
			x0 = Math.min(x0, px[i]);
			x1 = Math.max(x1, px[i]);
			y0 = Math.min(y0, py[i]);
			y1 = Math.max(y1, py[i]);
		}
		final boolean onY = y1 - y0 > x1 - x0;
		final int mid = (lo + hi) >>> 1;
		select(onY ? py : px, lo, hi - 1, mid);
		splitOnY[mid] = onY;
		build(lo, mid);
		build(mid + 1, hi);
	}

	/** Quickselect: afterwards key[k] is in sorted position within [lo, hi]. */
	private void select(double[] key, int lo, int hi, int k) {
		while (lo < hi) {
			final double pivot = key[(lo + hi) >>> 1];
			int i = lo, j = hi;
			while (i <= j) {
				while (key[i] < pivot) {
					i++;
				}
				while (key[j] > pivot) {
					j--;
				}
				if (i <= j) {
					swap(i++, j--);
				}
			}
			if (k <= j) {
				hi = j;
			} else if (k >= i) {
				lo = i;
			} else {
				return;
			}
		}
	}

	private void swap(int a, int b) {
		final double tx = px[a], ty = py[a];
		final int ti = id[a];
		px[a] = px[b];
		py[a] = py[b];
		id[a] = id[b];
		px[b] = tx;
		py[b] = ty;
		id[b] = ti;
	}

	private void search(int lo, int hi, Query q) {
		if (hi - lo <= LEAF) {
			for (int i = lo; i < hi; i++) {
				visit(i, q);
			}
			return;
		}
		final int mid = (lo + hi) >>> 1;
		final double d = splitOnY[mid] ? q.y - py[mid] : q.x - px[mid];
		visit(mid, q);
		if (d < 0) {
			search(lo, mid, q);
			if (d * d < q.d2) {
				search(mid + 1, hi, q);
			}
		} else {
			search(mid + 1, hi, q);
			if (d * d < q.d2) {
				search(lo, mid, q);
			}
		}
	}

	private void visit(int i, Query q) {
		final double dx = px[i] - q.x, dy = py[i] - q.y, d2 = dx * dx + dy * dy;
		if (d2 < q.d2) {
			q.d2 = d2;
			q.best = i;
		}
	}
}
