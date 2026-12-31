package com.github.micycle1.planarfillingcurves;

/** 2D k-d tree for tangent disc queries. Safe for concurrent reads between rebuilds. */
final class KdTree {

	private static final int LEAF = 64;

	private double[] px = {}, py = {}; // points, in tree order
	private boolean[] splitOnY; // indexed by the range's middle element
	private int n;

	KdTree() {
	}

	KdTree(double[] x, double[] y, int n) {
		rebuild(x, y, n);
	}

	/** Copy only the live points. The build overwrites every split used by the new tree. */
	void rebuild(double[] x, double[] y, int n) {
		this.n = n;
		if (px.length < n) {
			final int capacity = Math.max(n, 2 * px.length);
			px = new double[capacity];
			py = new double[capacity];
			splitOnY = new boolean[capacity];
		}
		System.arraycopy(x, 0, px, 0, n);
		System.arraycopy(y, 0, py, 0, n);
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
		px[a] = px[b];
		py[a] = py[b];
		px[b] = tx;
		py[b] = ty;
	}
}
