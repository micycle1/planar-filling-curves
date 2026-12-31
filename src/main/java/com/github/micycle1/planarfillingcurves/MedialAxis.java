package com.github.micycle1.planarfillingcurves;

/**
 * The implicit medial axis (section 3.2.2): for a curve node, the radius of the
 * largest disc that is tangent to the curve there, on one given side, and has no
 * other node inside.
 * <p>
 * The C++ code also offers a geodesic variant, to stop balls leaking between
 * sheets of a surface that are close in space. In the plane the domain's walls
 * are in the point set, so a disc cannot get past one and Euclidean discs do.
 */
final class MedialAxis {

	private static final int MAX_ITERATIONS = 100;

	private MedialAxis() {
	}

	/**
	 * @param i      node the disc is tangent at
	 * @param bx,by  unit vector towards the disc's centre
	 * @param rmax   clamp, for sides that are open
	 */
	static double ballRadius(KdTree tree, double[] x, double[] y, int i, double bx, double by, double rmax) {
		final double xi = x[i], yi = y[i];
		if (tree.nearest(xi + rmax * bx, yi + rmax * by) == i) {
			return rmax;
		}
		double r = rmax, hi = 1, lo = 0;
		for (int it = 0; it <= MAX_ITERATIONS; it++) {
			final double mid = (hi + lo) / 2;
			r = rmax * mid;
			final int nn = tree.nearest(xi + r * bx, yi + r * by);
			if (nn == i) {
				lo = mid;
				continue;
			}
			// shrink to the disc through i and nn exactly; done if that one is empty
			final double dx = x[nn] - xi, dy = y[nn] - yi;
			final double touching = (dx * dx + dy * dy) / (2 * (dx * bx + dy * by));
			if (!(touching > 0)) {
				break; // a node on top of i, or round-off: r is as good as it gets
			}
			r = touching;
			final int again = tree.nearest(xi + r * bx, yi + r * by);
			if (again == nn || again == i) {
				break;
			}
			hi = mid;
		}
		return Math.min(r, rmax);
	}
}
