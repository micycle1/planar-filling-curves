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

	private MedialAxis() {
	}

	/**
	 * @param i      node the disc is tangent at
	 * @param bx,by  unit vector towards the disc's centre
	 * @param rmax   clamp, for sides that are open
	 */
	static double ballRadius(KdTree tree, double[] x, double[] y, int i, double bx, double by, double rmax) {
		return tree.tangentRadius(x[i], y[i], bx, by, rmax);
	}
}
