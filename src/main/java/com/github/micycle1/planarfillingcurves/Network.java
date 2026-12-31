package com.github.micycle1.planarfillingcurves;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

/**
 * The evolving curve plus the walls that contain it, as nodes and segments.
 * <p>
 * Nodes [0, walls.count) are the wall nodes and never move; curve nodes follow.
 * The curve may be any planar graph. It is thought of as <i>chains</i>: maximal
 * runs of segments between nodes that don't have exactly two neighbours. The
 * flow never changes the chains' topology, only how finely each is divided.
 */
final class Network {

	/** Fixed linework: polygon rings, split so no piece is longer than a given length. */
	static final class Walls {
		static final Walls NONE = new Walls(new double[0], new double[0], new int[0], new int[0]);

		final int count;
		final double[] x, y;
		final int[] a, b;

		Walls(double[] x, double[] y, int[] a, int[] b) {
			this.count = x.length;
			this.x = x;
			this.y = y;
			this.a = a;
			this.b = b;
		}

		/** Existing nodes keep their indices; new ones are appended. */
		Walls split(double maxLength) {
			int extra = 0;
			for (int s = 0; s < a.length; s++) {
				extra += pieces(s, maxLength) - 1;
			}
			final double[] nx = Arrays.copyOf(x, count + extra), ny = Arrays.copyOf(y, count + extra);
			final int[] na = new int[a.length + extra], nb = new int[a.length + extra];
			int n = count, m = 0;
			for (int s = 0; s < a.length; s++) {
				final int k = pieces(s, maxLength);
				int from = a[s];
				for (int j = 1; j < k; j++) {
					final double t = j / (double) k;
					nx[n] = x[a[s]] + t * (x[b[s]] - x[a[s]]);
					ny[n] = y[a[s]] + t * (y[b[s]] - y[a[s]]);
					na[m] = from;
					nb[m++] = n;
					from = n++;
				}
				na[m] = from;
				nb[m++] = b[s];
			}
			return new Walls(nx, ny, na, nb);
		}

		private int pieces(int s, double maxLength) {
			final double len = norm(x[b[s]] - x[a[s]], y[b[s]] - y[a[s]]);
			return Math.max(1, (int) Math.ceil(len / maxLength - 1e-9));
		}
	}

	final Walls walls;
	int n; // nodes, including wall nodes
	double[] x, y;
	boolean[] fixed;

	int m; // curve segments; wall segments live in `walls`
	int[] a, b;
	int[] chain;

	/** Fewest segments each chain may be reduced to without degenerating. */
	int[] minSegments;

	Network(Walls walls, int nodeCapacity, int segmentCapacity) {
		this.walls = walls;
		n = walls.count;
		final int c = Math.max(n + 16, nodeCapacity);
		x = Arrays.copyOf(walls.x, c);
		y = Arrays.copyOf(walls.y, c);
		fixed = new boolean[c];
		Arrays.fill(fixed, 0, n, true);
		a = new int[Math.max(16, segmentCapacity)];
		b = new int[a.length];
		chain = new int[a.length];
	}

	int addNode(double px, double py, boolean isFixed) {
		if (n == x.length) {
			x = Arrays.copyOf(x, 2 * n);
			y = Arrays.copyOf(y, 2 * n);
			fixed = Arrays.copyOf(fixed, 2 * n);
		}
		x[n] = px;
		y[n] = py;
		fixed[n] = isFixed;
		return n++;
	}

	void addSegment(int from, int to, int chainId) {
		if (m == a.length) {
			a = Arrays.copyOf(a, 2 * m);
			b = Arrays.copyOf(b, 2 * m);
			chain = Arrays.copyOf(chain, 2 * m);
		}
		a[m] = from;
		b[m] = to;
		chain[m++] = chainId;
	}

	double length(int s) {
		return norm(x[b[s]] - x[a[s]], y[b[s]] - y[a[s]]);
	}

	static double norm(double dx, double dy) {
		final double d2 = dx * dx + dy * dy;
		// Fall back to scaled arithmetic if squaring overflowed or lost precision.
		return d2 >= Double.MIN_NORMAL && d2 < Double.POSITIVE_INFINITY ? Math.sqrt(d2) : Math.hypot(dx, dy);
	}

	/** The same curve against differently divided walls (of the same linework). */
	Network withWalls(Walls newWalls) {
		final Network out = new Network(newWalls, n - walls.count + newWalls.count, m);
		for (int i = walls.count; i < n; i++) {
			out.addNode(x[i], y[i], fixed[i]);
		}
		final int shift = newWalls.count - walls.count;
		for (int s = 0; s < m; s++) {
			// a curve node pinned on a wall is one of the original wall vertices, which keep their index
			out.addSegment(a[s] < walls.count ? a[s] : a[s] + shift, b[s] < walls.count ? b[s] : b[s] + shift, chain[s]);
		}
		out.minSegments = minSegments;
		return out;
	}

	/** Curve segments incident to each node: those of node i are seg[start[i] .. start[i+1]). */
	record Incidence(int[] start, int[] seg) {
		int degree(int i) {
			return start[i + 1] - start[i];
		}

		/** The other segment at a node of degree two. */
		int other(int i, int s) {
			final int p = start[i];
			return seg[p] == s ? seg[p + 1] : seg[p];
		}
	}

	Incidence incidence() {
		final int[] start = new int[n + 1];
		for (int s = 0; s < m; s++) {
			start[a[s] + 1]++;
			start[b[s] + 1]++;
		}
		for (int i = 0; i < n; i++) {
			start[i + 1] += start[i];
		}
		final int[] next = Arrays.copyOf(start, n), seg = new int[2 * m];
		for (int s = 0; s < m; s++) {
			seg[next[a[s]]++] = s;
			seg[next[b[s]]++] = s;
		}
		return new Incidence(start, seg);
	}

	/**
	 * Each chain as the nodes along it. Closed chains repeat their first node at the
	 * end. Open chains come first, then loops.
	 */
	List<int[]> chains(Incidence inc) {
		final List<int[]> out = new ArrayList<>();
		final boolean[] seen = new boolean[m];
		// forwards from chain ends first, so output runs the way the input did
		for (int pass = 0; pass < 2; pass++) {
			for (int i = 0; i < n; i++) {
				if (inc.degree(i) != 2) {
					for (int p = inc.start[i]; p < inc.start[i + 1]; p++) {
						final int s = inc.seg[p];
						if (!seen[s] && (pass == 1 || a[s] == i)) {
							out.add(walk(i, s, inc, seen));
						}
					}
				}
			}
		}
		for (int s = 0; s < m; s++) {
			if (!seen[s]) {
				out.add(walk(a[s], s, inc, seen));
			}
		}
		return out;
	}

	private int[] walk(int from, int s, Incidence inc, boolean[] seen) {
		int[] path = new int[16];
		int len = 0, v = from;
		path[len++] = v;
		while (true) {
			seen[s] = true;
			v = a[s] == v ? b[s] : a[s];
			if (len == path.length) {
				path = Arrays.copyOf(path, 2 * len);
			}
			path[len++] = v;
			if (v == from || inc.degree(v) != 2) {
				return Arrays.copyOf(path, len);
			}
			s = inc.other(v, s);
		}
	}
}
