package com.github.micycle1.planarfillingcurves;

import java.util.Arrays;

/**
 * Dynamic refinement (section 3.3.2): collapses segments shorter than h, then
 * divides those longer than 2h.
 */
final class Remesher {

	private Remesher() {
	}

	static Network remesh(Network in, double h) {
		return divide(collapse(in, h), h);
	}

	static Network collapse(Network in, double h) {
		final Network.Incidence inc = in.incidence();
		final double[] len = new double[in.m];
		final int[] left = new int[in.minSegments.length];
		for (int s = 0; s < in.m; s++) {
			len[s] = in.length(s);
			left[in.chain[s]]++;
		}

		// for each short segment, drop whichever end has the shorter segment beyond it
		final boolean[] drop = new boolean[in.n];
		for (int s = 0; s < in.m; s++) {
			final int c = in.chain[s];
			if (len[s] >= h || left[c] <= in.minSegments[c]) {
				continue;
			}
			double shortest = Double.POSITIVE_INFINITY;
			int victim = -1;
			for (int side = 0; side < 2; side++) {
				final int v = side == 0 ? in.a[s] : in.b[s];
				if (in.fixed[v] || drop[v] || inc.degree(v) != 2) {
					continue;
				}
				final double beyond = len[inc.other(v, s)];
				if (beyond < shortest) {
					shortest = beyond;
					victim = v;
				}
			}
			if (victim != -1) {
				drop[victim] = true;
				left[c]--;
			}
		}

		final Network out = new Network(in.walls, in.n, in.m);
		out.minSegments = in.minSegments;
		final int[] renumber = new int[in.n];
		Arrays.setAll(renumber, i -> i);
		for (int i = in.walls.count; i < in.n; i++) {
			if (!drop[i]) {
				renumber[i] = out.addNode(in.x[i], in.y[i], in.fixed[i]);
			}
		}
		for (int s = 0; s < in.m; s++) {
			if (drop[in.a[s]]) {
				continue; // absorbed by the surviving segment before it
			}
			int e = s, v = in.b[s];
			while (drop[v]) {
				e = inc.other(v, e);
				v = in.a[e] == v ? in.b[e] : in.a[e];
			}
			out.addSegment(renumber[in.a[s]], renumber[v], in.chain[s]);
		}
		return out;
	}

	/** In place. */
	static Network divide(Network net, double h) {
		final int m = net.m;
		for (int s = 0; s < m; s++) {
			final double len = net.length(s);
			if (!(len > 2 * h)) {
				continue;
			}
			final int k = (int) Math.ceil(len / (2 * h));
			final int from = net.a[s], to = net.b[s], c = net.chain[s];
			final double x0 = net.x[from], y0 = net.y[from], dx = net.x[to] - x0, dy = net.y[to] - y0;
			int prev = from;
			for (int j = 1; j <= k; j++) {
				final double t = j / (double) k;
				final int next = j == k ? to : net.addNode(x0 + t * dx, y0 + t * dy, false);
				if (j == 1) {
					net.b[s] = next;
				} else {
					net.addSegment(prev, next, c);
				}
				prev = next;
			}
		}
		return net;
	}
}
