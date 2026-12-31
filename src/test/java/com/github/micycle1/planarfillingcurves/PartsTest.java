package com.github.micycle1.planarfillingcurves;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.util.Random;

import org.junit.jupiter.api.Test;
import org.locationtech.jts.algorithm.RobustLineIntersector;
import org.locationtech.jts.geom.Coordinate;

/** The supporting machinery against brute force. */
class PartsTest {

	private final Random random = new Random(1);

	@Test
	void nearestNeighbour() {
		for (int trial = 0; trial < 200; trial++) {
			final int n = 1 + random.nextInt(300);
			final double[] x = new double[n], y = new double[n];
			for (int i = 0; i < n; i++) {
				x[i] = trial % 2 == 0 ? random.nextDouble() : random.nextInt(5) / 4d; // half with many ties
				y[i] = random.nextDouble();
			}
			final KdTree tree = new KdTree(x, y, n);
			for (int k = 0; k < 50; k++) {
				final double qx = 2 * random.nextDouble() - .5, qy = 2 * random.nextDouble() - .5;
				double best = Double.POSITIVE_INFINITY;
				for (int i = 0; i < n; i++) {
					best = Math.min(best, Math.hypot(x[i] - qx, y[i] - qy));
				}
				final int found = tree.nearest(qx, qy);
				assertEquals(best, Math.hypot(x[found] - qx, y[found] - qy), 1e-15);
			}
		}
	}

	@Test
	void sparseSolve() {
		for (int trial = 0; trial < 100; trial++) {
			final int n = 1 + random.nextInt(40);
			final double[][] a = new double[n][n];
			final SparseLdl ldl = new SparseLdl(n, 1);
			for (int k = 0; k < 3 * n; k++) {
				final int i = random.nextInt(n), j = random.nextInt(n);
				if (i != j) {
					final double v = random.nextGaussian();
					ldl.add(i, j, v);
					a[i][j] += v;
					a[j][i] += v;
				}
			}
			for (int i = 0; i < n; i++) {
				ldl.add(i, i, 50);
				a[i][i] += 50;
			}
			final double[] b = random.doubles(n).toArray(), x = b.clone(), twice = b.clone();
			ldl.solve(x, twice);
			for (int i = 0; i < n; i++) {
				double sum = 0;
				for (int j = 0; j < n; j++) {
					sum += a[i][j] * x[j];
				}
				assertEquals(b[i], sum, 1e-12);
				assertEquals(x[i], twice[i]);
			}
		}
	}

	@Test
	void crossingsAgreeWithJts() {
		int hits = 0;
		for (int trial = 0; trial < 5000; trial++) {
			final int n = 2 + random.nextInt(12), walls = random.nextInt(n);
			final double size = trial % 3 == 0 ? .05 : .4;
			final Coordinate[][] s = new Coordinate[n][2];
			final double[] x = new double[2 * walls], y = new double[2 * walls];
			final int[] a = new int[walls], b = new int[walls];
			for (int i = 0; i < n; i++) {
				final Coordinate p = new Coordinate(random.nextDouble(), random.nextDouble());
				s[i][0] = p;
				s[i][1] = new Coordinate(p.x + size * (random.nextDouble() - .5), p.y + size * (random.nextDouble() - .5));
				for (int e = 0; i < walls && e < 2; e++) {
					x[2 * i + e] = s[i][e].x;
					y[2 * i + e] = s[i][e].y;
					a[i] = 2 * i;
					b[i] = 2 * i + 1;
				}
			}
			final Network net = new Network(new Network.Walls(x, y, a, b), 0, 0);
			for (int i = walls; i < n; i++) {
				net.addSegment(net.addNode(s[i][0].x, s[i][0].y, false), net.addNode(s[i][1].x, s[i][1].y, false), 0);
			}
			boolean expected = false;
			final RobustLineIntersector li = new RobustLineIntersector();
			for (int i = walls; i < n; i++) {
				for (int j = 0; j < i; j++) {
					li.computeIntersection(s[i][0], s[i][1], s[j][0], s[j][1]);
					expected |= li.hasIntersection();
				}
			}
			hits += expected ? 1 : 0;
			assertEquals(expected, Crossings.any(net));
			assertEquals(expected, !Crossings.all(net).isEmpty());
		}
		assertTrue(hits > 500 && hits < 4500);
	}

	@Test
	void steppingOverAWallIsACrossing() {
		final Network net = new Network(new Network.Walls(new double[] { 0, 0 }, new double[] { -5, 5 }, new int[] { 0 }, new int[] { 1 }), 0, 0);
		final int p = net.addNode(-1, 0, false), q = net.addNode(-1, 1, false);
		net.addSegment(p, q, 0);
		final double[] x = net.x.clone(), y = net.y.clone();
		x[p] = 1;
		assertEquals(1, Crossings.throughWalls(net, x, y).length);
		assertEquals(p, Crossings.throughWalls(net, x, y)[0]);
		x[p] = -.5;
		assertEquals(0, Crossings.throughWalls(net, x, y).length);
	}
}
