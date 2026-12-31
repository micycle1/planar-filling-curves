package com.github.micycle1.planarfillingcurves;

import static org.junit.jupiter.api.Assertions.assertArrayEquals;
import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.util.Random;

import org.junit.jupiter.api.Test;
import org.locationtech.jts.algorithm.RobustLineIntersector;
import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.math.Vector2D;

/** The supporting machinery against brute force. */
class PartsTest {

	private final Random random = new Random(1);

	@Test
	void tangentDiscsOnGridWithManySplitTies() {
		final int side = 17;
		final double[] x = new double[side * side], y = new double[x.length];
		for (int i = 0; i < x.length; i++) {
			x[i] = i % side;
			y[i] = i / side;
		}
		final KdTree tree = new KdTree(x, y, x.length);
		for (int i = 0; i < x.length; i++) {
			assertEquals(x[i] == 0 ? 5 : .5, tree.tangentRadius(x[i], y[i], -1, 0, 5));
			assertEquals(x[i] == side - 1 ? 5 : .5, tree.tangentRadius(x[i], y[i], 1, 0, 5));
			assertEquals(y[i] == 0 ? 5 : .5, tree.tangentRadius(x[i], y[i], 0, -1, 5));
			assertEquals(y[i] == side - 1 ? 5 : .5, tree.tangentRadius(x[i], y[i], 0, 1, 5));
		}
	}

	@Test
	void tangentDiscsMatchAllPointPairs() {
		for (int trial = 0; trial < 100; trial++) {
			final int n = 1 + random.nextInt(100);
			final double[] x = random.doubles(n).toArray(), y = random.doubles(n).toArray();
			final KdTree tree = new KdTree(x, y, n);
			for (int i = 0; i < n; i++) {
				final double angle = 2 * Math.PI * random.nextDouble();
				final double bx = Math.cos(angle), by = Math.sin(angle), max = 2 * random.nextDouble();
				double expected = max;
				for (int j = 0; j < n; j++) {
					final double dx = x[j] - x[i], dy = y[j] - y[i];
					final double dot = dx * bx + dy * by;
					if (dot > 0) {
						expected = Math.min(expected, (dx * dx + dy * dy) / (2 * dot));
					}
				}
				assertEquals(expected, MedialAxis.ballRadius(tree, x, y, i, bx, by, max), 1e-12);
			}
		}
	}

	@Test
	void tangentDiscCanBeLimitedByThePivotOrTheFarSide() {
		// The points at x = -1 and x = 1 limit each other until the pivot moves between them.
		final double[] x = new double[129], y = new double[x.length];
		final int mid = x.length / 2;
		for (int i = 0; i < x.length; i++) {
			x[i] = i - mid;
		}
		y[mid] = 3;
		final KdTree across = new KdTree(x, y, x.length);
		y[mid] = 0;
		final KdTree between = new KdTree(x, y, x.length);
		for (int sign : new int[] { 1, -1 }) {
			assertEquals(1, across.tangentRadius(-sign, 0, sign, 0, 5));
			assertEquals(.5, between.tangentRadius(-sign, 0, sign, 0, 5));
		}
	}

	@Test
	void shrinksPastAHundredSuccessiveBlockers() {
		// Each new centre lands on the next point. The nearest point to the origin wins.
		final double[] x = new double[121], y = new double[x.length];
		for (int i = 1; i < x.length; i++) {
			x[i] = Math.scalb(1.0, 1 - i);
		}
		final KdTree tree = new KdTree(x, y, x.length);
		assertEquals(x[x.length - 1] / 2, MedialAxis.ballRadius(tree, x, y, 0, 1, 0, 1));
	}

	@Test
	void tangentDiscsHandleTiesAndCoincidentNodes() {
		final double[] x = { 0, 0, 1, 1 }, y = { 0, 0, 1, -1 };
		final KdTree tree = new KdTree(x, y, x.length);
		assertEquals(1, MedialAxis.ballRadius(tree, x, y, 1, 1, 0, 5));
		assertEquals(.5, MedialAxis.ballRadius(tree, x, y, 1, 1, 0, .5));
		assertEquals(5, MedialAxis.ballRadius(tree, x, y, 1, -1, 0, 5));
	}

	@Test
	void reusingWorkspaceMatchesFreshDescent() {
		final Energy.Workspace work = new Energy.Workspace();
		// Grow, shrink, and cross the parallel threshold in both directions.
		for (int n : new int[] { 4, 150, 12, 95, 201, 5 }) {
			final Network net = new Network(Network.Walls.NONE, n, n);
			for (int i = 0; i < n; i++) {
				final double a = 2 * Math.PI * i / n;
				net.addNode(3 * Math.cos(a), 2 * Math.sin(a), false);
				net.addSegment(i, (i + 1) % n, 0);
			}
			final FillingCurve f = new FillingCurve(net, 1);
			assertFreshDescent(work, net, f.parameters());
			net.fixed[0] = true; // break the cycle and clear the first displacement
			assertFreshDescent(work, net, f.parameters());
			assertFreshDescent(work, net, f.setPowers(1.5, 3).parameters());
			assertFreshDescent(work, net, f.setPowers(2, 2).setBending(1).parameters());
			net.fixed[0] = false;
			assertFreshDescent(work, net, f.setBending(0).parameters());
		}
	}

	private static void assertFreshDescent(Energy.Workspace work, Network net, Energy.Params par) {
		final Energy.Descent expected = Energy.descend(net, par);
		final Energy.Descent actual = Energy.descend(net, par, work);
		assertEquals(expected.energy(), actual.energy());
		for (int i = 0; i < net.n; i++) {
			assertEquals(expected.dx()[i], actual.dx()[i]);
			assertEquals(expected.dy()[i], actual.dy()[i]);
		}
	}

	@Test
	void tridiagonalSolveMatchesSparseForMixedChains() {
		// Empty, singleton, two-node, triangle and longer blocks, with gaps where nodes are pinned.
		final int[] offsets = { 0, 0, 1, 3, 6, 15, 15, 32, 100 };
		final int n = offsets[offsets.length - 1];
		final TridiagonalLdl band = new TridiagonalLdl();
		for (int trial = 0; trial < 100; trial++) {
			band.reset(offsets);
			final Ldl sparse = new SparseLdl(n, 4 * n);
			final Ldl[] matrices = { sparse, band };
			for (int k = 1; k < offsets.length; k++) {
				final int first = offsets[k - 1], last = offsets[k] - 1;
				final boolean closed = last - first >= 2 && (trial + k) % 2 == 0;
				for (int i = first; i <= last; i++) {
					final double weight = .1 + random.nextDouble();
					sparse.add(i, i, weight);
					band.add(i, i, weight);
					final boolean connected = i == last ? closed : random.nextInt(10) != 0;
					if (!connected) {
						continue;
					}
					final int j = i == last ? first : i + 1;
					final double w = 10 * random.nextDouble();
					for (Ldl matrix : matrices) {
						matrix.add(i, i, w);
						matrix.add(j, j, w);
						matrix.add(i, j, -w);
					}
				}
			}
			final double[] x = random.doubles(n).toArray(), y = random.doubles(n).toArray();
			final double[] expectedX = x.clone(), expectedY = y.clone();
			sparse.solve(expectedX, expectedY);
			band.solve(x, y);
			assertArrayEquals(expectedX, x, 1e-12);
			assertArrayEquals(expectedY, y, 1e-12);
		}
	}

	@Test
	void pinnedLoopsAndOpenChainsMatchTheGeneralSolve() {
		final Network net = new Network(Network.Walls.NONE, 0, 0);
		for (int i = 0; i < 5; i++) {
			final double angle = 2 * Math.PI * i / 5;
			net.addNode(Math.cos(angle), Math.sin(angle), i == 2);
		}
		for (int i = 5; i < 10; i++) {
			net.addNode(i, i % 2, i == 7);
		}
		for (int i = 0; i < 5; i++) {
			net.addSegment(i, (i + 1) % 5, 0);
		}
		for (int i = 5; i < 9; i++) {
			net.addSegment(i, i + 1, 1);
		}
		final FillingCurve f = new FillingCurve(net, 1);
		final Energy.Descent band = Energy.descend(net, f.parameters());
		// A zero vector field selects the coupled sparse system without changing the energy.
		f.setAlignment((x, y) -> new Vector2D(0, 0), 1);
		final Energy.Descent sparse = Energy.descend(net, f.parameters());
		assertArrayEquals(sparse.dx(), band.dx(), 1e-12);
		assertArrayEquals(sparse.dy(), band.dy(), 1e-12);
	}

	@Test
	void tridiagonalSolveChecksTheLastPivot() {
		final Ldl matrix = new TridiagonalLdl(new int[] { 0, 3 });
		for (int i = 0; i < 3; i++) {
			matrix.add(i, i, 2);
			matrix.add(i, (i + 1) % 3, -1);
		}
		assertThrows(ArithmeticException.class, () -> matrix.solve(new double[3]));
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
	void freezesOnlyCollapsedBranches() {
		final Network net = new Network(Network.Walls.NONE, 0, 0);
		final int centre = net.addNode(0, 0, false);
		final int shortEnd = net.addNode(0, .0005, false), longEnd = net.addNode(-1, 0, false);
		final int mid = net.addNode(.0006, 0, false), end = net.addNode(.0012, 0, false);
		net.addSegment(shortEnd, centre, 0);
		net.addSegment(centre, longEnd, 1);
		net.addSegment(mid, end, 2);
		net.addSegment(centre, mid, 2);
		final Energy e = Energy.measured(net, new FillingCurve(net, 1).parameters());
		assertEquals(0, e.rPlus[shortEnd]);
		assertTrue(e.rPlus[centre] > 0);
		assertTrue(e.rPlus[longEnd] > 0);
		assertTrue(e.rPlus[mid] > 0);
		assertTrue(e.rPlus[end] > 0);
	}

	@Test
	void samplesAlignmentOncePerNodePerDescent() {
		final Network net = new Network(Network.Walls.NONE, 0, 0);
		final int a = net.addNode(0, 0, true), b = net.addNode(1, 1, false), c = net.addNode(2, 0, false);
		net.addSegment(a, b, 0);
		net.addSegment(b, c, 0);
		final int[] calls = new int[3];
		final FillingCurve f = new FillingCurve(net, 1).setAlignment((x, y) -> {
			calls[(int) x]++;
			return new Vector2D(1, 0);
		}, 1).setBending(1);
		for (int step = 1; step <= 2; step++) {
			final Energy.Descent d = Energy.descend(net, f.parameters());
			assertTrue(Double.isFinite(d.energy()));
			for (int count : calls) {
				assertEquals(step, count);
			}
		}
	}

	@Test
	void parallelSegmentTolerance() {
		final Network net = new Network(Network.Walls.NONE, 0, 0);
		net.addSegment(net.addNode(0, 0, false), net.addNode(1, 0, false), 0);
		final int p = net.addNode(.5, 0, false), q = net.addNode(1.5, 0, false);
		net.addSegment(p, q, 0);
		assertTrue(Crossings.any(net));
		net.y[p] = net.y[q] = .9e-6;
		assertTrue(Crossings.any(net));
		net.y[p] = net.y[q] = 1.1e-6;
		assertFalse(Crossings.any(net));
		net.y[p] = net.y[q] = 0;
		net.x[p] = 1.01;
		assertFalse(Crossings.any(net));
	}

	@Test
	void steppingOverAWallIsACrossing() {
		final Network net = new Network(new Network.Walls(new double[] { 0, 0 }, new double[] { -5, 5 }, new int[] { 0 }, new int[] { 1 }), 0, 0);
		final int p = net.addNode(-1, 0, false), q = net.addNode(-1, 1, false);
		net.addSegment(p, q, 0);
		final double[] x = net.x.clone(), y = net.y.clone();
		x[p] = 1;
		assertTrue(Crossings.anyThroughWalls(net, x, y));
		assertEquals(1, Crossings.throughWalls(net, x, y).length);
		assertEquals(p, Crossings.throughWalls(net, x, y)[0]);
		x[p] = -.5;
		assertFalse(Crossings.anyThroughWalls(net, x, y));
		assertEquals(0, Crossings.throughWalls(net, x, y).length);
	}
}
