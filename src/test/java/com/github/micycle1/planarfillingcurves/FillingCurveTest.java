package com.github.micycle1.planarfillingcurves;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.util.Arrays;
import java.util.Random;

import org.junit.jupiter.api.Test;
import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.Geometry;
import org.locationtech.jts.geom.GeometryFactory;
import org.locationtech.jts.geom.LineString;
import org.locationtech.jts.geom.LinearRing;
import org.locationtech.jts.geom.util.AffineTransformation;
import org.locationtech.jts.io.ParseException;
import org.locationtech.jts.io.WKTReader;

class FillingCurveTest {

	private static final Geometry SQUARE = wkt("POLYGON ((0 0, 100 0, 100 100, 0 100, 0 0))");

	private static Geometry wkt(String s) {
		try {
			return new WKTReader().read(s);
		} catch (ParseException e) {
			throw new IllegalArgumentException(e);
		}
	}

	private static double[] ballRadii(FillingCurve f) {
		final Network net = f.network();
		final Energy e = Energy.measured(net, f.parameters());
		final double[] r = new double[2 * (net.n - net.walls.count)];
		for (int i = net.walls.count, k = 0; i < net.n; i++) {
			r[k++] = e.rMinus[i];
			r[k++] = e.rPlus[i];
		}
		Arrays.sort(r);
		return r;
	}

	@Test
	void fillsAtTheRequestedSpacing() {
		final FillingCurve f = new FillingCurve(SQUARE, 3);
		f.run(150);
		final Geometry c = f.getCurve();
		assertTrue(c instanceof LinearRing);
		assertTrue(c.isSimple());
		assertTrue(SQUARE.contains(c));

		final double[] r = ballRadii(f);
		assertEquals(3, r[r.length / 2], 0.15);

		// surface-filling, as the paper defines it, counts the walls as part of the curve
		final Geometry all = c.union(SQUARE.getBoundary());
		double worst = 0;
		for (int i = 1; i < 60; i++) {
			for (int j = 1; j < 60; j++) {
				worst = Math.max(worst, all.distance(SQUARE.getFactory().createPoint(new Coordinate(i / .6, j / .6))));
			}
		}
		assertTrue(worst < 1.6 * 3, "largest gap " + worst);
	}

	@Test
	void entersAndLeavesByTheWalls() {
		final Coordinate in = new Coordinate(0, 20), out = new Coordinate(100, 77);
		final FillingCurve f = new FillingCurve(SQUARE, wkt("LINESTRING (0 20, 100 77)"), 4, in, out);
		f.run(100);
		final LineString c = (LineString) f.getCurve();
		assertEquals(in, c.getCoordinateN(0));
		assertEquals(out, c.getCoordinateN(c.getNumPoints() - 1));
		assertTrue(c.isSimple());
		assertTrue(SQUARE.covers(c));
		assertTrue(c.getLength() > 800, "length " + c.getLength());
	}

	@Test
	void keepsClearOfHoles() {
		final Geometry domain = SQUARE.difference(wkt("POINT (30 35)").buffer(12)).difference(wkt("POINT (70 60)").buffer(17));
		final FillingCurve f = new FillingCurve(domain, 3);
		f.run(100);
		assertTrue(domain.contains(f.getCurve()));
		assertTrue(f.getCurve().getLength() > 800);
	}

	@Test
	void oneLoopPerPolygon() {
		final Geometry domain = wkt("MULTIPOLYGON (((0 0, 45 0, 45 100, 0 100, 0 0)), ((55 0, 100 0, 100 100, 55 100, 55 0)))");
		final FillingCurve f = new FillingCurve(domain, 4);
		f.run(80);
		assertEquals(2, f.getLines().size());
		for (int i = 0; i < 2; i++) {
			final Geometry polygon = domain.getGeometryN(i);
			assertEquals(1, f.getLines().stream().filter(polygon::contains).count());
		}
	}

	@Test
	void joinsAreKept() {
		final FillingCurve f = new FillingCurve(SQUARE, wkt("MULTILINESTRING ((30 50, 50 50, 70 50), (30 50, 50 65, 70 50), (30 50, 50 35, 70 50))"), 4);
		f.run(80);
		assertEquals(3, f.getLines().size());
		for (LineString l : f.getLines()) {
			assertEquals(f.getLines().get(0).getCoordinateN(0), l.getCoordinateN(0));
			assertEquals(f.getLines().get(0).getCoordinateN(f.getLines().get(0).getNumPoints() - 1), l.getCoordinateN(l.getNumPoints() - 1));
		}
		assertTrue(f.getCurve().isSimple());
	}

	@Test
	void growsWithoutADomain() {
		final FillingCurve f = new FillingCurve(null, wkt("POINT (0 0)").buffer(5), 3);
		for (int i = 0; i < 40; i++) {
			f.step();
		}
		assertTrue(f.getCurve().isSimple());
		assertTrue(f.getCurve().getLength() > 300, "length " + f.getCurve().getLength());
	}

	@Test
	void settingsMayChangeMidway() {
		final FillingCurve f = new FillingCurve(SQUARE, 10).setBending(20);
		f.run(60);
		final double coarse = f.getCurve().getLength();
		f.setRadius(4);
		f.run(80);
		assertTrue(f.getCurve().getLength() > 1.7 * coarse);
		f.setBending(0).setRadius(3).setLocalRadius((x, y) -> 3 + x / 20);
		f.run(40);
		assertTrue(f.getCurve().isSimple());
		assertTrue(SQUARE.contains(f.getCurve()));
	}

	/** Exactly so, given a power of two. */
	@Test
	void unitsDoNotMatter() {
		final Geometry big = AffineTransformation.scaleInstance(1024, 1024).transform(SQUARE);
		final Geometry seed = wkt("POLYGON ((40 40, 60 45, 50 62, 40 40))"), bigSeed = AffineTransformation.scaleInstance(1024, 1024).transform(seed);
		final FillingCurve f = new FillingCurve(SQUARE, seed, 4).setPowers(1.5, 3).setBending(5);
		final FillingCurve g = new FillingCurve(big, bigSeed, 4 * 1024).setPowers(1.5, 3).setBending(5);
		f.run(30);
		g.run(30);
		assertTrue(f.getCurve().getNumPoints() > 100);
		assertTrue(AffineTransformation.scaleInstance(1024, 1024).transform(f.getCurve()).equalsExact(g.getCurve(), 1e-6 * 1024));
	}

	/**
	 * Jagged starting curves with strands far closer than the radius. Seed 98 jams the
	 * original for good, two strands having come almost into contact.
	 */
	@Test
	void doesNotSeizeUp() {
		final GeometryFactory gf = new GeometryFactory();
		final Geometry unit = wkt("POLYGON ((0 0, 1 0, 1 1, 0 1, 0 0))");
		for (int seed = 90; seed < 105; seed++) {
			final Random random = new Random(seed);
			final int n = 20 + random.nextInt(200);
			final double r = .02 + .08 * random.nextDouble(), h = r * (.1 + .3 * random.nextDouble());
			final double hi = .25 + .23 * random.nextDouble(), lo = hi * (.2 + .7 * random.nextDouble());
			final Coordinate[] c = new Coordinate[n + 1];
			for (int i = 0; i < n; i++) {
				final double t = 2 * Math.PI * i / n + .1, q = lo + (hi - lo) * random.nextDouble();
				c[i] = new Coordinate(Math.round((.5 + q * Math.cos(t)) * 1e8) / 1e8, Math.round((.5 + q * Math.sin(t)) * 1e8) / 1e8);
			}
			c[n] = c[0];
			final FillingCurve f = new FillingCurve(unit, gf.createLinearRing(c), r).setSegmentLength(h);
			FillingCurve.Step s = null;
			for (int i = 0; i < 25; i++) {
				s = f.step();
				assertTrue(s.fraction() > 0, "seed " + seed);
			}
			assertTrue(s.fraction() > .9, "seed " + seed + " ended at " + s.fraction());
			assertTrue(f.getCurve().isSimple() && unit.contains(f.getCurve()), "seed " + seed);
		}
	}

	/** No room for a loop in either; it should fizzle out quietly. */
	@Test
	void survivesNarrowDomains() {
		for (String s : new String[] { "POLYGON ((0 0, 100 0, 100 1, 0 1, 0 0))", "POLYGON ((0 0, 3 0, 3 3, 0 3, 0 0))" }) {
			final FillingCurve f = new FillingCurve(wkt(s), 3);
			for (int i = 0; i < 50; i++) {
				f.step();
			}
			assertTrue(wkt(s).contains(f.getCurve()));
		}
		// likewise a straight line in the open, which can only shorten
		final FillingCurve line = new FillingCurve(null, wkt("LINESTRING (0 0, 20 3)"), 3);
		for (int i = 0; i < 50; i++) {
			line.step();
		}
		assertTrue(line.getCurve().getLength() < .1);
	}

	@Test
	void rejectsBadInput() {
		rejects("crosses", () -> new FillingCurve(SQUARE, wkt("LINESTRING (20 20, 80 80, 80 20, 20 80)"), 3));
		rejects("leaves", () -> new FillingCurve(SQUARE, wkt("LINESTRING (20 20, 180 80)"), 3));
		rejects("leaves", () -> new FillingCurve(SQUARE, wkt("LINESTRING (120 20, 180 80)"), 3));
		rejects("crosses", () -> new FillingCurve(SQUARE, wkt("LINESTRING (0 20, 80 80)"), 3)); // on the wall, not pinned
		rejects("pin", () -> new FillingCurve(SQUARE, wkt("LINESTRING (20 20, 80 80)"), 3, new Coordinate(50, 50)));
		rejects("invalid", () -> new FillingCurve(wkt("POLYGON ((0 0, 10 10, 10 0, 0 10, 0 0))"), 3));
		rejects("Polygon", () -> new FillingCurve(wkt("LINESTRING (0 0, 10 10)"), 3));
		rejects("linework", () -> new FillingCurve(SQUARE, wkt("POINT (5 5)"), 3));
		rejects("radius", () -> new FillingCurve(SQUARE, 0));
		rejects("exceed 1", () -> new FillingCurve(SQUARE, 3).setPowers(1, 2));
	}

	private static void rejects(String message, org.junit.jupiter.api.function.Executable e) {
		final String m = assertThrows(IllegalArgumentException.class, e).getMessage();
		assertFalse(m.isEmpty());
		assertTrue(m.contains(message), m);
	}
}
