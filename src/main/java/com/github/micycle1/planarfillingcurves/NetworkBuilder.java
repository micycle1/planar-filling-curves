package com.github.micycle1.planarfillingcurves;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

import org.locationtech.jts.algorithm.Distance;
import org.locationtech.jts.algorithm.construct.MaximumInscribedCircle;
import org.locationtech.jts.algorithm.locate.IndexedPointInAreaLocator;
import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.Geometry;
import org.locationtech.jts.geom.GeometryFactory;
import org.locationtech.jts.geom.LineString;
import org.locationtech.jts.geom.Location;
import org.locationtech.jts.geom.Polygon;
import org.locationtech.jts.geom.Polygonal;
import org.locationtech.jts.geom.util.LinearComponentExtracter;
import org.locationtech.jts.geom.util.PolygonExtracter;
import org.locationtech.jts.operation.valid.IsValidOp;
import org.locationtech.jts.operation.valid.TopologyValidationError;

/** JTS geometry in, {@link Network} out. */
final class NetworkBuilder {

	private NetworkBuilder() {
	}

	static Network build(Geometry domain, Geometry curve, Coordinate... pins) {
		if (domain != null) {
			requirePolygonal(domain);
		}
		if (curve.isEmpty() || curve.getDimension() < 1) {
			throw new IllegalArgumentException("curve must contain linework");
		}
		final Map<Coordinate, Integer> wallNode = new HashMap<>();
		final Network.Walls walls = domain == null ? Network.Walls.NONE : walls(domain, pins, wallNode);
		final Network raw = new Network(walls, 0, 0);

		// curve vertices at the same place are the same node; only pinned ones may join a wall
		final Map<Coordinate, Integer> node = new HashMap<>();
		for (Coordinate p : pins) {
			final Integer w = wallNode.get(key(p));
			if (w != null) {
				node.put(key(p), w);
			}
		}
		for (Object line : LinearComponentExtracter.getLines(curve)) {
			int prev = -1;
			for (Coordinate c : ((LineString) line).getCoordinates()) {
				final int v = node.computeIfAbsent(key(c), k -> raw.addNode(k.x, k.y, false));
				if (prev != -1 && v != prev) {
					raw.addSegment(prev, v, 0);
				}
				prev = v;
			}
		}
		if (raw.m == 0) {
			throw new IllegalArgumentException("curve has no length");
		}
		final Network.Incidence inc = raw.incidence();
		for (Coordinate p : pins) {
			final Integer v = node.get(key(p));
			if (v == null || inc.degree(v) == 0) {
				throw new IllegalArgumentException("pin " + p + " is not a vertex of the curve");
			}
			raw.fixed[v] = true;
		}

		if (domain != null) {
			requireInside(domain, raw);
		}
		return orient(raw, inc);
	}

	private static void requirePolygonal(Geometry domain) {
		if (!(domain instanceof Polygonal) || domain.isEmpty()) {
			throw new IllegalArgumentException("domain must be a non-empty Polygon or MultiPolygon");
		}
		final TopologyValidationError e = new IsValidOp(domain).getValidationError();
		if (e != null) {
			throw new IllegalArgumentException("domain is invalid (GeometryFixer may help): " + e);
		}
	}

	/** Re-adds segments chain by chain, each running consistently along its chain. */
	private static Network orient(Network raw, Network.Incidence inc) {
		final List<int[]> chains = raw.chains(inc);
		raw.m = 0;
		raw.minSegments = new int[chains.size()];
		for (int c = 0; c < chains.size(); c++) {
			final int[] path = chains.get(c);
			final int from = path[0], to = path[path.length - 1];
			// a loop needs three; a link between junctions needs a bend, in case it has a twin
			raw.minSegments[c] = from == to ? 3 : inc.degree(from) > 2 && inc.degree(to) > 2 ? 2 : 1;
			for (int i = 1; i < path.length; i++) {
				raw.addSegment(path[i - 1], path[i], c);
			}
		}
		return raw;
	}

	private static Network.Walls walls(Geometry domain, Coordinate[] pins, Map<Coordinate, Integer> index) {
		final double snap = 1e-9 * domain.getEnvelopeInternal().getDiameter();
		final List<Coordinate> nodes = new ArrayList<>();
		final List<int[]> segments = new ArrayList<>();
		for (Object ring : LinearComponentExtracter.getLines(domain)) {
			final Coordinate[] cs = withPins(((LineString) ring).getCoordinates(), pins, snap);
			int prev = -1;
			for (Coordinate c : cs) {
				final int v = index.computeIfAbsent(key(c), k -> {
					nodes.add(k);
					return nodes.size() - 1;
				});
				if (prev != -1 && prev != v) {
					segments.add(new int[] { prev, v });
				}
				prev = v;
			}
		}
		return new Network.Walls(nodes.stream().mapToDouble(c -> c.x).toArray(), nodes.stream().mapToDouble(c -> c.y).toArray(),
				segments.stream().mapToInt(s -> s[0]).toArray(), segments.stream().mapToInt(s -> s[1]).toArray());
	}

	/** The ring with a vertex added wherever a pin lies on one of its edges. */
	private static Coordinate[] withPins(Coordinate[] ring, Coordinate[] pins, double snap) {
		List<Coordinate> out = List.of(ring);
		for (Coordinate p : pins) {
			for (int i = 1; i < out.size(); i++) {
				final Coordinate a = out.get(i - 1), b = out.get(i);
				if (a.equals2D(p) || b.equals2D(p)) {
					break;
				}
				if (Distance.pointToSegment(p, a, b) <= snap) {
					out = new ArrayList<>(out);
					out.add(i, p);
					break;
				}
			}
		}
		return out.toArray(new Coordinate[0]);
	}

	private static void requireInside(Geometry domain, Network net) {
		final IndexedPointInAreaLocator locator = new IndexedPointInAreaLocator(domain);
		for (int s = 0; s < net.m; s++) {
			final double ax = net.x[net.a[s]], ay = net.y[net.a[s]], bx = net.x[net.b[s]], by = net.y[net.b[s]];
			final Coordinate mid = new Coordinate((ax + bx) / 2, (ay + by) / 2);
			if (locator.locate(mid) != Location.INTERIOR) {
				throw new IllegalArgumentException("curve leaves the domain near " + mid);
			}
		}
	}

	private static Coordinate key(Coordinate c) {
		return new Coordinate(c.x + 0.0, c.y + 0.0); // XY only, and no negative zero
	}

	/**
	 * One small egg per polygon, at the centre of its largest inscribed circle. (The
	 * reference code, given no curve, starts from a mesh triangle; there is no mesh
	 * here, and bending energy makes short work of anything with corners.) It isn't
	 * a circle because a symmetric seed in a symmetric domain has no reason to
	 * buckle, and can grow into a plain ring.
	 */
	static Geometry seed(Geometry domain, double radius) {
		requirePolygonal(domain);
		final GeometryFactory f = domain.getFactory();
		final List<LineString> out = new ArrayList<>();
		for (Object o : PolygonExtracter.getPolygons(domain)) {
			final Polygon p = (Polygon) o;
			final double tolerance = Math.sqrt(p.getArea()) / 100;
			final LineString spoke = MaximumInscribedCircle.getRadiusLine(p, tolerance);
			final Coordinate c = spoke.getCoordinateN(0);
			final double r = Math.min(radius, spoke.getLength() / 2);
			final int n = 32;
			final Coordinate[] egg = new Coordinate[n + 1];
			for (int i = 0; i < n; i++) {
				final double t = 2 * Math.PI * i / n, reach = r * (0.8 + 0.12 * Math.cos(t - 0.4) + 0.08 * Math.cos(2 * t + 1.3));
				egg[i] = new Coordinate(c.x + reach * Math.cos(t), c.y + reach * Math.sin(t));
			}
			egg[n] = egg[0];
			out.add(f.createLinearRing(egg));
		}
		return out.size() == 1 ? out.get(0) : f.createMultiLineString(out.toArray(new LineString[0]));
	}
}
