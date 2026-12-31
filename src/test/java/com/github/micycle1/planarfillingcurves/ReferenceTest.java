package com.github.micycle1.planarfillingcurves;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.io.IOException;
import java.io.InputStream;
import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.List;
import java.util.Scanner;
import java.util.StringTokenizer;

import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;
import org.junit.jupiter.params.provider.ValueSource;
import org.locationtech.jts.math.Vector2D;

/**
 * Compares the port with the authors' C++ (github.com/yutanoma/surface-filling-curve-flows),
 * run on flat triangle meshes. Each fixture holds states dumped from that program,
 * with the medial radii and descent direction it computed there, and the state it
 * moved to next.
 */
class ReferenceTest {

	record State(int iteration, double[][] nodes, int[][] segments) {
	}

	record Fixture(Network.Walls walls, State initial, List<State> before, List<State> after) {
	}

	static Fixture read(String name) throws IOException {
		try (InputStream in = ReferenceTest.class.getResourceAsStream(name + ".txt")) {
			return parse(new String(in.readAllBytes(), StandardCharsets.UTF_8));
		}
	}

	static Fixture parse(String text) {
		final String[] lines = text.split("\n");
		Network.Walls walls = null;
		State initial = null;
		final List<State> before = new ArrayList<>(), after = new ArrayList<>();
		int p = 0;
		while (p < lines.length) {
			final String[] head = lines[p++].split(" ");
			final int k = head.length == 4 ? 1 : 0, n = Integer.parseInt(head[1 + k]), m = Integer.parseInt(head[2 + k]);
			final double[][] nodes = new double[n][];
			final int[][] segments = new int[m][2];
			for (int i = 0; i < n; i++) {
				final StringTokenizer t = new StringTokenizer(lines[p++]);
				nodes[i] = new double[t.countTokens()];
				for (int j = 0; j < nodes[i].length; j++) {
					nodes[i][j] = Double.parseDouble(t.nextToken());
				}
			}
			for (int i = 0; i < m; i++) {
				final Scanner s = new Scanner(lines[p++]);
				segments[i][0] = s.nextInt();
				segments[i][1] = s.nextInt();
			}
			final State s = new State(k == 1 ? Integer.parseInt(head[1]) : -1, nodes, segments);
			switch (head[0]) {
				case "walls" -> {
					final double[] x = new double[n], y = new double[n];
					final int[] a = new int[m], b = new int[m];
					for (int i = 0; i < n; i++) {
						x[i] = nodes[i][0];
						y[i] = nodes[i][1];
					}
					for (int i = 0; i < m; i++) {
						a[i] = segments[i][0];
						b[i] = segments[i][1];
					}
					walls = new Network.Walls(x, y, a, b);
				}
				case "initial" -> initial = s;
				case "step" -> before.add(s);
				default -> after.add(s);
			}
		}
		return new Fixture(walls, initial, before, after);
	}

	static Network network(Network.Walls walls, State s) {
		final Network net = new Network(walls, 0, 0);
		for (double[] v : s.nodes) {
			net.addNode(v[0], v[1], v[2] == 1);
		}
		for (int[] e : s.segments) {
			net.addSegment(e[0], e[1], 0);
		}
		net.minSegments = new int[] { 1 };
		return net;
	}

	/** The settings each fixture was generated with. */
	static FillingCurve configure(String name, Network net) {
		double r = 0.05, h = 0.01;
		switch (name) {
			case "powers" -> { // away from p = q = 2 the reference depends on units; at radius 1 its units are ours
				r = 1;
				h = 0.2;
			}
			case "jagged74" -> {
				r = 0.07309569729404945;
				h = 0.022286130616498374;
			}
			case "jagged98" -> {
				r = 0.029637555095803344;
				h = 0.011048013821717906;
			}
			case "jagged275" -> {
				r = 0.050851648992200175;
				h = 0.018929900710527796;
			}
			default -> {
			}
		}
		final FillingCurve f = new FillingCurve(net, r).setSegmentLength(h).setMaxRadius(5 * r);
		switch (name) {
			case "powers" -> f.setPowers(1.5, 3);
			case "alignment" -> f.setAlignment((x, y) -> new Vector2D(1, 0.5), 1);
			case "bending" -> f.setBending(5);
			case "density" -> f.setDensity((x, y) -> 1 + 2 * x);
			default -> {
			}
		}
		return f;
	}

	/** From each dumped state: same discs, same descent direction, same next state. */
	@ParameterizedTest
	@ValueSource(strings = { "square", "hole", "pinned", "powers", "alignment", "bending", "density", "jagged74", "jagged98", "jagged275" })
	void eachStepMatches(String name) throws IOException {
		final Fixture fx = read(name);
		assertTrue(fx.before.size() > 3);
		for (int k = 0; k < fx.before.size(); k++) {
			final Network net = network(fx.walls, fx.before.get(k));
			final FillingCurve f = configure(name, net).resume();
			final String at = name + " iteration " + fx.before.get(k).iteration;
			final double r = f.getRadius();
			final int w = fx.walls.count;

			final Energy e = Energy.measured(net, f.parameters());
			final Energy.Descent d = Energy.descend(net, f.parameters());
			for (int i = w; i < net.n; i++) {
				if (net.fixed[i]) {
					continue;
				}
				final double[] ref = fx.before.get(k).nodes[i - w];
				assertEquals(ref[5], e.rMinus[i], 1e-6 * r, at + " r- of " + i);
				assertEquals(ref[6], e.rPlus[i], 1e-6 * r, at + " r+ of " + i);
				assertEquals(ref[3], d.dx()[i], 1e-6 * r, at + " dx of " + i);
				assertEquals(ref[4], d.dy()[i], 1e-6 * r, at + " dy of " + i);
			}
			f.step();
			assertSame(at, fx.after.get(k), f.network(), 1e-6 * r);
		}
	}

	/** The original had to backtrack this many times in each of its first few steps. */
	@ParameterizedTest
	@CsvSource({ "jagged74, 1 0 0", "jagged98, 0 0 3 6", "jagged275, 0 2 0" })
	void backtracksWhenReferenceDoes(String name, String counts) throws IOException {
		final Fixture fx = read(name);
		final FillingCurve f = configure(name, network(fx.walls, fx.initial));
		for (String c : counts.split(" ")) {
			assertEquals(Math.pow(0.8, Integer.parseInt(c)), f.step().fraction(), 1e-12);
		}
	}

	/** Left to run from the initial curve, without being put back on the rails at each step. */
	@ParameterizedTest
	@ValueSource(strings = { "square", "hole", "pinned", "powers", "alignment", "bending", "density", "jagged74", "jagged98", "jagged275" })
	void wholeRunMatches(String name) throws IOException {
		final Fixture fx = read(name);
		final FillingCurve f = configure(name, network(fx.walls, fx.initial));
		int k = 0;
		for (State s : fx.before) {
			for (; k < s.iteration; k++) {
				f.step();
			}
			assertSame(name + " iteration " + k, s, f.network(), 1e-3 * f.getRadius());
		}
	}

	static void assertSame(String at, State ref, Network net, double tolerance) {
		final int w = net.walls.count;
		assertEquals(ref.nodes.length, net.n - w, at + " node count");
		assertEquals(ref.segments.length, net.m, at + " segment count");
		for (int i = 0; i < ref.nodes.length; i++) {
			assertEquals(ref.nodes[i][0], net.x[w + i], tolerance, at + " x of " + i);
			assertEquals(ref.nodes[i][1], net.y[w + i], tolerance, at + " y of " + i);
		}
		for (int s = 0; s < net.m; s++) {
			assertEquals(ref.segments[s][0], net.a[s], at + " segment " + s);
			assertEquals(ref.segments[s][1], net.b[s], at + " segment " + s);
		}
	}
}
