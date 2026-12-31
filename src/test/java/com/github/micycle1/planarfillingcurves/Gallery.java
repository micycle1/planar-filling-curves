package com.github.micycle1.planarfillingcurves;

import java.awt.BasicStroke;
import java.awt.Color;
import java.awt.Font;
import java.awt.Graphics2D;
import java.awt.RenderingHints;
import java.awt.image.BufferedImage;
import java.io.File;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;

import javax.imageio.ImageIO;

import org.locationtech.jts.awt.FontGlyphReader;
import org.locationtech.jts.awt.ShapeWriter;
import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.Envelope;
import org.locationtech.jts.geom.Geometry;
import org.locationtech.jts.geom.GeometryFactory;
import org.locationtech.jts.geom.util.GeometryFixer;
import org.locationtech.jts.io.WKTReader;
import org.locationtech.jts.math.Vector2D;

/**
 * Examples, drawn to gallery.png:
 *
 * <pre>
 * mvn test-compile exec:java -Dexec.classpathScope=test -Dexec.mainClass=com.github.micycle1.planarfillingcurves.Gallery
 * </pre>
 */
public final class Gallery {

	private static final int CELL = 480, COLUMNS = 4;
	private static final GeometryFactory GF = new GeometryFactory();

	private record Panel(String title, Geometry outline, Geometry curve, double width) {
	}

	public static void main(String[] args) throws Exception {
		final List<Panel> panels = new ArrayList<>();
		final Geometry square = new WKTReader().read("POLYGON ((0 0, 100 0, 100 100, 0 100, 0 0))");
		final Geometry disc = GF.createPoint(new Coordinate(50, 50)).buffer(50, 48);

		FillingCurve f = new FillingCurve(square, 2);
		f.run(120);
		panels.add(new Panel("default", square, f.getCurve(), 1.2));

		// a path through a shape, pinned to its boundary at both ends
		final Geometry holed = square.difference(GF.createPoint(new Coordinate(30, 62)).buffer(14)).difference(GF.createPoint(new Coordinate(68, 34)).buffer(18));
		final Coordinate in = new Coordinate(0, 15), out = new Coordinate(100, 85);
		f = new FillingCurve(holed, GF.createLineString(new Coordinate[] { in, new Coordinate(40, 40), new Coordinate(50, 60), out }), 2, in, out);
		f.run(150);
		panels.add(new Panel("pinned to walls, with holes", holed, f.getCurve(), 1.2));

		// strands sit 2r apart but also 2r from walls; growing the domain by r evens that out
		f = new FillingCurve(disc.buffer(1.5), 2.5).setBending(60);
		f.run(200);
		panels.add(new Panel("bending 60", disc, f.getCurve(), 1.8));

		f = new FillingCurve(disc, 1.6).setAlignment((x, y) -> new Vector2D(50 - y, x - 50).normalize(), 3);
		f.run(200);
		panels.add(new Panel("aligned to circles", disc, f.getCurve(), 1));

		f = new FillingCurve(square, 1).setLocalRadius((x, y) -> 1 + 3.5 * x / 100);
		f.run(200);
		panels.add(new Panel("radius 1 to 4.5", square, f.getCurve(), 0.7));

		f = new FillingCurve(square, 2).setPowers(1.5, 4);
		f.run(150);
		panels.add(new Panel("p = 1.5, q = 4", square, f.getCurve(), 1));

		// no domain: stop when you like the look of it
		f = new FillingCurve(null, GF.createPoint(new Coordinate(0, 0)).buffer(6), 2).setBending(5);
		for (int i = 0; i < 45; i++) {
			f.step();
		}
		panels.add(new Panel("open plane, 45 steps", null, f.getCurve(), 1.2));

		final Geometry letters = GeometryFixer.fix(FontGlyphReader.read("S&", new Font("Serif", Font.BOLD, 100), GF));
		f = new FillingCurve(letters.buffer(0.6), 1);
		f.run(200);
		panels.add(new Panel("a loop per letter", letters, f.getCurve(), 0.7));

		draw(panels, new File(args.length > 0 ? args[0] : "gallery.png"));
	}

	private static void draw(List<Panel> panels, File file) throws Exception {
		final int rows = (panels.size() + COLUMNS - 1) / COLUMNS;
		final BufferedImage image = new BufferedImage(COLUMNS * CELL, rows * CELL, BufferedImage.TYPE_INT_RGB);
		final Graphics2D g = image.createGraphics();
		g.setRenderingHints(Map.of(RenderingHints.KEY_ANTIALIASING, RenderingHints.VALUE_ANTIALIAS_ON, RenderingHints.KEY_STROKE_CONTROL,
				RenderingHints.VALUE_STROKE_PURE));
		g.setColor(new Color(0xFAF8F3));
		g.fillRect(0, 0, image.getWidth(), image.getHeight());
		for (int i = 0; i < panels.size(); i++) {
			final Panel p = panels.get(i);
			final Envelope e = (p.outline == null ? p.curve : p.outline).getEnvelopeInternal();
			final double scale = (CELL - 70) / Math.max(e.getWidth(), e.getHeight());
			final double cx = (i % COLUMNS + .5) * CELL, cy = (i / COLUMNS + .5) * CELL - 10;
			final ShapeWriter toShape = new ShapeWriter((from, to) -> to.setLocation(cx + (from.x - e.centre().x) * scale, cy - (from.y - e.centre().y) * scale));
			if (p.outline != null) {
				g.setColor(new Color(0xE4DFD3));
				g.fill(toShape.toShape(p.outline));
			}
			g.setColor(new Color(0x1D2B3A));
			g.setStroke(new BasicStroke((float) (p.width * scale), BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND));
			g.draw(toShape.toShape(p.curve));
			g.setFont(new Font("SansSerif", Font.PLAIN, 15));
			g.drawString(p.title, (int) (cx - g.getFontMetrics().stringWidth(p.title) / 2), (i / COLUMNS + 1) * CELL - 12);
		}
		ImageIO.write(image, "png", file);
	}
}
