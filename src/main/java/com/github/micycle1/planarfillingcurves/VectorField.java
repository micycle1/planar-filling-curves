package com.github.micycle1.planarfillingcurves;

import org.locationtech.jts.math.Vector2D;

/**
 * Directions for the curve to follow. Only the line matters, not which way along
 * it a vector points; longer vectors pull harder, and zero has no effect.
 * Each node's direction is sampled at most once per step.
 */
@FunctionalInterface
public interface VectorField {
	Vector2D at(double x, double y);
}
