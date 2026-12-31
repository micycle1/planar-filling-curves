package com.github.micycle1.planarfillingcurves;

/** Assembly and LDL<sup>T</sup> solution of a symmetric positive-definite system. */
interface Ldl {

	/** Accumulates v at (i, j). Give each symmetric pair once, in either order. */
	void add(int i, int j, double v);

	/** Factorises once, then overwrites each right-hand side with its solution. */
	void solve(double[]... rhs);
}
