package com.github.micycle1.planarfillingcurves;

import java.util.Arrays;

/**
 * Independent tridiagonal systems in chain order. A closed chain also couples
 * its first and last unknowns. Eliminating in order leaves just one extra row
 * of fill, the last row of the chain.
 */
final class TridiagonalLdl implements Ldl {

	private int[] offsets;
	private double[] diagonal = {}, lower = {};
	private double[] border; // allocated only for cyclic systems

	TridiagonalLdl() {
	}

	TridiagonalLdl(int[] offsets) {
		reset(offsets);
	}

	/** Start a new assembly. Chain k occupies [offsets[k], offsets[k+1]). Empty chains are allowed. */
	void reset(int[] offsets) {
		this.offsets = offsets;
		final int n = offsets[offsets.length - 1];
		if (diagonal.length < n) {
			final int capacity = Math.max(n, 2 * diagonal.length);
			diagonal = new double[capacity];
			lower = new double[capacity];
			border = null;
		} else {
			Arrays.fill(diagonal, 0, n, 0);
			Arrays.fill(lower, 0, n, 0);
			if (border != null) {
				Arrays.fill(border, 0, n, 0);
			}
		}
	}

	@Override
	public void add(int i, int j, double v) {
		if (i == j) {
			diagonal[i] += v;
		} else if (Math.abs(i - j) == 1) {
			lower[Math.min(i, j)] += v;
		} else {
			// Only the closing edge of a loop can skip an unknown.
			if (border == null) {
				border = new double[diagonal.length];
			}
			border[Math.min(i, j)] += v;
		}
	}

	@Override
	public void solve(double[]... rhs) {
		for (int k = 1; k < offsets.length; k++) {
			final int first = offsets[k - 1], last = offsets[k] - 1;
			if (first <= last) {
				solveChain(first, last, rhs);
			}
		}
	}

	private void solveChain(int first, int last, double[][] rhs) {
		final boolean cyclic = border != null && border[first] != 0;
		// For a loop, keep the last unknown separate from the tridiagonal part.
		final int end = cyclic ? last - 1 : last;
		if (cyclic) {
			border[end] = lower[end];
		}
		for (int i = first; i <= last; i++) {
			final double d = diagonal[i];
			if (!(d > 0)) {
				throw new ArithmeticException("Hessian is not positive definite (pivot " + i + " = " + d + ")");
			}
			if (i < end) {
				final double a = lower[i];
				lower[i] = a / d;
				diagonal[i + 1] -= lower[i] * a;
				if (cyclic) {
					border[i + 1] -= lower[i] * border[i];
				}
			}
			if (cyclic && i < last) {
				final double a = border[i];
				border[i] = a / d;
				diagonal[last] -= border[i] * a;
			}
		}
		for (double[] b : rhs) {
			for (int i = first; i < last; i++) {
				if (i < end) {
					b[i + 1] -= lower[i] * b[i];
				}
				if (cyclic) {
					b[last] -= border[i] * b[i];
				}
			}
			b[last] /= diagonal[last];
			for (int i = last - 1; i >= first; i--) {
				double s = b[i] / diagonal[i];
				if (i < end) {
					s -= lower[i] * b[i + 1];
				}
				if (cyclic) {
					s -= border[i] * b[last];
				}
				b[i] = s;
			}
		}
	}
}
