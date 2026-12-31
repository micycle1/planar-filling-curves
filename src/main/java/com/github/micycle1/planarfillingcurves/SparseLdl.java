package com.github.micycle1.planarfillingcurves;

import java.util.Arrays;

/**
 * Direct solver for sparse symmetric positive-definite systems: an up-looking
 * LDL<sup>T</sup> factorisation. No fill-reducing ordering is applied; the
 * caller numbers unknowns along the curve, which leaves the matrix banded (plus
 * one dense row per closed loop), so the factor stays linear in size.
 */
final class SparseLdl {

	private final int n;
	private int count;
	private int[] row, col;
	private double[] val;

	SparseLdl(int n, int capacity) {
		this.n = n;
		row = new int[capacity];
		col = new int[capacity];
		val = new double[capacity];
	}

	/** Accumulates v at (i, j). Give each symmetric pair once, in either order. */
	void add(int i, int j, double v) {
		if (count == val.length) {
			final int c = Math.max(16, 2 * count);
			row = Arrays.copyOf(row, c);
			col = Arrays.copyOf(col, c);
			val = Arrays.copyOf(val, c);
		}
		row[count] = Math.min(i, j);
		col[count] = Math.max(i, j);
		val[count++] = v;
	}

	/** Factorises, then overwrites each right-hand side with its solution. */
	void solve(double[]... rhs) {
		// upper triangle by column; duplicate entries are harmless, they get summed below
		final int[] ap = new int[n + 1];
		for (int k = 0; k < count; k++) {
			ap[col[k] + 1]++;
		}
		for (int k = 0; k < n; k++) {
			ap[k + 1] += ap[k];
		}
		final int[] ai = new int[count];
		final double[] ax = new double[count];
		final int[] next = Arrays.copyOf(ap, n);
		for (int k = 0; k < count; k++) {
			final int p = next[col[k]]++;
			ai[p] = row[k];
			ax[p] = val[k];
		}

		// symbolic: elimination tree and column counts of L
		final int[] parent = new int[n], flag = new int[n], lnz = new int[n];
		for (int k = 0; k < n; k++) {
			parent[k] = -1;
			flag[k] = k;
			for (int p = ap[k]; p < ap[k + 1]; p++) {
				for (int i = ai[p]; flag[i] != k; i = parent[i]) {
					if (parent[i] == -1) {
						parent[i] = k;
					}
					lnz[i]++;
					flag[i] = k;
				}
			}
		}
		final int[] lp = new int[n + 1];
		for (int k = 0; k < n; k++) {
			lp[k + 1] = lp[k] + lnz[k];
		}

		// numeric: row k of L is the solution of a sparse triangular system
		final int[] li = new int[lp[n]];
		final double[] lx = new double[lp[n]], d = new double[n], y = new double[n];
		final int[] pattern = new int[n], path = new int[n];
		Arrays.fill(lnz, 0);
		Arrays.fill(flag, -1);
		for (int k = 0; k < n; k++) {
			int top = n;
			flag[k] = k;
			for (int p = ap[k]; p < ap[k + 1]; p++) {
				y[ai[p]] += ax[p];
				int len = 0;
				for (int i = ai[p]; flag[i] != k; i = parent[i]) {
					path[len++] = i;
					flag[i] = k;
				}
				while (len > 0) {
					pattern[--top] = path[--len];
				}
			}
			d[k] = y[k];
			y[k] = 0;
			for (; top < n; top++) {
				final int i = pattern[top];
				final double yi = y[i];
				y[i] = 0;
				final int end = lp[i] + lnz[i];
				for (int p = lp[i]; p < end; p++) {
					y[li[p]] -= lx[p] * yi;
				}
				final double lki = yi / d[i];
				d[k] -= lki * yi;
				li[end] = k;
				lx[end] = lki;
				lnz[i]++;
			}
			if (!(d[k] > 0)) {
				throw new ArithmeticException("Hessian is not positive definite (pivot " + k + " = " + d[k] + ")");
			}
		}

		for (double[] b : rhs) {
			for (int j = 0; j < n; j++) {
				for (int p = lp[j]; p < lp[j + 1]; p++) {
					b[li[p]] -= lx[p] * b[j];
				}
			}
			for (int j = n - 1; j >= 0; j--) {
				double s = b[j] / d[j];
				for (int p = lp[j]; p < lp[j + 1]; p++) {
					s -= lx[p] * b[li[p]];
				}
				b[j] = s;
			}
		}
	}
}
