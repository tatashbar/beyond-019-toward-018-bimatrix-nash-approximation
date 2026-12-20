# Discovery of rows 1 through 39 for 0.18630

Run `sh replay.sh` in this folder using Python 3. The script reconstructs
the 39 exact rows in `low30` from the saved proposals in `low30.lst` and
compares the results byte for byte. This checks the conversion only.
Use the full rational verifiers in the main package to check the inequalities.

The conversion rounds each decimal proposal to the nearest multiple of
10^(-9), with ties to even. It then computes both Q values and
p = p0 - 0.2383 (1/2 - B f - (1/2 - B) g) exactly as rational numbers.
The fixed guard p0 is 0.11045 through row 19, 0.10965 through row 36
and 0.1071 thereafter. The first 18 rows use (V, sigma) = (0.012, 0.48).
Rows 19 through 39 use (0.016, 0.515), with a saving on the first fast
interval only. Rows 18 and 19 overlap at the label transition.

To rerun the optional numerical search, use `sh replay.sh --fit`.
The starting proposals in `low35.lst` are inputs to this experiment.
The script calls SciPy SLSQP on a sampled grid, adds points with high
residuals and repeats. The grid includes endpoints from the earlier
search and need not cover the final intervals. Its residual estimates
are never used as proofs. The full check uses the actual closed domains.

The fitting environment was Linux x86_64, CPython 3.12.16, NumPy 2.3.5,
SciPy 1.17.0 and GNU C++ 14.2.0 with one OpenBLAS thread.
Compiler optimizations and machine arithmetic may change fitted values.
The default replay requires no optimizer or compiled code.
