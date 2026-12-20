# Intermediate label

Run `sh replay.sh` to reconstruct the eleven bands between .62998 and .823 at .18630. For a different target using the same four updated proposals and the original seven interior rows, run `python3 -B build.py .18635 c30 dd30` (substitute the desired rational threshold). The gain formulas are recomputed exactly.

An optional search rerun uses `sh replay.sh --fit`. The local programs use a floating SLSQP optimization on sampled constraints followed by a second fit of rows 10 and 11 at the revised discount parameters. The search used CPython 3.12.16, NumPy 2.3.5, SciPy 1.17.0 and g++ 14.2.0. The optimization can vary across environments. No search output by itself is a proof. Only the full rational verifiers certify the table.
