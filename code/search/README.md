# Reconstructing the proposed table

From the package root run `sh search/replay.sh`. This reconstructs the 128 rows and compares every byte with `proof/bands.txt`. CPython 3.12.16 was used. The saved data include intermediate proposals. This is a reproducible assembly of the table, not a transcript of every exploratory optimization.

* Bands 1–39 come from the lower search. Bands 40–50 use the intermediate fit. Their saved proposals and conversion programs are in `low` and `mid`.
* Bands 51–63 and 119–128 use the original endpoints in `predecessor.txt` and selected rows of the saved searches in `fit`. A row number in a fit file is the index in the older numerical grid. The map is plus 18 for rows 33–45 and plus 45 for rows 74–83. Rows 43, 78 and 80–83 reuse the predecessor parameters with recomputed response gains. The script reads only the selected lines starting with `row`. Earlier grid scores, including optimistic estimates of the switch saving, have no proof status.
* Bands 64–86 use the `high` reconstruction. It splits one old interval at 9/8. Bands 87–118 use `detail`. Its 32 rows split six original intervals into groups of 7, 8, 8, 4, 4 and 1. The interpolation is rounded to rational values before certification.
* The earlier table is copied from the archived input. The programs in this directory propose numbers only. Run `sh proof/check.sh` to prove the inequalities.

The optional historical fitting code for some groups uses NumPy 2.3.5, SciPy 1.17.0, and GCC 14.2.0. Full floating-point optimization is platform dependent. The direct reconstruction above uses saved proposals. No external optimizer is needed by either rational verifier.
