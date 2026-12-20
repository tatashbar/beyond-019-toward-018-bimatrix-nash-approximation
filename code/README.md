# Programs and data

This folder holds the programs, data and saved outputs of the paper *Beyond 0.19, Toward 0.18: Polynomial-Time Approximation of Bimatrix Nash Equilibria*, version 1.1 (`../paper/beyond_019_toward_018.pdf`). Section and annex numbers below are those of the paper. Theorem 1 gives a deterministic polynomial-bit-time construction of independent rational strategies with both additive regrets at most 1863/10000 = 0.18630 on explicitly given rational bimatrix games with entries in [0,1]. Section 4 outlines the proof and Annex A gives it in full. Annex B gives the tests of the new estimates, two earlier failed attempts and two obstructions, Annex C the running-time example and the exact-search test, and Annex E prints all 128 rows of the certificate.

The folders `proof/` and `search/` are kept exactly as they were produced with the new calculation. The LaTeX sources of the working draft of that calculation are not included, except `proof/table.tex`, the printed certificate table that `display.py` compares with `bands.txt`; the paper in `../paper/` is the text of record, and its Annex E is typeset from that table.

## Check the main result

Use a writable copy. From this folder (`code/`) run

    sha256sum -c SHA256SUMS
    sh proof/check.sh

Verify the digests first, because a new check replaces the saved logs in `proof/logs/`, `proof/certify.log`, `proof/independent.log` and `proof/tests.log`.

The main checks require only a POSIX shell and the Python standard library. The recorded run used CPython 3.12.16. The checks need Python 3.10 or later. No LP solver, network or external data is needed. The verifiers implement the proof checks. The game algorithm is specified mathematically in Section 3. A run of it to its theoretical time limit would be impractical.

`proof/check.sh` runs `proof/prelim` and then `proof/runfast`.

- `proof/prelim` reads the constants of the paper from `proof/params` and runs `display.py` (the printed table `table.tex` against `bands.txt`), `regrets.py`, `delay.py`, `reject_low.py`, `obstruction.py`, `obstruction_alt.py`, `stress.py` at the five targets of Annex B.3, `compare_prices.py`, `check_forecast.py`, `auditforecast.py`, `diag.py`, `suffix_test.py`, `prefix_comparison.py`, `suffix_comparison.py` and `integral_test.py`.
- `proof/runfast` reads `proof/params` and runs the two verifiers, `certify.py` (with `newprice.py`, `lowprice.py`, `joint.py` and `forecast.py`) and `independent_sec.py` (with `price_sec.py`, `low_sec.py`, `joint_sec.py` and `forecast_sec.py`), with four workers each, and then the collector `collect.py`, which requires exactly one successful record per band from each verifier and rejects any upper bound above -1000 billionths.

**The constants of the paper are in `proof/params`.** `certify.py` has built-in default values that differ from the paper; it checks the certificate of the paper only when `proof/params` has been read, as `prelim` and `runfast` do. To run one process at a time, from `proof/`:

    unset CERT_WORKERS CERT_RANK
    . ./params
    python3 -B certify.py "$@"
    python3 -B -O independent_sec.py "$@"

The two verifiers use the same analytic reduction and rational data. They can use floating point to propose multipliers. Only exact rational comparisons can certify acceptance. A failed check returns a nonzero exit code. Different proposal paths can change subdivision counts across systems.

| Check | Closed price intervals | Scalar boxes | Maximum depth | Largest upper bound in billionths |
|---|---:|---:|---:|---:|
| `certify.py` | 40,504 | 34,854 | 18 | -1005 |
| `independent_sec.py` | 38,390 | 34,854 | 18 | -1005 |

The required bound is -1000. The analytic error is less than 8 billionths. The price-interval counts in the table are those of the recorded logs. A complete re-run of the published programs on the published data (CPython 3.11, Windows), made for version 1.1, passed all 128 bands in both programs with the same 34,854 boxes, maximum depth 18 and bound -1005, and gave 42,035 and 39,923 price intervals; the difference is confined to bands 40 to 50. The number of price intervals depends on subdivision points proposed in floating point, and every interval is accepted by exact rational comparison; the cause of the difference was not determined. The two programs differ only at band 127 in the rounded outputs (-99884 and -99883 billionths). The independent verifier is run with Python optimization (`-O`) on purpose, to test that its explicit checks remain in force.

### Data and smaller checks

Each row in `proof/bands.txt` has 18 rational fields, and 20 on the first two labels (rows 1 to 39), in the order of Table 1 of the paper:

    u F1 F2 kappa p rho nu omega Q K0 C V b1 xi0 sM C2 kappa2 Q2 [eps2 s-2]

A final upper endpoint of zero denotes (1-r)/r. The four labels occupy rows 1-18, 19-39, 40-50 and 51-128. The test on each band includes its endpoints.

- `proof/display.py` compares the printed table `proof/table.tex` with the data. The paper prints the same values in Annex E.
- `proof/delay.py` checks the four-row game of Annex C.1.
- `proof/obstruction.py`, `proof/obstruction_alt.py` and `proof/diag.py` compute the lower bounds of Theorems 2 and 3 (Annexes B.4 and B.5). They constrain specific proof methods and coefficients.
- `proof/prior73.txt`, `proof/failed_low.txt`, `proof/reject_low.py` and `proof/stress.py` preserve and check the two earlier failed attempts of Annex B.3.
- `proof/prefix_comparison.py` and `proof/suffix_comparison.py` compute the two tests of Annex B.2.
- `proof/compare_prices.py`, `proof/check_forecast.py`, `proof/auditforecast.py`, `proof/suffix_test.py` and `proof/integral_test.py` are regression tests of the price, predictor and integral formulas; the proofs of these formulas are analytic. `proof/audit-forecasts.md` describes the predictor tests.
- `proof/regrets.py` checks nonnegativity, unit mass and dimensions, then reports both regrets exactly. Pass a JSON object with A, B, x and y, using integers or quoted fractions, for example `python3 -B proof/regrets.py proof/profile.json`.

## Optional: reassembling the table

    sh search/replay.sh

reassembles the 128 rows from saved floating-point proposals and compares them byte for byte with `proof/bands.txt`. It certifies nothing; see `search/README.md`. The optional historical fitting programs in `search/` (including the C++ files) need NumPy, SciPy and a C++ compiler and are not needed for the proof.

## Files

`SHA256SUMS` lists the SHA-256 digest of every file in this folder. The file `proof/LICENSE-Wu-Peng.txt` is the MIT notice of Wu and Peng for the adapted text (see `../THIRD_PARTY.md`).
