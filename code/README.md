# Programs and data

This folder holds the programs, data and saved outputs of the paper *Beyond 0.19, Toward 0.18: Polynomial-Time Approximation of Bimatrix Nash Equilibria* (`../paper/beyond_019_toward_018.pdf`). Section numbers below are those of the paper. Theorem 1 gives a deterministic polynomial-bit-time construction of independent rational strategies with both additive regrets at most 753/4000 = 0.18825 on explicitly given rational bimatrix games with entries in [0,1]. Section 6 treats the tail optimization separately. Section 7 compares admissible and optimizing witnesses and gives a large fixed delay. Appendix A records the dated sources and the checks of earlier work. Appendix B prints all 83 rows of the certificate.

## Check the main result

Use a writable copy. From this folder (`code/`) run

    sha256sum -c SHA256SUMS
    sh proof/check.sh > replay.log
    diff -u proof/replication.log replay.log

On Windows compare the outputs with `diff --strip-trailing-cr`.

The main checks require only a POSIX shell and the Python standard library. The recorded run used CPython 3.12.16 on Linux. The checks need Python 3.10 or later. Run them as written; `python3 -I` stops the import of mixed.py, price_sec.py and startup.py. Approximate run times on an ordinary desktop: `certify.py` about 3 minutes, the independent verifier `independent_sec.py` 5 to 7 minutes, the scalar audit `audit_scalar.py` about 1.5 minutes, the other steps of `proof/check.sh` well under a minute together, `parallel/check.sh` about 7 minutes, and the kept checks of the earlier calculation in `prior/regret-018875/` about 6 minutes. No LP solver, network or external data is needed. The verifiers implement the proof checks. The game algorithm is specified mathematically in Section 3. A run of it to its theoretical time limit would be impractical.

`proof/check.sh` runs, in this order, `data_check.py`, `regrets.py`, `delay.py`, `startup.py`, `optimal.py`, `shift_tests.py`, `extra_checks.py`, `obstruction.py`, and then the three verifiers `certify.py` (with `mixed.py`), `independent_sec.py` (with `price_sec.py`) and `audit_scalar.py`, with the parameters listed in the script.

The two full verifiers use the same analytic reduction and rational data. They can use floating point to propose slope multipliers. Only exact rational comparisons can certify acceptance. A failed check returns a nonzero exit code. Different proposal paths can change subdivision counts across systems. The column "Price leaves" gives the number of accepted slope intervals of the price check; the program output uses the same name.

| Check | Price leaves | Accepted boxes | Maximum depth | Largest ceiling in billionths |
|---|---:|---:|---:|---:|
| `certify.py` with `mixed.py` | 10,979 | 11,188 | 19 | -1011 |
| `independent_sec.py` with `price_sec.py` | 10,970 | 11,188 | 19 | -1011 |
| `audit_scalar.py` | not checked (scalar part only) | 11,721 | 19 | -1027 |

The required ceiling is -1000. The analytic error is less than 7.473 billionths. The first program integrates sorted affine envelopes using tangent bounds. The independent version uses active intervals, exact trapezoids and Bernstein coefficients. The scalar audit uses larger curvature constants and a different quartic estimate. The check script shows every parameter. It runs the independent verifier with Python optimization (`-O`) on purpose, to test that its explicit checks remain in force.

### Data and smaller checks

Each row in `proof/bands.txt` has 13 rational fields.

    upper F1 F2 kappa p rho nu omega Q K0 C V b1

A final upper endpoint of zero denotes (1-r)/r. The three labels begin at rows 1, 12 and 33. The switching thresholds and conditional branches are in Section 5. The test on each branch includes its endpoints.

- `proof/data_check.py` compares the printed table `proof/table.tex` with the data and checks the analytic root bracket of Section 7.3. The paper prints the same values in Appendix B. In the `proof/` folder, running it with `--render` regenerates `table.tex`.
- `proof/startup.py` and `proof/delay.py` check the adversarial families of Sections 7.1 and 7.4. `proof/optimal.py` uses the startup payoff entries to verify both exact LP values of Theorem 4 and the 1/400 stability calculation.
- `proof/obstruction.py` and the two tables `proof/failed_018825.txt` and `proof/failed_01882.txt` preserve the failed estimates at 0.18825 and 0.18820 (Section 8.2). They constrain specific proof methods and coefficients.
- `proof/shift_tests.py` provides regression tests of the shift and of the price identities of the main proof (Section 4); their proofs are analytic. Theorem 2 (Section 6) is proved analytically and is not tested by a program. `proof/extra_checks.py` checks the global error and the effect of the sharper integral at one failed trial.
- `proof/regrets.py` checks nonnegativity, unit mass and dimensions, then reports both regrets exactly. Pass a JSON object with A, B, x and y. Use integers or quoted fractions. The examples below reproduce the fixed-row repair of Section 3.2.

      python3 proof/regrets.py proof/repair_before.json
      python3 proof/regrets.py proof/repair_after.json

  The examples give row regrets 1/5 and 753/4000, respectively, with zero column regret in both cases.

## Optional checks of earlier calculations and of public work

Each command below is independent of the main verification.

    sh parallel/check.sh > parallel-replay.log
    diff -u parallel/replication.log parallel-replay.log
    sh benchmarks/check.sh
    sh discovery/run.sh

- `prior/` holds the programs, data and logs of an earlier calculation of ours with the constant 0.18875. The archive of that calculation is not included; its programs, data, logs, licence notice and manifest are kept unchanged in `prior/regret-018875/` (its manuscript, bibliography, PDF and README are left out). Therefore `prior/check.sh` and `prior/regret-018875/check.sh` are kept as they were but cannot run as is: the first checks the SHA-256 of the archive, and the second starts with `data_check.py`, which needs the printed table `table.tex` of that earlier text. What a reader can still run, from `prior/regret-018875/`:

      sha256sum -c --ignore-missing SHA256SUMS
      python3 -B regrets.py
      python3 -B delay.py
      python3 -B startup.py
      python3 -B certify.py bands.txt .18875 .261 .001 .03 .069 .85 .44999 .82999 .00001 .117 .041 .45 .68 .026
      python3 -B -O independent_sec.py bands.txt .18875 .261 .001 .03 .069 .85 .44999 .82999 .00001 .117 .041 .45 .68 .026

  The first line checks the kept files against the manifest of the archive. The other five commands are those of `prior/regret-018875/check.sh` after `data_check.py`; their output, in this order, should equal `replication.log` (the same as `prior/replayed.log`) from its second line on; the first line of that log is the output of `data_check.py`. From `prior/`, the separate scalar audit is

      python3 -B audit_scalar.py regret-018875/bands.txt .18875 .261 .001 .03 .069 .85 .44999 .82999 .00001 .117 .041 .45 .68 .026

  and its output should equal `prior/audit_scalar.log`.
- `parallel/` contains the programs, data and logs of a separate calculation of ours with the constant 0.1889 (its manuscript, bibliography and build script are left out; `rows.tex`, the printed table read by `check_table.py`, is kept). `parallel/check.sh` runs as is.
- `benchmarks/` contains selected checks of public work: Cogentic, Gondauri, Kadlec and Wu and Peng. Appendix A of the paper describes the extent of each check. The script uses SymPy 1.14.0, mpmath 1.3.0 and GNU g++ 14.2.0 with C++17 and the undefined behavior sanitizer. **It runs one program of other authors:** `benchmarks/wu/upstream_verify.py`, an unmodified copy of `verify.py` of Wu and Peng from https://github.com/zxcipo753/bimatrix-epsilon-nash-01938 at commit ca769579d467 (Zenodo doi:10.5281/zenodo.25370009), copyright 2026 Peiwei Wu and Qian Peng, MIT License (`benchmarks/wu/LICENSE`). See `benchmarks/gondauri/README.md` for the separate replay of Gondauri's own archive, which is not included here and which runs that author's programs; only the independent checks are needed by the script.
- `discovery/` uses GNU g++ 14.2.0, NumPy 2.3.5, SciPy 1.17.0 and CPython 3.12.16 to refit the trial tables. It compiles a local shared library and creates working files in that folder. It matches the three archived trial tables on the reference platform. Different machines and LP tie rules can affect the fit. This optional search cannot certify any theorem.
- `supplied/` contains the original manifest and the reference logs of the first version of the 0.18825 calculation, kept for provenance. The paths named in the manifest describe that first version; use `SHA256SUMS` in this folder to check the present files. All 52 checksums of that first version matched, and its unmodified proof log was reproduced before the present version was made. The archive of that first version had SHA-256 67e1cbee3790920ed21aa92dfe145b279e0b6d463b1e7dcc6287736341d14c54.

The revised independent checker replaces an obsolete 0.135 tail-length check with 0.20. The table regeneration includes the cross-reference label. The certificate, coefficient search and proof parameters are unchanged. The main log includes the additional tests. The files that come from other authors, with their licences, are listed in `../THIRD_PARTY.md`.

## The paper

The LaTeX source of the paper is `../paper/beyond_019_toward_018.tex`, one file with the reference list inside. Run pdfLaTeX three times on it; no BibTeX is needed.
