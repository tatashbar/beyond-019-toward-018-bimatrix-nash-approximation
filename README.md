# Beyond 0.19, Toward 0.18: Polynomial-Time Approximation of Bimatrix Nash Equilibria

Tohid Atashbar. Version 1.0.1, 20 December 2026. Not yet peer reviewed.
DOI for all versions: [10.5281/zenodo.25448540](https://doi.org/10.5281/zenodo.25448540); DOI of version 1.0.1: [10.5281/zenodo.25454046](https://doi.org/10.5281/zenodo.25454046); DOI of version 1.0: [10.5281/zenodo.25448541](https://doi.org/10.5281/zenodo.25448541).

## What this is

A paper (`paper/beyond_019_toward_018.pdf`, with its LaTeX source `paper/beyond_019_toward_018.tex`, one file with the reference list inside; the paper has no figures), and in `code/` the programs and data that check its finite certificate and its examples, with their saved outputs. `code/README.md` describes the folders `proof/` (the programs of the main result and the certificate `proof/bands.txt`), `prior/` and `parallel/` (the programs, data and logs of two earlier calculations of the author), `benchmarks/` (checks of public work), `discovery/` (the floating-point parameter search, which certifies nothing) and `supplied/` (the manifest and logs of the first version of the present calculation). A few files come from other authors (`THIRD_PARTY.md`). `CHANGES.md` records the versions.

## The question

We give a deterministic polynomial-time algorithm that finds an additive 0.18825-approximate Nash equilibrium of any explicitly listed rational bimatrix game with payoffs in [0,1]. The algorithm extends the security test and repair of Cogentic and the transposed tests, nested windows and averaging argument of Wu and Peng. The proof is computer-assisted and has not been peer reviewed or formally verified. When one player fixes a strategy, a linear program either finds a pair that can be repaired or returns a response that witnesses failure against every opposing action. The algorithm tests a mixture of two successive responses and stores it for later queries. To prove that a test must succeed, we use averages over longer windows to estimate where a payoff difference is positive on shorter windows. A rational certificate covering 83 intervals completes the argument. The time bound is theoretical: its constants, including the degree of the polynomial, are astronomically large. We also give games at target 0.18 on which arbitrary strict separation can sustain failure for the full search horizon, while maximizing the same linear program leads to success at the second fixed-row query. This separates two witness rules and leaves the general 0.18 guarantee open.

The main results:

- For every explicitly listed rational bimatrix game with payoffs in [0,1], a deterministic algorithm returns, in time polynomial in the input bit length, independent rational mixed strategies whose two regrets are both at most 753/4000 = 0.18825. The proof is computer-assisted: it ends in a rational certificate of 83 rows checked by exact rational programs.
- With the weighted mean of the slopes on the longest windows fixed, a worst distribution of slopes switches once from the largest slope to the smallest.
- On a family of games at targets r in [0.18, 0.180007], arbitrary strict separating witnesses can keep every test failing for the whole horizon, while maximizing the linear program (even within 1/400 of the optimum) succeeds at the second fixed-row test.

## Results and their status

Section numbers are those of the paper. Theorems and lemmas are numbered separately (Theorem 1 to 4, Lemma 1 and 2).

1. **Theorem 1 (main result), Sections 3 to 5.** The guarantee 753/4000 = 0.18825 in polynomial time for every game. *Computer-assisted: Sections 3 to 5 reduce a hypothetical run of failures to a scalar inequality in three means; the 83-row certificate `code/proof/bands.txt` (Appendix B) is checked in exact rational arithmetic by three programs (table below), which rely on the same analytic reduction.*
2. **Lemma 1 (projection error), Section 4.1.** *Proved.*
3. **Theorem 2 (extremal tail profile), Section 6.2, and the rational improvement of the tail estimate, Section 6.1.** *Proved; not tested by a program (the regression tests in `code/proof/shift_tests.py` cover the shift and the price identities of the main proof); not used in the certificate of Theorem 1.*
4. **Theorem 3 (counterexample for a specified family of updates), Section 7.1.** *Proved; the endpoint checks are exact rational computations by `code/proof/startup.py`.*
5. **Lemma 2 (concentration of a dual response) and Theorem 4 (two fixed-row tests suffice on the full family), Section 7.2.** *Proved; the LP values and the 1/400 calculation are checked exactly by `code/proof/optimal.py`.*
6. **A limitation of the common payoff bound, Section 7.3.** A proof that only reweights that bound cannot certify a target at or below r*, with 0.18103682 < r* < 0.18103683. *Proved; it concerns a proof method, not algorithms.*
7. **A four-row game with a long delay, Section 7.4.** The specified algorithm fails in its first B^(10^37 - 1) rounds. *Proved for the specified algorithm; witnesses checked by `code/proof/delay.py`.*
8. **Three obstructions, Section 8.2.** *Exact rational lower bounds at specified coefficients by `code/proof/obstruction.py`; they concern proof conditions, not games.*
9. **Appendix A.** Dated sources and checks of public work. *Computed checks of other work, not results of this paper.*

The three verifiers of the certificate (saved output `code/proof/replication.log`):

| Check | Price leaves | Accepted boxes | Maximum depth | Largest ceiling in billionths |
|---|---:|---:|---:|---:|
| `certify.py` with `mixed.py` | 10,979 | 11,188 | 19 | -1011 |
| `independent_sec.py` with `price_sec.py` | 10,970 | 11,188 | 19 | -1011 |
| `audit_scalar.py` | not checked (scalar part only) | 11,721 | 19 | -1027 |

The required ceiling is -1000. The analytic error is less than 7.473 billionths. Floating point may propose slope multipliers; only exact rational comparisons accept. Section 10 of the paper lists every statement with how it was checked.

## What is known and is used as such

The security tests, the fixed-row linear-programming test with its repair (their Lemma 2.3), and the averaging of failure inequalities over a history of strategies are those of Cogentic (2026). The transposed tests at each pure column with their cut and active-column inequalities, the reference trace, the nested windows, the aligned-projection estimate (Lemma 1 of the paper, their Lemma 5) and the monotonicity lemma for nested projections (their Lemma 7), with their proofs, are those of Wu and Peng (2026), whose guarantee is 0.1938; the paper restates them in its own notation. Its conditional centering extends their conditioning on coarser block projections (their Lemma 7 and Section 6.1). Related delay and cycling constructions are in Wu and Peng (2026, Section 9.3) and in Theorem 2 of the dual-feedback work. Parts of Sections 3, 4 (including its projection arguments), 5.1 and 7.3 of the paper follow or adapt text and formulas of Wu and Peng (2026), MIT License, Copyright (c) 2026 Peiwei Wu and Qian Peng; they are listed in Section 3.1, Section 10 and Appendix C of the paper, which reproduces the licence in full (also in `code/proof/LICENSE-Wu-Peng.txt`). Exact rational linear programming is used as a known tool. The proof also builds on earlier unpublished calculations of the author with the constants 0.193 and 0.18975 (not in this repository), 0.1889 and 0.18875 (their programs, data and logs are in `code/parallel/` and `code/prior/`). Section 2 and Appendix A of the paper record the related work, including Gondauri (2026a), the dual-feedback algorithm (0.19835) and Kadlec (2026).

## Limits

The proof is computer-assisted (an 83-row certificate checked by exact rational programs), and its reduction to the finite certificate (Sections 3 to 5) was checked by reading, not by a program. The time bound is theoretical: its constants, including the degree of the polynomial, are astronomically large, so the literal algorithm is not practical, and the programs check the finite inequalities of the proof without running the algorithm on a game. The examples near 0.18 concern specified rules for choosing witnesses, and Theorem 4 implies no uniform two-test guarantee. The delay of Section 7.4 concerns the specified algorithm only. The obstructions of Sections 7.3 and 8.2 concern specific proof methods and coefficients, not all algorithms. The three verifiers share the same analytic reduction. No part of the proof has been verified by a theorem prover, and no claim of first publication is made. The 0.18 target, the best constant and the complexity of exact search remain open.

## How to check

From the folder `code/`, with a POSIX shell and Python 3 (standard library only; the recorded run used CPython 3.12.16 on Linux). The checks need Python 3.10 or later. Run them as written; `python3 -I` stops the import of mixed.py, price_sec.py and startup.py.

    cd code
    sha256sum -c SHA256SUMS
    sh proof/check.sh > replay.log
    diff -u proof/replication.log replay.log

On Windows compare the outputs with `diff --strip-trailing-cr`.

A failed check returns a nonzero exit code. Approximate run times on an ordinary desktop: about 3 minutes for `certify.py`, 5 to 7 minutes for the independent verifier, about 1.5 minutes for the scalar audit, and well under a minute for the other checks; `parallel/check.sh` takes about 7 minutes and the kept checks of the earlier calculation in `prior/` about 6 minutes. `code/README.md` describes each program, the data format and the optional commands (`parallel/check.sh`, `benchmarks/check.sh`, `discovery/run.sh`, and the programs of the earlier calculation in `prior/`). `benchmarks/check.sh` needs SymPy, mpmath and `g++` and runs one program of Wu and Peng (`benchmarks/wu/upstream_verify.py`); `discovery/run.sh` needs `g++`, NumPy and SciPy.

To typeset the paper, run pdfLaTeX three times on `paper/beyond_019_toward_018.tex` (no BibTeX is needed).

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of two AI systems, Astra 6.3 (OpenAI) and Claude Fable 5.2 (Anthropic), along with his own AI modeling tool, Economic Modeling Studio ("The Studio"), https://github.com/tatashbar/Economic-Modeling-Studio, under the author's direction and step-by-step guidance. The author chose the problem, directed the work at each stage, decided which results to pursue and set the standards of verification. Under that direction the results, their proofs, the certificate, the programs and the first version of the text were obtained with Astra; separate checks, made with Claude Fable 5.2, went through the proofs, reran the programs and recomputed the scalar part of the certificate with a separately written program (the price subproblem at sampled slopes only), and led to corrections. Before this first public version: the credit to Wu and Peng (2026) and to Cogentic for the parts of the algorithm and of its analysis that are theirs was stated in Section 3; the form of the time bound, a polynomial of astronomically large fixed degree, was stated; the uniqueness claim for the maximizing profile of Theorem 2 was removed; what the regression tests cover was stated exactly; the payoffs of the games of Section 7.1 were stated unambiguously; references were corrected against their sources; and citations of unpublished notes were replaced by pointers to the files of the repository. The author has read the statements of the results and followed the overall structure of the proofs, but has not checked every argument line by line. The line-by-line verification was delegated to a second AI system, Claude Fable 5.2, which checked the arguments in separate readings and corrected them where needed. The author is responsible for the content and for any errors. The results have not yet been peer reviewed.

See the section of that name in the paper.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive Board, or IMF management.

## Licence

Text and saved outputs of the author: CC BY 4.0. Programs of the author: MIT. See `LICENSE`. Files that come from other authors keep their own licence; see `THIRD_PARTY.md`.

> This repository is part of the **experiments** I run in [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio) using different AI models. I choose each problem, propose an approach, and guide the work step by step. I follow the main reasoning and decide whether to accept it, reject it, or suggest an alternative. I generally review the text and code at a high level, looking more closely when needed. So if you ask me about a specific detail later, I'll probably need to revisit it to refresh my memory. Any errors are mine. The results have not yet been peer reviewed.
