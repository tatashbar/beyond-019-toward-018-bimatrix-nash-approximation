# Beyond 0.19, Toward 0.18: Polynomial-Time Approximation of Bimatrix Nash Equilibria

Tohid Atashbar. Version 1.1, 20 December 2026. Not yet peer reviewed.
DOI for all versions: [10.5281/zenodo.25448540](https://doi.org/10.5281/zenodo.25448540); DOI of version 1.1: [10.5281/zenodo.25458962](https://doi.org/10.5281/zenodo.25458962); DOI of version 1.0.1: [10.5281/zenodo.25454046](https://doi.org/10.5281/zenodo.25454046); DOI of version 1.0: [10.5281/zenodo.25448541](https://doi.org/10.5281/zenodo.25448541).

## What this is

A paper (`paper/beyond_019_toward_018.pdf`, with its LaTeX source `paper/beyond_019_toward_018.tex`, one file with the reference list inside; the paper has no figures), and in `code/` the programs and data that check its finite certificate and its examples, with their saved outputs. The main body of the paper (Sections 1 to 7) states the result, the algorithm, the chain of estimates of the proof and its limits; the full proof and the other long derivations are in Annexes A to F. `code/README.md` describes the folders `proof/` (the programs of the main result and the certificate `proof/bands.txt`) and `search/` (the reassembly of the 128 rows from saved floating-point proposals, which certifies nothing). A few files come from other authors (`THIRD_PARTY.md`). `CHANGES.md` records the versions. The folders of version 1.0.1 (`code/prior/`, `code/parallel/`, `code/benchmarks/`, `code/discovery/`, `code/supplied/`) are not part of version 1.1; they remain in version 1.0.1 (DOI above) and in the history of this repository.

## The question

We give a deterministic polynomial-time algorithm that finds an additive 0.18630-approximate Nash equilibrium of any explicitly listed rational bimatrix game with payoffs in [0,1]. This improves the bound 0.18825 of version 1.0.1 of this text and the bound 969/5000 = 0.1938 of Wu and Peng; an intermediate calculation of this line of work reached 0.18640. The algorithm extends the security test and repair of Cogentic and the transposed tests, nested windows and averaging argument of Wu and Peng. The proof is computer-assisted and has not been peer reviewed or formally verified. The algorithm tests three linear programs in each round. If all tests fail, their dual solutions constrain the history of play. We show that a sufficiently long history of failures would force an averaged quantity that is at least -8·10^-9 to be at most -10^-6. The proof uses the same response in two time windows. On the first window, integrating a moving threshold exactly leaves a single squared endpoint error. On the second, a continuous weight measures how much is saved as the price crosses zero. We also extend the first-window saving to a response with two switches. Two rational implementations verify the resulting inequalities on 128 closed bands. The time bound is theoretical: its constants, including the degree of the polynomial, are astronomically large. The target 0.18 remains open.

The main results:

- For every explicitly listed rational bimatrix game with payoffs in [0,1], a deterministic algorithm returns, in time polynomial in the input bit length, independent rational mixed strategies whose two regrets are both at most 1863/10000 = 0.18630. The proof is computer-assisted: it ends in a rational certificate of 128 rows checked by two exact rational programs.
- Two obstructions show where the present scalar test stops for fixed proof parameters, and a four-row game shows that the literal algorithm has an enormous initial delay.

Version 1.0.1 proves the bound 0.18825 with an earlier form of the same method and contains further results on that method that are not repeated in version 1.1.

## Results and their status

Section numbers are those of the paper. Theorems and lemmas are numbered separately (Theorem 1 to 3, Lemma 1).

1. **Theorem 1 (main result), Section 3; outline in Section 4, proof in Annex A.** The guarantee 1863/10000 = 0.18630 in polynomial time for every game. *Computer-assisted: Annex A reduces a hypothetical run of failures to a scalar inequality in three means; the 128-row certificate `code/proof/bands.txt` (Annex E) is checked in exact rational arithmetic by two programs (table below), which rely on the same analytic reduction.*
2. **Lemma 1 (projection error), Annex A.1.** *Proved; it is Lemma 5 of Wu and Peng (2026) with the constant adjusted.*
3. **Theorem 2 (restricted to the scalar test), Annex B.4, and Theorem 3 (restricted counterexample), Annex B.5; stated in Section 5.** *Proved; exact rational lower bounds by `code/proof/obstruction.py`, `code/proof/obstruction_alt.py` and `code/proof/diag.py`. They concern this proof method with fixed parameters, not algorithms.*
4. **Tests of the new estimates and two earlier failed attempts, Annexes B.2 and B.3.** *Exact computations at specified points by `prefix_comparison.py`, `suffix_comparison.py`, `reject_low.py` and `stress.py` in `code/proof/`; they test a fixed table.*
5. **A four-row game with a long delay, Annex C.1.** The specified algorithm fails in its first B^(10^37 - 1) rounds. *Proved for the specified algorithm; witnesses checked by `code/proof/delay.py`.*
6. **An exact-search test and an obstruction to literal iteration, Annex C.2.** *Proved for the stated methods.*
7. **Annex D.** Dated sources and checks of public work. *Records of other work, not results of this paper.*

The two verifiers of the certificate (saved outputs `code/proof/certify.log`, `code/proof/independent.log` and `code/proof/logs/`):

| Check | Closed price intervals | Scalar boxes | Maximum depth | Largest upper bound in billionths |
|---|---:|---:|---:|---:|
| `certify.py` | 40,504 | 34,854 | 18 | -1005 |
| `independent_sec.py` | 38,390 | 34,854 | 18 | -1005 |

The required bound is -1000. The analytic error is less than 8 billionths. The price-interval counts in the table are those of the recorded logs. A complete re-run of the published programs on the published data (CPython 3.11, Windows), made for version 1.1, passed all 128 bands in both programs with the same 34,854 boxes, maximum depth 18 and bound -1005, and gave 42,035 and 39,923 price intervals; the difference is confined to bands 40 to 50. The number of price intervals depends on subdivision points proposed in floating point, and every interval is accepted by exact rational comparison; the cause of the difference was not determined. Floating point may propose multipliers; only exact rational comparisons accept. Section 8 of the paper lists every statement with how it was checked.

## What is known and is used as such

The security tests, the fixed-row linear-programming test with its repair (their Lemma 2.3), and the averaging of failure inequalities over a history of strategies are those of Cogentic (2026). The transposed tests at each pure column with their cut and active-column inequalities, the reference trace, the nested windows, the two fast intervals, the aligned-projection estimate (Lemma 1 of the paper, their Lemma 5), the monotonicity lemma for nested projections (their Lemma 7) and the interpolation argument, with their proofs, are those of Wu and Peng (2026), whose guarantee is 0.1938; the paper restates them in its own notation. Its conditional centering extends their conditioning on coarser block projections (their Lemma 7 and Section 6.1). Related delay and cycling constructions are in Wu and Peng (2026, Section 9.3) and in Theorem 2 of the dual-feedback work of hhaa0716 (2026). Parts of Sections 3 and 4 and of Annexes A and B of the paper follow or adapt text and formulas of Wu and Peng (2026), MIT License, Copyright (c) 2026 Peiwei Wu and Qian Peng; they are listed in Section 3.1, Section 8 and Annex F of the paper, which reproduces the licence in full (also in `code/proof/LICENSE-Wu-Peng.txt`). Exact rational linear programming is used as a known tool. The proof also builds on version 1.0.1 of this text (0.18825) and on earlier unpublished calculations of the author with the constants 0.193, 0.18975, 0.1889, 0.18875, 0.18780, 0.18697, 0.18673 and 0.18640 (the programs of the 0.1889 and 0.18875 stages are in version 1.0.1; the others are not in this repository). Section 2 and Annex D of the paper record the related work, including Gondauri (2026a), the dual-feedback algorithm (0.19835) and Kadlec (2026).

## Limits

The proof is computer-assisted (a 128-row certificate checked by exact rational programs), and its reduction to the finite certificate (Annex A) was checked by reading, not by a program. The time bound is theoretical: its constants, including the degree of the polynomial, are astronomically large, so the literal algorithm is not practical, and the programs check the finite inequalities of the proof without running the algorithm on a game. The delay of Annex C.1 concerns the specified algorithm only. The obstructions of Annex B concern specific proof methods and coefficients, not all algorithms. The two verifiers share the same analytic reduction. No part of the proof has been verified by a theorem prover, and no claim of first publication is made. The 0.18 target, the best constant and the complexity of exact search remain open.

## How to check

From the folder `code/`, with a POSIX shell and Python 3 (standard library only; the recorded run used CPython 3.12.16). The checks need Python 3.10 or later. Verify the digests first, because a new check replaces the saved logs.

    cd code
    sha256sum -c SHA256SUMS
    sh proof/check.sh

`proof/check.sh` runs `proof/prelim` (the printed table, exact regrets, the delay example, the failed attempts, the obstructions, the comparisons and regression tests) and then `proof/runfast`, which runs the two verifiers with four workers each and the collector. Both scripts read the constants of the paper from `proof/params`; `certify.py` run without it uses built-in defaults that differ from the paper. `code/README.md` describes each program, the data format and the optional command `sh search/replay.sh`.

To typeset the paper, run pdfLaTeX three times on `paper/beyond_019_toward_018.tex` (no BibTeX is needed).

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of two AI systems, Astra 6.3 (OpenAI) and Claude Fable 5.2 (Anthropic), along with his own AI modeling tool, Economic Modeling Studio ("The Studio"), https://github.com/tatashbar/Economic-Modeling-Studio, under the author's direction and step-by-step guidance. The author chose the problem, directed the work at each stage, decided which results to pursue and set the standards of verification. Under that direction the results, their proofs, the certificate, the programs and the first version of the text were obtained with Astra; separate checks, made with Claude Fable 5.2, went through the proofs, reran the programs and led to corrections. The author has read the statements of the results and followed the overall structure of the proofs, but has not checked every argument line by line. The line-by-line verification was delegated to a second AI system, Claude Fable 5.2, which checked the arguments in separate readings and corrected them where needed. The author is responsible for the content and for any errors. The results have not yet been peer reviewed.

See the section of that name in the paper.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive Board, or IMF management.

## Licence

Text and saved outputs of the author: CC BY 4.0. Programs of the author: MIT. See `LICENSE`. Files that come from other authors keep their own licence; see `THIRD_PARTY.md`.

## How to cite

Atashbar, T. (2026). *Beyond 0.19, Toward 0.18: Polynomial-Time Approximation of Bimatrix Nash Equilibria.* Version 1.1, 20 December 2026. https://doi.org/10.5281/zenodo.25448540 (all versions); https://github.com/tatashbar/beyond-019-toward-018-bimatrix-nash-approximation. See `CITATION.cff`.

> This repository is part of the **experiments** I run in [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio) using different AI models. I choose each problem, propose an approach, and guide the work step by step. I follow the main reasoning and decide whether to accept it, reject it, or suggest an alternative. I generally review the text and code at a high level, looking more closely when needed. So if you ask me about a specific detail later, I'll probably need to revisit it to refresh my memory. Any errors are mine. The results have not yet been peer reviewed.
