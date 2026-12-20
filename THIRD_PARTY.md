# Third-party material

The repository contains a few files that come from other authors or derive from their work. They keep their own licence and are not covered by the grants of the author in `LICENSE`.

`code/benchmarks/wu/upstream_verify.py` is an unmodified copy of `verify.py` of Wu and Peng, from https://github.com/zxcipo753/bimatrix-epsilon-nash-01938 at commit ca769579d467e4548ca029cb56bf7c0e7779d912 (release 1.0.0; Zenodo record https://doi.org/10.5281/zenodo.25370009), copyright (c) 2026 Peiwei Wu and Qian Peng, MIT License. The file itself is byte-identical to the original; its MIT notice is `code/benchmarks/wu/LICENSE`.

| Path | Source | Copyright and licence |
|---|---|---|
| `code/benchmarks/wu/upstream_verify.py` | `verify.py` of Wu and Peng at commit ca769579d467, unmodified (see above) | Copyright (c) 2026 Peiwei Wu and Qian Peng, MIT License (`code/benchmarks/wu/LICENSE`) |
| `code/benchmarks/wu/upstream.log`, `code/benchmarks/wu/original_log.txt` | Outputs of the program of Wu and Peng | As above |
| `code/benchmarks/wu/bands.txt`, and the Table 1 data inside `code/benchmarks/wu/certify.py` | Columns t*, f*, d*, k*, p*, rho* of Table 1 of Wu and Peng (2026), commit ca769579d467 | Peiwei Wu and Qian Peng, MIT License of their repository (`code/benchmarks/wu/LICENSE`). The program code of `certify.py` is the author's own. |
| Parts of Section 3 of the paper `paper/beyond_019_toward_018.tex` (the transposed tests and their inequalities, the reference trace, the aligned-projection lemma and the monotonicity lemma for nested projections, with their proofs, and the coefficient definitions and tail estimate around them), and the corresponding parts of the texts of the earlier calculations | Adapted from the text and formulas of Wu and Peng (2026), `main.tex` at commit ca769579d467 | Copyright (c) 2026 Peiwei Wu and Qian Peng, MIT License. The notice is kept in `code/proof/LICENSE-Wu-Peng.txt`. The MIT License allows modification and sublicensing; the adapted text is issued with the paper under CC BY 4.0, with this notice. |
| `code/proof/LICENSE-Wu-Peng.txt`, `code/parallel/LICENSE-Wu-Peng.txt`, `code/prior/regret-018875/LICENSE-Wu-Peng.txt` | The MIT License of Wu and Peng, kept beside the programs of the present proof and of the two earlier calculations | Copyright (c) 2026 Peiwei Wu and Qian Peng, MIT License. No literal code of Wu and Peng was found in the programs of these folders. |
| `code/benchmarks/gondauri/constants.txt` | The 12 gate and 28 correction numerators of section 3.10 of Davit Gondauri, *Approximating bimatrix Nash equilibria: a sub-one-fifth framework for general bimatrix games. The 0.1984 certificate*, Zenodo, 28 November 2026, https://doi.org/10.5281/zenodo.24614867, from its file `02_Proof/certificate/opt_1984.json`. Changes: the numbers were extracted from that file and written as numerators in units of 10^-9, without numerical change. | Davit Gondauri, CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/) |
| `code/benchmarks/gondauri/budget_replay.log`, `code/benchmarks/gondauri/reproduced.log` | Outputs of Gondauri's own programs from the archive of the same Zenodo record (the archive itself is not included) | Davit Gondauri, CC BY 4.0, as above |

Nothing is copied from the paper or repository of Cogentic (Google Research; paper CC BY 4.0, repository Apache-2.0) or from the dual-feedback repository of hhaa0716 (which states no licence); both are cited only. The programs in `code/benchmarks/google/`, `code/benchmarks/gondauri/` (`tail.py`, `kadlec.py`, `enclose.cpp`) and `code/benchmarks/wu/certify.py` are the author's own checks: they implement published formulas of Cogentic, Gondauri, Kadlec and Wu and Peng and contain no program of those authors. The text `code/benchmarks/wu/centering.tex` is the author's own. The underlying kite and exponential filters are due to Cogentic (Google Research).

## Steps that execute third-party code

- `sh benchmarks/check.sh` (optional) runs `benchmarks/wu/upstream_verify.py`, the program of Wu and Peng.
- The separate replay described in `code/benchmarks/gondauri/README.md` runs Gondauri's programs from his archive, which is not included.
- The default check `sh proof/check.sh` runs only the programs of the present proof.

Nothing here is endorsed by the authors of the third-party material.
