# Elementary positivity of three-legged spiders and the conjectures of Tom and Wang–Wang

[David G.L. Wang](mailto:glw@bit.edu.cn) · [Watson Z.Y. Wang](mailto:watsonzywang@bit.edu.cn) · [K. Zhang](mailto:kai@bit.edu.cn)

School of Mathematics and Statistics, Beijing Institute of Technology, Beijing 102400, China

[Read the paper (PDF)](spiders.pdf) · [LaTeX source](spiders.tex) · [Verification programs](reduced/) · [Citation](CITATION.cff)

## Results

Write $S(a,b,c)$ for the spider with leg lengths $a\ge b\ge c$, measured in edges. Its order is $a+b+c+1$. We study when its chromatic symmetric function has nonnegative coefficients in the elementary symmetric function basis.

| Shortest leg | Range | Classification |
|---|---|---|
| $c=2$ | All orders | Exactly 6,053 positive spiders. The appendix lists the rows with $3\mid b$. |
| $c\ge3$ | Order at most 1,170 | Exactly $S(8,5,3)$, $S(14,9,5)$ and $S(590,576,3)$. |

The unique smallest counterexamples to the conjectures of Tom and Wang–Wang are $S(193,21,2)$ and $S(590,576,3)$, respectively. Uniqueness at order 1,170 for the second result concerns $c\ge3$. The two-edge family also contains $S(1086,81,2)$ at that order.

The proofs combine uniform inequalities with finite certificates. For $S(590,576,3)$ the inequalities settle 322,641 of 598,892 initial classes. The finite verification starts from all classes, so the two counts overlap.

## Getting started

Download the full repository and extract it. Run the following commands from the directory containing this README. The checks use Python 3.10 or newer with assertions enabled and Node.js 24. They require no third-party Python or Node packages.

```sh
python prepare.py
python check_joint.py
python reduced/check_cells.py
```

The first command joins the eight binary parts (`short_two.zip.001` through `short_two.zip.008`) into `short_two.zip` and verifies the SHA-256 digests and archive integrity of both certificate collections. The script looks for each part in the repository root and then in `data/`. They cannot be extracted individually. The other two commands check the classification totals and the cell counts against the manuscript.

## Reproducing the proofs

| Command | What it checks |
|---|---|
| `python reduced/verify_reduced.py` | Reconstructs the remaining triples, applies the negative witnesses and checks both small positive examples. |
| `python reduced/roots.py` | Counts the initial classes settled by the uniform inequalities. |
| `python reduced/terminals.py short_two.zip` | Evaluates the terminal signs in the two-edge classification. |
| `python reduced/classify_reduced.py short_two.zip 21` | Runs the induction through the illustrative row with middle leg 21. Omit the final argument for the full induction. |
| `python reduced/check_uniform.py` | Checks constants and hypergeometric probability estimates. |
| `python reduced/check_switch.py` | Tests the switching and packing formulas by small enumerations. |
| `python reduced/check_floor.py` | Checks the single-exception formula using path coefficients. |

For the full set of commands, follow **Verification files** in the manuscript. After running `prepare.py`, the repository root is the outer archive directory described there. Use the current [rectangle verifier](reduced/rectangle_reduced.js) through $K=400$. Earlier manuscripts inside the archives document historical calculations. The root manuscript gives the current proof.

To distinguish checking coverage from regenerating the numerical records, run the following in a fresh directory containing the repository files.

```sh
python -m zipfile -e long_legs.zip long_legs
python -m zipfile -e long_legs/positive.zip positive
cd positive
python work/spider3_replay.py --coverage
```

The coverage check validates 181 file hashes and reconstructs the coverage ledger. From the same `positive` directory, use `python work/spider3_replay.py --all` to regenerate the 148 local computations. This can take many hours. The historical v48 checkpoint is unnecessary for the proof.

## Building the manuscript

With a TeX distribution providing AMS-LaTeX, Latin Modern, and the packages listed in [spiders.tex](spiders.tex), run `latexmk -pdf spiders.tex` from the repository root. The bibliography is included in the source.
