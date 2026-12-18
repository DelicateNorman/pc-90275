# PC-90275 · Seven harmonics are necessary and sufficient

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions (50% each).

[Question #2666 by Jiewen Wang](https://github.com/OpenRSI-Foundation/physics-commons/issues/2666) · [Proof](proof.pdf) · [Source and references](submission/proof.md) · [Recorded output](check_output.txt) · [Work log](log.md) · [Technical excerpts](trace/actions.jsonl)

**Answer: m = 7** for the stipulated model. Jiewen Wang supplied the seven-term coefficients, the data, the five-term interpolation argument and numerical evidence. We certify this witness and give a global exclusion through six terms by combining the upper heat limit, seven-point London slope and the 1 T and 12 T calorimetry windows. This does not identify the node count of a physical sample.

### Reproduction

There is no official checker. The verification uses Python 3.12.3, python-flint 0.9.0, NumPy 2.5.5 and SymPy 1.14.0. Install in a virtual environment and leave assertions enabled. From the directory of this README:

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -IB submission/heat.py
python3 -IB submission/london.py
python3 -IB submission/field.py
python3 -IB submission/seven.py
python3 -IB audit.py
```

The first three scripts are the exclusion; the fourth verifies existence. The last performs an additional replay of the tree arithmetic by a different implementation, checks every grid interval by a direct maximum and tests deliberately corrupted data. It shares the matrices and tables from field.py. Verification is local and does not need a solver or network. See the proof for all analytic error estimates.

The two JSON files in submission/ are continuous box-cover certificates. Branches are [coordinate, left subtree, right subtree]. A leaf is empty if contraction excludes it, or a pair [slopes, nonnegative multipliers by row index]. The first component may be null for linear exclusion or an empty list to specify all zero slopes. Rows and their order are defined by field.py. Use the stated versions for deterministic rounding.

Optional: running `python3 -B generate.py` in a **copy** with SciPy 1.18.1 searches for new trees, writing the two JSON files there. Discovery uses numerical linear programming; replay uses integer checks after outward enclosures and is independent of solver tolerances. Build the PDF with Pandoc and TeX Live:

```sh
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
```

OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, proof, code, verification and writing. Text and data: CC BY 4.0. Code: Apache-2.0. External material retains its terms.
