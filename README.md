# Acid-On, Acid-Off: `phbind`

Minimal, self-contained companion repository for the blog post **Acid-On, Acid-Off: Designing pH-Dependent Protein Binders from First Principles** (`blogpost/main.pdf`).

![Free-energy landscape](blogpost/figures/free_energy_landscape_v2.gif)

This repository contains:
- **`src/phbind/`** — Core Python library and CLI for computing the PROPKA partner-deletion pH-selectivity score $S$.
- **`benchmark/`** — All 83 paired-$K_d$ experimental measurements across 8 historical antibody panels, their 77 Best-PAE ESMFold2-Fast predicted complex structures (`.pdb.gz`), and a single script to reproduce Table 1 of the blog post.
- **`blogpost/`** — LaTeX source (`main.tex`), TikZ/PGFPlots figures (`figures/*.tex`), and compiled PDF (`main.pdf`).
- **`tests/`** — Unit and end-to-end tests for the thermodynamics, structure normalization, and PROPKA scoring pipeline.

---

## Method Summary

Given a 3D structure of a bound protein complex, `phbind`:
1. Normalizes the complex and generates rigid-body unbound target and binder structures by **partner deletion** (removing the opposite partner without relaxing coordinates).
2. Runs **PROPKA 3.5.1** on the bound complex, unbound target, and unbound binder to estimate per-site $\text{p}K_{a,i}^{B}$ and $\text{p}K_{a,i}^{U}$ values.
3. Sums each titrating site's proton-linkage contribution across the $[\text{pH}_{\text{low}}, \text{pH}_{\text{high}}]$ window:

$$S = \sum_{i} \left[ \log_{10}\!\left(\frac{1 + 10^{\text{p}K_{a,i}^{B} - \text{pH}_{\text{low}}}}{1 + 10^{\text{p}K_{a,i}^{U} - \text{pH}_{\text{low}}}}\right) - \log_{10}\!\left(\frac{1 + 10^{\text{p}K_{a,i}^{B} - \text{pH}_{\text{high}}}}{1 + 10^{\text{p}K_{a,i}^{U} - \text{pH}_{\text{high}}}}\right) \right]$$

Under the independent-site approximation, $S = \log_{10}\!\bigl[K_d(\text{pH}_{\text{high}}) / K_d(\text{pH}_{\text{low}})\bigr]$:
- **Acid-on** designs (tighter binding at $\text{pH}_{\text{low}}$): higher $S$ is better ($S = +1 \Rightarrow$ 10-fold tighter $K_d$ at $\text{pH}_{\text{low}}$).
- **Acid-off** designs (tighter binding at $\text{pH}_{\text{high}}$, release at $\text{pH}_{\text{low}}$): rank by $-S$ (`--objective acid_off`).

By default, N- and C-terminal groups are excluded from `signed_score` (`include_termini=False`), matching the benchmark configuration in the blog post.

---

## Installation

Requires Python 3.10+.

```bash
pip install -e ".[test]"
```

Dependencies are minimal: `numpy`, `biopython`, and `propka==3.5.1`.

---

## Quick Start

### Command-line interface

Score any bound complex (`.pdb`, `.cif`, `.pdb.gz`, or `.cif.gz`):

```bash
phbind score complex.pdb \
  --target-chains A \
  --binder-chains B C \
  --ph-low 6.5 \
  --ph-high 7.4 \
  --objective acid_on \
  --out results/example_run
```

For acid-off binders (e.g., endosomal release at pH 6.0 vs. physiological pH 7.4):

```bash
phbind score complex.pdb \
  --target-chains A \
  --binder-chains H L \
  --ph-low 6.0 \
  --ph-high 7.4 \
  --objective acid_off
```

When `--out` is supplied, `phbind` writes `results.json` (full summary + per-site breakdown), `sites.csv` (per-site $\text{p}K_a$ shifts and $\log_{10}$ contributions), and the normalized PDBs under `structures/`.

### Python API

```python
from phbind import score_complex

result = score_complex(
    "benchmark/structures/complex_1c0bdd9f96260906_s7.pdb.gz",
    target_chains=["A"],
    binder_chains=["B", "C"],
    ph_low=5.0,
    ph_high=7.4,
    objective="acid_on",
)
print(f"S = {result['signed_score']:+.3f}")
```

---

## Reproducing the Benchmark (Table 1)

Run the benchmark script from the repository root:

```bash
python benchmark/run_benchmark.py --workers 4
```

This scores all 83 cases in `benchmark/dataset.csv` using the bundled Best-PAE ESMFold2-Fast structures in `benchmark/structures/`, writes `benchmark/results/per_case_scores.csv` and `benchmark/results/table1_summary.csv`, and prints Table 1:

| Target | Panel | pH window | $n$ | Best-PAE $\rho$ |
| :--- | :--- | :---: | :---: | :---: |
| HER2 | bH1–HER2 (Sulea 2020) | 5.0 / 7.4 | 8 | `+0.762` |
| FcRn | Borrok 2015 T1 (HB20.3) | 6.0 / 7.4 | 13 | `+0.566` |
| FcRn | Borrok 2015 T2 (motavizumab) | 6.0 / 7.4 | 6 | `+0.257` |
| FcRn | Borrok 2015 T3 (motavizumab 434-scan) | 6.0 / 7.4 | 8 | `+0.548` |
| FcRn | Lafrance-Vanasse 2025 S2 | 6.0 / 7.4 | 32 | `+0.247` |
| FcRn | Grevys 2018 | 5.5 / 7.4 | 3 | `-0.500` |
| C5 | Sheridan 2018 Table 1 (eculizumab) | 6.0 / 7.4 | 7 | `+0.571` |
| CTLA-4 | Lee 2022 | 6.0 / 7.4 | 6 | `+0.143` |
| **Mean across panels** | | | **83** | **`+0.324`** |
| **$n$-weighted mean** | | | **83** | **`+0.369`** |

---

## Building the Blog Post

```bash
cd blogpost
pdflatex main.tex
pdflatex main.tex
```

---

## Running Tests

```bash
pytest
```

---

## Repository Layout

```text
phbind-release/
├── README.md
├── LICENSE
├── pyproject.toml
├── src/phbind/
│   ├── __init__.py          # Public Python API
│   ├── cli.py               # `phbind` CLI (`score`, `score-config`)
│   ├── scoring.py           # High-level PROPKA partner-deletion pipeline
│   ├── propka.py            # PROPKA 3.5.1 wrapper
│   ├── structures.py        # PDB/mmCIF/.gz validation & partner deletion
│   ├── inventory.py         # Titrating-site inventory checks
│   └── thermodynamics.py    # Independent-site binding polynomial & linkage
├── benchmark/
│   ├── dataset.csv          # 83 paired-Kd cases across 8 historical panels
│   ├── run_benchmark.py     # Reproduces Table 1 from structures/
│   └── structures/          # 77 Best-PAE ESMFold2-Fast complexes (.pdb.gz)
├── blogpost/
│   ├── main.tex             # Blog post LaTeX source
│   ├── main.pdf             # Compiled PDF
│   └── figures/             # TikZ/PGFPlots vector figures (.tex)
└── tests/
    └── test_phbind.py       # Unit and end-to-end tests
```

## License

MIT License — see [LICENSE](LICENSE).
