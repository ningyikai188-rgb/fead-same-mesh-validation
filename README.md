# Same-Mesh Validation Hides Geometry-Dependent Discretization Bias in Surrogates of Linear-Elastic Parametric Finite Element Models

[![License: MIT / CC-BY-4.0](https://img.shields.io/badge/License-MIT%20%2F%20CC--BY--4.0-blue.svg)](LICENSE)

Complete open-source simulation scripts, pre-registered SHA-256-frozen analysis pipelines, raw finite-element datasets (**8,476 completed 3D C3D10 solves**: 6,611 L-bracket + 1,865 stepped-shaft + 6 canonical $K_t$ verification runs), post-hoc verification suite, 33-paper systematic literature audit, and publication-figure scripts accompanying the manuscript submitted to *Finite Elements in Analysis and Design* (Elsevier).

**Author**: Yikai Ning (Department of Engineering, King's College London)

---

## Repository Structure

```text
.
├── code/
│   ├── bracket/                  # Frozen L-bracket Gmsh/CalculiX runner & v26 analysis pipeline
│   │   ├── FROZEN_SHA256.txt     # Pre-registered cryptographic hashes (11 files)
│   │   └── analysis/             # Frozen statistical pipeline (analyze.py, models.py, stats.py)
│   ├── shaft/                    # Frozen stepped-shaft Gmsh/CalculiX runner & transfer analysis
│   │   └── analysis/             # Pre-registered shaft analysis + FROZEN_SHAFT_SHA256.txt
│   ├── posthoc_verification/     # Read-only post-hoc sensitivity & verification suite (9 checks)
│   │   ├── verify_all.py
│   │   └── POSTHOC_VERIFICATION_REPORT.md
│   └── figures/
│       └── generate_figures.py   # Reproduces Figs. 1–6 (vector PDF + 300 DPI PNG)
├── data/
│   ├── design_points/            # Exact LHS, 1D r-sweep, H4, H7, and control design tables
│   ├── raw_fe_results/           # Compact .tar.gz archives of all 8,476 + 6 raw FE JSON outputs
│   ├── frozen_tables/            # Frozen v26 L-bracket & Dec-3 stepped-shaft CSV/MD outputs
│   └── posthoc_tables/           # All 17 post-hoc verification CSV tables (Checks 1–9)
├── literature_audit/             # Supplementary Table S1 (33 full-text audited 2022–2026 papers)
│   ├── literature_audit_25_30.md
│   ├── literature_audit_25_30.csv
│   └── references_verified.bib
├── figures/                      # Publication-grade vector PDFs and 300 DPI PNGs (Figs. 1–6)
├── requirements.txt
├── CITATION.cff
├── LICENSE
└── SHA256_MANIFEST.txt
```

---

## Software Environment

- **FE Meshing**: Gmsh `4.15.2` (OpenCASCADE kernel, 10-node quadratic tetrahedra `C3D10`, single-threaded fixed seed)
- **FE Solver**: CalculiX `2.21` (single-threaded Intel oneMKL PARDISO)
- **Python**: Python `3.10+` (`numpy`, `scipy`, `pandas`, `scikit-learn`, `matplotlib`, `joblib`, `gmsh`)

Install Python dependencies:
```bash
pip install -r requirements.txt
```

---

## Reproducibility Quickstart

### 1. Verify Pre-Registered Frozen Code Integrity
```bash
(cd code/bracket && sha256sum -c FROZEN_SHA256.txt)
(cd code/shaft/analysis && sha256sum -c FROZEN_SHAFT_SHA256.txt)
```

### 2. Inspect or Re-run Raw FE Results
Extract the archived raw JSON outputs (6,611 L-bracket + 1,865 stepped-shaft + 6 canonical $K_t$ runs):
```bash
tar -xzf data/raw_fe_results/bracket_6611_results.tar.gz -C data/raw_fe_results/
tar -xzf data/raw_fe_results/shaft_1865_results.tar.gz -C data/raw_fe_results/
```

### 3. Re-run Post-Hoc Verification Suite (Checks 1–9)
```bash
python code/posthoc_verification/verify_all.py --help
```

### 4. Regenerate All 6 Publication Figures
```bash
python code/figures/generate_figures.py
```

---

## Licensing

- **Code** (`code/`, scripts): MIT License
- **Datasets, tables, figures, and literature audit** (`data/`, `literature_audit/`, `figures/`): Creative Commons Attribution 4.0 International (CC-BY-4.0)

See [LICENSE](LICENSE) for full terms.
