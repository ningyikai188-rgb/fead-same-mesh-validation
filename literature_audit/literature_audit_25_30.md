# Systematic Literature Audit (2022–2026): Mesh Verification and Validation Practices in Geometrically Parameterized Structural FE–Surrogate Studies

> **Date**: 2026-12-06  
> **Target Journal**: *Finite Elements in Analysis and Design* (FEAD, Elsevier)  
> **Scope**: Geometrically parameterized structural finite-element (FE) + surrogate-modeling studies (2022–2026) targeting localized stress, stress concentration, stiffness, deformation, or structural buckling/capacity, anchored in five flagship computational mechanics journals (**FEAD**, **EwC**, **SMO**, **AES**, **CMAME**) plus full-text re-verification of the original 7-paper baseline cohort from `02_底层设定与文献统计.md`.  
> **Verification Status**: **33 / 33 articles (100%)** verified from full-text HTML/PDF on **2026-12-06** via King's College London institutional access (`ScienceDirect`, `SpringerLink`) and publisher open-access portals (`IOPscience`, `JASE`). Zero unverified `[PDF_VERIFY]` placeholders remain.

---

## 1. Reproducible Search Protocol (Scopus & Web of Science)

### 1.1 Scopus Query Strings (Archived Verbatim)

**Primary Query (Parametric Structural FE + Surrogate + Stress/Deformation/Mesh Scope)**:
```text
TITLE-ABS-KEY(
  (surrogate OR metamodel* OR kriging OR "Gaussian process*" OR "neural network*" OR "deep operator" OR "DeepONet" OR "graph neural")
  AND ("finite element*" OR "finite-element" OR "FEA" OR "FEM")
  AND ("von Mises" OR "peak stress" OR "stress concentration" OR "stress distribution" OR "stress field" OR "deflection" OR "displacement" OR "buckling")
  AND (parametric* OR geometr* OR shape OR thickness OR fillet OR notch OR lattice OR shell OR plate OR beam OR bracket)
)
AND PUBYEAR > 2021 AND PUBYEAR < 2027
AND SRCTYPE(j)
AND SRCTITLE(
  "Finite Elements in Analysis and Design"
  OR "Engineering with Computers"
  OR "Structural and Multidisciplinary Optimization"
  OR "Advances in Engineering Software"
  OR "Computer Methods in Applied Mechanics and Engineering"
)
```

**Targeted Secondary Query (Mesh Convergence / Same-Mesh Validation / Discretization Error)**:
```text
TITLE-ABS-KEY(
  (surrogate OR metamodel* OR kriging OR "Gaussian process*" OR "neural network*")
  AND ("finite element*" OR "finite-element")
  AND ("mesh convergence" OR "mesh sensitivity" OR "mesh refinement" OR "discretization error" OR "discretisation error" OR "coarse mesh" OR "same mesh")
)
AND PUBYEAR > 2021 AND PUBYEAR < 2027
AND SRCTYPE(j)
```

### 1.2 Equivalent Web of Science (Core Collection) Query String

```text
TS=(
  (surrogate OR metamodel* OR kriging OR "Gaussian process*" OR "neural network*" OR "DeepONet" OR "graph neural")
  AND ("finite element*" OR "finite-element" OR "FEA" OR "FEM")
  AND ("von Mises" OR "peak stress" OR "stress concentration" OR "stress distribution" OR "stress field" OR "deflection" OR "displacement" OR "buckling")
  AND (parametric* OR geometr* OR shape OR thickness OR fillet OR notch OR lattice OR shell OR plate OR beam OR bracket)
)
AND PY=(2022-2026)
AND DT=(Article)
AND SO=(
  "FINITE ELEMENTS IN ANALYSIS AND DESIGN"
  OR "ENGINEERING WITH COMPUTERS"
  OR "STRUCTURAL AND MULTIDISCIPLINARY OPTIMIZATION"
  OR "ADVANCES IN ENGINEERING SOFTWARE"
  OR "COMPUTER METHODS IN APPLIED MECHANICS AND ENGINEERING"
)
```

### 1.3 Inclusion & Exclusion Criteria & Four Audit Indicators

- **Inclusion**: Peer-reviewed 2022–2026 journal articles solving structural/solid-mechanics problems via FE with geometric or topological parameterization, using surrogate/ML/PINN/operator models for stress, deformation, buckling, or structural capacity.
- **Four Audit Indicators**:
  - **Ind. 1 (Mesh Convergence Scope)**: Was a mesh convergence/sensitivity study reported, and on how many distinct geometric configurations?
  - **Ind. 2 (Same-Mesh Surrogate Validation)**: Did surrogate validation/testing use the **same** FE mesh rule/pipeline as training?
  - **Ind. 3 (Cross-Design-Space Fine-Mesh / Analytical Check)**: Any independent fine-mesh or analytical verification of the surrogate across the design space?
  - **Ind. 4 (Discretization Error in Surrogate Error Budget)**: Was FE mesh discretization error discussed or budgeted as a component of surrogate error?

---

## 2. Flagship Computational Mechanics Cohort ($N = 26$, 2022–2026 — 100% Full-Text Verified)

Journal distribution: **FEAD** (6: `F1–F6`), **EwC** (6: `E1–E6`), **SMO** (5: `S1–S5`), **AES** (4: `A1–A4`), **CMAME** (5: `C1–C5`).

| ID | Authors (Year) | Journal | DOI (Verified) | Structural Problem & Surrogate | Ind. 1: Mesh Conv. (Configs) | Ind. 2: Same-Mesh Validation? | Ind. 3: Cross-Space Fine-Mesh / Analytical Check? | Ind. 4: Mesh Error in Surrogate Budget? |
|---|---|---|---|---|---|---|---|---|
| **F1** | Le-Duc, Nguyen-Xuan & Lee (2023) | FEAD 217, 103904 | `10.1016/j.finel.2022.103904` | Parametric trusses/beams/plates; FE-informed NN | **No** (0; fixed meshes, Sec 5 defers meshing to future work) | **Yes** (same fixed-mesh FEM simulator) | **No** | **No** |
| **F2** | Mai, Truong, Kang, Mai & Lee (2023) | FEAD 216, 103893 | `10.1016/j.finel.2022.103893` | Discrete truss/arch instability & buckling; DPINN | **No** (0; discrete bar/truss topologies) | **N/A** (unsupervised DPINN, no FE labels) | **Partial** (1 closed-form two-bar truss check) | **No** |
| **F3** | Fabra, Guasch, Baiges & Codina (2024) | FEAD 241, 104236 | `10.1016/j.finel.2024.104236` | Structural acoustic black holes; coarse FEM + ANN correction | **Yes** (explicit coarse vs. fine mesh) | **No** (coarse corrected & validated vs. fine FEM) | **Yes** (fine-mesh FE reference) | **Yes** (coarse-mesh error is ANN target) |
| **F4** | Velasquez-Gonzalez, Navarro, Aristizabal, Millwater & Restrepo (2025) | FEAD 252, 104461 | `10.1016/j.finel.2025.104461` | Phononic metamaterial unit cells; GEGP Bayesian opt. | **No** (0; fixed $\ge 6$ elem rule, Sec 4.1) | **Yes** (same HYPAD-FEM structured mesh) | **No** (1 final optimum validated dynamically/exp.) | **No** |
| **F5** | Abebe, Kim & Koo (2026) | FEAD 254, 104499 | `10.1016/j.finel.2025.104499` | 2D elasticity with variable holes/L-shapes; MAML-DEM | **No** (0 FE checks; collocation sensitivity only, Sec 4.1) | **N/A** (unsupervised DEM; compared vs. single COMSOL ref) | **No** (single COMSOL mesh, density unreported) | **No** |
| **F6** | Nguyen, Nguyen, Eiadtrong, Wattanasakulpong, Belarbi, Okasha, Mirrashid & Garg (2026) | FEAD 256, 104525 | `10.1016/j.finel.2026.104525` | Plate/shell nonlinear bending & post-buckling; coarse-mesh RNN (CMA) | **Partial** ($6\times 6$ vs. $14\times 14$ on **1** config, Sec 5.1) | **Yes** (all tests use same $6\times 6 \to 14\times 14$ IGA target) | **No** (no finer $>14\times 14$ IGA mesh tested) | **Partial** ($6\times 6$ error is target; $14\times 14$ error unbudgeted) |
| **E1** | Li, Song & Bai (2023) | EwC 39(3), 1885–1904 | `10.1007/s00366-021-01594-2` | Turbine rotor multi-failure stress/def.; vectorial surrogate | **No** (0; single fixed 'fine meshing' grid, Sec 4.1) | **Yes** (45 FE samples, 75/25 split + same-mesh MCS) | **No** | **No** |
| **E2** | Bui, Cao, Freitag, Hackl & Meschke (2023) | EwC 39(6), 4025–4043 | `10.1007/s00366-023-01867-y` | Parametric tunnel track design; CutFEM + surrogate | **No** (0; fixed 14,364-elem CutFEM mesh, Sec 4.1) | **Yes** (10-fold CV on same CutFEM mesh) | **No** | **No** |
| **E3** | Feng & Prabhakar (2024) | EwC 40(3), 1621–1635 | `10.1007/s00366-023-01849-0` | Composite RUC (6,825 runs) nonlinear stress–strain; PBNN | **Qualitative** ("within 10%", 0 configs/numbers shown, Sec 3.1) | **Yes** (60/20/20 split of same Abaqus dataset) | **No** | **No** (curve-fitting MSE only, not FE mesh error) |
| **E4** | Cai & Jelovica (2026) | EwC 42(1) | `10.1007/s00366-025-02261-6` | Stiffened panels (Abaqus `SR4`, 2,000/case) von Mises & disp.; HGT | **No** (0 shown; fixed element-count rule from [55], Sec 4) | **Yes** (80/10/10 split of same Abaqus dataset) | **No** | **No** |
| **E5** | Kumar, Sridhara & Suresh (2026) | EwC 42(5), 169 | `10.1007/s00366-026-02407-0` | Lattice force–displacement opt. (`0.4 mm` beams); surrogate | **No accuracy study** (20-pt solver-convergence fine-mesh retry + 1 curve, Sec 2.2) | **Mostly Yes** (500/994 same-mesh; + 6 fine-mesh checks) | **Limited** (6 designs on fine mesh, Sec 4.1–4.2) | **No** (Sec 5 notes simplified Abaqus limitation) |
| **E6** | Jana, Pal & Haldar (2026) | EwC 42(6) | `10.1007/s00366-026-02443-w` | Variable-thickness FGM shell panels (buckling/vib.); TSDT + GPR | **Yes — 1 config** ($2\times 2$ to $10\times 10$ at 3 $p$-values, Table 2) | **Yes** (4,000 LHS on $10\times 10$ mesh, 90/10 split) | **No** (literature check on FE solver only, Sec 3.2) | **No** |
| **S1** | Juliani & Gomes (2022) | SMO 65(1) | `10.1007/s00158-021-03095-8` | Constrained 3D steel frame opt. (MASTAN2); Kriging | **No** (0; discrete frame elements) | **Yes** (same MASTAN2 model) | **No** | **No** |
| **S2** | Thapa & Missoum (2022) | SMO 65(2), 41 | `10.1007/s00158-021-03114-8` | Composite wind-turbine blade (ANSYS APDL); Kriging/SVM + PCE | **No** (0; `"mesh"` = 0 hits) | **Yes** (same APDL + BEM/XFOIL model) | **No** (baseline NREL 5 MW check only) | **No** |
| **S3** | Shin, Jin, Yoo, Lee, Kim, Heo & Kang (2023) | SMO 66, 24 | `10.1007/s00158-022-03485-6` | Road wheel impact max von Mises stress (2,501 wheels); cVAE/cAE | **No** (0; automated OptiStruct impact FEA, Sec 3.3) | **Yes** (70/15/15 split + 63-wheel transfer on same FEA) | **No** | **No** |
| **S4** | Black & Najafi (2024) | SMO 67(6), 102 | `10.1007/s00158-024-03821-y` | Stress-constrained multiscale opt. (`64\times 64` RVE); DNN | **No** (0; fixed `64×64` micro + fixed macro meshes) | **Yes** (same `64×64` pipeline incl. DNS check) | **No** (fullscale DNS reuses `64×64` micro-mesh) | **No** (attributes 10–15% error to homogenization) |
| **S5** | Hosseinmardi & Bostanabad (2025) | SMO 68(10), 200 | `10.1007/s00158-025-04141-5` | Mesh-based simulation mappings (6 benchmarks); neural/GP | **No** (0; fixed literature meshes, encoder-grid $r$ only) | **Yes** (same fixed-mesh train/test splits) | **No** | **No** (budgets encoder-grid error, not FE mesh error) |
| **A1** | Bolandi, Li, Salem, Boddeti & Lajnef (2022) | AES 173, 103240 | `10.1016/j.advengsoft.2022.103240` | Damaged plates with stress conc. (61,440 FEA runs); CNN von Mises | **No** (0; fixed `5–10 mm` MATLAB PDE mesh on `600×600` grid) | **Yes** (80/20 split of same FEA dataset) | **No** | **No** |
| **A2** | Nashed, Renno & Mohamed (2023) | AES 176, 103392 | `10.1016/j.advengsoft.2022.103392` | Nonlinear plate/shell stress & def. (6,000 runs); image ML | **No** (0; uniform `256×256` ANSYS `SHELL181` mesh) | **Yes** (4000/1000/1000 split of same `256×256` FEA) | **No** | **No** |
| **A3** | Li, Amanov, Li, Wang, Wang & Abdel Wahab (2024) | AES 188, 103570 | `10.1016/j.advengsoft.2023.103570` | Residual stress under UNSM (45 runs); ANN/SVR/Kriging/PCE | **Yes — 1 config** (`10 μm` vs `20 μm` on substitute AA6061-T6) | **Yes** (LOOCV over 45 `20 μm` FEA runs) | **No** (1 Hertzian FE indentation check only) | **No** (18–20% FE-vs-exp error not in surrogate budget) |
| **A4** | Sarfarazi, Ferreira, Shamass, Tsavdaridis, Abarkan & Rabi (2026) | AES 221, 104262 | `10.1016/j.advengsoft.2026.104262` | Cellular steel beams (14,094 `SHELL181` runs); ML + CAD | **No** (0; `"mesh"` = 0 hits; fixed `<= 20 mm` size) | **Yes** (80/20 split of same `SHELL181` database) | **No** | **No** |
| **C1** | He, Koric, Kushwaha, Park, Abueidda & Jasiuk (2023) | CMAME 415, 116277 | `10.1016/j.cma.2023.116277` | Elastoplastic TO structures (15,000 Abaqus runs); ResUNet-DeepONet | **No** (0; fixed `128×128` structured mesh) | **Yes** (80/20 split of same `128×128` dataset) | **No** | **No** |
| **C2** | He, Koric, Abueidda, Najafi & Jasiuk (2024) | CMAME 429, 117130 | `10.1016/j.cma.2024.117130` | 3D beams (3,000) & cuboids w/ void (2,500 Abaqus tets); Geom-DeepONet | **Yes — 1 test config** (`M1–M3` on 1 cuboid in Sec 3.5.2; 0 in DoE gen.) | **Mostly Yes** (80/20 same-pipeline + 1 multi-mesh test) | **Partial** (1 test geometry on `M2, M3`) | **Partial** (qualitative SDF discretization note in Sec 3.5.2) |
| **C3** | Archbold, Kazlauskaite & Cirak (2024) | CMAME 432, 117423 | `10.1016/j.cma.2024.117423` | RDO bracket & cellular beam (compliance & max stress); VB-GP | **No** (0; 7,668-elem bracket mesh, no convergence check) | **Yes** (same deterministic FE model for MC check) | **No** | **Yes (conceptual)** ($\sigma_y$ in Eq. 2 represents FE discretization error, though unquantified) |
| **C4** | Nguyen-Van, Manogharan, Huang & Norato (2025) | CMAME 444, 118119 | `10.1016/j.cma.2025.118119` | TPMS lattices (`Gyroid`, `IWP`, `Primitive`) stress; poly. ensemble | **Yes — 3 configs** (3 unit cells `<1%` + shell-vs-solid check) | **Hybrid** (unit-cell 1000/200 same-mesh; macro `1/0.25 mm` vs conforming) | **Yes** (`1 mm` vs `0.25 mm` vs full conforming beams) | **Partial** (bounds shell-vs-solid error, not in poly. MSE) |
| **C5** | Liu, Zhong, Meidani, Abueidda, Koric & Geubelle (2026) | CMAME 451, 118668 | `10.1016/j.cma.2025.118668` | 6 benchmarks (incl. 3D lug, JEB); GINOT transformer | **No** (0; even downgrades C3D10 $\to$ C3D4 in Sec 3.6) | **Yes** (same-mesh splits across all 6 datasets) | **No** (varies boundary point-cloud density only) | **No** |

---

## 3. Re-Verification of Original 7-Paper Baseline Cohort (`B1–B7` — 100% Full-Text Verified)

| ID | Authors (Year) | Journal | DOI (Verified) | Structural Problem & Surrogate | Ind. 1: Mesh Conv. (Configs) | Ind. 2: Same-Mesh Validation? | Ind. 3: Cross-Space Fine-Mesh / Analytical Check? | Ind. 4: Mesh Error in Surrogate Budget? |
|---|---|---|---|---|---|---|---|---|
| **B1** | Yüksel (2026) | *J. Eng. Res.* 14(2), 2169–2181 | `10.1016/j.jer.2026.01.005` | Landing-gear bracket (7 params, ANSYS); multi-surrogate | **Yes — 1 config** (`8%` threshold) | **Yes** (80/20 split) | **No** | **No** |
| **B2** | Ronco, Gallio, Fontana, Pellerey & Mishra (2026) | *Mater. Des. Process. Commun.* 12, 1430406 | `10.1155/mdp2/1430406` | Steel wheel disc (8 params, 172 shell runs); FFNN | **No** (0; ~3 mm fixed size) | **Yes** (80/20 split; claims FE is "deterministic, noiseless") | **No** (4 optima on same mesh) | **No** |
| **B3** | Bologna, Konopada, Carbonaro, Audenino & Terzini (2026) | *Results Eng.* 32, 111990 | `10.1016/j.rineng.2026.111990` | Bone plates (4 params, 1,296 `SOLID186` runs); poly. SCF | **Yes** (simplified model + 3 representative `SOLID187` plates L/M/S in Supp.) | **Mixed** (LOOCV/13 runs same `SOLID186`; 13 real plates use `SOLID187`) | **No fine-mesh check** (real vs simplified differs up to 15.1%, attributed to geometry) | **No** |
| **B4** | ter Veer, Harder, Koyunseven, Isay & Braun (2026) | *Int. J. Fatigue* 210, 109692 | `10.1016/j.ijfatigue.2026.109692` | Sharp-notched flat bars (7,200 ANSYS `PLANE183` runs); ANN + TCD | **Inherited / No new study** (cites [36] `32` elem; increased to `144` after small-notch failure) | **Yes** (70/15/15 split of 248,400 samples) | **No** | **No** |
| **B5** | Persia, Sung, Lee & Burns (2025) | *Neural Comput. Appl.* 37(15), 8845–8867 | `10.1007/s00521-025-11039-2` | NASA wind-tunnel flexure (8 params, 561 ANSYS runs); DNN | **No** (0; single fixed element size) | **Yes** (80/10/10 split) | **No** (optimum on same mesh) | **No** |
| **B6** | Rezasefat & Hogan (2023) | *Mach. Learn.: Sci. Technol.* 4(4), 045052 | `10.1088/2632-2153/ad134a` | Plate w/ arbitrary inclusions (1,000 Abaqus `STRI65` runs); U-Net | **Yes — 10 circular-hole configs** (`El/W = 0.010, 0.015, 0.020`; 0 on polygon shapes) | **Yes** (900/100 split + OOD on `El/W = 0.010`) | **No** across polygon space (analytical check on 10 circular holes only) | **No** |
| **B7** | Yaqoob & Hai (2026) | *J. Appl. Sci. Eng.* 32, 26032046 | `10.6180/jase.202609_32.046` | 3U CubeSat frame (8 params, 414/800 ANSYS runs); Universal Kriging | **Yes — 1 config** (5 refinements `<1%`, 259k nodes / 140k elems) | **Yes** (289/125 split + 800-pt + optimum on same ANSYS model) | **No** | **No** |

---

## 4. Final Verified Quantitative Synthesis ($N = 33$, 100% Full-Text Audited)

| Audit Indicator | Flagship Core Journals (`N = 26`: FEAD/EwC/SMO/AES/CMAME) | Baseline Cohort (`N = 7`) | Combined Corpus (`N = 33`) |
|---|---|---|---|
| **Zero mesh-convergence study reported (0 configs)** | **18 / 26** (`69.2%`) *(+2 qualitative/solver-only: E3, E5)* | **2 / 7** (`28.6%`; B2, B5) *(+1 inherited: B4)* | **20 / 33** (`60.6%`) |
| **Same-mesh validation used for surrogate accuracy** | **20 / 26** strictly (`23 / 24 = 95.8%` of supervised FE–surrogates incl. 3 hybrid/mostly `C2, E5, C4`; 1 coarse-to-fine `F3`; 2 unsupervised PINN/DEM `F2, F5`) | **7 / 7** (`100%` for surrogate fit; B3 also tests 13 faithful STL plates) | **27 / 33** strictly (**30 / 31 = 96.8%** of supervised FE–surrogates) |
| **No cross-design-space fine-mesh / analytical surrogate check** | **21 / 26** (`80.8%`) *(only F3, C4 yes; C2, E5, F2 partial/limited)* | **7 / 7** (`100%`) | **28 / 33** (`84.8%`) |
| **FE discretization error NOT budgeted in surrogate error** | **23 / 26** (`88.5%`) *(only F3 yes; C3 conceptual; F6/C2 partial)* | **7 / 7** (`100%`) | **30 / 33** (`90.9%`) |

### Key Conclusions for *FEAD*
1. **Even in flagship computational mechanics journals, design-space mesh verification is rarely performed**: Across 26 flagship articles (2022–2026), **18/26 (`69.2%`)** report no FE mesh-convergence study at all (and **20/26** report either none or qualitative/solver-only checks), while **20/24 (`83.3%`)** supervised FE–surrogate studies validate exclusively on held-out runs from the same meshing pipeline (**23/24 = `95.8%`** primarily or exclusively).
2. **Nuanced exceptions strengthen credibility**: Explicitly crediting the few partial/full exceptions (`F3` Fabra et al. 2024; `C4` Nguyen-Van et al. 2025; `C3` Archbold et al. 2024 conceptual $\sigma_y$; `C2` He et al. 2024 single-geometry `M1–M3` check; `E5` Kumar et al. 2026 6-design fine-mesh check) demonstrates rigorous scholarship rather than strawmanning the literature.

---

## 中文小结（33 篇 100% 全文核查终稿）

经 KCL 机构权限与 OA 通道，**全部 33 篇文献（26 篇五大旗舰刊 + 7 篇基线文献）已完成 100% 全文核查**，所有 `[PDF_VERIFY]` / `[PDF_RECHECK]` 均已清零：
- **网格收敛缺失率**：26 篇旗舰刊中 **18/26（69.2%）** 完全未报告网格收敛研究（另有 2 篇仅定性或仅针对求解器收敛重算）；
- **同网格验证占比**：在 24 篇有监督 FE 代理模型旗舰刊论文中，**20/24（83.3%）** 严格采用同网格划分验证，含 3 篇混合/主要同网格（`C2, E5, C4`）后达 **23/24（95.8%）**（仅 `F3` 显式做粗→细修正；另有 `F2, F5` 为无监督 PINN/DEM）；
- **跨设计空间细网格检验与误差预算**：旗舰刊中 **21/26（80.8%）** 无跨设计空间细网格/解析验证，**23/26（88.5%）** 未将 FE 离散误差纳入代理模型误差预算。
