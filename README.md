# Interactive Amorphous Periodic Table

[![Live Demo](https://img.shields.io/badge/Live%20Demo-GitHub%20Pages-2563EB?style=for-the-badge&logo=github)](https://btemuujin.github.io/Amorphous_periodic_table/)
[![Python 3.9+](https://img.shields.io/badge/python-3.9+-blue.svg)](https://www.python.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)

> 🚀 **Live Interactive Web Application**: [https://btemuujin.github.io/Amorphous_periodic_table/](https://btemuujin.github.io/Amorphous_periodic_table/)

---

## Overview

A publication-grade scientific periodic table visualization and interactive web application that classifies all **118 chemical elements** ($Z = 1\text{--}118$) by their role in forming **inorganic amorphous solids and glasses**, backed by **247 experimentally verified inorganic amorphous systems** across **78 active elements** (`100%` of stable non-noble-gas elements):
- **Mutually Exclusive 6-Group Structural Partition**: Distinguishes **50 framework-forming / polyhedral intermediate elements** (*"Makes Amorphous Phase Possible"*, full cell coloring — `5 + 7 + 12 + 11 + 15 = 50`, including **Mercury `Hg`**) from **28 modifier / charge-compensator / BMG cage elements** (*"Part of Reported Amorphous Systems"*, diagonal 50/50 half-split cell coloring) and **40 uncolored elements** (`40` White) with zero verified inorganic amorphous phases in `amorphous_materials.db`.
- **Five Inorganic Glass Families**: **Oxides** (84 systems; 74 tetrahedral), **Metallic Glasses** (83 systems), **Chalcogenides** (45 systems; 31 tetrahedral), **Covalent Networks** (29 systems; 25 tetrahedral), and **Halides** (6 systems; 3 tetrahedral).
- **Four Thermodynamic & Kinetic Synthesis Regimes**: **Bulk Melt-Quenched Glasses & BMGs** (142 systems, $R_c \sim 10^{-2}\text{--}10^3\text{ K/s}$), **Vapor-Deposited / Thin-Film Amorphous Solids** (58 systems, $R_{c,\text{eff}} > 10^8\text{ K/s}$), **Rapid-Quenched Melt-Spun Ribbons & Levitated Melts** (32 systems, $R_c \sim 10^4\text{--}10^6\text{ K/s}$), and **Solid-State / Chemical Amorphization** (15 systems — polymer-derived ceramics, sol-gel, ball-milling, electrodeposition, and pressure-induced polyamorphism).
- **Short- and Medium-Range Order (SRO / MRO) Characterization**: Fourier-consistent structure factor $S(Q)$ (**FSDP** in network glasses vs. **Principal Diffraction Peak (PP)** in metallic glasses) and pair distribution function $g(r)$ with **X-ray ($f_\alpha(Q)f_\beta(Q)$) vs. signed NIST coherent neutron ($\bar{b}_\alpha \bar{b}_\beta$)** Faber–Ziman probe weighting (capturing negative-$\bar{b}$ contrast in $\text{H}, \text{Li}, \text{Ti}, \text{V}, \text{Mn}$ and $\text{Ti–Zr}$ null-matrix pairs), bond-angle distribution $P(\theta)$, coordination numbers, ring statistics / Voronoi polyhedra, and crystalline-to-amorphous conversion pathways.

Built upon foundational glass science frameworks by **W. H. Zachariasen** (*J. Am. Chem. Soc.*, 1932), **K.-H. Sun** (*J. Am. Ceram. Soc.*, 1947), **J. C. Phillips** (*J. Non-Cryst. Solids*, 1979), **A. Inoue** (*Acta Mater.*, 2000), **D. B. Miracle** (*Nat. Mater.*, 2004), and **F. Hellman** (*Rev. Mod. Phys.*, 2017).

---

## Preview

### 1. Static Publication-Grade Periodic Table (300 DPI)

The high-resolution master reference poster (`amorphous_periodic_table.png`, print-ready 300 DPI) displays all 118 elements arranged in an 18-column IUPAC format with separated Lanthanides and Actinides, structural role color coding (50 Full-Color, 28 Half-Split, 40 White), verified system counts ($N$), tetrahedral coordination badges (`◆`), synthesis regime markers, and a detailed visual legend.

[![Static Amorphous Periodic Table Poster (300 DPI)](amorphous_periodic_table.png)](amorphous_periodic_table.png)

---

### 2. A Glance at the Live Interactive Application

The interactive web application runs in any desktop or mobile browser with zero server dependencies (fully self-contained, mobile-responsive `index.html`, Zero-CORS offline execution). It provides **3 top-level views**, a collapsible **More Filters & Exports** bar, interactive co-occurrence highlighting, and a **consolidated 3-tab progressive-disclosure element inspection drawer**.

> 🌐 **Launch the Live Application**: [https://btemuujin.github.io/Amorphous_periodic_table/](https://btemuujin.github.io/Amorphous_periodic_table/)

**Interactive Highlights at a Glance:**
- **3 Top-Level Views**:
  1. **1. Periodic Table** — Interactive 118-element grid with real-time filtering by **Synthesis Regime** (*Bulk Melt-Quenched 142*, *Vapor / Thin-Film 58*, *Rapid-Quenched 32*, *Solid-State / Chemical 15*), **Structural Role Group** (Groups 1a–3), **Inorganic Glass Class** (Oxides, Metallic Glasses, Chalcogenides, Covalent Networks, Halides), **Tetrahedral CN=4 Capability**, heatmap color modes, and chemical system/DOI search.
  2. **2. Crystal vs. Amorphous Advantages** — Quantitative benchmark comparisons across 6 materials-physics domains (*Superconductivity*, *Composition Freedom*, *Mechanics & Corrosion*, *Superionic Transport*, *Optics & Dielectrics*, and *Magnetism, Phase Change & Topology*).
  3. **3. Formula Amorphizability Calculator** — Interactive chemical formula parser evaluating constituent glass-forming roles, coordination motifs, and amorphization propensity.
- **Collapsible *More Filters & Exports* Bar**: One-click `.csv` and `.bib` (BibTeX) catalog exports alongside advanced multi-criteria filters.
- **Consolidated 3-Tab Progressive-Disclosure Element Drawer**:
  1. **Overview, 3D Local Coordination & GFA** — Interactive **Three.js WebGL** polyhedral viewer with an automatic **zero-CDN 2D SVG polyhedral fallback** (including Frank–Kasper BMG cages for non-oxidic lanthanides), a $T_g$/$R_c$ glass-forming ability scorecard, and expandable *Co-Occurrence*, *Glass-Forming Mechanism*, and *Crystalline Reference* sections.
  2. **Verified Systems & Citations** — Clickable experimental DOIs plus optional `foundational_theory_doi` links, GFA badges ($T_g$, $T_x$, $\Delta T_x$, $\log_{10} R_c$), and per-element `.csv` / `.bib` exports.
  3. **Structure: $S(Q)$ & $g(r)$** — Fourier-consistent $S(Q)$ and $g(r)$ shown first with an **X-ray ($f_\alpha(Q)f_\beta(Q)$) vs. signed NIST coherent neutron ($\bar{b}_\alpha \bar{b}_\beta$)** Faber–Ziman probe toggle and accurate **FSDP vs. Principal Diffraction Peak (PP)** labels, plus expandable *Bond Angles $P(\theta)$*, *Ring / Voronoi Topology*, and *Partial Pairs*.

---

## Amorphous Classification & Visual Legend

| Structural Role Group | Count | Cell Style | Criteria & Representative Elements | Cell Swatch |
| :--- | :---: | :---: | :--- | :---: |
| **1a. Primary Tetrahedral Network Former** | 5 | Full Color | Open 3D $sp^3$ / $d^0$ corner-sharing tetrahedral framework ($N_{\text{coord}} \approx 4$): **Si**, **Ge**, **P**, **B**, **As** | Pastel Sky Blue (`#7EC8E3`, border `#0284C7`) |
| **1b. Bridging Anion Network Former** | 7 | Full Color | Flexible two- or three-coordinate bridging anions linking network polyhedra: **O**, **S**, **Se**, **N**, **F**, **Cl**, **Br** | Pastel Mint (`#A7F3D0`, border `#059669`) |
| **2a. Conditional Tetrahedral Intermediate** | 12 | Full Color | Adopts 4-coordinate tetrahedral network sites with charge compensation or vapor quenching: **Al**, **Ga**, **Zn**, **Be**, **C**, **V**, **Mo**, **W**, **Ti**, **Sn**, **In**, **Cd** | Pastel Lavender (`#C4B5FD`, border `#7C3AED`) |
| **2b. Oxide / Chalcogenide / Halide Polyhedral Intermediate** | 11 | Full Color | High-field-strength or lone-pair cations forming $\text{MO}_5$/$\text{MO}_6$/$\text{HgS}_2$/$\text{HgS}_4$/$\text{ThF}_8$ polyhedra or refractory BMG solutes: **Te**, **Sb**, **Ta**, **Hf**, **Bi**, **Pb**, **Sc**, **Os**, **Tl**, **Hg**, **Th** | Pastel Amber (`#FDE68A`, border `#D97706`) |
| **2c. Metallic Cluster / BMG Host Intermediate** | 15 | Full Color | Early/mid/late transition metals forming solute-centered Kasper/icosahedral `<0,0,12,0>` clusters and BMG matrices in metallic glasses: **Cu**, **Ni**, **Zr**, **Fe**, **Co**, **Pd**, **Nb**, **Mn**, **Pt**, **Cr**, **Au**, **Ru**, **Rh**, **Re**, **Ir** | Pastel Apricot (`#FDBA74`, border `#EA580C`) |
| **3. Network Modifier / Charge Compensator / Cage** | 28 | Diagonal 50/50 Split | Oxide non-bridging oxygen (NBO) modifiers, charge compensators, and Frank–Kasper BMG cages: **Li–Cs**, **Mg–Ba**, **Ag**, **Y**, **La–Lu** (excl. **Pm**), **U**, **I**, **H** | Pastel Rose (`#F9A8D4` / `#FFFFFF` diagonal split, border `#DB2777`) |
| **Uncolored (No Verified Amorphous Phase)** | 40 | White | Zero verified inorganic amorphous systems in `amorphous_materials.db` (noble gases, transuranics, $\text{Tc}$, $\text{Pm}$, etc.) | White (`#FFFFFF`, border `#CBD5E1`) |

---

## Scientific Rigor & Provenance

- **100% Crossref & OpenAlex Verified Citations (`data/verified_doi_registry.json`)**:
  Every cataloged amorphous system, foundational theory link, and crystalline-to-amorphous conversion benchmark resolves to a live peer-reviewed DOI (**279 unique verified DOIs** across **252 audited catalog entries**, `HTTP 200 OK`, verified author/year/journal/title match) and is experimentally confirmed by diffuse X-ray/neutron scattering ($S(Q)$ FSDP or Principal Diffraction Peak), pair distribution function $g(r)$, TEM selected-area electron diffraction (SAED), and/or differential scanning calorimetry ($T_g$ / $T_x$).
- **Explicit Experimental Peak-Anchor vs. Composition-Weighted Analytic Spectral Provenance**:
  In **Structure: $S(Q)$ & $g(r)$**, the interface explicitly badges whether curves are anchored to **Direct Experimental / RMC Benchmark Peaks** (**50 direct experimental diffraction/EXAFS/NMR benchmark systems** (`52` formula/alias keys in `DIRECT_EXPERIMENTAL_SRO_BENCHMARKS`) in `src/structural_characterization_data.py`, read dynamically from `data/amorphous_periodic_table_118.json`, such as $\text{SiO}_2$, $\text{GeSe}_2$, $\text{Al}_2\text{O}_3$, $\text{Ta}_2\text{O}_5$, $\text{Zr}_{41.2}\text{Ti}_{13.8}\text{Cu}_{12.5}\text{Ni}_{10}\text{Be}_{22.5}$, $\text{Cu}_{50}\text{Zr}_{50}$, $a\text{-Si}$, $a\text{-FeGe}$, $a\text{-FeSi}$, $a\text{-MoGe}$, $a\text{-H}_2\text{O}$) or **Composition-Weighted Analytic Reconstructions** (**197 composition-weighted systems** reconstructed from canonical experimental pair bond lengths and family FSDP/PP/coordination rules). In both cases, the continuous $g(r) \leftrightarrow S(Q)$ curves displayed in Tab 3 are **coordination-conserving Lorch-windowed Fourier analytic reconstructions** (anchored to published $Q_{\text{FSDP}}$, $Q_1$, $r_1$, first-shell $\text{CN}$, and bond-angle benchmarks rather than raw point-by-point digitized experimental spectra) with **X-ray ($f_\alpha(Q)f_\beta(Q)$)** and **signed NIST coherent neutron ($\bar{b}_\alpha \bar{b}_\beta$)** Faber–Ziman probe weighting (switching to differential $G_N(r) = g_N(r) - 1 \to 0$ on near-null-matrix compositions $|\bar{b}| < 0.8\text{ fm}$ such as $\text{H}_2\text{O}$ and $\text{MnSi}$).
- **Unbiased 5-Term Composite Amorphous Induction Score ($S_i \in [0, 100]$)**:
  $$S_i = 100 \times \left(0.30\,\tilde{f}_i + 0.25\,\kappa_i \tilde{H}_i + 0.20\,\kappa_i B_i + 0.15\,\kappa_i \tilde{x}_{i,\text{multi}} + 0.10\,\frac{C_i}{5}\right), \qquad \kappa_i = \frac{n_i}{n_i + 3}$$
  where:
  - $\tilde{f}_i = \ln(1 + n_i) / \ln(1 + n_{\max})$ is the log-normalized occurrence frequency across all 247 systems;
  - $\tilde{H}_i = \min(1, H_i / \log_2(N_{\text{el}} - 1))$ is the normalized partner diversity Shannon entropy (weighted by $\kappa_i$);
  - $\kappa_i = n_i / (n_i + 3)$ is the sample-confidence factor damping small-$n_i$ variance;
  - $B_i$ is the backbone/cluster role fraction (proportion of occurrences serving as a CRN former, bridging anion, conditional/polyhedral intermediate, or metallic-glass cluster/matrix/solute former, plus `0.25` partial host credit per majority-solvent $\ge 50\text{ at.%}$ electropositive BMG cage such as `Mg, Ca, Sr, La, Pr, Gd`; $0$ for ionic modifiers and monovalent terminators `H`, `I`);
  - $\tilde{x}_{i,\text{multi}} = \min(1, \bar{x}_{i,\text{multi}} / 0.50)$ is the multicomponent host fraction ($\bar{x}_{i,\text{multi}}$ averages over multicomponent $N_{\text{el}} \ge 2$ systems and falls back to $\bar{x}_i$ for purely monatomic elements without any artificial penalty); and
  - $C_i / 5$ measures cross-class versatility across the 5 inorganic glass families.

  > **Note on Catalog Curation & Sampling:** Occurrence counts $n_i$ and frequencies $f_i$ measure **archetype breadth** across distinct peer-reviewed glass families curated in `amorphous_materials.db` rather than raw literature paper volume.

---

## Quick Start

### 1. Run the 6-Step Pipeline

```bash
# bd-idempotent by default; pass --sync-beads to synchronize Beads issue transitions
python3 run_pipeline.py --skip-online
```

This executes all six deterministic stages (`bd`-idempotent by default unless `--sync-beads` is passed):
1. **`src/step1_retrieve_literature.py`** — Compiles curated amorphous material records across 5 inorganic classes plus 5 organic negative controls (`data/raw_amorphous_records.json`).
2. **`src/step2_parse_normalize.py`** — Normalizes formulas to canonical IUPAC stoichiometry, filters out organic control glasses, classifies the 4 synthesis regimes, extracts GFA metrics ($T_g$, $T_x$, $\Delta T_x$, $\log_{10} R_c$), flags 4-coordinate tetrahedral network formers, and computes SRO/MRO structural characterizations (`amorphous_systems.json`).
3. **`src/step3_ingest_sqlite.py`** — Ingests normalized records into `amorphous_materials.db` with indexed `materials` (including explicit `has_fsdp`, `principal_peak_q1_inv_A`, and `fsdp_q1_inv_A` — `NULL` on metallic glasses — columns) and `material_elements` tables.
4. **`src/step4_statistical_analysis.py`** — Computes elemental frequencies, co-occurrence matrix $C_{ij}$, Pearson $\phi$/$r$, Mutual Information, Shannon partner entropy $H_i$, and the 5-term Composite Amorphous Induction Score $S_i$ (`data/statistical_analysis_results.json`).
5. **`src/step5_generate_report.py`** — Exports the comprehensive analytical report (`amorphous_periodic_table_report.md`).
6. **`src/step6_build_periodic_table_data.py`, `generate_amorphous_table.py` & `build_interactive_table.py`** — Builds the 118-element dataset (`data/amorphous_periodic_table_118.json`) with `src/amorphous_advantage_data.py` and `src/structural_characterization_data.py`, renders the 300 DPI publication poster (`amorphous_periodic_table.png`), and compiles the interactive web application (`index.html`).

### 2. Run the Test Suite

```bash
python3 -m unittest discover -s tests -p "test_*.py" -v
```

### 3. Launch Interactive Web App Locally

```bash
# Option A: Standard library HTTP server
python3 -m http.server 8000
# Open http://localhost:8000 in your browser

# Option B: Direct zero-server offline viewing (embedded data, zero-CORS)
open index.html      # macOS
xdg-open index.html  # Linux
```

---

## Repository Structure

```text
Amorphous_periodic_table/
├── index.html                          # GitHub Pages root web application (self-contained, 3 views, 3D WebGL + SVG fallback)
├── amorphous_periodic_table.png        # 300 DPI publication-grade periodic table poster
├── amorphous_materials.db              # Indexed SQLite database (247 systems; materials & material_elements tables)
├── amorphous_systems.json              # Normalized 247-system catalog with GFA & SRO/MRO profiles
├── build_interactive_table.py          # Self-contained interactive HTML compiler (generates index.html)
├── generate_amorphous_table.py         # 300 DPI publication-grade Matplotlib poster generator
├── run_pipeline.py                     # End-to-end 6-step pipeline orchestrator
├── pyproject.toml                      # Python package & dependency metadata
├── README.md                           # Project documentation
├── data/
│   ├── amorphous_periodic_table_118.json
│   ├── baseline_elements_118.json
│   ├── raw_amorphous_records.json
│   ├── statistical_analysis_results.json
│   ├── verified_doi_registry.json          # 100% Crossref & OpenAlex verified DOI audit registry (279 unique DOIs)
│   ├── vpn_extracted_sro_mro.json          # Institutional VPN full-text & abstract SRO/MRO extraction summary
│   └── vpn_extracted_structural_tables.json # Extracted full-text structural tables & SRO/MRO mentions
├── src/
│   ├── amorphous_advantage_data.py
│   ├── catalog_oxides_chalcogenides.py
│   ├── catalog_metals_covalent.py
│   ├── catalog_extended_systems.py
│   ├── step1_retrieve_literature.py
│   ├── step2_parse_normalize.py
│   ├── step3_ingest_sqlite.py
│   ├── step4_statistical_analysis.py
│   ├── step5_generate_report.py
│   ├── step6_build_periodic_table_data.py
│   ├── structural_characterization_data.py
│   ├── verify_and_resolve_dois.py
│   └── vpn_fulltext_extractor.py
└── tests/
    └── test_pipeline.py                # Unit & end-to-end verification suite (Steps 1–6, DOI audit, SRO/MRO & UI checks)
```

---

## Core References

1. **Zachariasen, W. H.** (1932). *The Atomic Arrangement in Glass*. Journal of the American Chemical Society, 54(10), 3841–3851.
2. **Sun, K.-H.** (1947). *Fundamental Condition of Glass Formation*. Journal of the American Ceramic Society, 30(9), 277–281.
3. **Phillips, J. C.** (1979). *Topology of covalent non-crystalline solids I: Short-range order in chalcogenide alloys*. Journal of Non-Crystalline Solids, 34(2), 153–181.
4. **Inoue, A.** (2000). *Stabilization of metallic supercooled liquid and bulk amorphous alloys*. Acta Materialia, 48(1), 279–306.
5. **Miracle, D. B.** (2004). *A structural model for metallic glasses*. Nature Materials, 3(10), 697–702.
6. **Salmon, P. S., Martin, R. A., Mason, P. E., & Cuello, G. J.** (2005). *Topological versus chemical ordering in network glasses at intermediate and extended length scales*. Nature, 435(7038), 75–78.
7. **Sheng, H. W., Luo, W. K., Alamgir, F. M., Bai, J. M., & Ma, E.** (2006). *Atomic packing and short-to-medium-range order in metallic glasses*. Nature, 439(7075), 419–425.
8. **Hellman, F., et al.** (2017). *Interface-induced phenomena in magnetism*. Reviews of Modern Physics, 89(2), 025006.
