# First-Principles & Multiscale Optical Modeling of Rare-Earth-Doped $\text{SnO}_2$ Electron Transport Layers

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python 3.11+](https://img.shields.io/badge/Python-3.11%2B-3776AB.svg?logo=python&logoColor=white)](https://www.python.org/)
[![DFT: Quantum ESPRESSO / VASP](https://img.shields.io/badge/DFT-QE%20%7C%20VASP-green.svg)](#computational-stack)

## Overview

This repository houses the computational workflows, first-principles input templates, defect thermodynamics scripts, and multiscale optical/device models for investigating **rare-earth-doped ($\text{Yb}^{3+}$, $\text{Er}^{3+}$, $\text{Tm}^{3+}$) rutile $\text{SnO}_2$ electron transport layers (ETLs)** in perovskite solar cells (PSCs).

Recent experimental studies demonstrate that incorporating rare-earth nanomaterials into $\text{SnO}_2$ ETLs significantly enhances perovskite solar cell power conversion efficiency (PCE); however, under standard 1-sun illumination, gains are dominated by surface passivation and interfacial band-offset tuning rather than measurable near-infrared (NIR) upconversion photocurrent. This project establishes a unified **DFT-to-device framework** to quantify:
1. The thermodynamic solubility limits and deep-level trap formation of lanthanide dopants ($\text{RE}_{\text{Sn}}$ vs. $\text{RE}_i$) in bulk rutile $\text{SnO}_2$.
2. Surface defect passivation ($-\text{OH}$ vs. $-\text{F}$ termination) and conduction band minimum ($\text{CBM}$) alignment at the $\text{SnO}_2(110)$/perovskite interface.
3. Coupled $4f$ energy-transfer upconversion (ETU) quantum yields and Transfer-Matrix Method (TMM) optical generation bounds across multilayer $\text{FTO}/\text{SnO}_2/\text{Perovskite}/\text{Spiro-OMeTAD}/\text{Ag}$ stacks.

---

## Multiscale Workflow

```text
[1. Bulk Rutile SnO2 (P4_2/mnm)] ──► Convergence (E_cut, k-mesh) & PBEsol / HSE06+SOC Benchmarks
               │
               ▼
[2. Charged Defect Supercells]  ──► Formation Energies E_f(q), Solubility Limits & 4f Trap Levels
               │
               ▼
[3. SnO2(110) Surface Slabs]    ──► -OH / -F Passivation & Planar-Averaged Potential Alignment
               │
               ▼
[4. 4f Rate Equations & Optics] ──► ETU Quantum Yield, TMM Optical Stack & SCAPS-1D J-V Validation
```

---

## Repository Structure

```text
re-sno2-psc-multiscale/
├── 01_bulk_convergence/          # Rutile SnO2 unit cell, plane-wave/k-point tests, PBEsol vs. HSE06+SOC
│   ├── inputs/                   # Quantum ESPRESSO / VASP input templates
│   └── results/                  # Relaxed .cif structures, band structures, and PDOS data
├── 02_defect_supercells/         # 2x2x3 & 3x3x4 supercells for RE_Sn, RE_i, V_O, and fluorine co-doping
│   ├── structures/               # Distorted & pristine defect supercells (ShakeNBreak)
│   └── corrections/              # Kumagai-Oba anisotropic finite-size electrostatic corrections
├── 03_surface_slabs/             # Symmetric SnO2(110) slabs with -OH and -F surface terminations
│   └── band_alignment/           # Macroscopic planar-averaged electrostatic potentials (Delta V)
├── 04_upconversion_optics/       # Coupled 4f ODE kinetics, TMM stack optics, and SCAPS-1D inputs
│   ├── rate_equations/           # Yb3+ -> Er3+/Tm3+ energy-transfer upconversion (ETU) solvers
│   ├── tmm_stack/                # Wavelength-dependent n(lambda), k(lambda) & optical generation G(x)
│   └── scaps_1d/                 # Device parameter sets benchmarked against experimental J-V curves
├── scripts/                      # Reusable Python automation & post-processing scripts
│   ├── build_sno2_structures.py  # Structure generation using pymatgen & ASE
│   ├── parse_defect_levels.py    # Charge transition level (CTL) and chemical potential analysis
│   └── run_tmm_uc_model.py       # Integrated TMM + upconversion J_SC upper-bound calculator
├── docs/                         # Research proposal slides, mathematical derivations, and notes
├── .gitignore                    # Excludes heavy DFT wavefunctions (WAVECAR, *.wfc*, *.save/)
├── environment.yml               # Conda environment specification for reproducible Python execution
└── README.md                     # Project documentation
```

---

## Computational Stack

* **First-Principles DFT:** Quantum ESPRESSO (v7.x) / VASP (v6.x)
  * *Functionals:* PBEsol for structural relaxation; HSE06 + Spin-Orbit Coupling (SOC) and DFT+$U$ for accurate band gaps ($E_g \approx 3.6\text{ eV}$) and localized $4f$ states.
  * *Pseudopotentials:* SSSP / PSlibrary PAW potentials for $\text{Sn}$, $\text{O}$, and $\text{F}$; Wentzcovitch / Topsakal PAW potentials for lanthanides ($\text{Yb}$, $\text{Er}$, $\text{Tm}$).
* **Structure & Defect Analysis (Python 3.11+):**
  * `pymatgen` & `ase` — Crystal symmetry handling, supercell construction, and slab cleaving.
  * `doped` & `ShakeNBreak` — Automated charged-defect workflow, chemical potential limits, and bond-distortion ground-state searching.
* **Optical & Device Modeling:**
  * `tmm` & `Solcore` — Coherent/incoherent Transfer-Matrix Method optical modeling.
  * `scipy` (`solve_ivp`) — Coupled differential equation solver for $4f$ upconversion population dynamics.
  * `SCAPS-1D` — 1D semiconductor drift-diffusion simulation for device-level $J\text{--}V$ benchmarking.
* **Visualization:** VESTA (crystal structures & charge density differences) and Matplotlib/SciencePlots.

---

## Getting Started

### 1. Clone the Repository
```bash
git clone https://github.com/<your-username>/re-sno2-psc-multiscale.git
cd re-sno2-psc-multiscale
```

### 2. Set Up the Python Environment
```bash
conda create -n sno2-dft python=3.11 -y
conda activate sno2-dft
pip install numpy scipy matplotlib pymatgen ase doped shakenbreak tmm
```

### 3. Run Initial Bulk $\text{SnO}_2$ Structure Generation
```bash
python scripts/build_sno2_structures.py
```

---

## Key Experimental & Theoretical Benchmarks

The optical stack parameters, conduction band offsets, and upconversion validation targets in this repository are benchmarked against recent experimental studies on multilayer and lanthanide-modified $\text{SnO}_2$ ETLs:

1. **Multilayer $\text{SnO}_2$ ETL Architecture:** Wira et al., *"Enhanced performance of triple-cation perovskite solar cells using amorphous-crystalline multilayer $\text{SnO}_2$ electron transport layers,"* *Optical Materials* (2026).
2. **Lanthanide Nanoparticles in $\text{SnO}_2$:** Liew et al., *"Interface passivation and band alignment engineering in ambient-processed perovskite solar cells via core/shell $\text{LiYbF}_4:\text{Tm}^{3+}/\text{LiYF}_4$ nanoparticles in double-layer $\text{SnO}_2$,"* *Surfaces and Interfaces* (2026).
3. **Tropical Irradiance & Device Benchmarking:** Lim et al., *"Long-term outdoor performance evaluation of bifacial photovoltaic modules under tropical climate conditions,"* *Energy Reports* (2026).

---

## Data Management Policy

To keep the repository lightweight and fast across local workstations and HPC clusters, raw binary DFT outputs (`WAVECAR`, `CHGCAR`, `LOCPOT`, `*.wfc*`, `*.save/`, and scratch `tmp/` directories) are excluded via `.gitignore`. All relaxed geometries (`.cif` / `CONTCAR`), input files, thermodynamic summary tables, and post-processing scripts are version-controlled.

## License

This project is licensed under the MIT License — see the [LICENSE](LICENSE) file for details.
