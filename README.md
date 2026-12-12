# Evolutionary and Structural Analysis of the PfATP4–PfABP Interface

A computational structural-bioinformatics project investigating the evolutionary conservation of the interaction interface between *Plasmodium falciparum* P-type ATPase 4 (PfATP4) and PfATP4-binding protein (PfABP), alongside the spatial relationship between this interface and known PfATP4 antimalarial resistance sites.

> **Project Status: Preliminary / Work in Progress**  
> This repository contains exploratory analysis scripts and processed residue-level tables for interface conservation and resistance-site distances. It is **not** yet a fully self-contained, plug-and-play pipeline: raw structural coordinates and ortholog FASTA inputs still require provenance documentation, and key statistical and numbering validations remain in progress.

---

## Research Questions

1. Are residues forming the **PfATP4–PfABP interaction interface** more evolutionarily conserved than non-interface exposed surface residues across *Plasmodium* species?
2. How are reported **PfATP4 resistance-associated mutation sites** positioned in 3D space relative to the mapped PfATP4–PfABP interface?

---

## Methodology Overview

- **Structural Reference:** Cryo-EM structure of the endogenous *Plasmodium falciparum* Dd2 PfATP4–PfABP hetero-dimer (**PDB: 9N10**, EMD-48801, 3.80 Å resolution).
  - **Chain A (PfATP4):** Non-SERCA-type Ca²⁺-transporting P-ATPase (1,264 residues; UniProt `Q9U445`).
  - **Chain B (PfABP):** PfATP4-binding protein (183 residues; UniProt `Q8IEF9`).
- **Interface Definition:** Residue pairs across Chains A and B with at least one non-hydrogen (heavy) atom within **4.0 Å**. Because PfABP residues 1–104 are unresolved in 9N10, interface mapping on Chain B is restricted to the modeled C-terminal region (residues 105–183), making the reported PfABP interface residue count a lower bound.
- **Comparative Sequence Analysis:** Multiple-sequence alignments generated via **FAMSA** using representative ortholog sequences from six *Plasmodium* species (*P. falciparum*, *P. reichenowi*, *P. vivax*, *P. knowlesi*, *P. berghei*, and *P. yoelii*).
- **Conservation Metrics:** Site-specific percent identity, normalized Shannon entropy conservation, and Jensen–Shannon divergence (JSD).
- **Structural Region Classification:** Residues are partitioned into **interface**, **other exposed surface**, or **buried core** using monomer relative solvent accessibility (Shrake–Rupley algorithm applied to the 9N10 coordinates).

---

## Preliminary Findings

### 1. Evolutionary Conservation by Structural Region

In the current processed dataset, an **invariant** site is defined as an alignment column with 100% amino-acid identity across all six included species:

| Protein | Interface Invariant | Other Exposed Surface Invariant | Buried Core Invariant |
| :--- | :---: | :---: | :---: |
| **PfATP4** (Chain A) | 25 / 31 (80.6%) | 221 / 409 (54.0%) | 452 / 545 (82.9%) |
| **PfABP** (Chain B) | 19 / 26 (73.1%) | 15 / 36 (41.7%) | 11 / 17 (64.7%) |

- **Interface vs. Surface:** Interface residues exhibit substantially higher sequence invariance than other exposed surface residues in **both** proteins.
- **Interface vs. Core:** In PfATP4, interface invariance is comparable to the buried protein core (80.6% vs. 82.9%). In PfABP, interface invariance exceeds the core estimate (73.1% vs. 64.7%), though the modeled PfABP core sample is small (\(n = 17\)) and should be interpreted cautiously.

### 2. Spatial Separation of Resistance-Associated Sites

Minimum heavy-atom distances measured in 9N10 from reported PfATP4 resistance-associated residues to the nearest modeled atom of PfABP:

| PfATP4 Resistance Site | Minimum Heavy-Atom Distance to PfABP (Å) |
| :--- | :---: |
| **A211** | 15.2 |
| **P412T** | 19.2 |
| **Q172K/H** | 19.5 |
| **G223R** | 20.0 |
| **V178I** | 23.7 |
| **G358** | 28.3 |
| **A353E** | 28.4 |

All evaluated resistance sites lie **≥ 15.2 Å** away from PfABP, well beyond the 4.0 Å direct-contact threshold. While none of these residues directly contact PfABP in the 9N10 conformation, physical distance alone does not rule out indirect allosteric or long-range conformational effects on complex stability.

---

## Repository Structure

```text
.
├── README.md
├── requirements.txt
├── data/
│   ├── processed/
│   │   ├── interface_conservation.csv
│   │   └── resistance_site_distances.csv
│   └── raw/
│       └── README.md
├── docs/
│   └── analysis-notes.md
├── figures/
│   ├── Figure1.png
│   ├── Figure1.pdf
│   └── README.md
└── scripts/
    ├── conservation_exploratory.py
    └── figure_and_strains.py
```

---

## Data Availability & Provenance

Full reproduction requires external structural and sequence inputs that are not yet tracked directly in this repository (see `data/raw/README.md` for required metadata):

- **3D Coordinates:** RCSB PDB entry **9N10** (`pdb_00009n10`), deposited by Haile et al. (2025).
- **Sequence Data:** *P. falciparum* reference sequences for PfATP4 (PlasmoDB `PF3D7_1211900` / UniProt `Q9U445`) and PfABP (PlasmoDB `PF3D7_1315500` / UniProt `Q8IEF9`), paired with orthologs from *P. reichenowi*, *P. vivax*, *P. knowlesi*, *P. berghei*, and *P. yoelii* retrieved from PlasmoDB and UniProt.

---

## Reproducibility & Methodological Caveats

The scripts in `scripts/` reflect exploratory workflows preserved for transparency and require refinement before automated execution:

1. **Hardcoded Paths:** `conservation_exploratory.py` expects `/mnt/user-data/uploads/9N10.cif` alongside `PfATP4_orthologs.fasta` and `PfABP_orthologs.fasta` in the working directory, while `figure_and_strains.py` requires `interface_conservation.csv` and the 9N10 coordinate file.
2. **Missing Raw Inputs:** Raw coordinate and FASTA files must be documented with exact accession numbers and retrieval dates in `data/raw/README.md` before committing.
3. **Numbering Mismatch Handling:** Current scripts log sequence-to-structure residue mismatches without halting execution. Verify zero mismatches before interpreting site-level mappings.
4. **JSD Statistical Test Direction:** In this implementation, JSD measures divergence from a uniform amino-acid background, meaning **higher JSD indicates stronger conservation**. Because `conservation_exploratory.py` applies `alternative='greater'` uniformly, the test direction must be verified and rerun before reporting JSD $p$-values.
5. **Exchangeability Assumption:** The permutation test pools interface and surface residues assuming independent exchangeability, ignoring sequence autocorrelation, 3D spatial clustering, and shared evolutionary history. Resulting $p$-values are strictly exploratory.
6. **Phylogenetic Non-Independence:** The six sampled species include closely related pairs (*P. falciparum*/*P. reichenowi* and *P. vivax*/*P. knowlesi*) rather than six independent evolutionary branches. A phylogenetically balanced one-representative-per-clade sensitivity check is planned.
7. **Distance Metric Definition:** Resistance-site distances reflect minimum heavy-atom distances to the modeled PfABP chain (residues 105–183) and should not be directly compared against $\text{C}\alpha\text{–C}\alpha$ distances.

---

## Scope & Interpretation Limits

- **Conservation ≠ Functional Essentiality:** High evolutionary conservation flags interface residues as candidates for mutagenesis or biochemical validation, not confirmed functional hotspots.
- **Not Proof of a "Resistance-Proof" Target:** Spatial separation from known PfATP4 drug-resistance mutations is a hypothesis-generating structural observation and does not demonstrate that interface-targeting inhibitors would avoid resistance.
- **Exploratory Statistics Only:** Residue-level permutation $p$-values do not account for phylogenetic structure and should not be interpreted as definitive statistical proof of purifying selection.

---

## Planned Next Steps

- [ ] Document exact PlasmoDB/UniProt accessions, retrieval dates, and FASTA provenance in `data/raw/README.md`.
- [ ] Refactor `scripts/` to accept CLI arguments or relative paths and enforce hard assertions on sequence-to-structure numbering alignment.
- [ ] Verify JSD hypothesis-test direction and rerun conservation statistics.
- [ ] Perform phylogenetic sensitivity analyses accounting for species relatedness.

---

## Primary Structural Reference

Haile, M. T., Shukla, A., Zhen, J., Mather, M. W., Bhatnagar, S., Morrisey, J. M., Zhang, Z., Vaidya, A. B., & Ho, C. M. (2025). Endogenous structure of antimalarial target PfATP4 reveals an apicomplexan-specific P-type ATPase modulator. *Nature Communications*, 16, 9092. [https://doi.org](https://doi.org/10.1038/s41467-025-64815-y)


## Author

Maïmouna Tougoutcho Coulibaly  
BSc student, Biochemistry–Microbiology  
Université des Sciences, des Techniques et des Technologies de Bamako (USTTB)  
Bamako, Mali
