# Evolutionary and Structural Analysis of the PfATP4–PfABP Interface

A student-led computational structural-bioinformatics project investigating the evolutionary conservation of the interaction interface between *Plasmodium falciparum* P-type ATPase 4 (PfATP4) and PfATP4-binding protein (PfABP).

> **Project status:** preliminary / work in progress. The repository contains an exploratory analysis script and a processed residue-level conservation table. It is not yet a fully reproducible computational workflow: the structural coordinate file and ortholog FASTA inputs used in the analysis still need to be added with their provenance, and several statistical and residue-numbering checks remain to be completed.

## Research question

Are residues at the PfATP4–PfABP interaction interface more evolutionarily conserved than other exposed surface residues, and how are reported PfATP4 resistance-associated sites positioned relative to the mapped interface?

## Current analysis

- Structural reference: PDB **9N10**, the PfATP4–PfABP complex.
- Interface definition: residue pairs with at least one non-hydrogen atom pair within **4.0 Å**.
- Comparative analysis: multiple-sequence alignments of representative ortholog sequences from six *Plasmodium* species.
- Conservation measures recorded in the processed table: per-site identity, normalized entropy conservation, and Jensen–Shannon divergence (JSD).
- Structural region classification: interface, other exposed surface, or buried core, based on monomer relative solvent accessibility.

## Preliminary findings

In the current processed table:

| Protein | Interface invariant | Other exposed surface invariant | Buried core invariant |
|---|---:|---:|---:|
| PfATP4 | 25/31 (80.6%) | 221/409 (54.0%) | 452/545 (82.9%) |
| PfABP | 19/26 (73.1%) | 15/36 (41.7%) | 11/17 (64.7%) |

Here, “invariant” means that the aligned column has 100% identity among the sequences included in this analysis. These observations are preliminary and depend on the sequence set, alignment, residue mapping, and structural classification. Interface conservation is higher than that of other exposed surface residues in this dataset, but is not higher than the buried core for PfATP4.

## Repository contents

```text
.
├── README.md
├── data/
│   ├── processed/
│   │   └── interface_conservation.csv
│   └── raw/
│       └── README.md
├── docs/
│   └── analysis-notes.md
├── figures/
│   └── README.md
└── scripts/
    └── conservation_exploratory.py
```

## Reproducibility status and important limitations

The script in `scripts/` is the exploratory script used during the initial analysis. It is preserved for transparency, but **is not currently a plug-and-play pipeline**:

1. It refers to `/mnt/user-data/uploads/9N10.cif` and expects `PfATP4_orthologs.fasta` and `PfABP_orthologs.fasta` in the working directory.
2. The raw coordinate and FASTA inputs are not included in this repository yet. See `data/raw/README.md` for what must be documented before adding them.
3. The script prints sequence-to-structure numbering mismatches but does not stop when mismatches are found. Confirm that the mismatch count is zero and verify residue numbering before relying on mapped positions.
4. Its Mann–Whitney test uses `alternative='greater'` for both identity and JSD. Higher identity is consistent with greater conservation, but higher JSD from the chosen background is not automatically a conservation direction. Do not report the JSD p-values from this exploratory script as evidence of greater interface conservation without revising and validating the statistical analysis.
5. The permutation procedure pools interface and surface residues and treats residue indicators as exchangeable. It does not account for sequence dependence, structural/phylogenetic dependence, or the small number of sampled species. Treat its p-values as exploratory and do not present them as confirmatory evidence.
6. Six species are represented; these are not six phylogenetically independent observations.

The processed CSV is provided as the current derived output, not as proof that every analysis step has been independently reproduced. The methods and limitations should be updated as validation proceeds.

## Tools and software

The exploratory script uses Python and the following packages/modules:

- NumPy
- Biopython (`Bio.SeqIO`, `Bio.PDB`)
- pyFAMSA (`pyfamsa`)
- SciPy

PyMOL was also used interactively for structural inspection and visualization. No machine-learning model or AI model was used in the current analysis.

A pinned, tested environment file has not yet been created. Package versions should be recorded after the workflow is made reproducible.

## Planned next steps

- Add the exact PDB 9N10 coordinate file and ortholog FASTA inputs, or provide stable download/accession links and document how they were retrieved.
- Verify sequence identity and residue numbering between the FASTA reference sequences and the resolved structure chains.
- Revisit conservation statistics, including the direction and interpretation of JSD, and use an analysis that respects the limitations of the sequence sample.
- Complete and document the resistance-site distance analysis, including the exact mutation nomenclature and atom-selection method.
- Add scripts for figure generation and a figure with a reproducible source table.
- Perform computational energetic analysis (for example, validated interface alanine scanning) if feasible.
- Propose experimental validation through targeted mutagenesis, complex-stability assessment, and parasite growth assays. These experiments have **not** been performed as part of the current work.

## Citation

Structural reference: PDB **9N10**. The associated study is Haile et al. (2025), “Endogenous structure of antimalarial target PfATP4 reveals an apicomplexan-specific P-type ATPase modulator,” *Nature Communications*. DOI: `10.1038/s41467-025-64815-y`.

Please cite the original structural study and the underlying sequence/data resources when reusing this analysis. This repository is a student research work in progress; do not cite the exploratory CSV as an independently validated biological result.

## Author

Maïmouna Tougoutcho Coulibaly  
BSc student, Biochemistry–Microbiology  
Université des Sciences, des Techniques et des Technologies de Bamako (USTTB)  
Bamako, Mali
