# Analysis notes

## Definitions used in the current exploratory output

- **Interface:** a residue in chain A or B with at least one non-hydrogen atom within 4.0 Å of a non-hydrogen atom in the partner chain in PDB 9N10.
- **Other surface:** a non-interface residue with monomer relative solvent accessibility (rSASA) >= 0.25.
- **Core:** a non-interface residue with monomer rSASA < 0.25.
- **Invariant:** per-column identity equals 1.0 among the aligned sequences retained by the script.

## Interpretation guardrails

Conservation is consistent with evolutionary constraint, but does not by itself establish that a residue is essential, that the interface can be pharmacologically disrupted, or that interface targeting will prevent resistance. Spatial separation between a resistance-associated site and the mapped interface does not rule out allosteric or indirect effects.

The reported interface-to-surface percentages are descriptive comparisons from the current dataset. Statistical significance should not be claimed until sequence sampling, residue mapping, dependence, and test direction have been reviewed.

## Structure numbering

The exploratory script maps reference sequence positions to alignment columns and compares structure residue names to the first FASTA sequence. It currently reports mismatches without enforcing a zero-mismatch condition. This must be fixed before making residue-level claims from the mapping.
