# z-dna-taxonomic-analysis

This repository contains the code and analysis pipelines accompanying our study on the taxonomic distribution, enrichment, and evolutionary dynamics of Z-DNA and Z-RNA–forming sequences across the tree of life.

## Project overview

Using the ZSeeker prediction framework, we performed a comprehensive, genome-scale survey of Z-DNA/Z-RNA motifs across **281,139 complete organismal genomes**, spanning Bacteria, Archaea, Eukaryota, and Viruses, including multiple telomere-to-telomere assemblies. For each genome, we generated high-resolution maps of Z-nucleic acid–forming sequences and compared observed patterns to dinucleotide-preserving simulated controls.

## Key findings

- Cellular genomes exhibit **pervasive enrichment** of Z-DNA relative to expectation
  
- Viral genomes display **strong lineage-specific behavior**:
  - Several DNA virus groups show modest enrichment
  - RNA viruses, most notably **Influenza A and B**, show extreme depletion of Z-RNA–forming sequences

- A predictive model trained on non-Influenza viruses (cross-validated R² ≈ 0.73) identifies GC content, genome type, and host type as primary determinants of Z-nucleic acid density, yet **systematically over-predicts Z-RNA in Influenza**, consistent with strong lineage-specific negative selection.

Together, these results define distinct evolutionary regimes: widespread enrichment of Z-DNA in cellular genomes consistent with regulatory roles, and pronounced depletion of Z-RNA motifs in specific viral lineages, likely reflecting adaptation to host nucleic acid sensing pathways.

## Repository contents

This repository provides:
- Genome-wide Z-DNA/Z-RNA prediction pipelines
- Dinucleotide-preserving simulation workflows
- Enrichment and depletion analyses
- Feature-relative and positional profiling (e.g. TSS/TES)
- Statistical testing and regression modeling code

The code is intended to ensure **full reproducibility** of all analyses reported in the associated manuscript.

## Code availability

All scripts, configuration files, and documentation required to reproduce the analyses are available in this repository:

https://github.com/Georgakopoulos-Soares-lab/z-dna-taxonomic-analysis

