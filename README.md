# Z-DNA/Z-RNA dynamics across organismal and viral genomes
 
<p align="center">
  <img src="workflow.png" alt="Study overview (Fig. 1A)" width="800">
</p>
 
Code for Megalovasilis et al., **"Characterization of Z-DNA/Z-RNA dynamics across organismal and viral genomes"**, *Genome Research* ([YEAR]; doi: [DOI]).
 
We predicted Z-DNA- and Z-RNA-forming sequences with ZSeeker in 323,959 complete and reference genome assemblies (60,782 species) from Archaea, Bacteria, Eukaryota and Viruses, excluded predicted bases within short tandem repeats (STRs) annotated with PERF, and compared every genome with a dinucleotide-preserving shuffled control. The analyses cover density across the taxonomy, prediction score and length, dinucleotide composition, enrichment over the shuffled genomes, genomic compartments, profiles around transcription start and end sites, CpG islands in eight telomere-to-telomere (T2T) primate genomes, and the presence and depletion of predicted Z-DNA/Z-RNA across viral families.
 
## Repository contents
 
| Path | Description |
|---|---|
| `[NOTEBOOK NAME].ipynb` | The complete study in one notebook: part A (data download to every analysis table) and part B (every figure panel and its statistics) |
| `make_supplemental_tables.py` | Builds Supplementary Tables S1–S3 from the notebook outputs |
| `environment/` | Conda environments used (`py_env.yml`, `zseeker_env.yml`, `perf_env.yml`) |
| `docs/workflow.png` | Study overview (Fig. 1A) |
| `LICENSE` | MIT License |
 
## Data
 
All input data are public; nothing needs to be requested from the authors.
 
| Resource | Source |
|---|---|
| Genome assemblies and GFF annotations | NCBI GenBank and RefSeq (assembly summaries of 26 June 2026); the 323,959 accessions are listed in Supplementary Table S2 |
| Taxonomy | NCBI Taxonomy `new_taxdump` (29 June 2026) |
| Viral metadata | NCBI Virus (6 December 2026) |
| ZSeeker predictions, observed genomes | [ZSeekerDB](https://zseeker-db.com/) on Zenodo. Entire dataset: CSV [10.5281/zenodo.23677639](https://doi.org/10.5281/zenodo.23677639), [10.5281/zenodo.23678010](https://doi.org/10.5281/zenodo.23678010); JSON [10.5281/zenodo.23677625](https://doi.org/10.5281/zenodo.23677625), [10.5281/zenodo.23677745](https://doi.org/10.5281/zenodo.23677745); Parquet [10.5281/zenodo.23677791](https://doi.org/10.5281/zenodo.23677791), [10.5281/zenodo.23677789](https://doi.org/10.5281/zenodo.23677789); BED [10.5281/zenodo.23677870](https://doi.org/10.5281/zenodo.23677870) |
| ZSeeker predictions by superkingdom | Archaea, Bacteria and Viruses: CSV [23677150](https://doi.org/10.5281/zenodo.23677150), JSON [23677146](https://doi.org/10.5281/zenodo.23677146), Parquet [23677152](https://doi.org/10.5281/zenodo.23677152). Eukaryota: CSV [23677533](https://doi.org/10.5281/zenodo.23677533), JSON [23677610](https://doi.org/10.5281/zenodo.23677610), Parquet [23677297](https://doi.org/10.5281/zenodo.23677297). All four superkingdoms, BED: [23677154](https://doi.org/10.5281/zenodo.23677154) |
 
The ZSeekerDB release covers 324,198 assemblies. Of these, 239 were no longer retrievable from NCBI on 7 December 2026 and are excluded from the study; Supplementary Table S2 lists the assemblies analyzed. STR annotations and shuffled genomes are not deposited: part A regenerates them exactly from the NCBI assemblies.
 
## Analysis overview
 
**Part A. Data preparation and analyses**
 
1. **Assemblies (A1–A8).** Download the GenBank and RefSeq assembly summaries; select Complete Genome assemblies and chromosome-level RefSeq reference genomes; download genome FASTA and GFF files; remove genomes larger than 1 GB compressed; build the metadata table; recompute genome size from unambiguous A/C/G/T bases.
2. **Taxonomy (A9–A10).** Assign NCBI ranked lineages to every assembly.
3. **Predictions (A11–A15).** ZSeeker v1.8 (default parameters) and PERF v0.4.8 STRs (`-m 1 -M 6 -l 10`, at least three repeat units, merged with bedtools) on the observed genomes. A dinucleotide-preserving shuffle of every genome (uShuffle, k = 2) is checked in A13, then ZSeeker and PERF are run on the shuffled genomes.
4. **Densities (A16–A19).** Genome-wide raw, STR and non-STR Z-DNA/Z-RNA densities for observed and shuffled genomes, an independent check of these densities (A17), eukaryotic motif-diversity densities, and prediction score and length.
5. **Composition and enrichment (A20–A22).** Dinucleotide frequencies, 10- and 6-class dinucleotide enrichment, and enrichment over the shuffled genomes.
6. **Genomic context (A23–A27).** Enrichment in genomic compartments from the GFF annotations; profiles around TSSs and TESs; CpG islands (UCSC `cpgIslandExt`) and CpG-masked profiles in the eight T2T primates.
7. **Viruses (A28–A29).** NCBI Virus metadata, density by viral group, the matched comparison, the leave-one-family-out presence model and the ridge density model.
 
**Part B. Figures and statistics**
 
One section per figure panel (Figs. 2–6, Supplementary Figs. S1–S2 and Table 1). Each section draws the panel and writes its statistics to `statistics/<panel>.tsv`; the last cell collects these files into `zdna_statistics_all_panels.xlsx`. `make_supplemental_tables.py` then writes Supplementary Tables S1–S3.
 
## Running the notebook
 
- **Paths.** Each cell defines its paths at the top (`OUT`, `FASTA_DIR`, `CONDA` and the output folders). Point them to your own directories.
- **Environments.** Create the three conda environments in `environment/` (`conda env create -f environment/py_env.yml`, and the same for the other two). The notebook runs in `py_env`.
- **Long steps (A3, A11, A12, A14, A15).** These were run on a Slurm cluster. Each is a Python cell followed by a commented Slurm script: save the cell as the `.py` file named in the next cell, save the next cell without the leading `# ` as the `.slurm` file, and submit it with `sbatch`. Finished outputs are skipped, so a resubmitted job resumes where it stopped.
- **Shuffled genomes.** They are never stored. Each is regenerated in memory from the NCBI genome: sequences are upper-cased (U to T, other symbols to N), the random generator is seeded once per assembly with `cksum(accession) mod 2147483647`, and each sequence is shuffled with uShuffle at k = 2. Step A13 checks that dinucleotide counts are preserved and that the same seed gives the identical genome.
- **Compiled helpers.** Several cells compile small C++17 libraries with `g++` (zlib needed) the first time they run.
- **Disk.** The ZSeeker and PERF outputs take about 430 GB (one file per assembly in each of four folders), in addition to the genome FASTA files.
- **Part B** needs only the tables written by part A.
 
## Software
 
| Software | Version | Use |
|---|---|---|
| ZSeeker | 1.8 | Z-DNA/Z-RNA prediction, default parameters |
| PERF | 0.4.8 | STR annotation |
| bedtools | 2.31.1 | Merging STR intervals |
| uShuffle (Python module) | 1.2.2 | Dinucleotide-preserving shuffle |
| UCSC `cpgIslandExt` (`cpg_lh`) | built from kentUtils source | CpG islands in the T2T primates |
| aria2 | 1.37.0 | Genome downloads |
| Python | 3.9.7 | pandas 2.3.1, NumPy 2.0.2, SciPy 1.13.1, scikit-learn 1.6.1, Matplotlib 3.9.4, seaborn 0.13.2, pyCirclize 1.9.1 |
| g++ with zlib | C++17 | Accelerated counting steps |
 
## Citation
 
Megalovasilis G, Bochalis E, Chantzi N, Patsakis M, Chartoumpekis DV, Wang G, Vasquez KM, Georgakopoulos-Soares I. Characterization of Z-DNA/Z-RNA dynamics across organismal and viral genomes. *Genome Research* [YEAR]; doi: [DOI].
 
The ZSeeker predictions can also be browsed in ZSeekerDB: https://zseeker-db.com/
 
## License
 
MIT. See `LICENSE`.
