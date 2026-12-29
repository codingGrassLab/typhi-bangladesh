# *Salmonella* Typhi in Bangladesh

A reproducible phylogenomic survey of **2,252 publicly available *Salmonella enterica* serovar Typhi genomes** collected in Bangladesh between **1984 and 2019**, reconstructed end to end from raw Illumina reads.

Every step runs from a script in [`scripts/`](scripts/), against a fixed reference and fixed random seeds. The numbers quoted below are written by [`scripts/validate.py`](scripts/validate.py) into [`results/summary/`](results/summary/) and can be regenerated from the results in this repository.

---

## Headline results

| | |
|---|---|
| Genomes analysed | 2,252 (plus the CT18 reference) |
| Collection years | 1984 - 2019 |
| GenoTyphi genotypes | 30, plus 4 isolates whose call names two genotypes |
| Dominant genotype | 4.3.1.1 (H58 lineage I), 828 isolates - 36.8 % |
| Bangladesh-specific clades recovered | 3.3.2.Bd1, 3.3.2.Bd2, 4.3.1.3.Bdq |
| Core-genome SNPs after recombination removal | 7,865 sites |
| Ciprofloxacin resistance determinants | 2,175 of 2,252 - 96.6 % |
| Azithromycin resistance determinants | 55 of 2,252 - 2.4 % |
| Agreement with published GTGC genotypes | 2,252 / 2,252 |

![Figure 1](figures/figure1_collection_overview.png)

---

## The collection

Sequences and metadata were taken from the public release of the **Global Typhoid Genomics Consortium** (GTGC) and from the ENA records it points to. The selection is deliberately narrow and mechanical: every criterion is a single comparison, applied by [`scripts/select_samples.py`](scripts/select_samples.py), and every excluded record is retained in `samples.tsv` with the reason it was dropped.

A record is kept when **all** of the following hold:

| Criterion | Requirement |
|---|---|
| Country of origin | Bangladesh |
| Library strategy | WGS |
| Sequencing platform | Illumina |
| Library layout | Paired |
| Read files | Exactly two FASTQ URLs with two MD5 checksums |
| Estimated depth | >= 30x before cleaning (`base_count` / 4,809,037) |
| GTGC assembly QC | Not flagged `exclude_assembly` |
| Collection year | Known |

Of 2,272 candidate records, **20 were excluded**: 13 not WGS, 4 failing GTGC assembly QC, and 3 below 30x estimated depth. The remaining **2,252** form the analysis set. [`scripts/verify_samples.py`](scripts/verify_samples.py) re-derives every one of those verdicts independently and checks the table against ENA and the GTGC release field by field.

Sampling is uneven by design of the source collection rather than by choice here: 589 isolates are from 2017 and 655 from 2018, together **55 % of the collection**. Country of diagnosis is Bangladesh for 2,001 isolates; the remaining 251 were diagnosed abroad (United Kingdom 136, USA 88, Australia 20, Singapore 4, France 3) and are recorded as travel-associated cases of Bangladesh origin.

---

## Pipeline

```
  ENA public FASTQ                       GTGC release metadata
         |                                        |
         |  download.sh                           |  fetch_metadata.py
         |  verify_md5.sh                         |  select_samples.py
         v                                        v
   raw read pairs  ------------------------>  samples.tsv  (2,252 kept)
         |                                     verify_samples.py
         |  run_fastqc.sh      4,504 quality reports
         |  run_fastp.sh       adapter and quality trimming
         v
   cleaned read pairs
         |
         +---------------------------+---------------------------+
         |                           |                           |
         v                           v                           v
   run_kraken2.sh             run_mykrobe.sh               run_snippy.sh
   species confirmation       genotype + resistance        map to CT18
         |                           |                           |
         v                           v                           v
   2,252 / 2,252 pass         30 genotypes                 per-sample variants
   both gates                 9 drug classes                      |
                                     |                            |  run_snippy_core.sh
                                     |                            v
                                     |                   core.full.aln
                                     |                   4,809,037 x 2,253
                                     |                            |
                                     |                            |  snippy-clean_full_aln
                                     |                            v
                                     |                     clean.full.aln
                                     |                            |
                                     |                            |  run_gubbins.sh
                                     |                            v
                                     |              recombination-filtered alignment
                                     |              2,253 x 7,865 sites
                                     |                            |
                                     |              +-------------+-------------+
                                     |              |                           |
                                     |              v                           v
                                     |       run_iqtree.sh              run_fastbaps.sh
                                     |       ML tree, 1,000 UFBoot      10 BAPS clusters
                                     |              |                           |
                                     +--------------+-------------+-------------+
                                                                  |
                                                                  v
                                                       make_microreact.sh
                                                       tree.nwk + metadata.csv
                                                                  |
                                                    +-------------+-------------+
                                                    v                           v
                                             make_figure.sh                validate.py
                                             figures/figure1          results/summary/
```

---

## Steps

| # | Step | Tool | Version | Output |
|---|---|---|---|---|
| 1 | Metadata retrieval | `fetch_metadata.py` | - | `work/ena_metadata.tsv`, `work/gtgc_accessions.txt` |
| 2 | Sample selection | `select_samples.py` | - | `samples.tsv`, 2,272 rows x 29 columns; 2,252 kept, 20 excluded with reasons |
| 3 | Download and check | `download.sh`, `verify_md5.sh` | - | 4,504 FASTQ files, every one matching the byte count ENA publishes |
| 4 | Raw read QC | FastQC | 0.13.0 | 4,504 reports |
| 5 | Trimming | fastp | 1.4.0 | >= 60 % reads retained and >= 20x residual depth enforced per sample |
| 6 | Species confirmation | Kraken2 | 2.1.3 | 2,252 / 2,252 pass both gates |
| 7 | Genotyping and AMR | Mykrobe | 0.13.0, panel 20240407 | 30 genotypes, 9 drug classes |
| 8 | Reference mapping | snippy | 4.6.0 | per-sample variants against CT18 |
| 9 | Core alignment | snippy-core | 4.6.0 | 4,809,037 x 2,253; 5,190 core SNP sites |
| 10 | Recombination removal | Gubbins | 3.5 | 7,865 sites retained |
| 11 | Phylogeny | IQ-TREE | 3.1.4 | ML tree, 2,253 tips |
| 12 | Population structure | fastbaps | 1.0.8 | 10 clusters |
| 13 | Visualisation | ggtree | 4.0.5 | `figures/`, `results/microreact/` |
| 14 | Checks | `validate.py` | - | `results/summary/validation.tsv` and its two supporting tables |

### Reference

All mapping is against ***S*. Typhi CT18**, GenBank `AL513382.1`, chromosome length **4,809,037 bp**. CT18 is itself genotype 3.2.1 and is included in the phylogeny as a 2,253rd taxon.

### Kraken2 gates

Species confirmation applies two gates:

1. The top species call must be *Salmonella enterica*.
2. No other species may exceed 1.0 % of classified reads.

All 2,252 read sets pass both. Median *S. enterica* assignment is 26.8 % of reads (minimum 11.8 %) and the highest non-*Salmonella* species in any sample reaches 0.66 %. The large unassigned fraction is expected with the 8 GB standard Kraken2 database, where most reads are classified at ranks above species.

### Phylogenetic inference

```
  alignment      2,253 sequences x 7,865 sites
                 3,577 parsimony-informative, 4,288 singleton, 0 constant
                 4,680 distinct patterns, 1.38 % gaps or ambiguity per sequence
  model          GTR+F+ASC+G4            (ascertainment bias correction, SNP-only alignment)
  support        1,000 ultrafast bootstrap replicates
  seed           1234
  best log L     -70,573.708
  tree length    0.2926 substitutions per site
  gamma alpha    1.709
```

The tree is rooted on **ERR1764877**, the single genotype 0.0.2 isolate. This is the earliest-branching lineage present in the collection, used here as a pragmatic in-group root; no external outgroup was sequenced or added.

---

## Results

### Population structure

Bootstrap support is bimodal: 644 of 2,250 internal branches (28.6 %) reach 95-100 %, while 1,146 (50.9 %) fall below 50 %. This is expected for a dense, recently expanded collection - half the internal branches are near-zero in length and carry little information.

The table below reports, for every genotype with at least 40 isolates, whether a single branch of the maximum-likelihood tree separates that genotype and its descendants from everything else. Clade counts exceed the typed counts wherever a genotype has named descendants in the collection. Full table for all 25 testable groups: [`results/summary/genotype_clades.tsv`](results/summary/genotype_clades.tsv).

| Genotype | Isolates typed | Isolates in clade | One branch separates it | Bootstrap |
|---|---|---|---|---|
| 4.3.1.1 | 828 | 828 | no - largest pure clade 819 | 25 |
| 3.2.2 | 334 | 334 | yes | 81 |
| 2.3.3 | 301 | 301 | yes | **100** |
| 4.3.1.3.Bdq | 145 | 145 | yes | **99** |
| 3.3.2 | 129 | 285 | yes | **100** |
| 2.0.1 | 110 | 110 | yes | **100** |
| 3.3.2.Bd1 | 100 | 100 | yes | **100** |
| 4.3.1.3 | 87 | 232 | yes | 86 |
| 3.3.2.Bd2 | 56 | 56 | yes | **100** |
| 2.1.7 | 42 | 42 | yes | **100** |

Across all 25 groups with two or more isolates, **20 are separated by a single branch in both the IQ-TREE and the Gubbins tree.** The five that are not are 4.3.1.1 (819 of 828 in its largest pure clade), the primary lineages 3 and 2, the intermediate group 3.2, and the six-isolate group 2.2. The three Bangladesh-specific clades - 3.3.2.Bd1, 3.3.2.Bd2 and 4.3.1.3.Bdq - are each recovered as a single clade at 99 % or 100 % support.

Two results deserve to be read together. The H58 lineage-I genotype 4.3.1.1 is by far the largest group in the collection, yet the branch that would define it carries only 25 % bootstrap support, and nine of its 828 isolates fall outside its largest pure clade. Its *parent* groups are better behaved: lineage 4 (1,097 taxa, support 68) and 4.3.1 (1,094 taxa, support 71) are each separated by a single branch. The data resolve where 4.3.1.1 sits in the tree far better than they resolve its internal boundary.

### fastbaps clusters

Ten clusters were recovered from the recombination-filtered alignment (prior `optimise.symmetric`, seed 1234). **Seven contain a single genotype at 100 % purity.** The remaining three are not alike, and only two of them follow the nesting of the genotyping scheme. Full table: [`results/summary/fastbaps_composition.tsv`](results/summary/fastbaps_composition.tsv).

| Cluster | Isolates | Genotypes | Largest genotype | Purity |
|---|---|---|---|---|
| 1 - 7 | 42, 110, 99, 35, 333, 779, 301 | 1 each | 2.1.7, 2.0.1, 3.3.2.Bd1, 2, 3.2.2, 4.3.1.1, 2.3.3 | 100 % |
| 8 | 311 | 8 | 4.3.1.3.Bdq, 143 | 46.0 % |
| 9 | 187 | 3 | 3.3.2, 129 | 69.0 % |
| 10 | 56 | 23 | 3.1.2, 12 | 21.4 % |

Cluster 8 groups the whole 4.3.1 radiation - 4.3.1.3.Bdq with 4.3.1.3, 4.3.1.1, 4.3.1, 4.3.1.2 and 4.3.1.2.1 - and cluster 9 groups 3.3.2 with 3.3.2.Bd2. Both are the expected behaviour of a clustering method applied to a nested genotyping scheme. **Cluster 10 is different:** it is a 56-isolate remainder spread across 23 rare genotypes drawn from every primary lineage, and should be read as "everything too rare to cluster", not as a biological group.

### Antimicrobial resistance determinants

Predicted from genome sequence by Mykrobe for all 2,252 isolates. Mykrobe distinguishes full calls (`R`) from minor-allele calls (`r`); the table counts both, and the minor column shows how many of each total they are. Only six minor calls occur in the whole collection. Regenerated by `make_figure.sh` into [`results/summary/resistance_by_drug.tsv`](results/summary/resistance_by_drug.tsv).

| Antimicrobial | Isolates with determinants | % | of which minor calls |
|---|---|---|---|
| Ciprofloxacin | 2,175 | 96.6 | 0 |
| Sulfonamides | 922 | 40.9 | 2 |
| Ampicillin | 823 | 36.5 | 0 |
| Chloramphenicol | 770 | 34.2 | 1 |
| Trimethoprim | 770 | 34.2 | 1 |
| Tetracycline | 196 | 8.7 | 2 |
| Azithromycin | 55 | 2.4 | 0 |
| Ceftriaxone | 2 | 0.1 | 0 |
| Carbapenem | 0 | 0.0 | 0 |

These are **genotypic predictions, not phenotypic susceptibility measurements.**

### Figure

[`figures/figure1_collection_overview.pdf`](figures/figure1_collection_overview.pdf) - a single composite panel:

- **A** - maximum-likelihood phylogeny, tips coloured by genotype, with a scale bar in substitutions per site. The tree holds 2,253 taxa; the root tip ERR1764877 is dropped from this panel only, because its branch is 1.76 times longer than the deepest in-group path and would otherwise compress every other clade into the right-hand third of the panel.
- **B** - isolates per collection year, stacked by genotype on the same colour scale
- **C** - number of isolates carrying determinants for each antimicrobial, labelled with the percentage

Genotypes with fewer than 40 isolates are grouped as *Other*: 121 taxa, being 120 isolates plus the CT18 reference, across 23 distinct calls. Colour families follow primary lineage: blues for lineage 2, greens for lineage 3, oranges for lineage 4.

### Interactive view

[`results/microreact/`](results/microreact/) holds a rooted tree and a 2,253-row, 31-column metadata table ready for upload to [Microreact](https://microreact.org/upload): genotype, fastbaps cluster, year, country of origin and diagnosis, travel association, per-drug resistance calls, plasmid count, and sequencing metadata. Coordinates are **country centroids only** - the public metadata carries no sub-national location.

---

## Validation

[`scripts/validate.py`](scripts/validate.py) recomputes eight checks from the results in this repository and writes them to [`results/summary/validation.tsv`](results/summary/validation.tsv). It exits non-zero if any of them fails. Checks marked *partial* are reported honestly rather than suppressed: the tree does not perfectly recover every genotype, and the table says so.

| Check | Result | |
|---|---|---|
| Distinct GenoTyphi calls | 30 single genotypes over 2,249 isolates; 4 more carry a mixed call naming two genotypes | pass |
| Mykrobe vs published GTGC genotypes | 2,252 / 2,252 agree - 2,248 exact, 4 mixed calls containing the published type | pass |
| GenoTyphi marker SNPs recovered from the snippy alignment | 376 / 376 allele comparisons agree, over the 15 of 87 markers that are variable in the core alignment | pass |
| Reference alleles at marker positions | 15 / 15 match CT18 | pass |
| Genotypes vs the IQ-TREE tree | 20 of 25 groups separated by a single branch | partial |
| Genotypes vs the Gubbins tree | 20 of 25 groups separated by a single branch | partial |
| Bootstrap support distribution | 644 / 89 / 97 / 85 / 189 / 1,146 branches in the 95-100, 90-94, 80-89, 70-79, 50-69 and 0-49 bins | pass |
| IQ-TREE vs Gubbins, branch by branch | 1,016 of 2,250 splits shared; **623 of the 644 branches with >= 95 % support (96.7 %) are in both trees** | pass |
| Fitted model vs the raw alignment | base frequencies reproduce the alignment exactly (largest difference 0.0000); transition:transversion 6.72 from the fitted rates and 3.57 from 323,435 raw allele differences | pass |

The last check deserves emphasis. The two trees share only 45.2 % of all splits, which looks alarming until agreement is binned by support:

```
  IQ-TREE support   branches   also in Gubbins   agreement
   95-100 %              644          623          96.7%
   90- 94 %               89           65          73.0%
   80- 89 %               97           76          78.4%
   70- 79 %               85           49          57.6%
   50- 69 %              189           93          49.2%
    0- 49 %             1146          110           9.6%
```

Disagreement sits precisely where support is low. The two programs agree almost perfectly wherever the data support a conclusion, and disagree wherever they do not - which is the behaviour that low support is supposed to indicate.

### Comparison with published figures

The checks above are internal: they test this pipeline against itself and against the genotype calls distributed with the source collection. The table below is external. It compares figures produced here against the figures reported for Bangladesh in the Global Typhoid Genomics Consortium meta-analysis (Carey et al., *eLife* 2023, [10.7554/eLife.85867](https://doi.org/10.7554/eLife.85867)), which was published from the same underlying genome collection but through an independent route: assembly-based characterisation in Pathogenwatch rather than read mapping and Mykrobe.

The two denominators differ and are not expected to match. The published Bangladesh figures rest on 1,591 genomes selected as representative for prevalence estimation; the set analysed here is the 2,252 Bangladesh read sets that passed the quality gates in this pipeline. Proportions are therefore comparable while counts are not, and the comparison is informative where it concerns the structure of the population rather than its exact size.

[`scripts/compare_published.py`](scripts/compare_published.py) recomputes every row and writes [`results/summary/published_comparison.tsv`](results/summary/published_comparison.tsv).

| Claim | This analysis | Published |
|---|---|---|
| Genotype 4.3.1 and derived (H58) | 1,094 / 2,252 (48.6 %) | 42 % (670 / 1,591) |
| Genotype 4.3.1.1 and derived | 831 / 2,252 (36.9 %) | 34 % (546 / 1,591) |
| Genotype 4.3.1.3 and derived | 232 / 2,252 (10.3 %) | 7.1 % (113 / 1,591) |
| Genotype 4.3.1.2 and derived | 14 / 2,252 (0.6 %) | 0.6 % (9 / 1,591) |
| Genotype 3.3.2, excluding the Bd sublineages | 129 / 2,252 (5.7 %) | 5.8 % (93 / 1,591) |
| Genotype 2.3.3 and derived | 301 / 2,252 (13.4 %) | 17.2 % (274 / 1,591) |
| Genotype 3.2.2 and derived | 334 / 2,252 (14.8 %) | 264 / 1,591 |
| Multidrug resistant | 667 / 2,252 (29.6 %) | 25 % (393 / 1,591) |
| Ciprofloxacin non-susceptible | 2,175 / 2,252 (96.6 %) | exceeding 95 % in 2010-2020 |
| gyrA S83F carriers | 1,638 / 2,252 (72.7 %) | 79 % |
| gyrA S83Y carriers | 283 / 2,252 (12.6 %) | 9.2 % |
| Ciprofloxacin resistant, by the published definition | 160 / 2,252 (7.1 %) | emerging, 3-6 % |
| 4.3.1.3.Bdq share of ciprofloxacin resistant isolates | 147 / 160 (91.9 %) | 95 % |
| Extensively drug resistant | 0 / 2,252 | not yet established outside Pakistan |
| **acrB mutants, azithromycin resistance associated** | **55** | **55**, of 74 worldwide |
| **Distinct acrB mutation and genotype combinations** | **7** | **7**, of 13 worldwide |
| 4.3.1.1 with acrB R717Q | 35 | 38, mainly Bangladesh |
| **3.2.2 with acrB R717Q** | **12** | **12**, Bangladesh |
| **Ceftriaxone resistant isolates** | **2, both genotype 3.3.2, carrying CTX-M-15 with blaTEM-1** | **2, genotype 3.3.2, CTX-M-15** |

Several rows are exact. The count of azithromycin resistance-associated *acrB* mutants is 55 in both, the number of distinct *acrB* mutation and genotype combinations is 7 in both, the 3.2.2 R717Q count is 12 in both, and both find exactly two ceftriaxone-resistant isolates of genotype 3.3.2 carrying CTX-M-15 alongside blaTEM-1. The absence of extensively drug-resistant typhoid is reproduced, as is the near-saturation of ciprofloxacin non-susceptibility and the dominance of 4.3.1.3.Bdq among the ciprofloxacin-resistant fraction. Where figures differ they differ in the direction the different denominators predict, and the ranking of genotypes by prevalence is preserved.

One row required resolving. The published article describes genotype 4.3.1.3.Bdq as carrying GyrA-S83F together with *qnrS*. All 145 isolates of that genotype in this analysis carry gyrA S83Y rather than S83F, with *qnrS1*. Checking the consortium's own per-isolate data table settles the point: for the same 145 accessions it records `gyrA_S83Y = 1` and `gyrA_S83F = 0`, matching the calls made here for every isolate. The two analyses agree; the substitution named in the article narrative does not match the data distributed with it.
---

## Limitations

- **The collection ends in 2019.** It describes the Bangladesh *S*. Typhi population up to that point and says nothing about subsequent years.
- **Sampling is uneven in time.** 55 % of isolates come from 2017-2018; year-on-year comparisons across the full 1984-2019 span reflect sampling effort at least as much as epidemiology.
- **Resistance is predicted, not measured.** All AMR figures are genotypic calls from Mykrobe; no phenotypic susceptibility testing was performed.
- **Geography is country-level only.** The public metadata carries no district or facility, so the map shows a single point per country.
- **Half the internal branches are weakly supported.** Deep backbone relationships within primary lineages should not be read from this tree; the strongly supported clades should.
- **The dominant genotype is the least well resolved.** 4.3.1.1 carries 25 % bootstrap support and is not separated by a single branch. Nothing in this analysis should turn on its exact boundary.
- **fastbaps clusters are not genotypes.** Two of ten clusters merge a parent genotype with its descendants and one is a remainder of rare types; the clustering complements the genotyping scheme rather than replacing it.
- **The root is internal.** ERR1764877 is the earliest-branching isolate in this collection, not an external outgroup, so the position of the root is a choice and not an inference.

---

## What is in this repository

Everything needed to recompute every number quoted above, and nothing that can be
regenerated from it. A clone is about 54 MB.

| Kept | |
|---|---|
| `scripts/` | all 21 scripts, the whole pipeline |
| `samples.tsv` | every candidate record, kept or dropped, with the reason |
| `results/summary/` | the seven tables the text quotes |
| `results/microreact/` | the rooted tree and its 2,253-row metadata table |
| `results/iqtree/` | `out.treefile`, `out.contree`, and the full IQ-TREE report |
| `results/gubbins/` | the final tree, per-branch statistics, and the 2,253 x 7,865 recombination-filtered alignment the tree was built from |
| `results/core/` | `core.tab`, the allele of every isolate at each of the 5,190 core SNP sites |
| `results/mykrobe/`, `results/kraken2/`, `results/fastbaps/` | the per-sample summary tables |
| `work/tgc/TGC_data.csv` | the GTGC release table the sample set is defined from, unmodified (CC BY 4.0) |
| `envs/` | the four conda environments, version-pinned |
| `LICENSE` | MIT, for the code in this repository |
| `figures/` | the composite figure, PDF and PNG |
| `ref/genotyphi_markers.tsv` | the 87 GenoTyphi marker positions the validation checks against |

Not kept: 545 GiB of reads, 4,504 FastQC reports, 2,252 fastp JSON reports, 2,252
Kraken2 reports, 2,252 Mykrobe JSON files, the per-sample snippy output, and the
4,809,037-column whole-chromosome alignment. Each is reproducible with the scripts
here, and each is summarised by a table that is kept.

From a fresh clone, with Python 3 and no downloads:

```bash
python scripts/validate.py && cat results/summary/validation.tsv
python scripts/compare_published.py
```

---

## Reproducing the analysis

### Before you start

The GTGC release table is included at `work/tgc/TGC_data.csv` - the published file unmodified, md5 `95ae14aac26eea1240516639acff5f63`, redistributed under CC BY 4.0 (see Data sources). Steps 1 and 2 read it; nothing after step 2 does.

Two things are not in this repository and must be supplied:

1. **A Kraken2 database.** `run_kraken2.sh` expects `$HOME/db/k2_standard_08_GB_20261022`; override with `DB=/path/to/db`.
2. **About 1.1 TB of free disk** if the raw and cleaned read sets are to coexist, or about 550 GB with the release behaviour described below.

Every script derives the project root from its own location, so the repository can sit anywhere. Tool names are read from `PATH`, so activate the environment a script needs before running it (the table below says which), or override the binary - for example `RSCRIPT=/path/to/Rscript bash scripts/make_figure.sh`.

### Order

```bash
python  scripts/fetch_metadata.py        # ENA + GTGC metadata
python  scripts/select_samples.py        # apply inclusion criteria -> samples.tsv
python  scripts/verify_samples.py        # re-derive every verdict independently
bash    scripts/download.sh              # fetch FASTQ from ENA
bash    scripts/verify_md5.sh            # checksum every file
bash    scripts/run_fastqc.sh            # raw read quality reports
bash    scripts/run_fastp.sh             # adapter and quality trimming
python  scripts/fastp_summary.py         # collect every fastp report
bash    scripts/run_kraken2.sh           # taxonomic classification
python  scripts/kraken2_summary.py       # apply the two species gates
bash    scripts/run_mykrobe.sh           # genotype and resistance calls
python  scripts/mykrobe_summary.py       # tabulate and compare with GTGC
bash    scripts/run_snippy.sh            # map every sample to CT18
bash    scripts/run_snippy_core.sh       # core alignment + snippy-clean_full_aln
bash    scripts/run_gubbins.sh           # remove recombination
bash    scripts/run_iqtree.sh            # maximum-likelihood phylogeny
bash    scripts/run_fastbaps.sh          # population clustering
bash    scripts/make_microreact.sh       # rooted tree + metadata table
bash    scripts/make_figure.sh           # composite figure
python  scripts/validate.py              # recompute every check
```

Every script exits non-zero on failure. Five of them - `run_gubbins.sh`, `run_iqtree.sh`, `run_fastbaps.sh`, `make_microreact.sh` and `make_figure.sh` - tee their output to a log under `work/`; the rest append a machine-readable record of every sample to a run log there and write only errors to the terminal. The Python scripts are silent and write their tables directly.

### Tables written

| File | Contents |
|---|---|
| `samples.tsv` | every candidate record, kept or dropped, with the reason |
| `results/summary/fastp_per_sample.tsv` | 2,252 rows - reads and bases before and after, Q30, depth, adapter and poly-G trimming |
| `results/summary/fastp_by_instrument.tsv` | the same, aggregated over the 8 instrument models |
| `results/summary/resistance_by_drug.tsv` | full and minor resistance calls per antimicrobial |
| `results/summary/validation.tsv` | the eight internal checks above |
| `results/summary/published_comparison.tsv` | the 21 rows comparing this analysis with the published Bangladesh figures |
| `results/summary/genotype_clades.tsv` | per-genotype clade size, monophyly and bootstrap |
| `results/summary/fastbaps_composition.tsv` | genotype composition of each fastbaps cluster |
| `results/kraken2/kraken2_summary.csv` | per-sample species composition and gate verdict |
| `results/mykrobe/mykrobe_summary.csv` | per-sample genotype, GTGC comparison and per-drug calls |
| `results/microreact/metadata.csv` | the 2,253-row table behind the tree |

### Data handling

The raw read set is **545 GiB** across 4,504 files, and the cleaned set is comparable in size, so the two cannot coexist on the available disk. `run_fastp.sh` releases each raw pair only after the cleaned pair has passed every check - both files present and gzip-intact, JSON parseable, read survival above threshold, residual depth above threshold. A single failed check stops the run and nothing further is deleted. What the raw data looked like is preserved in the 4,504 FastQC reports and in each sample's fastp JSON. The same logic applies after mapping: each sample is reduced to the files `snippy-core` requires, plus three small files kept for reporting.

### Environment

Analyses run under four conda environments, kept separate because their dependency sets conflict. Installing Gubbins into the snippy environment silently removes snippy. Each is pinned in `envs/` and built in one command:

```bash
conda env create -f envs/bioinformatics.yml
conda env create -f envs/phylo.yml
conda env create -f envs/mykrobe.yml
conda env create -f envs/fastbaps.yml
```

The files pin the exact versions this analysis ran under, from `conda-forge` and `bioconda` only - every package in the four environments resolved from those two channels. Set `channel_priority: strict`.

| Environment | Used by | Contents |
|---|---|---|
| `bioinformatics` | steps 3 - 9, all Python scripts | fastp 1.4.0, FastQC 0.13.0, Kraken2 2.1.3, snippy 4.6.0 with snippy-core and snippy-clean_full_aln, snp-sites 2.5.1, Python 3.12 |
| `phylo` | steps 10, 11, 13, 14 | Gubbins 3.5, IQ-TREE 3.1.4, R 4.5.3 with ape 5.8.1, ggtree 4.0.5, ggplot2 4.0.5, dplyr, tidyr, patchwork, scales |
| `mykrobe` | step 7 | Mykrobe 0.13.0, panel 20240407 |
| `fastbaps` | step 12 | fastbaps 1.0.8, R 4.4.3 with ape 5.8.1 |

Reference database: Kraken2 standard, 8 GB build, 2026-10-22.

---

## References

**Data and framework**

- Carey ME, Dyson ZA, Holt KE, *et al.* Global diversity and antimicrobial resistance of typhoid fever pathogens: insights from a meta-analysis of 13,000 *Salmonella* Typhi genomes. *eLife* 2023. [10.7554/eLife.85867](https://doi.org/10.7554/eLife.85867)
- Dyson ZA, Holt KE. Five years of GenoTyphi: updates to the global *Salmonella* Typhi genotyping framework. *J Infect Dis* 2021. [10.1093/infdis/jiab414](https://doi.org/10.1093/infdis/jiab414)
- Argimón S, Aanensen DM, *et al.* A global resource for genomic predictions of antimicrobial resistance and surveillance of *Salmonella* Typhi at Pathogenwatch. *Nat Commun* 2021. [10.1038/s41467-021-23091-2](https://doi.org/10.1038/s41467-021-23091-2)
- Nsengimana I, *et al.* *Salmonella* Typhi whole genome sequencing in Rwanda shows a diverse historical population with recent introduction of haplotype H58. *PLOS Negl Trop Dis* 2023. [10.1371/journal.pntd.0011285](https://doi.org/10.1371/journal.pntd.0011285)
- Parkhill J, Dougan G, *et al.* Complete genome sequence of a multiple drug resistant *Salmonella enterica* serovar Typhi CT18. *Nature* 2001. [10.1038/35101607](https://doi.org/10.1038/35101607)

**Software**

- Andrews S. FastQC: a quality control tool for high throughput sequence data. 2010. https://www.bioinformatics.babraham.ac.uk/projects/fastqc/
- Chen S, Zhou Y, Chen Y, Gu J. fastp: an ultra-fast all-in-one FASTQ preprocessor. *Bioinformatics* 2018. [10.1093/bioinformatics/bty560](https://doi.org/10.1093/bioinformatics/bty560)
- Wood DE, Lu J, Langmead B. Improved metagenomic analysis with Kraken 2. *Genome Biol* 2019. [10.1186/s13059-019-1891-0](https://doi.org/10.1186/s13059-019-1891-0)
- Hunt M, Bradley P, *et al.* Antibiotic resistance prediction from genome sequence data with Mykrobe. *Wellcome Open Res* 2019. [10.12688/wellcomeopenres.15603.1](https://doi.org/10.12688/wellcomeopenres.15603.1)
- Seemann T. snippy: fast bacterial variant calling from NGS reads. https://github.com/tseemann/snippy
- Croucher NJ, Page AJ, Harris SR, *et al.* Rapid phylogenetic analysis of large samples of recombinant bacterial whole genome sequences using Gubbins. *Nucleic Acids Res* 2015. [10.1093/nar/gku1196](https://doi.org/10.1093/nar/gku1196)
- Wong TKF, Ly-Trong N, Ren H, *et al.* IQ-TREE 3: phylogenomic inference software using complex evolutionary models. *Mol Biol Evol* 2026. [10.1093/molbev/msag117](https://doi.org/10.1093/molbev/msag117)
- Hoang DT, Chernomor O, von Haeseler A, Minh BQ, *et al.* UFBoot2: improving the ultrafast bootstrap approximation. *Mol Biol Evol* 2018. [10.1093/molbev/msx281](https://doi.org/10.1093/molbev/msx281)
- Tonkin-Hill G, Lees JA, Bentley SD, Corander J, *et al.* Fast hierarchical Bayesian analysis of population structure. *Nucleic Acids Res* 2019. [10.1093/nar/gkz361](https://doi.org/10.1093/nar/gkz361)
- Yu G, Smith DK, Zhu H, Guan Y, Lam TT-Y. ggtree: an R package for visualization and annotation of phylogenetic trees with their covariates and other associated data. *Methods Ecol Evol* 2016. [10.1111/2041-210X.12628](https://doi.org/10.1111/2041-210X.12628)
- Paradis E, Schliep K. ape 5.0: an environment for modern phylogenetics and evolutionary analyses in R. *Bioinformatics* 2018. [10.1093/bioinformatics/bty633](https://doi.org/10.1093/bioinformatics/bty633)
- Argimón S, Abudahab K, Aanensen DM, *et al.* Microreact: visualizing and sharing data for genomic epidemiology and phylogeography. *Microb Genom* 2016. [10.1099/mgen.0.000093](https://doi.org/10.1099/mgen.0.000093)

---

## Acknowledgement

This analysis rests entirely on genomes and metadata made public by the originating laboratories and by the Global Typhoid Genomics Consortium. No new sequencing was performed.

### Data sources

| | |
|---|---|
| Sample definition and metadata | `work/tgc/TGC_data.csv` - Holt K, *Global Typhoid Genomics Consortium 2022 - Genome Assemblies*, Monash University (Figshare), v1, 2023-02-09, [10.26180/21431883.v1](https://doi.org/10.26180/21431883.v1). Licensed **CC BY 4.0** and redistributed here unmodified (md5 `95ae14aac26eea1240516639acff5f63`, 13,003 rows, 110 columns). Described in Carey et al., *eLife* 2023, [10.7554/eLife.85867](https://doi.org/10.7554/eLife.85867). |
| Sequence reads | European Nucleotide Archive, 4,504 FASTQ files for the 2,252 run accessions in `samples.tsv`. Submitted by the originating laboratories; not redistributed here. |
| Reference genome | *S*. Typhi CT18, [AL513382.1](https://www.ebi.ac.uk/ena/browser/view/AL513382.1), 4,809,037 bp. Not redistributed here. |

Three scripts read the GTGC table, all of them in steps 1 and 2: `fetch_metadata.py`, `select_samples.py` and `verify_samples.py`. Nothing after step 2 opens it. The published genotype travels onward as the `gtgc_genotype` column of `samples.tsv`, which is how `validate.py` can check the genotypes called here against the published ones without reading the release file itself. Every analytical step - QC, trimming, species check, genotyping, mapping, recombination removal, tree inference, clustering - runs without reference to it.

---

## Licence

The code in this repository - everything under `scripts/`, and this README - is released under the MIT License; see `LICENSE`.

The data are not covered by that licence and carry their own terms. `work/tgc/TGC_data.csv` is redistributed unmodified under **CC BY 4.0**, attributed in Data sources above. The sequence reads and the CT18 reference are not redistributed here; they remain under the terms of the archives that hold them. The derived tables under `results/` are computed from that CC BY 4.0 table and from public sequence data, so attribute the Global Typhoid Genomics Consortium if you reuse them.

---

### Footnote

No cluster, no cloud, no grant: one laptop, 2,252 samples and about 600 GB of storage, over the better part of a month.
The fan did most of the heavy lifting and would like that noted somewhere permanent.
It survived. So did the laptop.
