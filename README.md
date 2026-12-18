# metabuli-benchtools

Benchmarking and grading tools for metagenomic taxonomic classification and profiling.

It splits a set of assemblies into one reference set and six query sets — family/genus/species/subspecies **exclusion** tests and species/subspecies **inclusion** tests — so you can evaluate a classifier across different levels of database completeness and taxonomic resolution.

**Pipeline**

1. `split` — partition assemblies into a reference database and query sets.
2. `sample-queries` — draw a diversity-maximizing subset of the queries.
3. MGSIM — simulate reads from the query genomes.
4. `grade` / `grade-composition` — score per-read classification and profiling results.
5. `taxid-report` — utility: turn a list of taxonomy IDs into a Kraken-style report.

```mermaid
flowchart TD
    AL["assembly list"] --> SPLIT[["split"]]
    TX["taxonomy"] --> SPLIT
    A2T["acc2taxid"] --> SPLIT

    SPLIT --> DB[".database"]
    SPLIT --> QT[".query.tsv"]

    QT --> SQ[["sample-queries"]]
    SQ --> SQO["sampled .query.tsv"]

    GF["genome FASTAs"] --> B2M[["benchtools_to_mgsim.py"]]
    SQO --> B2M
    B2M --> GTAB["MGSIM genome table"]

    GTAB --> MC(["MGSIM communities"])
    MC --> TRUTH["ground-truth abundance"]
    GTAB --> MR(["MGSIM reads"])
    TRUTH --> MR
    MR --> RD["simulated reads"]

    DB --> CLF(["classifier under test"])
    RD --> CLF
    CLF --> CR["per-read classifications"]
    CLF --> PR["abundance profile"]

    CR --> GR[["grade"]]
    PR --> GC[["grade-composition"]]
    TRUTH --> GC
    SQO --> GC

    GR --> GRM["precision / sensitivity / F1"]
    GC --> GCM["L1 / Bray-Curtis / Purity / Completeness"]
```

<sub>Doubled-edge boxes are `benchtools` commands; stadium nodes are external tools (MGSIM and the classifier being benchmarked).</sub>

## Build

Requires a C++17 compiler and CMake ≥ 3.10. OpenMP is optional (multi-threads grading over multiple input files).

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
```

The binary is produced at `build/benchtools`.

---

## Split assemblies into reference and query sets

`split` builds the reference database list and the six query sets in a single run.

### Input
- `<assembly list>` — one assembly accession (GCF_/GCA_) per line.
- `<taxonomy dir>` — directory with `names.dmp`, `nodes.dmp`, `merged.dmp`.
- `<assacc2taxid>` — assembly accession → taxid mapping, `accession<TAB>taxid` per line.

### Usage
```sh
benchtools split <assembly list> <taxonomy dir> <assacc2taxid> <output prefix> [--seed N] [--skip-validation]
```

### Output
- `<output prefix>.database` — accessions to build the reference database, one per line.
- `<output prefix>.query.tsv` — the query assemblies for all six categories, with grading metadata.
- `<output prefix>.summary` — assembly/taxa counts and a per-rank exclusion/inclusion breakdown.

#### `.query.tsv` columns

| Column | Meaning |
| --- | --- |
| `Accession` | the query assembly |
| `Category` | which test this query belongs to (see below) |
| `ExpectedRank` | deepest rank a correct call can reach given the database |
| `QueryTaxID` | taxid of the query assembly |
| `SubjectTaxID` | the taxon defining the case (excluded/shared); paired rows share it |
| `SubjectRank` | rank of `SubjectTaxID` |
| `SubjectSize` | number of direct members of `SubjectTaxID` |

**Exclusion** — `familyExclusion`, `genusExclusion`, `speciesExclusion`, `subspeciesExclusion`. The query's taxon at that rank is held out of the database while its parent remains, so a correct call reaches `ExpectedRank` = order / family / genus / species respectively. Every genome of the held-out taxon is listed.

**Inclusion** — `speciesInclusionPair`, `subspeciesInclusionPair`. A pair of database genomes sharing a genus / species (`SubjectTaxID`). The query's own species is in the database, so `ExpectedRank` = species; the shared taxon is a same-genus / same-species distractor. The two members of a pair share `SubjectTaxID`.

## Sample query sets

`sample-queries` draws a subset of `<query.tsv>`, maximizing the number of distinct taxa sampled within each category.

```sh
benchtools sample-queries <query.tsv> <output prefix> --number N [--ratio f,g,s,ss,si,ssi] [--seed N]
```

- `--number` — total number of queries to sample.
- `--ratio` — six weights for family/genus/species/subspecies exclusion and species/subspecies inclusion (default all `1`). Inclusion weights count pairs.

It writes `<output prefix>.query.tsv` (the sampled rows) and `<output prefix>.summary`.

## Simulate metagenomic reads with MGSIM

[MGSIM](https://github.com/nick-youngblut/MGSIM) simulates Illumina / PacBio / Nanopore reads with platform-specific error models (ART / SimLord / NanoSim-H). A pinned fork is bundled as the `third_party/MGSIM` submodule.

### Install MGSIM
```sh
scripts/install-mgsim.sh    # inits the submodule and builds the 'mgsim' conda env
conda activate mgsim
```

### Prepare the MGSIM genome table
`benchtools_to_mgsim.py` converts a query table into an MGSIM genome table, using each assembly accession as the `Taxon` label and resolving it to a FASTA under `<genome dir>`.

- `<query.tsv>` — the query table from `split` or `sample-queries`.
- `<genome dir>` — directory of genome FASTA files.

```sh
scripts/benchtools_to_mgsim.py <query.tsv> --has-header --genome-dir <genome dir> -o <genome table>
```

### Simulate communities and reads
```sh
# Abundance profiles (writes out/comm_abund.txt)
MGSIM communities --n-comm <N> <genome table> out/comm

# Reads (uses the genome table + the abundance table)
MGSIM reads <genome table> --sr-seq-depth <depth> out/comm_abund.txt out/illumina/   # Illumina
MGSIM reads <genome table> --pb-seq-depth <depth> out/comm_abund.txt out/pacbio/     # PacBio
MGSIM reads <genome table> --np-seq-depth <depth> out/comm_abund.txt out/nanopore/   # Nanopore
```

## Grade classification and profiling results

Three graders, all scoring per rank against the ground truth. `grade` evaluates
**per-read classification** for a single result; `grade-classification` is its
grouped, multi-tool form; and `grade-composition` evaluates **abundance
(profiling)** estimates. The two grouped graders take a 3-column list
(`group` · `community` · file) and report each tool's mean ± standard deviation
across communities.

### grade — per-read classification

Scores each read's predicted taxon against an answer sheet, reporting precision /
sensitivity / F1 at each rank.

- `<classificationList>` — one classification-result path per line.
- `<mappingList>` — one `accession → taxid` answer-sheet path per line, aligned line-by-line with the classification list.
- `<taxonomy dir>` — `names.dmp`, `nodes.dmp`, `merged.dmp`.

```sh
benchtools grade <classificationList> <mappingList> <taxonomy dir> [options]
```

Key options: `--test-type` (`gtdb` [default], `cami`, `cami-long`, `cami-euk`,
`hiv`, …), `--rank`, `--read-id-col`, `--tax-id-col`, `--score-col`,
`--skip-secondary`, `--threads`, `--opal`, `--amber`.

Passing `--rank` also writes, per classification file and per requested rank,
hierarchical reports — `<classificationFile>.<rank>.tp_report.tsv`,
`.fp_report.tsv`, `.fp_by_truth_report.tsv`, and `.fn_report.tsv` — in the same
indented-tree layout as Metabuli's `classify` `_report.tsv`:

```
#clade_proportion  clade_count  taxon_count  avg_score  rank  taxID  name
```

Per-taxon read counts (and scores) are rolled up the taxonomy and emitted
depth-first from the root, with the name indented by depth and siblings ordered
by descending clade count. TP and FP (`fp_report.tsv`) are keyed by the
**predicted** taxon at the rank (which taxa collect true / false positives);
`fp_by_truth_report.tsv` keys the *same* FP reads by their **true** taxon (which
taxa are being mislabelled); FN is keyed by the **true** taxon (which taxa get
missed).

`avg_score` is the mean over the clade of the column chosen by `--score-col`.
That flag **defaults to column 0**, which in a Metabuli result is the
`is_classified` flag — always `1` for classified reads, so TP/FP `avg_score`
comes out `1` everywhere until you point `--score-col` at the real score column
(e.g. `--score-col 4` for the DNA score). FN reads are often unclassified, so
their scores may be 0.

A fourth report, `<classificationFile>.<rank>.difficulty_report.tsv`, attributes
**every error (FP + FN) to the read's true taxon** — i.e. which taxa are hard to
classify. Same indented-tree layout, keyed entirely by the true taxon:

```
#error_rate  total  TP  FP  FN  rank  taxID  name
```

`total` = TP + FP + FN reads truly belonging to that clade, `error_rate` =
(FP + FN) / total. Siblings are ordered by descending difficulty (error rate,
then size), so the hardest lineages surface first; taxa with fewer than 10 reads
are demoted so a 2-read, 100%-error taxon does not top the list.

For read-level inspection, `--print-cols i,j,k` writes, per rank, the reads in
each category to `<classificationFile>.<rank>.tp` / `.fp` / `.fn`, each line
holding those (0-based) columns copied from the classification result. Adding
`--print-correct-taxid` appends two more columns to every such line — the read's
true taxid and the true taxid at the graded rank — so an FP line shows both what
the read was called and what it should have been. `--print-correct-taxid` also
works on its own (without `--print-cols`), writing just those two columns.

#### `--opal` / `--amber` — CAMI-style evaluation

These flags re-implement the metrics of the CAMI benchmarking tools
[OPAL](https://github.com/CAMI-challenge/OPAL) (taxonomic profiling) and
[AMBER](https://github.com/CAMI-challenge/AMBER) (taxonomic binning) directly on
`grade`'s per-read predictions, over the canonical ranks superkingdom → species.
Both match the reference Python implementations numerically.

`--opal` converts the reads into CAMI-style relative-abundance profiles —
abundance = fraction of **all graded reads** (the unclassified fraction is *not*
renormalized away; see the `sum_abundances` column) — and writes
`<classificationFile>.opal.tsv` with, per rank: presence/absence TP/FP/FN,
purity, completeness, F1, Jaccard; L1 norm error (0–2) and Bray-Curtis (0–1) on
the abundances; Shannon diversity/equitability of the predicted and true
profiles; and the rank-independent weighted/unweighted **UniFrac (CAMI)**
(EMDUnifrac over the joint taxonomy, unit branch length per rank, 0–16; repeated
on every row).

`--amber` treats each taxon at each rank as a bin (AMBER's *taxonomic binning*,
`seq` flavor — each read is one sequence; no base-pair lengths exist here). At
each rank only reads whose **true** taxon exists at that rank are evaluated,
mirroring AMBER's join against the per-rank gold standard. It writes
`<classificationFile>.amber.tsv` with, per rank: percentage of assigned reads,
accuracy, average purity/completeness over bins (± SEM), sample-weighted purity/
completeness, both F1 flavors, misclassification rate, Rand index, adjusted Rand
index, and UniFrac; plus `<classificationFile>.amber_bins.tsv` with per-bin
(per-taxon) purity/completeness and TP / bin-size / true-size read counts.

### grade-per-taxon — per-true-taxon precision / recall

Evaluates **one** classification result against a per-read answer sheet,
reporting precision and recall separately for every **true** taxon at the
requested rank(s).

```sh
benchtools grade-per-taxon <classification.tsv> <mapping> <taxonomy dir> \
    --rank species,genus [--test-type ...] [--read-id-col N] [--tax-id-col N]
```

At each rank (`--rank`, default `species`), every read is resolved to its true
and predicted taxon at that rank. The output,
`<classification.tsv>.<rank>.per_taxon.tsv`, has one row per taxon:

```
rank  taxID  name  is_truth  truth_reads  TP  FN_misassigned  FN_unassigned
predicted_reads  FP_inflow  precision  recall  top3_fp_inflow_src  top3_fn_misassigned_dst
```

- `recall` = TP / `truth_reads`; the FN side is split into reads sent to
  *another* taxon at the rank (`FN_misassigned`) and reads with no prediction at
  the rank (`FN_unassigned` — unclassified or classified above the rank).
- `precision` = TP / `predicted_reads`, where `predicted_reads` counts every
  read assigned *to* that taxon and `FP_inflow` = `predicted_reads` − TP is how
  many of them really belong elsewhere.
- Taxa that are **not** in the ground truth but still received reads appear as
  `is_truth = N` rows, so you can see exactly where misclassified reads leaked
  to (their `recall` is `na`).
- `top3_fp_inflow_src` names the three true taxa contributing the most reads to
  the taxon's FP inflow, and `top3_fn_misassigned_dst` the three taxa its own
  misassigned reads most often went to — both as `name(taxid)=reads` joined by
  `;` (`-` if none).
- The `TP`, `FN_misassigned`, `FN_unassigned`, and `FP_inflow` cells are written
  as `count(avg_score)` — the mean `--score-col` value of the reads in that
  category (the parenthesis is omitted when the count is 0). As with `grade`,
  `--score-col` defaults to column 0, which in a Metabuli result is the
  `is_classified` flag; point it at the real score column (e.g. `--score-col 4`)
  for meaningful averages.

Rows list truth taxa first (by `truth_reads`), then non-truth taxa (by inflow).
Reads whose true taxon has no ancestor at the rank are skipped entirely. The
stdout summary prints, per rank, the graded-read count, macro-averaged
precision/recall over true taxa, and the total leak into non-truth taxa.

### grade-classification — grouped per-read classification

The multi-tool version of `grade`: grades many tools × communities in one run and
reports each tool's mean ± standard deviation across communities.

- `<classificationList>` — 3-column TSV: `group` (tool) · `community` · classification-result path.
- `<mapping>` — one shared answer sheet (`accession<TAB>taxid`), used for every file.
- `<taxonomy dir>` — `names.dmp`, `nodes.dmp`, `merged.dmp`.

```sh
benchtools grade-classification <classificationList> <mapping> <taxonomy dir> [--test-type gtdb] [--rank ...] [--read-id-col N] [--tax-id-col N] [--skip-secondary]
```

Output — one row per `(group, rank)`:

```
Group  Rank  N  Precision_mean Precision_sd  Sensitivity_mean Sensitivity_sd  F1_mean F1_sd
```

### grade-composition — abundance / profiling

Compares each tool's estimated profile to the MGSIM ground-truth abundance, then
summarizes each tool across communities as the mean ± standard deviation of
**L1**, **Bray–Curtis**, **Purity** (precision), and **Completeness** (recall) at
each rank.

Scoring is *ExpectedRank-aware*: from each query genome's `ExpectedRank` in
`.query.tsv`, a held-out (exclusion) genome is scored only as deep as it is
reportable — credited at the genus/family/… where a perfect classifier places its
reads, never penalized for an unreachable species.

- `<profileList>` — 5-column TSV: `group` (tool) · `community` · report path · `taxidCol` · `countCol`. `taxidCol`/`countCol` are **1-based** column indices into that report, so each tool can use its own layout. The `community` keys into the truth's `Community` column, so one run covers many tools × communities.
- `<truthAbundance>` — MGSIM `communities` output: `*_abund.txt` (cell fraction) or `*_wAbund.txt` (sequence fraction); use the one matching what the profiler reports.
- `<queryTsv>` — the `split` / `sample-queries` `.query.tsv` (supplies each genome's taxid and `ExpectedRank`).
- `<taxonomy dir>` — `names.dmp`, `nodes.dmp`, `merged.dmp`.

`countCol` must be the **per-taxon** read count (rolled up the tree here), not a
cumulative clade count. For a Metabuli report
(`#clade_proportion  clade_count  taxon_count  avg_score  rank  taxID  name`) use
`taxidCol = 6` and `countCol = 3` (`taxon_count`).

```sh
benchtools grade-composition <profileList> <truthAbundance> <queryTsv> <taxonomy dir> [--rank species,genus] [--min-abundance F]
```

Output — one row per `(group, rank)`:

```
Group  Rank  N  L1_mean L1_sd  BrayCurtis_mean BrayCurtis_sd  Purity_mean Purity_sd  Completeness_mean Completeness_sd
```

`--min-abundance` is the estimated fraction above which a taxon counts as detected
(for purity / completeness).

## taxid-report — Kraken-style report from a taxid list

Turns a plain list of NCBI taxonomy IDs into a Kraken/Metabuli-style hierarchical
report. Each input line counts as one read at its taxon; counts are rolled up the
taxonomy and printed as an indented tree — useful e.g. to summarize a ground-truth
label set or any column of taxids as a `classify`-style report.

- `<taxidList>` — one taxid per line (the first whitespace-delimited token of each
  line is used, so a `cut`-free column works too; blank lines and `#` lines are
  skipped; `0` counts as **unclassified**; ids absent from the taxonomy are
  skipped with a warning; merged/old ids are resolved to their current taxon).
- `<taxonomy dir>` — `names.dmp`, `nodes.dmp`, `merged.dmp`.
- `[outReport]` — output path; writes to **stdout** if omitted (taxonomy-loading
  messages are sent to stderr, so a redirected report stays clean).

```sh
benchtools taxid-report <taxidList> <taxonomy dir> [outReport]
```

Output — one indented row per taxon, siblings ordered by descending clade count:

```
#clade_proportion  clade_count  taxon_count  rank  taxID  name
```

`clade_count` is the reads in the clade rooted at the taxon, `taxon_count` the
reads assigned directly to it, and `clade_proportion` = 100 × clade_count / total
(total includes unclassified).
