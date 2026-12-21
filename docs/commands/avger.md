# avger

`phu avger` predicts proteins from trusted viral contigs and annotates them
against Pfam, KOfam, PHROG and dbCAN, then applies the provisional AVG
candidate and curation workflow. It writes deterministic TSV tables for all
genes, candidates, predictions, and supporting evidence.

This is the supported annotation/evidence workflow. The repository also
contains the implementation modules used internally by this command; they are
not exposed as separate subcommands.

## Synopsis

```bash
phu avger -i contigs.fa -o phu-avger
```

### Options

`phu avger --help` groups the options into **Input**, **Output**, **Runtime**,
**Prediction**, **Scoring** and **Context** panels:

```text
                                                                                
 Usage: phu avger [OPTIONS]                                                     
                                                                                
 Predict and curate putative auxiliary viral genes.                             
                                                                                
╭─ Options ────────────────────────────────────────────────────────────────────╮
│ --help  -h        Show this message and exit.                                │
╰──────────────────────────────────────────────────────────────────────────────╯
╭─ Input ──────────────────────────────────────────────────────────────────────╮
│ *  --input-contigs  -i      <path>  Trusted viral contigs FASTA [required]   │
╰──────────────────────────────────────────────────────────────────────────────╯
╭─ Output ─────────────────────────────────────────────────────────────────────╮
│ --output-folder  -o                    <path>  Output directory              │
│                                                [default: phu-avger]          │
│ --keep-hits          --no-keep-hits            Keep intermediate annotation  │
│                                                hits                          │
│                                                [default: no-keep-hits]       │
╰──────────────────────────────────────────────────────────────────────────────╯
╭─ Runtime ────────────────────────────────────────────────────────────────────╮
│ --threads  -t      <int range> [x>=1]  Threads for prediction and annotation │
│                                        [default: 1]                          │
│ --quiet                                Suppress routine progress output.     │
│ --verbose                              Show additional progress details.     │
╰──────────────────────────────────────────────────────────────────────────────╯
╭─ Prediction ─────────────────────────────────────────────────────────────────╮
│ --mode                -m      <str>               pyrodigal mode:            │
│                                                   meta|single                │
│                                                   [default: meta]            │
│ --min-gene-len                <int range> [x>=1]  Minimum gene length for    │
│                                                   pyrodigal (nt)             │
│                                                   [default: 90]              │
│ --min-protein-len-aa          <int range> [x>=1]  Minimum translated protein │
│                                                   length to keep (aa)        │
│                                                   [default: 30]              │
│ --ttable              -T      <int range> [x>=1]  NCBI translation table;    │
│                                                   default uses each contig's │
│                                                   predicted table            │
╰──────────────────────────────────────────────────────────────────────────────╯
╭─ Scoring ────────────────────────────────────────────────────────────────────╮
│ --min-amg-weight                     <float range>       Minimum AMG         │
│                                      [0.0<=x<=1.0]       evidence weight     │
│                                                          [default: 0.6]      │
│ --filter-mode                        <str>               Candidate filter    │
│                                                          mode:               │
│                                                          standard|strict|no… │
│                                                          [default: standard] │
│ --scaffold-avl-cut…                  <float range>       Minimum scaffold    │
│                                      [x>=0.0]            AVL score           │
│                                                          (exclusive)         │
│                                                          [default: 3.0]      │
│ --gene-vl-cutoff                     <float range>       Maximum gene        │
│                                      [x>=0.0]            VL-score            │
│                                                          (exclusive)         │
│                                                          [default: 3.0]      │
│ --gene-v-cutoff                      <float range>       Maximum gene        │
│                                      [x>=0.0]            V-score (exclusive) │
│                                                          [default: 10.0]     │
│ --scoring-evalue                     <float range>       E-value cutoff for  │
│                                      [x>=0.0]            scoring searches    │
│                                                          [default: 1e-05]    │
│ --phrog                --no-phrog                        Search PHROG as a   │
│                                                          third database,     │
│                                                          beside Pfam and     │
│                                                          KOfam               │
│                                                          [default: phrog]    │
│ --min-coverage                       <float range>       Fraction of model   │
│                                      [0.0<=x<=1.0]       and protein a       │
│                                                          strict hit must     │
│                                                          align, every        │
│                                                          database (0 turns   │
│                                                          it off)             │
│                                                          [default: 0.4]      │
╰──────────────────────────────────────────────────────────────────────────────╯
╭─ Context ────────────────────────────────────────────────────────────────────╮
│ --context-flank                    <int range> [x>=1]  Genes taken on each   │
│                                                        side of an anchor     │
│                                                        for its neighbourhood │
│                                                        [default: 5]          │
╰──────────────────────────────────────────────────────────────────────────────╯
```

The exact spacing and formatting may vary slightly with the Typer/Rich version
installed locally.

The command requires prepared Pfam, KOfam, dbCAN, AVG and, unless disabled,
PHROG reference databases.
It reuses the shared prediction cache. Strict KOfam hits use half the thresholds
and score types from `ko_list`; strict Pfam hits use half both model GA cutoffs;
PHROG hits need a bit
score of at least 60. On top of its own thresholds, every strict hit, in
every database, must align over at least 40% of both the model and the
protein (`--min-coverage`; `0` turns it off). Candidate scoring uses
the AVG reference database's V-score and VL-score tables.
The relaxed scoring search is unchanged. Halving Pfam GA is an experimental
phu policy, not CheckAMG's Pfam criterion.

## dbCAN CAZyme evidence

`avger` searches the canonical dbCAN CAZyme models by default. A hit must have
an independent E-value below `1e-15` for its best-scoring included domain
and model coverage greater than 35%, as in `screen`. The strict
`--min-coverage` rule also applies to both model and protein coverage
(default 40%); coverage combines reported domains without double-counting
overlaps. `--scoring-evalue` does not control this dbCAN search.

All passing families on a protein are retained. Their normalized identifiers
are matched **exactly** to the dbCAN entries in the CheckAMG positive AMG and
class-filter tables; a subfamily such as `GH5_2` does not inherit `GH5`
evidence. Matching positive evidence can support a candidate's AMG class, and
matching filters can block it under the selected filter mode. Consequently,
classifications can change compared with versions without dbCAN evidence.

dbCAN does not supply V/VL scores in the bundled reference: it does not
contribute to contig AVL or change the existing Pfam/KOfam/PHROG candidate
rule. A strict positive dbCAN hit can support GCF rescue. The CAZyme hit and family-level function
alone do not establish that the gene is an auxiliary viral gene.

## PHROG

PHROG (Terzian et al., 2021) groups the proteins of prokaryotic viruses into
families. Many phage proteins have no Pfam or KOfam match, so PHROG gives
`avger` evidence for genes the other two databases leave blank. It is searched
by default; `--no-phrog` skips its search.

PHROG takes part in every step, the same way Pfam and KOfam do:

- **Scoring.** The best PHROG hit of each protein at E-value `1e-5` supplies
    its V-score and VL-score, and the contig's PHROG AVL is their average.
- **Candidates.** The original candidate rule can hold in any of the three
    databases; GCF context can also admit a strict reference-supported gene.
- **Annotation.** PHROG has no curated per-model cutoffs. A PHROG annotation
    is reported, and used for classification, when the hit scores at least 60
    bits (CheckAMG's cutoff) and passes the coverage rule, which applies to
    every database (see Outputs).
- **Classification.** The reference tables list PHROGs that support the
    physiology (`putative_apg`) and regulatory (`putative_areg`) classes. They
    list none for `putative_amg`, so PHROG alone never makes an AMG call.
- **Filters.** The filter lists name PHROGs of core viral functions, such as
    integrases and major head proteins. A strict PHROG hit to one of them
    blocks the class, exactly as a Pfam or KOfam filter match does. A gene that
    Pfam or KOfam would classify can therefore be filtered because its PHROG
    hit says it is a structural or replication protein.

The PHROG models are HMMER models built for the phu database bundle from the
official PHROG alignments (see [Databases and Provenance](../databases.md)).
The `phrog_model_coverage` and `phrog_protein_coverage` columns are the
fractions of the model and of the protein that the hit's domains cover.

**Coverage rule.** Every strict hit, whatever its database, must align over
at least 40% of both the model and the protein (`--min-coverage`; `0` turns
it off). Coverage is computed as CheckAMG computes it: every reported domain
of the hit counts, and overlapping domains are counted once. The relaxed
scoring track never uses coverage.
To restore the previous phu behavior, use `--min-coverage 0.5`.

## Scientific interpretation

### What AVG means

AVG means **auxiliary viral gene**: a viral gene that is auxiliary to core viral
functions. The broader AVG category includes genes that may increase viral
fitness by maintaining or manipulating host functions during infection. In
this project, the proposed classes are:

- **AMG (auxiliary metabolic gene):** associated with maintaining or
    manipulating host metabolism during infection.
- **APG (auxiliary physiology gene):** associated with a host physiology-related
    function.
- **AReG (auxiliary regulatory gene):** associated with regulating host gene
    expression or other cellular regulatory processes.

These classes are written as `putative_amg`, `putative_apg`, and
`putative_areg` in the output tables. They are proposed functional classes,
not confirmed biological categories. Candidate effects may be small or large
and condition-dependent, and a class assignment requires evidence beyond
function prediction.

This terminology follows Martin et al. (2025). The `avger` workflow uses
viral-context evidence, profile annotations, V/VL scores, AVL, and curated
reference records to prioritize AVG candidates. An AVG is not synonymous with
an AMG: AMGs are one functional subset, while the broader AVG framework also
includes non-metabolic effects on bacterial-host fitness. These computational
signals do not by themselves demonstrate a fitness effect in a bacterial host.

This interpretation is consistent with the broader view that virus-host
relationships involve both host-range effects and molecular interactions
between viral and host proteins. Iuchi et al. provide a review of those
bioinformatics approaches, including their limitations and dataset biases;
they do not define this project's AVG classes or score cutoffs. Therefore,
`avger` results are computational evidence for prioritization and require
biological validation.

### Literature context and provenance

The workflow combines established tools and databases with a project-specific
decision layer:

- **Gene prediction:** Prodigal and its Python interface, Pyrodigal, provide
    the coding-sequence prediction step. Unless explicitly provided, the
    translation table is selected by each contig's pyrodigal-gv model. The
    selected `--mode`, `--ttable`, and length filters affect which proteins enter
    downstream annotation.
- **Profile annotation:** HMMER, accessed through PyHMMER, supplies profile-HMM
    searches. Half Pfam model cutoffs, half KOfam's KO-specific thresholds and fixed PHROG
    score and coverage cutoffs are used as annotation criteria; a passing profile match is not, by itself, evidence of
    an AVG.
- **Viral-family evidence:** V-Score-Search motivates the use of family-level
    V and VL scores and genome/scaffold averages. Its AV/AVL thresholds are
    designed for viral-sequence identification and must not be repurposed as
    universal protein-level AVG probabilities.
- **Input quality:** CheckV-style completeness and quality assessment belong
    to the upstream viral-sequence assessment. `avger` expects trusted viral
    contigs and does not replace that assessment.
- **AVG decision layer:** the database-specific AVL calculation, strict
    candidate predicate, AMG weights, class filters, and final statuses are the
    provisional rules implemented by this project. They should be reported with
    their parameters and reference-database manifest, rather than presented as
    conclusions established by the cited tool papers.

### AMG weight

The `amg_weight` is a confidence or support value supplied by the positive AMG
reference table; it is not a V-score, VL-score, or probability that a gene is
an AVG. For each candidate, `avger` considers the matching positive AMG records
and uses their maximum available weight. By default, an AMG record must have a
weight of at least `0.6`, configured with `--min-amg-weight`, to support the
`putative_amg` class. APG and AReG evidence is not filtered by this AMG weight.

If AMG evidence is present but all of its weights are below the threshold, the
candidate receives the `below_amg_weight` status unless another supported class
survives. The weight threshold is a project/reference-database curation rule,
not a universal biological cutoff.

### Class filters

The `--filter-mode` option controls class-specific negative evidence from the
reference database:

| Mode | Behavior |
| --- | --- |
| `standard` | Enforces only `filter_essential`; other matches are warnings. |
| `strict` | Enforces all configured filter categories. |
| `none` | Records filter evidence but does not remove a class. |

This separation follows the broader virus-host interaction literature: sequence
or protein-level computational signals can prioritize hypotheses, but they do
not demonstrate a host benefit or a physical virus-host interaction without
experimental or ecological validation (Iuchi et al., 2023).

`avger` separates three kinds of evidence:

1. **Annotation evidence:** a predicted protein has a Pfam, KOfam, PHROG or
    dbCAN profile match passing its database-specific criteria.
2. **Viral-family evidence:** the matched protein family has a V-score in the
    V-Score-Search table. Higher V-scores indicate stronger virus association
    for the family; they are not proof that every individual protein is viral.
3. **AVG interpretation:** the protein is an auxiliary viral gene candidate
    only when its annotation is evaluated in viral sequence context and a
    curated internal rule supports that interpretation. A metabolic or
    host-like function alone is not sufficient evidence of an AVG.

The V-Score-Search workflow recommends predicting ORFs with `pyrodigal-gv`,
searching Pfam and KEGG/KOfam profiles at maximum E-value `1e-5`, and using
genome-level average V-scores (AV-scores) and average Vᴸ-scores (AVᴸ-scores)
with fragment-size-specific cutoffs for **viral sequence identification**.
It also recommends filtering candidate viral sequences using CheckV
completeness. These are viral-classification criteria, not AVG-classification
criteria. `avger` does not silently apply them to individual proteins; the
input contigs should therefore already have a documented viral-sequence
assessment.

Thus, an original candidate (`rule_avg_candidate` is `true`) or a GCF-rescued
candidate is an **AVG candidate record**, not a confirmed AVG call. A named
classification requires an internal AVG rule that combines the relevant
functional evidence, V-score support where appropriate, and the already-
established viral context.
Passing a viral AV/AVᴸ cutoff does not by itself make a gene an AVG.

### Evidence levels

| Output situation | Scientific meaning |
| --- | --- |
| Row in `avg-predictions.tsv` | Candidate received a final curated AVG class |
| Row in `detailed/filtered-candidates.tsv` | Original or GCF-rescued candidate received no final class or classes conflicted |
| Row in `detailed/gene-annotations.tsv` | Predicted gene, including strict annotation fields and any scoring evidence |

V-scores should not be treated as universal protein-level probability cutoffs.
Their interpretation depends on the database family and the V-Score-Search
methodology. See the [V-Score-Search documentation](https://github.com/AnantharamanLab/V-Score-Search)
and Zhou et al., *V-Score-Search* (preprint,
[doi:10.1101/2024.10.24.619987](https://doi.org/10.1101/2024.10.24.619987)).

### Threshold boundary

The published Table 1 AV-score and AVᴸ-score cutoffs belong to the upstream
viral-sequence classification step (Phase 4). They answer:

> Is this genome or fragment sufficiently virus-like?

AVG classification is a separate downstream step (Phase 5). It answers:

> Given a viral sequence, does this particular gene have evidence consistent
> with an auxiliary viral function?

Therefore, the Table 1 values must not be used as per-protein AVG thresholds.

## AVG candidate criteria

For each contig and database independently, `avger` uses the relaxed-track
best significant hits and calculates:

$$
AVL_{db} = \frac{\sum VL\text{-scores of proteins with significant best hits in } db}
{\text{number of proteins with significant best hits in } db}
$$

The denominator is the number of scored significant hits in that database, not
the total number of predicted proteins. Evidence from one database is never
combined with the contig score of another.

A database-specific candidate requires all three strict inequalities:

- gene Vᴸ-score `< 3`;
- gene V-score `< 10`;
- same-database contig AVL-score `> 3`.

`rule_pfam_candidate`, `rule_kofam_candidate` and `rule_phrog_candidate` are
evaluated independently. The combined `rule_avg_candidate` is true when any
database-specific candidate is true. The cutoffs are configurable with `--scaffold-avl-cutoff`,
`--gene-vl-cutoff`, and `--gene-v-cutoff`; their defaults are `3`, `3`, and
`10`. Boundary values are excluded.

```mermaid
flowchart TD
    A[Trusted viral contigs] --> B[Predict proteins]
    B --> C[Annotate against Pfam, KOfam, PHROG and dbCAN]
    C --> D[Relaxed and strict annotation tracks]
    D --> E[Average relaxed VL-scores per contig and database]
    E --> F{AVL > cutoff and gene VL < cutoff and gene V < cutoff?}
    F -->|No| G[Not an original candidate]
    F -->|Yes| H[rule_avg_candidate]
    H --> I[Match positive AVG reference evidence]
    G --> R{Strict positive evidence and passing GCF?}
    R -->|Yes| I
    R -->|No| O
    I --> J[Apply AMG weight threshold]
    J --> K[Apply standard, strict, or no class filters]
    K --> L{Final named class?}
    L -->|No| M[Candidate without final classification]
    L -->|Yes| N[avg-predictions.tsv]
    G --> O[detailed/gene-annotations.tsv]
    M --> O
    O --> P[detailed/avg-evidence.tsv]
    O --> Q[Metadata: .phu/run.json]
```

The Pfam, KOfam and PHROG scoring branches represented by this flow are independent;
their AVL values are never mixed. AVL is therefore an active candidate-selection
criterion, not merely a reported summary value. dbCAN contributes strict
functional and filter evidence, not AVL scores.

## Neighbourhood context

`avger` builds windows for all original candidates
and all genes with a strict positive reference hit. For each anchor it takes
a window of the gene and
up to `--context-flank` genes on each side (default `5`; fewer at a contig
end) and:

- summarises the flanking genes per side and database: how many genes, how
  many have a V/VL-score, their highest V-score and mean VL-score
  (`detailed/context-flanks.tsv`). A flank of viral-like genes supports a
  prophage or phage origin of the candidate's neighbourhood; a flank without
  scored genes says nothing either way.
- groups all windows into gene cluster families (GCFs) with
  [IGUA](https://github.com/zellerlab/IGUA) (Larralde *et al.*), which
  deduplicates and clusters the windows by nucleotide identity and then
  groups them by shared protein content, with MMseqs2. Windows in one family
  share most of their genes, so a function predicted in one family across many
  contigs or genera sits in a recurring neighbourhood rather than being a
  single observation. A family says nothing about gene order: windows with the
  same genes in a different order can share one, so conserved synteny needs a
  separate check, for example by aligning the windows in
  `context-windows.gbk`.

For each window and each scoring database, mean VL includes the anchor and
all scored genes in its window; missing scores are excluded. The family mean
is the equally weighted mean of scored window means for that database. A
family passes if any of its Pfam, KOfam or PHROG means is at least 3. Fully
unscored families fail. Overlapping windows are not independent observations.
An original noncandidate with its own strict positive-reference hit is admitted
when its family passes; the existing AMG-weight and class filters still apply.
This adds to the original candidate rule, but the independently changed strict
thresholds and dbCAN evidence can change or filter prior classifications.
`gcf_rescued` marks this admission, while `rule_avg_candidate` and
`candidate_databases` retain their original meaning. For rescued genes without
a candidate database, the prediction's candidate score fields are empty.

The family of each candidate is added to `avg-predictions.tsv` and
`filtered-candidates.tsv` (`context_gcf`, and for predictions the family's
size in windows and contigs). Window and family means, counts, and pass status
are recorded in `context-neighborhoods.tsv`.

AVGer stages its output before publishing it. When rerunning into an existing
output folder, the previous completion manifest is removed before work starts.
Treat the output as complete only when `.phu/run.json` exists and reports
`completion_state: completed`; a failed rerun can leave older result files behind.

Context and rescue are required in both the CLI and Python API. The previous
`--no-context` and `--context` switches and the Python `context` option have
been removed. If context computation or export fails, the command fails
instead of producing unauditable rescue calls.
Windows stop at contig ends, including circular contigs. This is not CheckAMG's
coding-base window or classifier. A reference accession absent from the pinned profiles cannot be recovered via
that profile without a database update.

## Outputs

Start with `output-info.txt`: it is written by every run and holds the run's
counts, what each file is, and a data dictionary for every column of
`avg-predictions.tsv`.

At the top level:

- `avg-predictions.tsv`: **the main result.** One row per predicted auxiliary
    viral gene, with its class, the function and reference entries that
    support it, the rule values that made it a candidate, the best strict
    Pfam/KOfam/PHROG hits and all passing dbCAN family IDs.
- `contig-summary.tsv`: one row per contig, with gene counts, the AVL of each
    database, and candidate and prediction counts by class.
- `avg-proteins.faa`: amino-acid sequences of the predicted genes; each
    header carries the class and function.
- `output-info.txt`: counts, file notes and the data dictionary.

Under `detailed/`:

- `gene-annotations.tsv`: one row per predicted gene, including annotation,
    V/VL scoring, AVL, candidate, curation, and classification fields. Each
    database has its own group of columns (`pfam_*`, `kofam_*`, `phrog_*`);
    the `phrog_*` columns are always present and are empty when PHROG was not
    searched. `dbcan_ids` lists all passing dbCAN families. Empty scoring fields mean that no matching AVG reference record
    was available; they can prevent a gene from becoming a candidate.
- `filtered-candidates.tsv`: candidates that did not become predictions, one
    row per gene, with the status and reason (no supported class, below the
    AMG weight, filtered, or a class conflict).
- `avg-evidence.tsv`: audit records from relaxed/strict hits and reference matches,
    including dbCAN hit E-values and coverage; dbCAN V/VL fields are empty.
- `hmm-hits-relaxed.tsv.gz` and `hmm-hits-strict.tsv.gz`: all annotation hits when
    `--keep-hits` is supplied.
- `context-neighborhoods.tsv`: one row per anchor with its window (id,
    coordinates, genes on each side) and gene cluster family (id, windows,
    contigs and predictions in it).
- `context-flanks.tsv`: per anchor, side and database, the flanking genes,
    scored genes, highest V-score and mean VL-score.
- `context-windows.gbk`: the windows as GenBank records (the window id is the
    LOCUS name; each CDS carries the phu gene id as `/locus_tag`), e.g. for
    gene-arrangement plots.

And `.phu/run.json`: automatically generated provenance metadata containing
parameters, database manifests, cache information, schema version, output
counts, and timestamps. It is not needed to read the TSV results, but should
be retained when runs need to be reproduced, compared, or audited.

The Pfam, KOfam, PHROG, dbCAN and AVG databases install automatically on the first run (see
[Databases and Provenance](../databases.md)):

```bash
phu avger -i contigs.fa -o phu-avger
```

The AVG reference database supplies the V-score/VL-score tables, positive
evidence, and class filters used by the run.

The prediction cache is shared with `screen` and `jack`. Its key includes the
input contigs and prediction settings (`--mode`, `--ttable`, and the relevant
length filters), but not annotation settings. A successful run prints whether
the prediction cache was hit and the paths to the generated output files.

## Classifications

Classifications use the versioned rules in the prepared AVG reference database.
The final status is `classified`, `not_candidate`, `filtered`,
`below_amg_weight`, `class_conflict`, or `unclassified_candidate`. The selected
class is written to `avg_class`; the evidence and manifest preserve the inputs
and provenance.

When no named class survives the weight and filter steps, the result is
`unclassified_candidate`; it must not be interpreted as a confirmed AVG.

## Scientific basis and attribution

`phu avger` applies the V-score, VL-score, and scaffold AVL-score framework
introduced by Zhou et al. to identify candidate auxiliary viral genes. These
scores describe protein-family and viral-context evidence; the database-specific
candidate predicates are adapted from that framework and remain candidate rules,
not experimental validation.

Functional classification and post-candidate curation use versioned reference
tables developed by CheckAMG and the Anantharaman Lab, including AMG, APG, and
AReG positive lists, precomputed `AMG_weight` values, and class-specific
filters. `AMG_weight` is reference-level metadata, not a probability calculated
from the query sequence. `phu` normalizes and indexes selected upstream records
for local use; it does not create or reproduce the complete CheckAMG workflow.

Interpretation and reporting follow the cautionary principles outlined by Martin
et al. Results are therefore reported as putative, annotation-supported or
reference-supported predictions. A classified result means exactly one putative
class remains after configured reference-based curation; it does not mean
experimentally validated. Sequence detection, annotation, viral context,
expression, biochemical activity, host effects, and viral fitness are distinct
claims. Functional annotation or a filter match does not establish biological
activity, altered metabolic flux, or physiological effect, and absence from a
positive list does not disprove auxiliary function. Stronger evidence could
include viral genomic context, phylogeny, infection-time expression, biochemical
characterization, or infection experiments.

Together, Zhou et al. provide candidate detection, CheckAMG provides curated
functional evidence, and Martin et al. provide interpretive caution. `phu`
provides the lightweight, traceable integration and reporting layer.

### How to cite this analysis

Please cite Zhou K. et al., *V- and VL-scores unveil viral signatures and origins
of protein families*, *Nature Communications* (2026), DOI
[10.1038/s41467-026-72028-0](https://doi.org/10.1038/s41467-026-72028-0), the
 CheckAMG v1.1.1 data release recorded in `.phu/run.json`
and the [Anantharaman Lab repository](https://github.com/AnantharamanLab/CheckAMG),
Martin et al. (2025), and `phu` itself. Cite Pfam, KOfamKOALA, PyHMMER, and
pyrodigal-gv as applicable. The CheckAMG release currently supplies software
and data attribution rather than an official peer-reviewed paper citation.

## References

1. Zhou K. et al. *V- and VL-scores unveil viral signatures and origins of
    protein families*. *Nature Communications* (2026). DOI:
    [10.1038/s41467-026-72028-0](https://doi.org/10.1038/s41467-026-72028-0).
2. Nayfach et al. (2021). CheckV assesses the quality and completeness of
    metagenome-assembled viral genomes. *Nature Biotechnology*, 39, 578-585.
    DOI: [10.1038/s41587-020-00774-7](https://doi.org/10.1038/s41587-020-00774-7).
3. Hyatt et al. (2010). Prodigal: prokaryotic gene recognition and translation
    initiation site identification. *BMC Bioinformatics*, 11, 119. DOI:
    [10.1186/1471-2105-11-119](https://doi.org/10.1186/1471-2105-11-119).
4. Larralde (2022). Pyrodigal: Python bindings and interface to Prodigal, an
    efficient method for gene prediction in prokaryotes. *Journal of Open Source
    Software*, 7(72), 4296. DOI:
    [10.21105/joss.04296](https://doi.org/10.21105/joss.04296).
5. Mistry et al. (2021). Pfam: The protein families database in 2021. *Nucleic
    Acids Research*. DOI: [10.1093/nar/gkaa913](https://doi.org/10.1093/nar/gkaa913).
6. Aramaki et al. (2019). KofamKOALA: KEGG ortholog assignment based on profile
    HMM and adaptive score threshold. *Bioinformatics*. DOI:
    [10.1093/bioinformatics/btz859](https://doi.org/10.1093/bioinformatics/btz859).
7. Eddy (2011). Accelerated Profile HMM Searches. *PLoS Computational Biology*,
    7(10), e1002195. DOI:
    [10.1371/journal.pcbi.1002195](https://doi.org/10.1371/journal.pcbi.1002195).
8. Larralde and Zeller (2023). PyHMMER: a Python library binding to HMMER for
    efficient sequence analysis. *Bioinformatics*, 39(5). DOI:
    [10.1093/bioinformatics/btad214](https://doi.org/10.1093/bioinformatics/btad214).
9. Iuchi H, Kawasaki J, Kubo K, Fukunaga T, Hokao K, Yokoyama G, Ichinose A,
    Suga K, Hamada M. (2023). Bioinformatics approaches for unveiling virus-host
    interactions. *Computational and Structural Biotechnology Journal*, 21,
    1774-1784. DOI:
    [10.1016/j.csbj.2023.02.044](https://doi.org/10.1016/j.csbj.2023.02.044).

10. Martin C, Emerson JB, Roux S, Anantharaman K. (2025). A call for caution in
    the biological interpretation of viral auxiliary metabolic genes. *Nature
    Microbiology*, 10, 2122-2129. DOI:
    [10.1038/s41564-025-02095-4](https://doi.org/10.1038/s41564-025-02095-4).
    This paper provides the terminology for the broader AVG category and
    emphasizes that function prediction alone is insufficient evidence.
11. [CheckAMG repository](https://github.com/AnantharamanLab/CheckAMG): reference
    data and curation resources used for auxiliary metabolic and auxiliary viral
    gene analysis.