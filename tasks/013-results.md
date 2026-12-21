# Task 013 — Dataset feasibility and access

The public record and metadata inspection support one additional erectile
generalization donor and one contextual brain vascular reference. Neither
is an independent replication of the Normal erectile-tissue finding. Two
other candidates remain on hold. The implementer inspected public
repository records, supplementary listings, bounded count-file headers,
and released annotation and sample metadata. The architect reported structural validation
and unresolved brain QC differences below. See the [dataset registry](../external_datasets.json)
for artifact URLs, byte sizes and observed metadata fingerprints.

| Dataset | Class | Decision |
|---|---|---|
| GSE259348 / GSM8114573 | B | One additional DMED donor. Provisional pending platform reconciliation. An author barcode map is needed for annotated generalization. |
| HRA010374 | E, potential B | Six newly sequenced older ED donors. The three reused controls are excluded. Original count and annotation access remain unresolved. |
| syn34512705 | E, potential C | Relevant leptomeningeal vascular populations. A data-use agreement is required for bulk and single-nucleus data. |
| GSE173731 | D | Biological use on hold. Keep surgical and Huntington's/control libraries separate. |

Class A is unfilled in this inventory. Neither neurological source is
a headache-outcome cohort. Keep cerebral vessels, leptomeninges and dura
separate and assess assay differences before using any fixed count threshold.

All 60 tests passed in normal and optimized Python 3.12.14 with
7-Zip 25.01. Synthetic inputs covered both formats, including double
gzip for the sparse RDS, malformed count tokens, repeated coordinates,
missing and ambiguous feature symbols, missing annotations, conflicting
joins, overlapping identities, and changes to the local hash receipt.

## GSE259348 / GSM8114573

Zhao et al. profiled human and rat corpus cavernosum in a broader
single-cell and spatial study. This public series contains the one
human sample CC DMED-3. BioSample SAMN40125969 lists a 42-year-old male
and a collection date of 2023-01-30, after GSE206528 was public in 2022.
The submitted isolate and date support an additional donor. The run is
SRR28091250 under SRX23737602, and the BioSample and experiment differ
from all eight GSE206528 records. This is one additional participant
from related work, with no independent Normal cohort and no independent
donor replication estimate possible from this sample alone. Broader
clinical history and the precise collection procedure were not established.
[Publication](https://doi.org/10.1016/j.celrep.2024.114760) ·
[Series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE259348) ·
[Sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8114573) ·
[BioSample](https://www.ncbi.nlm.nih.gov/biosample/SAMN40125969) ·
[Prior cohort](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE206528)

The GEO sample describes fresh dissociated corpus cavernosum, dead-cell
removal, 10x single-cell preparation, NovaSeq 6000 and GRCh38. GEO names
Cell Ranger 3.1.0, while the deposited Matrix Market header identifies
Cell Ranger 6.1.2. The header has 33,694 feature rows, 11,667 barcode
columns and 33,764,732 integer coordinates. This supports a count export.
Confirm the exact filtering stage and assay settings before treating it
as equivalent to the GSE206528 count export.

The 126,146,560-byte TAR is public and contains the three gzipped 10x
members. The separately distributed feature and barcode TSVs contain
33,694 unique gene-expression IDs and 11,667 unique barcodes. Both
targets and all 13 Task 009 identity markers appear once as exact
symbols in the feature list. This establishes feature availability
and leaves expression and complete archive integrity to the architect.
The observed fingerprints of the separately distributed TSVs are below.

| Public TSV | Observed SHA-256 |
|---|---|
| `GSM8114573_barcodes.tsv.gz` | `7b844fe2faaedd2012dd12d1b589376904c84b227c9582d9946cefc5d5a5b317` |
| `GSM8114573_features.tsv.gz` | `620365622a95a2d0db101ca9266686c1329e2d925ddb992462f1458c45de1e44` |

The public series supplies no author annotation table or
barcode-to-population crosswalk. The validator leaves those columns
unclassified. The sample is eligible for count-level qualification and
candidate DMED generalization. Any later population analysis needs an
independently validated annotation rule or an author linkage table.
[Public files and member sizes](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE259nnn/GSE259348/suppl/)

## HRA010374

The publication reports six newly sequenced older men with ED and
penile carcinoma, sampled from non-tumoral resection margins. Four
had mild ED and two severe ED by IIEF-5. Clinical information is referenced
in Supplementary Figure S1A. Three younger controls were reused from
GSE206528. Exclude GSM6255907, GSM6255908 and GSM6255909 from any
independent evaluation. The text establishes newly sequenced material
for the six cases. A deposited library-to-donor map remains necessary.

The methods report DNBelab C4 capture, DIPSEQ T1 sequencing, STAR
alignment to GRCh38, UMI-based QC and Seurat integration with 10x
controls. The analysis retained shared features and filtered cells and
doublets. A normalized or integrated assay cannot supply raw count
thresholds. Even with original counts, the platform difference requires a
separate endpoint-compatibility decision. The published candidates are
C1_RERGL for vascular SMC, C2_DES and C3_CA3 for trabecular SMC, and
C4_STEAP4 for pericytes. Validate these with author labels and independent
identity markers before comparison. The paper also reports C5_FBLN1 as
fibroblast-like. [Methods and cluster definitions](https://pmc.ncbi.nlm.nih.gov/articles/PMC12605210/)

The data availability statement names HRA010374 for raw sequencing reads.
Anonymous accession browsing returned a browser verification page.
No run-level access status, downloadable artifact, checksum, original
count matrix, processed matrix, or cell-to-label file was verified. The
publication supplements provide study and marker evidence. They do not
establish a barcode crosswalk. Keep the six cases on hold for possible ED
generalization. [GSA-Human deposit](https://ngdc.cncb.ac.cn/gsa-human/browse/HRA010374)

## syn34512705

Kearns et al. report single-nucleus sequencing on 18 aged ROSMAP
participants, nine NCI/MCI and nine AD, with 42,557 nuclei retained in
the leptomeningeal atlas. Tissue was stripped from motor cortex at
autopsy after dura removal. The study used a modified VINE-seq protocol,
10x 3′ v3, NovaSeq 6000 and Cell Ranger 6.0.1. The paper reports
endothelial cells, arterial and venous SMCs, and pericytes. Supplemental
Data 1 describes sample metadata. The inclusion of a parenchymal
reference in the study's integration and removal of parenchymal clusters
require verification of tissue and barcode labels before using a
downloaded object. The paper describes original UMI counts and a separate
SCTransform/Harmony workflow. The stored file types and assay contents
were not verified. [Study and data availability](https://pmc.ncbi.nlm.nih.gov/articles/PMC10624900/)

The Synapse project title was visible anonymously. Anonymous
enumeration exposed no child artifacts. The publication explicitly
requires a data-use agreement to access bulk or single-nucleus data
through Synapse or Rush. Public supplements provide context for vascular
populations. Access, integrity and per-cell joins remain unverified.
The GSE173731 publication also uses ROSMAP material, so a common
recruitment source is known and donor overlap remains unresolved.
[Synapse project](https://www.synapse.org/Synapse:syn34512705)

## GSE173731

Sun et al. used fresh or flash-frozen temporal-cortex resections
from patients with refractory epilepsy and postmortem tissue from
several cohorts. The surgical study reports ages 11–22 and donor
characteristics in Supplementary Table 1. Cortex preparations include
blood vessel enrichment and whole-tissue nuclei. The paper also used
archived and newly generated Huntington's/control material and separate
ROSMAP in silico vascular sorting. The two GEO bundles and the separate
ROSMAP export should retain their source labels. Neither enrichment
nor sample accession makes individual libraries independent donors.
[Study](https://pmc.ncbi.nlm.nih.gov/articles/PMC9680899/) ·
[GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE173731)

The methods report nuclear 10x 3′ v3 on NovaSeq 6000, pre-mRNA GRCh38
and Cell Ranger 3.0.1 for the prepared libraries. The series lists more
than one sequencing platform and the publication includes archived data.
The GEO deposits are count-labelled sparse RDS exports with separate
sample metadata. Their prefixes show doubly gzipped R serialization and
a sparse index slot. The author code creates sparse counts before
normalization, with sample-prefixed ordinal column IDs. The architect confirmed
structure and names. Author QC comparability remains unresolved.
The authors describe feature and cell filtering and distinct normalized
analyses. A row missing after filtering cannot be interpreted as zero.
[GEO supplements](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE173nnn/GSE173731/suppl/) ·
[Author processing code](https://compbio.mit.edu/scBBB/code/) ·
[Author annotations](https://compbio.mit.edu/scBBB/preprocessed/)

| Bundle | GEO metadata rows | Libraries | Donors | Chosen author annotation rows | GEO rows without chosen annotations |
|---|---:|---:|---:|---:|---:|
| human | 171,520 | 24 | 17 | 4,992 | 166,528 |
| humanHD | 88,062 | 19 | 10 | 55,886 | 32,176 |

These are metadata-to-metadata results. Both chosen annotation tables
joined exactly by row name and agreed on linked library, patient and
preparation or condition/region fields. Seven donors in each bundle
have multiple libraries. The ex vivo author table supplies
`celltype` and `cellsubtype`, including aSMC, vSMC and pericyte subtypes.
The HD author table supplies a coarse Vascular label. It does not
resolve those subtypes. Within the released GEO metadata there was zero
barcode, library or donor-ID overlap between the two bundles. This
does not establish donor independence across repositories. The separate
author whole-brain metadata has 7,244 of 84,350 rows absent from the GEO
`human` metadata. The validation uses the exact-joining vascular subtype
table and does not silently alias the unmatched rows.

The GEO metadata and the selected author annotation fingerprints were
computed on the anonymously received files and recorded for reproducible
joins. No publisher-provided SHA-256 was located for the matrix files.
The public endpoints allow anonymous retrieval. Verify provider reuse
terms before redistributing anything. The article's publication terms
are separate from dataset terms. [NCBI data policy](https://www.ncbi.nlm.nih.gov/home/about/policies/)

## Architect-reported review of 6f824ae

The architect reported 60 tests passing in both modes under Python
3.12.16, 7-Zip 25.01 and the pinned packages. All seven receipts passed,
including the four prior metadata fingerprints and both archived TSV
comparisons. The registry records the seven architect-observed SHA-256
values. These are local fingerprints without publisher certification.

For GSE259348 the independent Matrix Market check confirmed 33,694 ×
11,667, 33,764,732 nonzeros and 101,464,113 counts, with no empty cells
or duplicate coordinates. Unique feature IDs coexist with 34 excess
symbol occurrences. All 15 panel symbols are unique. The Cell Ranger
version discrepancy and missing author population labels remain open.

The previous brain validator was killed twice, with isolated peak RSS
8,228,844 KiB. The architect used a temporary reader and independently
checked both objects by memory-mapped XDR. Both had canonical coordinates,
integer nonnegative counts, no explicit zeros, unique names, all 15
panel symbols once, exact metadata linkage and the coverage and overlap
reported above. The revised streaming path awaits full-data verification.

| Bundle | Features × nuclei | Entries | RNA difference | Feature difference | Median author/deposited RNA | Pearson RNA / features |
|---|---|---:|---|---|---:|---|
| human | 33,538 × 171,520 | 250,762,306 | +31 to +7,230 | +13 to +1,314 | 0.88929 | 0.999615 / 0.999666 |
| humanHD | 31,915 × 88,062 | 260,043,675 | +13 to +5,849 | +10 to +989 | 0.91064 | 0.999572 / 0.999520 |

Deposited minus author totals differed for both metrics in every matched
row (4,992 and 55,886). Removing genes positive in fewer than three
columns across each bundle failed to reconcile either. Using deposited
MT- counts with deposited depth reproduced author percent.mt for 2,894
and 3,886 rows respectively. With author depth the matches were 865 and
55,886. The processing cause remains unresolved. Both bundles remain
ineligible for biological use regardless of structural validation.

## Processing review and revised diagnostics

The [surgical pipeline](https://compbio.mit.edu/scBBB/code/1seurat.processing.R)
combines filtered 10x matrices by column before saving counts. It then
uses min.cells 3 and min.features 200, calculates percent.mt and subsets
cells on detected features and mitochondrial percentage. The validator
isolates the gene filter on all deposited columns before comparing matched
cells. It does not refilter the annotation cohort. The [integration script](https://compbio.mit.edu/scBBB/code/2integration.R)
renames mouse genes and uses variable features. The [HD differential
expression script](https://compbio.mit.edu/scBBB/code/3multiresolutionDEGs.R)
starts from an existing vascular object and filters genes within cell
types for downstream analysis. Neither identifies the exact human feature
set used for author QC. No extra exclusions were inferred.

For each metric, qc reports signed ranges and medians for all matched
rows and separately for mismatches, author/deposited ratios and Pearson
correlation. Empty summaries and undefined correlations are null.
Ratios and mitochondrial percentages exclude and count zero denominators.
MT- percentages use deposited mitochondrial counts and each depth in
turn (relative tolerance 1e-7, absolute 1e-8). Missing MT- rows or an
absent percent.mt field leave the check null.

## Offline architect rerun

Reuse the original directories and receipts with Python 3.12, pinned
requirements and 7z on PATH. The reader streams both gzip layers into
one sparse object at a time via pinned rdata 1.1.0's internal XDR parser.
Large slots use 1 MiB reads and in-place byte swapping. Allow RAM for
roughly 3.12 GB of sparse arrays plus parser, metadata and QC overhead.
Measure peak RSS on the revised head. Keep prior reports intact.

    source .venv/bin/activate
    python -m unittest -v
    python -O -m unittest -v
    (cd data/task013/gse259348 && sha256sum -c SHA256SUMS)
    (cd data/task013/gse173731 && sha256sum -c SHA256SUMS)
    mkdir -p runs
    out=$(mktemp -d runs/qualification013-recheck.XXXXXX)
    python external_data.py validate GSE259348 data/task013/gse259348 > "$out/gse259348.json"
    python -c 'import resource, sys, external_data; external_data.main(); print(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss, file=sys.stderr)' validate GSE173731 data/task013/gse173731 > "$out/gse173731.json"

Expected aggregate reports are one DMED bundle and two brain bundles.
Review file hashes, shapes, count and coordinate validity, precise
feature-name availability, duplicate artifact hashes, donor and library
joins, and unmatched annotations. Compare author depth and feature
totals with the deposited matrices. Differences may reflect different
feature universes and need explanation before using those labels or
totals. The brain RDS validator expects feature names and cell IDs in
their deposited orientation and a sparse column-compressed count object.
If the full files disagree with these expectations, report the precise
format or reconciliation failure and hold qualification.

HRA010374 and syn34512705 have no authorized anonymous acquisition
command. Their next scientific decisions depend on whether the architect
already possesses legitimately available original count objects, author
barcode labels and donor crosswalks. In their absence these sources
stay on hold. Report hashes, validation summaries and any evidence that
changes the proposed classes by text. Do not run biological contrasts
as part of qualification.
