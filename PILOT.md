# Can we detect PDE5A in human trigeminal neurons?
Exploratory measurement pilot • 19 December 2026 • unpublished

We detected PDE5A RNA in author-labelled neuronal nuclei in all three donors. This supports further analysis of these data. It cannot identify the cells causing a headache. No drug response, protein activity, headache outcome or projection to the dura was measured here.

| Donor | Neuronal nuclei | PDE5A ≥1 | PDE5A ≥2 | Both PDE5A and PRKG1 ≥2 each |
|---|---:|---:|---:|---:|
|1|1946|602|299|287|
|2|1785|482|226|213|
|3|142|24|13|13|

The stricter threshold was added after inspecting the first results. Detection persists but the fractions roughly halve. Neither cutoff estimates the fraction of cells with functional protein. Non-neuronal nuclei also frequently show transcripts. RNA abundance, incidental RNA contamination, multiple nuclei in one droplet and sampling depth can all affect detection. Do not infer pathway activation from joint detection.

## Reproduction
In a fresh directory extract this package into its own subdirectory. From that subdirectory use Python 3.12 on Linux with dependencies from requirements.txt. fetch.sh writes into data/ under the repository root. Run with standard Python (assertions enabled).
 
    python -m pip install -r requirements.txt
    bash fetch.sh
    sha256sum -c sums
    python tg.py
    python cc.py

GEO GSE197289 (Yang et al., https://doi.org/10.1016/j.neuron.2022.03.003). Read the sparse matrix slots directly (rdata warns about missing dgCMatrix constructor). Require exact ordered barcode identity and per-nucleus count totals matching metadata. class.csv and cellID.csv give numbers detected by donor and original label among N nuclei. both means ≥1 for each of PDE5A and PRKG1. sensitivity.csv uses ≥2. Unrepresented groups are omitted.

GEO GSE206528 (https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE206528). erectile.csv reports positive entries per gene over all cell columns, separately by sample. All eight samples contain PDE5A (19,256 of 64,993 columns pooled for inventory only). No cell classification or additional filtering performed. GUCY1A3 and GUCY1A1 retained as supplied. Never compare these crude fractions directly with nuclear data.

## Next decision
Before further exploration, specify the donor-level summaries and depth checks. Compare detection at similar RNA counts within each donor, check cell labels and contamination, and seek independent human replication. If strongly depth-dependent, report the measurement limitation. Do not rank targets from these counts. Dura data (Zenodo 6473604) pending. No conclusion about tissue selectivity. This analysis was AI-assisted and has not received independent expert review.
