# Task 002 — GEO cell identity and measurement quality

**Carry forward donor-level summaries, with separate disease groups.** The [decision record and reproduction steps](../qc/README.md) precede interpretation. All three GEO checksums passed and all five GEO pilot tables matched byte for byte. No baseline CSV changed.

## GSE197289 · trigeminal nuclei

All 38,028 columns matched author metadata in order, including 3,873 neurons. All have class and cellID. Counts and detected features agree exactly. [Donor quartiles](../qc/results/snRNA.csv) retain both labels. Nineteen libraries represent three donors. Donor 3 has only left ganglion libraries and contributes 142 neurons.

Carry forward NF (1,120/1,094/99) and PEP (528/453/36) for descriptive neuronal comparisons. Retain Fibroblast, Immune, Satglia, Schwann and Vascular as separate non-neuronal populations. Review depth within each donor first. Median PEP counts range from 3,844 to 7,735.5. Defer NP (absent in donor 3), SST, TRPM8 and cLTMR (3, 3 and 1 nuclei there). An absent stratum supplies no measurement. Donor 1 supplies a majority for PEP and each deferred label. Donor 2 supplies a majority for Fibroblast and Immune.

## GSE206528 · corpus cavernosum cells

All 64,993 columns have unique within-sample IDs. The author archive contains 64,740 rows. Every row joined exactly once after documented suffix conversion, with zero depth or feature discrepancies. The [sample table](../qc/results/scRNA.csv) retains 253 unmatched cells (0.39%) as unresolved. Exclude these from label comparisons. Median depth among unresolved cells exceeds the whole-sample median in all eight samples (e.g. 17,277.5 versus 10,137 in LZ041). The paper reports 64,993 after QC. Neither the archive discrepancy nor higher counts identify doublets or ambient RNA. The reason for omission remains unknown.

Retain EC, FB, SMC, PC, MAC and T for descriptive checks within Normal, non-DM and DMED separately. Defer SWC for comparisons spanning groups (as few as one cell in Normal and three in DMED). All seven labels occur in all eight donors. LZ045 contributes 1,994 of 2,275 non-DM SMCs. Review every majority flag before pooling. With just two DMED donors, an unequal split always produces a majority. Normal samples came from tumor margins and ED samples from implant procedures. Collection differences limit interpretation.

[Feature inventory](../qc/results/features.csv) shows that GUCY1A3 is absent from the nuclear feature list and GUCY1A1 from the cell lists. Keep the supplied symbols distinct and these measurements missing. These summaries describe RNA measurements only. The architect should decide whether the ten-observation screen and donor imbalances permit subsequent comparisons, and whether the missing author labels warrant follow-up.

**Correction, 2026-12-19.** The instruction above to treat these measurements as missing is superseded. [NCBI Gene 2982](https://www.ncbi.nlm.nih.gov/gene/2982/) and the [NLM synonym lookup](https://clinicaltables.nlm.nih.gov/api/ncbi_genes/v3/search?terms=GUCY1A3&ef=Synonyms,Symbol) identify GUCY1A3 as an alias of human GUCY1A1 (HGNC:4685). Each GEO matrix supplies exactly one of these symbols. The missing literal spelling does not imply an absent gene. Keep original QC names, use the single supplied row for Gene 2982 and stop if both occur.
