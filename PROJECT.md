# Research context

We are studying where human cells express PDE5A and related signaling genes across trigeminal ganglia, dura and erectile tissue. The motivation is headache after PDE5 inhibition. The pilot datasets lack paired drug exposure and headache outcomes. They can inform hypotheses about cellular pathways but cannot identify the cause of a headache.

Read README.md for the latest pilot interpretation, PILOT.md for initial results and PLAN.md for exploratory methods. The three sources are GEO GSE197289 (human trigeminal nuclei), GEO GSE206528 (erectile tissue cells) and Zenodo 6473604 (non-immune dura object). Assays, collection conditions and donor populations differ. Avoid direct comparisons of raw detection percentages between studies.

The initial dura reader uses only a serialized prefix. Assay identity, sample-specific filtering and interpretation of missing detections remain open. Validating those assumptions takes priority over new biological claims. Update this context when evidence changes, preserving the original pilot record.

Task 001 reproduced all five GEO tables. [Methods and supplement review](tasks/001-results.md) found cell-level filters but no documented per-sample gene retention rule. The paper uses MEN labels for tumors and DURA for dura. Treat the pilot MEN prefixes as unverified until the complete object and sample provenance are checked.

[Task 002](tasks/002-results.md) found author labels for all 38,028 human trigeminal nuclei and 64,740 of 64,993 corpus cavernosum cells. The 253 unmatched columns remain unresolved. See qc/ for donor representation and RNA depth checks.

The [architect’s full validation](tasks/001-full-validation.md) confirmed the dura RNA assay and exact pilot counts. Sample-specific feature retention and external sample mapping remain unresolved. The [Task 003 plan](analysis/PLAN.md) governs subsequent exploration.

## Post-freeze amendment · 2026-12-19

After the [plan freeze](analysis/PLAN.md), the architect recovered original expression matrices from Zenodo 6473604, RawData_210723.zip, and reported sample-specific gene filtering. For the same final cells, the architect found PDE5A detections in all seven original samples but only MEN05 and MEN08 in the processed matrix. Treat the five processed zeros as unreliable for detection comparisons. The apparent boundary near 100 original positive cells is a hypothesis about processing. Task 004 now independently audits measurement recovery before any biological contrasts. The frozen decisions and historical pilot outputs remain unchanged.
