# Pilot protocol

The public log is an aggregate research record. The private scheduler retains mission, usage and local operational details. No patient-level data are distributed here.

Monday sets priorities. Tuesday through Thursday test a primary question plus an optional sensitivity check. Before interpreting the new results, record the SQL, decision rule and stop condition. Each next session should check the preceding evidence and escalate uncertain eligibility or endpoint changes. Friday audits the week, records dissent and defines one measurable process change. First Friday also reviews strategy.

## Replay

The four Task 027–030 SQL files use a derived SQLite cells table from GSE197289 and GSE206528. The local counts.sqlite SHA-256 is 82d75205c24500986548456d5891bbe3ae89187a460101db542b41bb49fbdc75. With that exact snapshot beside query.py, run python query.py < history/030.sql and compare columns and rows with history/030.json. Requires Python 3.12+ with SQLite defensive mode. Snapshot and raw inputs are excluded. These are snapshot replays, not independent replications or a complete raw-data rebuild. No RNA contrast establishes drug response, headache causation or protein activity.
