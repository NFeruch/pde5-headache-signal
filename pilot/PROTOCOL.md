# Pilot protocol

The public log is an aggregate research record. The private scheduler retains mission, usage and local operational details. No patient-level data are distributed here.

Monday sets priorities. Tuesday through Thursday test a primary question plus a required, distinct challenge or diagnostic. Before interpreting the new results, record the SQL, decision rule and stop condition. Each next session should check the preceding evidence and escalate uncertain eligibility or endpoint changes. Friday audits the week, records dissent and defines one measurable process change. First Friday also reviews strategy.

## Replay

The four Task 027–030 SQL files use a derived SQLite cells table from GSE197289 and GSE206528. The local counts.sqlite SHA-256 is 82d75205c24500986548456d5891bbe3ae89187a460101db542b41bb49fbdc75. With that exact snapshot beside query.py, run python query.py < history/030.sql and compare columns and rows with history/030.json. Requires Python 3.12+ with SQLite defensive mode. Snapshot and raw inputs are excluded. These are snapshot replays, not independent replications or a complete raw-data rebuild. No RNA contrast establishes drug response, headache causation or protein activity.

## Controller snapshot

The Windows controller and its regression tests are here for inspection. They require a private installation including mission, pinned inputs, prior Task 027–030 records, SQLite snapshot, working Git checkout and authenticated Codex CLI. They do not run from the public checkout alone. Do not treat simulated handoff tests as scientific replication.

Researchers use Sol High and receive the last analytical plan, SQL, aggregate rows and recent decisions. The Monday architect and Friday reviewer use Astra Low, with Medium for the first Friday. The pilot retains a separate private audit log. A scheduled sync checks daily aggregate exports against this branch after each run. Blocked or sensitive records require review. Branch updates do not imply approval or merge.

## December 24 correction

The first execution used a misspelled PRKG1 column and produced no usable results. The controller misclassified this as success. The [corrected record](runs/2026-12-24.json) reports a manual replay on the same snapshot. We fixed the spelling, inlined the bin count, counted named fields and exposed diagnostic profiles when no comparator qualified. The original four candidates, endpoints and thresholds stayed fixed. Both grids share one quartile selection step. No specificity estimate was possible.

The [supplement](dec24-diagnostics.json) is exploratory. Run `python dec24_verify.py` from the pilot directory with the same counts.sqlite to reproduce the expanded screen and fixed-cohort analysis. Membership changes can affect comparisons across grids. The common subset is highly selected.

For subsequent research sessions, the controller requires two successful aggregate queries and a fresh critique before accepting a result. Technical failures receive up to three cycles total, with at most nine model calls subject to the time and usage limits. A blocked question can lead to an alternative investigation. A model critique is not independent scientific validation. Failed sessions stay private and do not enter the public outbox.
