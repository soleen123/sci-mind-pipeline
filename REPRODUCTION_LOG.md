# Reproduction log

Each check: date, machine, what was compared, result. Raw output is kept
locally in outputs/logs/ (not shared: some logs list participant codes).

| Date | Machine | Check | Result |
|---|---|---|---|
| 2026-10-26 | MacBook, Python 3.9.6 | MIND reference test: R estimator vs the reference Python implementation (isebenius/MIND, commit 0d33445) on synthetic data | PASS, max difference 1.1e-16 |
| 2026-10-26 | MacBook | Step 01: 3 scans (1 control, 2 SCI) recomputed from FreeSurfer output vs the stored weighted nodal degree | Max difference 8e-16 |
