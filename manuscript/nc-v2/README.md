# nc-v2: structured, git-tracked working tree for the NC manuscript

Branch: `manuscript/nc-improve`. Baseline = Nature Communications submission package
`../natcomms_submission_260913/` (docx, untracked, treated as read-only source of truth).

| Dir | Purpose |
|---|---|
| `baseline/` | Frozen pandoc markdown of the NC docx files. Never edit. Tag: `nc-baseline` |
| `text/` | Working manuscript (`main.md`, `supplementary.md`). All edits happen here, one commit per logical change |
| `figures/` | Legends + per-figure specs (panel -> claim -> script -> data -> repro status) |
| `claims/` | Claims ledger: every quantitative/biological claim, where it is supported, status |
| `repro/` | Reconstruction notes: what reproduces, what is stochastic, what is missing |
| `triage/` | Ranked weakness list and decisions. `TRIAGE.md` is the entry point |
| `_media/` | Extracted images (gitignored; regenerate with pandoc --extract-media) |

Rules: edit `text/` only; one concern per commit; every change that alters a claim updates `claims/`.
Rebuild docx from `text/` is a later step (not yet set up).
