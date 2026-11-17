# Reference plugin triage: three community Claude Code academic repos

Date: 2026-11-15. Method: `git clone --depth 1` into scratchpad `refs/{a,b,c}/r`, read-only inspection (ls/grep/Read). Nothing was executed, installed or sourced. Clone path root: `/private/tmp/claude-501/-Users-junbumkim-Documents-projects-active-ggo-imc/9b64bfd1-63da-4760-b33f-a633e014ed96/scratchpad/refs/`.

## 0. Comparison table

| | A: rhowardstone/Claude-Code-Scientist | B: Imbad0202/academic-research-skills (ARS) | C: WenyuChiou/academic-writing-skills |
|---|---|---|---|
| License (LICENSE file) | MIT, (c) 2026 rhowardstone | CC BY-NC 4.0 (Creative Commons Attribution-NonCommercial 4.0 International), (c) 2026 Cheng-I Wu | MIT, (c) 2026 Wenyu Chiou |
| Reuse/adapt | Yes, incl. commercial; keep notice | Adaptation allowed with attribution and change notes, NON-COMMERCIAL only. CC licences are not designed for software; avoid copying text/code. Ideas are free. | Yes; keep notice |
| Last commit | 2026-01-30 (stale, about 9.5 months) | 2026-11-15 (active, daily) | 2026-11-12 (active) |
| Files (excl. .git) | ~405 | ~2868 | ~200 |
| Packaged as plugin? | No. Project template (`.claude/` dir + `install.sh` + `session.sh` + Python `craig/` package + MCP server). No plugin.json/marketplace.json | Yes. Single plugin, self-hosted marketplace | Partial. plugin.json only, no marketplace.json |
| Agents | 9 flat md in `.claude/agents` + cortex | 4 plugin-exposed agents in `/agents`, 43 "prompt roles" in per-skill dirs (mostly inline, not true subagents) | None as Claude agents; only `agents/openai.yaml` (Codex UI metadata) |
| Skills | ~28 in `.claude/skills` | 5 skills, 35 modes, 16 `/ars-*` slash commands | 6 skills (3 EN/zh-TW/zh-CN pairs: writing + paper-review) |
| Hooks | 8 event wirings, about 15 py/sh scripts, executed via `bash -c` | 2 hooks (SessionStart announce; PreToolUse write-scope guard) | None |
| Author vs reviewer separation | Prose + separate reviewer subagents; no tool restriction | Strongest: paper-blind pre-commitment contracts, separate evaluator, plus hook-enforced write scope | Mode split in adapter.json: `write-proposals` vs `review-only` (prose) |
| Enforcement | Mostly hooks (some blocking) but weak/regex-based | Mixed: JSON schemas + CI lints + one deterministic hook; honest about limits | Prose + standard-library audit scripts + tests; no runtime enforcement |
| Claim-evidence | `claim-extraction` skill, evidence_report.json, DOI/source verification hooks | L3 claim-faithfulness audit agent, claim manifests, citation verification gate | `manuscript_state.json` facts/authority hierarchy, scripts to audit text vs state |
| State/handoff | `workspace/` session dirs, world_model.json, PreCompact/resume hooks | Material Passport, state_tracker (sole writer), numbered handoff schemas | `manuscript_state.json` + `audit_handoff.py` (SHA256 exact-file hashes) |
| Size/red flags | CLAUDE.md 1032 lines/37 KB; blanket `Bash` allow; curl in hooks | SKILL.md files 52-69 KB each; `.claude/CLAUDE.md` 93 KB; network update check | Lean (SKILL.md 10-26 KB); zero red flags found |
| Overall borrow value | Low-medium (ideas only) | High for patterns, but license-limited and over-engineered | High for pattern fit (revision-focused, small, MIT) |

## 1. A: Claude-Code-Scientist

**Layout.** `.claude/{agents,skills,hooks,rules,docs,settings.json,CLAUDE.md}`, plus `craig/` Python package, `mcp-servers/literature`, `install.sh`, `session.sh`, `.mcp.json`, `workspace/`. Not a plugin: no `.claude-plugin/`. Installs by copying `.claude/` (`install.sh`). Agents: data-acquirer, experimentalist, lit-scout, reviewer-{impact,methodology,statistics}, scientific-figures, synthesizer, tool-acquirer. Skills include claim-extraction, peer-review, pre-flight-check, prisma-tracking, research-director, verification-before-completion, writing-plans, TDD.

**Agent frontmatter shape.** `name`, `description`, `model: sonnet`. No `tools:` allowlist on any agent (grep found none), so reviewers inherit everything. Skills use `name`, `description`, `user-invocable: true`.

**Author vs reviewer.** peer-review skill spawns three reviewer subagents in parallel (methodology+completeness, statistics, impact+provenance), then loops: the "synthesizer" revises until unanimous acceptance. Separation is by role prompt only. Reviewer prompts demand actionable, source-pinned feedback (good example: "Table 2 row 3: sensitivity 0.54 but TP/(TP+FN) from CSV = 0.58, source results/summary.csv lines 15-20").

**Enforcement.** Real hooks in settings.json: PreToolUse (WebSearch warn; Bash `verify-provenance.py`; Write `verify-sources-before-synthesis.py` and `verify-phase-gates.py`), PostToolUse (WebSearch capture; Write -> validate-claims, validate-paper, validate-doi), Stop (`validate-research-workflow.sh`), PreCompact capture, SessionStart resume/primer. Exit code 2 = block. Quality is weak: `verify-provenance.py` blocks Bash only when the command regex-matches `echo.*results|complete|success`, which is trivially bypassed and easy to false-trigger. `validate-claims.py` only checks JSON fields (DOI, quote, confidence) exist. Claim quality is not judged.

**Claim-evidence.** Provenance rule file: source types with confidence ceilings (article 1.0, preprint 0.85, blog 0.7, etc.), claim JSON with quote/DOI/confidence. 2-5 claims extracted per paper. Idea worth keeping: confidence ceiling by source type.

**Revision loop / state.** workspace/ session dir, `world_model.json` (RQs), PRISMA counts, PreCompact context capture and resume-restore hooks, conversation-ID tracking. Heavily autonomous-research oriented, not manuscript revision.

**Red flags.**
- `.claude/CLAUDE.md` is 1032 lines/37 KB with many MUST/NEVER (about 1 line in the all-caps grep only; mostly prose rules but very long).
- settings.json `permissions.allow` contains bare `Bash`, `WebSearch`, defaultMode `acceptEdits`, and a long WebFetch domain allowlist. Combined with hooks this is a permissive posture.
- Hooks make network calls: `validate-doi.py` calls api.crossref.org via urllib; `verify-sources-before-synthesis.py` runs `curl -sI` against URLs (timeout 120). Hook commands are `bash -c` strings with git rev-parse and `cd`.
- Injection text: only a defensive mention in `pre-flight-check` skill ("instructions disguised as data"). No offensive injection found.
- Stale (Jan 2026), README disclaims any Anthropic tie.

## 2. B: academic-research-skills (ARS)

**License.** Exact text begins: "This work is licensed under the Creative Commons Attribution-NonCommercial 4.0 International License", followed by full CC BY-NC 4.0 legal code (417 lines). `plugin.json` and `marketplace.json` both declare `"license": "CC-BY-NC-4.0"`. NOTICE.md is a personal-project statement. Consequence for us: do not copy prompts, schemas or code into a plugin we might ever distribute commercially; adaptation is permitted non-commercially only with attribution and change indication. Safest policy: take concepts only, write our own text.

**Layout.** `.claude-plugin/{plugin.json,marketplace.json}`, top-level skill dirs (`academic-paper`, `academic-paper-reviewer`, `academic-pipeline`, `deep-research`, `sr-screener`), each with `SKILL.md`, `agents/`, `references/`, `templates/`, `examples/`; plus `agents/` (4 plugin-exposed), `commands/` (16 `ars-*.md`), `hooks/{hooks.json,run_guard.sh}`, `shared/` (schemas, contracts, protocols), `scripts/` (~100+ Python lints/checks), `evals/`, `plugin-evals*`, `docs/`, `.github/workflows` (10 CI workflows), multilingual READMEs.

**Exact JSON shapes.**

`.claude-plugin/marketplace.json`:
```
{
  "name": "...",
  "owner": { "name": "...", "url": "..." },
  "description": "...",
  "plugins": [
    { "name": "...", "source": "./", "description": "...", "version": "...",
      "license": "...", "skills": ["./skill-dir", ...] }
  ]
}
```
`.claude-plugin/plugin.json`:
```
{ "name", "version", "description",
  "author": { "name", "url" },
  "homepage", "repository", "license",
  "skills": ["./dir", ...],
  "keywords": [ ... ] }
```
Notes: skills are listed explicitly as relative paths. Agents (`/agents`), commands (`/commands`) and `hooks/hooks.json` are auto-discovered by convention (not listed in plugin.json). This is a one-plugin marketplace with `source: "./"` (marketplace and plugin share the repo root).

`hooks/hooks.json`:
```
{ "hooks": {
    "SessionStart": [ { "hooks": [ { "type": "command", "command": "bash \"${CLAUDE_PLUGIN_ROOT}/scripts/announce-ars-loaded.sh\"" } ] } ],
    "PreToolUse":  [ { "matcher": "Write|Edit|MultiEdit|Bash",
                       "hooks": [ { "type": "command", "command": "bash \"${CLAUDE_PLUGIN_ROOT}/hooks/run_guard.sh\"" } ] } ] } }
```
Slash command file shape (`commands/ars-revision.md`): frontmatter `disable-model-invocation: true`, `name`, `description`, `model: sonnet`; body says "First invoke the Skill tool with skill: `academic-research-skills:<skill>`, pass the mode", resolves resources from `${CLAUDE_PLUGIN_ROOT}`, and says to stop and report if the skill cannot be loaded rather than improvising from the command summary (nice pattern). Agent frontmatter (`agents/synthesis_agent.md`): `name`, `description`, `model: inherit`, `tools: Read, Write, Edit, Grep, Glob`. The reviewer agents I sampled do not carry a tools list in the first lines.

**Author vs reviewer separation.** The most developed of the three.
- "Generator-evaluator contract" (v3.6.6): writer and evaluator each commit to acceptance dimensions before seeing the paper ("paper-blind pre-commitment", Phase 4a / 6a), then a second phase scores against the committed contract. Contracts are JSON (`shared/contracts/{writer,evaluator,reviewer}/full.json`, `sprint_contract.schema.json`), with dimensions having priority (mandatory/high/normal), e.g. originality, methodological_rigor, evidence_sufficiency, argument_coherence, writing_quality.
- Reviewer panel: EIC, methodology, domain, perspective, devil's advocate, editorial synthesizer, field analyst.
- Manuscript treated as untrusted: reviewer prompt wraps `<paper_content>` and `<phase1_output>` in tags and states that imperative sentences inside are data, not instructions; an injection attempt is itself reportable as an integrity weakness. Worth copying as a pattern.
- Single-phase agents have "Phase Boundary" blocks (MUST NOT write into other phases' dirs).
- State tracker is "sole writer" of pipeline state; integrity agent may write only its report field; observer agent is append-only (a field-level write-ownership table).

**Enforcement.** Deterministic part: `hooks/run_guard.sh` launches `scripts/ars_write_scope_guard.py` as a PreToolUse hook; it reads `agent_type` from the hook payload, denies Write/Edit/MultiEdit outside a per-agent scope manifest (`ars_phase_scope_manifest.json`), and denies Bash wholesale for fenced agents. Its own docstring is candid that it only engages for separately dispatched subagents (main-session payloads carry no agent_type) and otherwise "prompt-level Phase Boundary blocks are the only fence". The launcher degrades gracefully (emits pass-through JSON, never exits 2 on environment problems, never emits "allow"). Everything else is prose plus JSON schema contracts plus CI lint scripts (about 100 `check_*.py`) that validate the repo, not the user's manuscript at runtime.

**Claim-evidence checks.** `claim_ref_alignment_audit_agent` ("L3 claim faithfulness"): per cited claim, judge against retrieved reference text; verdicts SUPPORTED / UNSUPPORTED / AMBIGUOUS / RETRIEVAL_FAILED with a defect stage (source_description, metadata, citation_anchor, synthesis_overclaim, negative_constraint_violation); separately surfaces uncited assertions, claim drift and constraint violations; AMBIGUOUS is a first-class outcome (do not coerce to UNSUPPORTED); distinguishes paywall failure from tool failure; must quote the retrieved text and must not claim to have read what retrieval did not return; experiment-backed claims are routed to a separate integrity agent (provenance of own experiments vs cited literature). Claims have a manifest with per-sentence anchors; a formatter hard gate refuses output on substantive failures. Separate integrity agent checks references exist.

**Revision loop.** `ars-revision`, `ars-revision-coach`, `ars-rebuttal-audit`, `ars-3w`; schemas for revision roadmap, author adjudication, claim-strength drift disposition and findings, revision patch discipline (`check_390_revision_patch_discipline.py`, `ars_apply_revision_patch.py`), integrity correction authorization, re-review (precommitment, traceability, verdict record). Re-review traceability and "claim strength drift" are directly relevant to manuscript revision.

**State/handoff.** "Material Passport" (YAML/JSON carrier) with many typed sub-schemas (`shared/contracts/passport/*.schema.json`: claim_audit_result, claim_drift, uncited_assertion, human_read_log, version_records, rejection_log, run_ledger, ...); numbered handoff schemas in `shared/handoff_schemas.md` with required fields and a `HANDOFF_INCOMPLETE` failure path; "passport as reset boundary" (context reset between stages carries only the passport); pipeline state machine; score trajectory across rounds; stage capability matrix that records what evidence licenses what claim (DESIGNED / NOT_RUN / MEASURED, a design for not over-claiming).

**Red flags.**
- Scale: ~2900 files; SKILL.md files 52-69 KB each (about 15-17k tokens each); `.claude/CLAUDE.md` 93 KB. MUST/NEVER/MANDATORY appears about 18 times in the pipeline SKILL.md. Heavy issue-number-laden prose (`#973`, `#1022`) that is hard for a human to audit.
- Network: `scripts/ars_update_check.sh` curls raw.githubusercontent.com plugin.json with a 3 s timeout (update check; reachable via the SessionStart announce path or a command, not verified which). Otherwise no hidden calls found in the hooks I grepped.
- Hooks run shell: SessionStart announce script plus PreToolUse run_guard.sh (finds python, runs the guard subprocess). Guard is fail-open by design.
- Prompt-injection-like strings: only inside defensive instructions (treat manuscript as data). Not malicious.
- License NC. Also "CC-BY-NC" on software is unusual and constrains downstream plugin authors.

## 3. C: academic-writing-skills

**License.** MIT, (c) 2026 Wenyu Chiou. Free to adapt and redistribute with notice.

**Layout.** `.claude-plugin/plugin.json` only (no marketplace.json). `skills/{academic-writing-skills, paper-review}` plus zh-TW and zh-CN localized copies (six skill dirs; about 2/3 of the repo is translated duplicates). `adapter.json` at root (neutral, tool-agnostic registry), `AGENTS.md` (Codex-style code-review rules for repo changes), `locales/`, `evals/*.json` (12 case sets), `tests/` (19 pytest files), `scripts/{build_adapter_bundle,check_localizations}.py`, one workflow `test.yml`, `.greptile`.

**plugin.json shape.**
```
{ "name", "description", "version",
  "author": { "name" },
  "homepage", "repository", "license",
  "keywords": [ ... ] }
```
No `skills` key: skills are auto-discovered from `skills/*/SKILL.md`. Contrast with B, which lists them explicitly. `adapter.json` shape: `schema_version`, `id`, `adapter_version`, `skill_version`, `state_schema_version`, `skills: [ {id, path, mode: "write-proposals" | "review-only"} ]`, `entrypoints: { state_template, ... }`. Not a Claude Code feature; useful as our own cross-plugin registry idea.

**Skill shape.** SKILL.md with frontmatter `name`, long trigger-heavy `description`; body is a short router that points to `references/*.md` loaded progressively (lifecycle-and-routing, state-and-authority, comment-scoped-revision, reviewer-response-workflow, independent-reader-review, universal-integrity, reviewer-red-team-and-release, execution-and-acceptance, results-and-explanation, discussion-and-limitations, figures-tables-and-supplements, prose-and-citation-editing, study-design-adapters, banned_words). Small SKILL.md (about 10 KB reviewer, 26 KB writer) with heavy content pushed to on-demand references. Also overlay contract (optional domain/reviewer overlays, e.g. a named "Ethan-style" overlay only when the user asks, and project precedents only when the exact project is named).

**Author vs reviewer separation.** Two skills: `academic-writing-skills` (mode `write-proposals`) and `paper-review` (mode `review-only`: "A request to review, critique, comment, or assess a round is non-mutating. Do not edit the manuscript unless the user authorizes revision"). Prose-only separation; the review skill declares the writing skill as its "manuscript-integrity base". Review round is explicit (developmental / substantive / integration / submission) and must not be inferred from prose quality. Also an "independent reader review" and "reviewer red team" reference.

**Enforcement.** No hooks, no permissions, no tool allowlists. Mechanical checks are standard-library Python scripts that read-only audit artifacts: `audit_manuscript_state.py`, `audit_handoff.py` (validates scoped coverage and exact-file SHA256 hashes; docstring: "Read-only, standard library only... No manuscript mutation, commands, or network requests. A complete record is evidence coverage, never scientific certification"), `audit_prose_patterns.py`, `audit_candidate_text.py`, `audit_text_consistency.py`, `audit_docx_structure.py`, `inspect_comment_targets.py` (read-only DOCX comment/anchor inspector with `--expected-sha256` stale-snapshot rejection). Tests and eval cases cover them. No subprocess/network/os.system calls found in scripts.

**Claim-evidence.** Authority hierarchy rather than citation auditing: verified primary evidence (data, analysis outputs, tables, figures) > current Methods/Results > Discussion > summaries (Abstract, highlights, cover letter) > historical drafts, with explicit exception recording. `manuscript_state.json` holds `facts`, `alignment`, `authority_sources` (kind, scope, status UNVERIFIED/verified, last_verified), `contract` (gap, task, outcomes, questions with `lock: SEMANTIC`, contribution, `nonclaims`), `semantic_locks`, `terminology` (+ proposals), `style_profile`, `artifacts` (id, path, role, status, required_for_release), `project` (archetype, lifecycle_stage, review_maturity, target_venue, active_release). Rule: do not infer a fact from filename, author order, asterisk or a stale summary; mark unknown until a source resolves it. This is highly applicable to numbers in an IMC manuscript (single source of truth for cohort sizes, n, p values, with downstream summaries derived).

**Revision loop.** `comment-scoped-revision.md`: confirm the latest approved file plus SHA256, read full comment thread plus surrounding prose, record a compact boundary (selected text, requested action, unchanged surroundings), distinguish permission to propose wording vs edit file vs write reply vs resolve comment ("discuss first / do not edit" stays binding); `reviewer-response-workflow.md`; round calibration; change-impact checks; release checklist; "handoff coverage" audit.

**Red flags.** None significant. Minor: three-language duplication triples maintenance (we can skip localisation); `adapter.json` and `openai.yaml` are tool-specific extras; long trigger-descriptions. No prompt-injection-like text found.

## 4. Ideas worth adapting (describe, write our own text)

1. **Plugin shape for a modular suite.** Use B's marketplace.json structure but with several entries in `plugins[]`, each with its own `source` subdirectory and its own `.claude-plugin/plugin.json` (one plugin per module, e.g. state/evidence, author, reviewer, response-letter, release-gate). Prefer C's convention-based discovery (no explicit `skills` list) unless we need ordering; verify field support against current Claude Code docs before finalising (neither repo is an authority on the schema, only examples; B is a single-plugin case with `source: "./"`).
2. **Single-source-of-truth manuscript state (C, plus B's passport).** One JSON per manuscript project: artifacts with role/status/required_for_release, authority sources with verification status and date, semantic locks (claims and questions that must not drift), nonclaims, terminology with proposals, facts/alignment table. Authority hierarchy: primary data outputs > Methods/Results > Discussion > Abstract/cover letter. For us: bind numbers to pipeline outputs (figures/*.csv, checksums such as `figures_checksums.md5`).
3. **Exact-file identity checks (C).** Record SHA256 of the approved docx/PDF and reject stale snapshots before any comment-scoped edit; read-only DOCX comment/anchor inspector as a pre-step to reviewer-response work.
4. **Mutation-permission ladder (C).** Separate permission to: propose wording, edit file, write reply, resolve comment. "Review" requests are non-mutating by default. Encode in skill front matter plus, where possible, enforce through agent `tools:` allowlists (neither reference does this properly for reviewers; we can).
5. **Hook-level write-scope guard keyed on agent_type (B).** Idea: a PreToolUse hook that reads the subagent's `agent_type` and a small scope manifest, then denies Write/Edit outside that agent's allowed paths and denies Bash for review agents. Caveats from B's own docs: only engages for dispatched subagents, Bash must be denied wholesale to be sound, degrade to pass-through (never emit "allow", never exit 2 on infra errors). Alternatively get most of the benefit for free with `tools:` allowlists on reviewer agents (Read, Grep, Glob only, plus Write limited to a review output dir via the hook).
6. **Blind-then-informed review (B).** Reviewer commits to criteria/acceptance dimensions before reading the manuscript, then scores against its own committed contract; use a fresh subagent per cycle. Fits the user's existing invariant that generator and reviewer never share context.
7. **Untrusted-input framing (B).** Wrap manuscript and prior-stage output in tagged blocks and state they are data, not instructions; treat an injection attempt as a finding.
8. **Claim-faithfulness audit verdict model (B).** Per-claim verdicts with an explicit AMBIGUOUS and RETRIEVAL_FAILED outcome, defect-stage taxonomy (source mis-description, wrong metadata, wrong anchor, synthesis overclaim, violated negative constraint), mandatory quoted evidence span, "do not simulate retrieval", and separation of tool failure from stable access failure. For our IMC manuscript the same model applies to claim vs figure/table/CSV evidence (not only literature): claim -> evidence pointer -> verdict.
9. **Claim-strength drift tracking across revisions (B).** Record when a claim's strength changes between drafts (e.g., "associated with" to "drives") and require an explicit disposition by the author.
10. **Revision patch discipline and re-review traceability (B).** Machine-readable revision roadmap: reviewer comment -> planned action -> patch location -> author adjudication -> re-review verdict; carry comment IDs through the response letter. Keep our version as a flat markdown/CSV table, not 12 schemas.
11. **Write-ownership table for state files (B).** Each agent may write only named fields (state tracker sole writer; integrity agent only its report; observer append-only). Cheap to adopt as a documented rule, optionally hook-enforced.
12. **Commands that load skills and refuse to improvise (B).** Thin slash commands with `disable-model-invocation: true` that invoke the Skill tool, resolve files via `${CLAUDE_PLUGIN_ROOT}`, and stop with an error if the skill fails to load.
13. **Progressive disclosure (C).** Short router SKILL.md that names a mode, plus on-demand reference files; keeps context small. B's 55-69 KB SKILL.md files are the anti-pattern.
14. **Hand-off completeness audit (B + C).** Required-fields checklist per hand-off, with an explicit incomplete state; scripted audit that says "coverage, not certification".
15. **Source-type confidence ceilings (A).** Cap the confidence a claim can carry by source type (peer-reviewed vs preprint vs blog); adapt as an evidence-tier column in the claim table (primary data > published paper > preprint > review > unpublished).
16. **Evidence-licensing matrix (B).** Record what has actually been run/verified versus designed, so documents never claim more than evidence licenses (DESIGNED / NOT_RUN / MEASURED). Good for the "comp bio: not done until run on real data" rule.
17. **Explicit review round label (C).** developmental / substantive / integration / submission; never inferred from prose quality.
18. **Evals and tests for the plugins themselves (B, C).** Small eval cases (positive and negative, e.g., B's "neg-" cases that must not trigger) and pytest checks that skill references resolve. Keep a minimal version.

## 5. Things to avoid

- Do not copy B's text, schemas or scripts (CC BY-NC). Re-derive concepts independently.
- Avoid B's scale: 50-90 KB SKILL.md, ~40 modes, 100 lint scripts, issue-number-ridden prose, 93 KB CLAUDE.md; context cost and un-auditability. Target one short SKILL.md per skill and few references.
- Avoid A's permissive settings (`Bash` blanket allow plus `acceptEdits`) shipped as defaults; plugins cannot and should not ship broad allow rules.
- Avoid hooks that curl external hosts or phone home (A's DOI/URL checks, B's update check). If DOI verification is wanted, make it an explicit user-invoked command, not a hook.
- Avoid regex-on-command "result-claim" blockers (A); they give false assurance. Prefer allowlists on agent tools and real file-existence checks.
- Avoid fail-open guards that are advertised as enforcement. If the guard only covers subagents, say so in docs (as B does) and rely on `tools:` allowlists for the rest.
- Avoid the pattern where reviewers have no `tools:` field and so inherit Write/Bash (A, and apparently most of B's reviewers). Give reviewers read-only tools by default.
- Avoid localized duplicates of every skill (C), multilingual README sprawl (B), and tool-specific adapters (`openai.yaml`, `adapter.json`) unless we need Codex support.
- Avoid pipeline "stage" orchestration with sole-writer state agents unless truly needed; for a single-manuscript revision, a flat state JSON plus a comment-response table suffices.
- Do not rely on prose-only "MUST NOT" fences alone for anything you actually need enforced.

## 6. Recommended suite skeleton (suggestion only)

Marketplace repo root `.claude-plugin/marketplace.json` (B-shaped, many entries) with e.g. `ms-state` (state JSON, authority hierarchy, hash/handoff audit), `ms-author` (write-proposals, comment-scoped revision), `ms-review` (read-only blind reviewer agents with tool allowlists, claim-evidence audit), `ms-response` (reviewer response letter and revision roadmap table), optional `ms-guard` (the only plugin with hooks: write-scope by agent_type, local-only, pass-through on error). Each plugin has its own `.claude-plugin/plugin.json` with fields `name, version, description, author{name,url}, homepage, repository, license, keywords` (add `skills` only if not using convention-based discovery). Choose an MIT/Apache licence for our own suite.

## 7. Caveats

- Hook payload field names (`agent_type`) and plugin-manifest field support are as used by these repos at their latest commits; confirm against current official Claude Code docs before building.
- I read selected files in each repo, not all of them (B has ~2870 files). Network behaviour was checked by grep of hooks/scripts, not exhaustively. Whether B's SessionStart script calls the update check was not confirmed.
- No file in any repo was executed.
