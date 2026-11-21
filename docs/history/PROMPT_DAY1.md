# Day 1 — Opening Prompt for Claude Code (v2)

Paste the block below into the Claude Code terminal (running in the
Positron integrated terminal pane, project root open).

---

## Pre-flight checklist (DO BEFORE STARTING CLAUDE CODE)

- [ ] Project skeleton directories created
      (`R/`, `data/raw/user_curated/`, `data/raw/from_myc_mouse/cell-death/`,
      `docs/reference/myc_mouse/`, `results/`, `outputs/gmt/by_category/`,
      `outputs/gmt/human/`, `outputs/qc/`).
- [ ] Git initialised, on `dev` branch (NOT `main`).
- [ ] `data/raw/user_curated/` contains the three xlsx files
      (GS_metabolic, METABRIC, Pommier).
- [ ] `data/raw/from_myc_mouse/` contains:
      - [ ] `ortholog_table.rds`
      - [ ] `gene_sets_list.rds`
      - [ ] `cell_death_genes_consolidated.rds`
      - [ ] `myc_signature_genesets.gmx`
      - [ ] `felsher_integrative_signature.csv`
      - [ ] `mitocarta_pathways.csv`
      - [ ] `cell-death/*.csv` (Tang et al. 15 modalities)
      - [ ] `README.md` filled in with copy date + source git commit hash
- [ ] `docs/reference/myc_mouse/` contains the five reference R scripts
      (`01_load_data.R`, `08_mitoPPS_analysis.R`,
      `09_mitoPPS_vs_fgsea_comparison.R`,
      `09_cell_death_pathway_summary.R` from archive,
      `Myc_timecourse_analysis_GS_sandbox.R` from archive) and its own
      `README.md` flagging them read-only.
- [ ] `data/raw/mitocarta3_mouse.xlsx` present (full MitoCarta3.0 from Broad).
- [ ] `PLAN.md`, `CLAUDE.md`, `PROMPT_DAY1.md`, `gene_set_history.md`
      all in project root.
- [ ] `.gitignore` written; initial commit done.
- [ ] Positron open in project folder; one R session running, no
      packages sourced yet.
- [ ] Claude Code launched with `claude --model opus`.

---

## The prompt to paste

```
Read the following files in the project root, in this order:
1. CLAUDE.md — project rules, R coding conventions, Positron+Claude Code
   workflow, ortholog mapping strategy, prior assets, naming conventions,
   nine functional categories.
2. PLAN.md — full phased action list, 9-category output structure,
   open decisions (D5, D6 marked for Day 1 planning).
3. gene_set_history.md — user's note on which gene sets exist in
   myc_mouse and how they were built. Important context.

Then read, but do NOT execute, the reference scripts in
`docs/reference/myc_mouse/`:
- `01_load_data.R` — how ortholog_table and gene_sets_list were built
- `08_mitoPPS_analysis.R` — authoritative convention for nu/mt OXPHOS
  splits, per-complex splits, Pro/Anti apoptotic splits
- `09_cell_death_pathway_summary.R` — how cell_death_genes_consolidated
  is structured

Verify that `data/raw/from_myc_mouse/` contains all seven items listed
in CLAUDE.md (ortholog_table.rds, gene_sets_list.rds,
cell_death_genes_consolidated.rds, myc_signature_genesets.gmx,
felsher_integrative_signature.csv, mitocarta_pathways.csv, cell-death/).
If any is missing, STOP and tell me — do not proceed without them.

Verify that `data/raw/user_curated/` contains all three xlsx files.

Briefly confirm you have understood:
- The development workflow (Option A: you write/edit; I run in Positron;
  you do NOT auto-run Rscript on numbered pipeline scripts).
- The R coding rules (no `print(n=X)` after `head()`; explicit `dplyr::`;
  ASCII only; encoding-aware reads; etc.).
- The ortholog strategy (reuse cached biomaRt table; inner_join not
  deframe; expand one-to-many in human->mouse; exceptions for
  GS_metabolic and cell_death_genes_consolidated).
- The MitoCarta convention preservation requirement (nu/mt OXPHOS overall
  + per complex, Pro/Anti apoptotic split — read from
  `08_mitoPPS_analysis.R`).
- The nine functional categories and that the output is one master GMT
  PLUS nine category-stratified GMTs.

Then enter Plan Mode and produce a concrete implementation plan for
**Phase A and Phase B steps 3-7 only** (scripts 00 through 05, including
the new `05_load_myc_mouse_assets.R`). Do NOT plan steps 8-13, Phase C,
D, or E yet.

For each script, tell me:
- File path
- Packages it loads (or just `source(00_setup_packages.R)`)
- Input files / objects it depends on (and which `.rds` it consumes from
  `data/raw/from_myc_mouse/` or `results/`)
- Output `.rds` filenames and the shape of the saved object
- 3-5 sentence summary of approach (algorithm, edge cases, key decisions)
- Whether it ends with an `if (FALSE)` sandbox block and what's in it
- Which Category_Primary / Category labels the script's sets get

Non-negotiable constraints for the plan:

A) **Centralised ortholog mapping.** Every human->mouse or mouse->human
   conversion in any script goes through `human_to_mouse()` /
   `mouse_to_human()` defined in `03_ortholog_utilities.R`. Exceptions:
   GS_metabolic (use its built-in `mouse orthologs` sheet) and
   `cell_death_genes_consolidated.rds` (already MyGene+HomoloGene-mapped,
   do NOT remap). No script may roll its own lookup or replicate the
   sandbox `deframe()` pattern.

B) **Unit test for one-to-many handling.** `03_ortholog_utilities.R`
   must include a test in an `if (FALSE)` block asserting a known
   one-to-many human gene returns >= 2 mouse symbols from
   `human_to_mouse()`. Suggest a suitable test gene by inspecting the
   cached ortholog_table during planning (e.g. a histone cluster gene
   or other known multi-paralog case).

C) **Preserve MitoCarta conventions exactly.** Before writing
   `02_load_mitocarta.R`, read `docs/reference/myc_mouse/08_mitoPPS_analysis.R`
   to extract the exact nu/mt OXPHOS split logic, per-complex splits,
   and Pro/Anti apoptotic membership. If the regenerated sets differ
   from what's in that script, the existing script wins.

D) **MYC asset extraction.** `05_load_myc_mouse_assets.R` extracts ONLY
   the `MYC_*` entries from `gene_sets_list.rds`. The MitoCarta and
   Hallmark portions in that list are regenerated in steps 4 and 3
   respectively, so do not duplicate them. Cross-check that the Felsher
   integrative signature is present and non-empty.

E) **Two open decisions to address in your plan** (from PLAN.md §6):
   - D5: Where does METABRIC sit in the 9-category taxonomy?
   - D6: Tang non-apoptosis modalities — keep under `Apoptosis` Primary
     with sub-categories, or split off?

Stop after producing the plan. Do not write R code yet. I will review,
ask questions, and approve before you exit Plan Mode.

Pre-flight question for me before you start: do you want me to also
check the row count and column structure of `ortholog_table.rds` and
`cell_death_genes_consolidated.rds` (via a quick `Rscript -e` one-liner
that just prints `str()` and `dim()`) before producing the plan, so the
plan can reference actual columns rather than assumed ones? My
preference is yes — saves a round-trip later.
```

---

## After the plan comes back

- Review against PLAN.md and CLAUDE.md for drift.
- Confirm constraints A through D are referenced where relevant.
- Confirm a concrete test gene is suggested for constraint B.
- Confirm Category_Primary / Category mapping for each script is sane.
- Ask follow-up questions BEFORE approving — plan edits are cheaper than
  code edits.
- Once approved: exit Plan Mode (Shift+Tab); Claude Code writes
  `00_setup_packages.R` through `05_load_myc_mouse_assets.R`.
- Source each in Positron, inspect with the `if (FALSE)` sandbox blocks.
- Then resume with a new prompt for steps 06-09, then 10-14.
