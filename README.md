# proteomic-gwas-catalogue

An all-encompassing, continuously updated catalogue and interactive web application of published and preprint genome-wide association studies (GWAS) of proteins — built so researchers can quickly locate, evaluate, and harmonise summary statistics for meta-analysis, Mendelian randomisation (MR), and colocalisation.

**Current release:** `v0.1.21` (`2000-01-01` to `2026-11-25` curated: `305` studies [`202` published, `43` active preprints, `60` superseded preprints] across `456` strata [`365` active], `184` cohorts [`182` active], and `804,093` active protein-assay records covering `16,633` unique human proteins) · **Website:** https://mattlee821.github.io/proteomic-gwas-catalogue/

## Purpose & Scope

Protein GWAS are spread across dozens of papers, preprints, cohorts, proteomic platforms, biological fluids, and data repositories. Unlike static blog tables that edit entries in place or omit operational harmonisation metadata, this catalogue tracks every primary protein GWAS in a version-controlled, machine-readable repository deployed to **GitHub Pages** with **tagged GitHub Releases**:

- **All proteomic technologies:** SomaLogic (SomaScan 1.1k to 11k), Olink (Target 96 / SCALLOP to Explore HT 5k+), mass spectrometry (DIA/SWATH, TMT, nanoparticle-enriched MS), Alamar NULISAseq, and multiplex immunoassays (Luminex, ELISA/multiplex panels).
- **Preprints included:** bioRxiv, medRxiv (`10.1101/*` and `10.64898/*`), Research Square (`10.21203/*`), and Preprints.org (`10.20944/*`) preprints are tracked alongside peer-reviewed papers and linked cleanly via `superseded_by` once published.
- **No sample-size floor:** Captures everything from small-N tissue, pediatric, urine, cell-line, and CSF pQTL studies (`N < 100`) up to biobank-scale plasma studies (`N > 50,000`).
- **Operational readiness for downstream genetics:** Records multi-ancestry and sex-specific strata, genome build, *cis*-only vs genome-wide coverage, phenotype transformation and effect scale, signed EAF and indel encoding, cohort membership for overlap checking, and links to `GWASprocessing` YAML manifests.

## Pipeline: Search to Version Update

Each catalogue update combines automated multi-database search and open-access text/supplement extraction with **human review checkpoints** for paywalled papers, missing supplementary files, study metadata verification, and versioned releases (coloured to match the `AI-extracted` and `Human-reviewed` `CURATION` badges in the Catalogue):

<div align="center">

```mermaid
%%{init: {'themeVariables': {'fontSize': '15px'}, 'flowchart': {'wrappingWidth': 390, 'nodeSpacing': 28, 'rankSpacing': 44, 'subGraphTitleMargin': {'top': 12, 'bottom': 30}, 'padding': 14, 'curve': 'basis'}}}%%
flowchart TD
    S1["`**1. Literature & Preprint Search**
Query PubMed, Europe PMC, GWAS Catalog & citations`"]:::auto
    S2["`**2. Deduplicate & Screen**
Match preprints to papers; filter out secondary MR studies`"]:::auto
    S3["`**3. Automated Extraction**
Parse open-access text, supplements & summary-stat links`"]:::auto

    subgraph MANUAL["Human Review & Verification"]
        M1["`**4.1 Eligibility**
Confirm borderline study inclusions & exclusions`"]:::manual
        M2["`**4.2 Missing Files**
Download paywalled PDFs & supplementary tables`"]:::manual
        M3["`**4.3 Metadata Review**
Verify extracted study, cohort & assay details`"]:::manual
        M4["`**4.4 Recall Check**
Test completeness against positive-control studies`"]:::manual
    end

    S4["`**5. Validate & Update Website**
Check data schema, merge update & rebuild web tables`"]:::auto
    M5["`**6. Version Release**
Publish numbered catalogue release & data archive`"]:::manual

    S1 --> S2 --> S3
    S3 --> M1 & M2 & M3 & M4
    M1 & M2 & M3 & M4 --> S4
    S4 --> M5

    classDef auto fill:#f3e8ff,stroke:#c084fc,stroke-width:1.6px,color:#6b21a8
    classDef manual fill:#e0f2fe,stroke:#38bdf8,stroke-width:2px,color:#075985
    style MANUAL fill:#f0f9ff,stroke:#38bdf8,stroke-width:2px,stroke-dasharray: 6 4,color:#075985
```

</div>

- **Purple (`Automated / AI-extracted` — Steps 1–3 & 5):** Queries literature and preprint databases, links preprints to published journal articles, filters out secondary Mendelian randomisation studies, extracts metadata from open-access and downloaded files, validates `catalogue/*.tsv` schemas, and rebuilds the website.
- **Blue (`Human-reviewed` — Steps 4.1–4.4 & 6):** Human reviewer downloads gated PDFs/supplements for automated parsing (which remain `AI-extracted` unless a curatorial choice is required), resolves genuine Step 4 curatorial choices (marking only those studies `Human-reviewed` with a short inline `curation_note` such as `Strata check`), tests recall against positive-control studies, and publishes numbered releases.

## Repository & Storage Structure

- `catalogue/`: Canonical Git-tracked TSV tables (`studies.tsv`, `strata.tsv`, `cohort_membership.tsv`, `proteins_index.tsv`, `search_runs.tsv`, `candidate_queue.tsv`, `excluded_records.tsv`, `releases.tsv`, and `schema/sentinel_build_anchors.tsv`).
- `site/`: Quarto + Observable JS (`ojs`) static web application with five pages (and shared record-detail module `site/_shared_detail.qmd`):
  1. **Catalogue (`site/index.qmd`):** Top 6-card KPI summary row (`LAST UPDATED`, `STUDIES`, `UNIQUE COHORTS`, `UNIQUE PROTEINS`, `GENOME-WIDE DATA`, `RECORDS BY PLATFORM`), full-width 11-column filterable/paginated reference table (`AUTHOR`, `YEAR`, `COHORT`, `OVERLAP`, `POPULATION`, `SEX`, `N`, `SAMPLE`, `PLATFORM`, `ASSAY`, `DATA`) with click-to-expand synced 2-row detail panels (`STUDY | PHENOTYPE | GENETIC` + `OVERLAP | CURATION & OTHER`), full-table `.tsv` download, and a 2-panel summary figure (`Annual Protein GWAS Publications & Open Genome-Wide Availability` and `Cumulative Unique Cohorts & Population Records Over Time`).
  2. **Lookup (`site/lookup.qmd`):** Single 6-card top row combining a persistent-focus protein typeahead search box (by UniProt accession, gene symbol, or protein name) with 5 live protein KPI cards (`PROTEIN` incl. open genome-wide studies, `COHORTS & STUDIES`, `MAX N BY POPULATION`, `PLATFORMS`, `MATRICES & QTL FLAGS`), a synced 11-column expandable study table, and an interactive `Year × Sample Size` scatter plot.
  3. **Log (`site/log.qmd`):** Date-stamped search update log (newest at top) with inline-expandable run details and `preprint -> published` replacement tracking.
  4. **About (`site/about.qmd`) & Search Strategy (`site/search-strategy.qmd`):** Pipeline overview, flowchart, eligibility criteria, curation tiers, and full methodological history synced from `docs/methods.md` (`site/_methods_content.md`).
- `src/`: R and shell scripts:
  - `src/setup_quarto.sh`: Installs Quarto CLI into `~/.local/share/quarto` and `~/.local/bin/quarto` (outside OneDrive).
  - `src/validate_catalogue.R`: Validates primary/foreign keys, controlled vocabularies, `curation_note` rules, and positive-control blinding guardrails (enforced in CI).
  - `src/build_site_data.R`: Validates `catalogue/*.tsv` and compiles `site/data/catalogue.json`.
  - `src/run_literature_search.R` & `src/search/lexicons.R`: Multi-resource discovery engine (`v4.12`: PubMed POST, sharded Europe PMC journal + preprint `searchPOST` + `METHODS:` rescue + Stage B.5 PMC `xQTL` body verification, EBI GWAS Catalog REST v2, and 13-seed citation snowballing), graph deduplication, 4-tier preprint-to-published upgrade detector, and Two-Stage Dual-Axis (`P_score` vs `S_score`) triage scorer.
  - `src/apply_preprint_upgrades.R`: Links superseded preprints via `superseded_by`, inherits Step-4 `curation_note` provenance where applicable, and prunes redundant superseded-preprint rows from `catalogue/proteins_index.tsv`.
  - `src/extract_candidate_study.R` & `src/extract/*.R`: 4-tier cascading paper, polite `bioRxiv`/`medRxiv` `.full.pdf`, low-RSS zero-DOM supplementary `.xlsx`/`.docx`/BioC, repository access-gate preflight, sentinel `rsID` coordinate genome-build resolver, atomic field provenance, and `NEEDS_MANUAL_REVIEW` escalation generator.
  - `src/evaluate_positive_controls.R`: Strictly air-gapped post-hoc evaluator (`--mode blinded-summary`) for testing recall and triage survival against `data/positive_controls.tsv` (gitignored).
- **Workspace Rules (Git-tracked in root):**
  - [`AGENT.md`](AGENT.md): Mandatory project rules (`bioRxiv`/`medRxiv` `.full.pdf` retrieval & zero anti-bot bypass, `"start next search"` date-window rule, `v0.X.Y` release versioning, and `Human-reviewed` vs `AI-extracted` + `curation_note` criteria).
- **Local / Gitignored Working Directories (mirrored between OneDrive `~/research/proteomic-gwas-catalogue` and `/Volumes/drive1/research/proteomic-gwas-catalogue`):**
  - `data/`: Holds the strictly air-gapped benchmark file `data/positive_controls.tsv` (`149` controls) and `data/positive-controls/` reference snapshots (**never** tracked in Git, **never** read by search scripts or agents).
  - `analysis/`: Holds all 12 period folders (`period-1-2000-2015/` through `period-12-2026/`, each containing `search_report.md`, raw search dumps, evaluation summaries, and `manual_downloads/{full_text,supplements}/`), plus `search-benchmark-2025/` and `search-benchmark-2025-round2/`.
  - `docs/`: Local strategy/method documents (`docs/methods.md`, `docs/search_report_template.md`, `docs/search_and_extraction_strategy.md`). Note: when updating `docs/methods.md`, also sync its body to `site/_methods_content.md` so CI can render `site/search-strategy.qmd`.
- `.github/`:
  - `workflows/scheduled-search.yml`: PR-gated search + 4-tier staging pipeline (cron paused while searches are triggered interactively; manual `workflow_dispatch` supports targeted `--verify-pmids` tests and date-window scans).
  - `workflows/validate-and-deploy.yml`: Validates `catalogue/*.tsv`, builds `site/data/catalogue.json`, renders `site/`, and deploys automatically to GitHub Pages on every push to `main`.
  - `workflows/release-catalogue.yml`: Tag/manual-triggered workflow publishing versioned TSV/JSON snapshots and `SHA256SUMS` as a GitHub Release only when a `v*` tag is pushed or dispatched.
  - `ISSUE_TEMPLATE/`: Structured forms for community submissions and study updates.

## Quick Start

```bash
# 1. Validate canonical catalogue TSVs & air-gap guardrails
Rscript src/validate_catalogue.R

# 2. Rebuild compiled JSON bundle & launch local interactive website preview (Ctrl+C to stop)
Rscript src/build_site_data.R && ~/.local/bin/quarto preview site

# 3. Targeted 2-paper verification of search + 4-tier extraction (no broad search)
Rscript src/run_literature_search.R --verify-pmids 37794186,34857953 --out-dir output/verify
Rscript src/extract_candidate_study.R --queue-file output/verify/candidate_queue_preview.tsv --batch-pending --out-dir output/verify/staging

# 4. Evaluate search recall & triage survival against the blinded positive-control table
Rscript src/evaluate_positive_controls.R --controls data/positive_controls.tsv --dump <path/to/search_dump.tsv> --mode blinded-summary
```

## Git

- **Remote & Default Branch:** `origin` -> `https://github.com/mattlee821/proteomic-gwas-catalogue.git`, default branch `main` (commit identity: `mattlee821 <30179533+mattlee821@users.noreply.github.com>`).
- **Deployments vs Releases:**
  - Pushing or merging into `main` automatically runs `.github/workflows/validate-and-deploy.yml` (runs `src/validate_catalogue.R`, builds `site/data/catalogue.json`, renders Quarto, and deploys to GitHub Pages) **without** creating a GitHub Release.
  - GitHub Releases (`.github/workflows/release-catalogue.yml`) run **only** when an explicit `v*` tag is pushed (or dispatched manually) after updating `catalogue/releases.tsv`. Only cut a release when requested or at Stage 3 sign-off of a search period.
- **Release Versioning Rule (`v0.X.Y` — Strict Consecutive `+1` Integers per [`AGENT.md`](AGENT.md)):**
  - **New literature search periods bump `X` by `+1` and reset `Y` to `0` (`v0.(X+1).0`):** The next search period after `v0.1.21` will be **`v0.2.0`**, followed by `v0.3.0`, ..., `v0.9.0`, `v0.10.0`, `v0.11.0` (never skipping integers or jumping by 10s).
  - **Non-search releases bump `Y` by `+1` (`v0.X.(Y+1)`):** Website, schema, documentation, or metadata releases outside a literature search keep `X` unchanged and increment `Y` by `+1` (e.g., `v0.1.21 -> v0.1.22`, or `v0.2.0 -> v0.2.1`).
- **Branching Conventions:**
  - Develop each new search period on a dedicated branch `search/<period-slug>` (historical completed branches: `search/up-to-2015`, `search/2016` through `search/2026`), curation/schema updates on `curation/<topic>` (e.g., `curation/human-reviewed-criteria`), and UI changes on feature branches (e.g., `site-changes`). Merge to `main` via `--no-ff` only after `Rscript src/validate_catalogue.R` and Quarto rendering pass and human sign-off is complete.
- **`.gitignore` & File-Size Boundaries:**
  - **Never stage or commit** `data/` (especially `data/positive_controls.tsv`), `analysis/`, `docs/`, `log/`, `export/`, `output/`, `released/`, `site/_site/`, `site/.quarto/`, `site/data/`, `.env`, `server.env`, or any binary/individual-level data files (`*.rds`, `*.parquet`, `*.bgen`, `*.vcf.gz`, etc.).
  - **GitHub `100 MB` file limit watchpoint:** `catalogue/proteins_index.tsv` is currently `88.95 MB` (`84.83 MiB`). Keep it **`< 95 MB`** (pruning superseded preprints via `src/apply_preprint_upgrades.R`); if future growth approaches `95 MB`, shard `proteins_index.tsv` into multi-part TSVs rather than using Git LFS.
  - **Multi-machine hygiene:** Always `git pull --ff-only origin main` before starting work, push after committing, **never** work on the project from two computers simultaneously, and **never** create symlinks inside `~/research` (OneDrive cannot sync symlinks and `/Volumes/drive1` is exFAT).

## Agent History

This project was designed, benchmarked, and curated end-to-end across `2000-01-01` to `2026-11-25` through iterative multi-agent engineering and human curatorial review (full methodological log in [`site/_methods_content.md`](site/_methods_content.md) / local `docs/methods.md`):

1. **Search & Extraction Engineering (`v0` -> `v4.0`):** Evolved from a single-query Europe PMC prototype (`v0`) through live benchmark validation on `Sun 2023` (`PMID: 37794186`) and `Ferkingstad 2021` (`PMID: 34857953`) (`v1.0`), adversarial peer review & zero-DOM `< 300 MB` `.xlsx` supplement streaming + sentinel-`rsID` genome-build resolution (`v2.0`), and two rounds of blinded dual-agent replication on the full `2025` literature (`v3.0` -> `v4.0`), converging at Cohen's $\kappa = 0.962$ (`98.0%–99.9%` capture-recapture sensitivity and `100.0%` precision / `0` false positives across `58` verified 2025 works).
2. **Complete Historical & Contemporary Curation (`Periods 1–12`, `v4.1` -> `v4.12`, `v0.1.0` -> `v0.1.20`):** Executed 12 sequential, non-overlapping search periods from `2000-01-01` through `2026-11-25` (`run_20261119_1904` through `run_20261126_1920`), verifying `100%` of included studies from full text and available supplements, automatically tracking `60` `Preprint -> Published` upgrades (`43` preprints currently active), and achieving **`145 / 149` (`97.32%`) blinded discovery recall** (`17 / 17 = 100.00%` on `2024–2026`) and **`145 / 145` (`100.00%`) conditional triage survival** against the air-gapped positive-control benchmark (`data/positive_controls.tsv`).
3. **Governance, Curation Provenance & UI Polish (`AGENT.md`, `v0.1.21`):**
   - Established strict [`AGENT.md`](AGENT.md) rules for polite `bioRxiv`/`medRxiv` `.full.pdf` retrieval (`>= 3.0 s` spacing, magic-header & BioStudies `S-EPMC*` authenticity checks, zero anti-bot/paywall bypass), complete-day search end dates (`until_date = implementation_run_date - 1 day`), the `"start next search"` trigger (`date_from = most_recent_run_date = 2026-11-26`), and consecutive `v0.X.Y` release versioning.
   - Scoped `curation_tier = "Human-reviewed"` strictly to studies where Step 4 (`Section 4` of `search_report.md`) required an explicit human curatorial choice (or inherited published upgrades), adding a mandatory concise `curation_note` (`95` `Human-reviewed`, `210` `AI-extracted`).
   - Redesigned the `Catalogue` and `Lookup` UI: removed all floating code-copy clipboard icons, replaced top hero banners with 6-card KPI rows (putting the persistent-focus protein search box in Box 1 on `Lookup`), unified the expandable 2-row study dropdown in `site/_shared_detail.qmd`, and added the 2-panel Catalogue summary figure.
4. **Ongoing Incremental Curation (`Period 13+`):**
   - All historical sweeps through `2026-11-25` are finished. Going forward, run incremental `"start next search"` updates starting from **`2026-11-26`** (`-> v0.2.0`), continue monitoring the `43` active preprints for journal publication, keep `catalogue/proteins_index.tsv` below `< 95 MB` (`84.83 MiB` currently), and keep OneDrive and `/Volumes/drive1/research/proteomic-gwas-catalogue` mirrored.

## License & Citation

- **Curated Data (`catalogue/`):** [Creative Commons Attribution 4.0 International (CC BY 4.0)](LICENSE)
- **Source Code & Website (`src/`, `site/`, `.github/`):** [MIT License](LICENSE)
- **Citation:** Metadata is provided in [`CITATION.cff`](CITATION.cff); please also cite the underlying primary protein GWAS studies when using their summary statistics.
