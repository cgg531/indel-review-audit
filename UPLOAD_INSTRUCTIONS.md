# Upload instructions (Zenodo + GitHub)

The manuscript currently contains two placeholders that must be replaced with
real identifiers before submission:

```
identifier are \TODO{data accession} and \TODO{code release}.
```

You cannot submit without them: BMC checks data availability at the editorial
stage.

---

## Step 1 — GitHub repository (gives you the code release identifier)

1. Create a public repository, e.g. `indel-review-audit`.
2. Copy the contents of `code/` into it, plus `data/FIELD_DICTIONARY.md` and a
   top-level `README.md` (a draft is included at the root of this package).
3. Commit, then create a release tagged `v1.0.0`.
4. GitHub shows a DOI-ready archive under *Releases*. If you prefer Zenodo to
   mint the DOI, connect the repository in Zenodo (Settings → GitHub) before
   tagging; Zenodo then archives the tag automatically and issues a DOI.

The tag name is what goes into `\TODO{code release}` — e.g. `v1.0.0`.

---

## Step 2 — Zenodo deposit (gives you the data accession)

1. Sign in at <https://zenodo.org> with ORCID or GitHub.
2. *New upload*. Files to attach:
   - `data/annotation_set.csv`
   - `data/per_site_classification_v2.csv`
   - `data/per_dataset_forest.csv`
   - `data/FIELD_DICTIONARY.md`
   - optionally the `figures/` directory and the code archive
3. Metadata:
   - **Title:** Per-site audit of indel misses in Clair3 v2.0.2 across 12
     ONT and PacBio HiFi configurations
   - **Authors:** Guogeng Cui; Jian Zu
   - **Description:** use the abstract of the manuscript, plus one sentence
     stating what the table contains.
   - **Keywords:** long-read sequencing; indel calling; Clair3; candidate
     selection; variant calling audit
   - **License:** CC BY 4.0 (data) — check with your institution first.
4. Publish. Zenodo issues a DOI of the form `10.5281/zenodo.XXXXXXX`.
5. Use the **concept DOI** (the one without a version suffix) in the manuscript
   if you expect to update the record; otherwise the version DOI is fine.

---

## Step 3 — Fill the two placeholders

In `manuscript_v2.tex`:

```latex
identifier are \TODO{data accession} and \TODO{code release}.
```

becomes, for example:

```latex
identifier are 10.5281/zenodo.XXXXXXX and v1.0.0
  (\url{https://github.com/<user>/indel-review-audit}).
```

Also fill `\TODO{email address}` in the author block with the corresponding
author's institutional e-mail (BMC requires it).

---

## Step 4 — Rebuild the PDF

```
pdflatex manuscript_v2.tex
pdflatex manuscript_v2.tex
```

---

## What BMC requires at submission

| Item | Status here |
|---|---|
| Manuscript (single PDF) | `manuscript_v2.pdf` |
| Figures as separate files | `figures/Figure1–5.png` (300 dpi) — BMC accepts PNG; PDF also included |
| Structured abstract | done |
| Declarations section | done (ethics, consent, availability, competing interests, funding, contributions, acknowledgements) |
| Data availability statement with identifiers | **pending the two DOIs above** |
| Cover letter | draft in `COVER_LETTER.md` |
| Suggested reviewers | you must supply 3–5 names; do not use recent collaborators |

---

## Checklist before pressing submit

- [ ] `annotation_set.csv` uploaded and DOI obtained
- [ ] code repository tagged, identifier recorded
- [ ] both placeholders replaced in the `.tex` and the PDF rebuilt
- [ ] corresponding-author e-mail filled in
- [ ] funding statement confirmed with the supervisor (currently "no specific funding")
- [ ] author list and order confirmed with the supervisor
- [ ] all 16 references spot-checked against the published records
- [ ] cover letter adapted with the journal name and the supervisor's signature
