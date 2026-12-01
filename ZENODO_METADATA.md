# Zenodo deposit — copy-paste metadata

Everything below is ready to paste into the Zenodo upload form. The only step that
needs a human is signing in and clicking *Publish*.

---

## Files to attach

From this package:

```
data/annotation_set.csv                 (1.5 MB, 17,608 rows)
data/per_site_classification_v2.csv     (1.2 MB, 17,608 rows)
data/per_dataset_forest.csv             (1 KB, 12 rows)
data/FIELD_DICTIONARY.md                (4 KB)
```

Optional but recommended: attach `figures/*.pdf` (the five figures) so the record
is self-contained.

Do **not** attach the manuscript itself; it is submitted separately.

---

## Form fields

**Upload type:** Dataset

**Title**

```
Per-site audit of indel misses in Clair3 v2.0.2 across 12 ONT and PacBio HiFi
configurations
```

**Authors**

```
Cui, Guogeng
Zu, Jian
```

(ORCID iDs if you have them; affiliation for both:
`Xi'an Jiaotong University, Xi'an, Shaanxi 710049, China`)

**Description** (paste as plain text; Zenodo renders basic HTML)

```
Per-site annotation of 17,608 baseline indel misses in Clair3 v2.0.2, covering 12
sample-chromosome configurations from four Genome in a Bottle individuals (11
Oxford Nanopore, one PacBio HiFi; 20-82x coverage; chromosomes 20, 21 and 22).

For every baseline false-negative indel we record
  (i)  whether the run placed a candidate window centred on the site, taken from
       the candidate BED that was supplied to the full-alignment stage;
  (ii) the resulting classification (not centre-judged, judged-reference, or
       judged-wrong allele);
  (iii) pileup genotype quality, pileup depth, homopolymer run length at the
       variant core, and signed indel length;
  (iv) the outcome of a controlled intervention in which one 34 bp candidate
       window centred on the true position was added and the full-alignment and
       merge stages were replayed with all other inputs fixed.

3,086 of the 17,608 sites (17.5%) had no candidate centre; the intervention
recovered 1,132 of them (36.68%). Of the 14,522 sites that already carried a
centre, 3 were recovered (0.02%), consistent with the intervention being a no-op
there.

The three tables are described in FIELD_DICTIONARY.md. Analysis code is archived
at the repository recorded under Related identifiers. All sequencing inputs are
public GIAB reference materials.
```

**Keywords** (one per line; Zenodo splits on commas)

```
long-read sequencing, indel calling, Clair3, candidate selection, variant calling
audit, Oxford Nanopore, PacBio HiFi, Genome in a Bottle, benchmarking
```

**License:** Creative Commons Attribution 4.0 International (CC BY 4.0)

**Resource type:** Dataset

**Related identifiers**

| Relation | Identifier | Scheme |
|---|---|---|
| is supplement to | *(the manuscript DOI once assigned)* | DOI |
| is supplemented by | `https://github.com/<user>/indel-review-audit` `v1.0.0` | URL |

**Funding:** leave empty for now; add the NSFC grant when awarded.

---

## After publishing

Zenodo issues two DOIs:

- **Version DOI** — `10.5281/zenodo.NNNNNNN` for this exact upload
- **Concept DOI** — `10.5281/zenodo.MMMMMMM` resolving to the newest version

Use the **concept DOI** in the manuscript if you expect to update the record;
otherwise the version DOI is fine. Either way, note it down:

```
Data DOI:  10.5281/zenodo.24725790  (concept: 10.5281/zenodo.24725789)
Code:      v1.0.0  (commit fb690d5)
Record:    https://zenodo.org/record/24725790
```

---

## Then fill the manuscript

In `manuscript_v2.tex`, locate:

```latex
identifier are \TODO{data accession} and \TODO{code release}.
```

Replace with, for example:

```latex
identifier are 10.5281/zenodo.NNNNNNN and v1.0.0
  (\url{https://github.com/<user>/indel-review-audit}).
```

Then rebuild:

```
pdflatex manuscript_v2.tex
pdflatex manuscript_v2.tex
```

---

## Pushing the prepared repository

The `submission_package/` directory is already a git repository with a single
commit and an annotated tag:

```
commit 4b81170a73bfea54906ad533dddb6f4b6473ceb0
tag    v1.0.0
files  32
```

To publish it on GitHub:

```
cd submission_package
git remote add origin https://github.com/<user>/indel-review-audit.git
git push -u origin master
git push origin v1.0.0
```

If your default branch should be `main`, rename it first:

```
git branch -M main
git push -u origin main
git push origin v1.0.0
```

GitHub will then attach a source archive to the `v1.0.0` release, which is what
`code release` refers to. If you connect the repository to Zenodo before pushing
the tag, Zenodo archives the release automatically and mints a DOI for the code
as well — in that case the code identifier can be a DOI instead of a tag.

---

## Note on what could not be done here

Creating the Zenodo record and pushing to GitHub both require your accounts, so
they remain for you. Everything that could be prepared offline — the files, the
field dictionary, the licence files, the git history, the tag, and the metadata
text above — is done.
