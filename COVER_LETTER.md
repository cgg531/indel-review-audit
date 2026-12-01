# Cover letter (draft)

> Adapt the bracketed fields. Sign as the corresponding author or have the
> supervisor sign.

---

Guogeng Cui
Xi'an Jiaotong University
Xi'an, Shaanxi 710049, China
[email]

[date]

The Editor
*BMC Bioinformatics*

Dear Editor,

We submit our manuscript **"Missed indels in a two-stage long-read variant
caller: candidate centring, review cost, and a targeted PEPPER experiment"** for
consideration as a Research Article.

**What the paper does.** Two-stage long-read callers screen all positions with a
pileup model and forward a subset to a slower full-alignment model, so the second
stage evaluates only the positions it is given. We audited this gate at the level
of individual sites. For all 17,608 baseline indel misses across 12 GIAB
configurations we recorded, from the candidate BED itself, whether the run had
placed a candidate centre on the site; we then added one window at the true
position and replayed the full-alignment and merge stages with every other input
fixed.

**What we find.** 3,086 misses (17.5%) never received a candidate centre.
Injecting one recovered 1,132 of them (36.68%, cluster-bootstrap CI
33.06–40.14%), whereas the 14,522 sites that already carried a centre yielded 3
recoveries (0.02%) — the expected no-op. Shifting a centre by a single base
reduces full-alignment output by 99%. Four local features carry almost no
univariate signal (AUC 0.468–0.547), so there is no cheap way to route review
selectively; the only available lever is review volume, which we cost at about
221 additional reference-call reviews per recovered indel for a gain of 0.61 F1
points on the best-performing dataset and a loss on the worst.

**Why we think it fits the journal.** The result is an audit rather than a new
method: it converts a documented architectural behaviour into an incidence, a
mechanism and a cost boundary, and it separates it from the dominant failure
mode — the 64.7% of misses that were reviewed and assigned the wrong allele.
The per-site annotation set is released with the paper so that others can repeat
the classification on their own runs. We state plainly that we do not claim
priority for the mechanism, which has been reported operationally before.

**Declarations.** The manuscript is not under consideration elsewhere. All
authors have approved the submission. The authors declare no competing
interests. All sequencing data are public GIAB reference materials; no ethics
approval was required. The per-site tables and analysis code are deposited at
[data DOI] and [code release].

We would be glad to suggest reviewers on request.

Yours sincerely,

Guogeng Cui (on behalf of both authors)
Jian Zu, corresponding author
Xi'an Jiaotong University

---

## Notes for adapting

- If you submit to *BMC Genomics* instead, change the journal name and add one
  sentence explaining why a genomics audience would care.
- Do not paste the abstract verbatim; the letter summarises, the manuscript
  abstracts.
- If the supervisor prefers to sign, move the signature block accordingly.
- Suggested reviewers: pick 3–5 people working on long-read variant calling or
  benchmarking who are not collaborators; include institutional e-mails.
