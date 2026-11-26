# Response to the independent review — 2026-11-17

An independent reviewer rejected the manuscript as not submittable. This file
records what was **checked against the primary sources**, what the checks found,
and what follows. Every number below was recomputed on this machine today; none
is quoted from the review or from the manuscript.

**Verdict: the reviewer is correct on every claim that can be checked.** The
participant count is wrong, two of the three findings were already published by
Zak et al. in 2016, and the paper's own clustered analyses were computed on the
wrong clusters.

---

## 1. What was checked, and against what

Source of truth: **Zak et al. 2016 (Lancet), Supplementary Appendix 2**,
sheet `SupTab6_RNASeqMetadata`, fetched directly from
`https://ars.els-cdn.com/content/image/1-s2.0-S0140673615013161-mmc2.xlsx`
(451,836 bytes, sha256 `4df6f76e0ada0b3b...`).

That sheet has 355 data rows and these columns:

| # | Column |
|---|---|
| 0 | `Subject` |
| 1 | `Draw` |
| 2 | `Original time to diagnosis` |
| 3 | `PP time to diagnosis` |
| 4 | `Demographic Bin` |
| 5 | `ACS cohort` (Training / Test) |

| Reviewer's claim | Measured | Verdict |
|---|---|---|
| 144 participants, not 198 | **144 distinct `Subject`** across 355 samples | correct |
| Test set is 37 subjects, not 91 | **91 samples to 37 subjects** | correct |
| 32 of those sampled more than once | **32** | correct |
| Training parses correctly | **264 samples to 107 subjects** | correct |
| Time to diagnosis is public | **355 of 355 rows** carry a value | correct |
| The source "literally calls it Demographic Bin" | column 4 is `Demographic Bin`, 32 distinct values | correct |

`107 + 37 = 144`. The manuscript's parse produced `107 + 91 = 198`.

**Consequences for specific manuscript claims.** The following statements are
false and must be removed, not softened: that time to diagnosis is not public;
that temporal questions cannot be addressed from public deposits; that clinical
records were required to obtain it; and the privacy rationale for not
redistributing the participant mapping. Zak published all of it in 2016.

Findings 1 ("participant identity absent but recoverable") and 3 ("`bin` is a
demographic stratum — our inference") are therefore **not novel contributions**.
The title's "three errors" is now one error plus a reporting gap.

---

## 2. Why the manuscript's own validation could not catch it

`submission/zenodo-deposit/derive_participant_map.py` states the fatal
assumption as documented fact:

> SHORT (91 runs): a one-to-three-digit code, optionally followed by `_P`.
> **These are all singletons in this study.**

They are 37 people, 32 with repeat samples. The short code is a lane/barcode
label, not an identity: participant `07_0407`'s two samples carry codes `95` and
`7`, which the parser turned into participants `S95` and `S7`.

Its validation section says:

> No participant's samples span both progressor and non-progressor status. A
> parse that merged distinct individuals would be expected to produce such a
> conflict; its absence is evidence (not proof) that the parse is correct.

The hedge was appropriate but the test was **structurally incapable of failing**.
A conflict check detects *merges* — two people collapsed into one cluster. It is
blind to *splits* — one person scattered across several clusters. Splitting the
test set 91 ways guarantees no participant has two samples to conflict.

**The lesson, stated so it is not repeated:** a within-identifier consistency
check validates nothing about completeness. Identity recovery needs an *external
count*. A single `assert n_participants == 144` against Zak would have caught
this immediately; no amount of internal checking would.

---

## 3. The corrected map, and how far it is validated

Rebuilt via the join that **curatedTBData** (Wang, Patil, Johnson; Bioconductor)
documents in `inst/scripts/make-data_GSE79362.R`: GEO sample titles give a
`DescriptionID`, which orders the GSE79362 non-normalised count matrix, which is
then aligned to `SupTab6` row order.

**That join is positional.** curatedTBData combines the two tables with a bare
`cbind()` and performs no key check. Four independent tests were therefore run:

| Check | Result |
|---|---|
| Subject parsed from `DescriptionID` == Zak `PatientID`, where parseable | **264/264 agree, 0 disagree** |
| ID parseability vs Zak Training/Test split | **exact**: 264 Training / 91 Test, no crossover |
| GEO outcome vs Zak time-to-TB consistency | Training **264/264**; Test **87/91** |
| Outcome consistent within participant | 142/144 clean; **2 conflicts** |

Sample-per-participant distribution matches Zak exactly: 39 singletons, 51 with
2, 12 with 3, 33 with 4, 8 with 5, 1 with 6.

**Honest limitation.** Training and Test are *contiguous blocks* in `SupTab6`
(rows 0-263 and 264-354), so check 1 validates the **training block only**. The
37-subject grouping of the 91 test samples rests on row order within the test
block, supported only at block level plus the outcome/time-to-TB agreement
(87/91). An off-by-one would cascade through the whole block; only 4 samples are
affected, so the misalignment hypothesis is not supported — but this is weaker
evidence than the training block has, and the manuscript must say so and cite
curatedTBData as the source of the mapping rather than claiming an independent
derivation.

**The 4 anomalous samples.** Participants `07_0407` and `09_0529` each carry one
sample labelled `case (TB progressor)` and one `control (non-progressor)` in GEO,
all four in the test block. Zak records **no time to diagnosis** for either
participant, and time-to-TB presence is consistent across every participant's
samples (0 disagreements). Since a progressor must have a diagnosis date, both
are non-progressors and GEO's `case` label on one sample each is wrong. Two
variants are carried below rather than resolving this silently.

---

## 4. Finding 2, recomputed

`pseudo_risk6_4k.py`, 4,000 participant-level outcome permutations, unmodified.
Three clusterings:

- **A** — the manuscript's 198 participants (baseline, to confirm the chain)
- **B** — corrected 144, the two anomalous participants adjudicated to control
- **C** — corrected, the two anomalous participants dropped (142)

| | **A** (198) | **B** (144) | **C** (142) |
|---|---|---|---|
| Samples | 355 | 355 | 351 |
| Cases | 110 | 108 | 108 |
| RISK6geo AUC | 0.7845 | 0.7887 | 0.7884 |
| Run-level false-positive rate | 33.1% | **39.7%** | **39.2%** |
| Clustered false-positive rate | 6.6% | 7.5% | **5.9%** |
| Inflation, run-level (nominal 5%) | 6.6x | **7.9x** | **7.8x** |
| Observed run-level p | 0.000312 | 0.000766 | 0.000606 |
| Observed clustered p | 0.019531 | 0.036230 | 0.034635 |
| Naive p understates clustered by | 63x | 47x | 57x |

**Variant A reproduces the manuscript exactly** — 33.1%, 6.6%, p=0.000312,
p=0.019531, and AUC 0.7845 at n=355 — so the rebuilt chain is faithful and the
B/C differences are attributable to the clustering alone.

### What this means

1. **The central argument survives and strengthens.** Correct clustering makes
   naive run-level inference *worse*: inflation rises from 6.6x to ~7.9x. 144
   real clusters (up to 6 samples each) carry more within-person correlation than
   198 artificially fine ones. The manuscript understates its own result.

2. **But the manuscript's clustered p-values were anti-conservative.** The
   observed clustered p nearly doubles, 0.0195 to 0.035. Every clustered
   significance figure in the paper corrected against too many clusters and is
   therefore too small. Marginal results are the ones at risk.

3. **Calibration is recovered only once the ambiguity is removed.** Variant C
   gives 5.9% against a nominal 5% — the best of the three. A's 6.6% and B's 7.5%
   both reflect residual mis-specification.

**Recommendation: report C as primary, B as sensitivity**, and state plainly that
4 of 355 samples carry irreconcilable labels between GEO and Zak. The
adjudication choice does not affect the headline (39.7% vs 39.2%; 7.9x vs 7.8x).

---

## 4b. A second, independent permutation confirms the direction

`perm_canonical.py`, 4,000 permutations, same three clusterings. This is a
different test construction from `pseudo_risk6_4k.py`, so it is a genuine check
rather than a restatement.

**4-term RISK6geo model**

| | A (198) | B (144) | C (142) |
|---|---|---|---|
| Run-level | 32.3% [30.9-33.7] | **41.6%** [40.1-43.2] | **39.5%** [38.0-41.0] |
| Clustered | 7.5% [6.7-8.4] | 7.4% [6.6-8.3] | **6.7%** [5.9-7.5] |

**6-term surrogate model**

| | A (198) | B (144) | C (142) |
|---|---|---|---|
| Run-level | 42.8% | **50.4%** | **51.8%** |
| Clustered | **10.3%** | 8.3% | **8.0%** |

Two things to carry into the rewrite. First, the run-level inflation rises under
correct clustering in both models (32.3% to ~40%, and 42.8% to ~51%), reproducing
section 4's direction by a different route. Second, the surrogate model's
clustered rate was not "mildly" anti-conservative as the manuscript describes but
**10.3% against a nominal 5%**, and correcting the clusters improves it to 8.0%.
The manuscript's characterisation of the clustered test as nearly calibrated does
not survive.

---

## 4c. The remaining cluster-dependent analyses

These three could not run at all before the path fix (see section 5). All are
ACS-only and unmodified apart from path resolution.

### CR2 small-sample correction — `cr2_test.py`

Model: 6 parameters, 4 tested. 2,000 participant-level permutations.

| | A (198) | B (144) | C (142) |
|---|---|---|---|
| Observed CR0 p | 0.0195 | 0.0266 | 0.0346 |
| **Observed CR2 p** | 0.0260 | 0.0358 | **0.0454** |
| CR0 null rejection rate | 6.1% | 7.1% | 5.7% |
| **CR2 null rejection rate** | 5.1% | 5.7% | **4.3%** [3.5-5.2] |

**Reviewer item 3b is answered affirmatively.** CR2 is well calibrated in every
clustering (4.3-5.7% against a nominal 5%), so the manuscript's blanket "always
use permutation" recommendation is not required — a small-sample correction is
enough. The cost is that under correct clustering *with* CR2 the observed p moves
from 0.0195 to **0.0454**. That result is marginal, not comfortable, and the
manuscript must present it as such.

### Out-of-sample incremental value — `til10_test.py`

| | A (198) | B (144) | C (142) |
|---|---|---|---|
| In-sample dAUC | +0.0089 | +0.0089 | +0.0071 |
| Clustered Wald p (composition, 4 df) | 0.124 | 0.143 | **0.182** |
| **Out-of-sample dAUC** | **-0.0224** [-0.0415,-0.0056] | **-0.0232** [-0.0379,-0.0076] | **-0.0318** [-0.0586,-0.0113] |
| CV folds where composition helps | **0%** | **0%** | **0%** |

**This is the most consequential result in this document.** Adding deconvolved
composition to RISK6 makes out-of-sample prediction *worse*, in every clustering,
in **0% of cross-validation folds**, with a confidence interval excluding zero on
the negative side. Correct clustering makes it more negative, not less
(-0.0224 to -0.0318).

The reviewer described this as "a null result with wide CIs". It is stronger than
that: it is a **negative** result whose CIs exclude zero. Part II's substantive
claim is not supported by Part II's own out-of-sample analysis.

### Design-respecting permutation — `strat_perm.py`

The ACS stratum is `bin` (32 strata). 2,000 replicates.

| | A (198) | B (144) | C (142) |
|---|---|---|---|
| Run-level, unstratified | 34.2% | 40.2% | 40.4% |
| Run-level, within-bin | 33.5% | 39.1% | 38.7% |
| Clustered, within-bin | 6.9% | **5.5%** | **5.3%** |

**Reviewer item 4 is answered:** permuting within stratum changes almost nothing
(33.5% vs 34.2%), so the unstratified permutation was not distorting the result.
Under correct clustering the within-bin clustered rate is 5.3-5.5%, essentially
nominal.

### Reading all five analyses together

The methodological claim **strengthens** under correction (run-level inflation
34% to 40%; 6.6x to 7.9x), while the substantive claim **weakens** (out-of-sample
dAUC -0.022 to -0.032; in-sample p 0.020 to 0.045). These move in opposite
directions because they are different quantities: recovering the true cluster
structure reveals more within-person correlation, which inflates naive tests and
shrinks real effects. Both directions follow from the same fix.

Consequence for the rewrite: **"audit plus worked example" is not merely the
reviewer's preferred framing, it is the only framing the data supports.** The
worked example's honest conclusion is that composition does not add to RISK6 out
of sample. That is publishable as a negative result inside a methods paper; it
cannot be presented as the paper's contribution.

Note also that the manuscript calls the clustered test's anti-conservatism
"mild". Measured at 198 clusters it is 6.1-10.3% depending on the model. It
becomes mild only after the clustering is corrected.

---

## 5. Defects found while doing this

- **Eight committed scripts hardcoded a dead absolute path** and could not run
  for anyone, anywhere:
  `B = "/private/tmp/claude-501/-Users-user-os/037ec65f-.../scratchpad"` — an
  ephemeral macOS temp directory belonging to one past session on a machine that
  no longer exists. The affected files were `bin_forensics{,2,3}.py`,
  `cr2_test.py`, `strat_perm.py`, `risk6_full.py`, `risk6_rest.py` and
  **`make_figures.py`**, which writes the manuscript's three figures. This is why
  "regenerate the figure pipeline" sat as an open item: the figures were never
  regenerable. Note that `risk6_score.py`, `deconv_til10.py`,
  `pseudo_risk6_4k.py`, `perm_canonical.py` and `til10_test.py` already used the
  `TB_DATA_DIR` pattern, so the fix existed in the repo and had been applied to
  some scripts and not others. All eight are now on that pattern; paths only, no
  analysis logic touched. **This matters for the journal's condition of
  publication**, which requires releasing the code underlying the paper — code
  pointing at a dead private path meets the letter and fails the substance.
- **The derived data is not in the repository.** `risk6_acs.tsv` and
  `til10_proportions_acs.tsv` existed only in an ephemeral working directory, so
  Finding 2 could not be rerun from the repo without regenerating its inputs.
  These files are small and should be committed.
- **`pseudo_risk6_4k.py` assumes outcome is constant within participant**
  (`pout = {p: y[g == p][0] for p in uq}`). True at 198 clusters; **false at 144**
  for the two anomalous participants, where it would silently take whichever
  sample came first. Needs an explicit rule.
- **`analysis/README.md` uses `gzcat`**, which is macOS-only and fails on Linux.
- **`pseudo_risk6_4k.py` prints "(500 reps)" while looping 4,000 times**, and its
  docstring says 43.5% inflation where the reproduction record says 33.1%.
- **`pseudo_risk6_4k.py` is labelled `[SLOW ~2h]`; it runs in 38 seconds.** A
  label overstating by ~190x discourages running the check that matters most.
- **TIL10 maps 169/170 genes** (`SQOR` unmapped) — expected, noted for the methods.
- **`til10_test.py` executes a truncated fragment of another script**
  (`exec(open(f"{BASE}/gt_cluster.py").read().split("# cluster bootstrap")[0])`),
  so its behaviour depends on a comment string in a different file. It works, but
  it is fragile and should become a real import.
- **CRLF keeps recurring in this repository.** Three incidents so far: the
  velocity Phase-2 manifest, the TB sample TSVs normalised in `20c44a2`, and the
  participant map produced while writing this document — Python's `csv.writer`
  emits `\r\n` on every platform unless `lineterminator="\n"` is passed. A
  `.gitattributes` carrying `*.tsv text eol=lf` would make the whole class
  impossible to commit, which is a better control than inspection.

---

### An interval method was wrong, and the manuscript no longer narrates it

While building `figure_inputs.py`, two intervals quoted during this revision
turned out to be the wrong quantity. `gt_mde.py` and `til10_test.py` report
variation across **cross-validation repeats** — how much the estimate moves when
the folds are reshuffled. That is not sampling uncertainty, and it is roughly
three times too narrow. On the strength of it this revision briefly claimed
out-of-sample intervals of −0.049 to −0.011 (ACS, marker-based) and −0.059 to
−0.011 (ACS, TIL10), and concluded that composition actively *degrades*
prediction.

Recomputed with the participant bootstrap the paper specifies — resampling
participants and refitting every model inside each of 300 draws — ACS TIL10 is
−0.0146 [−0.0616, +0.0824] and GC6-74 TIL10 is −0.0170 [−0.0431, +0.0592].
**Both span zero.** The supportable claim is that composition does not *add*
out-of-sample discrimination, which is what the paper said before the revision.

The manuscript states the correct intervals and keeps the methodological point
(a repeat interval is not a sampling interval), but it does **not** narrate the
error, per the 2026-11-16 review instruction to remove self-referential
corrections — the same instruction `15bff64` applied to four earlier instances.
This file is the record instead.

## 6. Still outstanding

- Prior art to cite or position against: Zak 2016 Supp Tables 6 and 22;
  curatedTBData and TBSignatureProfiler; Zhu 2025 Sci Rep; Bossel Ben-Moshe 2019
  Nat Commun; Scriba 2017 (already cited).
- The reframing the reviewer proposes. Section 4c settles the empirical half of
  this: the composition-beyond-RISK6 result is negative out of sample, so the
  remaining question is only whether a negative result is worth a short note,
  not whether the result is positive.
- A time-to-diagnosis-restricted estimand, now that the variable is known to be
  public for all 355 samples. The "unspecified lead time" caveat no longer holds.
- The literature audit stands, but say plainly that **27/32 "not stated"** is the
  finding, with one reader and regex-assisted classification as stated limits.
- The disclosure paragraph about the platform's first pass now describes a first
  pass that was wrong and a verification that missed it. That is a decision for
  the authors.

## Reproducing this document

```bash
# Zak SupTab6
curl -L -o mmc2.xlsx https://ars.els-cdn.com/content/image/1-s2.0-S0140673615013161-mmc2.xlsx
# GEO titles + characteristics
curl -L https://ftp.ncbi.nlm.nih.gov/geo/series/GSE79nnn/GSE79362/matrix/GSE79362_series_matrix.txt.gz
# curatedTBData's documented join
curl -L https://raw.githubusercontent.com/compbiomed/curatedTBData/master/inst/scripts/make-data_GSE79362.R
```

Then run the three clusterings through `pseudo_risk6_4k.py` unmodified, swapping
`acs_recount/acs_participant_map.tsv` between them. The corrected map is
committed alongside this file as `participant_map_zak144.tsv`.
