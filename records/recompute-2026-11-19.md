# The 2026-11-19 recompute: the outstanding cells, and two defects found on the way

## What this run was for

The editorial review of 2026-11-19 left four cells of the manuscript marked
`[RECOMPUTE]` and three claims resting on compute that had not been done. This record
covers the run that closed them. It also covers two defects the run uncovered, either of
which would have made its results worthless if it had not been caught.

Every figure below is at the manuscript's primary analysis set: 142 participants and 351
samples in ACS, 329 subjects and 422 samples in GC6-74.

## Two defects in the working directory

### The annotation map mapped every signature gene to nothing

`annot/gencode_v26_genes.tsv` must carry the three tab-separated columns the analysis
README's `sed` command produces: gene id, gene type, gene name. The directory in use held
a two-column variant, gene id and gene name, with the same 58,219 rows.

Every deconvolution script reads that file with `names=["ens", "type", "sym"]`. Given two
columns, `sym` is filled with NaN, the symbol-to-Ensembl dictionary comes out empty, and
every signature gene maps to nothing. **`deconv_til10.py` mapped 0 of 170 TIL10 genes and
`deconv_lm22_both.py` 9 of 547.** Neither failed. Both wrote proportion tables whose rows
summed to 1.0 and whose cell types looked superficially plausible. A joint test fitted on
those tables gives p = 0.61 where the real one is p = 0.035.

This is also the residual that `lm22-discrepancy-resolved-2026-11-18.md` left
unexplained. Its 2026-11-19 addendum has the demonstration: the recompute's 0.6434 and
0.8339 reproduce to four decimal places from the broken map, and the `COHORT`-switch
hypothesis is refuted, because with a correct map `deconv_lm22_both.py` and
`deconv_lm22.py` write byte-identical tables.

All three deconvolution scripts now abort when the mapping rate collapses, and the
analysis README states the column requirement with a one-line check.

### The analysis set existed in no script

The exclusion of the two label-conflicted participants, `07_0407` and `09_0529`, was
expressed nowhere in code. Whether a script ran at 142 or at 144 participants depended on
which derived table it happened to load, because the exclusion had been effected by one
proportions file holding 351 of the 355 runs.

The consequence reached the manuscript. Section 2 was reporting rejection rates from
scripts that run at 144 beside a table labelled 142.

`analysis_set.py` now holds the rule, derived from the committed map rather than named by
hand, and `figure_inputs.py`, `cr2_test.py`, `cr2_refs.py`, `perm_canonical.py`,
`strat_perm.py` and `pseudo_risk6_4k.py` all use it. `TB_ANALYSIS_SET=144` keeps the two
participants, which is useful only for showing what the exclusion changes.

## Reproduction before extension

Nothing new was computed until the pipeline reproduced what was already published.

| Quantity | This run | Published |
|---|---|---|
| RISK6geo AUC, ACS (n = 355) | 0.7845 | 0.7845 |
| RISK6geo AUC, GC6-74 (n = 422) | 0.6855 | 0.6855 |
| TIL10 genes mapped | 169/170 | 169/170 |
| LM22 genes mapped | 542/547 | 542/547 |
| LM22 ACS, neutrophils / NK | 22.55% / 19.85% | 22.6% / 19.8% |
| TIL10 ACS, neutrophils / CD8 / NK / B / monocytes | 33.8 / 12.6 / 8.4 / 7.0 / 6.5% | identical |
| ACS n, clusters | 351, 142 | 351, 142 |
| ACS in-sample AUC, base and full | 0.7884, 0.8171 | 0.7884, 0.8171 |
| ACS clustered p | 0.0346 | 0.0346 |
| GC6-74 base, full, clustered p | 0.6855, 0.7088, 0.0591 | identical |
| ACS run-level p | 0.000606 | 0.000606 |
| Out-of-sample, ACS TIL10 | −0.0146 [−0.0616, +0.0824], 25% | identical |
| Out-of-sample, GC6-74 TIL10 | −0.0170 [−0.0431, +0.0592], 0% | identical |
| CR2 row, ACS TIL10, observed | 0.0346 / 0.0454 | identical |
| CR2 row, ACS TIL10, null rates | 5.7% [4.6, 6.7], 4.3% [3.5, 5.2] | identical |
| CR2 row, GC6-74 TIL10, null rates | 6.7% [5.6, 7.7], 6.0% [5.0, 7.1] | identical |
| Six-term surrogate, run-level | 51.8% [50.2, 53.3] | 51.8% (50.2–53.3) |
| Six-term surrogate, clustered | 8.0% [7.1, 8.8] | 8.0% (7.1–8.8) |
| Stratified vs unstratified permutation | 40.4 / 38.7%, 7.2 / 5.3% | identical |

The ACS LM22 proportions table is byte-identical to the validated table of 2026-11-18.

## What did not reproduce, and why

**The four-term rejection rates.** The manuscript reported 39.2% run-level and 5.9%
clustered. Neither reproduces: at 142 participants the canonical run gives 39.5% and
6.7%, at 144 it gives 41.6% and 7.4%, and `figure_inputs.py`, which generates Figure 3,
gives 39.4% and 6.4% at 142. The four-term specification is the only one of these that
uses the TIL10 composition table, and the six-term specification, which uses marker-based
composition read straight from the expression matrix, reproduces exactly. The published
four-term pair was therefore computed against a TIL10 table that is not the validated
one. The manuscript now carries 39.4% and 6.4%, from the run that generates the figure.

**The GC6-74 LM22 row of the CR2 table.** Published 5.6% and 4.8%, recomputed 5.5% and
4.9%. The permutation seed is fixed, so the difference is the input: that cohort's LM22
proportions were regenerated here with a verified annotation map.

**The ACS in-sample pair.** The manuscript reported 0.785 to 0.816. At the primary
analysis set it is 0.788 to 0.817. The 0.785 is the RISK6geo-alone AUC over all 355
samples, a different quantity reported elsewhere in the paper.

## The four cells, filled

### Out-of-sample ΔAUC, all six cohort-by-reference combinations

Participant-grouped 5-fold cross-validation. The point estimate is the mean over 20
shuffled repeats; the interval is from 300 bootstrap draws that resample participants and
refit every model inside each draw.

| Cohort | Reference | Terms | ΔAUC | 95% CI | Repeats helping |
|---|---|---|---|---|---|
| ACS | Marker-based | 6 | −0.0014 | −0.0535 to +0.0846 | 65% |
| ACS | TIL10 | 4 | −0.0146 | −0.0616 to +0.0824 | 25% |
| ACS | LM22 | 6 | −0.0100 | −0.0513 to +0.0808 | 10% |
| GC6-74 | Marker-based | 6 | −0.0255 | −0.0596 to +0.0587 | 5% |
| GC6-74 | TIL10 | 4 | −0.0170 | −0.0431 to +0.0592 | 0% |
| GC6-74 | LM22 | 6 | +0.0117 | −0.0225 to +0.0911 | 75% |

No interval excludes zero in any of the six. Five of the six point estimates are
negative. The conclusion the manuscript has been drawing from two combinations now rests
on all six, which is what it always claimed.

The spread across references within one cohort is worth reporting in its own right. In
ACS the estimate moves from −0.0146 under TIL10 to −0.0014 under the marker-based
reference, and the share of repeats in which composition helps moves from 25% to 65%,
with no interval excluding zero anywhere.

### CR2 table, null rejection rates over 2000 participant-level permutations

| Cohort | Reference | Clusters | Terms | CR0 | CR2 | Observed p, CR0 / CR2 |
|---|---|---|---|---|---|---|
| ACS | TIL10 | 142 | 4 | 5.7% [4.6, 6.7] | 4.3% [3.5, 5.2] | 0.0346 / 0.0454 |
| ACS | LM22 | 142 | 6 | 9.0% [7.7, 10.3] | 7.0% [5.9, 8.2] | 0.2153 / 0.2524 |
| GC6-74 | TIL10 | 329 | 4 | 6.7% [5.6, 7.7] | 6.0% [5.0, 7.1] | 0.0591 / 0.0675 |
| GC6-74 | LM22 | 329 | 6 | 5.5% [4.5, 6.5] | 4.9% [3.9, 5.8] | 0.0319 / 0.0389 |

**The CR2 correction does not always reach nominal.** It reduces the rate in all four
combinations and reaches nominal in three. In ACS under the six-term LM22 specification
it gives 7.0% with an interval of 5.9 to 8.2, which excludes 5%. The number of tested
terms alone does not explain this, because the same six terms are adequately corrected in
GC6-74. What separates them is tested terms against cluster count: 6 against 142 in ACS,
6 against 329 in GC6-74.

The manuscript's previous claim that the correction brings the rate "to nominal or below"
is therefore withdrawn, and this is further reason not to recommend CR2 as a general
default without the simulation study the Limitations call for.

## Commands

Run from `code/analysis/` with `TB_DATA_DIR` populated as the README describes, and with
`review/participant_map_zak144.tsv` copied into it.

```
python risk6_score.py
python deconv_til10.py
python deconv_lm22.py
COHORT=gc6 python deconv_lm22_both.py
python figure_inputs.py
python cr2_refs.py acs TIL10 142 2000
python cr2_refs.py acs LM22 142 2000
python cr2_refs.py gc6 TIL10 142 2000
python cr2_refs.py gc6 LM22 142 2000
python perm_canonical.py
python strat_perm.py
python make_figures.py
```

Environment: Python 3.13.5, numpy 2.3.2, pandas 2.3.1, scipy 1.16.1, scikit-learn 1.9.1,
statsmodels 0.15.0. These differ from the versions the manuscript's Software section
records for the original run, which is worth noting against the reproductions above:
every published figure that this run reproduced, it reproduced exactly despite the
version difference.

## What this run did not do

- **Supplementary Appendix S2 is still at the 198-participant clustering.** Its
  calibration, net benefit, three refitting schemes, dimension-reduction checks and
  comparator comparison were not recomputed. That is the largest remaining piece.
- **`01_reproduce_figures.ipynb` has still never been executed.** The commands above are
  a reproduction of the figures, not an execution of the notebook.
- **The CR2 simulation study** across cluster counts and size distributions remains
  undone. This run adds evidence about where the correction fails but is not that study.
- **Dual independent coding of the literature audit** remains undone.
- Nothing was deposited, submitted or sent. The LM22 signature is not redistributed, and
  no derived table was committed.
