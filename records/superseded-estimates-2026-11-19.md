# Estimates removed from the manuscript on 2026-11-19, preserved here

The editorial revision of 2026-11-19 removed three sets of figures from
`manuscript/pseudoreplication-unstated-analysis-units.md`. All three were computed at the **198-participant
grouping**, which the participant mapping correction of 2026-11-17 superseded (see
`independent-review-response-2026-11-17.md`). They were removed because the manuscript
carried them in its Results alongside the corrected figures, with a note that the table
was superseded, which left a reader unable to tell which numbers were current.

Nothing here is used anywhere in the manuscript. They are kept because they were run,
and because a record that was computed should not disappear from the repository when it
stops being the answer.

## 1. Out-of-sample ΔAUC at the 198-participant grouping

Participant-grouped 5-fold cross-validation, intervals from a bootstrap resampling
participants and refitting every model inside each of 300 draws.

| Cohort | Reference | Participant-level ΔAUC | 95% CI | Run-level ΔAUC | 95% CI | df |
|---|---|---|---|---|---|---|
| ACS | Marker-based | −0.0216 | −0.061 to +0.058 | +0.0234 | −0.008 to +0.094 | 6 |
| ACS | TIL10 | +0.0022 | −0.043 to +0.062 | +0.0078 | −0.021 to +0.071 | 4 |
| ACS | LM22 | −0.0164 | −0.060 to +0.046 | −0.0159 | −0.040 to +0.053 | 6 |
| GC6-74 | Marker-based | −0.0201 | −0.044 to +0.065 | −0.0146 | −0.043 to +0.071 | 6 |
| GC6-74 | TIL10 | −0.0161 | −0.042 to +0.039 | −0.0081 | −0.035 to +0.060 | 4 |
| GC6-74 | LM22 | +0.0172 | −0.023 to +0.081 | +0.0277 | −0.011 to +0.095 | 6 |

Every row depends on the participant mapping, because a participant-level ΔAUC averages
one prediction per participant. The corrected replacements are in the manuscript, and the
two LM22 rows there remain outstanding.

The GC6-74 rows are not affected by the ACS mapping error, since recount3 exposes
participant identity for that cohort directly. They are listed here only because the
table was removed whole.

## 2. Sampling imbalance at the 198-participant grouping

Progressors contributed 2.44 samples each against 1.60 for non-progressors. At the
corrected clustering the same imbalance is 2.84 against 2.34, which is the figure the
manuscript reports. The direction is unchanged and the magnitude is much smaller.

## 3. The two bootstrap schemes, as the manuscript previously illustrated them

For ACS marker-based, the run-level interval widened from [−0.026, +0.073] under the
scheme that resamples participants around fixed out-of-fold predictions, to
[−0.008, +0.094] under the scheme that refits every model inside each draw. Both were
computed at the 198-participant grouping.

The manuscript keeps the methodological point, which is that the first scheme omits
model-fitting variability and is therefore too narrow, and that the direction of the
error understates how large a true gain could be. It no longer quotes these two
intervals, because they are not current.

## 4. The gene-level surrogate's out-of-sample ΔAUC

Added 2026-11-19, when Supplementary Appendix S2 was recomputed at the 142-participant
analysis set. One cell of its comparator-comparison table was not recomputed:

| Comparator | Out-of-sample ΔAUC (superseded, 198 participants) |
|---|---|
| Gene-level surrogate (not published) | −0.0194 (−0.063, +0.021) |

The appendix says so where the cell occurs. Nothing in the paper rests on it; the
comparator comparison turns on the in-sample association and the nominal significance,
and both were recomputed.

## 5. The outcome-permuted in-sample null, removed 2026-11-19

Removed from Part II and the Discussion after an external review observed that the
manuscript was using it while Methods argues it is the wrong reference. It permutes
outcome, which destroys the signature's signal as well as the composition association
and leaves a base model near chance, where added covariates buy far more.

Six noise covariates produced a mean apparent in-sample ΔAUC of **+0.094** (sd 0.043)
with a 95th percentile of **+0.165**, and the observed in-sample ΔAUC of **+0.013** sat
at **percentile 1.9** of that null. Those figures were computed against the gene-level
surrogate comparator with six composition terms.

The Discussion's operating-point null is the one the paper keeps: four terms against
RISK6geo, null mean +0.0109, observed +0.0287, p = 0.052 in ACS and p = 0.284 in
GC6-74. The two were being read as though they described the same quantity. They do
not: different null, different comparator, different number of tested terms.

Nothing in the paper's conclusions rested on the removed figures. The earlier claim
that did rest on them, a minimum detectable effect of roughly 0.165 AUC, had already
been withdrawn on 2026-11-19 for a separate reason, recorded in
`recompute-2026-11-19.md`.

