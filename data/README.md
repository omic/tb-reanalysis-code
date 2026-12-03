# Third-party and derived data shipped in this directory

## til10/TIL10_signature.txt

The TIL10 signature matrix of quanTIseq (Finotello et al. 2019), 170 genes and 10
immune cell types.

**This file is NOT covered by this repository's MIT licence**, as recorded in
`NOTICE` at the repository root. quanTIseq is
distributed under the **GNU General Public License v3.0**, and this file is
redistributed here under those terms, which permit redistribution with
attribution and licence notice. Cite Finotello et al. 2019 if you use it.

SHA-256: 76aababc370c143705ee895f094a45eb168b87b10f30783bdcedbe4c4c0fecf9
Bytes: 28637

## participant_map_zak144.tsv

The mapping that resolves the 355 ACS sequencing runs to 144 participants.

Redistributed deliberately, and the manuscript says why: it reproduces a table
published with the original study (`SupTab6_RNASeqMetadata`, Supplementary
Appendix 2) and curated into Bioconductor's `curatedTBData`, so it is already
public. Withholding it would add nothing to participant confidentiality while
making the central correction harder to check. It carries no clinical values,
only the run-to-participant linkage.

`data/participant_map_zak144.tsv` is transcribed from `SupTab6_RNASeqMetadata`
in Supplementary Appendix 2 of Zak et al. No script in this deposit produces it.
What validates it is a single external assertion, that the recovered total equals
144. `analysis/derive_participant_map.py` is included because Results 1 reports
its output: it recovers participant identity from the recount3 `experiment_title`
free text and yields 198 participants, which is the recovery failure the paper
describes. It is not an alternative derivation of the shipped mapping, and its
internal conflict check cannot detect the error.

SHA-256: f01b69abd1ac24e86fe1df0ceb56f459dc4c2f60f9d4ae26a1f277ed9bcf688b
Bytes: 32174

## appendix_labels.tsv

Each of the 144 mapped ACS participants, with progressor status **as the original
study's Supplementary Appendix 2 states it**, which is not always what the deposit
says. Written by `analysis/appendix_labels.py`, which derives it two independent
ways, from the SupTab1 progressor roster and from whether SupTab6 carries a
numeric `PP time to diagnosis`, and aborts unless they agree. They agree on all
144, giving 40 progressors.

It exists because GEO and the appendix disagree about four participants, in two
classes that need different handling. Two carry both labels within GEO and are
excluded; two are labelled control by GEO and progressor by the appendix, and are
retained with GEO's label because the deposit is the paper's subject. The second
class is invisible to a check that compares GEO against itself, which is what
`analysis_set.py` used to do. See `analysis_set.label_conflicts()`.

Redistributed on the same basis as `participant_map_zak144.tsv`: it reproduces
information published with the original study, and it carries no quantity not
already in that file's `group` column.

SHA-256: 30a3bc9904e1ba99f3ee2c2a5dce4313076f00083dab8a1f18227688206d4e69
Bytes: 2625

## permutation_pvalue.json, and cells/

The permutation p-values the supplement reports as primary, all four cells, both
schemes, each with its Monte Carlo 95% interval. `cells/` holds the per-cell files
the aggregate is assembled from; the aggregate is a function of those files and of
nothing else, and `analysis/permutation_pvalue.py` refuses to write it if any cell
is missing or carries no schemes.

That refusal is there because the v1.0.0 and v1.0.1 deposits shipped this file
containing the three **withdrawn** values and none of the published ones. A
`--selfcheck` run, which computes no p-values at all, used to write this same path
with empty `schemes` blocks. `--selfcheck` now writes
`permutation_pvalue_selfcheck.json` instead.

## perm_matched_4k.json

The null rejection rates the manuscript reports for both permutation
specifications, from one matched run. Written by `analysis/perm_matched_4k.py`.

Both specifications are evaluated on the SAME participant-level permutation of
outcome, 4000 replicates from a generator seeded 101 at the start of the loop,
over the 142-participant analysis set (351 runs). The estimators are the
manuscript's: a run-level likelihood-ratio test against chi-square, and
statsmodels' clustered covariance with a manual Wald statistic against
chi-square, formed as `analysis/gt_cluster.py` forms it.

| specification | tested terms | run-level | clustered |
|---|---|---|---|
| four-term RISK6geo | 4 | 39.2% [37.7, 40.8] | 5.9% [5.2, 6.7] |
| six-term surrogate | 6 | 52.3% [50.7, 53.8] | 8.2% [7.4, 9.1] |

Intervals are 1.96*sqrt(p(1-p)/n) on 4000 replicates. The file also carries the
observed p-values for each specification under both estimators, the rejection
counts behind each rate, and the run-level inflation factor against the nominal
5%.

This file exists because the two specifications' rates were previously taken
from two different sources. The four-term rates came from `figure_inputs.py`,
whose permutations draw from a module-level generator that the cross-validation
and bootstrap running earlier in the same process had already advanced, so the
rates depended on how much work preceded them. The six-term rates had no
identifiable source at this permutation count. Both now come from here.

`analysis/pseudo_risk6_4k.py` still reports the four-term specification on its
own draw, at 39.4% and 6.4%. That is a different permutation draw of the same
method, not a disagreement.

Regenerate it with `TB_DATA_DIR` pointing at the input directory:

```bash
PYTHONPATH=analysis TB_DATA_DIR=/path/to/inputs python3 analysis/perm_matched_4k.py
```

## controlled_contrast/

The result files behind Supplementary S4a and S4b and the observed p-values in
Results 2, produced by `analysis/unit_vs_statistic.py`. One JSON per
cohort-by-reference cell at 2000 and 4000 permutations, `ladder/` for the
capped-repetition rows, and `onesample_acs_TIL10.json` for Supplementary S5.

Each file carries all six arms with rate, Monte Carlo interval and observed
p-value, so the main text's 0.0006, 0.0011 and 38.5% can be checked rather than
taken on trust. Note `acs_surr6_4000_seed31.json`: the surrogate row of S4a was
run at seed 31 while the other four rows were run at seed 909.

[CORRECTED 2026-11-29.] This paragraph used to name 0.0013 and 37.1%, which are
the `W_run_iid` arm. The manuscript reported that arm's p-value beside an HC0
rate decomposition until 2026-11-28, when it was unified on `W_run_hc0`
throughout; `W_run_iid` now appears nowhere in either document, so citing it here
as "the main text's" pointed a reader at a number the main text no longer has.
The arm is still in every result file, which is where it belongs.

## label_sensitivity/

The result files behind Supplementary S4c, produced by
`analysis/unit_vs_statistic.py` under `TB_LABEL_TREATMENT` and tabulated by
`analysis/label_sensitivity.py`. Nine JSONs: the three ACS cells
(`TIL10`, `LM22`, `surr6`) under the three treatments of the four conflicted
participants (`geo`, `exclude_all`, `appendix`), all at seed 909 and 4000
permutations so that the treatment is the only difference between them, plus
`label_sensitivity.tsv` and `label_sensitivity.json` holding the table itself.

Each result file records the treatment that was EXECUTED, not the one requested,
in its `label_treatment` block: the participants excluded, the participants
relabelled with their before and after values, and the resulting participant,
sample and case counts. `label_sensitivity.py` refuses to write the table if any
cell is missing, if a cell's recorded treatment disagrees with its filename, or
if the nine runs differ in anything but the treatment.

The three `*_geo.json` files are the primary analysis set and reproduce
`controlled_contrast/acs_TIL10_4000.json` and `acs_LM22_4000.json` exactly on all
six arms. `acs_surr6_4000_geo.json` has no counterpart there, because the only
4000-draw surrogate run in `controlled_contrast/` is the seed-31 one; it is the
seed-909 surrogate cell, and the first result file to record it.

## cr2_simulation.json and cr2_simulation_clubsandwich.tsv

The two CR2 simulations. The JSON is our own implementation's grid; the TSV is the
established implementation (`clubSandwich` 0.7.0, R 4.6.2) over the same twelve
cells at 1500 replicates each, which is the source of Supplementary Table S3c and
of its 4.02% pooled figure. Its `cr2_htz` column is the S3c column.
