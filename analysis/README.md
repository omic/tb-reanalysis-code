# Analysis code

Scripts reproducing every result in *Pseudoreplication and unstated analysis units in
reanalyses of a widely reused tuberculosis progression cohort: an audit and a worked
example*.

The paper has two parts. Part I documents one analytical error and one reporting gap in
the reuse of the public ACS deposit. The 355 sequencing runs come from 144 participants
and the deposit carries no participant identifier, so treating runs as independent is
pseudoreplication; and the field distributed as `bin` is the study supplement's
`Demographic Bin` column, an age-and-sex-ordered stratum rather than a timepoint. Part II
is the worked example: whether cell-type composition adds to the RISK6geo signature.

`bin_forensics3.py` carries the decisive test for the stratum reading: Spearman(bin
number, mean age) = +0.985, with 9 of 32 bins containing no progressor, which no matched
set can.

## The analysis set

`analysis_set.py` holds one rule, used by every script that fits a model. The mapping
resolves 355 runs to **144 participants**. Four of them carry an outcome label that
something contradicts, and the four fall into two classes with different mechanisms and
different handling:

- `07_0407` and `09_0529` carry both a case and a control label **within GEO**, across
  their own samples, two samples each. No label can be chosen without preferring one of
  the deposit's own statements over the other, so both are **excluded**. That exclusion
  is what makes the primary analysis set **142 participants and 351 samples**.
- `07_0561` and `09_0569` are labelled control by GEO, consistently, and listed as
  progressors by the original study's Supplementary Appendix 2, one sample each. They
  are **retained with GEO's label**, because the deposit is this paper's subject. They
  are reported rather than silently kept.

[CORRECTED 2026-11-29.] This section used to say the excluded pair conflicts "between
GEO and the supplement". That is the mechanism of the *retained* pair, not the excluded
one, and the pair it named is the one whose disagreement is internal to GEO. The error
is the same one the manuscript carried in three places until 2026-11-28: a check that
compares GEO against itself cannot see the second class, so the second class went
unmentioned and its mechanism was attached to the first.

Counts that describe the mapping are reported over 144. Counts that describe a fitted
model are reported over 142. Set `TB_ANALYSIS_SET=144` to keep the excluded pair, which
is useful only for showing what the exclusion changes.

### The three label treatments

`TB_LABEL_TREATMENT` selects how the four are handled, so that the supplement's
sensitivity table is produced by this code rather than asserted:

| Value | Handling | Set |
|---|---|---|
| `geo` (default) | exclude the GEO-internal pair, retain the other two with GEO's label | 142 participants, 351 samples, 108 case samples, 38 progressors |
| `exclude_all` | exclude all four | 140 participants, 349 samples, 108 case samples, 38 progressors |
| `appendix` | exclude the GEO-internal pair, take the appendix's label for the other two, which flips both to progressor | 142 participants, 351 samples, 110 case samples, 40 progressors |

`appendix` is the only treatment that changes an outcome. Every way it can fail to apply
aborts, because a result file named after a treatment that silently did not happen is
the defect this paper is about; `analysis_set.applied()` reports what was executed, and
`unit_vs_statistic.py` writes that record into each result file. It is refused together
with `TB_ANALYSIS_SET=144`, a combination nobody has specified.

Produce the nine result files and the table with:

```bash
for T in geo exclude_all appendix; do
  for C in "TIL10:" "LM22:" "Marker:--spec surrogate6"; do
    REF=${C%%:*}; EXTRA=${C#*:}; TAG=$REF; [ -n "$EXTRA" ] && TAG=surr6
    TB_LABEL_TREATMENT=$T python -I unit_vs_statistic.py acs $REF 4000 $EXTRA       --json $TB_DATA_DIR/label_sensitivity/acs_${TAG}_4000_${T}.json
  done
done
python -I label_sensitivity.py
```

This rule used to live nowhere. Whether a script ran at 142 or at 144 depended on which
derived table it happened to load, and on 2026-11-19 section 2 of the manuscript was
found to be reporting rejection rates computed at 144 next to a table labelled 142. The
module exists so that the analysis set is a decision a reader can see.

## Requirements

Python 3.12 with:

```
numpy==2.5.4  scipy==1.18.1  pandas==3.1.1  scikit-learn==1.9.1
statsmodels==0.15.0  matplotlib==3.11.2  openpyxl  python-calamine
```

## Data

Scripts read their inputs from the directory given by `TB_DATA_DIR`, defaulting to the
directory holding the scripts. Populate it as follows. Nothing here is redistributed:
every file is fetched from its original source:

```bash
export TB_DATA_DIR=./data
mkdir -p $TB_DATA_DIR/{acs_recount,gc6,til10,annot,lm22_check}

# discovery cohort (ACS; Zak 2016)
curl -L -o $TB_DATA_DIR/acs_recount/gene_sums.gz \
  https://duffel.rail.bio/recount3/human/data_sources/sra/gene_sums/65/SRP071965/sra.gene_sums.SRP071965.G026.gz
curl -L -o $TB_DATA_DIR/acs_recount/meta.gz \
  https://duffel.rail.bio/recount3/human/data_sources/sra/metadata/65/SRP071965/sra.sra.SRP071965.MD.gz

# validation cohort (GC6-74; Suliman 2018)
curl -L -o $TB_DATA_DIR/gc6/gene_sums.gz \
  https://duffel.rail.bio/recount3/human/data_sources/sra/gene_sums/58/SRP098758/sra.gene_sums.SRP098758.G026.gz
curl -L -o $TB_DATA_DIR/gc6/meta.gz \
  https://duffel.rail.bio/recount3/human/data_sources/sra/metadata/58/SRP098758/sra.sra.SRP098758.MD.gz

# GENCODE v26 gene -> symbol map (matches recount3 annotation G026)
curl -L https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_26/gencode.v26.annotation.gtf.gz \
  | gzcat | awk -F'\t' '$3=="gene"' \
  | sed -E 's/.*gene_id "([^"]+)".*gene_type "([^"]+)".*gene_name "([^"]+)".*/\1\t\2\t\3/' \
  > $TB_DATA_DIR/annot/gencode_v26_genes.tsv

# TIL10 signature (quanTIseq, GPL-3)
curl -L -o $TB_DATA_DIR/til10/TIL10_signature.txt \
  https://raw.githubusercontent.com/federicomarini/quantiseqr/master/inst/extdata/TIL10_signature.txt

# LM22 signature (Newman 2015 Supplementary Table 1). Free, no registration.
# Use permitted for academic research; NOT redistributable, hence fetched not shipped.
curl -L -o $TB_DATA_DIR/lm22_check/lm22_suppl.xls \
  'https://static-content.springer.com/esm/art%3A10.1038%2Fnmeth.3337/MediaObjects/41592_2015_BFnmeth3337_MOESM207_ESM.xls'
```

Then build the two derived inputs:

```bash
python3 ../zenodo-deposit/derive_participant_map.py $TB_DATA_DIR/acs_recount/meta.gz \
  > $TB_DATA_DIR/acs_recount/acs_participant_map.tsv

gzcat $TB_DATA_DIR/gc6/meta.gz | awk -F'\t' 'NR>1{
  run=$2; a=$24; sid=""; grp=""; site=""; age=""; sex="";
  n=split(a,P,"|");
  for(i=1;i<=n;i++){ split(P[i],kv,";;");
    if(kv[1]=="subjectid") sid=kv[2]; else if(kv[1]=="group") grp=kv[2];
    else if(kv[1]=="site") site=kv[2]; else if(kv[1]=="age") age=kv[2];
    else if(kv[1]=="gender") sex=kv[2] }
  print run"\t"sid"\t"grp"\t"site"\t"age"\t"sex }' > $TB_DATA_DIR/gc6/samplesheet_raw.tsv
```

`derive_participant_map.py` parses identity out of the deposit, and it returns **198**
participants. That is the error Part I describes: the 91 test-set run titles carry a
per-sample lane label rather than a participant code, so each becomes its own
participant. The correct mapping is the one published with the study, committed as
`review/participant_map_zak144.tsv`, and it gives **144**. Copy it into `$TB_DATA_DIR`,
because `analysis_set.py` reads it:

```bash
cp ../../review/participant_map_zak144.tsv $TB_DATA_DIR/
```

**The GENCODE map must have three tab-separated columns** (gene id, gene type, gene
name), which is what the `sed` command above produces. A two-column file parses without
error and maps every signature gene to nothing. On 2026-11-19 `deconv_til10.py` mapped 0
of 170 TIL10 genes and `deconv_lm22_both.py` 9 of 547, and both wrote proportion tables
that summed to 1 and looked plausible; the joint test on those tables came out at
p = 0.61 where the real one is p = 0.035. Both scripts now abort instead. Check the
column count if a mapping rate looks wrong:

```bash
awk -F'\t' 'NR==1{print NF" columns"}' $TB_DATA_DIR/annot/gencode_v26_genes.tsv   # 3
```

The ACS sample sheet (`acs_recount/acs_samplesheet.tsv`, columns run/group/bin/age/
gender/ethnicity/qft/tst) is derived from the GEO series characteristics for GSE79362:

```bash
python3 derive_acs_samplesheet.py        # reads acs_recount/meta.gz, writes the sheet
```

Two notes from running it on 2026-11-16. **`qft` is not in the GEO
characteristics**. The available keys are age, bin, ethnicity, gender, group,
tissue, tst, so the sheet has 6 of the 7 columns listed above and no script can
produce the seventh from this source. And the GSM→run join comes from the
recount3 `experiment_title` (`"GSM2093170: Non-progressor (...)"`), not from a
separate mapping file.

Two result files are shipped rather than regenerated, because the paper cites them
and a citation should resolve to something a reader can open:
`data/supplementary_audit_table.csv`, the adjudicated literature audit, and
`data/permutation_pvalue.json`, the permutation p-values for the observed
statistic with their seed, draw count, statistic and per-scheme Monte Carlo error.
`permutation_pvalue.py` writes the second to $TB_DATA_DIR and refuses to reuse a
cached cell whose seed, draw count or statistic does not match the current run.

## Running

Order matters: deconvolution writes proportion files the model scripts read.

| Step | Script | Produces |
|---|---|---|
| 1 | `deconv_lm22.py` | `lm22_proportions.tsv` |
| 2 | `deconv_til10.py` | `til10_proportions_{acs,gc6}.tsv` |
| 3 | `gt_cluster.py` | primary clustered analysis (Table 1, Figure 1) |
| 4 | `gt_compalone.py` | composition-alone AUCs |
| 5 | `gt_mde.py` | grouped-CV out-of-sample ΔAUC |
| 5b | `figure_inputs.py` | every number the figures plot, all three references, to JSON |
| 6 | `check_null.py` | operating-point permutation null (Figure 2A) |
| 7 | `gt_sens.py`, `gt_sens2.py` | clustering sensitivity, ACS-score constructions |
| 8 | `validate_gc6.py` | validation cohort |
| 9 | `til10_test.py`, `til10_gc6*.py` | TIL10 models |
| 10 | `make_figures.py` | Figures 1–3 (PNG 300 dpi + SVG) |
| 11 | `build_pdf.py` | typesets the manuscript |

**Primary (RISK6geo) analyses, which produce the numbers in the paper:**

| Script | Produces |
|---|---|
| `risk6_score.py` | RISK6geo scores for both cohorts (`risk6_{acs,gc6}.tsv`) |
| `risk6_full.py` | the five-combination grid, calibration, decision curves |
| `risk6_rest.py` | permutation Wald, matched-set/site adjustment, CLR/ridge |
| `verify_findings.py` | **Findings 1 and 3**: participant parse, `bin` structure |
| `pseudo_risk6.py` | **Finding 2**: false-positive inflation under both specifications |
| `mlr_definitions.py` | monocyte-to-lymphocyte AUCs, scored directly (see caution below) |
| `quickpower.py` | the power simulation table |

Legacy scripts against the gene-level surrogate comparator (`gt_*.py`, `revision_456.py`,
`round2_45.py`, `complete_grid.py`, `verify_interaction.py`) are retained because the
pseudoreplication demonstration and the comparator-sensitivity analysis cite them, but no
primary result depends on them.

**Part I, the dataset findings, which carry the paper:**

| Script | Produces |
|---|---|
| `verify_findings.py` | Finding 1 participant parse (355 -> 198, 0 conflicts); Finding 3 bin/participant structure |
| `bin_forensics.py` | tests (and rejects) the matched-set reading: integer age, case-free bins, bin-vs-demographics |
| `bin_forensics2.py` | which bins split a demographic cell; site-prefix check |
| `bin_forensics3.py` | **the decisive test**: Spearman(bin number, mean age) = +0.985 |
| `pseudo_risk6_4k.py` | Finding 2 at 4000 permutations, four-term specification (run-level 39.4%, clustered 6.4%). **[CORRECTED 2026-12-01, was "run-level 33.1%, clustered 6.6%".]** Those were the 198-participant grouping that the mapping correction of 2026-11-17 superseded. **[SUPERSEDED AS THE MANUSCRIPT'S SOURCE 2026-12-03 by `perm_matched_4k.py`.]** The rates here remain this script's own output. They differ from the matched run (39.2% against 39.4%, 5.9% against 6.4%) because they are a different permutation draw, not a different method |
| `perm_matched_4k.py` | **the manuscript's source for both permutation specifications, from one matched run.** Both specifications are evaluated on the SAME participant-level draw of outcome, 4000 replicates, seed 101, over the 142-participant analysis set: four-term run-level 39.2% [37.7, 40.8] and clustered 5.9% [5.2, 6.7]; six-term run-level 52.3% [50.7, 53.8] and clustered 8.2% [7.4, 9.1] -> `data/perm_matched_4k.json`. It exists because the two specifications' rates were previously taken from two different sources, and the four-term source drew from a module-level generator in `figure_inputs.py` that earlier work in the same process had already advanced |
| `strat_perm.py` | within-stratum against unstratified permutation. [CORRECTED 2026-11-27, was annotated "they agree".] At 2000 replicates on `zak_bin` the RUN-LEVEL rates agree, 40.4% against 40.0%, and the CLUSTERED rates do not: 7.2% [6.1, 8.4] unstratified against 5.4% [4.4, 6.4] within stratum, where only the second contains the nominal 5% |
| `cr2_test.py` | CR2 / Bell-McCaffrey small-sample correction over 2000 permutations: CR2 4.3% against CR0 5.7%. **[CORRECTED 2026-12-01, was "5.1% vs CR0 6.1%".]** Those were the 198-participant grouping. The permutation count is stated because this row is at 2000 while the row above is at 4000 |
| `audit/audit_table.py` | the literature audit -> `supplementary_audit_table.csv` |
| `audit/*.py` | PMC retrieval, accession-context extraction, quote verification |

**Part II, the worked example:**

| Script | Produces |
|---|---|
| `risk6_score.py` | RISK6geo scores both cohorts |
| `risk6_full.py` | the grid, calibration, decision curves |
| `risk6_rest.py` | permutation Wald, stratum/site adjustment, CLR/ridge |
| `deconv_lm22_both.py` | LM22 proportions, `COHORT=acs` or `COHORT=gc6` |
| `lm22_gc6_model.py` | the sixth grid cell (GC6-74 LM22) |
| `mlr_definitions.py` | monocyte/myeloid ratio AUCs, scored directly |
| `powercurve200.py` | the power curve (200 replicates per beta, binomial CIs) |

Note `powercurve.py` (12 replicates) is superseded by `powercurve200.py`; the smaller
run is kept only because its non-monotonic output is what prompted the larger one.

**Everything else in this directory, so that the mapping is complete.**
[ADDED 2026-11-27.] The tables above, with their `gt_*.py`, `audit/*.py` and
`til10_gc6*.py` families, account for 50 of the 74 scripts here. The 24 below were
undocumented, which made this README's own promise false for them, including
`unit_vs_statistic.py`, which produces the main text's headline contrast, and
`one_sample_per_participant.py`, which produces Supplementary S5. Each entry is
taken from the script's own docstring and the result it feeds.

| Script | Produces |
|---|---|
| `unit_vs_statistic.py` | the controlled contrast: six arms separating the analysis unit from the test statistic, and the source of the run-level 38.5% and participant-level 7.0% in the main text |
| `perm_canonical.py` | null rejection RATES for the ACS permutation arms at 4000 draws, LRT and scaled CR0 at seed 31; not permutation p-values |
| `permutation_pvalue.py` | permutation p-values for the OBSERVED statistic, four cohort-by-reference cells, stratified and unstratified, to `permutation_pvalue.json` |
| `one_sample_per_participant.py` | Supplementary S5: discarding the repeated sampling instead of modelling it |
| `surrogate_oos.py` | the gene-level surrogate's out-of-sample delta-AUC at the primary analysis set |
| `participant_level.py` | the participant-level analysis, and the bin correlation on the appendix's column |
| `balanced_fit.py` | the sample-level fitting weight check: what a participant contributing more rows does to the fit |
| `full_boot.py` | the bootstrap of the ENTIRE cross-validation procedure, not of fixed out-of-fold predictions |
| `gee_mixed.py` | the GEE and mixed-model comparison asked for on 2026-11-19 |
| `cr2_both.py` | the CR2 small-sample cluster correction for both cohorts |
| `cr2_refs.py` | CR0 and CR2 null rejection rates for one cohort by one deconvolution reference |
| `cr2_simulation.py` | whether the CR2 correction reaches nominal, and where it stops |
| `validate_ids.py` | that the recovered participant identities are right, not merely free of case/control conflicts |
| `bin_test.py` | the matched-set hypothesis tested against the DOCUMENTED matching |
| `gc6_power.py` | the GC6-74 power calculation, extending `validate_gc6.py`. It carries no docstring |
| `figure_inputs_item6.py` | the item 6 block of `figure_inputs.json`, derived from the result JSONs only |
| `figspec.py` | the figure standard: sizes, fonts and colours every figure script imports |
| `make_figure_unit.py` | the primary figure, the analysis unit controlled, with its dose-response panel |
| `build_supplement.py` | typesets the supplementary material to PDF |
| `pdf_style.py` | the single definition of the print CSS both builds import, and the font guards |
| `numeric_guard.py` | an exact numeric-token comparison of a manuscript against a git revision, used to prove a writing pass changed no number |
| `appendix_labels.py` | `data/appendix_labels.tsv`: each ACS participant's progressor status as Supplementary Appendix 2 states it, derived two independent ways and asserted to agree |
| `check_deposit.py` | nothing; it is a gate. Checks that every script importing a sibling works under `python -I`, and that every copy of the ACS outcome label agrees. Exits non-zero on failure |
| `label_sensitivity.py` | `data/label_sensitivity/label_sensitivity.{tsv,json}`: the three ACS cells under the three label treatments, tabulated from the nine `unit_vs_statistic.py` result files. Does no analysis; refuses to write a table if any cell is missing, records a treatment other than the one its filename claims, or differs from the others in seed, draw count or specification |

Three of these are build and typesetting tools rather than analysis. They are
shipped because the paper's provenance disclosure names them, and because
`pdf_style.py` carries the record of a font failure worth not repeating. They
expect a `manuscript/` directory, which this deposit does not carry, so they abort
reporting the absent files by name rather than producing a wrong PDF.

## A caution worth repeating

`mlr_definitions.py` exists because of a mistake worth not repeating. Scoring a single
covariate through a fitted logistic model, as `roc_auc_score(y, fit.predict(X))`, returns
the raw AUC *or its complement*, depending on the sign the coefficient takes, because the
fitted probability is monotone in the covariate. Doing that produced an apparent
monocyte-ratio "direction flip" between cohorts (0.399 vs 0.656) that does not exist; the
raw values are 0.601 and 0.656, both in the published direction. Score single covariates
directly.

Example:

```bash
TB_DATA_DIR=./data python3 gt_cluster.py
```

Expected from `verify_findings.py`, which parses identity out of the deposit and so
reproduces the error rather than the corrected mapping:

```
runs                : 355
participants        : 198
case/control CONFLICTS: 0
participants mapping to EXACTLY ONE bin: 198 / 198
bins with ZERO progressors           : 9
```

The 0 conflicts are the point of section 1. A conflict check cannot detect the 91
test-set runs being split into singletons, because a split participant holds one sample
and so has nothing to conflict with. An external count is what catches it.

Expected from `risk6_score.py`:

```
[ACS] RISK6geo AUC = 0.7845  (n=355)
[GC6-74] RISK6geo AUC = 0.6855  (n=422)
```

Expected from `figure_inputs.py` on the corrected mapping, at the 142-participant
analysis set:

```
fig1: acs  n=351  clusters=142  auc_base=0.7884  auc_full=0.8171  p_clustered=0.0346
      gc6  n=422  clusters=329  auc_base=0.6855  auc_full=0.7088  p_clustered=0.0591
fig3: acs  p_runlevel=0.000606
```

Mapping rates from the deconvolutions are the check that the annotation file is the right
one: TIL10 169 of 170 genes (SQOR unmapped), LM22 542 of 547.

## Notes

- `gt_cluster.py` and `validate_gc6.py` are loaded by several later scripts via `exec`,
  which is why they are not packaged as a module; each remains runnable on its own.
- Random seeds are fixed. Bootstrap, permutation and cross-validation repeat counts are
  stated in the manuscript beside each result.
- The derived run-to-participant mapping for the discovery cohort is deliberately not
  included; regenerate it with the command above.
