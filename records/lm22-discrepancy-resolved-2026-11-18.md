# The LM22 discrepancy is resolved: the manuscript's figures reproduce, 2026-11-18

> **ADDENDUM 2026-11-19: the residual is resolved too.** Section 3 below left the
> recompute's own 0.6434 and 0.8339 unexplained and recorded a guess about the `COHORT`
> switch. That guess is wrong. The cause was the GENCODE annotation map, and the addendum
> at the end of this file has the demonstration. The body of this record is unaltered.

**Supersedes section 5 of `recompute-2026-11-18.md`.** That section reported that every
LM22-dependent figure in the composition-alone paragraph failed to reproduce, concluded that
this pointed at the LM22 deconvolution, and instructed that no LM22 number be published until
the authors settled which table was correct. The instruction is withdrawn. The manuscript's
figures are the reproducible ones. The cause was the analysis set, not the deconvolution.

## What was run

Inputs fetched fresh from the original public sources, each matching the byte count recorded in
`recompute-2026-11-18.md`, so these are the same files that run used:

| Input | Bytes | Matches record |
|---|---|---|
| recount3 ACS gene_sums (SRP071965, G026) | 31,354,703 | yes |
| recount3 ACS metadata | 34,168 | yes |
| GENCODE v26 gene-to-symbol | 58,219 rows | yes |
| LM22 signature (Newman et al., Nature Methods suppl.) | 434,176 | yes |

The sample sheet and participant map were rebuilt from the committed
`review/participant_map_zak144.tsv` by rekeying GSM to run through the metadata's
`experiment_title`, the route that record documents. The join gives 355 rows, 144 participants,
110 cases and 245 controls, which is the mapping the manuscript states.

Package versions: scikit-learn 1.9.1, statsmodels 0.15.0, numpy 2.3.2, pandas 2.3.1, scipy
1.16.1. These are identical to the environment of the 2026-11-18 recompute, so no version
difference separates that run from this one.

Code run unmodified from the card: `code/analysis/deconv_lm22.py`, and the five model
specifications of `code/analysis/gt_compalone.py` with its lineage grouping and monocyte
reference, driven by `code/analysis/gt_cluster.py`. Only the 2000-draw bootstrap and the
600-draw permutation null were omitted; the point estimates are what was in dispute.

## 1. The deconvolution reproduces exactly

`deconv_lm22.py` maps 542 of 547 signature genes (dropping GSTT1, LILRA3, LINC00597,
LOC100130100, LOC126987) and returns, as mean proportions across the 355 samples:

- **neutrophils 22.6%**
- **NK cells 19.8%** (resting 19.4% plus activated 0.4%)

Those are the manuscript's own figures in the paragraph on absolute values, and the figures
`reproduction-2026-11-16.md` recorded. The LM22 table was therefore **not** built differently,
which was the first branch of section 5's hypothesis.

## 2. The cause: 144 against the manuscript's primary 142

The manuscript reports the 142-participant clustering as primary, dropping the two participants
that carry both a case and a control label. Those two are `07_0407` and `09_0529`, derived from
the committed map rather than named by hand, and they account for 4 samples. Computing the five
figures both ways:

| Quantity | 144 participants | 142 participants | Manuscript |
|---|---|---|---|
| composition alone, marker-based | 0.710390 | **0.710105** | 0.710 |
| composition alone, LM22 | 0.651391 | **0.657293** | 0.657 |
| surrogate signature alone | 0.805900 | **0.806737** | 0.807 |
| surrogate + marker composition | 0.819109 | **0.820759** | 0.821 |
| surrogate + LM22 composition | 0.806345 | **0.810471** | 0.811 |

At 142, four of the five reproduce the manuscript exactly at the precision it reports. The
fifth, surrogate + LM22, gives 0.8105 against 0.811: a difference of one in the last digit,
unexplained but trivial beside the 0.8339 that was reported as the discrepancy.

**This also explains why only the LM22 rows appeared to fail.** Dropping those 4 samples barely
moves the marker-based and signature figures, which round to the same published values either
way. It moves both LM22 figures by enough to change the third decimal. A run at 144 therefore
reproduces three of the five numbers and misses exactly the two LM22 ones, which is the pattern
section 5 observed and attributed to the deconvolution.

## 3. What is still unexplained

The recompute's LM22 values, 0.6434 and 0.8339, reproduce at **neither** clustering. Its LM22
arm had a further problem that this run has not identified, and two candidate explanations are
ruled out:

- **Not nondeterminism.** `deconv_lm22.py` was run twice on identical inputs and the two
  355 x 22 tables are bit-identical: 0 of 7,810 cells differ.
- **Not ambiguous gene mapping.** 275 gene symbols in the GENCODE map carry more than one
  Ensembl ID, and the script resolves duplicates by file order, but **none of the 275 is an
  LM22 signature symbol**, so the signature gene set is not order-dependent.

A plausible remaining candidate, not tested here, is that the recompute's ACS LM22 table was
written by `deconv_lm22_both.py` with the `COHORT` switch left at a value that selected the
GC6-74 counts. That is a guess and is recorded as one.

## 4. What this does and does not establish

It establishes that the composition-alone paragraph's five figures follow from the committed
code and public inputs at the clustering the manuscript states, and that the blocker requiring
the authors to choose between two LM22 tables was based on a comparison against the wrong
analysis set.

It does **not**:

- fill the four `[RECOMPUTE]` cells. The LM22 rows of the CR2 and out-of-sample tables still
  need the grouped cross-validation and the participant bootstrap, which is the compute that was
  always outstanding;
- validate the absolute LM22 proportions. Neutrophils at 22.6% against an expected 40 to 70%
  remain implausible, which the manuscript already reports and attributes to applying a
  microarray-derived signature to RNA-seq. Nothing here changes that, and no absolute cell
  fraction should be read as a measurement;
- address a separate observation about `deconv_lm22.py` worth recording: it log2-transforms the
  mixture before z-scoring while leaving the signature matrix in linear space, whereas
  `deconv_til10.py` runs NNLS on linear-space CPM. CIBERSORT is specified for non-log linear
  input, and the reference R implementation anti-logs a mixture it detects as logged. This does
  not affect reproducibility, since the published figures come from the code as it stands, but it
  is a candidate explanation for the implausible absolute values and for the 15-percentage-point
  neutrophil shift under a different normalisation that the manuscript reports. Testing it would
  change the published numbers and was not done.

Nothing derived was committed. The LM22 signature is not redistributed, and
`provenance/artifacts.json` still has 0 entries. The working directory was a scratchpad.

---

## Addendum, 2026-11-19: the residual is the annotation map

Section 3 above left two figures unexplained, the recompute's 0.6434 and 0.8339, and
offered a guess: that its ACS LM22 table had been written by `deconv_lm22_both.py` with
the `COHORT` switch set to the GC6-74 counts. **That guess is refuted, and the real cause
is established.**

### The guess is refuted

With a correct annotation map, `deconv_lm22_both.py` at `COHORT=acs` and `deconv_lm22.py`
write **byte-identical** tables, and both are byte-identical to the validated table of
2026-11-18. The two scripts cannot be the source of a discrepancy between them.

### The cause

The GENCODE gene-to-symbol map must have the three tab-separated columns the analysis
README's `sed` command produces: gene id, gene type, gene name. The working directory
behind the recompute held a **two-column** variant, gene id and gene name, with the same
58,219 rows and so the same row count the record checked.

Every deconvolution script reads that file with
`names=["ens", "type", "sym"]`. Given two columns, pandas fills `sym` with NaN, the
symbol-to-Ensembl dictionary comes out empty, and **every signature gene maps to
nothing**. Neither script failed. `deconv_til10.py` mapped 0 of 170 TIL10 genes and
`deconv_lm22_both.py` 9 of 547, and both wrote proportion tables whose rows summed to 1
and whose cell types looked superficially plausible.

### The demonstration

Running the five composition-alone specifications against the LM22 table built from the
two-column map, at the 144-participant clustering the recompute used:

| Quantity | Broken map, 144 | Recompute reported | Validated map, 142 | Manuscript |
|---|---|---|---|---|
| composition alone, marker-based | 0.710390 | 0.7104 | 0.710105 | 0.710 |
| composition alone, LM22 | **0.643377** | **0.6434** | 0.657293 | 0.657 |
| surrogate signature alone | 0.805900 | 0.8059 | 0.806737 | 0.807 |
| surrogate + marker composition | 0.819109 | 0.8191 | 0.820759 | 0.821 |
| surrogate + LM22 composition | **0.833915** | **0.8339** | 0.810471 | 0.811 |

Both of the previously unexplained figures reproduce to four decimal places. The
non-LM22 rows are untouched, because they never read the LM22 table.

### What this means for the earlier conclusion

Two independent defects were in play, and the record of 2026-11-18 found one of them.

1. **The analysis set.** The recompute computed at 144 participants where the manuscript
   reports 142. This moves the LM22 figures in the third decimal and is what section 2
   established.
2. **The annotation map.** The recompute's LM22 proportions were computed from a
   signature that had mapped to nothing. This is what moved 0.657 to 0.643 and 0.811 to
   0.834.

The conclusion of 2026-11-18 stands: the manuscript's figures are the reproducible ones,
and the deconvolution was never at fault. What is now also true is that the deconvolution
*can* silently produce a table that is not a deconvolution at all, which is a defect of
the scripts rather than of the method. `deconv_til10.py`, `deconv_lm22.py` and
`deconv_lm22_both.py` now abort when the mapping rate collapses, and the analysis README
states the column requirement and how to check it.

The validated absolute values, for anyone checking a future run: LM22 on ACS gives
neutrophils 22.55% and NK cells 19.85% (resting 19.39, activated 0.46) over 542 of 547
genes; TIL10 on ACS gives neutrophils 33.8%, CD4 T 27.3%, CD8 T 12.6%, NK 8.4%, B 7.0%
and monocytes 6.5% over 169 of 170 genes.
