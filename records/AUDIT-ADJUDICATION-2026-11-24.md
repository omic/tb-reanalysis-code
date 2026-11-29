# Literature audit: inter-rater agreement and the adjudicated count

**2026-11-24.** The audit's headline rested on one reader, with a second pass by
the same reader, so no inter-rater statistic existed. Two blinded second passes
were run and the disagreements adjudicated by rereading the passages. This records
all of it, including the original count, which is not withdrawn but superseded.

## The four counts

| pass | not stating the unit / reanalysing | note |
|---|---|---|
| first pass (original) | **24 of 29** | one reader, second pass by the same reader |
| single blinded second reader | **24 of 30** | one session, no delegation, no access to the first pass |
| committee | 23 of 30 | see the caveat below |
| **adjudicated, adopted** | **24 of 30** | reached by rereading, independently of the single reader, and agreeing with it |

**The headline moves from 24 of 29 to 24 of 30.** The numerator is unchanged. The
denominator gains one record. Stated plainly rather than by presenting only the
new figure.

### Agreement, first pass against the single blinded second reader

- all-class agreement 80.6%, Cohen's kappa **0.639**
- on the decision the headline rests on (not stated / stated / not a reanalysis):
  agreement 83.3%, Cohen's kappa **0.667**
- 36 records comparable; 2 excluded because full text would not retrieve

For the committee pass the same figures are 77.8% / 0.601 and 80.6% / 0.622.

### The committee pass, described as what it was

The first blinded pass **fanned out to five parallel readers** for 27 of the 38
records, which it disclosed unprompted. Agreement between one reader and a
six-reader committee is not inter-rater agreement between two readers, so its
kappa must not be reported as the conventional statistic. It is kept because it
produced real information: it independently found the same denominator
instability, and it was the pass that first identified the wrong-unit category.
The statistic a reviewer expects is the single-reader one above.

## The denominator is less stable than the numerator

**Five of the seven disagreements concerned whether a paper uses the data at all,
not which unit it analysed.** The committee pass showed the same pattern, five of
eight. This is a limit on the denominator and it belongs in the paper: the count
of reanalyses is softer than the count of reanalyses that state their unit,
because deciding whether a paper reuses sample-level data from a supplementary
dataset list is harder than reading its methods for an analysis unit.

## The seven disagreements, adjudicated

| record | first pass | adjudicated | basis |
|---|---|---|---|
| 7248089 | cites accession, no sample-level reuse | **reanalyses; unit not stated** | the first pass's own recorded passage describes identifying differentially expressed exon junctions in the RNA-seq data. Its class contradicted its own quote. |
| 7854984 | cites accession, no sample-level reuse | **reanalyses; unit not stated** | its own passage: "Raw count tables for both ACS (exon junction counts) and GC6-74 ... were downloaded from GEO [ACS: GSE79362 ...]" |
| 8189907 | reanalyses; unit not stated | **reanalyses; unit not stated** (unchanged) | the body genuinely lacks the accession, but the dataset annotations are in Supplementary Table 2, which PMC does not serve. The first pass quotes "Dataset B consists of the following series ... GSE79362". Dataset B is 1,999 whole-blood RNA-seq transcriptomes classified per sample. |
| 11328481 | reanalyses; unit not stated | **accession not in full text** | verified directly: zero occurrences of GSE79362 and zero of "tubercul" in the served full text. |
| 7547102 | states samples treated as independent | **reduces to one sample per participant** | see below. This empties the independence class. |
| 13370468 | reanalyses; unit not stated | **reduces to one sample per participant** | "While this effectively limited the number of samples for both TB progressors and non-progressors to a single transcriptome" |
| 5689825 | accession not in full text | **originating study (new class)** | see below. |

## Two new classes

### 1. Asserts a wrong analysis unit: 5 records

Every one of the five was inside the first pass's "not stated", so the class is a
strict refinement of it and the headline count does not change. It is a stronger
statement than "not stated", and the paper should make it:

- **12101067** files the deposit's 355 runs under "Total number of patients" and
  "Number of patients enrolled", split 110 / 245 "patients"
- **11063471** labels the counts "Samples" in its Table 1 and re-labels the same
  numbers "168 patients with LTBI, and 109 patients with active TB" in the text
- **6478271** "In total these datasets include 3,083 individuals", of 3,083
  transcriptome profiles
- **13518882** figure legend "n = 76 / n = 99" against its own methods' 40 and 104
- **7033432** "Each data point represents the PSV from a single individual", where
  progressors contribute several points each

So the 30 reanalysing records divide as **19 silent on the unit, 5 asserting a
wrong unit, 6 stating an explicit unit**.

### 2. Originating study: 1 record

**5689825** is Scriba and colleagues 2017, which lists GSE79362 under its own
"Accession numbers". It is the study that deposited these data, not a reanalysis
of the deposit, and the accession is present in its text, so neither the first
pass's class nor the second readers' was right. It belongs out of the denominator
as the data generator.

## The independence example in the main text is misattributed

Section 4 currently offers 7547102 as the one paper stating the convention
explicitly. In that paper the sentence sits immediately after "Prior to performing
this procedure for time since TB exposure on the GC6-74 training set", and it
reads "Where longitudinal data were available for individual macaques or persons,
each time point was considered as an independent sample." It governs the
time-since-exposure models on GC6-74 and the macaque data.

For the ACS deposit the same paper uses the "highest 6-gene score observed per
individual in the ACS cohort (n = 74 nonprogressors, n = 31 progressors)", which
is one value per person.

So the quotation is accurate and the attribution is not. The paper does state the
convention, for a different cohort. **No audited record states that it treated
this deposit's runs as independent**, and Table 2's count for that class becomes
zero. A replacement passage is drafted in
`review/CR2-DISCLOSURE-DRAFTS-2026-11-24.md`, Draft D, and is not yet applied.

## Provenance

Record classifications were made from full text retrieved through PubMed Central.
Both blinded passes were instructed not to read this repository, and the single
reader confirmed it read all 38 records itself and delegated nothing. Per-pass
CSVs are kept with the session working files; the adjudicated classes above are
the ones to carry into `supplementary_audit_table.csv`, which has NOT yet been
updated.
