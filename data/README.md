# Third-party and derived data shipped in this directory

## til10/TIL10_signature.txt

The TIL10 signature matrix of quanTIseq (Finotello et al. 2019), 170 genes and 10
immune cell types.

**This file is NOT covered by this repository's MIT licence.** quanTIseq is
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

It can also be re-derived from the deposit's own public metadata by
`code/derive_participant_map.py`, with the four validation checks reported in
section 1 of the paper, so you need not trust this copy.

SHA-256: f01b69abd1ac24e86fe1df0ceb56f459dc4c2f60f9d4ae26a1f277ed9bcf688b
Bytes: 32174
