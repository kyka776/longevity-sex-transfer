# Gate 0 feasibility audit

Audit date: 2026-07-29

Decision: **GO for six tissues; brain excluded**

## Gate checklist

| Requirement | Evidence | Decision |
|---|---|---|
| Female processed metabolomics available | Official Greenfield et al. Appendix S2 contains individual male and female samples for Plasma, Liver, Muscle, Kidney, Gonadal and Inguinal | GO |
| Sample IDs and tissues unambiguous | Six worksheets map directly to tissues; treatment labels include sex suffix; duplicate sample and animal keys are zero | GO |
| Secondary analysis permitted | Article and supplementary workbook are distributed under CC BY 4.0 | GO |
| Sex-specific lifespan targets defensible | Target table cites the primary lifespan publications and locks roles before female predictions | GO with documented design mismatch |
| Assay/batch compatibility assessable | Both sexes occur in the same workbook and assay families; injection-order checks are recorded where metadata exist | GO with baseline-sex diagnostic |
| Exact brain comparison possible | Brain is absent from the open workbook | NO-GO for brain only |

## Files found

- `ACEL-24-e14465-s003.xlsx`: processed, SERRF-normalized individual-sample
  metabolomics and sample metadata, six tissues.
- `ACEL-24-e14465-s001.xlsx`: supplementary tables used for source auditing,
  not an analysis matrix.
- Bretton et al. code repository at audited commit
  `b9ece83ab48ddc727884f09d5be7a6c8907bb4c2`.
- ELITE/Synapse record `syn64322332`: registered-access route. The regional
  backend returned `GEO_RESTRICTION` during this audit, so no controlled or
  gated content was retrieved.

The analysis proceeds from the official CC BY workbook, not from the blocked
portal route. The workbook SHA-256 is
`ec7ad8b0e024ec65ca7c132e984f735a6f0e774204b38abe8ba0de7d0c49fb0c`.

## Mapping and quality

| Tissue | Samples | Male | Female | Features |
|---|---:|---:|---:|---:|
| Gonadal | 176 | 94 | 82 | 608 |
| Inguinal | 176 | 94 | 82 | 762 |
| Kidney | 172 | 92 | 80 | 946 |
| Liver | 177 | 95 | 82 | 577 |
| Muscle | 143 | 86 | 57 | 1,048 |
| Plasma | 176 | 94 | 82 | 1,038 |

Minimum intervention/sex/tissue group size is seven. No duplicate sample IDs
or animal keys were found. One plasma technical sample ID is blank in the
workbook; the biological source label is present, so the parser creates and
flags a deterministic composite ID. One kidney and one liver sex cell are
`n/a`; the unambiguous treatment suffix supplies and flags the sex. These two
repairs affect identifiers/metadata only, not intensities or targets.

Injection order is missing for some tissue worksheets. Where present, a
male/female Mann–Whitney comparison is not significant (`p = 0.133`, `0.588`,
and `0.632` for Kidney, Muscle, and Plasma). This is not proof of no batch
effect. The mandatory control-only sex classifier found strong baseline sex
separation, which is carried forward as a major transfer limitation.

## Prior-art and licensing audit

The audited upstream repository already contains leakage-aware nested
leave-one-intervention-out code and female-only analyses. It does not contain
the frozen male-to-female transfer with prelocked female targets and the
falsification suite implemented here.

The repository has no declared software license. This project therefore uses
an independent implementation and does not redistribute upstream source code
or figures. The CC BY workbook is fetched from the publisher deposit and kept
outside Git.

## Gate 0 conclusion

The accessible source supports a defensible, animal-level frozen transfer test
in six tissues. Missing brain data and non-identical lifespan cohorts narrow
the claim but do not block the stated falsification experiment. Gate 0 is GO
under those constraints.
