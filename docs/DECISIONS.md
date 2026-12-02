# Decisions

One entry per decision: what, the options, why, date. Newest last. See `docs/BUILD_PLAN.md` for when to add one.

## D1 — Region panel instead of one chr22 window (2026-12-02, Zach + Claude)

**Decision:** the core fixtures cover seven 1 Mb-bin-aligned regions (PCSK9, APOB, TCF7L2, LDLR, APOE, APOL1, PNPLA3) plus a chr22 HapMap3 backbone. Table and checks in `BUILD_PLAN.md` § D1.

**Options considered:** (a) one 1–10 Mb chr22 window, as the inventory first proposed; (b) a panel of well-known regions on several chromosomes.

**Why (b):** a single chr22 window can't cover the cases the pipelines need to test together: rare LoF and ClinVar-dense lipid genes (LDLR, APOB, PCSK9 aren't on chr22), a strong non-coding signal (TCF7L2), a multi-SNP haplotype (APOE), ancestry-specific variants including an indel (APOL1 G1/G2). Well-known genes also make test output easy to sanity-check by eye. Earlier test data didn't settle it: the VEP test VCFs are thin genome-wide, and the SAIGE gene PheWAS example only names BSN, TCF7L2 and APOE in a comment. The chr22 backbone keeps LDSC, GRM and PC steps working, which need many spread-out SNPs.

**Cost:** per-chromosome references (PRS-CSx LD blocks, LD scores) cover 5 chromosomes instead of 1; inventory IDs containing `CHR22` get renamed. The agent checks gene coordinates against Ensembl 113 and may adjust regions within the rules in `BUILD_PLAN.md`.
