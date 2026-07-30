# NTBLCP TB data — foundation for sub-national TB incidence modelling

Source: **NTBLCP 2023 Annual TB Report** (Federal Ministry of Health, Nigeria).
URL: https://ntblcp.org.ng/resources/2023-annual-tb-report/

Every value in `../../analysis/tb_subnational/01_foundation.R` is transcribed from a
named figure/table in that report, with the page number cited inline. This report is
the first of a planned multi-year panel (target 2015–2025); earlier annual reports are
still to be sourced to complete the state × year panel.

## What this report provides (2023)

| Layer | Content | Report source |
|---|---|---|
| **Layer 1 — notification rate** | State CNR /100k, all forms | Figure 13, p.28 |
| Change signal | State % increase 2022→2023 (case counts) | Figure 14, p.28 |
| **Detection covariate** | GeneXpert coverage (% of LGAs), by state | Figure 3, p.18 |
| National benchmark | Estimated burden vs notified, 2016–2023 | Figure 10, p.25 / Fig 38, p.66 |
| Identification lever | GeneXpert / DOTS / microscopy scale-up, 2011–2023 | Table 2, p.16 |
| National estimate | WHO 2022: incidence 479k (312–680k), 219/100k; Tx coverage 59%; CFR 21% | Table 1 / Fig 2, p.15 |

## Data-quality flags (do not silently "clean")

1. **Figure 3 (Xpert coverage) prints "Katsina" twice** (57% and 38%) and omits **Kaduna**.
   One of those is almost certainly Kaduna. The script keeps Katsina = 57% (first
   occurrence) and records the 38% row as Kaduna **with a `flag`**, pending visual
   re-check of the figure. Treat both as provisional.
2. The report is watermarked **DRAFT** and has internal inconsistencies (e.g. foreword
   "100% of target"/"93% TSR" vs body; detection rate labelled 74% in Fig 7 but "75%
   treatment coverage" in text; a "24% contribution in 2024" typo on p.36). Numbers here
   are taken from the **figures**, which are the most granular source, but the state
   values should be reconciled against the final published report when available.
3. State **population denominators are NOT in this report**. Layer 1 uses the CNR the
   report already computed. Deriving absolute notifications, or re-deriving rates, needs
   NBS / WorldPop 2023 state projections (covariate-set task).
