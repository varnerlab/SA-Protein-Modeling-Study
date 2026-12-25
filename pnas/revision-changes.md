# Register of changes, PNASNEXUS-2026-01356

Every marked passage in the manuscript is listed here with the reason it changed. The colors
in the marked PDF say who prompted a change; this file says what the change was and which
reviewer comment it answers, which is what the point-by-point response needs.

Mark each change in the source with the macro that matches its cause, defined in
[revision-marks.tex](revision-marks.tex):

| Macro | Color | Cause |
|---|---|---|
| `\rone{...}` | blue | Reviewer #1 asked for it |
| `\rtwo{...}` | purple | Reviewer #2 asked for it |
| `\gfix{...}` | brown | We found it ourselves during reanalysis |
| `\cut{...}` | struck grey | Removed from the submitted version |

Build the marked version with `make`, and the version to submit as the revised manuscript
with `make final`. Both come from the same source, so they cannot disagree about content.

## Reviewer #1

None recorded yet.

## Reviewer #2

None recorded yet.

## Corrections we identified

### Generation temperature: ceiling replaced with nearest integer

**Where.** `main.tex`, Algorithm 1 and two Methods passages; `si-appendix.tex`, the PCA
sensitivity study and the SI copy of Algorithm 1. Five statements in total.

**What was wrong.** The manuscript specified the generation inverse temperature as
$\beta_{\mathrm{gen}} = \max(\lceil 2\beta^* \rceil, 5)$, taking the ceiling. The
implementation at `code/pfam-families/run_pfam_families.jl:265` computes
`round(Int, max(2 * β_star, 5))`, taking the nearest integer.

**Which is right.** The implementation. Every tabulated value in the paper came from it. The
`β_generation` column of `code/pfam-families/data/pfam_family_summary.csv` matches the
nearest integer for all eight families, and the SI PCA sensitivity table does too, where
$\beta^* = 3.23$ is tabulated as $\beta_{\mathrm{gen}} = 6$ rather than the 7 a ceiling would
give.

**Scope.** The text was wrong for four of the eight families: zf-C2H2 is 9 and not 10, and
PDZ, Pkinase and Defensin_beta are 6 and not 7. RRM, SH3, WW and Kunitz are unaffected,
because $2\beta^*$ falls on the same integer under either rule. The retrieval temperature is
unaffected in all eight families, since $20\beta^*$ lands away from a rounding boundary, and
the manuscript states it as $\beta_{\mathrm{ret}} \approx 20\beta^*$ in any case.

**What changed.** The five statements now read $\mathrm{round}(\max(2\beta^*, 5))$, which is
the implementation's order of operations. No result, table or figure changes, because none of
them ever used the ceiling.

**Note for the expanded benchmark.** Julia's `round` breaks ties to even, so a family whose
$2\beta^*$ landed exactly on a half-integer would round to the nearer even integer. That is
upward from 5.5 to 6 but downward from 6.5 to 6, so the direction depends on which integers the
value sits between and cannot be stated as a single rule. No family in the published eight is
within a rounding boundary of that case.

The expanded run was checked rather than assumed. Across all 675 fold records of the
120-family run, no value of $\max(2\beta^*, 5)$ lands on a tie boundary, and the closest any
comes is 0.031 away, in PF00686 fold 1, where $2\beta^*$ is 6.4687 and rounds to 6. The tie
rule therefore never applies to any reported temperature.
