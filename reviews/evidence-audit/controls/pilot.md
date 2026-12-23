# A small paired test of both structural controls

**All 32 local predictions passed the input and scoring checks.** The eight families each contributed two pairs. The first pair tests the effect of restoring the original residues in one training domain. The second tests the comparison between stochastic attention (SA) and consensus with noise at similar distances from the training set. These pairs test the procedure. Their selection and size preclude a conclusion about which method typically scores higher.

We used the first shortened stored row in each family and the first SA row with a match in the [two-percentage-point analysis](../consensus/methods.md). The match limits the difference in identity to the nearest stored row. All eight SA cases came from the first chain. WW had too few pairs for the original diversity comparison and appears here only to check that the procedure works. See the [fixed input list](pilot_panel.csv) and [protocol](protocol.md).

## Mean TM-score across the observed reference domains for each prediction

All entries use the same local ESMFold implementation. Each cell represents one prediction. Higher scores indicate closer agreement with the reference. Each pair has its own source rows.

| Family | Filtered | Intact | SA | Consensus with noise |
|---|---:|---:|---:|---:|
| RRM | 0.7064 | 0.6528 | 0.8247 | 0.9238 |
| SH3 | 0.8898 | 0.8764 | 0.8500 | 0.8644 |
| WW | 0.6043 | 0.6198 | 0.5792 | 0.3680 |
| Kunitz | 0.7907 | 0.7702 | 0.9024 | 0.9149 |
| zf-C2H2 | 0.7062 | 0.7236 | 0.5468 | 0.6327 |
| PDZ | 0.7713 | 0.7809 | 0.9354 | 0.9061 |
| Pkinase | 0.8592 | 0.8529 | 0.9053 | 0.9061 |
| Defensin_beta | 0.5924 | 0.5867 | 0.6009 | 0.5854 |

**Restoring residues can move the score either way.** It increased the reference-normalized score in three examples and decreased it in five. In Pkinase, restoring 28 residues to WEE1_HUMAN/299-569 increased the aligned count from 242 to 244. The fraction of the predicted domain aligned fell from 99.6% to 90.0%, since the length grew from 243 to 271. The score normalized by predicted length fell from 0.8984 to 0.8066. The much smaller change in the reference-normalized score illustrates why both coverage fractions matter.

**The matched control comparison is feasible.** The SA and consensus examples had very similar reference scores in Pkinase, with a difference below 0.001. The RRM pair favored consensus with noise and the PDZ pair favored SA. Sampling across chains would be necessary to estimate a family mean. A single comparison does not determine whether the predictor systematically rewards family-typical sequences.

The [per-prediction results](pilot_scores.csv) include both scores, both coverage fractions, confidence, lengths and runtime. [Pairwise differences](pilot_differences.csv) use intact minus filtered and SA minus consensus with noise. All scores are predictions of structural similarity. The comparison provides no experimental measurement of whole-protein function.
