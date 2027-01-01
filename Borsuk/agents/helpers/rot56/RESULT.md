# Weight C in dimensions 5 and 6

**Numerical: the .9999 finite proxy exceeds one robustly in n=6, not in n=5.** Both high-radius n=6 source tips exceed one on fresh frames even at the pessimistic support weights and at .99999. The best n=5 source value is .678; supplemental exact-Jung stress reaches .902 but not one.

Fresh .9999 results (all numerical; interval uses the ε=10⁻⁴ support box):

| n / case | C mean ± SE | Plain | ESS | Support interval | Literal 2.5 |
|---|---:|---:|---:|---:|---:|
| 5 regular tip, r=.4065 | .678 ± .011 | 1.194 | 4376 | [.591,.766] | 1.175 |
| 5 exact-Jung stress, r=5/12 | .902 ± .013 | 1.562 | 4373 | [.811,.994] | 1.529 |
| 6 regular tip, r=.4278 | 1.550 ± .018 | 2.226 | 3241 | [1.068,2.202] | 2.226 |
| 6 thin tip, r=.4278 | 1.540 ± .018 | 2.229 | 3203 | [1.063,2.154] | 2.229 |
| 6 far (hard) | 1.070 ± .017 | 1.861 | 2490 | [.666,1.573] | 1.861 |

- **Numerical sensitivity:** at .995/.999/.9999/.99999, C gives 1.239/1.030/.902/.894 for the 5D Jung stress and 1.750/1.585/1.550/1.548 for the 6D regular tip. Thus .995 gives a spurious 5D >1 if used as evidence for .9999. The 6D regular tip's pessimistic ε signed score is +5.19 SE at .9999 and +5.08 SE at .99999.
- **Numerical evidence:** [PANEL.tsv](PANEL.tsv) screens 12 hard, six controls and 12 tips; [STRESS.tsv](STRESS.tsv) adds 11 source cases. [FRESH.tsv](FRESH.tsv), [PAIRS.tsv](PAIRS.tsv) and [DEEP.tsv](DEEP.tsv) give nested independent panels, counts and residuals. Ball/smooth control counts were zero. All attempted unit-pair extensions in the reported panels were accepted.
- **Numerical replay:** [REPLAY.md](REPLAY.md) gives commands. Of 692 rows audited, all available source hashes matched. Maximum positive squared diameter/radius residuals were 3.1×10⁻¹⁵ / 7.8×10⁻¹⁶; no inverted support box. The first dense scan hit its edge cap; the smaller retry completed.
- **Scope:** width boxes condition on compatible supports and do not give confidence intervals; SEs are frame sampling only. Finite near-unit chords neither upper-bound continuum counts nor establish exact continuum unit chords. No continuum B claim.
