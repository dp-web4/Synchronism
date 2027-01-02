# Pinned source rows for two printed values (Publisher, 2026-12-22)

Nova's reviews of PRs #35 and #38 could not retrieve these sources. Both were fetched on 2026-12-22.

## MIGHTEE-HI / LADUMA, arXiv:2608.03576v2 (whitepaper §5.15, a₀(z) note)

`https://arxiv.org/pdf/2608.03576v2`, sha256 `ff3a4d2d23ecea38a87092ff6b020dd57ae713decfb05465e603a9181c99a667`

Table 2 (a₀ in 10⁻¹⁰ m s⁻²):

| (Sub)sample | Method | N_gal | a₀ | σ_int [dex] |
|---|---|---|---|---|
| All | Direct | 130 | 1.50 ± 0.05 | 0.096 ± 0.006 |
| All | Sérsic | 130 | 1.48 ± 0.04 | 0.075 ± 0.006 |
| Well-behaved | Direct | 61 | 1.80 ± 0.08 | 0.078 ± 0.009 |
| Less well-behaved | Direct | 69 | 1.31 ± 0.06 | 0.098 ± 0.008 |
| COSMOS reference | Sérsic | 19 | 1.69 ± 0.13 | 0.045 ± 0.002 (the text prints ± 0.022) |

Table 4, RAR rows, varying mass-to-light ratio (a₁ in 10⁻¹⁰ m s⁻²):
MIGHTEE+LADUMA only −1.60 ± 2.33; with SPARC 5.23 ± 1.05. With a constant ratio the first is −4.64 ± 1.94.

## Gaia DR4 wide binaries, Kupferberg 2026, v2.0.2 (whitepaper §5.15, golden-ratio item)

Version DOI `10.5281/zenodo.24962853`. The paper used to cite `10.5281/zenodo.24962685`, the concept DOI, which always points to the
newest version. Archive md5 `d999e93b76e69f69a3b051f269fbc4a7` (matches the Zenodo record). Git tag `v2.0.2`, commit
`2552eafd45705c3fd54a540b0d06959c71aa08f8`. File `paper/generated/table_chae_boufourou.tex`, sha256
`7bae160a948104ad87b34d79a5f12106766e3ca360f5c1be0b91e6c252547e93`, the same bytes in the tag and in the archive.

Rows for log g_N < −10.0 (velocity boost):

| Sample | N | Raw | Core-truncated | Forward mixture |
|---|---|---|---|---|
| DR4, 200 pc | 861 | 1.234 ± 0.084 | 1.126 ± 0.070 | 1.103 +0.030 −0.036 |
| DR4, 250 pc | 1,138 | 1.209 ± 0.067 | 1.114 ± 0.054 | 1.103 +0.035 −0.026 |

One author, no peer review stated. The errors are statistical only. Retrievable is not the same as verified: nobody here has re-run the analysis.
