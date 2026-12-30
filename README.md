# Charge against rotation: quasinormal modes at the Cauchy horizon of Kerr-Newman-de Sitter black holes

**Arhan Canli** (Quantavane). Preprint, version 2.0, 31 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

**Credit first.** The critical rotation a_c that separates the two cases close to extremality was found by **S. Hod** in 2018 ([arXiv:1803.05443](https://arxiv.org/abs/1803.05443), equation (36)). He concluded that the criterion below holds for a > a_c; Theorem 6 proves this conclusion. The surface λ = κ₋ was found numerically by A. Davey, O. J. C. Dias and D. Sola Gil ([arXiv:2404.03724](https://arxiv.org/abs/2404.03724), 2024), with the formula for the exponent λ that we use, and they also found the mode of Theorem 7 and its limit; see also M. Casals and C. I. S. Marinho ([arXiv:2006.06483](https://arxiv.org/abs/2006.06483)). The mechanism behind Theorem 6, a small shift of the modes near the horizon that oscillates, is known from H. Yang, A. Zimmerman, A. Zenginoğlu, F. Zhang, E. Berti and Y. Chen ([arXiv:1307.8086](https://arxiv.org/abs/1307.8086)) for Kerr black holes and from O. J. C. Dias, H. S. Reall and J. E. Santos ([arXiv:1808.04832](https://arxiv.org/abs/1808.04832)) for charged fields; Casals and Marinho saw it in computations for charged fields on the black holes studied here. For black holes without charge the inequality λ < κ₋ and the modes at the photon orbit were proved by [Y. Sultan Abylkairov](https://github.com/OpenRSI-Foundation/physics-commons/issues/6290) and [X. Bai](https://github.com/OpenRSI-Foundation/physics-commons/issues/6310) (24 December 2026), and the statement on generic data, for an interval of spins, by [M. Perreault](https://doi.org/10.5281/zenodo.25620982) (25 December 2026); for the whole family without charge see our [earlier preprint](https://github.com/arhancanli/quantavane-kerr-de-sitter-censorship).

Inside a charged or rotating black hole there is a second horizon, the Cauchy horizon, beyond which the past no longer determines what happens. Strong cosmic censorship says that small generic disturbances destroy it. In a universe with a positive cosmological constant Λ disturbances outside the black hole die out fast, and it is not obvious that enough of them reach the inside. Numerical work says: with rotation alone enough of them do, with charge alone, close to the largest possible charge, not always. This paper asks how much charge rotation tolerates, for the simplest kind of wave.

## Results
Kerr-Newman-de Sitter black hole with mass M, rotation parameter a, charge Q, any Λ > 0, and horizons r₋ < r₊ < r_c (subextremal). κ₋ and κ₊ are the surface gravities of the Cauchy horizon and of the event horizon. λ is the Lyapunov exponent of the co-rotating equatorial circular photon orbit: how fast nearby light rays leave it.

H¹ means: square integrable together with the first derivatives. Christodoulou's form of strong cosmic censorship asks, for such waves, that generic disturbances are not of this kind at the Cauchy horizon.

**Theorem 1.** λ < κ₋ if Q² ≤ 2a², and also if r₋ ≤ (2/5) r₊. If Q² ≤ a², then λ < κ₊ < (r₋/r₊) κ₋. The constant 2 cannot be replaced by a number above 2.3438…, the largest root of 4x³ − 48x + 61.

**Theorem 2.** For every large azimuthal number m there is a quasinormal mode with frequency ω = m/b + (λ/2)(√((3+k)/(3−k)) − i) + O(1/m). Here 1/b is the angular velocity of the orbit, and k, between 0 and 3, is an explicit number that measures the charge.

**Theorem 3.** A quasinormal mode that is smooth at the Cauchy horizon has i(ω − mΩ₊)/κ₊ or i[(ω − mΩ₋)/κ₋ + (ω − mΩ_c)/κ_c] equal to an integer. The modes of Theorem 2 do not, for large m.

**Theorem 4.** If λ < κ₋, then the smooth initial data whose solution is in H¹_loc at a given open piece of the Cauchy horizon form a linear subspace of infinite codimension, which is negligible in the sense of category and of measure.

**Theorem 5.** Fix a/M ≥ 0 and Q/M below the extremal values, not both zero. If ΛM² is small enough, there is a mode with frequency near −i√(Λ/3) that has a non-smooth part at the Cauchy horizon, and the exceptional data are again a negligible proper subspace. This needs no condition on λ.

### Close to extremality (new in version 2.0)
Let a_c² = r₊²(1 − 2Λr₊²)/(4 + Λr₊²/3), the critical rotation of Hod. Keep r₊ and a fixed and let r₋ tend to r₊.

| | H¹_loc at the Cauchy horizon | C¹ at the Cauchy horizon |
|---|---|---|
| a > a_c | no, for generic smooth data (Theorem 6) | no, for generic smooth data |
| a < a_c | yes, for all smooth data, **if** two conditions hold (Theorem 8) | no, for generic smooth data (Theorem 7) |
| a = a_c | open | no, for generic smooth data (Theorem 7) |

**Theorem 6.** For a > a_c and all sufficiently small r₊ − r₋ there are modes with 0 < −Im ω < κ₋/2 and a non-smooth part, also where λ ≥ κ₋. So generic smooth data do not lead to H¹_loc on any open piece of the Cauchy horizon.

**Theorem 7.** For every ratio of charge to rotation and small r₊ − r₋ there is a mode with m = 0 and −Im ω = κ₋(1 − g₋(r₊ − r₋) + …), with an explicit g₋ > 0, and it is not smooth.

**Theorem 8.** For a < a_c, every ε > 0 and r₊ − r₋ small enough, every mode with ω ≠ 0 has −Im ω > (1 − ε)κ₋, if the extremal black holes with the same r₊ and this or a smaller rotation have no mode with a real frequency in a certain interval. This condition is proved for small a. To pass from modes to all solutions one also needs that solutions have expansions into modes. For a = 0 this is a theorem of Hintz and Vasy ([arXiv:1512.08004](https://arxiv.org/abs/1512.08004)), who state that it extends to small a.

**How small?** The size of r₊ − r₋ in Theorems 6 to 8 is not computed. In an example with λ > κ₋ (r₊ = 0.2, a² = 0.0082, Λ = 3) we estimate, without a proof, that Theorem 6 starts to hold for all distances only below r₊ − r₋ ≈ 10⁻¹⁴. These are theorems about a limit, not about black holes that one would expect in nature.

## Limits
- Linear, massless, neutral, minimally coupled scalar waves on a fixed black hole. **Not** the Einstein-Maxwell equations, and not the coupled gravitational and electromagnetic waves. For these, numerical work of Sarkar and others ([arXiv:2611.09606](https://arxiv.org/abs/2611.09606)) finds violations close to extremality when the charge dominates; see also the numerical note of [S. Shannon](https://github.com/SamShaStudios/knds-censorship) (December 2026).
- Outside the regions of Theorems 4, 5, 6 and 8 the criteria are silent. They do not say that censorship fails there.
- How small ΛM² has to be in Theorem 5, and how large m has to be in Theorem 2, is not known explicitly.
- The constant 2 is probably not the best one. The figure suggests 2.3438…; this is not proved.
- Smooth data only, and no statement about a single given solution.
- The search for earlier work was limited; it is described in Section 1.3 of the paper. We make no claim of priority.

## Changes since version 1.0
Theorems 6, 7 and 8 are new. Theorems 1 to 5 keep their numbers and proofs. Version 1.0 left open whether Hod's conclusion holds where λ > κ₋; it does. Version 1.0 mentioned Hod's condition only in passing and did not say that he found the critical rotation, and it did not mention that Davey, Dias and Sola Gil found the mode of Theorem 7, nor the work of Yang and others, of Dias, Reall and Santos and of Casals and Marinho on oscillations, and for Λ = 0 the work of Hod from 2012 and of Zimmerman and Mark. This is corrected. See Section 1.5 of the paper.

## Earlier work
See the top of this page and Section 1.3 of the paper. The question for charged black holes is due to Cardoso, Costa, Destounis, Hintz and Jansen ([arXiv:1711.10502](https://arxiv.org/abs/1711.10502)), the role of the co-rotating photon orbit and the step from one mode to generic data to Dias, Eperon, Reall and Santos ([arXiv:1801.09694](https://arxiv.org/abs/1801.09694)), the regularity threshold to Hintz and Vasy ([arXiv:1512.08004](https://arxiv.org/abs/1512.08004)). For Λ = 0 the critical value a/M = 1/2 was found by Hod in 2012 ([arXiv:1207.5282](https://arxiv.org/abs/1207.5282)); it also appears in work of Zimmerman and Mark ([arXiv:1512.02247](https://arxiv.org/abs/1512.02247)). That modes of small black holes converge to those of de Sitter space was proved by Hintz and Xie ([arXiv:2105.02347](https://arxiv.org/abs/2105.02347)) without rotation and by Hintz ([arXiv:2112.14431](https://arxiv.org/abs/2112.14431)) with rotation. For a = 0 Theorem 8 is in our [paper on black holes without rotation](https://github.com/arhancanli/quantavane-near-extremal-censorship), which builds on Hintz ([arXiv:2504.01734](https://arxiv.org/abs/2504.01734)). D. Garman ([record](https://doi.org/10.5281/zenodo.24683510), 30 November 2026) proved with computer assistance, for a small open set of charged and rotating black holes, that there is a mode with a non-smooth part at the Cauchy horizon, slow enough for the criterion up to a certain rotation; so a mode as in Theorem 5 was known for these black holes. For coupled waves on black holes without rotation M. Perreault proved the conclusion of Theorem 5, with computer assistance, on small sets of parameters ([preprint](https://github.com/mik-tf/rnds-grav-em-scc), 25 December 2026).

## Programs
The proofs do not depend on a computer. Details are in `programs/README.txt`.

| Program | What it does |
|---|---|
| `identities_exact.py` | the identities of the proofs of Theorems 1, 2 and 5, exact |
| `orbits_numeric.py` | independent numerical test of Theorem 1, from the metric |
| `figure.py` | computes Figure 1 |
| `modes.py` | quasinormal modes compared with Theorems 2, 3 and 5, numerical |
| `near_extremal.py` | the identities of Sections 6 and 7, exact; modes close to extremality compared with Theorems 6, 7 and 8, numerical |

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
