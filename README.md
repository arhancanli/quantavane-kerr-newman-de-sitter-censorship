# Charge against rotation: quasinormal modes at the Cauchy horizon of Kerr-Newman-de Sitter black holes

**Arhan Canli** (Quantavane). Preprint, version 1.0, 26 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

**Credit first.** The surface that this paper is about was found numerically by A. Davey, O. J. C. Dias and D. Sola Gil ([arXiv:2404.03724](https://arxiv.org/abs/2404.03724), 2024), with the formula for the exponent λ that we use; see also M. Casals and C. I. S. Marinho ([arXiv:2006.06483](https://arxiv.org/abs/2006.06483)). For black holes without charge the inequality λ < κ₋ and the modes at the photon orbit were proved by [Y. Sultan Abylkairov](https://github.com/OpenRSI-Foundation/physics-commons/issues/6290) and [X. Bai](https://github.com/OpenRSI-Foundation/physics-commons/issues/6310) (24 December 2026), and the statement on generic data, for an interval of spins, by [M. Perreault](https://doi.org/10.5281/zenodo.25620982) (25 December 2026); for the whole family without charge see our [earlier preprint](https://github.com/arhancanli/quantavane-kerr-de-sitter-censorship).

Inside a charged or rotating black hole there is a second horizon, the Cauchy horizon, beyond which the past no longer determines what happens. Strong cosmic censorship says that small generic disturbances destroy it. In a universe with a positive cosmological constant Λ disturbances outside the black hole die out fast, and it is not obvious that enough of them reach the inside. Numerical work says: with rotation alone enough of them do, with charge alone, close to the largest possible charge, not always. This paper asks how much charge rotation tolerates, for the simplest kind of wave.

## Results
Kerr-Newman-de Sitter black hole with mass M, rotation parameter a, charge Q, any Λ > 0, and horizons r₋ < r₊ < r_c (subextremal). κ₋ and κ₊ are the surface gravities of the Cauchy horizon and of the event horizon. λ is the Lyapunov exponent of the co-rotating equatorial circular photon orbit: how fast nearby light rays leave it.

**Theorem 1.** λ < κ₋ if Q² ≤ 2a², and also if r₋ ≤ (2/5) r₊. If Q² ≤ a², then λ < κ₊ < (r₋/r₊) κ₋. The constant 2 cannot be replaced by a number above 2.3438…, the largest root of 4x³ − 48x + 61.

**Theorem 2.** For every large azimuthal number m there is a quasinormal mode with frequency ω = m/b + (λ/2)(√((3+k)/(3−k)) − i) + O(1/m). Here 1/b is the angular velocity of the orbit, and k, between 0 and 3, is an explicit number that measures the charge.

**Theorem 3.** A quasinormal mode that is smooth at the Cauchy horizon has i(ω − mΩ₊)/κ₊ or i[(ω − mΩ₋)/κ₋ + (ω − mΩ_c)/κ_c] equal to an integer. The modes of Theorem 2 do not, for large m.

**Theorem 4.** If λ < κ₋, then the smooth initial data whose solution is in H¹_loc at a given open piece of the Cauchy horizon form a linear subspace of infinite codimension, which is negligible in the sense of category and of measure.

**Theorem 5.** Fix a/M ≥ 0 and Q/M below the extremal values, not both zero. If ΛM² is small enough, there is a mode with frequency near −i√(Λ/3) that has a non-smooth part at the Cauchy horizon, and the exceptional data are again a negligible proper subspace. This needs no condition on λ.

## What it means
H¹ means: square integrable together with the derivatives of order one. Christodoulou's form of strong cosmic censorship asks, for such waves, that generic disturbances are not of this kind at the Cauchy horizon. The theorems say that this is so where charge is not too large compared with rotation, or the inner horizon is small, or the black hole is small compared with the size of the universe and not too close to extremality.

**Outside these regions the criteria are silent.** They do not say that censorship fails there.

## Limits
- Linear, massless, neutral scalar waves on a fixed black hole. **Not** the Einstein-Maxwell equations, and not the coupled gravitational and electromagnetic waves. For these, numerical work of Sarkar and others ([arXiv:2611.09606](https://arxiv.org/abs/2611.09606)) finds violations close to extremality when the charge dominates.
- Close to extremality with dominating charge the theorems say nothing. Numerical work finds that the conclusion fails there if r₊/r_c is not small.
- How small ΛM² has to be in Theorem 5, and how large m has to be in Theorem 2, is not known explicitly.
- The constant 2 is probably not the best one. The figure suggests 2.3438…; this is not proved.
- Smooth data only, and no statement about a single given solution.
- The search for earlier work was limited; it is described in Section 1.3 of the paper. We make no claim of priority.

## Earlier work
See the top of this page and Section 1.3 of the paper. The question for charged black holes is due to Cardoso, Costa, Destounis, Hintz and Jansen ([arXiv:1711.10502](https://arxiv.org/abs/1711.10502)), the role of the co-rotating photon orbit and the step from one mode to generic data to Dias, Eperon, Reall and Santos ([arXiv:1801.09694](https://arxiv.org/abs/1801.09694)), the regularity threshold to Hintz and Vasy ([arXiv:1512.08004](https://arxiv.org/abs/1512.08004)). Hod ([arXiv:1803.05443](https://arxiv.org/abs/1803.05443)) treated the limit of extremality to leading order. That modes of small black holes converge to those of de Sitter space was proved by Hintz and Xie ([arXiv:2105.02347](https://arxiv.org/abs/2105.02347)) without rotation and by Hintz ([arXiv:2112.14431](https://arxiv.org/abs/2112.14431)) with rotation. D. Garman ([record](https://doi.org/10.5281/zenodo.24683510), 30 November 2026) proved with computer assistance, for a small open set of charged and rotating black holes, that there is a mode of this kind with a non-smooth part at the Cauchy horizon, slow enough for the criterion up to a certain rotation; so a mode as in Theorem 5 was known for these black holes. For coupled waves on black holes without rotation M. Perreault proved the conclusion of Theorem 5, with computer assistance, on small sets of parameters ([preprint](https://github.com/mik-tf/rnds-grav-em-scc), 25 December 2026).

## Programs
The proofs do not depend on a computer. Details are in `programs/README.txt`.

| Program | What it does |
|---|---|
| `identities_exact.py` | the identities of the proofs, exact |
| `orbits_numeric.py` | independent numerical test of Theorem 1, from the metric |
| `figure.py` | computes Figure 1 |
| `modes.py` | quasinormal modes compared with Theorems 2, 3 and 5, numerical |

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
