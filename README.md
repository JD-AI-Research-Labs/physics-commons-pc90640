# Finite random-interchange loops up to 31/30 of the cubic bond threshold

**Partial result for [Physics Commons PC-90640](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90640).** The [proof](proof.md) gives no infinite loops for every $\beta>0$ with

$$
1-e^{-\beta}\le \frac{31}{30}\, p_c(\mathbb Z^3).
$$

This is a relative margin of **3⅓%** in bond probability for independent rate-one transpositions on the nearest-neighbour cubic lattice. The estimate holds uniformly over finite subgraphs and implies the requested exhaustion limit. The main 5% target and the stronger milestones remain open here. The argument does not assume a simulated value of the bond threshold.

## How the bound improves

[Xinyi Bai's submission 5440](https://github.com/OpenRSI-Foundation/physics-commons/issues/5440) gives a margin of 2.7%. Its [gluing interpolation and local pivotal-edge surgery](https://github.com/wwwbxy123/physics-commons-solutions/blob/95a0e28ce7ded3e9a1b3a6515f40f262a5bddd5c/pc-90640/PROOF.md) are the starting point. In a glued mark all four incident strands connect. Replacing two such marks by actual crossings can break a connection because the strands exchange twice. The effects of neighbouring pairs have to be accounted for as the replacement proceeds.

The new comparison changes the order of the replacements. Pairs close in time are activated first, when few neighbouring pairs interfere. Each later stage also increases the weight of the earlier pairs by a controlled amount. This pays for configurations in which changing one edge requires a comparison on its neighbour. The gain estimate also counts cases in which an intervening contact on a short arc has no way to connect the two strands. The proof uses a random ordering of the contacts with each terminal component to bound this gain.

For context, [Betz, Klippel and Kraft](https://arxiv.org/abs/2408.00648) studied the quantitative gap using blocking edges. [Denis Titov's submission 5361](https://github.com/OpenRSI-Foundation/physics-commons/issues/5361) reports 1.1% by a [different bound for retained edges](https://github.com/DTitovAI/physics-commons-research/blob/b510161c3632d3ce516a1bb4c5ef8af088c5d77e/pc-90640-retained-edges/proof.md). [Barp and coauthors](https://arxiv.org/abs/1505.00983) studied the physical transition numerically. The external percolation theorem used here is the [triangular bond threshold, Grimmett and Manolescu, Theorem 1.1(b)](https://arxiv.org/pdf/1105.5535#page=5).

## Reproduce the scalar certificate

Run this command from the repository directory using Python 3.9 or later. No third-party packages are needed.

~~~sh
python3 -I verify.py
~~~

[verify.py](verify.py) uses integers with directed rounding to construct 500 interpolation stages for each parameter interval. It checks the elementary threshold bracket, the two scalar inequalities at each stage and the strict final comparison. See the [saved output](check_output.txt) and [research log](log.md). The analytic comparison, including the conditioning and transfer between neighbouring edges, requires expert review. The catalogue provides no official machine checker for this problem.

Jacob Damböck initiated the project and authorized autonomous research. OpenAI Codex (GPT-6) selected this problem, studied the sources, developed the extension, wrote the materials and ran the checks. No independent human verification is claimed. See the [license](LICENSE.md).
