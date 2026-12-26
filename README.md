# The Aviles–Giga Γ-limit on Riemannian surfaces

**Peiwei Wu and Qian Peng** · December 27, 2026  
Version 1.1.0 · [Zenodo concept DOI 10.5281/zenodo.25667016](https://doi.org/10.5281/zenodo.25667016) · [Citation](CITATION.cff)  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Manuscript](main.pdf) · [LaTeX source](main.tex) · [Arithmetic checks](verify.py) · [Lean 4 archive](curved-surface-aviles-giga-lean4-l106.tar.xz) · [Checksums](SHA256SUMS.txt)

This paper follows [Peng and Wu’s planar free and clamped theorem](https://doi.org/10.5281/zenodo.25660176). It treats scalar potentials on compact smooth Riemannian surfaces, including nonorientable and closed components. A boundary may be Lipschitz, with the metric extending smoothly through the graph.

## Results

The normalization is

$$
I_\epsilon(u)=\frac12\int_\Omega
\left(\epsilon |\nabla_g^2 u|^2+
\frac{(1-|\nabla_g u|^2)^2}{\epsilon}\right)\,dA_g .
$$

| Result | Statement |
| --- | --- |
| Theorem A | A unit gradient has finite free cost precisely when the two horizontally corrected entropy productions are finite measures. Their joint variation equals the cubic jump measure with density $s^3/6$ for jump size $s$. The approximating eikonal potentials have BV gradients and no excess wall mass on the boundary. |
| Theorem B | The exact traces $u=0$ and $\partial_\nu u=-1$ are admissible precisely when $\nu\in H^{1/2}$. The limit retains the scalar trace and charges $4/3$ per unit length of outward gradient trace. |
| Theorem C | The limits hold in strong $W^{1,s}$ for every finite $s\ge1$. Bounded energy gives subsequential strong $W^{1,4}$ compactness with the stated normalizations. The conclusion for almost minimizers requires finite limiting infimum. On every sequence attaining the finite limiting cost, the Hessian and well terms each carry half the energy measure on the closure. |
| Theorem D | Local zero states follow geodesic chords or are signed radial distances up to a constant. The global clamped and closed cases correspond to polar disks and two-pole presentations, respectively. |
| Proposition 10.1 | On polar disks with a polar map regular up to the boundary, the clamped cost controls the fourth power of the gradient error from the distance. For the stated class of rotational metrics the sharp constant is twelve times the ratio of area to perimeter. |
| Proposition 12.1 | For eikonal potentials, bounded cubic increments along a sequence of shrinking geodesic balls characterize finite free cost. With the normalization in (36), their measures converge on the closure to the cubic jump measure. Outgoing displacements give a separate formula for the clamped boundary cost. |
| Proposition 12.2 | For displacements prescribed by a smooth vector field, the cubic limit gives the absolute normal component times the interior measure. The outgoing term uses the positive part of the outward component. |

## Reading the proof

Sections 2–3 give the lower bound and identify tangents. The local characteristic argument in Section 10.1 can be read first. Sections 4–7 prove approximation on the closure. Equation (9) gives the curvature terms and (16)–(18) show how they cancel for opposite data. Section 8 recovers diffuse layers in the given metric. Section 9 treats the exact clamp, including the contact set of the distance function. Section 11 gives compactness and convergence of the infima.

Section 12 first averages over two-dimensional disks of tangent vectors. The bound on smaller disks then gives the formula for a prescribed direction, uniformly on bounded sets of continuously differentiable fields for each fixed test.

Lemma 9.1 identifies the weak limits in (26) of both the scalar averaged cut cost and its two normal components in the doubled angle. The interior contribution comes from contact jumps not shared by the distance. The boundary contribution is supported on the reversed trace. This permits averaging over the upper half of the threshold interval.

Lemma 7.1 uses the product
$(\Psi(p)-\Psi(q))\cdot(p-q)$ in (22). At $p=q$ the lifted angle difference is zero and both sides vanish. Section 9.4 retains this form for small discrepancies. The wall estimate used in Sections 7.3, 9.2 and 9.6 divides only where the traces are distinct.

## What Lean 4 verifies

Version 1.1.0 adds a partial formalization. The statements and proofs of Theorems A–D are unchanged. The passage to surface measures, Sobolev trace and extension arguments, and construction of recovery sequences remain analytic.

| Part of the paper | What the companion proves |
| --- | --- |
| Local identities and jump costs | Moving-frame and normal-coordinate jet identities, the signed determinant estimate, the cubic jump law and the reversal cost $4/3$ |
| Opposite sublevels | A finite mesh count and cancellation under the stated incidence, Euler and angle hypotheses |
| Lemma 7.1 and approximation | The angular estimate in lifted coordinates, estimates for the flat lens and bounds for prescribed patches |
| Boundary data | A fractional regularity criterion for the boundary differential in a graph chart |

The archive contains 45 Lean modules with 258 project theorems and lemmas. The recorded Nanoda check covers 46,554 declarations including dependencies. The full proofs of Theorems A–D remain outside the formalization.

To check the downloaded files and inspect the proofs, run these commands in the package directory before rebuilding the PDF.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
tar -xJf curved-surface-aviles-giga-lean4-l106.tar.xz
(cd LEAN_BUNDLE && shasum -a 256 -c SHA256SUMS)
~~~

Start with `LEAN_BUNDLE/SCOPE.md` for the hypotheses and `coverage.json` for links between the paper and individual results. The bundle’s `verification.json` records the toolchain, checks and source hash for the original manuscript. Its DOI and hash refer to version 1.0.0. The outer checksum file covers this package. The bundle’s README describes the Linux environment used for replay.

## Reproducing the calculations

Run the two commands below from this directory. The script uses Python 3 and its standard library. The manuscript builds from one source file with Tectonic. Both illustrations are drawn in TikZ.

~~~sh
python3 verify.py
tectonic main.tex
~~~

The script raises an exception if a check fails and exits with status 0 on success.

| Calculation | Scope |
| --- | --- |
| Fluxes and Hessians | A rational grid for the cubic identities, mixed Hessian entries, radial curvature and the spherical annulus |
| Equation (2) | 108 normal-coordinate jets with mixed derivatives |
| Equation (3) and the determinant bound | 480 jump and reflection cases, including antipodal states |
| Equations (9) and (17) | 90 signed radial examples on polynomially warped disks, using the radial sublevel count as input |
| Equation (22) | 108 rational checks of the primitive pairing and derivative identities, including 12 equal pairs |
| Equation (26) | 400 ordered pairs for the normal pairing, including 20 equal pairs, plus 20 boundary sign checks |
| Equations (27)–(29) | 35 Fejér contractions and 12 metric graph examples for the boundary factor |
| Proposition 10.1 | 180 polar flux contractions, including both radial states and the endpoints of the sharp range |
| Section 11 | 243 cases of the pointwise Young identity with the determinant correction |
| Section 12 | 262 discrete semicircle overlaps, 81 translation product-rule cases and the two disk projection factors |

For (22) the rational nonzero-chord tests treat the angle coefficient as an independent algebraic variable. Lemma 7.1 proves the sign for actual angles by differentiation. The Lean proof uses lifted angular coordinates. Compactness, the geometric count, BV approximation, the trace construction, recovery, measure convergence, equipartition and rigidity are analytic results.
