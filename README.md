# The Aviles–Giga Γ-limit on Riemannian surfaces

**Peiwei Wu and Qian Peng** · December 27, 2026  
Version 1.2.0 · [Zenodo concept DOI 10.5281/zenodo.25667016](https://doi.org/10.5281/zenodo.25667016) · [Citation](CITATION.cff)  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Manuscript](main.pdf) · [LaTeX source](main.tex) · [Arithmetic checks](verify.py) · [Lean 4 archive](curved-surface-ag-lean4-l129.tar.xz) · [Checksums](SHA256SUMS.txt)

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

**Lemma 7.1 in lifted angular coordinates is the strongest numbered result proved in the companion.** For each closed arc of length less than $2\pi$, `periodic_arc_entropy` constructs a single smooth periodic entropy that satisfies (22) with coefficient $1/12$ for all pairs on the arc, including $p=q$. Theorems A–D and the full Γ-limit remain analytic. In particular, the companion does not construct the mean trace, identify the global surface measures or produce recovery sequences.

Version 1.2.0 preserves the paper’s theorem statements and proofs. The companion retains 44 modules and adds five, giving **49 modules** plus the import file `CurvedAG.lean`. The **280 explicit proof statements** comprise 205 theorems and 75 lemmas, including auxiliary results and implications with geometric hypotheses.

| New module | Result and hypotheses |
| --- | --- |
| `WarpedDisk` | Computes total turn from a differentiable tangent lift with integrable derivative and an integrable connection term. Proves radial cancellation from the warping function and its prescribed derivatives and pole data. The geometric interpretation uses the curvature formulas and the radial Euler count. |
| `SublevelTurn` | Derives the weight $M_*-V$ by Fubini and the signed balance $K_D^- - K_D^+$ in (9) under the hypotheses below. |
| `OptimalWall` | For $a>0$, proves that $a\tanh(at)$ attains the minimum $4a^3/3$ among differentiable finite-energy profiles with limits $-a$ and $a$. |
| `Calibration` | For compatible measurable unit fields and a finite plane measure $\sigma$, continuous tests recover the reversal cost $(4/3)\sigma\{p=n\}$. The fields are inputs. |
| `GraphClamp` | For a Lipschitz graph under the chart and normal assumptions and two-sided positive speed bounds, existence of a clamped boundary differential is equivalent to finiteness of the weighted normal and scalar slope half-seminorms. The witness is a differential. Existence of a potential requires the analytic extension argument. |

**Sublevels in (9).** In `integrate_sublevels` and `integrated_turning` the reference measure $\mu$ is s-finite (`[SFinite μ]`), a countable sum of finite measures. Assume $V\le M_*$ almost everywhere and product integrability of $K(x)\mathbf{1}_{\{V(x)<t\le M_*\}}$. The height integral runs over $\mathbb R$. To use the paper’s window, extend all level terms, including the Euler characteristic $\chi$, by zero outside $(L,M_*]$. The signed balance assumes integrability of the remaining terms, the almost-everywhere level Gauss–Bonnet identity, the integrated wall and contact coarea identities and the divergence balance.

**Patch costs in Section 7.** For a finite measure $\nu$ on $X$, a tolerance $\eta\ge0$ and a finite family of pairwise disjoint measurable patches $L_i$, `patch_allowances` proves $\sum_i\eta\nu(L_i)/(1+\nu(X))\le\eta$. The separate `patch_wall_comparison` assumes the local wall condition and integrability on each patch. It allows infinite total measure.

Other retained proofs include moving-frame and normal-coordinate identities, the signed determinant estimate, the cubic jump law for compatible traces, finite mesh cancellation under incidence, Euler and angle hypotheses, and flat lens estimates.

### Checking the archive

Run these checks in the package directory before rebuilding the PDF.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
tar -xJf curved-surface-ag-lean4-l129.tar.xz
(cd LEAN_BUNDLE && shasum -a 256 -c SHA256SUMS)
(cd LEAN_BUNDLE && python3 -I -B check_hashes.py --manifest fcc28aa04f1052ffe55b393146910a284f09a92a25ec2e12838c5e9bf6245452)
~~~

The Python reader checks file integrity and saved records without running Lean. The four recorded remote checks passed (build, LeanChecker, paranoid export check and Nanoda). Nanoda checked 46,935 declarations including dependencies.

Inside `LEAN_BUNDLE/`, start with `SCOPE.md` and consult `logs/signatures.log` for exact hypotheses and `logs/sources.json` for source locations. The unchanged bundle’s manuscript DOI, line references and source hash refer to the [version 1.1.0 manuscript](https://doi.org/10.5281/zenodo.25669317) used for verification. The outer `SHA256SUMS.txt` covers the current package.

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
