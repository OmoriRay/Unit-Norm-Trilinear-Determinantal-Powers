# Unit trilinear forms, Clifford modules and determinantal powers on cycles

Paper 19 by omoriray, v2.0.0 (2026-12-30).
[Read the manuscript](paper/main.pdf) or open the
[submission edition](paper/tlms-submission.pdf). Both editions have
23 pages and byte-identical ASCII TeX sources.

## Results and scope

* A norming triple reduces the boundary test in sorted formats at least
  (2,3,3) to a positive semidefinite Gram matrix of rank at most three
  and a single sign for all mixed volumes. Each nonzero realizable form
  has norm one and admits exactly the positive even sizes.
* Theorem B gives exact spectral distances along rank-one lines. The
  universal lower bound of one quarter of the target norm is sharp.
  Zero occurs in every finite trilinear format, explicitly in size eight
  at (2,3,3). Starting at (2,3,3) the nonzero part of the closure is
  exactly the set of size-two realizations.
* On every cycle of m >= 3 positive-length path bundles, stability is
  equivalent to positive semidefinite side matrices and a contraction
  on their Gram spaces. A power of exponent d is equivalent to a
  size-d realization of this contraction. All stable instances have a
  power exactly when at most two bundles contain multiple paths.
  Minimal integer counterexamples for fixed m have m+3 vertices.
* Among 23 two-connected simple graphs without a K4 minor on three to
  six vertices, the three-sun is the only exception to universality.

### Rank-one distances

Let u be the spectral norm of the target and sort the dimensions.
For 0 <= u <= 1 the three cases are

| Format | Distance to the closure |
| --- | --- |
| (2,2,2) | Unique d in [0,1/2] with 4d(1-d^2) = u |
| (2,2,n), n >= 3 | u/2 |
| At least (2,3,3) | u |

The inverse cubic starts with u/4 + u^3/64 and holds through u = 3/2,
followed by u-1. The second row extends as max(u/2,u-1). In the last
row the larger targets depend on the dimensions. For example, (2,3,3)
has distance one from u = 1 through u = 2, then u-1. If any dimension
in that row exceeds four the distance stays u. Theorem B gives the
full table and an algebraic endpoint test for (3,3,3) when 1 < u < 3.

The vertex polynomial assigns a single edge minus its squared length
and a simple cycle minus twice its real coefficient times the product
of its edge lengths. Powers use affine Hermitian pencils definite in
the all-ones vertex direction. The manuscript gives the full definitions
and proofs. It does not claim a classification for larger graphs.

For zero cycle corrections see Cao and Xiao,
[Determinantal Powers of Matching Polynomials](https://www.preprints.org/manuscript/202612.1647)
(16 December 2026). The companion manuscript by omoriray, *Cycle corrections,
real stability and Hermitian determinant powers on graphs* (v2.0.0),
already treats short-path triangles, strict contractions and the minimum
order of the three-sun obstruction. The present paper proves uniqueness
at that order.

## Reproduce

From the repository root with Python 3.10+, Node.js 18+ and Tectonic:

```sh
python scripts/verify_certificates.py
node .github/check.mjs
```

The Python checks use only the standard library. The release has
100,599 exact checks and 358 rejected mutations. The tests cover the
optimal slices and quaternion witnesses, symbolic cycle elimination,
weighted block determinants and integer examples for m = 3 through 12.
The graph check compares an explicit path catalogue with enumeration
and tests the parallel construction on all 3,972 qualifying labeled
graphs. The finite checks supplement the proofs.

The Node check runs the verifier, validates metadata and source parity,
and compiles both editions with cached Tectonic resources. It uses a
local minimal Fontconfig configuration for the bundled fonts. For a
fresh Tectonic cache, first run these builds with bundle access:

```sh
tectonic --keep-logs paper/main.tex
tectonic --keep-logs paper/tlms-submission.tex
```

Edit `paper/main.tex` and copy it byte for byte to
`paper/tlms-submission.tex` before checking. See [LICENSE](LICENSE)
for the MIT terms and [CITATION.cff](CITATION.cff) for citation details.
