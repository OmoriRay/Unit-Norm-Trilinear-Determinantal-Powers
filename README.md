# Unit trilinear forms, Clifford modules and determinantal powers on cycles

Paper 19 by omoriray. [Read the manuscript](paper/main.pdf) or open the
[submission edition](paper/tlms-submission.pdf). Both editions have
20 pages and byte-identical ASCII TeX sources.

## Results and scope

* A norming triple reduces the boundary test in sorted formats at least
  (2,3,3) to a positive semidefinite Gram matrix of rank at most three
  and a single sign for all mixed volumes. Each nonzero realizable form
  has norm one and admits exactly the positive even sizes.
* In formats starting at (2,2,2), the spectral distance from any rank-one
  tensor to the closure is at least one quarter of its norm. Theorem B
  also gives independent geometric proofs of the bounds 1/100 at E/2
  and 1/16 at E in their stated formats, with E the first coordinate
  tensor. In formats starting at (2,3,3) the sphere statement concerns
  the nonzero part of the closure. Zero occurs in size eight at (2,3,3).
* For triangles and squares of path bundles of positive lengths, stability
  is equivalent to positive semidefinite side matrices and a contraction
  on their Gram spaces. On a square, three nonsingleton sides are necessary
  and sufficient for a stable example without a definite power. Seven
  vertices suffice with integer polynomial coefficients.
* Among 23 two-connected simple graphs without a K4 minor on three to
  six vertices, the three-sun is the only exception to universality.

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

The Python checks use only the standard library. They test exact matrix
identities, separation inequalities, coefficient dictionaries and
graph isomorphism classes, including deliberately corrupted cases.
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
