# Plan: roadmap for QualitativeLoopAnalysis.jl

Status (2026-12-30): 0.1.0 submitted to the General registry
([General#183678](https://github.com/JuliaRegistries/General/pull/183678)); nothing
below has been started. The mathematics and the current design are in
[`design.md`](design.md).

## 0.1.0: finish the release

After the registry pull request merges (expected around 2027-01-02):

- [ ] Check that TagBot created the `v0.1.0` tag and GitHub release, and that Zenodo
      archived it.
- [ ] `CITATION.cff`: add the version, release date and concept DOI.
- [ ] `README.md`: add the stable documentation and DOI badges.
- [ ] Set the GitHub homepage and topics.

## 0.1.1: speed and validation

No change to the public API or to any result.

### Faster `net_response`

`net_response` computes `n²` separate determinants of size `n − 1`, about `n⁵`
operations in all. Since `absolute_feedback` moved to `permanent_minors`, it is the
slowest step of a weighted prediction on the networks measured:

| n | `net_response` | `absolute_feedback` |
|---|---|---|
| 8 | 1.1 ms | 0.012 ms |
| 12 | 8.5 ms | 0.17 ms |
| 16 | 38 ms | 0.83 ms |
| 20 | 127 ms | 22 ms |
| 30 | 1800 ms | not measured |

(Random webs with 5 links per variable, Apple silicon Mac, Julia 1.13.5, 4 threads,
MatrixPermanents 0.2.3.)

- [ ] When `det(-A) ≠ 0`, get the whole adjugate from one fraction-free elimination, in
      about `n³` operations.
- [ ] Keep the separate minors for singular networks, where that route does not apply.
- [ ] Test both against the brute-force cofactors and `N * (-A) == det(-A) * I`.

### No repeated work in `check_stability`

- [ ] `check_stability` computes `level_feedback` twice, once directly and once through
      `weighted_feedback`. Compute it once. On the same webs, one `level_feedback` call
      is 24–41% of the total time.

### Validation against published results

The tests use brute-force references and one worked example, whose values were computed
here.

- [ ] Add a model with published adjoint, absolute-feedback and weighted-prediction
      matrices, from Dambacher, Li & Rossignol (2002, 2003), citing the table used.
- [ ] Compare with recorded output of the R package LoopAnalyst, noting its version. Check
      its index convention first: a transposed convention transposes every matrix.

## 0.2.0: sampled interaction strengths

A new function that draws random interaction strengths with the signs of `A`, keeps the
stable systems and reports how often each response is positive, negative or zero, as the
R package QPress does. It shows how the weighted predictions hold up when the strengths
vary.

To settle in a separate plan before any code:

- the distribution of the strengths, and whether users can supply their own;
- what to do when few or no samples are stable;
- reproducibility: an explicit random number generator, and results that do not depend on
  the number of threads;
- how the output lines up with `prediction_table`.

## Not planned

- Enumerating loops: the determinant and permanent formulas count the same terms
  without listing them.
- GPU support: it brings nothing at these sizes.
