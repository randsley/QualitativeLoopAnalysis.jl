# Plan: roadmap for QualitativeLoopAnalysis.jl

Status (2026-12-30): 0.1.0 submitted to the General registry
([General#183678](https://github.com/JuliaRegistries/General/pull/183678)); of 0.1.1,
only the check against published tables is left. The mathematics and the current
design are in [`design.md`](design.md).

## 0.1.0: finish the release

After the registry pull request merges (expected around 2027-01-02):

- [ ] Check that TagBot created the `v0.1.0` tag and GitHub release, and that Zenodo
      archived it.
- [ ] `CITATION.cff`: add the version, release date and concept DOI.
- [ ] `README.md`: add the stable documentation and DOI badges.
- [ ] Set the GitHub homepage and topics.

## 0.1.1: speed and validation

No change to the public API or to any result.

### Faster `net_response` (done 2026-12-30)

`net_response` computed `n²` separate determinants of size `n − 1`, about `n⁵`
operations in all, and had become the slowest step of a weighted prediction.

- [x] When `det(-A) ≠ 0`, get the whole adjugate from one fraction-free elimination, in
      about `n³` operations.
- [x] Keep the separate minors for singular networks, where that route does not apply.
- [x] Test both against the brute-force cofactors and `adj(M) * M == det(M) * I`.

| n | before | after |
|---|---|---|
| 8 | 1.2 ms | 0.079 ms |
| 12 | 9.2 ms | 0.25 ms |
| 16 | 41 ms | 0.63 ms |
| 20 | 224 ms | 1.3 ms |
| 30 | 2130 ms | 4.4 ms |

(Random webs with 5 links per variable, all nonsingular; Apple silicon Mac, Julia
1.13.5.)

Singular networks still take the "before" times. If that matters, the adjugate of a
matrix of rank `n − 1` is a multiple of the product of its two null vectors, and it is
zero for a lower rank, so one elimination would do there too.

### No repeated work in `check_stability` (done 2026-12-30)

- [x] `check_stability` computed `level_feedback` twice, once directly and once through
      `weighted_feedback`. It now computes it once, which saves 26–44% of its time on
      webs of 8 to 20 variables (44 ms to 33 ms at 20).

### Validation against published results

Besides brute-force references and one worked example, the tests now compare with
LoopAnalyst.

- [ ] Add a model with published adjoint, absolute-feedback and weighted-prediction
      matrices, from Dambacher, Li & Rossignol (2002, 2003), citing the table used. This
      needs the full text. The network of figure 1 of the 2002 paper is already in the
      tests, as LoopAnalyst's `cm.dambacher`, but not checked against the paper itself.
- [x] Compare with recorded output of the R package LoopAnalyst (done 2026-12-30, version
      1.2.8). Adjoint, absolute-feedback and weighted matrices agree on its four bundled
      models, three of them taken from papers, and on four random networks. The
      orientation is the same, `[response, press]`. One convention differs: where
      `T = 0`, LoopAnalyst gives weight 1 and this package 0. The data and the script are
      in `test/loopanalyst/`.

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
