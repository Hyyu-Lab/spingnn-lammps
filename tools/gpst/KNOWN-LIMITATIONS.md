# GPST known limitations

## Portability of the paper estimator

The squared critical value is the exact rational calibrated from 46 compatible
cases with 2,048 replicates each. The default estimator accepts other Python
environments. The calibration run used Linux x86_64, Python 3.10.20, NumPy
1.26.4 and SciPy 1.15.3, with one thread each for OpenMP, OpenBLAS and MKL.
The measured comparison used macOS arm64, Python 3.12.13, NumPy 2.5.5 and
SciPy 1.18.1 with the same thread settings.

For the included bcc Fe and CrSBr short windows and eight synthetic inputs,
both environments gave the same statuses, selected channels, deletion counts
and G-COMP decisions. Across environments the primary points differed by at
most 1.14e-13 K, and the largest primary Fieller endpoint difference was
5.46e-12 K. Fitted coefficients, eigenvalues, quantiles, residual bounds and
the rational scores computed from local floats can differ. For example, the
lower endpoint of the bcc Fe geometry_Q2 diagnostic interval near −58,182 K differed
by 3.34e-9 K. In the incompatible synthetic case a squared score near
5.12e26 differed by about 6.7e-16 relative. The rational critical value
was identical. These are observations on the supplied cases, not tolerances
or promises about inputs at a decision boundary. Keep the full status and
confidence set when comparing platforms.

The paper fixtures contain short windows for software tests. Reproducing the
paper's physical estimates requires its full registered ensembles. For old
moment files with missing rounding-bound inputs, see [the input contract](README.md).

## Legacy implementations: sign-sensitive rejection at floating-point roundoff scale

The retained reference is v1.0.0, with the corresponding accelerated v1.1
implementation. Each original suite on the tested Linux reference, native C
and forced NumPy paths has 39 passes and one failure:
`test_uniform_incompatible_force` expects `MOMENT_MODEL_MISFIT` but returns
`IDENTIFIED`. The failure remains recorded; it is not changed to a pass.

The fixture's combined point estimate should be zero in exact arithmetic.
The stored estimates differ in the sign of floating-point roundoff:

| Record | Combined mean_N | Combined mean_D | Point | SE | Status |
|---|---|---|---|---|---|
| Archived baseline replay | -6.264279218805137e-19 | 1.000000000000002 | -6.264279218805124e-19 | 0.0 | MOMENT_MODEL_MISFIT |
| Current Linux diagnostic | 5.889493282637308e-20 | 1.000000000000002 | 5.889493282637296e-20 | 1.0766275688880601e-34 | IDENTIFIED |

Sources: the archived baseline replay `compatibility-risk.json`, field
`baseline_primary`, and its `COMPATIBILITY-CLARIFICATION.md`; current package
reference job 2386636, accelerated C job 2386640, and forced NumPy/diagnostic
job 2386642. The second row is copied from job 2386642's
`INCOMPATIBLE-FORCE-DIAGNOSIS.json`, `CF_GMM` fields. It is the combined
estimate, not the raw N0/D0 channel mean. These validation records are
retained outside the distributed overlay.

Version 1.0.0 has no numerical-zero gate. In `inference.fieller`, a finite
identified ratio with a negative point is changed to `MOMENT_MODEL_MISFIT`;
a tiny positive point remains `IDENTIFIED`. Thus rejection of this degenerate
input depends on a rounding sign and can vary across platforms. The archived
clarification establishes the observed negative-point rejection path, rather
than a training-time null-conflict exception. This limitation predates
packaging. Algorithms, tests, assertions and tolerances are unchanged; the
numerical-zero guard in the paper estimator is absent from these two legacy packages.

## Legacy use rule and scope

Do not use an `IDENTIFIED` result as a temperature if any of the following
holds: the combined point estimate is at floating-point roundoff scale,
its SE is zero, or the denominator interval is unresolved. A status label or
a narrow interval alone is insufficient; independent sampling qualification
and the force/unit contract remain necessary. This is a documented use rule,
not a newly implemented threshold or automatic rejection gate.

This specific issue concerns roundoff-scale combined estimates. None of the
14 historical temperature readouts in that validation (physical scale 150–1500 K, nonzero SE)
is in that regime, so those readings are unaffected by this limitation.
This scope statement is not a guarantee for arbitrary incompatible forces,
other degenerate inputs, or unqualified samples.
