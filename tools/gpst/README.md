# Geometric-probe spin temperature (GPST)

The default estimator in `infer.py` is the statistical layer used in
[arXiv:2611.32129](https://arxiv.org/abs/2611.32129). It uses two-fold
cross-fitting across independent chains, C* weights, whole-chain delete-one
retraining, a Fieller confidence set and the calibrated G-COMP compatibility
test with its rounding floor. It uses unit spins and their first-order
conservative forces. It requires Python 3.10 or later, NumPy and SciPy.

The calibrated squared threshold is stored as an exact fraction. Import the
package from this directory with `import statistical`, then call
`statistical.analyze(records, seed_ids, kb=..., dt=...)`. There is no
calibration download or fitting step. The returned threshold-kind label
identifies the reviewed calibration; it does not attest to the host environment. The calibration environment, exact
artifact hash and source manifest hash are in [PROVENANCE.json](PROVENANCE.json).

This is an offline tool. The 66.5–510.9 microsecond measurements in the
manuscript refer to an online compute that is not included here. They are not
performance measurements of these offline scripts.

## From a CFI dump

The CFI examples write exactly the columns consumed by this adapter.
Match the `accept` interval and dump interval. Read native LAMMPS hplanck/(2*pi)
in eV ps and boltz in eV/K for your unit system; supply them explicitly.
Do not divide or multiply by magnetic moment magnitude. Unit spin directions
and conservative angular-frequency fm must refer to the same accepted state.
The adapter checks unit norms, IDs, box geometry and interval alignment; the
caller must explicitly confirm the conservative-force contract.

```sh
python tools/gpst/dump_to_moments.py trajectory.dump chain.npz \
  --hbar "$HBAR_EV_PS" --cutoff "$PROBE_CUTOFF_ANGSTROM" \
  --accept-every 10 --force-contract-confirmed
python tools/gpst/infer.py --kb "$KB_EV_K" --dt "$SAVED_INTERVAL_PS" \
  --seed-ids seed-a seed-b seed-c seed-d seed-e seed-f \
  --records a.npz b.npz c.npz d.npz e.npz f.npz --output estimate.json
```

Run the converter for each chain. Use the same physical cutoff and reference
shell cuts across the ensemble. For example, convert the first dump to
`a.npz`, then pass `--shell-reference a.npz` when converting each other
dump. The converter records the number of magnetic sites plus undirected
magnetic edges from each frame's instantaneous graph in
`gcomp_terms_per_frame`. The default estimator needs the fixed-channel
and learned-basis sufficient moments, denominator bounds and these actual
counts. For older records lacking the new quantities, regenerate moments
from the accepted-state dumps. A record lacking valid counts cannot receive
a calibrated primary temperature.

Supply at least six independent chains, in the same order as their unique
IDs. The order determines the two folds. `--dt` is the saved-frame interval
in ps. Inspect `channels.CF_GMM.status`, `temperature_K` and
`confidence_set_K`, and `compatibility_gate.status` and
`admission_allowed`. Report a primary temperature only for an identified
finite interval admitted by G-COMP. Upstream refusals and compatibility
failures are returned in the JSON. A diagnostic stored under
`ungated_diagnostics` is not an admitted temperature. Sampling qualification
and physical interpretation remain separate decisions.

For a working example with eight short paper-derived records, from the repo root:

```sh
python tools/gpst/infer.py --records tools/gpst/tests/data/bcc-fe/chain-*.npz \
  --seed-ids 0 1 2 3 4 5 6 7 --kb 8.617343e-5 --dt 0.1 --output estimate.json
```

The original v1.0 reference and accelerated v1.1 packages remain at
`reference/tspin` and `accelerated/tspin_v1_1` for existing imports,
source manifests and historical comparisons. Add `--legacy` to `infer.py`
to invoke v1.0. Its statuses and uncertainty conventions differ from the
paper estimator. See [KNOWN-LIMITATIONS.md](KNOWN-LIMITATIONS.md).

## Tests and optional native kernel

```sh
python -m pytest -q -p no:cacheprovider tools/gpst/tests/test_statistical.py tools/gpst/tests/test_adapter.py
python -m pytest -q -p no:cacheprovider tools/gpst/tests/test_reference.py
cc -std=c99 -O3 -fno-fast-math -ffp-contract=off -shared -fPIC \
  tools/gpst/accelerated/tspin_v1_1/edge_kernel.c -lm \
  -o tools/gpst/accelerated/tspin_v1_1/_edge_kernel.so
python -m pytest -q -p no:cacheprovider tools/gpst/tests/test_accelerated.py
TSPIN_NUMPY_ONLY=1 python -m pytest -q -p no:cacheprovider \
  tools/gpst/tests/test_accelerated.py
```

The shared object is generated locally and is not distributed. Do not compile
with fast-math. A native test must also assert that native._LIB is loaded;
otherwise it may silently test the NumPy fallback. Source provenance is in
PROVENANCE.json.

## License

The GPST tools in this directory, including the paper, reference and accelerated
implementations, the dump adapter, the inference script and the tests, are
licensed under the GNU Affero General Public License, version 3 only
(SPDX: `AGPL-3.0-only`); see [LICENSE](LICENSE).
Copyright (C) 2026 Yuanmai Zheng. Frozen numerical sources retain their original text; their
SPDX notices are recorded in statistical/REUSE.toml.
