# Independent review proof replay evidence

These are fresh independent executions of the published validated algorithms. They are not a second mathematical implementation. The source identities and infinity rational-jet preparation are audited published proof inputs; their exact symbolic computation is not rerun by this harness.

From the repository root, run:

```bash
PYTHONPATH=/tmp/bhti-v9-python:src python3 data/raw/p3/v9/independent_review/reproduce.py
```

The `/tmp` path is an environment-specific installation of python-flint 0.9.0. A portable environment can instead install `python-flint==0.9.0 sympy==1.14.0 mpmath==1.3.0`; run the same script with that environment's Python and `PYTHONPATH=src`. The exact Python/platform and dependency versions of this run are recorded in `software.json`. SymPy and mpmath versions are also recorded. No other `/tmp` file is a proof input.

`reproduce.py` stores exact argv/cwd/environment entries in `commands.json`, software versions in `software.json`, input hashes in `input_sha256.json`, actual stdout/stderr in individual `.log` files, and computed interval JSONs. The finite-contour replay includes independently regenerated linear fields. The infinity routine reads the published certified fields and rational jets, then independently repeats its actual tail-bound arithmetic. Its single hardcoded write is redirected to this evidence directory; author artifacts are not replaced. The final combined lower bound uses this run's finite, horizon and infinity JSONs.

The preexisting `/tmp/independent_v9_*` JSONs were copied here before this harness run, and matching outputs are replaced by the captured fresh replay. `independent_v9_nonzero.json` is the earlier independently executed published aggregate routine, which used the author's then-current endpoint inputs. `independent_v9_combined.json` is the stronger combination of this harness's fresh endpoint outputs. Logs are actual process output, not reconstructed from JSON. A failed setup redirect at the workspace root occurred before the harness started; it neither ran proof code nor altered any author artifact.
