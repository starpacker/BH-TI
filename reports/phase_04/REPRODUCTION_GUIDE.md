# Clean production replay

The new entry point is `src/p4_reproduction.py`. It requires a clean
checkout containing both completed refined64 records and verifies the
full current inventory and508 approved bindings before producing output.
An incomplete/live record is rejected; no simulation is restarted.

Use Python3.13 with requirements-phase4.txt and the recorded Julia1.12.4
binary. From a clean checkout, with those dependencies already installed:

```bash
PYTHONPATH=src OPENBLAS_NUM_THREADS=1 python src/p4_reproduction.py \
  --out /tmp/bhti-phase4-new-replay \
  --julia /absolute/path/to/julia
```

The output directory must be new and outside the checkout. The program
refuses reuse. Existing analysis programs write only their declared tables
through an exclusive output adapter; their archived inputs remain the
read sources. The adapter is not a general I/O sandbox. The final git
cleanliness check is mandatory.

The command records Python/Julia/MPFR/library versions, the commit and
inventory digest, exact commands, per-stage logs, elapsed times and process
resources. It regenerates published linear/nonlinear/direct benchmark
tables, reconstructs complete complex cyclic tables from raw channel/tail
outputs, reruns pole/linear/source/direct interval algorithms and compact
input/spectral certificates, and generates both actual packet error ledgers
plus the residue comparison. It also executes the full Python test suite.

This is analysis/proof reproduction from archived raw physical evolution
and Green-calculation outputs. It does not rerun the multi-hour native
evolutions, constitute a second independent interval integrator, or execute
Phase5. Native-generation commands and exact source/input/resource captures
remain archived with each physical run. A regenerated table agreeing with
its pinned reference is distinct from a new GR solve or PI approval.

The completed independent review covers both the preliminary isolation/
benchmark probes and the actual full clean runtime. The recorded scientific
snapshot e48dfedb59117f1d109bb1e65491ca7f6857f3d1 passed all22stages and
145tests, generated9identical tables, replayed certificates and final
packet/residue criteria, and remained clean. Verbatim evidence is archived
under data/raw/p4/final_clean_replay/. Final publication metadata preserves
that tested scientific snapshot; branch/tag identity is verified at handoff.
