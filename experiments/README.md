# Downstream experiments

These are preserved regression clients of the discovery architecture, not the architecture roadmap. The historical M00–M08 research records are immutable.

| Experiment | Reproduction |
|---|---|
| M00 probabilistic coverage | `python research/m00_pilot.py` |
| M07 weighted coverage | `python -m experiments.coverage reports/m07 --export-only` (omit `--export-only` for Lean verification) |
| M08 adaptive coverage | `python -m experiments.adaptive > reports/m08/report.json` (create the output directory first) |
| M08 Lean algebra | `lean experiments/formal/M08.lean` |

Run their regression tests with `python -m unittest discover -s experiments/tests -v`. Historical commands in research records refer to the original commit paths; use the commands above on current main. No scientific evidence was discarded. The general mechanisms and their reusable interfaces remain in `aletheia/`.

See [M07](../research/M07.md), [M08](../research/M08.md), and [the scientific roadmap](../research/ROADMAP.md).
