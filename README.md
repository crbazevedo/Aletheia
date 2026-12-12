# Aletheia

**Structural mathematical discovery — v0.11.0**

Aletheia is a research engine for discovering reusable mathematical definitions, representations, invariants, decompositions and proof schemas. It evaluates whether learned structure improves held-out theorem discovery or representation cost against strong baselines. It is not a general theorem prover, and novel mathematics has not yet been established.

## Quick start

Python 3.10+; the polynomial coordinate engine uses pinned SymPy. Lean certification and the external theorem benchmark require the release in `lean-toolchain` (Lean 4.19.0).

```sh
git clone https://github.com/crbazevedo/Aletheia.git
cd Aletheia
python -m pip install -r requirements-discovery.txt
python -m unittest discover -s tests -v
python -m unittest discover -s experiments/tests -v
mkdir -p reports
python -m aletheia.coordinates > reports/m09.json
python -m aletheia.discover_coordinates examples/coordinate-corpus.json
python -m aletheia.proof_transfer reports/m10 --lean lean
```

The coordinate CLI accepts bounded JSON coefficient/exponent lists, not executable strings. The external proof-transfer runner uses a trusted, versioned Lean corpus; it is not an untrusted-code sandbox.

## Repository

| Directory | Role |
|---|---|
| [aletheia/](aletheia/) | Reusable concept, repair, factorization, proof-schema, coordinate and verification mechanisms; proof-transfer evaluation |
| [benchmarks/](benchmarks/) | Frozen external theorem corpus with provenance and family split |
| [experiments/](experiments/) | Downstream coverage and adaptive-information applications, with historical regression tests and certificates |
| [research/](research/) | Preregistrations, immutable round records, proofs, decisions, and negative evidence |
| [tests/](tests/) | Core regression tests |
| [examples/](examples/) | Structured input examples |

The [research roadmap](research/ROADMAP.md) is the controlling mission. [SKILL.md](SKILL.md) defines the scientific protocol; [AGENTS.md](AGENTS.md) defines coding and merge policy. Applications are clients, not the architecture roadmap.

## Evidence and current capability

| Capability | Observed evidence | Boundary |
|---|---|---|
| Concept induction and hypothesis repair | M01–M03: exact finite semantics; held-out transfer tests and recorded counterexamples | Finite grammars and models; no general discovery claim |
| Structural decomposition | M04: certified finite product isomorphisms and compositional transport | Small finite algebras, not scalable factorization |
| Proof-schema reuse | M05: 18/18 held-out related tasks, vs 10/18 variable abstraction at the specified compressed-step bound | Synthetic aligned traces, not general proof search |
| Independent certification | M06: 57 Lean declarations accepted; three negative controls rejected | Restricted grammar and explicit premises; no full implementation proof |
| Polynomial coordinate recovery | M09: exact equality partitions, 80.2% / 76.8% reduction in paid monomial slots across two families | Expert parity; synthetic corpus and exact symbolic checker; not total compute gain |
| External theorem-family benchmark | M10: 24 sourced Lean statements, 8 source and 16 held-out; 15/16 solved by each comparator | Global proof-plan ranking fails both preregistered benefit gates |

### Latest result: M10 (not promoted)

| Method | List solved / credits | Nat solved / credits |
|---|---:|---:|
| Direct | 7/8 / 76 | 8/8 / 26 |
| Conventional lemma reuse | 7/8 / 76 | 8/8 / 26 |
| Learned plan ranking | 7/8 / 115 | 8/8 / 70 |
| Domain-specialized | 7/8 / 20 | 8/8 / 10 |

Credits are capped proof attempts, including training where applicable, not measured runtime or proof term length. Lean verified provenance and rejected false/sorry/foreign-axiom controls. The method adds no coverage and costs more, even after amortization. See [M10 results](research/M10.md), [preregistration](research/M10-plan.md), and [CI evidence](https://github.com/crbazevedo/Aletheia/actions/runs/48987521876). The evaluation infrastructure is retained; the method is not promoted.

### Next research gate

M10-R1 tests whether learned **structural applicability conditions** improve plan selection on a fresh external family-disjoint corpus. The original M10 held-out tasks become development/regression data. Do not advance to M11 unless the predeclared correctness and benefit gates are met, or the roadmap is explicitly reconsidered after a second failure.

## Reproducibility

- [Scientific history and evidence index](research/README.md).
- [Downstream experiment reproduction](experiments/README.md). The earlier coverage/adaptive modules and application Lean certificates were relocated out of the core without discarding evidence.
- CI runs core and application tests, historical report hashes, the M09 capability regression, independent Lean audits, and M10 external evaluation. Scientific gate failure is distinct from CI failure.
- The local journal can be rebuilt by recording each immutable `research/M*.json` round in order with `python -m aletheia record research/journal.json <round.json>`, then `python -m aletheia verify research/journal.json`. The hash chain checks record integrity, not mathematical truth.

Reviewed changes are merged into current main after successful checks and resolution of material review findings. New work starts from main, not unmerged milestone branches. Negative experiments may be merged as evidence without promoting a failed method.

## Related research

Colton, Bundy & Walsh (1999), *Automatic Concept Formation in Pure Mathematics*; Ellis et al. (2021), DreamCoder (doi:10.1145/3453483.3454080); Johansson & Smallbone (2021), *Conjectures, Tests and Proofs* (arXiv:2109.03721). Aletheia's scientific novelty is not yet established.
