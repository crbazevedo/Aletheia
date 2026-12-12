# Aletheia

**Structural mathematical discovery — v0.10.0**

Aletheia searches for mathematical objects, abstractions and representations that make families of results easier to derive. The research protocol is agent-neutral; the executable core is a finite-algebra discovery and transfer pilot, not a general theorem prover.

## Quick start (Python 3.10+; M09 requires pinned SymPy)

Read [the scientific mission and capability gates](research/ROADMAP.md) before choosing the next research round. Anticipation is a downstream application, not the development roadmap.

```sh
python -m pip install -r requirements-discovery.txt
python -m unittest discover -s tests -v
python -m aletheia benchmark --seed 0 --out reports/m01-seed0.json
python -m aletheia benchmark --seed 1 --out reports/m01-seed1.json
python -m aletheia benchmark --seed 2 --out reports/m01-seed2.json
python research/m00_pilot.py
mkdir -p reports
python -m aletheia.structural > reports/m02.json
python -m aletheia.repair > reports/m03.json
python -m aletheia.factor > reports/m04.json
python -m aletheia.proofs > reports/m05.json
python -m aletheia record research/journal.json research/M00.json
python -m aletheia record research/journal.json research/M01.json
python -m aletheia record research/journal.json research/M02.json
python -m aletheia record research/journal.json research/M03.json
python -m aletheia record research/journal.json research/M04.json
python -m aletheia record research/journal.json research/M05.json
python -m aletheia record research/journal.json research/M06.json
python -m aletheia record research/journal.json research/M07.json
python -m aletheia record research/journal.json research/M08.json
python -m aletheia record research/journal.json research/M09.json
python -m aletheia verify research/journal.json
python -m aletheia show research/journal.json
```

Each immutable round in research/ is recorded only once per journal, in order. Git tracks the source round records; the derived journal is local. The journal is single-writer, locally hash-chained and atomically replaced. It detects accidental corruption and rejects duplicate node IDs, dangling hyperedges and claims of formal certification. It is not a security boundary or proof checker. Evidence fields are references, not validated certificates.

## Architecture

1. Recover a typed scientific state and predeclare the problem family, theory, budget and baseline.
2. Generate candidate definitions and a null alternative. In the pilot, mine alpha-normalized subtrees of training solutions.
3. Search with the fixed base grammar and augmented grammar; verify truth-table semantics exhaustively.
4. Select on training tasks only, with coverage gain then paid syntax compression. Evaluate on disjoint holdout targets.
5. Critique computational costs, confounding factors and counterexamples. Record candidates, negative findings, evidence and next question.
6. Repeat in the outer loop; preserve prior claims with immutable IDs.

See [SKILL.md](SKILL.md) for the complete operational protocol. [AGENTS.md](AGENTS.md) describes use in coding agents and ChatGPT.

## M01: initial controlled experiment

The 256 Boolean functions of three inputs are split into 128 training and 128 held-out truth tables for each seed. Base grammar NOT/AND, cost bound 9 AST nodes, candidate limit 12, evaluation cap 100,000 per search. Candidate definition cost is charged in compression. No holdout target contributes to candidate generation or ranking. All synthesis uses exact semantics. These are transparent splits of the same finite domain, not independent scientific problems or a blinded evaluation.

| Seed | Selected abstraction | Fixed-size direct / augmented | Evaluation-matched direct / augmented | Net nodes saved on common fixed-size holdout |
|---|---|---:|---:|---:|
| 0 | implication | 44 / 76 | 91 / 76 | 65 |
| 1 | implication | 48 / 80 | 93 / 80 | 63 |
| 2 | NOR | 42 / 74 | 70 / 74 | 29 |

The matched comparison relaxes direct syntax bound to 64 and matches the selected search's candidate-evaluation count; it does not charge the augmented method's extra selection work. Candidate evaluations are not identical wall-clock costs. Selection required 19,801, 19,801 and 20,832 evaluations respectively. **The pilot rediscovers known operators and demonstrates representational compression, but does not establish better compute efficiency.** See research/M01.json for the research decision and reproduction hashes.

## M02: cumulative induction and scoped transfer

Two rounds induce nested definitions over a base signature. The second definition can refer to the first. The learned library is frozen before evaluation on held-out Boolean functions and on a three-element De Morgan chain. A fixed six-operator expert library is an additional baseline. The engine checks witnesses extensionally and audits Boolean identities against the new algebra.

| Domain | Direct | Expert | Learned |
|---|---:|---:|---:|
| Boolean | 45.3 | 115.0 | 122.0 |
| De Morgan chain | 25.0 | 76.0 | 73.7 |

Mean coverage over three seeds, out of 128; fixed syntax bound 9 and per-search primitive vector-work cap 30000. Direct search wins all six relaxed-bound, inference-work-matched comparisons. 32 of 75 captured Boolean term-equality collisions fail in the chain. The library rediscovers known concepts, not new mathematical theorems. See [predeclared plan](research/M02-plan.md), [full findings](research/M02.md), and [round record](research/M02.json).

## M03: counterexample-driven hypothesis repair

A finite-mask synthesis engine enumerates minimal sufficient conjunctions in a fixed predicate grammar, with nonvacuity and a conclusion-only exclusion gate for conditional statements. It compares unconditional, single-atom, greedy, exact and disjunctive repair on disjoint finite models. DNF recovers 18765/18933 valid held-out lattice assignments with zero false accepts, but misses 168 positives in a product lattice; in modular rings, exact and disjunctive repair each accept 28 counterexamples to a square-equality implication. These failures motivate factor-aware and proof-oriented discovery rather than unrestricted empirical guard selection. See [plan](research/M03-plan.md) and [results and proofs](research/M03.md).

## M04: certified finite decomposition

Generic operation-table congruence discovery recovers direct factors, with independently checked joint projection isomorphisms. In eight lattice models the frozen M03 rules recover 76185/78657 positives globally and 78657/78657 after factor-local lifting, with zero false accepts. In nine modular rings the naive local sign disjunction accepts 72 counterexamples; shared-witness intersection is exact on all 412 square-equal pairs. All 17 factor-size multisets match the known-coordinate oracle. The engine uses complete small finite operation tables; it is not a scalable integer factorization algorithm or a formal proof checker. See [plan](research/M04-plan.md) and [results and proofs](research/M04.md).

## Scope and roadmap

- M00: [probabilistic coverage](research/M00.md), written proofs and exact finite validation.
- M01: implemented bounded concept induction and controlled benchmark.
- M02: cumulative library induction, stronger prior-library baselines, cross-algebra transfer and scoped identity audit.
- M03: counterexample-driven bounded hypothesis repair, cross-model tests, and product-composition obstruction.
- M04: opaque finite factor discovery, checked product isomorphisms, model-level reducedness and compositional witness consistency.
- M05: [proof-trace anti-unification and checked lemma schemas](research/M05.md). Context-conditioned activation remains open.
- M06: pinned Lean integration with actual checker evidence and axiom auditing.
- M07: bounded discovery and certification of weighted-coverage laws, reusable exact gap predicates.
- M08: exact decomposition of conditional marginal coverage into information and overlap consumption; threshold-option value and constructive Lean mass certificates.
- M09: mission reset, exact generating-coordinate discovery and held-out higher-order consequences in two polynomial families. [Evidence and proof scope](research/M09.md).
- M10–M13: externally sourced family-disjoint benchmarks, unrestricted definition invention, integrated certified theory induction, and independent novelty review. Follow [ROADMAP.md](research/ROADMAP.md).

No external model API or independent multi-agent execution is wired up. Selected earlier declarations have actual pinned Lean Core CI verification; this does not certify all methods. M09 uses exact symbolic checks and written mathematical arguments, not Lean. The protocol can be followed by a model manually using the files and CLI.

## Related work

Colton, Bundy & Walsh (1999), Automatic Concept Formation in Pure Mathematics; Ellis et al. (2021), DreamCoder (doi:10.1145/3453483.3454080); Johansson & Smallbone (2021), Conjectures, Tests and Proofs (arXiv:2109.03721). Aletheia's overall scientific novelty is not yet established.

## Lean certification (M06)

With Lean 4.19.0 installed (see `lean-toolchain`), regenerate M05 and certify:

```sh
mkdir -p reports
python -m aletheia.proofs > reports/m05.json
python -m aletheia.lean_bridge reports/m05.json reports/m06
```

The actual GitHub Actions run certified 57 declarations and rejected all three negative controls. See [M06 report](research/M06.md) for the scope, assumptions, artifact and execution evidence. `--export-only` does not certify. The journal still refuses unqualified `formal_verified` records; kernel verification is recorded separately in the generated evidence manifest and audit report.

## Coverage discovery (M07)

```sh
python -m aletheia.coverage reports/m07 --export-only
# With pinned Lean 4.19.0 installed:
python -m aletheia.coverage reports/m07
```

The engine generates 15,722 oriented comparisons, retains 756 exact laws, and groups their gaps into 99 classes. Actual CI certified 32 representatives and two generic theorems, with a false control rejected. See [M07](research/M07.md) for the finite scope, failed certification runs, exact baseline comparison, and reproducible evidence. Export alone is not kernel verification.

## Adaptive coverage (M08)

```sh
mkdir -p reports/m08
python -m aletheia.adaptive > reports/m08/report.json
# With pinned Lean 4.19.0:
lean formal/M08.lean
```

The exact decomposition and sign criterion passed 602,548 branch comparisons; all 379,896 partitions satisfy the expectation and positive-part identities. Eight natural-mass Lean declarations passed the strict axiom audit, with a false control rejected. See [M08](research/M08.md) for the proofs, scope, benchmark, negative results, and evidence. General conditional-expectation and option-value proofs are written, not Lean-certified.

## General coordinate discovery (M09)

```sh
python -m pip install -r requirements-discovery.txt
mkdir -p reports
python -m aletheia.coordinates > reports/m09.json
python -m aletheia.discover_coordinates examples/coordinate-corpus.json
```

The discovery command accepts a bounded JSON corpus of coefficient/exponent lists, not executable strings. It learns a complete rational polynomial dictionary with a witnessed independent coordinate subset or abstains. M09 passed its preregistered scope-specific benefit gate: 80.2% and 76.8% reduction in paid monomial slots relative to direct expanded normal forms, with exact evaluation partition agreement and parity with the expert basis. This is not a proof of runtime advantage, general theorem discovery or novelty. The code supports at most three generators and degree-three definitions. See [M09](research/M09.md).
