# Aletheia

**Structural mathematical discovery — v0.12.0**

Aletheia is a research engine for discovering reusable mathematical definitions, representations, invariants, decompositions and proof schemas. It evaluates mathematical strength, explanatory unification, certified generativity, cross-domain transfer, novelty and paid cost against strong baselines. Mathematical correctness is mandatory; computational savings are not a universal veto on scientific gains. It is not a general theorem prover, and novel mathematics has not yet been established.

## Quick start

Python 3.11+ for the full discovery environment; the polynomial coordinate engine uses pinned SymPy and the joint-extension LP proposer uses pinned SciPy. Lean certification and the external theorem benchmark require the release in `lean-toolchain` (Lean 4.19.0).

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
python -m aletheia.guarded_transfer reports/m10r1 --lean lean
python -m aletheia.invariant_ideals reports/m10s-dev.json
python -m aletheia.obligation_completion reports/m10s2.json
python -m aletheia.observable_closure reports/m10s3.json
python -m aletheia.theory_transport reports/m10t/report.json --lean-out reports/m10t/Discovered.lean
python -m aletheia.common_information reports/m10u/report.json --lean-out reports/m10u/Discovered.lean
python -m aletheia.joint_information reports/m10v/report.json --lean-out reports/m10v/Discovered.lean
python -m aletheia.target_free reports/m10w/report.json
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

The [research roadmap](research/ROADMAP.md) and [prospective scientific superiority contract v2](research/SCIENTIFIC-CRITERIA.md) control the mission. Historical negative decisions and their original gates remain immutable. [SKILL.md](SKILL.md) defines the scientific protocol; [AGENTS.md](AGENTS.md) defines coding and merge policy. Applications are clients, not the architecture roadmap.

## Evidence and current capability

| Capability | Observed evidence | Boundary |
|---|---|---|
| Concept induction and hypothesis repair | M01–M03: exact finite semantics; held-out transfer tests and recorded counterexamples | Finite grammars and models; no general discovery claim |
| Structural decomposition | M04: certified finite product isomorphisms and compositional transport | Small finite algebras, not scalable factorization |
| Proof-schema reuse | M05: 18/18 held-out related tasks, vs 10/18 variable abstraction at the specified compressed-step bound | Synthetic aligned traces, not general proof search |
| Independent certification | M06: 57 Lean declarations accepted; three negative controls rejected | Restricted grammar and explicit premises; no full implementation proof |
| Polynomial coordinate recovery | M09: exact equality partitions, 80.2% / 76.8% reduction in paid monomial slots across two families | Expert parity; synthetic corpus and exact symbolic checker; not total compute gain |
| External theorem-family benchmark | M10 and M10-R1: 56 distinct sourced Lean statements; family-disjoint tests and audited proofs | Both proof-plan ranking approaches fail the preregistered benefit gates |

### External proof transfer: M10-R1 (not promoted)

| Method | Sum solved / paid credits | Int solved / paid credits |
|---|---:|---:|
| Direct | 16/16 / 104 | 16/16 / 56 |
| Conventional lemma reuse | 16/16 / 104 | 16/16 / 56 |
| Global learned ranking | 16/16 / 50 | 16/16 / 87 |
| Guarded structural selection | 16/16 / 50 | 16/16 / 87 |
| Domain-specialized | 16/16 / 20 | 16/16 / 17 |

Credits are capped proof attempts, including training where applicable, not actual runtime or proof size. All provenance and invalid-proof controls passed. Guarded ranking adds no benefit over global ranking; both fail against the domain comparator. The observed expert ceiling and cost floor make the registered improvement unattainable on this corpus. See [M10](research/M10.md), [M10-R1](research/M10-R1.md), [preregistration](research/M10-R1-plan.md) and [CI evidence](https://github.com/crbazevedo/Aletheia/actions/runs/48993599272). The two rejected methods remain reproducible research baselines, not promoted capabilities.

### Structural-induction development: M10-S (not promoted)

The exact invariant-ideal pilot discovers sound, degree-bounded complete ideals on three development models from DIG. A rejected higher-degree extension no longer destroys a previously checked sound partial abstraction. See [development record](research/M10-S-dev.md), [preregistration](research/M10-S-dev-plan.md) and [local measurements](research/M10-S-dev-results.json). This is development-only: no final held-out family evaluation, no full DIG comparison and no robust cost advantage over the best implemented complete comparator. M10-S2 adds symbolic reachable-path coefficient constraints and constructive refutation witnesses. The active variant uses rank-minimal concrete certificate samples but is slower than direct symbolic interpolation on all three reused development models. [M10-S2 results](research/M10-S2.md). No ReasonGraph dependency: [compatibility audit](research/REASONGRAPH-AUDIT.md) rejects its status and ranking semantics as proof authority. M10-S3 compares demand-driven polynomial closure with full and support lifts, all using exact reachability/observability reduction. Four new DIG development models have matching minimal linear dimensions and complete bounded-degree invariant spaces; 7,878 output checks agree. Demand-driven construction fails the 20% development CPU criterion in every model. [M10-S3 results](research/M10-S3.md). Stop optimizing invariants; next gate M10-T investigates checked cross-family mathematical abstraction and theorem transport. M10-S remains unpromoted under its original gates; prospective M10-T claims follow the new scientific contract. M11 remains open.

### M10-T: exact structural explanation (development gate passed)

The engine mined an exact condition for closure composition: DC is a closure iff CD <= DC. Both abstract word proofs were generated and independently compiled in Lean 4.19.0 with no global axioms. Across 5,206 pairs of closures in finite Alexandrov topologies and subgroup lattices, the induced rule recovered 576 valid noncommuting cases missed by the sufficient commutation test, with zero errors. It ties the known exact expert criterion and direct composition test. Four preregistered consequences yield 20,824 consistent checks. [M10-T report](research/M10-T.md), [certification](https://github.com/crbazevedo/Aletheia/actions/runs/49010242214). This is verified known-theory recovery, not novel mathematics or final external theorem-family superiority. The interpretation adapters and target property were chosen manually.

### M10-U: exact common-information defect decomposition (development)

A bounded symbolic search recovers a nonnegative decomposition of the Ingleton gap with a partial deterministic common part. A frozen local identity composes into a general-k formula and an optimal uniform deficit bound, with a constructive AND/OR sharpness family. All 1,280 generated entropy/rank cases and 35 threshold cases agree exactly; six integer algebra declarations pass Lean 4.19.0 under standard propext/Quot.sound. [Report](research/M10-U.md), [certification](https://github.com/crbazevedo/Aletheia/actions/runs/49013984044). The result uses known Shannon algebra; no originality, stronger-theory superiority or final external evaluation claim.

### M10-V: certified joint-extension obstructions

Two known DFZ inequalities distinguish separate from joint common-information witnesses. Exact primal/dual certificates establish all ten normalized optima across five assumption sets; two five-variable polymatroids admit all 285 incomparable-pair extensions separately, yet cannot contain the AB and AC witnesses jointly. Both are 1-CI but not 2-CI. The persistent witness file can be checked without rerunning LP; two generated integer implications passed Lean. [Report](research/M10-V.md), [archived witnesses](research/M10-V-witnesses.json), [executed evidence](https://github.com/crbazevedo/Aletheia/actions/runs/49015516549). The k-CI hierarchy and DFZ targets are known; no novelty or final external-family promotion.

### M10-W: statement discovery from obstructions (calibration)

The [research harness v3](research/HARNESS.md) adapts publicly documented Alpöge/Claude, Prove2Me and BootLoops principles; no external harness runtime dependency. A reusable exact [separator](aletheia/separation.py) accepts an extension problem and base point without a desired target inequality. On two planted M10-V obstruction vectors, it generated two valid cuts, both exactly implied by the complete five-variable DFZ comparator (1,905 rows); 20 fresh distinct random SI objective optima were all jointly extendible. No novelty claim. [Report](research/M10-W.md), [persistent certificates](research/M10-W-controls.json). Next: new domain/stronger known comparator and adversarial source selection rather than more five-variable recovery.

## Intellectual partners

Six standalone research-partner skills support scientific direction, structural abstraction, rigorous analogy, constructive disagreement, exact experiments and scientific taste. See the [partner library](skills/README.md), [standalone prompts](skills/PROMPTS.md), [mission brief](skills/BRIEF.md) and [illustrative exchange](skills/EXAMPLE.md). Their questions and proposals feed the existing [research harness](research/HARNESS.md), without adding a new runtime or granting proof authority. They are advisory lenses, not independently deployed agents.

## Reproducibility

- [Scientific history and evidence index](research/README.md).
- [Downstream experiment reproduction](experiments/README.md). The earlier coverage/adaptive modules and application Lean certificates were relocated out of the core without discarding evidence.
- CI runs core and application tests, historical report hashes, the M09 capability regression, independent Lean audits, and M10/M10-R1 external evaluation. Scientific gate failure is distinct from CI failure.
- The local journal can be rebuilt by recording each immutable `research/M*.json` **round record** (exclude measurement-only `*-results.json`, `*-controls.json` and witness-only `*-witnesses.json` files) in chronological order (M10-R1 after M10; M10-S-dev, M10-S2, M10-S3, M10-T, M10-U, M10-V and M10-W follow) with `python -m aletheia record research/journal.json <round.json>`, then `python -m aletheia verify research/journal.json`. The hash chain checks record integrity, not mathematical truth.

Reviewed changes are merged into current main after successful checks and resolution of material review findings. New work starts from main, not unmerged milestone branches. Negative experiments may be merged as evidence without promoting a failed method.

## Related research

Colton, Bundy & Walsh (1999), *Automatic Concept Formation in Pure Mathematics*; Ellis et al. (2021), DreamCoder (doi:10.1145/3453483.3454080); Johansson & Smallbone (2021), *Conjectures, Tests and Proofs* (arXiv:2109.03721). Aletheia's scientific novelty is not yet established.
