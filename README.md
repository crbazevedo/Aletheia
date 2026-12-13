# Aletheia

**A research environment for mathematical discovery.**

Aletheia seeks mathematical objects, representations and theories that explain existing results and generate new consequences. It combines intellectual partners, symbolic discovery, adversarial experiments and exact verification.

## Start

Python 3.11+; pinned Lean in `lean-toolchain` for formal checks.

```sh
git clone https://github.com/crbazevedo/Aletheia.git
cd Aletheia
python -m pip install -r requirements-discovery.txt
python -m unittest discover -s tests -v
python -m aletheia.target_free reports/discovery.json
```

For a model-assisted research session, load [SKILL.md](SKILL.md), [HARNESS.md](research/HARNESS.md) and the [current roadmap](research/ROADMAP.md). Choose complementary [intellectual partners](skills/README.md) when the scientific direction needs reconsideration.

## Architecture

```mermaid
flowchart TD
  A[Scientific question] --> B[Intellectual partners]
  B --> C[Candidate structures]
  C --> D[Discovery instruments]
  D --> E[Adversarial and exact checks]
  E --> F[Scientific decision]
  F --> G[Knowledge and evidence]
  G --> A
```

| Component | Purpose |
|---|---|
| [aletheia](aletheia/) | Symbolic induction, structural maps, proof reuse, exact separation and verification |
| [skills](skills/) | Six portable advisory perspectives |
| [research](research/) | Scientific contracts, proofs, decisions and reproducible evidence |
| [benchmarks](benchmarks/) | Versioned evaluation corpora |
| [experiments](experiments/) | Downstream applications |
| [tests](tests/) | Regression and adversarial controls |

## Scientific status

Verified bounded capabilities include coordinate discovery, hypothesis repair, invariant synthesis, abstract proof transport, target-free polyhedral separation and certified local-to-joint obstructions. The five-variable separator calibration recovered known consequences, not original inequalities. General mathematical discovery superiority and original mathematics remain unestablished.

Correctness is mandatory. Scientific benefit is evaluated through strength, unification, generativity, transfer, explanation, novelty and cost. See the [evaluation contract](research/SCIENTIFIC-CRITERIA.md) and [evidence index](research/README.md).

## Research and contribution

- [Current direction and milestones](research/ROADMAP.md)
- [Partner prompts](skills/PROMPTS.md)
- [Reproduction and historical results](research/README.md)
- [Review and merge policy](AGENTS.md)

The partners advise; the harness verifies. Negative results are preserved. Numerical proposals require exact certificates. Lean checks are scoped to the actual compiled statements.
