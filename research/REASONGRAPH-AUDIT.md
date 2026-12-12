# ReasonGraph compatibility audit

Scope: crbazevedo/reasongraph, pinned commit [02eb564](https://github.com/crbazevedo/reasongraph/commit/02eb564ff1df168ea626a8136b53646c8fc66141). Source inspection: [engine.py](https://github.com/crbazevedo/reasongraph/blob/02eb564ff1df168ea626a8136b53646c8fc66141/reasongraph/engine.py), [schema.py](https://github.com/crbazevedo/reasongraph/blob/02eb564ff1df168ea626a8136b53646c8fc66141/reasongraph/schema.py). This is a domain-compatibility review, not a claim that defeasible argumentation is mathematically unsound in its intended context.

## Useful principles

- Dependency and lineage tracking, separation of generative proposals from deterministic validation, negative-evidence-driven repair tasks, and read-only visualization are relevant for the scientific outer loop.
- Aletheia already has an append-only typed journal. Reuse its existing hyperedge semantics; do not build or maintain a parallel ReasonGraph.
- Adopt explicit obligation failure vs reachable refutation, preserving previously verified knowledge. A failed proof path cannot refute the conclusion; several alternative derivations may exist.

## Incompatible defaults and concrete implementation findings

| Behavior | Source evidence | Consequence for Aletheia |
|---|---|---|
| Unsupported argument may defeat another | grounded_extension accepts nodes without attackers, including conjectural nodes; deduction adds defeated open nodes to effective refuted set. The open-node loop also places a refuted node into ready via the fallback branch. | A conjecture can be simultaneously effectively refuted and ready. Neither label is a mathematical certificate. |
| Blocked action is still rankable | decision uses is_frontier (authored intent and status) and a readiness bonus, not a hard feasible-action filter. | A high-scoring blocked task can outrank a ready task. |
| Repeated pointers increase confidence | opinion counts each evidence array entry; no identity, independence or calibration check. | Confidence is not a proof metric. Duplicating evidence cannot make a proposition true. |
| External proposal can set its status | ingest_abduced passes p.get("status", "conjectural") into make_node. | An LLM proposal can enter as proven without evidence, contrary to the documented firewall. |
| Flat prerequisite semantics | deduction treats all incoming prerequisites conjunctively. | Two alternative proof routes cannot be represented by making both prerequisite edges. A failed route need not invalidate a separately certified conclusion. |

The last row is a representation mismatch, not necessarily a bug: encode alternative derivations explicitly. Dung semantics are about acceptance in an argument graph and may suit defeasible organizational reasoning. They must not determine mathematical truth. Likewise, there is no objection to ranking research actions by utility as a separate heuristic if its benefit is demonstrated; M10/M10-R1 already provide negative evidence for transferring an unvalidated scheduler. The default empirical-supported = proven status mapping also fails Aletheia's evidence ladder.

## Executable adversarial checks

[experiments/reasongraph_audit.py](../experiments/reasongraph_audit.py) checks the five behaviors above against a clean checkout of the exact pinned commit, outside the core and without installing a dependency. The workflow is path-filtered and can be dispatched manually; normal discovery and regression do not fetch or execute ReasonGraph.

    git clone https://github.com/crbazevedo/reasongraph.git /tmp/pinned-reasongraph
    git -C /tmp/pinned-reasongraph checkout 02eb564ff1df168ea626a8136b53646c8fc66141
    python experiments/reasongraph_audit.py /tmp/pinned-reasongraph reports/reasongraph-audit.json

Decision: reject runtime integration and automatic status transfer. Keep only scoped dependency/provenance, negative findings as prompts, and hard proof obligations. No modifications to upstream ReasonGraph were made; this audit is not a repair of that project.
