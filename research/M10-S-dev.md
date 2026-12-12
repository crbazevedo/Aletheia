# M10-S development — certified invariant ideals

## Decision

Retain the exact structural discovery pilot and its verified-partial-checkpoint mechanism. **Do not promote M10-S.** The three external-source development models were inspected and refined during development; no final held-out evaluation or scientific novelty is claimed. There is no robust two-family cost advantage over the best implemented complete comparator. DIG itself and full invariant-ideal fixpoint algorithms were not executed.

## Evidence and scope

See [preregistration and recorded development amendments](M10-S-dev-plan.md), [model transcription and source blob hashes](../benchmarks/m10s/development.json), [post-discovery consequences](../benchmarks/m10s/consequences.json), [implementation](../aletheia/invariant_ideals.py), [tests](../tests/test_invariant_ideals.py), and [measured development results](M10-S-dev-results.json).

The models are unguarded rational polynomial transitions transcribed from public DIG NLA programs sqrt1, cohencu and geo1. Removing guards, counters and machine overflow semantics is an explicit mathematical abstraction; this does not verify the original C programs. The source assertions are public and were inspected. Exact symbolic certificates use SymPy 1.14.0; not Lean and not an independently implemented arithmetic kernel. No new mathematical theorem or unrestricted theory induction is claimed.

## Structural certificate

Let R be all states reachable by finite paths from the symbolic initial map under the admitted polynomial transformations. For a proposed generator list g_i over QQ, check g_i(init)=0 and, for every transition F_j, an expanded polynomial identity g_i(F_j)=sum_l q_ijl*g_l. Induction on path length gives I=<g_i> subset of the vanishing ideal of R. The proof does not require an individual generator to be fixed under F_j.

For degree bound D, use a graded monomial order and the nondivisible monomials of degree <=D relative to leading monomials of the computed basis. Multivariate division of any polynomial p of degree <=D produces a remainder r of degree <=D supported on these monomials. If p vanishes on R, r vanishes on R because p-r belongs to the sound ideal. Replay the concrete sample paths independently using exact coefficient evaluation. If the evaluation matrix of the nondivisible monomials on these reachable points has full column rank, r=0. Thus every polynomial relation of degree <=D on R belongs to I. The stated dimension follows by subtracting the number of standard monomials from the full degree-bounded monomial count. This is a sufficient certificate, not a claim that the algorithm always finds one.

## Development results

All four new local unit tests passed. Source-only discovery recovered exact sound and degree-complete ideals for sqrt1 (26 independent bounded relations / 2 Groebner generators), cohencu (57 / 5), and geo1 with grid 0..7 (10 / 1). Nine distinct post-discovery queries were verified by exact membership; the geo1 queries also passed with the sound partial checkpoint at grid 0..4. The constant 1, forged reachability path and insufficient rank controls were rejected. The dimension is a vector-space dimension per system, not a theorem count or CPU saving.

| Model / grid | Dense median CPU s | Incremental | Fixed-polynomial | Guided checkpoint |
|---|---:|---:|---:|---:|
| sqrt1 0..4 | .050241 | .024329 | .081788 | .029096 |
| cohencu 0..4 | .092383 | .046270 | .166490 | .057841 |
| geo1 0..4 | .107210 (unsound) | .106212 (unsound) | .102596 (incomplete) | .132164 (sound partial) |
| geo1 0..7 | .143376 | .141730 | .148261 (incomplete) | .126612 |

Three repetitions per method per model, local process CPU including sampling, fitting and verification. The unrounded measurements and prior runs are preserved. Small subsecond timings vary between runs; no statistical or cross-machine speed claim. Guided uses fewer fitting matrix entries (130/195/1288 vs dense 455/910/3220) for the three completed models, but must pay for certification, including failed checks. Its CPU improvement against dense in the final run is 42.1%, 37.4%, 11.7%; against the strongest other complete method (incremental) it is slower in the first two, and only 10.7% faster on geo1. Neither the fixed-polynomial restriction nor a deliberately incomplete sample is an adequate strong baseline for a performance claim.

## Lessons from the negative experiments

1. A finite sample nullspace may contain spurious relations: on geo1, the parameter grid 0..4 produces a degree-4 ideal that fails pullback closure. Both dense and incremental proposals are rejected. Development-only grid expansion to 0..7 repaired the certificate, not a final holdout.
2. The degree-2 relation p=x*z-x-y+1 is already sound. It satisfies p(F)=z*p, not p(F)=p. The fixed-polynomial baseline therefore misses the nontrivial invariant ideal. Retain stable structures rather than insist on fixed individual elements.
3. A higher-degree proposal can fail after a sound lower-degree checkpoint. Return the last checked sound ideal with a partial status, preserving the failed extension in the audit trace. On the original geo1 grid the guided method now returns p, refuses completeness and still proves the two membership queries. It never upgrades sample agreement to universal truth.
4. Early certificate-guided stopping can avoid high-degree fits but repeated certification has a real cost. In all three repaired models the guided algorithm obtains a degree-4 completeness certificate after fitting through degree 2; this does not imply a robust efficiency advantage.

## Next discriminating experiment

M10-S remains open; M11 remains unpromoted. Before freezing any final families, develop counterexample-guided completion: distinguish failure of initialization, failure of closure and failure of quotient rank; seek a reachable witness that falsifies an uncertified proposal or increases quotient rank, preserving all certified checkpoints. Compare against dense/incremental exact interpolation, a real established invariant-discovery method, and a sufficiently strong domain comparator at matched end-to-end budgets. Use separate development data for calibration; freeze two fresh, distinct families and the existing +10pp / 20% benefit gate only when feasible. Do not tune final holdouts or claim a novelty result from rediscoveries.

## Reproduce

    python -m unittest discover -s tests -p test_invariant_ideals.py -v
    python -m aletheia.invariant_ideals reports/m10s-dev.json

Exact report facts are regression-tested; CPU times are observations, not hash-stable assertions.
