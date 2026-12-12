# M09 — Mission reset and transversal structural-discovery experiment

## Research contract (supersedes the old forward roadmap)
Aletheia is a general mathematical structure-discovery system. Anticipation is one downstream application, not the development objective. The objective is to induce a reusable structure not supplied as an answer, establish its validity, and use it to derive consequences excluded from structure selection. Preserve M00–M08 as regressions, not as the primary score. Never promote a component solely for code volume, test count, syntactic compression, or more generated conjectures. Require a predeclared improvement against the strongest relevant baseline or explicitly record a negative/limited result. Scope novelty separately. Budget and discovery/validation costs must be included before any compute-efficiency claim.

## M09 question
Can one exact, domain-independent mechanism discover an algebraically independent generating coordinate system from a corpus of symbolic observables, and use that structure to derive withheld high-order polynomial equalities with smaller representations?

Two deliberately distinct mathematical families, no target theorem passed to induction:
- Euclidean invariant geometry of two planar vectors: squared norms of u, v, u+v, u-v, 2u+v, u+2v, inner product, squared determinant.
- Symmetric polynomials of three variables: elementary symmetric e1,e2,e3; sums of squares/cubes; sum of squared pair-products; squared product; product of pairwise sums.

Input consists of explicit rational polynomials with anonymous observable identifiers. This is not inference from noisy numerical examples. Expert coordinates (norms and inner product; e1,e2,e3) are isolated to the comparator.

Mechanism: enumerate observable subsets of size 1..3 and degree <=3 monomial features; test exact spanning of all source observables by rational linear algebra on primitive-variable polynomial coefficients. Reject candidate coordinates unless a nonzero rational Jacobian minor is witnessed at a fixed list of points. Rank successful structures by smallest number of coordinates, then dictionary term cost, then lexicographic order. Store definitions and coordinate-to-primitive maps; verify by independent symbolic expansion. This is discovery of a coordinate representation among existing observable subsets, not invention of unrestricted new primitives.

Evaluation grammar fixed before running: all observable monomials of total degree 2,3,4; powers 2,3,4 of linear forms O_i, O_i+O_j, O_i-O_j, O_i+2 O_j, 2 O_i+O_j, 2 O_i+2 O_j for i<j. Deduplicate exact formal-observable polynomial expressions. Freeze all learned dictionaries before generating/normalizing evaluation expressions. Discover equality pairs by exact canonical signatures and report pairs involving at least one degree-4 expression (above induction degree). No equalities from this evaluation corpus used for selection.

Baselines:
(1) exact direct symbolic normalization in primitive coordinates (full precision, all input information);
(2) fixed expert coordinate dictionary fitted with same solver and degree limit (an oracle with supplied domain insight);
(3) linear-only discovery: same search and Jacobian gate, degree 1; report failure if it cannot represent all observables. Do not inflate comparative gains from missing baseline coverage.
Report for both complete representations all equality and inequality pairs (partition equivalence), high-order equalities, witnessed generators, dictionary cost, total monomial slots of normalized evaluation corpus including both learned dictionary and primitive-coordinate definitions. Direct baseline stores normalized expressions without dictionary. Monomial-slot cost is explicitly a sparse representation proxy, not bit complexity or proof runtime. Report induction search count, linear systems and monomial work separately. No compute or statistical generalization claim.

Promotion gate: independently re-expand all selected definitions and verify equality of the entire evaluation partition with exact direct normalization, zero false positives or negatives. In both domains require >=20% net reduction in stored monomial slots versus direct, including dictionary, and at least one high-order equality pair found per domain. Compare to expert baseline; parity is allowed for this recovery test but no superiority claim if tied or worse. Record failure of any gate and do not weaken threshold after seeing results. Distinct domain adapters supply polynomials, not theorem-specific rules; fixed vocabulary and synthetic corpora are limitations. New mathematical novelty remains unestablished. No new Lean certification required for this exact-polynomial pilot; do not mislabel symbolic checking as Lean.

## Next gates
M10: transferable structural induction across independent theorem families, including explicit abstention and leave-family-out evaluation on a curated external corpus.
M11: discover and select new definitions (not only subsets of known observables), compare against strongest prior algorithms on matched information and costs.
M12: independently certify useful induced theories and genuinely withheld consequences, using Mathlib where appropriate.
M13: candidate new mathematics, prior-art review, external scrutiny and replication. No application-specific roadmap may supersede these capability gates.
