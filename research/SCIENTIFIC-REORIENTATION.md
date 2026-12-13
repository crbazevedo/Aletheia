# Scientific reorientation — from bounded recovery to meaningful discovery

Date: 2026-12-13. This is a strategic checkpoint, not a new promoted milestone.

## Diagnosis

The scientific mission remains invention and understanding of reusable mathematical structure. M09's bounded coordinate-recovery gate passed; M10/M10-R1 and M10-S variants did not establish the registered comparative benefits. M10-T through M11-C developed exact obstruction, abstraction, separation and composition instruments. They produced scoped mathematical explanations and strict counterexamples to restricted hypotheses, but repeatedly tied or recovered established theories. The two independent external-family and originality gates remain open. Neither test counts, journal nodes, increasingly specialized modules nor repeated assistant-designed generalizations establish discovery superiority.

The current mathematical thread is compositional sufficiency: individually admissible witnesses, abstractions or factorizations need not compose. It connects common-information extension obstructions, graph transport, minimal tree interfaces, finite distributivity, and semiring regularity. Treat this as a candidate research theme, not an established new unified theory. Preserve all negative results and existing instruments. Stop extending tiny generated domains merely to report more successful tests.

## Questions governing the next scientific choice

1. Distinguish intrinsic obstructions from those created by the embedding, observation vocabulary or chosen representation.
2. Determine what information or structure is necessary and sufficient to preserve compatibility under composition.
3. Decide whether individual quantitative retention indices suffice to predict joint retention; construct exact counterexamples if not.
4. Determine which laws are representation-invariant and which change with the algebra of composition.
5. Identify a precise scientific question whose answer is not supplied by the strongest existing theory; compare actual statements and hypotheses, not names or weak baselines.

The fifth question is a hard gate for committing to another research line. Partner lenses are used sequentially unless isolated workers actually run. Carlos requests an explanation of the primitive; Sophia asks why a specialist would care; Eris seeks a decisive falsifier. The director chooses by scientific criteria v2, not a vote.

## External anchor and exploratory analytic result

For finite nonnegative matrices A and B, let C=cone(columns(A)) and D=cone(rows(B)), in their real linear spans. Consider L(A,B)={M: M=AP=QB for P,Q>=0}, and S(A,B)={AHB:H>=0}. Then

    S(A,B) = C tensor_min D
    C tensor_min D ⊆ C tensor_max D ⊆ L(A,B).

The first identity follows by expanding H as nonnegative coefficients of elementary outer products. For the second inclusion, every pair of positive dual functionals is nonnegative on each elementary tensor. For the last, local coordinate restrictions are positive dual functionals; a tensor in the maximal cone has each row in D and each column in C by bipolarity. Locally representable matrices lie in span(C) tensor span(D). Thus the min/max difference is intrinsic to ordered spaces, while the remaining gap can depend on the embedding into coordinate orthants. This is a relation to known cone theory, not identification of the two gaps.

Primary external anchor: Aubrun, Lami, Palazuelos, Plavala, *Entangleability of cones*, GAFA 31 (2021), 181–205, https://arxiv.org/abs/1911.09663, https://doi.org/10.1007/s00039-021-00565-5. Their theorem states that minimal and maximal tensor products of finite-dimensional proper cones coincide iff at least one is simplicial. Apply in each nonzero cone's linear span. Therefore if both cones are nonsimplicial then S is strictly smaller than L. The converse does NOT follow: simpliciality alone does not make an embedding a positive retract of the orthant. E.g. take A=B=M=[[1,1],[0,1]], where both cones are simplicial yet M cannot equal AHB with nonnegative H because H=A^{-1} has a negative entry. This is the representation gap.

A useful sufficient condition: call C saturated in its coordinates when C=span(C) ∩ R^m_+. If C is saturated, the restrictions of coordinate functionals generate C* (polyhedral duality/Farkas). Every locally representable M then evaluates nonnegatively against every product of positive dual functionals, since all rows lie in D. So L=C tensor_max D. The same holds if D is saturated. In this scope the established Barker theorem gives a complete pair-compatibility test: exactness iff one cone is simplicial. This is an application of the existing theorem, not a new proof of it.

### Individual retention scores do not determine pair retention

Define beta(A,B)=inf over nonzero M in L(A,B) of the maximum t in [0,1] for which some H>=0 has tM<=AHB<=M. Assume L contains a nonzero M. The M11-C argument, applied on either side, gives beta(A,B)>=max(alpha(A),alpha(B^T)), where the right index is for the transposed interface (equivalently B with BKB). The following explicit pairs have identical individual indices and different exact beta values.

    A_square = [[1,1,0,0],[0,0,1,1],[1,0,1,0],[0,1,0,1]]
    A_triangle = [[1,1,0],[1,0,1],[0,1,1]]
    B = [[1,1],[0,1]]

Both A matrices have two positive entries in each row/column and no all-positive 2x2 submatrix. Every nonzero coefficient of K in AKA produces a positive entry in a forbidden cell, so any safe AKA<=A must be zero. Hence alpha(A_square)=alpha(A_triangle)=0. The previous triangular theorem gives alpha(B)=alpha(B^T)=1/2.

For A_square, the column cone is exactly {x>=0: x1+x2=x3+x4}: a nonnegative 2x2 table with these row and column sums always exists (construct by allocating min(x1,x3) first). Each local M=[x,y] has x,y in this cone and y>=x because its rows lie in cone(rows(B)). The difference y-x is nonnegative and satisfies the same equality, hence also belongs to C. Choose nonnegative H with A_square H=[x,y-x]. Then A_square H B=M. Thus beta(A_square,B)=1 despite both individual scores below one.

For A_triangle, consider

    M = [[1,1],[1,1],[0,2]]
    P = [[1,0],[0,1],[0,1]]
    Q = [[1,0],[1,0],[0,2]]
    H = [[1/2,0],[0,1/2],[0,1/2]].

M=A_triangle P=Q B. The first column of any safe coupling H' must have form (s,0,0)^T (because M_31=0). Write the second column as (u,v,w)^T. Retention t imposes s>=t and v+w>=2t; safety in the first two rows of the second visible column imposes s+u+v<=1 and s+u+w<=1. Hence 2t<=v+w<=2(1-t), i.e. t<=1/2. The displayed H attains it. M11-C's right-sided guarantee is at least 1/2 for every local M, so beta(A_triangle,B)=1/2 exactly.

These are analytically derived exploratory witnesses, not a preregistered independent evaluation. Exact integer JavaScript checks executed in this session: all 16 and 9 K-coordinate contributions in the two A matrices violate at least one zero entry, respectively; M=A_triangle P=Q B; 2 A_triangle H B=[[1,2],[1,2],[0,2]] lies between M and 2M. The universal claims use the written proofs above. No new solver or core module. No novelty claim. The exact pair examples use different dimensions; they refute determination by the two retention scalars alone, not a proposed formula with dimension or additional invariants.

## Research decision and entry gate

Prioritize the distinction between intrinsic composition obstruction and representation-induced loss, not a larger matrix sweep. Initial literature anchors (abstracts/primary bibliographic records inspected; not a full-text priority audit): the GAFA theorem above, Aubrun et al., *Universal gaps for XOR games from estimates on tensor norm ratios*, https://arxiv.org/abs/1809.10616, and Aubrun, Müller-Hermes, Plavala, *Monogamy of entanglement between cones*, https://arxiv.org/abs/2206.11805. These show that quantitative tensor gaps and extension hierarchies are established research; do not count rediscovery as novelty. M11-A and M11-B remain evidence for other algebraic manifestations, not proofs of a universal theory relating them to these cones.

Next round must start with a short literature matrix: precise known results, assumptions, invariants and proof mechanisms; what is not covered by them, and an external question with genuine mathematical headroom. Investigate whether beta has a decomposition, bound or obstruction certificate separating intrinsic cone incompatibility from embedding loss; treat this as a conjectural research question, not a known open problem. Include existing quantitative tensor norm/robustness measures as competitors and establish whether the entrywise no-overestimation retention metric is substantively different. If no meaningful gap survives, abandon this line and select a different external mathematical question, instead of optimizing factorization. Freeze the comparator, permissible information and two distinct external theorem families with genuine held-out consequences before evaluation. A complete novelty claim requires precise full-text prior-art and independent scrutiny. A scoped new result requires a proved nontrivial comparative gain; expert parity is not enough.

Restrict new engineering to recurring needs discovered while solving the external question. Existing exact arithmetic and projected-separator tools should be reused. Do not add additional partner personas, graph databases, orchestration or specialized toy solvers in response to this checkpoint. Preserve scientific criteria v2, all historical failed gates, and repository review policy.

## Maintenance

PR #24 merged at 5ec4eee6de6f40fd25c5d94e736717f9f2a90990 after all three exact-head workflows passed (101 core + 11 application tests, deterministic M11-C report hash and 25-round/135-node journal validation). Technical self-review, no separate reviewer response. The checkpoint is documentation and written exploratory mathematics, not an additional certified scientific milestone.
