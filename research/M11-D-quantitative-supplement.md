# M11-D supplement — exact magnitude of hidden negativity in noisy square models

2026-12-13. PR26 independently covers the qualitative classification, its multipartite generalization and repair-count law. PR27 was initially created from main before discovering this concurrent open PR; do not merge redundant M11-D files. This supplement retains two new development controls and a quantitative analytic follow-up. No promotion or novelty claim; quantitative calculation was post-hoc (not preregistered, not held-out). No independent agents.

## Two exact controls

The original registered plan is preserved at commit f698e3e89c0871d53f424a5cc55b8eeb6a2839c9; the initial report and outputs at e39e982d2588a496d8fd65af6e052cf1024c6074. The independent duplicate written proof of the two-factor completion criterion is not additional mathematical evidence. PR26 is the canonical qualitative record.

Run python research/m11d_controls.py (executed locally with exact integer arithmetic, SHA256 source 1fa4ad7ab1f1eae06bc7c8d2943f9e712a418c97ed4c707267b62b6003321c41; stdout 33645c9624a3768854429e9efd128edbb59c6cbc7122a54ffc90f8ca3efc9d01).
- Pure representation loss: A=[[1,1],[0,1]], B=A^T, M=[[1,1],[1,0]], f=(1,-1). M is locally factorizable but f^T M f=-1. Adding f as a coordinate on either side exposes the invalid conditional (0,1). Safe AHB forces h22=0 and h11+h12+h21<=1, while t-retention requires h12,h21>=t; hence t<=1/2, attained by h12=h21=1/2. M11-C lower bound yields beta=1/2.
- Pure intrinsic loss: two saturated square cones, standard unnormalized PR box M_(x,a),(y,b)=1[a xor b=xy]. All 16 deterministic products obey W=2*mass00-CHSH>=0 (values 0 or 4), M gives W=-4, and all products have forbidden support. Hence no nonzero safe separable submatrix and beta=0. Both cases passed, including two corruption checks each. Known-answer controls, not independent external families.

## Quantitative theorem candidate (written proof)

Use the noisy square state cone of Janotta–Lal (PRA 2013, 052131, arXiv:1302.2632). Let C={(t,x,y):t>=|x|,t>=|y|}, full dual extreme effects F={(1,±1,0),(1,0,±1)} and restricted generators E_p obtained by replacing ±1 by ±p, 0<p<=1. For two factors with noise parameters p,q use R_1, positivity on F⊗E_q and E_p⊗F. Normalize M_00=1. Define r(p,q)=max of -f^T M g for the full extreme product f=g=(1,1,0). By symmetry this is the worst negative value among full extreme products with this normalization. It is a counterfactual unrestricted effect, not an observed negative probability; dividing by four gives outcome-effect normalization. Different from beta, resource weight or CHSH.

For 0<p,q<1 set u=(1-q)/q, v=(1-p)/p. Then

    r(p,q) = (2+min(u,v))/(1+1/u+1/v)
           = (1-P^2)(1-Q)/(P*(1-P*Q)),
    P=max(p,q), Q=min(p,q).

At P=1, r=0. For p=q=lambda, r=(1-lambda)/lambda.

Proof: write a=M_10, b=M_01, c=M_11 and let r'=-(1+a+b+c). The ++ tests yield a>=r'/u-1, b>=r'/v-1; the -- tests give r'<=u-(u+2)a-2b and r'<=v-2a-(v+2)b. Substitution yields r'<=min(u+2,v+2)/(1+1/u+1/v). For attainment choose a=r/u-1, b=r/v-1, c=-1-a-b-r and all entries involving y zero. Since 0<=r<=2 min(u,v), a,b are in [-1,1]. The ++ tests vanish, -- tests are nonnegative by the bound, the mixed signs in F⊗E_q are (1+q)(1+a)+q r and (1-q)(1-a)+2q(1+b)+q r, both nonnegative (a,b∈[-1,1], r≥0); analogously for E_p⊗F. Tests involving the other axis reduce to nonnegative marginal values or 1. Thus the witness lies in R_1 and attains the bound. If P=1, one full side gives full-maximal positivity, and a product state with f=0 attains zero.

Exact controls: 64 ordered pairs from {1/10,1/4,1/2,2/3,3/4,4/5,9/10,1}². Rational witness arithmetic, 2048 original product-test evaluations, all nonnegative, and exact target equality in each case. Independent numerical comparator: SciPy HiGHS full 9-variable LP with unrestricted variable signs, normalized first entry, all 32 test rows; maximum absolute objective discrepancy 1.055e-15. No formal kernel verification, no independent reviewer, no novelty claim. Results: r(1/2,1/2)=1, r(4/5,1/2)=3/8, r(9/10,9/10)=1/9, r(1,1/2)=0. Source in m11d_quantitative.py.

Interpretation: the number of absent facets is constant 16 for p,q<1, yet magnitude varies continuously and tends to zero when either approaches 1. At fixed P, the other noise level still matters. Equal-noise scaling of correlations by 1/lambda is already known in Janotta's 2014 thesis section 4.5, eq. 4.27 (https://d-nb.info/1102828599/34); the symmetric bound is therefore close to existing results. The asymmetric exact optimization is a scoped candidate consequence, not established new mathematics. Strongest comparison: full existing noisy joint-state characterization and quantitative robustness theory, not merely count-based comparator. No complete priority audit or held-out external-family transfer. Retain as development and do not extend the square grid. Next seek general exact dual certificates for quantitative loss in other externally sourced effect-restriction families; abandon if standard cone duality alone exhausts the question. No new engine or dependencies.

Operational decision: PR27 is a draft supplement based on main, not stacked on PR26. PR26 has now been technically self-reviewed and merged at d56cd2c93eb244444de5117f1b99424947e23885 after three successful exact-head workflows. PR27 remains a supplement; the updated head requires review and CI. Full suite not run locally.
