# W3-c-R V1 — forced-arithmetic vs TYPING RULE ledger (input to V2)

Verified by verify_w3cr_v1.py (46/46 PASS, ALL_CHECKS_PASSED). V1 verifies
soundness only; the items marked TYPING RULE below are conventions for V2's
smuggle/canonicality audit, not verified as forced by V1.

## FORCED ARITHMETIC (theorem-grade, verified exactly)

1. C[A4]|C3 = 4 regular copies; C[S4]|C3 = 8 (free left action + exact
   character multiplicities [4,4,4], [8,8,8]).
2. [A4,A4] = V4; A4/V4 = C3; every 1-dim (determinant) character of A4
   factors through it; the three 1-dim A4-characters restrict to the three
   DISTINCT C3-characters, i.e. the orientation channel is exactly ONE
   regular C3-copy inside C[A4].
3. Std_{S4} irreducible (<chi,chi>=1); Std|C3 has character (3,0,0) =
   regular C3-module; multiplicity of Std in C[S4] is dim Std = 3, and each
   copy restricts to one regular C3-copy.
4. sign|C3 trivial; sgn(x)Std|C3 = Std|C3 (no new charged channel).
5. The 2-dim irrep factors through S4/V4 = S3 (kernel of the pair-partition
   map = V4); on the image 3-cycle its eigenvalues are w, w^2; det factor
   (1-qw)(1-qw^2) = 1+q+q^2 = (1-q^3)/(1-q).
6. OBSTRUCTION: 1+q+q^2 = q^a(1-q^3)^b has NO integer solution. Divisor
   argument verified: ord at q=0 forces a=0; ord at q=1 (LHS(1)=3) forces
   b=0; ord at primitive cube root (LHS(w)=0, LHS'(w)=sqrt(3)i != 0) forces
   b=1. Contradiction. Brute window (a,b) in [-8,8]^2 confirms.
7. Copy counts: 4-1=3 (orientation), 8-3=5 (Std); the remaining parts are
   themselves exactly 3 resp. 5 regular C3-copies (multiplicities [3,3,3],
   [5,5,5]).
8. det(1 - q g_C) on one regular C3-fibre = (1-q)(1-qw)(1-qw^2) = 1-q^3 = r.
9. Numerics: f = t^4-t^3-3t^2-t+1 is reciprocal Salem (two real roots
   lambda, 1/lambda with product exactly 1; complex pair exactly on the unit
   circle, Re(xi) = (1-sqrt21)/4); the corollary's closed form for q has
   minimal polynomial exactly f; with q = 1/lambda:
   1/V_A = 16.81350832412682158..., (V_S/V_A)^-1 = 206.78375749795852905...,
   1/V_S = 3476.76042798614778563... (50 digits in run_output.txt).

## TYPING RULE (convention — V2 must audit canonicality)

T1. The "accounted" regular copy(ies) — the orientation copy in C[A4], the
    3 Std copies in C[S4] — are typed as the PRODUCT OF THE THREE
    QUOTIENT-LINE q-WEIGHTS, contributing q^3 each. Nothing in the character
    arithmetic forces weight q per quotient-line point, nor q^3 rather than
    r for the accounted copies.
T2. Each REMAINING regular copy is typed as the ordinary deck norm
    r = det(1-q g_C) = 1-q^3. The split accounted-vs-remaining |-> q^3-vs-r
    is the entire content of the exponent pairs (3,3) and (9,5) beyond the
    forced copy counts (1,3) and (3,5).
T3. The exclusion of the residual S3 channel uses the notion "regular
    C3-fibre determinant norm" plus the typed lattice M_det = Z e_q + Z e_r.
    The non-monomiality of 1+q+q^2 in q, r is forced (item 6); that the
    grammar admits ONLY monomials q^a r^b is the typing convention.
T4. The identification of "the tower" as PGL2(F3)=S4 over PSL2(F3)=A4 with
    charged deck C3, and "channels" as (abelianization, Std) with sign-twists
    quotiented out, is the route choice V2 must test against the sibling
    menu.

Note for V2 (route observation, zero credit): the lemma types the ONE
orientation copy as q^3 and the THREE Std copies as q^3 each; an alternative
convention typing accounted copies as r and remaining as q^3 would give
pairs (9,1) and (15,3) — the rule direction is load-bearing.
