r"""the dictionary unit adversarial twin — Claim 5: 3-primary parts of H^4(SL(2,7); Z) and
H^6(SL(2,7); Z) are Z/3 and 0, by the stable-elements (Cartan-Eilenberg /
Swan) method for a cyclic Sylow subgroup.  Own implementation:

  * SL(2,7) enumerated as explicit 2x2 matrices over F_7 (brute force);
  * a Sylow-3 subgroup P (order 3 since |G| = 336 = 2^4 * 3 * 7) found
    explicitly; N_G(P), C_G(P) computed by exhaustive search;
  * FUSION certified exhaustively: for every g in G, P^g \cap P is 1 or P,
    and P^g = P  <=>  g in N_G(P).  Hence the Cartan-Eilenberg stability
    condition [CE XII.10.1: res is injective on the p-part with image the
    stable elements] degenerates to invariance under N_G(P)/C_G(P);
  * the conjugation action of N_G(P) on P is computed (which power of the
    generator each normalizer element induces);
  * the induced action on H^{2m}(P; Z) = Z/3 is recomputed from scratch via
    the certified semilinear resolution lifts of lib_family_dictionary_twin (claim 4
    machinery, itself certificate-checked), NOT assumed;
  * stable elements = fixed points are then computed in Z/3.

Consistency controls: Sylow counting (n_3 = 28 == 1 mod 3), G perfect
(so H^2(G;Z) = Hom(G^ab, Q/Z) = 0 must match the stable-element answer in
degree 2), and the 3-period 4 pattern.
"""
from itertools import product
import lib_family_dictionary_twin as c3

failures = []


def check(name, ok, detail=""):
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  {detail}" if detail else ""))
    if not ok:
        failures.append((name, detail))


P7 = 7
I2 = (1, 0, 0, 1)


def mmul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return ((a * e + b * g) % P7, (a * f + b * h) % P7,
            (c * e + d * g) % P7, (c * f + d * h) % P7)


def minv(x):
    a, b, c, d = x
    det = (a * d - b * c) % P7
    assert det == 1
    return (d % P7, (-b) % P7, (-c) % P7, a % P7)


def main():
    # ---- the group ---------------------------------------------------------
    G = [m for m in product(range(P7), repeat=4) if (m[0] * m[3] - m[1] * m[2]) % P7 == 1]
    check("|SL(2,7)| = 336 = 2^4 * 3 * 7 (Sylow-3 is cyclic of order 3)",
          len(G) == 336 and 336 == 16 * 3 * 7)

    # closure/inverse sanity (it really is the group, not just a set)
    import random
    rng = random.Random(7)
    sample = [rng.choice(G) for _ in range(400)]
    ok_cl = all(mmul(x, y) in set(G) for x, y in zip(sample[::2], sample[1::2]))
    ok_inv = all(mmul(x, minv(x)) == I2 for x in sample)
    check("closure and inverses verified on samples", ok_cl and ok_inv)

    # ---- Sylow-3 subgroup --------------------------------------------------
    x = next(m for m in G if m != I2 and mmul(m, mmul(m, m)) == I2)
    x2 = mmul(x, x)
    P = {I2, x, x2}
    check(f"explicit order-3 element found: x = {x}; P = <x> has order 3",
          len(P) == 3 and x2 != I2 and mmul(x, x2) == I2)

    # ---- normalizer, centralizer, fusion ------------------------------------
    N, C = [], []
    for g in G:
        gi = minv(g)
        conj = {mmul(mmul(g, p), gi) for p in P}
        if conj == P:
            N.append(g)
            if mmul(mmul(g, x), gi) == x:
                C.append(g)
    check("|N_G(P)| = 12, |C_G(P)| = 6, Weyl group W = N/C of order 2",
          len(N) == 12 and len(C) == 6 and len(N) // len(C) == 2,
          f"|N|={len(N)}, |C|={len(C)}")

    n3 = len(G) // len(N)
    check("Sylow count n_3 = [G:N] = 28 == 1 mod 3 (Sylow's theorem holds)",
          n3 == 28 and n3 % 3 == 1)

    # exhaustive fusion certificate: for EVERY g, P^g cap P in {1, P}
    ok_fusion = True
    for g in G:
        gi = minv(g)
        Pg = {mmul(mmul(g, p), gi) for p in P}
        inter = Pg & P
        if not (inter == {I2} or inter == P):
            ok_fusion = False
        if (Pg == P) != (g in set(N)):
            ok_fusion = False
    check("fusion exhaustive: P^g cap P is 1 or P for all 336 g; P^g = P iff g in N",
          ok_fusion)

    # which automorphisms of P does N induce?  x -> x^k, k in {1,2}
    exps = set()
    for g in N:
        gi = minv(g)
        y = mmul(mmul(g, x), gi)
        k = 1 if y == x else (2 if y == x2 else None)
        assert k is not None
        exps.add(k)
    check("N_G(P) realizes BOTH automorphisms of P: W acts by inversion (k=2 realized)",
          exps == {1, 2}, str(exps))

    # ---- action on H^*(P; Z), recomputed from the certified resolution ------
    res_ok = all(ok for _, ok in c3.certify_resolution(pmax=7))
    check("C3 resolution re-certified inside this script", res_ok)
    H = c3.cohomology(6)
    check("H^k(P;Z) = Z,0,Z/3,0,Z/3,0,Z/3 (k=0..6) recomputed",
          H == [[0], [], [3], [], [3], [], [3]], str(H))

    action = {k: c3.aut_action_on_H(k, degrees=(2, 4, 6)) for k in sorted(exps)}
    check("inversion action on H^2,H^4,H^6 = 2,1,2 mod 3 (solved semilinear lift)",
          action[2] == {2: 2, 4: 1, 6: 2}, str(action))

    # ---- stable elements -----------------------------------------------------
    # H^{2m}(P) = Z/3; class a is stable iff act_k(a) = a for every realized k.
    def stable_subgroup(deg):
        return [a for a in range(3)
                if all((action[k][deg] * a - a) % 3 == 0 for k in exps)]

    st2, st4, st6 = stable_subgroup(2), stable_subgroup(4), stable_subgroup(6)
    check("stable elements in H^2(P) = 0 (order 1)", st2 == [0], str(st2))
    check("CLAIM: H^4(SL(2,7);Z)_(3) = stable elements in H^4(P) = Z/3 (order 3)",
          len(st4) == 3, str(st4))
    check("CLAIM: H^6(SL(2,7);Z)_(3) = stable elements in H^6(P) = 0 (order 1)",
          st6 == [0], str(st6))

    # ---- independent consistency controls ------------------------------------
    # G perfect => H^2(G;Z) = Hom(G^ab, Q/Z) = 0; must agree with stable H^2 = 0.
    Gset = set(G)
    comms = {mmul(mmul(g, h), mmul(minv(g), minv(h)))
             for g in [rng.choice(G) for _ in range(60)]
             for h in [rng.choice(G) for _ in range(60)]}
    # generate subgroup from sampled commutators
    gen = {I2}
    frontier = {I2}
    gens = list(comms)
    while frontier:
        new = set()
        for a in frontier:
            for b in gens:
                c_ = mmul(a, b)
                if c_ not in gen:
                    gen.add(c_)
                    new.add(c_)
        frontier = new
    check("SL(2,7) is perfect (commutator subgroup = G): H^2(G;Z)=0 matches stable-H^2=0",
          gen == Gset, f"|[G,G]| >= {len(gen)}")

    # 3-period pattern: with W of order 2 acting by inversion the 3-primary
    # cohomology is (Z/3 for k == 0 mod 4, k>0; else 0) -- degrees 2,4,6 above
    # instantiate the k=2,4,6 cases of Swan's 2|W|-periodicity.
    check("pattern: stable orders (deg 2,4,6) = (1,3,1) consistent with 3-period 4",
          (len(st2), len(st4), len(st6)) == (1, 3, 1))

    print("ALL_CHECKS_PASSED" if not failures else f"CHECKS_FAILED: {len(failures)}")


if __name__ == "__main__":
    main()
