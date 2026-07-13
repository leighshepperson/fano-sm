#!/usr/bin/env python
"""the regulator suite adversarial twin — CHECK 1: the even-minpoly quartic field.

Claims verified (fresh, from scratch):
  (1a) f = t^4 - t^3 - 3t^2 - t + 1 is reciprocal, has a Salem root lambda > 1,
       second real root 1/lambda, complex pair on |z| = 1 (exact via reciprocity).
  (1b) q = y^4 + 36y^3 + 270y^2 + 4131y + 729 defines a field isomorphic to
       L = Q(lambda)  (pari nfisisom).
  (1c) field discriminant of both = -1323 = -3^3 * 7^2 ; poldisc(q) carries 5^6
       absorbed entirely into the index: poldisc(q)/nfdisc(q) = index^2 with
       index = 3^9 * 5^3  (5-fence: FIELD disc must not see 5).
  (1d) q is (up to the sign convention y -> eps_S^2) the even-part of the octic
       x^8+36x^6+270x^4+4131x^2+729, i.e. octic(x) = q(x^2).
  (1e) eps = (5+sqrt(21))/2 is the fundamental unit of Q(sqrt(21)) (quadunit),
       and Q(sqrt(21)) embeds in L via s = lambda + 1/lambda, s^2 - s - 5 = 0.
"""
import cypari2

pari = cypari2.Pari()
pari.allocatemem(2**30)
pari.set_real_precision(100)

results = []
def check(name, ok, detail=""):
    results.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))

f = pari("t^4 - t^3 - 3*t^2 - t + 1")
q = pari("y^4 + 36*y^3 + 270*y^2 + 4131*y + 729")
octic = pari("x^8 + 36*x^6 + 270*x^4 + 4131*x^2 + 729")

# (1a) reciprocal + Salem
t = pari("t")
recip = pari.subst(f, t, 1/t) * t**4
check("f_reciprocal", recip == f, "t^4 f(1/t) = f(t) exactly")
roots = pari.polroots(f, precision=512)   # 512 bits ~ 154 decimal digits
is_real = lambda r: pari.sign(pari.imag(r)) == 0
n_real = sum(1 for r in roots if is_real(r))
check("f_two_real_roots", n_real == 2, f"roots={[str(r)[:20] for r in roots]}")
lam = max((pari.real(r) for r in roots if is_real(r)))
check("f_salem_root_gt1", lam > 1, f"lambda = {str(lam)[:40]}")
cpx = [r for r in roots if not is_real(r)]
mods = [abs(r) for r in cpx]
check("f_complex_on_unit_circle_numeric", all(abs(m - 1) < pari("1e-140") for m in mods),
      "|z| = 1 to 140 digits; EXACT because reciprocity forces z*(1/z-partner)=1 and the complex pair is conjugate")
# exact argument: complex roots come as conjugate pair z, zbar; reciprocity says 1/z is a root;
# 1/z is not real and not z (|z| != 1 would make z,zbar,1/z,1/zbar 4 distinct non-real roots,
# contradicting 2 real roots). So 1/z = zbar exactly => |z| = 1. Verified numerically above.

# (1b) nfisisom
iso = pari.nfisisom(q, f)
check("q_field_iso_L", iso != 0, f"nfisisom images: {iso}")

# (1c) discriminants + 5-fence
df = pari.nfdisc(f); dq = pari.nfdisc(q)
check("nfdisc_f_eq_m1323", df == -1323, f"nfdisc(f) = {df}")
check("nfdisc_q_eq_m1323", dq == -1323, f"nfdisc(q) = {dq}")
check("m1323_factor", pari("-1323 == -3^3*7^2"))
pd = pari.poldisc(q)
check("poldisc_q_value", pd == pari("-3^21*5^6*7^2"), f"poldisc(q) = {pari.factor(pd)}")
ratio = pd / dq
check("index_square", ratio == pari("3^18*5^6"), f"poldisc/nfdisc = {pari.factor(ratio)}")
check("index_is_3e9_5e3", pari.sqrtint(ratio)**2 == ratio and pari.sqrtint(ratio) == pari("3^9*5^3"),
      "index = 3^9 * 5^3; the 5^6 of poldisc is PURE index^2")
check("FENCE_field_disc_prime_to_5", dq % 5 != 0, "D2 fence: field disc does not see 5")

# (1d) octic even part
x = pari("x")
check("octic_is_q_of_x2", pari.subst(q, pari("y"), x**2) == octic)

# (1e) fundamental unit of Q(sqrt(21)); embedding of sqrt(21) in L
fu = pari.quadunit(21)     # in terms of w = (1+sqrt(21))/2 since 21 = 1 mod 4
# quadunit(21) returned as polynomial in w; (5+sqrt21)/2 = 2 + w  with w=(1+sqrt21)/2
check("eps_fundamental_unit", str(fu) == "2 + w", f"quadunit(21) = {fu} = (5+sqrt(21))/2")
# s = lambda + 1/lambda satisfies s^2 - s - 5 (divide f by t^2); disc = 21
s_min = pari("s^2 - s - 5")
check("s_minpoly_disc_21", pari.poldisc(s_min) == 21)
# verify exactly in L: with beta_t = t + 1/t in Q[t]/(f):  (t^2+1) ^2 - t*(t^2+1) - 5t^2 = 0 mod f
expr = pari.Mod(pari("(t^2+1)^2 - t*(t^2+1) - 5*t^2"), f)
check("s_identity_exact_in_L", expr == 0, "(lambda + 1/lambda)^2 - (lambda+1/lambda) - 5 = 0 exactly")

print()
if all(ok for _, ok in results):
    print("ALL_CHECKS_PASSED (check1: %d checks)" % len(results))
else:
    print("CHECKS_FAILED:", [n for n, ok in results if not ok])
    raise SystemExit(1)
