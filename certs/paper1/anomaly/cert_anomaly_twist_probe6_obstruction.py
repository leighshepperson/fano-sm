import sympy as sp
m, T = sp.symbols("m T", integer=True)
yq = 3 + 6*m
yd = -27 - 60*m
S = 48 + 96*m
C = 54 - 2*yd**3 - 4*yq**3
expr = sp.expand((4*C - S**3))          # = 3 S T^2
print("4C - S^3 =", expr)
print("3S =", sp.expand(3*S))
quo = sp.simplify(expr / (3*S))
print("T^2 =", sp.factor(quo), " = ", sp.expand(quo))
# integrality/square obstructions mod small n: T^2 must be integer and QR
for n in (4, 8, 16, 3, 9, 5, 7, 32, 64):
    vals = set()
    bad = True
    for mm in range(n*8):
        Sv = 48 + 96*mm
        val = (4*(54 - 2*(-27-60*mm)**3 - 4*(3+6*mm)**3) - Sv**3)
        if val % (3*Sv) == 0:
            t2 = (val // (3*Sv)) % n
            vals.add(t2)
    sq = {(x*x) % n for x in range(n)}
    print("mod", n, "T^2 values", sorted(vals), "squares", sorted(sq),
          "obstructed" if not (vals & sq) else "not obstructed")
