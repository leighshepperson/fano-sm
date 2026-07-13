from math import isqrt
# node {(0,0;1),(0,0;1),(0,0;2),(0,0;4),(0,1;1)}: y_3bar=-2 pinned;
# y_d + 10 y_q = 3; y_s1+y_s2 = 6 - 2y_d - 4y_q; cubic: sum y_s^3 + 2y_d^3 + 4y_q^3 - 24 = 30
# parametrize y_q = 3 + 6m
hits = []
for m in range(-200000, 200001):
    yq = 3 + 6*m
    yd = 3 - 10*yq
    S = 6 - 2*yd - 4*yq
    C = 54 - 2*yd**3 - 4*yq**3
    if S == 0:
        if C == 0:
            hits.append((m, "line"))
        continue
    num = S**3 - C
    if num % (3*S):
        continue
    p = num // (3*S)
    disc = S*S - 4*p
    if disc < 0:
        continue
    r = isqrt(disc)
    if r*r != disc:
        continue
    if (S + r) % 2 == 0:
        y1 = (S + r)//2; y2 = (S - r)//2
        if y1 % 6 == 0 and y2 % 6 == 0:
            hits.append((m, y1, y2, yd, yq))
print("hits:", hits[:10], "total", len(hits))
