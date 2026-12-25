# exact check of e495c candidates: lines "n d x a"; prints survivors "n m2 A2 m3 A3 L(n)" with A2*A3*CD < CN*n, sorted & deduped
import sys
from math import isqrt
from decimal import Decimal, getcontext
getcontext().prec = 90
CN, CD = int(sys.argv[1]), int(sys.argv[2])     # c = CN/CD
def near(n, d):
    s = d*n*n; r = isqrt(s); m = r+1 if s > r*r + r else r
    return m, abs(s - m*m)
S2, S3 = Decimal(2).sqrt(), Decimal(3).sqrt()
out = {}
bad = 0
for line in sys.stdin:
    n, d, x, a = map(int, line.split())
    m, A = near(n, d)
    if m != x or A != a: bad += 1; continue
    m2, A2 = near(n, 2); m3, A3 = near(n, 3)
    if A2*A3*CD < CN*n:
        L = Decimal(n) * abs(Decimal(n)*S2 - m2) * abs(Decimal(n)*S3 - m3)
        out[n] = (m2, A2, m3, A3, L)
for n in sorted(out):
    m2, A2, m3, A3, L = out[n]
    print(n, m2, A2, m3, A3, f"{L:.30f}")
print("candidates failing seed check:", bad, file=sys.stderr)
