"""Third, pure-Python check of Erdos #1065 counts up to 10^7 (standard library only).
Uses a smallest-prime-factor table instead of Miller-Rabin or double sieving.
A1 = primes p = 2^k q + 1 (q prime, k>=0); A2 = primes p = 2^k 3^l q + 1 (q prime, k,l>=0)."""
import sys
N = int(sys.argv[1]) if len(sys.argv) > 1 else 10**7
spf = list(range(N + 1))
i = 2
while i * i <= N:
    if spf[i] == i:
        for j in range(i * i, N + 1, i):
            if spf[j] == j: spf[j] = i
    i += 1
isp = lambda n: n >= 2 and spf[n] == n
def in_A1(p):
    m = p - 1
    while m % 2 == 0: m //= 2
    return m == 1 or isp(m)          # m==1: p-1 = 2^u, take q=2
def in_A2(p):
    if in_A1(p): return True
    m = p - 1
    while m % 2 == 0: m //= 2
    v = 0
    while m % 3 == 0: m //= 3; v += 1
    return m == 1 or isp(m)          # m==1: p-1 = 2^u 3^v (v>=1), take q=3
c1 = c2 = 0; marks = {10**e for e in range(1, 20)}
for p in range(3, N + 1):
    if spf[p] == p:
        c1 += in_A1(p); c2 += in_A2(p)
    if p in marks: print(f"x={p} A1={c1} A2={c2}")
# values from erdosproblemaday.com/report/1065 (July 2026 table), used only as a control
expected = {10: (3, 3), 100: (15, 23), 1000: (59, 117), 10**4: (257, 580), 10**5: (1470, 3264), 10**6: (9287, 20479), 10**7: (65061, 140205)}
if N in expected: print("MATCHES published table" if (c1, c2) == expected[N] else "MISMATCH")
