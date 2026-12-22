"""Reconstruct the inputs and run both exhaustive searches offline."""
import os
import subprocess
from tempfile import TemporaryDirectory
from pathlib import Path
from fractions import Fraction as Q
from math import comb

if not __debug__:
    raise SystemExit("Use Python without -O")

HERE = Path(__file__).resolve().parent


# Arithmetic in F_p[X] for the irreducibility test.
def ev(f, x):
    z = 0
    for a in reversed(f):
        z = z * x + a
    return z


def trim(a):
    a = list(a)
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def rem(a, b, p):
    a = trim([x % p for x in a])
    b = trim([x % p for x in b])
    while len(a) >= len(b) and a != [0]:
        j = len(a) - len(b)
        v = a[-1] * pow(b[-1], -1, p) % p
        for i, x in enumerate(b):
            a[j + i] = (a[j + i] - v * x) % p
        a = trim(a)
    return a


def mul(a, b):
    c = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i + j] += x * y
    return c


def gcd(a, b, p):
    while b != [0]:
        a, b = (b, rem(a, b, p))
    return a


def power(a, k, f, p):
    b = [1]
    while k:
        if k & 1:
            b = rem(mul(a, b), f, p)
        k //= 2
        a = rem(mul(a, a), f, p)
    return b


def subx(a):
    a = list(a) + [0] * max(0, 2 - len(a))
    a[1] -= 1
    return a


def irreducible(f, p):
    n = len(f) - 1
    r = [0, 1]
    for j in range(1, n + 1):
        r = power(r, p, f, p)
        if n % j == 0 and j < n:
            if len(gcd(f, trim([x % p for x in subx(r)]), p)) > 1:
                return False
    return rem(subx(r), f, p) == [0]


def certify():
    # Coefficients run from the constant term upwards.
    P = [int(i in (0, 19, 22, 25, 44)) - int(i in (1, 7, 11, 33, 37, 43))
         for i in range(45)]
    G = [0, 7, 19, -276, -609, 1606, 2964, -4399, -6168, 6812, 6894, -6392,
         -4526, 3747, 1798, -1376, -425, 307, 55, -38, -3, 2]
    residue = P.copy()
    F = [0] * 23
    for j in range(22, -1, -1):
        F[j] = residue[22+j]
        for k in range(j+1):
            residue[22-j+2*k] -= F[j]*comb(j, k)
    assert not any(residue) and irreducible(F, 127)
    den, lo, hi = 10**9, 2063288689, 2063288690
    ends = [-31, -30, -29, -28, -25, -22, -18, -15, -8, -5, -1,
            2, 8, 15, 17, 21, 25, 27, 29, 30, 32]
    brackets = [(Q(j-1, 16), Q(j, 16)) for j in ends]
    brackets.append((Q(lo, den), Q(hi, den)))
    for i, (left, right) in enumerate(brackets):
        sign = (-1)**(21-i)
        assert sign*ev(F, left) < 0 < sign*ev(F, right)
        for _ in range(100):
            if sign*ev(G, left) > 0 and sign*ev(G, right) > 0:
                break
            mid = (left+right)/2
            if sign*ev(F, mid) > 0:
                right = mid
            else:
                left = mid
        assert sign*ev(F, left) < 0 < sign*ev(F, right)
        assert sign*ev(G, left) > 0 and sign*ev(G, right) > 0
    S = 2**57
    W = 795499761197667005241578191
    u, v = Q(W, 2**89), Q(W+1, 2**89)
    assert (W >> 32) == 185216721426152392
    assert Q(1285, 1000) < u < v < Q(1286, 1000) and ev(P, u) < 0 < ev(P, v)
    alpha = Q(1, 2*10**12)
    assert 319555 < alpha*u**164
    assert 2+Q(1286, 100000)*v**102 < 2**36
    assert 2*alpha*S+51*(64+64**2) < 2**21
    print("Trace, roots, irreducibility, weight two and shift bounds verified.", flush=True)
    return " ".join(map(str, [den, lo, hi, 1]+F)) + "\n"


def main():
    data = certify()
    flags = [os.environ.get("CXX", "c++"), "-std=c++17", "-O3", "-Wall", "-Wextra"]
    gmp = []
    if "GMP_PREFIX" in os.environ:
        root = Path(os.environ["GMP_PREFIX"])
        gmp.extend(["-isystem", str(root/"include"), "-L"+str(root/"lib")])
    with TemporaryDirectory() as tmp:
        for name in ("prefix", "shift"):
            extra = gmp + ["-lgmpxx", "-lgmp"] if name == "prefix" else [
                "-fsanitize=undefined", "-fno-sanitize-recover=all"]
            exe = str(Path(tmp)/name)
            subprocess.run(flags + [str(HERE/(name+".cpp")), "-o", exe] + extra, check=True)
            subprocess.run([exe], input=data if name == "prefix" else "", text=True, check=True)
    print("Both exhaustive searches passed.")


if __name__ == "__main__":
    main()
