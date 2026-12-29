"""Certify frozen comparison integrals, not the unknown sampling coefficient."""

import json
from pathlib import Path

from flint import arb, ctx

ctx.prec = 160


def require(ok):
    if not ok:
        raise ValueError("uncertified enclosure")


def averaged(L, rate):
    n = 2**15
    h = arb(10) / L / n
    require(h * n <= arb("0.5"))

    def correction(v):
        return rate * rate.bessel_k(1 - v) / rate.bessel_k(v)

    a = correction(arb(0))
    b = correction(h * n)
    s = sum(correction(h * j) for j in range(1, n))
    return arb(3) / 4 * h * (s + b), arb(3) / 4 * h * (s + a) + b


def enclosure(L):
    lo, hi = averaged(L, arb(-L).exp())
    lo2, hi2 = averaged(L, arb(-L + 0.5).exp())
    return L**3 * (lo2 - hi), L**3 * (hi2 - lo)


def check(pair, lo, hi):
    require(type(pair) is list and len(pair) == 2)
    a, b = pair
    require(type(a) is int and type(b) is int)
    require(0 < a < 1000 * lo < 1000 * hi < b < 1000)
    require(b - a <= 40)


def main():
    cert = json.loads(Path(__file__).with_name("bounds.json").read_text())
    require(set(cert) == {"20", "40", "80"})
    rejected = 0
    for key, pair in cert.items():
        lo, hi = enclosure(int(key))
        check(pair, lo, hi)
        print("L", key, "frozen comparison in", pair, "/ 1000")
        a, b = pair
        for wrong in [[b, a], [b, b + 1], [a - 1, a], [float(a), b], [0, 1000]]:
            try:
                check(wrong, lo, hi)
            except ValueError:
                rejected += 1
            else:
                raise RuntimeError("negative control accepted")
    print("rejected", rejected)


if __name__ == "__main__":
    main()
