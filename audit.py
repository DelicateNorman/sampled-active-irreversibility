"""Alternative rate and moment checks. Numerical integration is diagnostic."""

from fractions import Fraction as Q

from mpmath import mp

mp.dps = 56


def check(ok):
    if not ok:
        raise ArithmeticError("comparison failed")


def moments():
    # Use sign symmetry. For S=+1, Y=(1+A)/2 has density 2Y and V=4Y-3.
    def moment(k):
        from math import comb

        def anti(y):
            return sum(
                Q(2 * comb(k, j) * 4**j * (-3) ** (k - j), j + 2) * y ** (j + 2)
                for j in range(k + 1)
            )

        return anti(Q(1)) + ((-1) ** k - 1) * anti(Q(3, 4))

    for j in range(11):
        proposed = (
            Q(3, 4 * (j + 1))
            + Q(3 * (3 ** (j + 1) - 1), 8 * (j + 1))
            - Q(3 ** (j + 2) - 1, 8 * (j + 2))
        )
        check(moment(j) == proposed)
    check(1 - moment(1) == Q(5, 24) and moment(2) == 1)
    print("absolute moments 0 through 10 match, leading coefficient", 1 - moment(1))


def filter():
    # Direct stationary quadrature for the log of the sum p_+ + p_-.
    for L in (20, 80):
        r = mp.exp(-L)
        for v in (mp.mpf(0), mp.mpf(1) / L, mp.mpf("0.5"), mp.mpf(1), mp.mpf("2.5")):

            def weight(z, v=v, L=L, r=r):
                return mp.exp(v * (2 * z - L) - r * mp.cosh(2 * z))

            pts = [-L / 2 - 4, -L / 2, -L / 2 + 4, 0, L / 2 - 4, L / 2, L / 2 + 4]
            value = mp.quad(
                lambda z, v=v: weight(z) * mp.tanh(z) * (v - mp.tanh(z) / 2), pts
            ) / mp.quad(weight, pts)
            formula = (
                v + r * mp.besselk(1 - v, r) / mp.besselk(v, r) - r - mp.mpf("0.5")
            )
            check(abs(value - formula) < mp.mpf("1e-42"))
    print("10 stationary log-sum integrals agree to absolute tolerance 1e-42")


def bridge():
    # Average the one-flip exponential over the bridge's pointwise Gaussian.
    for x in (-1, 0, 1):
        direct = mp.quad(
            lambda t, x=x: mp.exp((2 * t - 1) * x + 2 * t * (1 - t) - mp.mpf("0.5")),
            [0, 1],
        )
        sampled = mp.quad(lambda m, x=x: mp.exp(m * x - m * m / 2), [-1, 1]) / 2
        check(abs(direct - sampled) < mp.mpf("1e-48"))
    e = mp.exp
    h = mp.mpf(1) / 8
    gap = (e(-1) * (e(2 - h) - e(h)) - e(1) * (e(h) - e(-h))) / 2
    check(gap > mp.mpf("0.6"))
    print("one-flip integrals match, bridge separation lower bound", mp.nstr(gap, 14))


if __name__ == "__main__":
    moments()
    bridge()
    filter()
