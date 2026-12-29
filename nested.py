"""Nonrigorous finite-volume diagnostic for Section 11, H=2h."""
import numpy as np
from scipy.special import ndtr, roots_hermitenorm
from scipy.linalg import solve
from math import pi, sqrt


def normal(n, h):
    x, w = roots_hermitenorm(n)
    return x*sqrt(h), w/sqrt(2*pi)


def B(h, x):
    # Complete the square in the integral over the average sign.
    t = abs(x)/sqrt(h)
    s = sqrt(h)
    return sqrt(pi*h/2)*np.exp((h+t*t)/2)*(ndtr(s-t)-ndtr(-s-t))


def measure(h, step, stop):
    y = np.arange(-6., stop, step)
    cuts = (y[1:]+y[:-1])/2
    # P(Phi_X(y) <= cut): bisection in the Gaussian increment.
    target = np.exp(cuts)[None, :]
    state = np.exp(y)[:, None]
    a = np.full((len(y), len(cuts)), -13*sqrt(h))
    b = -a
    for _ in range(46):
        x = (a+b)/2
        test = state*np.exp(-2*x)+B(h,x)*np.exp(-x) > target
        a, b = np.where(test, x, a), np.where(test, b, x)
    cdf = ndtr(-x/sqrt(h))
    P = np.diff(cdf, axis=1, prepend=0., append=1.)
    if P.min() < -1e-11:
        raise ArithmeticError("grid kernel")
    K = np.eye(len(y))-P.T
    x, w = normal(60,h)
    d = np.log1p(np.exp(x-y[:,None])*B(h,x)) @ w
    K[-1] = d
    mass = solve(K,np.eye(1,len(y),len(y)-1).ravel())
    if mass.min() < -1e-8 or max(abs(mass@P-mass)) > 1e-8:
        raise ArithmeticError("stationarity")
    return y,mass


def difference(h, step, stop, n):
    y, p = measure(h, step, stop)
    z, q = measure(2*h, step, stop)
    x, w = normal(n,h)
    answer = 0.
    for a, u in zip(x,w):
        for b, v in zip(x,w):
            noflip = np.exp(z+a+b)[None,:]+np.exp(y-a-b)[:,None]
            fine = np.exp(-b)*B(h,a)+np.exp(a)*B(h,b)
            coarse = B(2*h,a+b)
            gap = np.log1p((coarse-fine)/(noflip+fine))
            answer += u*v*(p@gap@q)
    return pi*pi*h*answer/4


if __name__ == "__main__":
    for h in [.5, 1., 1.5]:
        rows = [difference(h,*grid) for grid in [(.2,21.,18),(.1,27.,28)]]
        print("h",h,"C(2h)-C(h) diagnostics",*(f"{x:.7f}" for x in rows))
        if not (0 < min(rows) and max(rows)<pi*pi*h/8 and abs(rows[0]-rows[1]) < .002):
            raise ArithmeticError("check grids")
