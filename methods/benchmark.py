"""Reference implementation of the synthetic phase benchmark (Figure 2)."""
from itertools import product
from math import gcd
import argparse
import numpy as np

from .poisson_bridge_kernel import risks

EXTRAS = {
    "pair": [((7, 0, 0), .8, .2)],
    "triad": [((1, 1, 0), .8, .3)],
    "four": [((1, 1, 1), .7, -.2)],
    "weak_four": [((1, 1, 1), .2, -.2)],
    "cancelled": [((1, 1, 1), .7, 0.), ((0, 0, 2), -.7, 0.)],
    "arithmetic_four": [((2, 1, -3), .7, -.2)],
}
RHOS = (0., .6, .85, .95)


def parameters(case):
    if case == "arithmetic_four":
        u, m = [[2, 0, 1], [0, 3, -1], [1, 1, 0]], [3, 2, -6]
    else:
        u, m = [[1, 0, 0], [0, 1, 0], [1, 1, -1]], [1, 1, -1]
    k, a, phi = zip(*([((1, 0, 0), 1.2, 0.)] + EXTRAS[case]))
    return np.array(u), np.array(m), np.array(k), np.array(a), np.array(phi)


def target(case, rho):
    _, m, k, a, phi = parameters(case)
    beta = np.r_[0., a*np.cos(phi), a*np.sin(phi)]
    return risks(beta, k, m, rho, 0.)


def _integrate(theta, v, axis, m, omega, kappa, k, a, phi, n):
    # RK4 in the laboratory frame. Retain only the five quadrature points.
    out = np.empty((n, 5, 4))
    h = .001
    for step in range(64*(n-1)+17):
        offset = step % 64
        if offset <= 16 and offset % 4 == 0:
            out[step//64, offset//4] = theta
        if step == 64*(n-1)+16:
            break
        delta = np.zeros(4)
        slope = np.zeros(4)
        for scale, weight in ((0., 1.), (.5, 2.), (.5, 2.), (1., 1.)):
            z = theta + h*scale*slope
            x = z[1:] - z[0]
            speed = omega - kappa*np.cos(m @ x)
            slope[0] = a @ np.sin(k @ x + phi)
            slope[1:] = slope[0] + v + axis*speed
            delta += weight*slope
        theta = theta + (h/6)*delta
    return out


try:
    from numba import njit
except ImportError:
    integrate = _integrate
else:
    integrate = njit(_integrate)


def generate(case, rho, seed, n=8192):
    if not 0 <= rho < 1 or n < 1:
        raise ValueError("Invalid concentration or length")
    u, m, k, a, phi = parameters(case)
    rng = np.random.default_rng(seed)
    theta = np.r_[0., u @ rng.uniform(-np.pi, np.pi, 3)]
    nu = .7*np.sqrt(3.) / (1-rho*rho)
    clean = integrate(theta, u[:, :2] @ np.sqrt([2., 7.]), u[:, 2].astype(float),
                      m.astype(float), nu*(1+rho*rho), 2*nu*rho, k.astype(float),
                      a, phi, n)
    return clean, rng.normal(size=clean.shape)


def canonical(k):
    first = next((v for v in k if v), 0)
    return tuple(-v for v in k) if first < 0 else tuple(k)


def dictionary():
    modes = {canonical(k) for k in product(range(-3, 4), repeat=3) if any(k)}
    modes.update(tuple(h * axis) for h in range(4, 10) for axis in np.eye(3, dtype=int))
    return np.array(sorted(modes))


def closure(k, m):
    extra = set()
    for row in k:
        for value, step in zip(row, m):
            if step and value % step == 0:
                anchor = canonical(row - (value//step)*m)
                if any(anchor):
                    extra.add(anchor)
    extra.difference_update(map(tuple, k))
    return np.concatenate([k, np.array(sorted(extra), dtype=int).reshape(-1, 3)])


def estimate_law(x):
    modes = np.array([(i, j, l) for i in range(1, 7)
                      for j, l in product(range(-6, 7), repeat=2)
                      if j and l and gcd(i, j, l) == 1])
    moments = np.concatenate([np.exp(1j*(x @ block.T)).mean(axis=0)
                              for block in np.array_split(modes, 16)])
    j = np.argmax(abs(moments))
    r = abs(moments[j])
    return modes[j], min(.995, r) if r >= .12 else 0., np.angle(moments[j])


def boole(x, modes):
    matrix = np.zeros((len(x), 2*len(modes)))
    for j, weight in enumerate([7, 32, 12, 32, 7]):
        z = x[:, j] @ modes.T
        matrix += (weight/90)*np.c_[np.sin(z), np.cos(z)]
    return matrix


def choose(losses):
    return next((q for q, r in enumerate(losses, 1) if r <= .05), None)


def compare(obs, sigma, iterations=1000):
    """Use sklearn ARD as a portable alternative to the original Julia solver."""
    from sklearn.linear_model import ARDRegression
    split = int(.8*len(obs))
    test = slice(split+8, None)
    if split+8 >= len(obs):
        raise ValueError("Need observations after the holdout gap")
    x = obs[:, :, 1:] - obs[:, :, :1]
    y = (obs[:, -1, 0]-obs[:, 0, 0]) / .016
    m, rho, phi = estimate_law(x[:split, 2])
    base = dictionary()
    k = closure(base, m)
    design = boole(x, k)
    order = 1 + np.count_nonzero(k, axis=1)
    order = np.tile(order, 2)
    original = np.tile(np.arange(len(k)) < len(base), 2)
    noise = sigma**2 / (8*.004**2)

    def fit(cols):
        a = design[:, cols]
        reg = ARDRegression(max_iter=iterations).fit(a[:split], y[:split])
        mse = np.mean((y[test] - reg.predict(a[test]))**2) - noise
        return np.r_[reg.intercept_, reg.coef_], mse

    beta, full = fit(original)
    projection = risks(beta, base, m, rho, phi)
    energy = [.5*np.sum(beta[1:][order[original] > q]**2) for q in range(1, 5)]
    losses = {"projection": projection, "support_energy": energy}
    constant = np.mean((y[test]-y[:split].mean())**2) - noise
    for name, mask in [("base", original), ("closure", np.ones_like(original))]:
        middle = [fit(mask & (order <= q))[1] for q in (2, 3)]
        losses[name] = [constant, *middle, full]
    return {name: choose(values) for name, values in losses.items()}


def grid():
    for ci, case in enumerate(EXTRAS):
        for ri, rho in enumerate(RHOS):
            seed = 10100 + 100*ci + 10*ri
            for s in (9700, 9701, 9702, seed, seed+1):
                yield case, rho, s


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--grid", action="store_true", help="Run all 720 fits and comparisons")
    args = parser.parse_args()
    for case, rho, seed in (grid() if args.grid else [("four", .95, 9700)]):
        clean, noise = generate(case, rho, seed, 8192 if args.grid else 2048)
        for n in ((2048, 8192) if args.grid else (2048,)):
            for sigma in ((0., .0001, .001) if args.grid else (0.,)):
                result = compare(clean[:n]+sigma*noise[:n], sigma)
                print(case, rho, seed, n, sigma, "target", choose(target(case, rho)),
                      result, flush=True)
