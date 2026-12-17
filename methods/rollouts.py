"""Autonomous phase networks and first-order propagation for Figures 3 and 4."""
import argparse
from dataclasses import dataclass
from itertools import combinations

import numpy as np
from scipy.integrate import simpson
from scipy.stats import wasserstein_distance

from .dynamics import phase_chord_error

# Row k acts on source phases relative to the motif receiver.
K = np.array([*np.eye(3, dtype=int),
              *(np.eye(3, dtype=int)[i] + sign*np.eye(3, dtype=int)[j]
                for i, j in combinations(range(3), 2) for sign in (-1, 1))])
M = np.array([1., -1., 1.])


def stability(b=-.2, rho=.999):
    """Leading relative eigenvalues for the full and projected fields."""
    def leading(gradient):
        return np.linalg.eigvals(-np.diag([b, 1., 1.]) - gradient).real.max()
    return leading(.7*M + [0, 0, 1.2]), leading(np.array([0, 0, 1.2+.7*rho]))


def integrate(field, initial, seconds, hz=128):
    steps = round(seconds * hz)
    if hz <= 0 or steps < 2 or not np.isclose(steps, seconds*hz):
        raise ValueError("Choose a positive horizon on the integration grid")
    h = 1/hz
    path = np.empty((steps+1, *initial.shape))
    path[0] = initial
    for j in range(steps):
        z = path[j]
        k1 = field(z)
        k2 = field(z + h*k1/2)
        k3 = field(z + h*k2/2)
        k4 = field(z + h*k3)
        path[j+1] = z + h*(k1+2*k2+2*k3+k4)/6
    return path


def average(y):
    return simpson(y, axis=0, dx=1/(len(y)-1))


def origins(n, pairs, radius, rng, tube=None):
    z = rng.normal(size=(pairs, n))
    if tube is not None:
        z = np.asarray(tube) + .05*z
    z -= z.mean(axis=1, keepdims=True)
    z *= radius / np.sqrt(np.mean(z*z, axis=1, keepdims=True))
    return np.stack((z, -z), axis=1).reshape(-1, n)


@dataclass
class Network:
    weights: np.ndarray
    amplitudes: np.ndarray

    def field(self, coefficients=None):
        """Common intrinsic velocity is removed by a rotating frame."""
        i, j = np.nonzero(self.weights)
        links = np.eye(len(self.weights))[i] * self.weights[i, j, None]

        def velocity(z):
            out = np.sin(z[..., j]-z[..., i]) @ links
            for t, a in enumerate(self.amplitudes):
                r = 4*t
                x = z[..., r+1:r+4] - z[..., r:r+1]
                if coefficients is None:
                    out[..., r] += a*np.sin(x @ M)
                else:
                    out[..., r] += np.sin(x @ K.T) @ coefficients[t]
            return out
        return velocity

    def controls(self):
        deletion = np.zeros((len(self.amplitudes), len(K)))
        matched = deletion.copy()
        matched[:, :3] = self.amplitudes[:, None]*M
        return deletion, matched

    def project(self, training, penalty=None):
        """Fit each higher-order term on full-system training trajectories."""
        result, _ = self.controls()
        weights = np.ones(len(training))
        if len(weights) % 2 != 1:
            raise ValueError("Simpson quadrature needs an even number of steps")
        weights[1:-1:2], weights[2:-1:2] = 4, 2
        weights = np.sqrt(weights[:, None]/(weights.sum()*training.shape[1]))
        modes = K[:3] if penalty is None else K
        for j, a in enumerate(self.amplitudes):
            r = 4*j
            x = training[..., r+1:r+4] - training[..., r:r+1]
            X = (weights[..., None]*np.sin(x @ modes.T)).reshape(-1, len(modes))
            y = (weights*a*np.sin(x @ M)).ravel()
            if penalty is not None:
                X = np.vstack([X, np.sqrt(penalty)*modes.T, 1e-6*np.eye(len(modes))])
                y = np.r_[y, np.sqrt(penalty)*a*M, np.zeros(len(modes))]
            result[j, :len(modes)] = np.linalg.lstsq(X, y, rcond=1e-10)[0]
        return result


def network(n, b, seed=4):
    """Larger examples use a newly seeded directed ring and cross links."""
    if n not in (4, 8, 16):
        raise ValueError("Choose 4, 8 or 16 nodes")
    w = np.zeros((n, n))
    a = np.full(n//4, .7)
    for r in range(0, n, 4):
        w[r, r+3] = 1.2
        w[r+1:r+4, r] = [b, 1., 1.]
    if n > 4:
        rng = np.random.default_rng(seed)
        a *= rng.uniform(.9, 1.1, len(a))
        for i in range(n):
            w[i, (i-1) % n] += .025*rng.uniform(.9, 1.1)
            w[i, (i+n//2) % n] += .04*rng.uniform(.9, 1.1)
    return Network(w, a)


def match_risk(x, beta, direction, target, cap=20.):
    """Real roots along a coefficient direction for a specified absolute loss."""
    d = np.sin(x @ K.T)
    error = .7*np.sin(x @ M) - d @ beta
    change = d @ direction
    a, b, c = [average(z).mean() for z in
               (change**2, -2*error*change, error**2)]
    if a <= 0:
        return []
    return [beta + t.real*direction for t in np.roots([a, b, c-target])
            if abs(t.imag) < 1e-10 and np.max(abs(beta + t.real*direction)) <= cap]


def propagate(initial, b, beta, seconds=5, hz=128):
    """Reference trajectory, linear displacement and two variational matrices."""
    if initial.shape[-1] != 4:
        raise ValueError("Propagation uses a single four-node motif")
    y = np.zeros((len(initial), 24))
    y[:, :3] = initial[:, 1:] - initial[:, :1]
    y[:, 6:15] = y[:, 15:] = np.eye(3).ravel()
    rates = np.array([b, 1., 1.])

    def rhs(z):
        x = z[:, :3]
        f = .7*np.sin(x @ M)
        g = np.sin(x @ K.T) @ beta
        common = -np.cos(x)[:, :, None]*np.diag(rates)
        common[:, :, 2] -= 1.2*np.cos(x[:, 2:3])
        jf = common - (.7*np.cos(x @ M)[:, None]*M)[:, None, :]
        jg = common - ((np.cos(x @ K.T)*beta) @ K)[:, None, :]
        out = np.empty_like(z)
        out[:, :3] = -rates*np.sin(x) - (f + 1.2*np.sin(x[:, 2]))[:, None]
        out[:, 3:6] = (f-g)[:, None] + np.einsum("nij,nj->ni", jg, z[:, 3:6])
        for start, jac in ((6, jf), (15, jg)):
            mat = z[:, start:start+9].reshape(-1, 3, 3)
            out[:, start:start+9] = (jac @ mat).reshape(-1, 9)
        return out

    sol = integrate(rhs, y, seconds, hz)
    return (sol[..., :3], sol[..., 3:6],
            sol[..., 6:15].reshape(*sol.shape[:2], 3, 3),
            sol[..., 15:].reshape(*sol.shape[:2], 3, 3))


def endpoints(full, reduced, seconds):
    """Average over origins after computing errors separately per trajectory."""
    n = full.shape[-1]
    i, j = np.triu_indices(n, 1)
    path = average(phase_chord_error(full, reduced)).mean()
    freq = (full[-1]-reduced[-1]) / (2*np.pi*seconds)
    freq = np.sqrt(np.mean(freq**2, axis=-1)).mean()
    plv, moment, distance = [], [], []
    for f, g in zip(full.transpose(1, 0, 2), reduced.transpose(1, 0, 2)):
        mf, mg = [average(np.exp(1j*(z[:, i]-z[:, j]))) for z in (f, g)]
        plv.append(np.sqrt(np.mean((abs(mf)-abs(mg))**2)))
        moment.append(abs(mf-mg).max())
        distance.append(wasserstein_distance(
            *(abs(np.exp(1j*z).mean(axis=1)) for z in (f, g))))
    return dict(path=path, frequency=freq, plv=np.mean(plv),
                pair_moment=np.mean(moment), synchrony_w1=np.mean(distance))


def gains(field, initial, directions, seconds=5, hz=128):
    """Finite perturbation gains sampled every eighth of a second."""
    if hz % 8:
        raise ValueError("Use a multiple of 8 Hz")
    points = np.vstack([initial, initial + directions])
    z = integrate(field, points, seconds, hz)[::hz//8]
    err = phase_chord_error(np.broadcast_to(z[:, :1], z[:, 1:].shape), z[:, 1:])
    if (err[0] <= 0).any():
        raise ValueError("Perturbations must change relative phases")
    return np.sqrt(err/err[0])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--nodes", type=int, choices=[4, 8, 16], default=4)
    parser.add_argument("--b", type=float, default=-.2)
    parser.add_argument("--radius", type=float, default=.3)
    parser.add_argument("--seconds", type=float, default=5)
    parser.add_argument("--train-seconds", type=float, default=5)
    parser.add_argument("--pairs", type=int, default=2)
    args = parser.parse_args()
    rng = np.random.default_rng(8)
    net = network(args.nodes, args.b)
    train, test = [origins(args.nodes, p, args.radius, rng)
                   for p in (args.pairs, 2*args.pairs)]
    fit = net.project(integrate(net.field(), train, args.train_seconds))
    full = integrate(net.field(), test, args.seconds)
    deletion, response = net.controls()
    for name, coef in [("deletion", deletion), ("projection", fit), ("response", response)]:
        reduced = integrate(net.field(coef), test, args.seconds)
        print(name, {k: float(v) for k, v in endpoints(full, reduced, args.seconds).items()})
    if args.nodes == 4:
        _, e, _, _ = propagate(test, args.b, fit[0], args.seconds)
        delta = np.concatenate([np.zeros_like(e[..., :1]), e], axis=-1)
        print("Linear path prediction", average(phase_chord_error(delta, 0*delta)).mean())
