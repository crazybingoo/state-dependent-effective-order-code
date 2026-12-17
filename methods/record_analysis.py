"""In-memory analysis of two prefiltered intervals. The demo synthesizes both."""
import numpy as np

from . import phase_observations as obs
from .observation_solver import select

GAP = 2 * obs.FS
START = GAP + 256
STATES = ("low", "high")


def _split(x):
    a, b = round(.6 * x.shape[1]), round(.8 * x.shape[1])
    return x[:, :max(0, a-GAP)], x[:, a+GAP:max(0, b-GAP)], x[:, b+GAP:]


def _prepare(intervals):
    parts = [[], [], []]
    medians = []
    for x in intervals:
        for part, segment in enumerate(_split(x)):
            if segment.shape[1] <= START + GAP + 8:
                continue
            phase, amp = obs.observe(segment)
            if part == 0:
                medians.append(np.median(amp[GAP:-GAP], axis=0))
            parts[part].append(dict(phase=phase, amp=amp.astype(np.float32)))
    if not medians:
        return [[], [], []]
    threshold = .2 * np.median(medians, axis=0)
    for rows in parts:
        for row in rows:
            ix = np.arange(START, len(row["phase"]) - GAP - 8, 16)
            good = np.ones(len(ix), bool)
            for j in range(9):
                good &= (row["amp"][ix+j] > threshold).all(axis=1)
            row["ix"] = ix[good]
            row["r"] = abs(np.exp(1j * row["phase"][ix[good]]).mean(axis=1))
        rows[:] = [row for row in rows if len(row["ix"])]
        for row in rows:
            n = len(row["ix"])
            row["w"] = np.full(n, 1 / (n * len(rows)))
    return parts


def _tertiles(rows):
    r, w = (np.concatenate([row[key] for row in rows]) for key in ("r", "w"))
    idx = np.argsort(r, kind="stable")
    mass = np.cumsum(w[idx])
    return r[idx[np.searchsorted(mass / mass[-1], [1/3, 2/3])]]


def _features(rows, modes, i, cut):
    def stack(fn):
        return np.concatenate([fn(row, row["ix"]) for row in rows])

    r = stack(lambda z, ix: z["r"])
    return dict(
        raw=stack(lambda z, ix: obs.own_features(z, ix, i)),
        P=stack(lambda z, ix: obs.design(z["phase"][ix], modes)),
        A=stack(lambda z, ix: obs.integral_design(z["phase"], ix, modes, 8)),
        y=stack(lambda z, ix: (z["phase"][ix+8, i]-z["phase"][ix, i])*128),
        w=stack(lambda z, ix: z["w"]), low=r <= cut[0], high=r >= cut[1])


def _expand(raw, mean, scale):
    z = (raw - mean) / scale
    j, k = np.triu_indices(z.shape[1])
    return np.column_stack((z, z[:, j]*z[:, k]))


def _fit(t, v, order):
    w, wv = t["w"], v["w"]
    mean = w @ t["raw"]
    scale = np.sqrt(np.maximum(w @ (t["raw"]**2) - mean**2, 1e-12))
    h, hv = [_expand(d["raw"], mean, scale) for d in (t, v)]
    b, c, *_ = obs.select_fit(h, t["y"], hv, v["y"], w, wv)
    y, yv = t["y"] - h @ b - c, v["y"] - hv @ b - c

    def increment(cols):
        return select(t["A"][:, cols], t["P"][:, cols], y, v["A"][:, cols],
                      yv, w, wv, obs.RIDGES)[:2]

    beta, shift = increment(slice(None))
    pair, offset = increment(order <= 2)
    f = t["P"] @ beta
    variance = float(w @ ((f - w @ f)**2))
    return (mean, scale, b, c, beta, shift, pair, offset), variance


def _project(t, v, state, beta, order, variance):
    """Choose the lowest adequate order using development data only."""
    if t[state].sum() < 2 or not v[state].any():
        return None
    p, pv = [d["P"][d[state]] for d in (t, v)]
    w, wv = [d["w"][d[state]] for d in (t, v)]
    w, wv = w / w.sum(), wv / wv.sum()
    f, fv = p @ beta, pv @ beta
    pool = [(np.zeros_like(beta), w @ f)]
    chosen, ratios = [], []
    for q in range(1, 5):
        if q in (2, 3):
            cols = order <= q
            b, c, *_ = obs.select_fit(p[:, cols], f, pv[:, cols], fv, w, wv)
            padded = np.zeros_like(beta)
            padded[cols] = b
            pool.append((padded, c))
        if q == 4:
            pool = [(beta, 0.)]
        losses = [wv @ ((fv - pv @ b - c)**2) for b, c in pool]
        chosen.append(pool[np.argmin(losses)])
        ratios.append(float(min(losses) / variance))
    q = next(j+1 for j, r in enumerate(ratios) if r <= .05)
    return q, ratios, np.stack([b for b, c in chosen], axis=1), np.array([c for b, c in chosen])


def _draws(rows, seed, repeats):
    """Share draws across both states. Sample occupied blocks before conditioning."""
    rng = np.random.default_rng(seed)
    result = []
    for row in rows:
        _, inv, counts = np.unique((row["ix"]-START)//GAP, return_inverse=True,
                                   return_counts=True)
        n = len(counts)
        draws = np.array([np.bincount(rng.integers(n, size=n), minlength=n)
                          for _ in range(repeats)])
        result.append((inv, draws / (draws @ counts)[:, None]))
    return result


def _resample(draws, mask, values):
    start = 0
    total = 0.
    sums = 0.
    for inv, weights in draws:
        end = start + len(inv)
        local = mask[start:end]
        mass = np.bincount(inv, weights=local.astype(float))
        grouped = np.column_stack([np.bincount(inv, weights=local * col)
                                   for col in values[start:end].T])
        total += weights @ mass
        sums += weights @ grouped
        start = end
    return np.divide(sums, total[:, None], out=np.full_like(sums, np.nan),
                     where=total[:, None] > 0)


def _evaluate(d, order, model, projects, variance, draws):
    mean, scale, b, c, beta, shift, pair, offset = model
    own = _expand(d["raw"], mean, scale) @ b + c
    full = own + shift + d["A"] @ beta
    pairwise = own + offset + d["A"][:, order <= 2] @ pair
    f = d["P"] @ beta
    out, retained = {}, {}
    for state, projection in projects.items():
        mask = d[state]
        if projection is None:
            out[state] = dict(status="insufficient development support")
            continue
        q, ratios, coefficients, constants = projection
        info = dict(selected_q=q, validation_ratios=ratios)
        if not mask.any():
            out[state] = dict(**info, status="no test support")
            continue
        projected = own[:, None] + shift + d["A"] @ coefficients + constants
        loss = (d["y"][:, None] - np.c_[own, full, pairwise, projected])**2
        error = (f[:, None] - d["P"] @ coefficients - constants)**2
        values = np.c_[loss, error]
        w = d["w"][mask]
        mse = (w / w.sum()) @ values[mask]
        decision = obs.task_classification(mse, mse[7:]/variance, q, True)
        boot = _resample(draws, mask, values)
        margin = .1*boot[:, :1] + .9*boot[:, 1:2] - boot[:, 3:7]
        ok = ((boot[:, 0] > boot[:, 1]) & (margin[:, q-1] >= 0)
              & (margin[:, :q-1] < 0).all(axis=1))
        retained[state] = ok & (boot[:, 6+q]/variance <= .05)
        out[state] = dict(**info, status="evaluated", decision=decision,
                          response_mse=mse[:7].tolist(), test_ratios=(mse[7:]/variance).tolist(),
                          bootstrap_task=float(ok.mean()),
                          bootstrap_joint=float(retained[state].mean()))
    if len(retained) == 2:
        different = out["low"]["selected_q"] != out["high"]["selected_q"]
        out["bootstrap_joint_difference"] = float(
            (retained["low"] & retained["high"] & different).mean())
    return out


def analyze_record(preictal, ictal, receivers=None, *, seed=0, repeats=200):
    """Two channels-by-samples arrays at 1024 Hz. No files read or written."""
    intervals = tuple(np.asarray(x, dtype=float) for x in (preictal, ictal))
    if any(x.ndim != 2 or not np.isfinite(x).all() for x in intervals):
        raise ValueError("Expected two finite matrices")
    n = intervals[0].shape[0]
    if n < 4 or intervals[1].shape[0] != n or repeats < 1:
        raise ValueError("Need matching channels (at least four) and positive repeats")
    train, val, test = _prepare(intervals)
    if not train or not val or sum(len(z["ix"]) for z in train) < 2:
        return dict(status="insufficient development support")
    cut = _tertiles(train)
    if cut[0] >= cut[1]:
        return dict(status="degenerate synchrony thresholds")
    draws = _draws(test, seed, repeats)
    summaries = {}
    for i in (range(n) if receivers is None else receivers):
        if not 0 <= i < n:
            raise ValueError("Receiver outside channel range")
        modes, order = obs.frequencies(n, i)
        t, v = [_features(rows, modes, i, cut) for rows in (train, val)]
        model, variance = _fit(t, v, order)
        if not np.isfinite(variance) or variance <= 1e-12:
            summaries[i] = dict(status="unresolved training variance")
            continue
        projects = {s: _project(t, v, s, model[4], order, variance) for s in STATES}
        del t, v
        if not test:
            summaries[i] = dict(status="no test support")
            for state, project in projects.items():
                if project is not None:
                    summaries[i][state] = dict(status="no test support",
                                               selected_q=project[0],
                                               validation_ratios=project[1])
            continue
        summaries[i] = _evaluate(_features(test, modes, i, cut), order, model,
                                 projects, variance, draws)
    return dict(status="complete", receivers=summaries)


def synthetic_intervals(seed=7, seconds=48):
    """Independent artificial oscillators with slow frequency modulation."""
    rng = np.random.default_rng(seed)
    time = np.arange(seconds * obs.FS) / obs.FS
    rates = np.array([39., 41., 44., 48.])[:, None]
    for _ in range(2):
        offsets = rng.uniform(-np.pi, np.pi, (4, 1))
        phase = 2*np.pi*rates*time + np.sin(5*time + offsets) + offsets
        yield np.sin(phase) + .02*rng.normal(size=phase.shape)


if __name__ == "__main__":
    result = analyze_record(*synthetic_intervals(), receivers=[0])
    print("Synthetic demonstration:", result["status"])
    for name in STATES:
        row = result["receivers"][0][name]
        print(name, row["status"], "candidate order", row.get("selected_q"))
