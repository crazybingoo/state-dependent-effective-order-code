"""Independent Monte Carlo check of the product-law risks in Figure 5."""
import argparse
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix

from .hypergraph import centered_coefficients, beta_variance, product_law_risk


def contact_edges():
    path = Path(__file__).resolve().parents[1] / "data" / "sociopatterns"
    with (path / "hyperedges-contact-high-school.txt").open() as stream:
        for line in stream:
            edge = tuple(map(int, line.split(",")))
            if 2 <= len(edge) <= 4:
                yield edge


def compile_terms(edges):
    """Map arbitrary node labels to columns and group identical source sets."""
    incident = defaultdict(list)
    for edge in edges:
        for i in edge:
            incident[i].append(edge)
    nodes = sorted(incident)
    index = {i: j for j, i in enumerate(nodes)}
    coeff = [{tuple(index[s] for s in key): value
              for key, value in centered_coefficients(incident[i], i).items()}
             for i in nodes]
    groups = []
    for degree in (1, 2, 3):
        lookup, rows, cols, data = {}, [], [], []
        for j, terms in enumerate(coeff):
            for sources, value in terms.items():
                if len(sources) == degree:
                    rows.append(j)
                    cols.append(lookup.setdefault(sources, len(lookup)))
                    data.append(value)
        matrix = csr_matrix((data, (rows, cols)), shape=(len(nodes), len(lookup)))
        columns = np.array(list(lookup), dtype=int)
        groups.append((columns.reshape(-1, degree), matrix))
    return coeff, groups


def squared_errors(x, groups):
    """Return network mean squared residual per state and order."""
    centered = x - .5
    result = np.zeros((len(x), 4))
    residual = np.zeros_like(centered)
    for q in (3, 2, 1):
        columns, matrix = groups[q-1]
        products = centered[:, columns[:, 0]].copy()
        for j in range(1, q):
            products *= centered[:, columns[:, j]]
        residual += (matrix @ products.T).T
        result[:, q-1] = np.mean(((1-x)*residual)**2, axis=1)
    return result


def sample(compiled, alpha, rng, size=2048, batches=8):
    coeff, groups = compiled
    variance = beta_variance(alpha)
    if size < 1 or batches < 1:
        raise ValueError("Positive size and batch count required")
    exact = [np.mean([product_law_risk(c, q, variance=variance) for c in coeff])
             for q in range(1, 5)]
    replicates = np.zeros((batches, 4))
    for row in replicates:
        for j in range(0, size, 64):
            x = rng.beta(alpha, alpha, (min(64, size-j), len(coeff)))
            row += squared_errors(x, groups).sum(axis=0) / size
    return np.asarray(exact), replicates


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, default=1)
    args = parser.parse_args()
    compiled = compile_terms(contact_edges())
    rng = np.random.default_rng(args.seed)
    print("alpha order exact mean standard_error")
    for alpha in (1, 2, 4, 8, 16, 32, 64):
        exact, draws = sample(compiled, alpha, rng)
        for j, value in enumerate(exact):
            col = draws[:, j]
            print(alpha, j+1, value, col.mean(), col.std(ddof=1)/np.sqrt(len(col)))
