"""Reconstruct the exact risks and the fixed-reference orders in Figure 5."""
import csv
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path
from statistics import mean, stdev

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from methods.hypergraph import beta_variance, centered_coefficients, product_law_risk


def table(name):
    with (ROOT / 'data' / 'figures' / (name + '.csv')).open(newline='') as stream:
        return list(csv.DictReader(stream))


def check_equal(actual, expected):
    if not math.isclose(actual, float(expected), rel_tol=1e-10, abs_tol=1e-18):
        raise ValueError(f'Figure 5 mismatch: {actual} versus {expected}')


def main():
    topology = ROOT / 'data' / 'sociopatterns' / 'hyperedges-contact-high-school.txt'
    incident = defaultdict(list)
    sizes = Counter()
    with topology.open() as stream:
        for line in stream:
            edge = tuple(map(int, line.split(',')))
            sizes[len(edge)] += 1
            if 2 <= len(edge) <= 4:
                for node in edge:
                    incident[node].append(edge)
    counts = {int(row['size']): int(row['edges']) for row in table('hyperedge_counts')}
    if sizes != {**counts, 5: 7} or sum(sizes.values()) != 7818 or len(incident) != 327:
        raise ValueError('Contact topology counts do not match the study')
    coeff = [centered_coefficients(edges, node) for node, edges in incident.items()]
    replicates = defaultdict(list)
    for row in table('network_monte_carlo'):
        replicates[int(row['alpha']), int(row['q'])].append(float(row['risk']))
    risks = {}
    for row in table('network_risks'):
        alpha, q = int(row['alpha']), int(row['q'])
        variance = beta_variance(alpha)
        exact = mean(product_law_risk(c, q, variance=variance) for c in coeff)
        check_equal(variance, row['state_variance'])
        check_equal(exact, row['exact_risk'])
        batch = replicates[alpha, q]
        if len(batch) != 8:
            raise ValueError('Expected eight replicate risks per condition')
        check_equal(mean(batch), row['monte_carlo_risk'])
        check_equal(stdev(batch) / math.sqrt(len(batch)), row['monte_carlo_standard_error'])
        risks[alpha, q] = exact
    reference = risks[1, 1]
    for row in table('network_risks'):
        key = int(row['alpha']), int(row['q'])
        check_equal(risks[key] / reference, row['risk_fixed_reference'])
    checked = 0
    for row in table('network_orders'):
        if row['normalization'] == 'source_reference':
            alpha = int(row['alpha'])
            tolerance = float(row['tolerance_ratio']) * reference
            check_equal(tolerance, row['absolute_epsilon'])
            selected = min(q for q in range(1, 5) if risks[alpha, q] <= tolerance)
            check_equal(selected, row['q_epsilon'])
            checked += 1
    if len(risks) != 28 or checked != 42:
        raise ValueError('Incomplete risk or order grid')
    print(f'Figure 5 verified: {len(risks)} exact risks, {checked} fixed-tolerance orders, C={reference:.12f}')


if __name__ == '__main__':
    main()
