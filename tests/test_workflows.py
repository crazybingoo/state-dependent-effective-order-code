"""Analytical checks and signal tests using artificial oscillators only."""
import csv
import unittest
from pathlib import Path

import numpy as np

from methods import benchmark as bench, contact_sampling as contact, rollouts as sim
from methods import record_analysis as record
from methods.hypergraph import evaluate_projection

ROOT = Path(__file__).resolve().parents[1]


class SyntheticBenchmark(unittest.TestCase):
    def test_grid(self):
        self.assertEqual(len(set(bench.grid())), 120)
        self.assertEqual(1 + 2*len(bench.dictionary()), 379)
        self.assertEqual(bench.choose(bench.target("four", 0)), 4)
        self.assertEqual(bench.choose(bench.target("four", .95)), 2)

    def test_analytic_curves(self):
        with (ROOT / "data/figures/analytical_risks.csv").open(newline="") as stream:
            for row in csv.DictReader(stream):
                rho = float(row["rho"])
                if row["type"] == "Mismatched":
                    expected = .7**2/2
                elif rho == 1:
                    expected = 0.  # limiting value for both matching curves
                else:
                    expected = bench.target("four", rho)[int(row["type"][-1])-1]
                self.assertAlmostEqual(expected, float(row["risk"]), places=11)

    def test_phase_windows(self):
        clean, _ = bench.generate("four", .6, 9700, n=12)
        x = clean[:, :, 1:] - clean[:, :, :1]
        _, _, modes, a, phi = bench.parameters("four")
        beta = np.r_[a*np.cos(phi), a*np.sin(phi)]
        rate = (clean[:, -1, 0] - clean[:, 0, 0])/.016
        np.testing.assert_allclose(bench.boole(x, modes) @ beta, rate, atol=1e-8)

    def test_contact_residuals(self):
        c, groups = contact.compile_terms([(1, 2), (1, 3, 4), (1, 2, 3, 4)])
        x = np.random.default_rng(32).uniform(size=(50, 4))
        direct = np.empty((len(x), 4))
        for q in range(1, 5):
            direct[:, q-1] = np.mean([
                (evaluate_projection(a, x, i, 4)-evaluate_projection(a, x, i, q))**2
                for i, a in enumerate(c)], axis=0)
        np.testing.assert_allclose(contact.squared_errors(x, groups), direct, atol=1e-14)


class Feedback(unittest.TestCase):
    def test_stability(self):
        np.testing.assert_allclose(sim.stability(), [-.1, .2], atol=1e-12)

    def test_propagation(self):
        net = sim.network(4, -.2)
        u = sim.origins(4, 2, .3, np.random.default_rng(6))
        _, matched = net.controls()
        z = sim.integrate(net.field(), u, .5)
        x, e, jf, jg = sim.propagate(u, -.2, matched[0], .5)
        np.testing.assert_allclose(x, z[..., 1:]-z[..., :1], atol=1e-12)
        np.testing.assert_array_equal(e[0], 0.)
        perturb = np.array([0., 1., 0., 0.])*1e-6
        perturbed = sim.integrate(net.field(), u + perturb, .5)
        dz = (perturbed - z)/1e-6
        np.testing.assert_allclose(dz[..., 1:]-dz[..., :1], jf[..., 0], atol=1e-6)
        np.testing.assert_allclose(jf[0], jg[0])
        np.testing.assert_allclose(net.field()(u)[:, 0]-net.field(matched)(u)[:, 0],
                                   e[1, :, 0]*128, atol=.01)

    def test_response_matching(self):
        for n in (4, 8, 16):
            net = sim.network(n, .2)
            _, matched = net.controls()
            u = np.eye(n)*1e-5
            np.testing.assert_allclose(net.field()(u), net.field(matched)(u), atol=1e-14)
            gains = sim.gains(net.field(), np.zeros(n), u, seconds=.25)
            np.testing.assert_allclose(gains[0], 1.)


class SignalWorkflow(unittest.TestCase):
    def test_synthetic_selection_is_independent_of_test_values(self):
        inputs = list(record.synthetic_intervals())
        before = record.analyze_record(*inputs, receivers=[0], repeats=12)
        self.assertEqual(before["status"], "complete")
        for x in inputs:
            x[:, round(.8*x.shape[1])+record.GAP:] = 0.
        after = record.analyze_record(*inputs, receivers=[0], repeats=12)
        self.assertEqual(after["receivers"][0]["status"], "no test support")
        for name in record.STATES:
            row = before["receivers"][0][name]
            self.assertEqual(row["status"], "evaluated")
            self.assertAlmostEqual(row["response_mse"][1], row["response_mse"][6])
            self.assertAlmostEqual(row["test_ratios"][3], 0.)
            self.assertTrue(0 <= row["bootstrap_joint"] <= 1)
            self.assertEqual(row["selected_q"], bench.choose(row["validation_ratios"]))
            self.assertEqual(row["selected_q"], after["receivers"][0][name]["selected_q"])
            np.testing.assert_allclose(row["validation_ratios"],
                                       after["receivers"][0][name]["validation_ratios"])

    def test_block_weights(self):
        rows = [{"ix": record.START + np.array([0, 16, 2048])},
                {"ix": record.START + np.array([0, 4096])}]
        a = record._draws(rows, 1, 200)
        b = record._draws(rows, 1, 200)
        for (_, weights), (_, other) in zip(a, b):
            np.testing.assert_array_equal(weights, other)
        values = np.array([[2.], [2.], [2.], [4.], [4.]])
        result = record._resample(a, np.ones(5, bool), values)
        np.testing.assert_allclose(result, 3.)

    def test_invalid_and_insufficient_input(self):
        x = np.zeros((4, 100))
        self.assertEqual(record.analyze_record(x, x)["status"],
                         "insufficient development support")
        with self.assertRaises(ValueError):
            record.analyze_record(x, x[:3])


if __name__ == "__main__":
    unittest.main()
