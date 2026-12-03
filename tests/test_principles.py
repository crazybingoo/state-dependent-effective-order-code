import unittest
import numpy as np
from methods.projection import *
from methods.hypergraph import *
from methods.dynamics import *
from methods.estimation import *


class Principles(unittest.TestCase):
    def test_bridge_kernel_and_closed_form_risk(self):
        from methods.poisson_bridge_kernel import kernel, risks
        positions = [-2, 0, 2]
        expected = [[bridge_residual(s, t, [-1, 3], .7) for t in positions] for s in positions]
        np.testing.assert_allclose(kernel(positions, [-1, 3], .7), expected, atol=1e-14)
        K = np.array([[1, 0, 0], [1, 1, 1]])
        result = risks(np.array([0., 1.2, .7, 0., 0.]), K, [1, 1, -1], .5, 0)
        np.testing.assert_allclose(result[1:], [.245 * .75, .245 * .75 / 1.25, 0])

    def test_observation_components_with_synthetic_inputs(self):
        from methods import observation_solver as solver
        from methods import phase_observations as phase
        rng = np.random.default_rng(17)
        k, orders = phase.frequencies(4, 0)
        x = rng.normal(size=(32, 4))
        ix = np.arange(16)
        expected = (phase.design(x[ix], k) + phase.design(x[ix + 1], k)) / 2
        np.testing.assert_allclose(phase.integral_design(x, ix, k, 1), expected)
        self.assertEqual(len(orders), expected.shape[1])
        for n, d, branch in [(12, 3, 'primal'), (5, 8, 'dual')]:
            a = rng.normal(size=(n, d))
            p = rng.normal(size=(n, d))
            y = rng.normal(size=n)
            w = np.full(n, 1 / n)
            b, intercept, _, fitted_branch = solver.solve(a, p, y, w, [.1])
            self.assertEqual(fitted_branch, branch)
            np.testing.assert_allclose(intercept, -b @ p.mean(axis=0), atol=1e-12)
        result = phase.task_classification([2, 1, 1.8, 1.5, 1.05, 1, 1], [.2, .04, .01, 0], 2, True)
        self.assertEqual(result['label'], 'task_supports_selected')
        self.assertTrue(result['selected_compression_pass'])

    def test_exact_risks(self):
        c=sine_coefficients([(1.2,(1,0,0),0),(.7,(1,1,1),-.2)])
        for rho in (0,.2,.85,.95,.995):
            self.assertAlmostEqual(project_fourier(c,(1,1,-1),rho,2)[1],.245*(1-rho*rho),places=11)
            self.assertAlmostEqual(project_fourier(c,(1,1,-1),rho,3)[1],.245*(1-rho*rho)/(1+rho*rho),places=11)
        c=sine_coefficients([(1.2,(1,0,0),0),(.7,(2,1,-3),-.2)])
        self.assertAlmostEqual(project_fourier(c,(3,2,-6),.95,3)[1],.245)

    def test_phase_cross_terms_and_quadrature(self):
        # Independent uniform-grid integration checks complex phase and interference.
        u=np.arange(128)*2*np.pi/128
        X=np.stack(np.meshgrid(u,u,indexing='ij'),axis=-1).reshape(-1,2)
        c=sine_coefficients([(.8,(1,1),.3),(.4,(2,2),-.7),(.3,(1,0),.1)])
        a,risk=project_fourier(c,(1,1),.6,2,phi=.4)
        residual=evaluate(c,X)-evaluate(a,X)
        numerical=np.mean(np.abs(residual)**2*poisson_density(X,(1,1),.6,.4))
        self.assertAlmostEqual(numerical,risk,places=10)
        for k in a:
            self.assertLess(abs(np.mean(np.exp(-1j*(X@k))*residual*poisson_density(X,(1,1),.6,.4))),1e-10)

    def test_anchor_edge_cases(self):
        self.assertEqual(anchors((0,2,3),(0,1,1),2),{(0,0,1),(0,-1,0)})
        self.assertEqual(anchors((1,2,3),(0,1,1),1),set())
        self.assertEqual(anchors((0,0,0),(1,0,0),2),{(0,0,0)})
        self.assertAlmostEqual(bridge_residual(1,3,[2],.7),0)

    def test_product_projection(self):
        edges=[(0,1),(0,1,2),(0,1,3)]
        c=centered_coefficients(edges,0)
        self.assertEqual(c[(1,)],3)
        # Tensor Gauss-Legendre quadrature integrates this polynomial exactly.
        from itertools import product
        z,w=np.polynomial.legendre.leggauss(4);z=(z+1)/2;w=w/2
        indexes=list(product(range(4),repeat=4));X=np.array([[z[j] for j in row] for row in indexes]);W=np.array([np.prod([w[j] for j in row]) for row in indexes])
        for q in (1,2,3):
            residual=evaluate_projection(c,X,0,4)-evaluate_projection(c,X,0,q)
            self.assertAlmostEqual(W@(residual**2),product_law_risk(c,q),places=12)

    def test_feedback_sign_and_bound(self):
        times=np.linspace(0,3,31)
        expected=-.1*(1-np.exp(-times))
        response=variational_error(lambda t:np.array([[-1.]]),lambda t:np.array([.1]),times,1)[:,0]
        np.testing.assert_allclose(response,expected,atol=2e-10)
        self.assertAlmostEqual(linear_error([[-1]],[.1],3)[0],expected[-1])
        np.testing.assert_allclose(regional_error_bound(times,1,.1),-expected,atol=1e-14)
        self.assertAlmostEqual(metric_contraction_rate([[-1]],[[2]]),1)
        self.assertEqual(phase_chord_error(np.array([0,1,2]),np.array([3,4,5])),0)

    def test_weighted_projection(self):
        X=np.arange(20).reshape(10,2)/10; y=1+X@np.array([2.,-1.])
        intercept,coef,loss=weighted_projection(X,y,np.arange(1,11))
        np.testing.assert_allclose(intercept+X@coef,y,atol=1e-12)
        self.assertLess(loss,1e-24)
        lo,hi=empirical_bernstein(np.repeat(.2,100),1,.05)
        self.assertLessEqual(lo,.2);self.assertGreaterEqual(hi,.2)

    def test_cubic_bounds(self):
        from scipy.integrate import quad
        for t in (.01,1,5):
            p,r=cubic_decay_bounds(t,.7,.2)
            self.assertAlmostEqual(p,quad(lambda s:.2*np.exp(-.7*(t-s))*np.exp(-2.1*s),0,t)[0])
            self.assertAlmostEqual(r,quad(lambda s:.04*np.exp(-4.2*s),0,t)[0]/t)
        p,r=cubic_decay_bounds(0,.7,.2)
        self.assertEqual(p,0);self.assertAlmostEqual(r,.04)


if __name__=='__main__':unittest.main()
