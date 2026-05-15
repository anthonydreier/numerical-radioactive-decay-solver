import unittest

from chaincalcs.chains import FINAL_CASES
from chaincalcs.solvers import analytic_chain, be_simulate, compute_abs_errors, rkf45_simulate


class SolverSmokeTests(unittest.TestCase):
    def test_shapes_match_checkpoints(self):
        case = FINAL_CASES["po218_chain"]
        be_out, _ = be_simulate(
            checkpoints=case.checkpoints,
            lam=case.lam,
            y0=case.y0,
            h_max=case.be_h_max,
            h_small=case.be_h_small,
            t_small_end=case.be_t_small_end,
        )
        rk_out, _ = rkf45_simulate(
            checkpoints=case.checkpoints,
            lam=case.lam,
            y0=case.y0,
            rtol=case.rtol,
            atol=case.atol,
        )

        self.assertEqual(len(be_out), len(case.checkpoints))
        self.assertEqual(len(rk_out), len(case.checkpoints))

    def test_nonnegative_states(self):
        case = FINAL_CASES["th230_chain"]
        be_out, _ = be_simulate(
            checkpoints=case.checkpoints,
            lam=case.lam,
            y0=case.y0,
            h_max=case.be_h_max,
            h_small=case.be_h_small,
            t_small_end=case.be_t_small_end,
        )
        rk_out, _ = rkf45_simulate(
            checkpoints=case.checkpoints,
            lam=case.lam,
            y0=case.y0,
            rtol=case.rtol,
            atol=case.atol,
        )

        for _, state in be_out + rk_out:
            for value in state:
                self.assertGreaterEqual(value, 0.0)

    def test_error_helper(self):
        case = FINAL_CASES["cs137_chain"]
        be_out, _ = be_simulate(
            checkpoints=case.checkpoints,
            lam=case.lam,
            y0=case.y0,
            h_max=case.be_h_max,
            h_small=case.be_h_small,
            t_small_end=case.be_t_small_end,
        )
        be_vals = [state for _, state in be_out]
        truth = analytic_chain(case.checkpoints, case.lam, case.y0)
        errs = compute_abs_errors(be_vals, truth)

        self.assertEqual(errs.shape, truth.shape)
        self.assertTrue((errs >= 0.0).all())


if __name__ == "__main__":
    unittest.main()
