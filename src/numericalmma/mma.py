"""One MMA update step, as specified in docs/SPEC.md."""
import numpy as np

from . import subproblem


class MMA:
    def __init__(self, n, m, move, s_init=0.5, s_incr=1.2, s_decr=0.7):
        self.n, self.m, self.move = n, m, move
        self.s_init, self.s_incr, self.s_decr = s_init, s_incr, s_decr
        self.reset()
        self.L = self.U = None
        self.last_info = None

    def reset(self):
        self.k = 0
        self.history = []  # input designs, newest first, at most two

    def update(self, x, xmin, xmax, df0, fval, dfdx, a0, a, c, d):
        """Replace x in place with the new design; return max |x_new - x|."""
        xmin, xmax = np.asarray(xmin, float), np.asarray(xmax, float)
        df0, fval, dfdx = np.asarray(df0, float), np.asarray(fval, float), np.asarray(dfdx, float)
        a, c, d = (np.asarray(v, float) for v in (a, c, d))
        self.k += 1
        rng = np.maximum(xmax - xmin, 1e-9)

        if self.k <= 2 or len(self.history) < 2:
            L = x - self.s_init * rng
            U = x + self.s_init * rng
        else:
            x1, x2 = self.history
            sign = (x - x1) * (x1 - x2)
            g = np.where(sign > 0, self.s_incr, np.where(sign < 0, self.s_decr, 1.0))
            L = np.clip(x - g * (x1 - self.L), x - 10 * rng, x - 0.01 * rng)
            U = np.clip(x + g * (self.U - x1), x + 0.01 * rng, x + 10 * rng)
        self.history = [x.copy()] + self.history[:1]
        self.L, self.U = L, U

        r = np.maximum(xmax - xmin, 1e-5)
        alpha = np.maximum.reduce([L + 0.1 * (x - L), x - self.move * r, xmin])
        beta = np.minimum.reduce([U - 0.1 * (U - x), x + self.move * r, xmax])

        def coeffs(grad):
            gp, gm = np.maximum(grad, 0), np.maximum(-grad, 0)
            rho = 0.001 * (gp + gm) + 1e-5 / r
            return (gp + rho) * (U - x) ** 2, (gm + rho) * (x - L) ** 2

        p0, q0 = coeffs(df0)
        P, Q = coeffs(dfdx.reshape(self.m, self.n))
        b = P @ (1 / (U - x)) + Q @ (1 / (x - L)) - fval
        self.last_sub = (p0, q0, P, Q, b, L, U, alpha, beta, float(a0), a, c, d)
        t, y, z, lam, info = subproblem.solve(*self.last_sub)
        self.last_solution, self.last_info = (t, y, z, lam), info
        change = float(np.max(np.abs(t - x)))
        x[:] = t
        return change
