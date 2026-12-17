"""Convex separable MMA subproblem, solved through its dual.

For multipliers lam >= 0 the Lagrangian separates: each t_j minimises
P_j/(U_j - t) + Q_j/(t - L_j) on [alpha_j, beta_j] (closed form, clamped),
each y_i minimises (c_i - lam_i) y + d_i y^2/2 on y >= 0. The z term a0 z - (a.lam) z
is linear in z >= 0, so the dual is bounded only where a.lam <= a0, and z is the
multiplier of that constraint. The resulting concave dual

    max W(lam)  s.t.  lam >= 0,  a.lam <= a0

is solved with a primal-dual interior point Newton method in (lam, nu, z, s):
    G(lam) + nu - z a = 0,  a.lam + s = a0,  lam*nu = mu,  z*s = mu,
where G = grad W and nu, s are slacks. nu_i is the slack of primal constraint i.
"""
import numpy as np


def _inner(lam, p0, q0, P, Q, L, U, alpha, beta, c, d):
    """Minimiser (t, y) of the Lagrangian for fixed lam, plus pieces for G and H."""
    Pt = p0 + lam @ P
    Qt = q0 + lam @ Q
    sp, sq = np.sqrt(Pt), np.sqrt(Qt)
    t = np.clip((sp * L + sq * U) / (sp + sq), alpha, beta)
    y = np.maximum(0.0, (lam - c) / d)
    return t, y, Pt, Qt


def solve(p0, q0, P, Q, b, L, U, alpha, beta, a0, a, c, d, tol=1e-14, max_iter=300):
    """Solve the subproblem; return (t, y, z, lam, info)."""
    m = len(b)
    lam = np.ones(m)
    nu = np.ones(m)
    z, s = 1.0, 1.0

    def residuals(lam, nu, z, s, mu):
        t, y, Pt, Qt = _inner(lam, p0, q0, P, Q, L, U, alpha, beta, c, d)
        g = P @ (1.0 / (U - t)) + Q @ (1.0 / (t - L))
        G = g - y - b
        r = np.concatenate([G + nu - z * a, [a @ lam + s - a0], lam * nu - mu, [z * s - mu]])
        return r, (t, y, Pt, Qt)

    for it in range(max_iter):
        r0, _ = residuals(lam, nu, z, s, 0.0)
        if np.max(np.abs(r0)) < tol:
            break
        mu = 0.1 * (lam @ nu + z * s) / (m + 1)  # aim at a tenth of the current complementarity
        r, (t, y, Pt, Qt) = residuals(lam, nu, z, s, mu)
        # Hessian of the dual: -J D^-1 J^T over free t_j, -1/d_i where y_i > 0.
        free = (t > alpha) & (t < beta)
        um, tl = U - t, t - L
        J = (P / um**2 - Q / tl**2)[:, free]
        D = (2 * Pt / um**3 + 2 * Qt / tl**3)[free]
        H = -(J / D) @ J.T - np.diag((y > 0) / d)
        # reduced Newton system after eliminating dnu and ds
        r1, r2 = r[:m], r[m]
        r3, r4 = r[m + 1 : 2 * m + 1], r[2 * m + 1]
        K = np.zeros((m + 1, m + 1))
        K[:m, :m] = H - np.diag(nu / lam)
        K[:m, m] = -a
        K[m, :m] = a
        K[m, m] = -s / z
        rhs = np.concatenate([-r1 + r3 / lam, [-r2 + r4 / z]])
        sol = np.linalg.solve(K, rhs)
        dlam, dz = sol[:m], sol[m]
        dnu = (-r3 - nu * dlam) / lam
        ds = (-r4 - s * dz) / z
        # fraction to the boundary, then backtrack on the residual norm
        step = 1.0
        for v, dv in ((lam, dlam), (nu, dnu), (np.array([z]), np.array([dz])), (np.array([s]), np.array([ds]))):
            neg = dv < 0
            if neg.any():
                step = min(step, 0.995 * np.min(-v[neg] / dv[neg]))
        n0 = np.linalg.norm(r)
        while True:
            cand = (lam + step * dlam, nu + step * dnu, z + step * dz, s + step * ds)
            rc, _ = residuals(*cand, mu)
            if np.linalg.norm(rc) <= (1 - 1e-4 * step) * n0 or step < 1e-12:
                break
            step *= 0.5
        lam, nu, z, s = cand
    r, (t, y, _, _) = residuals(lam, nu, z, s, 0.0)
    return t, y, z, lam, {"iterations": it, "residual": float(np.max(np.abs(r)))}


def kkt_residual(t, y, z, lam, p0, q0, P, Q, b, L, U, alpha, beta, a0, a, c, d):
    """Max violation of the primal KKT conditions (stationarity, feasibility, complementarity)."""
    um, tl = U - t, t - L
    dL = (p0 + lam @ P) / um**2 - (q0 + lam @ Q) / tl**2
    # stationarity in t with box: dL = 0 if free, >= 0 at alpha, <= 0 at beta
    st = np.where(t <= alpha, np.minimum(dL, 0), np.where(t >= beta, np.maximum(dL, 0), dL))
    gy = c + d * y - lam
    sy = np.where(y > 0, gy, np.minimum(gy, 0))
    gz = a0 - lam @ a
    sz = max(-gz, 0.0) + abs(gz * z)  # dual feasibility a0 >= a.lam, and complementarity with z
    g = P @ (1 / um) + Q @ (1 / tl) - a * z - y - b
    scale = 1.0 + np.max(np.abs(b))
    return max(np.max(np.abs(st)) / (1 + np.max(np.abs(p0 / um**2) + np.abs(q0 / tl**2))),
               np.max(np.abs(sy)), abs(sz),
               np.max(np.maximum(g, 0)) / scale,
               np.max(np.abs(lam * g)) / scale)
