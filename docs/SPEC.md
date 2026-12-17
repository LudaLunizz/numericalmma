# The MMA step and the cases, as specified

This is the written specification the referee was built from (the clean-room writer's only description of the method).

## The problem MMA solves

n design variables x, m constraints:

    minimise   f0(x) + a0 z + sum_i (c_i y_i + d_i y_i^2 / 2)
    subject to f_i(x) - a_i z - y_i <= 0   (i = 1..m),   xmin <= x <= xmax,   y >= 0,   z >= 0

y and z are artificial variables. With a_i = 0 and large c_i this is `min f0 s.t. f_i <= 0`; with
f0 = 0, a0 = 1, a_i = 1 it minimises max_i f_i.

## One update step, exactly (every detail matters for the numbers)

The optimiser object is created with n, m and a move limit `move`, and three asymptote settings with
defaults s_init = 0.5, s_incr = 1.2, s_decr = 0.7 (a case may set others). It remembers between calls:
a call counter k, the asymptotes L and U of the previous call, and the input designs of the previous two
calls. A `reset()` sets k back to 0 and forgets the remembered designs (so the next two calls use the
initial asymptote rule again).

Each call gets x (current design), xmin, xmax, the gradient of f0, the values f_i(x) and the gradients
of f_i, and a0, a, c, d. It replaces x with the new design and returns the largest |x_new_j - x_j|.

1. k = k + 1. Per variable, range_j = max(xmax_j - xmin_j, 1e-9).
2. Asymptotes. If k <= 2 or fewer than two earlier input designs are remembered:
   L_j = x_j - s_init range_j,  U_j = x_j + s_init range_j.
   Otherwise, with x1 = the input design of the previous call, x2 = that of the call before it, and
   L_prev, U_prev the previous call's asymptotes:
   g = s_incr if (x_j - x1_j)(x1_j - x2_j) > 0, s_decr if < 0, 1 if = 0;
   L_j = x_j - g (x1_j - L_prev_j),  U_j = x_j + g (U_prev_j - x1_j);
   then clamp L_j into [x_j - 10 range_j, x_j - 0.01 range_j] and U_j into
   [x_j + 0.01 range_j, x_j + 10 range_j].
   Afterwards remember this call's input x (shifting the older one back) and L, U.
3. Subproblem bounds, with r_j = max(xmax_j - xmin_j, 1e-5) (note: 1e-5 here):
   alpha_j = max(L_j + 0.1 (x_j - L_j),  x_j - move r_j,  xmin_j)
   beta_j  = min(U_j - 0.1 (U_j - x_j),  x_j + move r_j,  xmax_j)
4. Approximation coefficients, for f0 and every f_i, from the gradient component g at x_j:
   g+ = max(g, 0), g- = max(-g, 0), rho = 0.001 (g+ + g-) + 1e-5 / r_j,
   p_j = (g+ + rho) (U_j - x_j)^2,   q_j = (g- + rho) (x_j - L_j)^2.
   The approximation of a function is  const + sum_j [ p_j / (U_j - t_j) + q_j / (t_j - L_j) ],
   the constant chosen so it equals the function value at t = x. For constraint i this gives the
   bound b_i = sum_j [ p_ij / (U_j - x_j) + q_ij / (x_j - L_j) ] - f_i(x).
5. Subproblem (strictly convex in t, y, z): minimise over t in [alpha, beta], y >= 0, z >= 0
   sum_j [ p0_j / (U_j - t_j) + q0_j / (t_j - L_j) ] + a0 z + sum_i (c_i y_i + d_i y_i^2 / 2)
   subject to  sum_j [ p_ij / (U_j - t_j) + q_ij / (t_j - L_j) ] - a_i z - y_i <= b_i  for every i.
   The new design is its solution t*. Solve it by any method you derive yourself, to high accuracy
   (aim for a KKT residual of 1e-10 relative or better); the referee should be the more exact side.
   A dual method is a good independent choice: for fixed multipliers lambda >= 0, each t_j minimises a
   1D convex function on [alpha_j, beta_j] in closed form, y and z follow from lambda in closed form,
   and the dual is concave in lambda (mind that a0 - sum_i lambda_i a_i must not go negative when z
   is unbounded above).

## The cases

Each case: start x0, bounds, move limit, a0, a, c, d, number of calls N, and functions f0, f_i with
their exact gradients. In every call: evaluate the functions and gradients at the current x, call the
update, then evaluate at the new x and record. Indices j, i below are 0-based.

1. `two_spheres`: n = 3, m = 2, x0 = (4, 3, 2), xmin = 0, xmax = 5, move 1.0, a0 = 1, a = 0, c = 1000,
   d = 1, N = 30. f0 = sum x_j^2; f_i = |x - s_i|^2 - 9 with s_0 = (5, 2, 1), s_1 = (3, 4, 3).
2. `min_max_1d`: n = 1, m = 2, x0 = 0.8, xmin = -2, xmax = 2, move 0.5, a0 = 1, a = 1, c = 1000, d = 1,
   N = 30. f0 = 0 (gradient 0); f_0 = (x - 1)^2, f_1 = (x + 1)^2.
3. `cantilever_5`: n = 5, m = 1, x0 = 5, xmin = 1, xmax = 10, move 1.0, a0 = 1, a = 0, c = 1000, d = 1,
   N = 20. f0 = 0.0624 sum x_j; f_0 = 61/x_0^3 + 37/x_1^3 + 19/x_2^3 + 7/x_3^3 + 1/x_4^3 - 1.
4. `cantilever_5_asy`: as case 3 but s_init = 0.2, s_incr = 1.3, s_decr = 0.65.
5. `compliance_like_500`: n = 500, m = 1, x0 = 0.5, xmin = 0.001, xmax = 1, move 0.2, a0 = 1, a = 0,
   c = 1000, d = 1, N = 25, and `reset()` is called just before call 13 (after 12 calls).
   With w_j = 1 + sin(j + 1)^2: f0 = (1/n) sum w_j / x_j; f_0 = sum x_j / (0.4 n) - 1.
6. `min_max_50`: n = 50, m = 3, x0 = 0.5, xmin = 0, xmax = 1, move 0.5, a0 = 1, a = 1, c = 1000, d = 1,
   N = 30. f0 = 0; with t_ij = 0.5 + 0.4 sin(1.7 (i + 1)(j + 1)): f_i = (1/n) sum_j (x_j - t_ij)^2.
7. `infeasible_5`: n = 5, m = 1, x0 = 0.5, xmin = 0, xmax = 1, move 0.5, a0 = 1, a = 0, c = 100, d = 1,
   N = 15. f0 = sum x_j; f_0 = 10 - sum x_j (cannot be met; y takes the rest).
