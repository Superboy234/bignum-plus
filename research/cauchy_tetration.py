"""Recompute supercritical references from a discretized Cauchy integral.

Kouznetsov, Math. Comp. 78 (2009), 1647–1670, equations (4.2) and (5.2).
https://doi.org/10.1090/S0025-5718-09-02188-7

For a supercritical base, substitute exp(log(b)*z) and log(z)/log(b) for the
exponential and logarithm in the original base-e equations. The upper
and lower horizontal contour contributions use conjugate fixed points.
"""

import math


def recompute_grid(extent, order, sweeps, heights, *, base=2.5):
    """Return the sampled values and the largest overlap residual."""
    import numpy as np
    from scipy.optimize import brentq
    from scipy.special import lambertw, roots_legendre

    if not base > math.exp(1 / math.e):
        raise ValueError("the complex fixed points require a supercritical base")
    log_base = math.log(base)
    fixed = -lambertw(-log_base, k=-1) / log_base
    nodes, weights = roots_legendre(order)
    y = extent * nodes
    points = 1j * y
    weights = weights * (extent / (2 * math.pi))

    def horizontal_edges(z):
        # Evaluate each edge as a difference of logs to keep the contour's
        # branch even when its endpoints straddle the imaginary axis.
        top = np.log(1 + 1j * extent - z) - np.log(-1 + 1j * extent - z)
        bottom = np.log(1 - 1j * extent - z) - np.log(-1 - 1j * extent - z)
        return (-fixed * top + fixed.conjugate() * bottom) / (2j * math.pi)

    # Smooth seed with the symmetry and the asymptotes of the selected branch.
    seed = fixed.real + (1 - fixed.real) / np.cosh(y) + 1j * fixed.imag * np.tanh(y)
    exponentials = np.exp(log_base * seed)
    logarithms = np.log(seed) / log_base
    distances = points[None, :] - points[order // 2 :, None]
    right = weights / (1 + distances)
    left = weights / (-1 + distances)
    edge = horizontal_edges(points)

    with np.errstate(over="raise", invalid="raise", divide="raise"):
        for _ in range(sweeps):
            for row, index in enumerate(range(order // 2, order)):
                mirror = order - 1 - index
                value = right[row] @ exponentials - left[row] @ logarithms + edge[index]
                exponentials[index] = np.exp(log_base * value)
                logarithms[index] = np.log(value) / log_base
                exponentials[mirror] = exponentials[index].conjugate()
                logarithms[mirror] = logarithms[index].conjugate()

    def evaluate(z):
        right_integral = (weights / (1 + points - z)) @ exponentials
        left_integral = (weights / (-1 + points - z)) @ logarithms
        return float((right_integral - left_integral + horizontal_edges(z)).real)

    # The contour approximation is translated so that T(0) is exactly 1
    # up to the tolerance of the scalar root solve.
    offset = brentq(lambda shift: evaluate(shift) - 1, -0.4, 0.4, xtol=1e-15)

    values = {}
    for height in heights:
        h = float(height)
        steps = math.floor(h + 0.5)
        value = evaluate(h - steps + offset)
        for _ in range(steps):
            value = base**value
        for _ in range(-steps):
            value = math.log(value) / log_base
        values[height] = value

    residual = max(
        abs(evaluate(t + 0.5 + offset) - base ** evaluate(t - 0.5 + offset))
        for t in (-0.1, 0.0, 0.1)
    )
    return values, residual
