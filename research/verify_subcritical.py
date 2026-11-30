"""Reproduce the Arb enclosures for the subcritical super-logarithm expansion."""

from flint import arb, ctx


def critical_constant(steps: int = 100_000) -> arb:
    """Enclose the critical Abel constant using the critical orbit and its tail."""
    w = 1 - arb(-1).exp()
    for _ in range(steps):
        w = -(-w).expm1()
    if not (0 < w < 1):
        raise ArithmeticError("could not enclose the critical orbit")
    phase = 2 / w + w.log() / 3 + w / 36
    # The proof bounds the critical density remainder by 33*w/160.
    tail = (33 * w**2 / 320).upper()
    return steps - phase + arb(0, tail)


def crossing_sample(beta: arb, constant: arb) -> tuple[int, arb, arb, arb]:
    """Check the exact integer height and return three signed height residuals."""
    multiplier = (-beta).exp()
    w = -multiplier * (-multiplier).expm1()
    height = 0
    while w > beta:
        w = -multiplier * (-w).expm1()
        height += 1
    if not (0 < w <= beta):
        raise ArithmeticError("could not decide the first crossing")

    main, finite, full = expansion(beta, w / beta, constant)
    return height, height - main, height - finite, height - full


def expansion(beta: arb, s: arb, constant: arb) -> tuple[arb, arb, arb]:
    main = (2 / s).log1p() / beta
    finite = main + (beta.log() + (s + 2).log()) / 3 + constant - 1 / (3 * (s + 2))
    linear = (s + 1) / 36 - 1 / (18 * (s + 2)**2)
    return main, finite, finite + beta * linear


def koenigs_height(beta: arb, w: arb, steps: int) -> arb:
    """Enclose a fractional height by the normalized Schröder orbit ratio."""
    multiplier = (-beta).exp()
    anchor = -multiplier * (-multiplier).expm1()
    for _ in range(steps):
        w = -multiplier * (-w).expm1()
        anchor = -multiplier * (-anchor).expm1()
    if not (w > 0 and anchor > 0):
        raise ArithmeticError("could not enclose the Schröder orbit")
    phase = -(w / anchor).log() / beta
    tail = ((w + anchor) / (2 * beta * -(-beta).expm1())).upper()
    return phase + arb(0, tail)


def main() -> None:
    with ctx.workprec(192):
        constant = critical_constant()
        if not arb("-3.029297214459") < constant < arb("-3.029297214376"):
            raise ArithmeticError(f"unexpected critical constant enclosure: {constant}")
        print(f"C*: {constant}")

        cases = (
            ("0.01", 106, "1.4832e-7", "1.4841e-7"),
            ("0.001", 1094, "5.7462e-9", "5.8288e-9"),
            ("0.0002", 5488, "3.0894e-10", "3.9144e-10"),
        )
        for beta, expected_height, lower, upper in cases:
            height, main, finite, full = crossing_sample(arb(beta), constant)
            if height != expected_height or not arb(lower) < full < arb(upper):
                raise ArithmeticError(f"unexpected result at beta={beta}: {height}, {full}")
            print(f"beta={beta}  height={height}  residuals: {main}; {finite}; {full}")

        beta = arb("0.001")
        height = koenigs_height(beta, beta, 40_000)
        residual = height - expansion(beta, arb(1), constant)[2]
        if not arb("1093.53554873431740") < height < arb("1093.53554873431742"):
            raise ArithmeticError(f"unexpected fractional height: {height}")
        if not arb("5.7501e-9") < residual < arb("5.8343e-9"):
            raise ArithmeticError(f"unexpected fractional height residual: {residual}")
        print(f"beta=0.001  s=1  fractional height={height}  residual={residual}")


if __name__ == "__main__":
    main()
