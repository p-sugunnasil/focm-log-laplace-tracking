"""Reproduce the deterministic table. Run with Python 3; no data or packages."""
from math import expm1, isfinite, log1p, sinh, sqrt


def stationary_offset(eta, mixing):
    assert 0.0 < eta < 1.0 and 0.0 < mixing <= 1.0
    a = 1.0 - eta
    epsilon = sqrt(eta) / 2.0
    ell = log1p(2.0 * sinh(a * epsilon / 2.0) ** 2)
    if mixing == 1.0:
        return 0.0

    def residual(m):
        u = a * m + ell
        gain = log1p((mixing / 3.0) * expm1(-u))
        loss = log1p((2.0 * mixing / 3.0) * expm1(u))
        return ell - eta * m + gain - loss

    low, high = 0.0, ell / eta
    assert residual(low) >= -1e-16 and residual(high) <= 1e-16
    for _ in range(60):
        mid = (low + high) / 2.0
        if residual(mid) > 0.0:
            low = mid
        else:
            high = mid
    m = (low + high) / 2.0
    assert isfinite(m) and 0.0 <= m <= ell / eta
    assert abs(residual(m)) <= 1e-15
    return m


if __name__ == "__main__":
    print("k,weak,matched,fixed")
    for k in (4, 8, 12, 16):
        eta = 2.0 ** -k
        row = [4 * stationary_offset(eta, w)
               for w in (eta ** 2, eta, 0.25)]
        assert len(row) == 3 and all(0 <= x <= 0.5 for x in row)
        print(k, *(format(x, ".9f") for x in row), sep=",")
