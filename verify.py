"""Integer certificate for the manuscript. No third-party dependencies."""
from fractions import Fraction as F
from functools import lru_cache

U = 10**9
h, l, s = 56 * U // 100, 44 * U // 100, 18 * U // 100
rho = 645850000
h2, h3 = h * h // U, h * h * h // U**2


def down(x, y):
    return x * y // U


def up(x, y):
    return (x * y + U - 1) // U


def ratio(x, y):
    assert y > 0
    return (x * U + y - 1) // y


@lru_cache(maxsize=65536)
def exp_upper(x):
    """Upper bound for U exp(-x/U) via the even Taylor polynomial."""
    assert 0 <= x <= 2 * U
    v = U
    for k in range(16, 0, -1):
        # Each Horner step reverses order. Odd k needs an upper bound.
        d = k * U
        v = U - (v * x + (0 if k % 2 else d - 1)) // d
    return v


@lru_cache(maxsize=65536)
def exp_lower(x):
    """Lower bound for U exp(-x/U) via the odd Taylor polynomial."""
    assert 0 <= x <= 2 * U
    v = U
    for k in range(17, 0, -1):
        d = k * U
        v = U - (v * x + (d - 1 if k % 2 else 0)) // d
    return v


tau_hi = exp_upper(h)
tau_lo = exp_lower(h)
b_lo = (U - tau_hi) * U // h
g0_hi = U - exp_lower(ratio(s, l))


def g_lo(x):
    return U - exp_upper(s * U // (l + up(h - s // 2, x)))


def certify(Z, Y, M, N, V, W):
    """Enclose [Z,Y] x [M,N] x [V,W] for z,m,v, in units of 1/U."""
    Z = max(Z, M)
    N = min(N, Y)
    V = max(V, down(M, M))
    W = min(W, up(Y, N))
    if Z > Y or M > N or V > W:
        return True

    # Upper bounds for T, E, P, R. Here d bounds 1-hm from below.
    w = U - Z
    d = U - up(h, N)
    T = up(h, Y) + ratio(up(h2, W), d)
    E = up(up(h, w), U - s + up(s, T)) + up(up(s, h2), up(w, w)) // 2 + 1
    u = down(h2, V) // 2 + down(h3, down(M, down(M, M))) // 3
    p = exp_upper(down(h, Z) + u)
    gap = max(0, V - up(N, N))
    c = down(gap, gap) * U // (3 * (Y - M)) if Y > M else 0
    r = up(U - M, exp_upper(Z - M + max(0, (V * U - M * M) // (2 * U)) + c))

    # Upper bound for the two deductions in the primary score.
    q = exp_upper(u + down(h2, down(U - Y, U - Y)) // 2)
    d1 = ratio(up(s, up(tau_hi, up(q, h))), d)
    d2 = up(U - s, up(tau_hi, max(0, h - (U - q) * U // N))) if N else 0
    loss = ratio(up(up(l, W), d1 + d2), d)

    # Upper bounds on a and v/z. Lower bounds on both extra scores.
    a = ratio(up(h2, W + up(w, w)), 2 * (U - up(h, max(N, w))))
    t = min(U, ratio(W, Z))
    term = 0
    for k in range(3, 0, -1):
        part = max(0, b_lo - ((3 * k - 2) * a + 2) // 3)
        term = down(s, part + down(down(tau_lo, U - t), term))
    term += down(down(s, down(h, tau_lo)), V * U // Y) // 2
    HB = down(down(h, U - s), term)
    delta = ratio(U, exp_lower(a)) - U
    extra = down(down(h2, V), down(max(0, U - ratio(N, Z)), g_lo(N)))
    val = down(h, g_lo(t)) + extra - up(delta, g0_hi)
    LD = down(down(l, U - s), max(0, val))

    # Increase the coefficients first, using P >= R, then bound R and P.
    base = U + s * T // U + 1 - down(down(Z, Z), HB + LD)
    assert base >= E
    cost = up(r, base - E) + up(p, E) + loss + up(rho, Y)
    return cost <= U


def boxes():
    queue = [(U // 5, U, 0, U, 0, U)]
    visited = 0
    while queue:
        box = queue.pop()
        visited += 1
        if certify(*box):
            continue
        z, y, m, n, v, w = box
        weights = [4 * (y - z), n - m, 2 * (w - v)]
        i = 2 * weights.index(max(weights))
        c = (box[i] + box[i + 1]) // 2
        assert box[i] < c < box[i + 1], box
        queue.append(box[:i] + (c,) + box[i + 1:])
        queue.append(box[:i + 1] + (c,) + box[i + 2:])
    print("Closed all boxes. Visited", visited, "including internal nodes.")


def constants():
    H, L, S, target = (F(x, U) for x in (h, l, s, rho))
    assert (H, L, S) == (F(14, 25), F(11, 25), F(9, 50))
    assert H**2 == F(h2, U) and H**3 == F(h3, U)
    assert s % 2 == 0
    assert target == F(64585, 100000) and H + L == 1
    assert 0 < S < L and S < F(1, 2)
    assert F(b_lo, U) > H**2 / (6 * L)
    z = F(1, 5)
    first = H * (1 - S) * (1 - H * z / 2)
    second = L * ((1 - S) * L + S * (1 - H**2 / 2))
    short = first + second * (1 - L * z / (2 * (1 - H * z)))
    assert short > target
    eps = F(1, 10**6)
    guaranteed = target * (1 - 2 * eps) / (1 + eps) * (1 - eps)
    assert guaranteed > F(64584, 100000) > F(64443, 100000)
    print("Short-prefix lower bound", short, "and oracle allowance verified.")


def example():
    # Hypergrid example in the manuscript. This check is separate from the proof.
    from math import comb
    n = 32
    p = F(1, n)
    first = sum(comb(n - 1, k) * p**k * (1 - p)**(n - 1 - k) / (1 + k)
                for k in range(n))
    assert first == 1 - (1 - p)**n < F(64443, 100000)
    print("Hypergrid calculation verified for n = 32.")


def limiting_scores():
    """Independent diagnostic for diffuse columns in the manuscript."""
    H, L, S = (F(x, U) for x in (h, l, s))
    inv_e = (F(exp_lower(U), U), F(exp_upper(U), U))
    for k in (1, 2, 3):
        def gain(tau, b, g):
            power = sum(S**i * tau**(i - 1) for i in range(1, k + 1))
            return H * ((1 - S) * (b * power + L * g) - S)
        lo = gain(F(tau_lo, U), F(b_lo, U), F(g_lo(0), U))
        hi = gain(F(tau_hi, U), (1 - F(tau_lo, U)) / H, F(g0_hi, U))
        assert lo <= hi < 1
        lower = 1 - inv_e[1] * (1 - lo)
        upper = 1 - inv_e[0] * (1 - hi)
        print("Diffuse limit with", k, "backup rounds lies in",
              (lower * U).__floor__(), "to", (upper * U).__ceil__(),
              "units of 1/10^9.")
        if k == 1:
            assert upper < F(64443, 100000)
        if k == 3:
            assert F(rho, U) < lower <= upper < F(646, 1000)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled.")
    constants()
    example()
    limiting_scores()
    boxes()
    print("Certified rounding target 0.64585 and demand target 0.64584.")
