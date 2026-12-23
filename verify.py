"""Directed integer certificate for the band interpolation. No dependencies."""

S = 10**15
N = 500
assert S % (2 * N) == 0
STEP = S // (2 * N)


def up(n, d):
    """Ceiling of n/d for nonnegative integers."""
    return (n + d - 1) // d


def exp_bound(x, above):
    """Enclose S*exp(x/S) for 0 <= x/S <= 3 by a positive series."""
    assert 0 <= x <= 3*S
    # After extracting the product through x^16/16!, the remaining
    # factor is between 1 and sum (3/17)^k < 2.
    if above:
        value = 2*S
        for k in range(16, 0, -1):
            value = S + up(value*x, k*S)
    else:
        value = S
        for k in range(16, 0, -1):
            value = S + value*x//(k*S)
    return value


def stage(lo, hi, a, D, c):
    """lo,hi enclose beta. a, D, c are exact. Return lower choices k, a_prev."""
    l = c - STEP
    b2 = hi*hi
    r0 = up(b2*a*c, S**3 + b2*D)
    r1 = up(2*hi*a*c, S**2)
    M = up((S+r1)**2 * (S+r0)**8, S**9)
    B = up(9*b2*(2*S+r1)*(S+r0)**8, 2*S**7*(S**3+b2*D))

    # Full and outside-only losses in the free and forced factors.
    def losses(m):
        q = min(m, up(2*(c*a+S*D), S))
        z = up(b2*a*c*m, S**3 * exp_bound(hi*m//S, False))
        h = up(hi*q, exp_bound(hi*q//S, False))
        assert 0 <= z < S and 0 <= h < S
        return z, h

    z, h = losses(S-l)
    z_full, h_full = losses(S)
    slope = up(4*hi*S, S-z_full) + up(hi*S, S-h_full)
    mean_priority = S//2 - up(slope, 12)
    total_extra = up(b2*(D+STEP), S**2)
    neutral = S**3 // ((S+total_extra) * exp_bound(up(5*hi*(S-l), S), True))
    coefficient = min(neutral, mean_priority)
    assert 0 < coefficient <= S
    e = exp_bound(up(hi*c, S), True)
    arm = ((S-h)*(S-z)**4*(S**3+5*lo*l*coefficient)
           // ((e-h)*(e-z)**4*S**2))
    gain = (S-l-c)*arm**2 // S**2
    assert 0 < gain <= S

    # Every k is rounded down. Then take the largest safe previous amplitude.
    k = a*gain*S**3 // (M*S**3 + STEP*a*gain*B)
    k -= k % (2*N)
    prev = a*(S**3 - STEP*k*B) // S**3
    assert 0 < k <= a <= S and 0 < prev <= a
    assert k*(M*S**3 + STEP*a*gain*B) <= a*gain*S**3
    assert (a-prev)*S**3 >= STEP*k*B*a
    return k, prev


def allocation(lo, hi):
    a = S
    D = 0
    for j in range(N, 0, -1):
        k, a = stage(lo, hi, a, D, j*STEP)
        # Keep the future mass D exact by quantizing k to multiples of 2*N.
        D += k//(2*N)
    assert 0 < D <= S//2
    return D


def certify(lo, hi):
    D = allocation(lo, hi)
    # beta^2/(exp(beta)-1) increases on this interval.
    return 31*lo*lo*D // (S*(exp_bound(lo, True)-S))


def main():
    # Bound for the bond threshold from three memory states of a walk.
    v = [121, 117, 97]
    T = [[1, 4, 0], [1, 3, 1], [1, 3, 0]]
    assert all(205*sum(i*j for i, j in zip(row, v)) <= 1000*w
               for row, w in zip(T, v))
    assert 3*3473*10000**2 - 3473**3 > 10000**3
    start, low, high = 22*S//100, 237*S//1000, 445*S//1000
    assert 795*exp_bound(start, True) < 1000*S
    D = allocation(start, low)
    # The comparison probability with fixed D is increasing in beta.
    assert 1000*(S**3 + low**2*D) > 795*S**2*exp_bound(low, True)
    assert (30*10000 - 31*3473)*exp_bound(high, False) > 30*10000*S
    pending = [(low, high)]
    accepted = []
    while pending:
        lo, hi = pending.pop()
        value = certify(lo, hi)
        if value > S:
            accepted.append((lo, hi, value))
        else:
            assert hi-lo > S//10**6, (lo, hi, value)
            mid = (lo+hi)//2
            pending.extend([(mid, hi), (lo, mid)])
    assert accepted[0][0] == low and accepted[-1][1] == high
    assert all(b == c for (_, b, _), (c, _, _) in zip(accepted, accepted[1:]))
    print("Band count:", N)
    print("Comparison p0 < 0.205 on [0.220, 0.237]: PASS")
    print("Relative comparison interval (scaled):", low, high)
    print("Integer scale:", S)
    print("Verified adjacent intervals:", len(accepted))
    print("Lower bound on 31 beta^2 D / (exp(beta)-1), scaled:",
          min(value for _, _, value in accepted))
    print("Strict comparison for epsilon = 1/30: PASS")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so that all proof checks are active.")
    main()
