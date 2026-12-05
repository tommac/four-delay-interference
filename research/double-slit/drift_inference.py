"""Finite-count checks for the four-delay experiment.

Run alongside reproduce_paper.py, or put its directory on PYTHONPATH.
Counts must be independent Bernoulli trials within each sign/gap with a
known fringe phase. Rows are the plus and minus visibilities, in that order.
"""
import numpy as np
from scipy.optimize import linprog, minimize_scalar
from scipy.special import betaincinv
from scipy.stats import norm

from reproduce_paper import gap_statistic, visibility


def one_rate_in_boxes(lower, upper):
    """Can the three closed intervals contain (w,w*q,w*q^2), w>=0, 0<=q<=1?"""
    lower, upper = np.broadcast_arrays(lower, upper)
    if lower.shape[-1] != 3:
        raise ValueError("Expected three successive differences.")
    valid = np.all(lower <= upper, axis=-1)
    # q=0 also handles w=0. Use the zero zeroth or higher upper
    # boundaries explicitly, since their logarithms need not be finite.
    endpoint = ((upper[..., 0] >= 0)
                & np.all(lower[..., 1:] <= 0, axis=-1)
                & np.all(upper[..., 1:] >= 0, axis=-1))
    positive = np.all(upper > 0, axis=-1)
    with np.errstate(divide="ignore"):
        log_low = np.log(np.maximum(lower, 0))
        log_high = np.log(np.where(upper > 0, upper, 1.0))
    # For z=log(q)<=0, each lower bound log(L_i)-i*z on log(w)
    # must be below every upper bound log(U_j)-j*z.
    z_min = np.full(lower.shape[:-1], -np.inf)
    z_max = np.zeros(lower.shape[:-1])
    for i in range(3):
        for j in range(3):
            if j > i:
                z_max = np.minimum(z_max, (log_high[..., j] - log_low[..., i]) / (j-i))
            elif j < i:
                z_min = np.maximum(z_min, (log_high[..., j] - log_low[..., i]) / (j-i))
    # The small outward tolerance avoids rejecting exact boundary data
    # because two floating-point evaluations of log(q) round differently.
    rounding = 32 * np.finfo(float).eps * (1 + np.abs(z_max))
    return valid & (endpoint | (positive & (z_min <= z_max + rounding)))


def log_visibility_intervals(count, n, alpha):
    """Bonferroni Clopper-Pearson bounds for eight pooled binomials."""
    if count.shape[-2:] != (2, 4) or n <= 0 or not 0 < alpha < 1:
        raise ValueError("Expected eight settings, positive trials, and 0 < alpha < 1.")
    if np.any(count < 0) or np.any(count > n) or not np.all(count == np.floor(count)):
        raise ValueError("Each observation must be an integer between zero and n.")
    # Many experiments have identical counts. Evaluate each beta quantile once.
    k, reverse = np.unique(count, return_inverse=True)
    tail = alpha / 16
    p_low = np.zeros(k.shape)
    p_high = np.ones(k.shape)
    above_zero = k > 0
    below_n = k < n
    p_low[above_zero] = betaincinv(k[above_zero], n-k[above_zero]+1, tail)
    p_high[below_n] = betaincinv(k[below_n]+1, n-k[below_n], 1-tail)
    v_low = 2*p_low[reverse].reshape(count.shape) - 1
    v_high = 2*p_high[reverse].reshape(count.shape) - 1
    usable = np.all(v_low > 0, axis=(-2, -1))
    # Placeholder logs for cases marked unusable; never use these for rejection.
    return (np.log(np.where(v_low > 0, v_low, 1.0)),
            np.log(np.where(v_high > 0, v_high, 1.0)), usable)


def decision(count, n, epsilon, alpha=.05):
    """A conservative per-experiment outcome under a per-difference gain bound.

    Simultaneous binomial intervals contain all eight probabilities with
    probability at least 1-alpha. The box propagation enlarges the corresponding
    feasible moment set. Thus if the null and drift allowance hold, the chance
    of 'reject' is at most alpha. 'retain' includes all unresolved cases having
    strictly positive lower visibility bounds. 'abstain' means a lower bound
    reaches zero and the planned log-contrast method is uninformative.
    """
    if epsilon < 0:
        raise ValueError("A drift bound must be nonnegative.")
    lo, hi, usable = log_visibility_intervals(np.asarray(count), n, alpha)
    ell_low = lo[..., 1, :] - hi[..., 0, :]
    ell_high = hi[..., 1, :] - lo[..., 0, :]
    lower = ell_low[..., :-1] - ell_high[..., 1:] - epsilon
    upper = ell_high[..., :-1] - ell_low[..., 1:] + epsilon
    feasible = one_rate_in_boxes(lower, upper)
    return np.where(usable, np.where(feasible, "retain", "reject"), "abstain")


def signed_distance(m):
    """Signed sup-norm distance from decreasing positive m to a one-rate curve."""
    a, b, c = np.asarray(m, dtype=float)
    if not a > b > c > 0:
        raise ValueError("This formula is verified for a>b>c>0.")
    return (a*c-b*b)/(a+2*b+c)


def verify_boxes_and_distance():
    yes = [([0, 0, 0], [0, 0, 0]), ([1, 0, 0], [2, 0, 0]),
           ([1, 1, 1], [1, 1, 1]), ([.4, .2, .1], [.4, .2, .1]),
           ([-1, .5, 0], [1, 1, .25])]
    no = [([1, 1, 0], [1, 1, 0]), ([.4, .2, .136], [.4, .2, .136]),
          ([-2, 0, 0], [-1, 0, 0]), ([.5, .3, .3], [.5, .3, .3])]
    for low, high in yes:
        assert one_rate_in_boxes(low, high)
    for low, high in no:
        assert not one_rate_in_boxes(low, high)
    assert decision(np.full((2, 4), 50), 100, 0) == "abstain"
    assert decision(np.full((2, 4), 100), 100, 0) == "retain"

    rng = np.random.default_rng(203412)
    grid = np.arange(3)
    # Check our two-parameter elimination against a generic LP on non-boundary
    # boxes, including overlapping and disjoint boxes and negative lower bounds.
    for _ in range(250):
        low = rng.uniform(-.2, .6, 3)
        high = low + rng.uniform(.002, .3, 3)
        if np.any(high <= 0):
            continue
        active = low > 0
        rows = np.stack([np.ones(3), grid], axis=1)
        result = linprog([0., 0.], A_ub=np.vstack([rows, -rows[active]]),
                         b_ub=np.r_[np.log(high), -np.log(low[active])],
                         bounds=[(None, None), (None, 0)], method="highs")
        assert result.success == one_rate_in_boxes(low, high)
    # For fixed q, intersect the three amplitude intervals:
    # |m_i - w*q^i|<=t demands t>=|m_i*q^j-m_j*q^i|/(q^i+q^j).
    # Independently minimize this one-dimensional objective numerically.
    for _ in range(100):
        a, b, c = m = np.sort(rng.uniform(.01, 1, 3))[::-1]
        e = signed_distance(m)
        q_star = (b+c)/(a+b)
        w_star = (a+b)**2/(a+2*b+c)
        np.testing.assert_allclose(m-w_star*q_star**grid, [e, -e, e], atol=5e-15)
        def radius(q):
            v = q**grid
            return max(abs(m[i]*v[j]-m[j]*v[i])/(v[i]+v[j])
                       for i, j in ((0, 1), (0, 2), (1, 2)))
        optimum = minimize_scalar(radius, bounds=(1e-14, 1.), method="bounded",
                                  options={"xatol": 1e-15})
        assert abs(optimum.fun - abs(e)) < 2e-8
        assert one_rate_in_boxes(m-abs(e)-1e-10, m+abs(e)+1e-10)
        assert not one_rate_in_boxes(m-.99999*abs(e), m+.99999*abs(e))
    print("Box boundaries, LP cross-checks, and 100 independent distance optimizations passed.")


def probabilities(q, w, drift):
    v = visibility(np.array(q), np.array(w))
    v[1, [0, 2]] *= np.exp(drift)
    return (1+v)/2


def main():
    verify_boxes_and_distance()
    cases = [("one ideal", [.5], [.4], 0.),
             ("one biased", [.5], [.4], .005),
             ("two ideal", [.2, .8], [.2, .2], 0.),
             ("two biased", [.2, .8], [.2, .2], -.005)]
    for name, q, w, drift in (cases[1], cases[3]):
        p = probabilities(q, w, drift)
        n = 1_000_000
        rng = np.random.default_rng(2839432)
        rejects = 0
        for _ in range(25):
            samples = rng.binomial(n, p, size=(4000, 2, 4))
            _, d, se = gap_statistic(2*samples/n-1, n)
            rejects += np.count_nonzero(d/se > norm.ppf(.95))
        print(f"Wald stress: {name}, {rejects}/100000; seed 2839432 reinitialized per design.")

    # Per-design stream is reinitialized to obtain directly replayable settings.
    # Quantiles include all eight settings and epsilon is per successive log difference.
    repeats = 5000
    for n in (1_000_000, 10_000_000, 50_000_000):
        for name, q, w, drift in cases:
            p = probabilities(q, w, drift)
            central = decision(np.rint(n*p).astype(int), n, .005)
            rng = np.random.default_rng(514237)
            counts = rng.binomial(n, p, size=(repeats, 2, 4))
            outcomes = decision(counts, n, .005)
            nr = np.count_nonzero(outcomes == "reject")
            na = np.count_nonzero(outcomes == "abstain")
            print(f"Box rule: N={n} per setting, {name}, central={central}, "
                  f"rejected {nr}/{repeats}, abstained {na}/{repeats} (seed 514237).")


if __name__ == "__main__":
    main()
