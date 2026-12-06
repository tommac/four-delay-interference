"""Finite-count checks for the four-delay experiment.

Run alongside reproduce_paper.py, or put its directory on PYTHONPATH.
Counts must be independent Bernoulli trials within each sign/gap with a
known fringe phase. Rows are the plus and minus visibilities, in that order.
"""
import numpy as np
from scipy.optimize import LinearConstraint, linprog, minimize, minimize_scalar
from scipy.special import betaincinv
from scipy.stats import norm

from reproduce_paper import gap_statistic, visibility


_MAX_EXACT_INT = (1 << 53) - 1


def _as_real_array(x, message):
    arr = np.asarray(x)
    if (arr.dtype.kind == "b" or not np.issubdtype(arr.dtype, np.number)
            or np.iscomplexobj(arr)):
        raise ValueError(message)
    return arr


def _log_ratio(num, den):
    """Evaluate log(num / den) on positive entries without common-scale cancellation."""
    with np.errstate(divide="ignore", over="ignore", under="ignore", invalid="ignore"):
        log_diff = np.log(num) - np.log(den)
        ratio = num / den
        use_ratio = (np.isfinite(log_diff) & (np.abs(log_diff) <= 600.0)
                     & (ratio > 0) & np.isfinite(ratio))
        return np.where(use_ratio, np.log(ratio), log_diff)


def cone_in_boxes(lower, upper):
    """Can the intervals in R^3 contain (m0,m1,m2) with m0>=m1>=m2>=0, m0*m2>=m1^2?"""
    low_raw = _as_real_array(lower, "Bounds must be real numeric arrays.")
    high_raw = _as_real_array(upper, "Bounds must be real numeric arrays.")
    lower, upper = np.broadcast_arrays(low_raw.astype(float), high_raw.astype(float))
    if lower.shape[-1] != 3:
        raise ValueError("Expected three successive differences.")
    valid = np.all((lower <= upper) & (lower < np.inf) & (upper > -np.inf), axis=-1)
    m1_star = np.maximum(np.maximum(lower[..., 1], lower[..., 2]), 0.0)
    u0, u1, u2 = upper[..., 0], upper[..., 1], upper[..., 2]
    mono_ok = (u2 >= 0) & (m1_star <= np.minimum(u0, u1))
    finite_pos = valid & (m1_star > 0) & (u0 > 0) & (u2 > 0) & np.isfinite(u0) & np.isfinite(u2)
    safe_m1 = np.where(finite_pos, m1_star, 1.0)
    lhs = _log_ratio(safe_m1, np.where(finite_pos, u0, 1.0))
    rhs = _log_ratio(np.where(finite_pos, u2, 1.0), safe_m1)
    # Scale-free log-ratio check avoids float64 overflow/underflow across the entire
    # IEEE-754 range and matches one_rate_in_boxes's log-space boundary tolerance.
    rounding = 34 * np.finfo(float).eps * (1.0 + np.maximum(np.abs(lhs), np.abs(rhs)))
    quad_ok = (m1_star == 0) | ((u0 > 0) & (u2 > 0) & (~finite_pos | (lhs <= rhs + rounding)))
    return valid & mono_ok & quad_ok


def one_rate_in_boxes(lower, upper):
    """Can the three intervals in R^3 contain (w,w*q,w*q^2), w>=0, 0<=q<=1?"""
    low_raw = _as_real_array(lower, "Bounds must be real numeric arrays.")
    high_raw = _as_real_array(upper, "Bounds must be real numeric arrays.")
    lower, upper = np.broadcast_arrays(low_raw.astype(float), high_raw.astype(float))
    if lower.shape[-1] != 3:
        raise ValueError("Expected three successive differences.")
    valid = np.all((lower <= upper) & (lower < np.inf) & (upper > -np.inf), axis=-1)
    # q=0 also handles w=0. Use the zero zeroth or higher upper
    # boundaries explicitly, since their logarithms need not be finite.
    endpoint = ((upper[..., 0] >= 0)
                & np.all(lower[..., 1:] <= 0, axis=-1)
                & np.all(upper[..., 1:] >= 0, axis=-1))
    m1_star = np.maximum(np.maximum(lower[..., 1], lower[..., 2]), 0.0)
    # Every point (w, w*q, w*q^2) with w>=0, 0<=q<=1 satisfies m0 >= m1 >= m2 >= 0
    # exactly in IEEE-754 arithmetic; enforce z = log(q) <= 0 without upward slack.
    positive = np.all(upper > 0, axis=-1) & (m1_star <= np.minimum(upper[..., 0], upper[..., 1]))
    safe_low = np.where(valid[..., None] & (lower > 0), lower, 0.0)
    safe_high = np.where(valid[..., None] & (upper > 0), upper, 1.0)
    # For z=log(q)<=0, each lower bound log(L_i)-i*z on log(w)
    # must be below every upper bound log(U_j)-j*z.
    z_min = np.full(lower.shape[:-1], -np.inf)
    z_max = np.zeros(lower.shape[:-1])
    for i in range(3):
        for j in range(3):
            if i != j:
                step = _log_ratio(safe_high[..., j], safe_low[..., i]) / (j - i)
                if j > i:
                    z_max = np.minimum(z_max, step)
                else:
                    z_min = np.maximum(z_min, step)
    # The small outward tolerance avoids rejecting exact boundary data
    # because two floating-point evaluations of log(q) round differently.
    rounding = np.where(np.isfinite(z_max),
                        32 * np.finfo(float).eps * (1 + np.abs(z_max)),
                        0.0)
    interior = positive & (z_min <= z_max + rounding)
    return valid & (endpoint | interior)


def log_visibility_intervals(count, n, alpha):
    """Bonferroni Clopper-Pearson bounds for eight pooled binomials."""
    msg_cfg = "Expected eight settings, integer trials in [1, 2^53-1], and 0 < alpha < 1."
    msg_cnt = "Each observation must be an integer between zero and n."
    count = _as_real_array(count, msg_cnt)
    n_arr = _as_real_array(n, msg_cfg)
    alpha_arr = _as_real_array(alpha, msg_cfg)
    if count.shape[-2:] != (2, 4) or n_arr.ndim != 0 or alpha_arr.ndim != 0:
        raise ValueError(msg_cfg)
    alpha_f = float(alpha_arr)
    if np.issubdtype(n_arr.dtype, np.integer):
        n_py = int(n_arr.item())
        n_ok = 1 <= n_py <= _MAX_EXACT_INT
    else:
        n_f = float(n_arr)
        n_ok = np.isfinite(n_f) and 1.0 <= n_f <= float(_MAX_EXACT_INT) and n_f == np.floor(n_f)
        n_py = int(n_f) if n_ok else 0
    if not n_ok or not (np.isfinite(alpha_f) and 0.0 < alpha_f < 1.0):
        raise ValueError(msg_cfg)
    if np.issubdtype(count.dtype, np.unsignedinteger):
        if not np.all(count <= np.uint64(n_py)):
            raise ValueError(msg_cnt)
        count_i64 = count.astype(np.int64)
    elif np.issubdtype(count.dtype, np.signedinteger):
        if not np.all((count >= 0) & (count.astype(np.int64) <= np.int64(n_py))):
            raise ValueError(msg_cnt)
        count_i64 = count.astype(np.int64)
    else:
        count_f = count.astype(float)
        if not np.all(np.isfinite(count_f) & (count_f >= 0.0)
                      & (count_f <= float(n_py)) & (count_f == np.floor(count_f))):
            raise ValueError(msg_cnt)
        count_i64 = count_f.astype(np.int64)
    # Many experiments have identical counts. Evaluate each beta quantile once.
    k, reverse = np.unique(count_i64, return_inverse=True)
    tail = alpha_f / 16
    p_low = np.zeros(k.shape)
    p_high = np.ones(k.shape)
    above_zero = k > 0
    below_n = k < n_py
    k_f = k.astype(float)
    p_low[above_zero] = betaincinv(k_f[above_zero], (n_py - k[above_zero] + 1).astype(float), tail)
    p_high[below_n] = betaincinv((k[below_n] + 1).astype(float), (n_py - k[below_n]).astype(float), 1 - tail)
    v_low = 2*p_low[reverse].reshape(count.shape) - 1
    v_high = 2*p_high[reverse].reshape(count.shape) - 1
    usable = np.all(v_low > 0, axis=(-2, -1))
    # Placeholder logs for cases marked unusable; never use these for rejection.
    return (np.log(np.where(v_low > 0, v_low, 1.0)),
            np.log(np.where(v_high > 0, v_high, 1.0)), usable)


def decision(count, n, epsilon, alpha=.05):
    """Operational per-experiment outcome under a per-difference gain bound.

    Simultaneous binomial intervals contain all eight probabilities with
    probability at least 1-alpha. Widening the implied log-difference intervals
    by epsilon covers the true moment triple whenever max_j |b_j - b_{j+1}| <= epsilon.
    On that single joint coverage event:
      - 'outside_cone' means the box misses the closed moment cone
        {m0 >= m1 >= m2 >= 0, m0*m2 >= m1^2}, challenging the entire positive
        exponential-mixture model;
      - 'exclude_one_rate' means the box intersects that cone but misses every
        zero-or-one-rate sequence (w, w*q, w*q^2), excluding zero or one rate
        (with a multi-rate interpretation conditional on the model);
      - 'retain' means a zero-or-one-rate sequence remains inside the box;
      - 'abstain' means a lower visibility bound reaches zero and log-contrast
        ratios cannot be bounded from below.
    """
    eps_arr = _as_real_array(epsilon, "A drift bound must be a nonnegative scalar and not NaN.")
    epsilon = eps_arr.astype(float)
    if epsilon.ndim != 0 or np.isnan(epsilon) or epsilon < 0:
        raise ValueError("A drift bound must be a nonnegative scalar and not NaN.")
    lo, hi, usable = log_visibility_intervals(count, n, alpha)
    ell_low = lo[..., 1, :] - hi[..., 0, :]
    ell_high = hi[..., 1, :] - lo[..., 0, :]
    lower = ell_low[..., :-1] - ell_high[..., 1:] - epsilon
    upper = ell_high[..., :-1] - ell_low[..., 1:] + epsilon
    in_one = one_rate_in_boxes(lower, upper)
    in_cone = cone_in_boxes(lower, upper)
    assert not np.any(usable & in_one & ~in_cone)
    rejected_kind = np.where(in_cone, "exclude_one_rate", "outside_cone")
    return np.where(usable, np.where(in_one, "retain", rejected_kind), "abstain")


def signed_distance(m):
    """Signed sup-norm distance from decreasing positive m to a one-rate curve."""
    arr = _as_real_array(m, "Expected three successive differences.").astype(float)
    if arr.shape != (3,):
        raise ValueError("Expected three successive differences.")
    a, b, c = arr
    if not (np.isfinite(a) and a > b > c > 0):
        raise ValueError("This formula is verified for finite a>b>c>0.")
    return (a*c-b*b)/(a+2*b+c)


def verify_boxes_and_distance():
    yes = [([0, 0, 0], [0, 0, 0]), ([1, 0, 0], [2, 0, 0]),
           ([1, 1, 1], [1, 1, 1]), ([10**10, 10**10, 10**10], [10**10, 10**10, 10**10]),
           ([.4, .2, .1], [.4, .2, .1]), ([1e-300, .5e-300, .25e-300], [1e-300, .5e-300, .25e-300]),
           ([1e300, .5e300, .25e300], [1e300, .5e300, .25e300]), ([-1, .5, 0], [1, 1, .25])]
    cone_only = [([.4, .2, .136], [.4, .2, .136]),
                 ([1.0, .4, .4], [1.0, .4, .4]),
                 ([.5, .2, .1], [.5, .2, .2]),
                 ([2e-300, 1e-300, 1e-300], [2e-300, 1e-300, 1e-300]),
                 ([2e300, 1e300, 1e300], [2e300, 1e300, 1e300])]
    outside = [([1, 1, 0], [1, 1, 0]),
               ([-2, 0, 0], [-1, 0, 0]),
               ([-2, -2, -2], [-1, -1, -1]),
               ([.2, .4, .1], [.3, .5, .2]),
               ([1.0, .1, .5], [2.0, .3, .8]),
               ([.2, .14641016, .05358984], [.2, .14641016, .05358984]),
               ([2e-300, 1.5e-300, 1e-300], [2e-300, 1.5e-300, 1e-300]),
               ([2e300, 1.5e300, 1e300], [2e300, 1.5e300, 1e300]),
               ([2.0, 0.0, 0.0], [1.0, 1.0, 1.0])]
    # [.5, .3, .3] is not one rate, yet lies in the closed cone (0.2 at q=0 plus 0.3 at q=1).
    cone_only.append(([.5, .3, .3], [.5, .3, .3]))
    for low, high in yes:
        assert one_rate_in_boxes(low, high) and cone_in_boxes(low, high)
    for low, high in cone_only:
        assert (not one_rate_in_boxes(low, high)) and cone_in_boxes(low, high)
    for low, high in outside:
        assert (not one_rate_in_boxes(low, high)) and (not cone_in_boxes(low, high))
    assert decision(np.full((2, 4), 50), 100, 0) == "abstain"
    assert decision(np.full((2, 4), 100), 100, 0) == "retain"
    p_two = probabilities([.2, .8], [.2, .2], 0.)
    p_sin = sinusoidal_probabilities(0.4, 0.)
    assert decision(np.rint(50_000_000 * p_two).astype(int), 50_000_000, .005) == "exclude_one_rate"
    assert decision(np.rint(50_000_000 * p_sin).astype(int), 50_000_000, .005) == "outside_cone"
    assert decision([[7682, 7961, 8966, 7462], [8393, 8666, 5797, 4996]],
                    9451, 0.6349846085996557) == "outside_cone"
    assert decision(np.empty((0, 2, 4), dtype=int), 100, .005).shape == (0,)
    assert decision(np.full((2, 4), _MAX_EXACT_INT, dtype=np.int64), _MAX_EXACT_INT, 0.) == "retain"
    for bad_call in (
        lambda: decision(np.full((2, 4), 10**17 + 1, dtype=np.int64), 1e17, 0.),
        lambda: decision(np.full((2, 4), (1 << 53) - 1, dtype=np.int64), 1 << 53, 0.),
        lambda: decision(np.ones((2, 4), dtype=bool), 2, 0.),
        lambda: decision(np.ones((2, 4), dtype=int), True, 0.),
        lambda: decision(np.ones((2, 4), dtype=int), 10, False),
    ):
        try:
            bad_call()
        except ValueError:
            pass
        else:
            raise AssertionError("Expected ValueError on invalid input.")

    rng = np.random.default_rng(203412)
    grid = np.arange(3)
    # Monotone constraint m0 >= m1 >= m2 >= 0 for convex SOC cross-check of cone_in_boxes:
    mono_matrix = np.array([[1., -1., 0.], [0., 1., -1.], [0., 0., 1.]])
    mono_con = LinearConstraint(mono_matrix, lb=0., ub=np.inf)
    # Check our two-parameter elimination against a generic LP on non-boundary
    # boxes, and check cone_in_boxes against convex second-order-cone optimization.
    for _ in range(250):
        low = rng.uniform(-.2, .6, 3)
        high = low + rng.uniform(.002, .3, 3)
        in_cone = bool(cone_in_boxes(low, high))
        # Check whether the convex polytope {m in [low, high] : m0 >= m1 >= m2 >= 0} is nonempty:
        lp_poly = linprog([0., 0., 0.], A_ub=-mono_matrix, b_ub=np.zeros(3),
                          bounds=list(zip(low, high)), method="highs")
        if not lp_poly.success:
            assert not in_cone
        else:
            # On m0, m2 >= 0, m0*m2 >= m1^2 iff sqrt(4*m1^2 + (m0-m2)^2) - (m0+m2) <= 0 (convex!).
            soc = minimize(lambda x: np.hypot(2*x[1], x[0]-x[2]) - (x[0]+x[2]),
                           lp_poly.x, bounds=list(zip(low, high)),
                           constraints=[mono_con], method="SLSQP",
                           options={"ftol": 1e-13, "maxiter": 300})
            if abs(soc.fun) > 1e-7:
                assert (soc.fun <= 0) == in_cone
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
        gains = 0.5 * np.array([e, -e, e, -e])
        np.testing.assert_allclose(gains[:-1] - gains[1:], [e, -e, e], atol=5e-16)
        assert np.isclose(np.max(np.abs(gains)), 0.5 * abs(e), atol=5e-16)
        def radius(q):
            v = q**grid
            return max(abs(m[i]*v[j]-m[j]*v[i])/(v[i]+v[j])
                       for i, j in ((0, 1), (0, 2), (1, 2)))
        optimum = minimize_scalar(radius, bounds=(1e-14, 1.), method="bounded",
                                  options={"xatol": 1e-15})
        assert abs(optimum.fun - abs(e)) < 2e-8
        assert one_rate_in_boxes(m-abs(e)-1e-10, m+abs(e)+1e-10)
        assert not one_rate_in_boxes(m-.99999*abs(e), m+.99999*abs(e))
        if e < 0:
            assert cone_in_boxes(m-abs(e)-1e-10, m+abs(e)+1e-10)
            assert not cone_in_boxes(m-.99999*abs(e), m+.99999*abs(e))
    print("Box boundaries, LP/SOC cross-checks, and 100 independent distance optimizations passed.")


def probabilities(q, w, drift):
    """Success probabilities when drift multiplies V_- at delays j=0 and j=2."""
    v = visibility(np.array(q), np.array(w))
    v[1, [0, 2]] *= np.exp(drift)
    assert np.all((v > 0) & (v < 1))
    return (1+v)/2


def sinusoidal_probabilities(modulation, drift):
    """Stationary Gaussian sinusoidal force K(s) = sigma_F^2 cos(omega s) control.

    Uses rectangular windows of duration h, delays g_j = (2 + j)h, and omega*h = pi/6.
    One-window phase variance W = modulation / 2 gives log-ratio modulation C = modulation,
    differences (C/2)*(1, sqrt(3)-1, 2-sqrt(3)), and D = (C^2/4)*(sqrt(3)-2) < 0.
    Drift multiplies V_- at delays j=0 and j=2 by exp(drift), matching probabilities().
    """
    one_window_var = 0.5 * modulation
    cos_lags = np.cos((3 + np.arange(4)) * np.pi / 6.0)
    common = np.array([1.0, 0.98, 0.96, 0.94]) * np.exp(-one_window_var)
    v = np.stack((0.90 * common * np.exp(-one_window_var * cos_lags),
                  0.86 * common * np.exp(+one_window_var * cos_lags)))
    v[1, [0, 2]] *= np.exp(drift)
    assert np.all((v > 0) & (v < 1))
    return (1+v)/2


def main():
    verify_boxes_and_distance()
    cases = [("one ideal", probabilities([.5], [.4], 0.)),
             ("one biased", probabilities([.5], [.4], .005)),
             ("two ideal", probabilities([.2, .8], [.2, .2], 0.)),
             ("two biased", probabilities([.2, .8], [.2, .2], -.005)),
             ("sinusoid ideal", sinusoidal_probabilities(0.4, 0.)),
             ("sinusoid biased", sinusoidal_probabilities(0.4, .005))]
    for name, p in (cases[1], cases[3]):
        n = 1_000_000
        total_runs = 100_000
        rng = np.random.default_rng(2839432)
        rejects = 0
        for _ in range(25):
            samples = rng.binomial(n, p, size=(4000, 2, 4))
            _, d, se = gap_statistic(2*samples/n-1, n)
            rejects += int(np.count_nonzero(d/se > norm.ppf(.95)))
        rate = rejects / total_runs
        mc_se = np.sqrt(rate * (1 - rate) / total_runs)
        print(f"Wald stress (V_- scaled at j=0,2): {name}, {rejects}/{total_runs} "
              f"({rate:.5f} +/- {mc_se:.5f}); seed 2839432 reinitialized per design.")

    # Per-design stream is reinitialized to obtain directly replayable settings.
    # Quantiles include all eight settings and epsilon is per successive log difference.
    repeats = 5000
    for n in (1_000_000, 10_000_000, 50_000_000):
        for name, p in cases:
            central = str(decision(np.rint(n*p).astype(int), n, .005))
            rng = np.random.default_rng(514237)
            counts = rng.binomial(n, p, size=(repeats, 2, 4))
            outcomes = decision(counts, n, .005)
            n_excl = int(np.count_nonzero(outcomes == "exclude_one_rate"))
            n_out = int(np.count_nonzero(outcomes == "outside_cone"))
            na = int(np.count_nonzero(outcomes == "abstain"))
            active = n_excl if n_excl >= n_out else n_out
            p_hat = active / repeats
            mc_se = np.sqrt(p_hat * (1 - p_hat) / repeats)
            print(f"Box rule: N={n} per setting, {name}, central={central}, "
                  f"exclude_one_rate {n_excl}/{repeats}, outside_cone {n_out}/{repeats}, "
                  f"abstained {na}/{repeats} (MC SE {mc_se:.4f}, seed 514237).")


if __name__ == "__main__":
    main()
