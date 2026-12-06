"""Recompute the manuscript figures, image scores and four-gap design study."""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import dblquad, quad
from scipy.optimize import minimize
from scipy.special import logsumexp
from scipy.stats import norm


HERE = Path(__file__).resolve().parent
BLUE, RED, GRAY = "#174b78", "#a64423", "#5c6469"


def image_models(train):
    """Fit a smooth envelope and its sinusoidally modulated extension to one band."""
    # 880 one-pixel bins starting at x=10. Rates are conditioned on the band total.
    x = np.arange(10.5, 890)
    t = (x - 450) / 880
    u = 2 * t

    def log_rates_and_derivatives(params):
        log_rates = params[0] * u + params[1] * u**2
        derivatives = [u, u**2]
        if len(params) == 5:
            vis, freq, phase = params[2:]
            angle = 2 * np.pi * freq * t + phase
            co, si = np.cos(angle), np.sin(angle)
            mod = 1 + vis * co
            log_rates += np.log(mod)
            derivatives.extend((co / mod, -vis * si * 2 * np.pi * t / mod, -vis * si / mod))
        return log_rates - logsumexp(log_rates), np.asarray(derivatives)

    def objective(params):
        log_p, derivatives = log_rates_and_derivatives(params)
        residual = train.sum() * np.exp(log_p) - train
        return -train @ log_p, derivatives @ residual

    bounds = [(-8, 8), (-8, 8)]
    smooth = minimize(objective, [0., 0.], jac=True, bounds=bounds)
    assert smooth.success
    starts = []
    for freq in np.linspace(3, 8, 16):
        phase = -np.angle(train @ np.exp(2j * np.pi * freq * t))
        starts.append([*smooth.x, 0.4, freq, phase])
    fits = [minimize(objective, start, jac=True, method="L-BFGS-B",
                     bounds=bounds + [(0, 0.99), (3, 8), (None, None)],
                     options={"ftol": 1e-13, "gtol": 1e-8}) for start in starts]
    best = min((fit for fit in fits if fit.success), key=lambda fit: fit.fun)
    return log_rates_and_derivatives(smooth.x)[0], log_rates_and_derivatives(best.x)[0], best.x


def electron_check():
    data = np.genfromtxt(HERE / "bach-3d-centers.csv", delimiter=",", names=True)
    for threshold in (55, 80, 110):
        points = data[data["threshold"] == threshold]
        counts = [np.histogram(points["x_px"][rows], bins=np.arange(10, 891))[0]
                  for rows in (points["y_px"] < 200, points["y_px"] >= 200)]
        train, test = counts
        null, fringe, params = image_models(train)
        improvement = test @ (fringe - null)
        print(f"threshold {threshold:3d}: upper {train.sum()}, lower {test.sum()}, "
              f"period {880 / params[3]:.3f} px, fitted modulation {params[2]:.4f}, "
              f"held-out gain {improvement:.3f} nats ({improvement/test.sum():.4f} per spot)")
        if threshold == 80:
            _, _, lower_fit = image_models(test)
            print(f"Lower-band refit, descriptive only: period {880/lower_fit[3]:.3f} px, "
                  f"modulation {lower_fit[2]:.4f}")
            fig, axes = plt.subplots(1, 2, figsize=(7.25, 2.38), sharey=True, layout="constrained")
            x = np.arange(20, 890, 20)
            for ax, band, title in zip(axes, (train, test), ("Upper band · fit", "Lower band · prediction")):
                ax.bar(x, band.reshape(-1, 20).sum(1), width=19.5, color="#cbd2cf", label="Resolved spots")
                for log_p, color, label, style in [(null, RED, "Smooth", "--"), (fringe, BLUE, "Fringes", "-")]:
                    ax.plot(x, np.exp(log_p).reshape(-1, 20).sum(1) * band.sum(),
                            color=color, lw=1.6, ls=style, label=label)
                ax.set(title=title, xlabel="Horizontal position (figure pixels)", xlim=(10, 890))
                ax.spines[["top", "right"]].set_visible(False)
            axes[0].set_ylabel("Components per 20 pixels")
            axes[1].legend(fontsize=7, frameon=False, loc="upper right")
            fig.savefig(HERE / "electron-profile.pdf")
            plt.close(fig)


def visibility(q, weights):
    """Unit-duration rectangular lobes and unit gap step. q=exp(-rate)."""
    amplitude = weights / (1 - q)
    rate = -np.log(q)
    log_ratio = amplitude @ (q[:, None] ** np.arange(4))
    # Two identical windows give a common exponent equal to one-window phase variance.
    self_term = np.sum(amplitude * (rate - 1 + q) / (1 - q)**2)
    common = np.array([1, .98, .96, .94]) * np.exp(-self_term)
    return np.stack((0.90 * common * np.exp(-log_ratio / 2),
                     0.86 * common * np.exp(+log_ratio / 2)))


def gap_statistic(contrasts, trials):
    logs = np.log(contrasts[..., 1, :] / contrasts[..., 0, :])
    m = logs[..., :-1] - logs[..., 1:]
    m0, m1, m2 = np.moveaxis(m, -1, 0)
    det = m0 * m2 - m1**2
    gradient = np.stack((m2, -m2 - 2*m1, m0 + 2*m1, -m0), axis=-1)
    var_log = np.sum((1 / contrasts**2 - 1) / trials, axis=-2)
    return m, det, np.sqrt(np.sum(gradient**2 * var_log, axis=-1))


def verify_windows():
    """Compare phase variances by direct integration for unequal, nonrectangular windows."""
    f = lambda u: np.sin(np.pi * u)**2
    k = lambda v: v * (1.4-v)
    rates, powers = np.array([0.4, 2.1]), np.array([0.6, 1.3])
    covariance = lambda lag: powers @ np.exp(-rates * abs(lag))
    direct, factored = [], []
    for g in (0.1, 0.6, 1.1, 1.6):
        cross = dblquad(lambda v,u: f(u)*k(v)*covariance(1+g+v-u), 0, 1, 0, 1.4)[0]
        direct.append(2*cross)
        amplitude = [2*p*quad(lambda u: f(u)*np.exp(-r*(1-u)), 0, 1)[0]
                     *quad(lambda v: k(v)*np.exp(-r*v), 0, 1.4)[0] for r,p in zip(rates, powers)]
        factored.append(np.dot(amplitude, np.exp(-rates*g)))
    np.testing.assert_allclose(direct, factored, atol=1e-12, rtol=1e-12)
    m = -np.diff(direct)
    assert m[0]*m[2] > m[1]**2

    # A stationary oscillatory covariance has a negative determinant even
    # though its three measured differences are positive and decreasing.
    omega = np.pi / 6
    amplitude = 2 * np.sinc(omega / (2*np.pi))**2
    ratios = [2*dblquad(lambda v,u: np.cos(omega*(1+g+v-u)), 0, 1, 0, 1)[0]
              for g in (2, 3, 4, 5)]
    diffs = -np.diff(ratios) / amplitude
    np.testing.assert_allclose(diffs, np.array([1, np.sqrt(3)-1, 2-np.sqrt(3)])/2)
    det = diffs[0]*diffs[2] - diffs[1]**2
    np.testing.assert_allclose(det, (np.sqrt(3)-2)/4)
    print(f"Sinusoidal control by direct integration: D / C^2 = {det:.8f}")


def design_check():
    verify_windows()
    n, replicates = 1_000_000, 20_000
    rng = np.random.default_rng(12052026)
    fig, (ax,bx) = plt.subplots(1, 2, figsize=(7.25, 2.48), layout="constrained")
    t = np.linspace(0, 3, 200)
    for q, weights, title, color, style in [
        (np.array([.5]), np.array([.4]), "One rate", BLUE, "--"),
        (np.array([.2, .8]), np.array([.2, .2]), "Two rates", RED, "-"),
    ]:
        v = visibility(q, weights)
        m, det, se = gap_statistic(v, n)
        predicted_m = weights @ (q[:,None]**np.arange(3))
        np.testing.assert_allclose(m, predicted_m, rtol=1e-12)
        true_var = (weights/weights.sum()) @ (q - m[1]/m[0])**2
        np.testing.assert_allclose(det/m[0]**2, true_var, atol=1e-14)
        # Counts at two opposite, known fringe extrema pooled by complementing the
        # negative extremum. n is the total particle count per sign per gap.
        sampled = 2*rng.binomial(n, (1+v)/2, size=(replicates, 2, 4))/n - 1
        _, sampled_det, sampled_se = gap_statistic(sampled, n)
        reject_count = int(np.count_nonzero(sampled_det / sampled_se > norm.ppf(.95)))
        rejected = reject_count / replicates
        mc_se = np.sqrt(rejected * (1 - rejected) / replicates)
        print(f"{title}: m={m}, D={det:.6f}, ideal SE={se:.6f}, "
              f"median D={np.median(sampled_det):.6f}, empirical SD={sampled_det.std(ddof=1):.6f}, "
              f"one-sided rejection={reject_count}/{replicates} ({rejected:.4f} +/- {mc_se:.4f})")
        # Plot physical log ratios with their arbitrary common vertical offset removed.
        theory = (weights/(1-q)) @ (q[:,None] ** t)
        ax.plot(t, theory-theory[0], color=color, ls=style, lw=1.7, label=title)
        ell = np.log(v[1]/v[0])
        ax.scatter(np.arange(4), ell-ell[0], s=14, color=color)
        bx.hist(sampled_det, bins=np.linspace(-.025,.046,72), density=True, histtype="step",
                color=color, lw=1.5, ls=style, label=title)
    ax.set(xlabel="Gap in units of the delay step", ylabel="Log ratio relative to first gap",
           title="Matched first two differences", xticks=[0,1,2,3])
    bx.set(xlabel="Estimated determinant", ylabel="Probability density", title="Simulated counting uncertainty")
    bx.axvline(0, color=GRAY, lw=.7)
    bx.legend(loc="upper right", frameon=False, fontsize=8)
    for axis in (ax,bx):
        axis.spines[["top", "right"]].set_visible(False)
    fig.savefig(HERE / "gap-signature.pdf")
    plt.close(fig)


if __name__ == "__main__":
    plt.rcParams.update({"font.size": 8.2, "axes.titlesize": 9.4, "pdf.fonttype": 42})
    electron_check()
    design_check()
