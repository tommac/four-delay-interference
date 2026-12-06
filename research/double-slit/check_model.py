"""Replay the ideal electron fringes and finite-memory interferometer calculation.

Run this file with Python 3, NumPy, SciPy and Matplotlib. The plotted curves
are model predictions. No experimental image or count data are used in the fit.
"""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.constants import c, electron_mass, elementary_charge, h
from scipy.integrate import quad


def plateaus(duration, memory):
    """Return the two exposures per squared separation for ideal plateaus."""
    u = -np.expm1(-duration / (2 * memory))
    same = duration - memory * u * (2 - u)
    swapped = same - 2 * memory * u**2
    return same, swapped


def exposure_by_quadrature(duration, memory, swap):
    """Integrate the normalized exponential covariance on four rectangles."""
    intervals = [(0, duration / 2, 1), (duration / 2, duration, -1 if swap else 1)]
    result = 0.0
    for a, b, sign_a in intervals:
        for lo, hi, sign_b in intervals:
            def integrate_lag(t):
                breaks = [t] if lo < t < hi else []
                return quad(
                    lambda s: np.exp(-abs(t - s) / memory) / (2 * memory),
                    lo, hi, points=breaks,
                )[0]

            result += sign_a * sign_b * quad(integrate_lag, a, b)[0]
    return result


def main():
    # Bach et al., New J. Phys. 15, 033018 (2013): published slit geometry
    # (62 nm width, 272 nm center-to-center spacing; arXiv:1210.6243v1 listed
    # nominal 50 nm and 280 nm, giving 0.1788 mrad and 0.9740).
    energy = 600 * elementary_charge
    wavelength = h * c / np.sqrt(energy * (energy + 2 * electron_mass * c**2))
    width = 62e-9
    separation = 272e-9
    spacing = wavelength / separation
    angle = np.linspace(-0.75e-3, 0.75e-3, 2001)
    envelope = np.sinc(width * angle / wavelength)**2
    fringe = envelope * (1 + np.cos(2 * np.pi * angle / spacing))

    # Check the angular formula against a direct Fourier integral of the slits.
    for theta in (0, spacing / 2, spacing, 1.3 * spacing, 2 * spacing):
        # Aperture coordinates are expressed in units of the slit separation.
        phase = 2 * np.pi * theta / spacing
        half_width = width / (2 * separation)
        amplitude = sum(
            quad(
                lambda x: np.exp(-1j * phase * x),
                center - half_width, center + half_width, complex_func=True,
            )[0]
            for center in (-0.5, 0.5)
        )
        direct_rate = abs(amplitude)**2 / (2 * (2 * half_width)**2)
        formula_rate = np.sinc(width * theta / wavelength)**2 * (1 + np.cos(phase))
        np.testing.assert_allclose(direct_rate, formula_rate, rtol=1e-12, atol=1e-13)

    for memory in (0.04, 0.3, 1.0, 5.0):
        expected = [exposure_by_quadrature(1.0, memory, swap) for swap in (False, True)]
        np.testing.assert_allclose(plateaus(1.0, memory), expected, rtol=1e-10, atol=1e-12)

    memory_ratio = np.logspace(-2, 1, 400)
    same, swapped = plateaus(1.0, memory_ratio)
    assert np.all((0 < swapped) & (swapped < same))
    # Retained contrast eta_sigma = V_sigma(0) / (c_sigma * B(0)) after calibrating
    # both the sign-specific readout gain c_sigma and zero-separation loss B(0).
    relative_visibility = 0.90
    echo_visibility = relative_visibility ** (swapped / same)
    same_at_one, swapped_at_one = plateaus(1.0, 1.0)
    echo_at_one = relative_visibility ** (swapped_at_one / same_at_one)

    # Kovachy et al. 2015 as modeled by Minar et al. 2016, eq. (2).
    # This ceiling assumes independent per-atom noise and multiplicative contrast loss.
    exposure = 0.8 * 0.54**2 * 1.04
    ceiling = -np.log(0.28) / exposure

    print(f"Electron wavelength: {wavelength * 1e12:.3f} pm")
    print(f"Published slit geometry (62 nm / 272 nm) angular fringe spacing: {spacing * 1e3:.4f} mrad")
    print(f"First dark fringe: {spacing * 500:.4f} mrad from center")
    print(f"Added singles at that angle: {np.sinc(width / (2 * separation))**2:.4f}")
    print(f"Echo eta_- at memory = duration, given calibrated eta_+ = 90%: {echo_at_one:.4%}")
    print(f"Short-memory rubidium ceiling under stated assumptions: {ceiling:.3f} m^-2 s^-1")

    fig, (ax, bx) = plt.subplots(1, 2, figsize=(10.8, 4.1), layout="constrained")
    blue = "#164c8a"
    orange = "#a43c0c"
    ax.plot(angle * 1e3, envelope, color=orange, linestyle="--", label="Add single-slit rates")
    ax.plot(angle * 1e3, fringe, color=blue, label="Coherent guiding field")
    ax.set(
        title="600 eV electron double slit",
        xlabel="Angle from center (mrad)",
        ylabel="Rate relative to added singles at center",
        ylim=(0, 2.15),
    )
    ax.legend(loc="lower left", framealpha=0.95)
    bx.semilogx(memory_ratio, echo_visibility * 100, color=blue, label="Arms swapped halfway")
    bx.axhline(relative_visibility * 100, color=orange, linestyle="--", label="No arm swap")
    bx.scatter(1.0, echo_at_one * 100, color=blue, zorder=3)
    bx.set(
        title="Proposed test with idealized arm paths",
        xlabel="Noise memory ÷ interferometer duration",
        ylabel="Force-retained contrast (%)",
        ylim=(89, 100.5),
    )
    bx.legend(loc="center left", frameon=False)
    for axis in (ax, bx):
        axis.grid(alpha=0.2)
        axis.spines[["top", "right"]].set_visible(False)
    fig.savefig(Path(__file__).with_name("double-slit-predictions.png"), dpi=180)


if __name__ == "__main__":
    main()
