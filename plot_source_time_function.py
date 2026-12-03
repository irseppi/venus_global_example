"""
Plot the source time function of the runs and its amplitude spectrum.

Every run uses a vertical point force with a Ricker wavelet (second
derivative of a Gaussian), as SPECFEM2D defines it:

    F(t) = factor * (1 - 2 a tau^2) exp(-a tau^2),  a = (pi f0)^2,

with tau = t - t0 and t0 = 1.2 / f0, so the peak force (= factor, in N)
is at t = 0 of the seismograms. f0 and factor are read from each run's
DATA/SOURCE. In AXISYM mode SPECFEM2D divides the force by 2 pi so that
factor is a true 3-D point force.

    python plot_source_time_function.py
"""
import os

import numpy as np
from matplotlib import pyplot as plt

# label -> run folder; the T20 and T60 runs differ only in f0
RUNS = {"T20": "runs/venus_IC2500_T20/air_icsolid",
        "T60": "runs/venus_IC2500_T60/air_icsolid"}
COLORS = {"T20": "r", "T60": "k"}
T_HALF_S = 400.0                 # time axis: -T_HALF_S to T_HALF_S
F_MAX_HZ = 0.08                  # frequency axis: 0 to F_MAX_HZ
FIGURE = "source_time_function.png"


def read_source(case_dir):
    """
    Read f0 and factor from a run's DATA/SOURCE.

    :type case_dir: str
    :param case_dir: run folder
    :rtype: tuple of float
    :return: (f0 [Hz], factor [N])
    """
    values = {}
    with open(os.path.join(case_dir, "DATA", "SOURCE")) as f:
        for line in f:
            parts = line.split("#")[0].split("=")
            if len(parts) == 2:
                values[parts[0].strip()] = parts[1].strip()
    return float(values["f0"]), float(values["factor"])


def ricker(t, f0):
    """
    SPECFEM2D's Ricker wavelet, peak 1 at t = 0.

    :type t: numpy.ndarray
    :param t: time relative to the peak [s]
    :type f0: float
    :param f0: dominant frequency [Hz]
    :rtype: numpy.ndarray
    :return: wavelet
    """
    a = (np.pi * f0) ** 2
    return (1.0 - 2.0 * a * t ** 2) * np.exp(-a * t ** 2)


def ricker_spectrum(f, f0):
    """
    Amplitude spectrum of the Ricker wavelet, normalized to 1 at f0.

    :type f: numpy.ndarray
    :param f: frequency [Hz]
    :type f0: float
    :param f0: dominant frequency [Hz]
    :rtype: numpy.ndarray
    :return: normalized amplitude
    """
    return (f / f0) ** 2 * np.exp(1.0 - (f / f0) ** 2)


def main():
    """Plot the force against time and its spectrum for each run."""
    t = np.linspace(-T_HALF_S, T_HALF_S, 8001)
    f = np.linspace(0.0, F_MAX_HZ, 801)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 3.8))
    factors = set()
    for label, case_dir in RUNS.items():
        if not os.path.exists(os.path.join(case_dir, "DATA", "SOURCE")):
            print(f"{case_dir}: no DATA/SOURCE, skipped")
            continue
        f0, factor = read_source(case_dir)
        factors.add(factor)
        name = f"{label} runs, f0 = {f0:.2g} Hz"
        ax1.plot(t, factor * ricker(t, f0), color=COLORS[label],
                 label=name)
        ax2.plot(f, ricker_spectrum(f, f0), color=COLORS[label],
                 label=name)
    peak = ", ".join(f"{p:.0e} N" for p in sorted(factors))
    ax1.axhline(0, color="0.7", lw=0.6)
    ax1.set_xlabel("Time in the seismograms (s)")
    ax1.set_ylabel("Vertical force (N)")
    ax1.set_title(f"Source time function (Ricker), peak {peak}",
                  fontsize=10)
    ax2.set_xlabel("Frequency (Hz)")
    ax2.set_ylabel("Amplitude spectrum (normalized)")
    ax2.set_title("Spectrum: peaks at f0, zero at 0 Hz", fontsize=10)
    for ax in (ax1, ax2):
        ax.legend(fontsize=8)
        ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(FIGURE, dpi=150)
    print(f"wrote {FIGURE}")
    plt.show()


if __name__ == "__main__":
    main()
