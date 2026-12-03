"""
Estimate an Earth-equivalent surface-wave magnitude (Ms) for the runs'
source from their ground seismograms.

The source is a vertical force, not an earthquake, so it has no true
magnitude. This gives the magnitude of an Earth earthquake whose 20 s
surface waves would be as large, using the IASPEI Ms_20 formula:

    Ms = log10(A / T) + 1.66 log10(D) + 3.3

with A the zero-to-peak vertical ground displacement [um], T = 20 s and
D the distance [deg], valid for 20 <= D <= 160 deg and T of 18-22 s, so
only for the T20 runs. The displacement is the integral of the ?XZ
velocity seismogram. A station is skipped if its peak comes in the last
PEAK_MARGIN_S of the record, i.e. before the surface waves have arrived.

The formula's distance term was fitted to Earth (its size and
attenuation), so on Venus the result is only a rough guide. Amplitudes
scale with the SOURCE factor: 10x the force adds 1 to Ms.

Needs numpy only:
    python estimate_source_magnitude.py
"""
import glob
import os

import numpy as np

RUNS = {"V5-Th, solid inner core": "runs/venus_IC2500_T20/air_icsolid",
        "V1-Tc, liquid core": "runs/venus_V1Tc_T20/air_V1Tc"}
DISTANCES = range(20, 95, 5)     # degrees; the T20 records end ~2900 s,
                                 # before the surface waves reach ~100 deg
PERIOD_S = 20.0                  # T in the Ms formula
PEAK_MARGIN_S = 100.0


def displacement(path):
    """
    Read a velocity seismogram and integrate it to displacement.

    :type path: str
    :param path: SPECFEM2D ASCII velocity seismogram
    :rtype: tuple of numpy.ndarray
    :return: (time_s, displacement_m), with the linear drift from the
        integration removed
    """
    a = np.loadtxt(path)
    t, v = a[:, 0], a[:, 1]
    u = np.concatenate([[0.0], np.cumsum(0.5 * (v[1:] + v[:-1])
                                         * np.diff(t))])
    return t, u - np.linspace(u[0], u[-1], len(u))


def ms20(amp_um, dist_deg):
    """
    IASPEI surface-wave magnitude Ms_20.

    :type amp_um: float
    :param amp_um: zero-to-peak vertical displacement [um]
    :type dist_deg: float
    :param dist_deg: distance [deg]
    :rtype: float
    :return: Ms
    """
    return np.log10(amp_um / PERIOD_S) + 1.66 * np.log10(dist_deg) + 3.3


def main():
    """Print Ms per station and its mean for each run."""
    for label, case_dir in RUNS.items():
        print(f"\n{label}  ({case_dir})")
        print(f"{'dist':>6} {'peak u (um)':>12} {'at t (s)':>9} {'Ms':>6}")
        values = []
        for dist in DISTANCES:
            found = glob.glob(os.path.join(
                case_dir, "OUTPUT_FILES", f"VE.G{dist:03d}.?XZ.semv"))
            if not found:
                continue
            t, u = displacement(found[0])
            i = int(np.argmax(np.abs(u)))
            amp_um = abs(u[i]) * 1e6
            if t[i] > t[-1] - PEAK_MARGIN_S:
                print(f"{dist:>6} {amp_um:>12.2e} {t[i]:>9.0f}   skipped "
                      "(peak at the end of the record)")
                continue
            m = ms20(amp_um, dist)
            values.append(m)
            print(f"{dist:>6} {amp_um:>12.2e} {t[i]:>9.0f} {m:>6.2f}")
        if values:
            print(f"mean Ms = {np.mean(values):.2f}  (range "
                  f"{min(values):.2f} to {max(values):.2f}, "
                  f"{len(values)} stations)")
        else:
            print("no seismograms found")


if __name__ == "__main__":
    main()
