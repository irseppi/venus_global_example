"""
Plot the runs with atmosphere at the ground stations: V5-Th with a solid
inner core vs. V1-Tc with a liquid core, with TauP travel times of every
phase in TauP's "ttall" list for both models.

Same traces as taup_ic_compare.py: V5-Th run in red, V1-Tc run in black
(dashed), vertical velocity (local up, rotated from ?XX and ?XZ; see
read_local_vertical), each station scaled to the larger peak of the two
runs there; that peak (m/s) is written at the right of each trace.

TauP ticks: the earliest arrival of each ttall phase that exists at a
station, V5-Th as solid lines, V1-Tc as dotted lines. Each phase name has
its own color, shared by both models; the legend below the plot lists
every phase that arrives in either model. The two models also differ in
the mantle and CMB radius (3183.3 vs 3352.75 km), not only in the inner
core. The TauP models are built from each run's own DATA/venus_model.txt,
so they match what SPECFEM used. Missing seismograms are skipped.

Run with a Python that has obspy, numpy and matplotlib:
    conda activate venus
    python taup_ic_compare_all_phases.py
"""
import numpy as np
from matplotlib import pyplot as plt

from taup_ic_compare import (EVENT_DEPTH_KM, NAMES, PERIOD, RUNS, SPACING,
                             build_taup, read_ground_traces)

PHASES = ["ttall"]               # TauP's full phase list
FIGURE = f"ic_compare_all_phases_{PERIOD}.png"


def first_arrivals(model, dist):
    """
    Earliest arrival time of each phase in PHASES.

    :type model: obspy.taup.TauPyModel
    :param model: TauP model
    :type dist: float
    :param dist: distance [deg]
    :rtype: dict
    :return: {phase name: time [s]}
    """
    out = {}
    for a in model.get_travel_times(source_depth_in_km=EVENT_DEPTH_KM,
                                    distance_in_degree=dist,
                                    phase_list=PHASES):
        out[a.name] = min(a.time, out.get(a.name, a.time))
    return out


def phase_colors(names):
    """
    Give each phase name its own color from the 60 colors of matplotlib's
    tab20, tab20b and tab20c maps (cycled if there are more phases).

    :type names: list of str
    :param names: phase names, in legend order
    :rtype: dict
    :return: {phase name: RGBA color}
    """
    palette = [plt.get_cmap(m)(i) for m in ("tab20", "tab20b", "tab20c")
               for i in range(20)]
    return {ph: palette[i % len(palette)] for i, ph in enumerate(names)}


def main():
    """Read both runs, build both TauP models and plot."""
    traces, models = {}, {}
    for key, case_dir in RUNS.items():
        traces[key] = read_ground_traces(case_dir)
        print(f"{case_dir}: {len(traces[key])} ground seismograms")
        if traces[key]:
            models[key] = build_taup(case_dir, NAMES[key])
    dists = sorted(set(traces["solid"]) | set(traces["liquid"]))
    if not dists:
        print("no seismograms found")
        return

    # arrivals first, so every phase gets a color before plotting;
    # phases are ordered by their earliest time at any station
    arrivals = {key: {d: first_arrivals(m, d) for d in dists}
                for key, m in models.items()}
    earliest = {}
    for per_dist in arrivals.values():
        for arr in per_dist.values():
            for ph, ta in arr.items():
                earliest[ph] = min(ta, earliest.get(ph, ta))
    order = sorted(earliest, key=earliest.get)
    colors = phase_colors(order)
    print(f"{len(order)} phases: {' '.join(order)}")

    style = {"solid": dict(color="r", ls="-"),
             "liquid": dict(color="k", ls="--")}
    half = 0.4 * SPACING
    fig, ax = plt.subplots(figsize=(8, 11))
    t_max = 0.0
    for dist in dists:
        # one scale per station, shared by both runs: the larger peak of
        # the two fills 90% of the spacing; that peak is written on the
        # trace (in m/s) so amplitudes can be read off
        peak = max(np.abs(traces[key][dist][1]).max() for key in RUNS
                   if dist in traces[key])
        scale = 0.9 * SPACING / max(peak, 1e-30)
        ax.text(1.01, dist, f"{peak:.1e}",
                transform=ax.get_yaxis_transform(), fontsize=6,
                va="center", ha="left", clip_on=False)
        for key in RUNS:
            if dist in traces[key]:
                t, y = traces[key][dist]
                ax.plot(t, y * scale + dist, lw=0.7, **style[key])
                t_max = max(t_max, t[-1])
        for key, ls in (("solid", "-"), ("liquid", ":")):
            for ph, ta in arrivals.get(key, {}).get(dist, {}).items():
                ax.vlines(ta, dist - half, dist + half, colors=[colors[ph]],
                          linestyles=ls, lw=0.8, zorder=100)

    # legend: one solid line per phase, in order of first arrival
    handles = [plt.Line2D([], [], color=colors[ph], lw=1.5) for ph in order]
    ax.legend(handles, order, loc="upper center",
              bbox_to_anchor=(0.5, -0.07), ncol=6, fontsize=7,
              framealpha=0.9, title="TauP ttall phases (earliest arrival)",
              title_fontsize=8)
    ax.set_title("Vertical Velocity: Solid Inner Core (red) vs "
                 "Liquid Inner Core (black)\nTauP: Solid —, Liquid ···",
                 fontsize=10)
    ax.set_xlabel("Time (s)")
    ax.set_ylabel("Distance (degrees)")
    ax.text(1.01, 1.0, "peak\n(m/s)", transform=ax.transAxes, fontsize=6,
            va="bottom", ha="left")
    ax.set_xlim(0, t_max)
    ax.set_ylim(0, 180)
    fig.tight_layout()
    fig.savefig(FIGURE, dpi=150, bbox_inches="tight")
    print(f"wrote {FIGURE}")
    plt.show()


if __name__ == "__main__":
    main()
