"""
Make the AGU26 poster figures (Figs 2-7) with transparent backgrounds,
sized for the poster layout, in poster_figures/.

Reuses the readers of plot_ic_models.py, taup_ic_compare.py,
taup_ic_compare_select.py, plot_far_ground_vs_air.py and
plot_density_cross_section.py; the stand-alone scripts are unchanged.
Poster changes from those scripts:
    Figs 3-4  liquid core as a solid black line behind a thinner red
              solid-core line (no dashed traces)
    Fig 6     both models as one disk (solid core left, liquid right)
              with the source and the Fig 5 stations marked, and the
              element edges of a coarse (MULTIPLICATION_FACTOR = 2) mesh
              with the same layout as the 20 s runs (COARSE_MESH)
    Fig 7     atmosphere with the T20 mesh element edges, the sponge
              (dashed, 70 km) and the ground and 60 km stations

Run with a Python that has obspy, pandas, numpy and matplotlib:
    conda activate venus
    python make_poster_figures.py
"""
import os

import numpy as np
import pandas as pd
from matplotlib import pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import LogNorm
from matplotlib.patches import Rectangle

import plot_density_cross_section as pdc
import plot_far_ground_vs_air as pfa
import plot_ic_models as pim
import taup_ic_compare as tic
import taup_ic_compare_select as tis

OUT_DIR = "poster_figures"
DPI = 300
MESH_RUN = "runs/venus_IC2500_T20/air_icsolid"
STATION_DEG = [10, 60, 175]       # the Fig 4 and Fig 5 distances
AIR_ALT_KM = 60
SPONGE_KM = 70
# coarse meshes for drawing Fig 6: made with make_venus_run.py from
# venus_config_inner_core_T20.py and venus_config_v1tc_T20.py with
# MULTIPLICATION_FACTOR = 2 (m = 1 is too coarse for the mesher), then the
# mesher; only MESH/Nodes_ and Mesh_AK135F_NO_MUD are kept
COARSE_MESH = {"solid": "poster_figures/mesh_m2/solid",
               "liquid": "poster_figures/mesh_m2/liquid"}
SOLID_STYLE = dict(color="#d62728", lw=0.55, zorder=3)
LIQUID_STYLE = dict(color="k", lw=1.1, zorder=2)

plt.rcParams.update({"font.size": 9, "axes.titlesize": 9,
                     "axes.labelsize": 9, "legend.fontsize": 7,
                     "savefig.transparent": True})


def save(fig, name):
    """
    Save a figure to OUT_DIR with a transparent background.

    :type fig: matplotlib.figure.Figure
    :param fig: figure
    :type name: str
    :param name: file name
    """
    os.makedirs(OUT_DIR, exist_ok=True)
    path = os.path.join(OUT_DIR, name)
    fig.savefig(path, dpi=DPI, transparent=True)
    plt.close(fig)
    print(f"wrote {path}")


def fig2_models():
    """Vp, Vs and density against radius for both interior models."""
    styles = [dict(color="#d62728", ls="-", lw=1.5),
              dict(color="k", ls="--", lw=1.5)]
    fig, axes = plt.subplots(1, 3, figsize=(6.1, 3.5), sharey=True)
    for (label, case_dir), style in zip(pim.RUNS.items(), styles):
        if label == "Liquid Inner Core":
            label = "Liquid core"
        else:
            label = "Solid inner core"
        r, vp, vs, rho = pim.read_model(case_dir)
        for ax, v in zip(axes, (vp, vs, rho)):
            ax.plot(v, r, label=label, **style)
    names = ("$V_P$ (km/s)", "$V_S$ (km/s)", "Density (g/cm$^3$)")
    for ax, name in zip(axes, names):
        ax.set_xlabel(name)
        ax.grid(alpha=0.3)
    axes[0].set_ylabel("Radius (km)")
    axes[0].set_ylim(0, max(r))
    axes[1].legend(*axes[0].get_legend_handles_labels(),
                   loc="lower right", fontsize=7, frameon=False)
    fig.tight_layout(w_pad=0.6)
    save(fig, "fig2_models.png")


def fig3_record_section(traces, models):
    """
    Record section of both runs at every ground station.

    :type traces: dict
    :param traces: {'solid'/'liquid': {dist: (t, v)}}
    :type models: dict
    :param models: {'solid'/'liquid': TauPyModel}
    """
    colors = {"P": "#1f77b4", "PKiKP": "#ff7f0e", "PKIKP": "#2ca02c",
              "PKP": "#c727d6", "S": "#9467bd", "SKIKS": "#17becf"}
    dists = sorted(set(traces["solid"]) | set(traces["liquid"]))
    half = 0.4 * tic.SPACING
    fig, ax = plt.subplots(figsize=(7.9, 5.4))
    labeled, t_max = set(), 0.0
    for dist in dists:
        peak = max(np.abs(traces[k][dist][1]).max() for k in traces
                   if dist in traces[k])
        scale = 0.9 * tic.SPACING / max(peak, 1e-30)
        ax.text(1.005, dist, f"{peak:.1e}", fontsize=5.5, va="center",
                ha="left", transform=ax.get_yaxis_transform())
        for key, style in (("liquid", LIQUID_STYLE), ("solid", SOLID_STYLE)):
            if dist in traces[key]:
                t, y = traces[key][dist]
                ax.plot(t, y * scale + dist, **style)
                t_max = max(t_max, t[-1])
        for key, ls in (("solid", "-"), ("liquid", ":")):
            for ph, ta in tic.first_arrivals(models[key], dist).items():
                ax.vlines(ta, dist - half, dist + half, colors=colors[ph],
                          linestyles=ls, lw=1.0, zorder=100,
                          label=None if ph in labeled else ph)
                labeled.add(ph)
    ax.plot([], [], label="Solid inner core", **SOLID_STYLE)
    ax.plot([], [], label="Liquid core", **LIQUID_STYLE)
    ax.set_xlabel("Time (s)")
    ax.set_ylabel("Distance from source (degrees)")
    ax.text(1.005, 1.0, "peak\n(m/s)", transform=ax.transAxes,
            fontsize=5.5, va="bottom", ha="left")
    ax.set_xlim(0, t_max)
    ax.set_ylim(0, 180)
    ax.set_yticks(range(0, 181, 30))
    ax.legend(loc="lower right", ncol=2, fontsize=7, framealpha=0.85)
    fig.tight_layout()
    save(fig, "fig3_record_section.png")


def fig4_selected(traces, models):
    """
    The STATION_DEG traces of both runs, evenly spaced, with every
    single-pass core phase from TauP.

    :type traces: dict
    :param traces: {'solid'/'liquid': {dist: (t, v)}}
    :type models: dict
    :param models: {'solid'/'liquid': TauPyModel}
    """
    colors = {ph: plt.cm.tab20(i % 20) for i, ph in enumerate(tis.PHASES)}
    fig, ax = plt.subplots(figsize=(7.9, 2.7))
    labeled, t_max = set(), 0.0
    for pos, dist in enumerate(STATION_DEG):
        peak = max(np.abs(traces[k][dist][1]).max() for k in traces)
        scale = tis.FILL / peak
        ax.text(1.005, pos, f"{peak:.1e}", fontsize=6, va="center",
                ha="left", transform=ax.get_yaxis_transform())
        for key, style in (("liquid", LIQUID_STYLE), ("solid", SOLID_STYLE)):
            t, y = traces[key][dist]
            ax.plot(t, y * scale + pos, **style)
            t_max = max(t_max, t[-1])
        for key, ls in (("solid", "-"), ("liquid", ":")):
            for ph, ta in tis.first_arrivals(models[key], dist).items():
                ax.vlines(ta, pos - tis.TICK_HALF, pos + tis.TICK_HALF,
                          colors=colors[ph], linestyles=ls, lw=1.0,
                          zorder=100, label=None if ph in labeled else ph)
                labeled.add(ph)
    ax.set_xlabel("Time (s)")
    ax.set_ylabel("Distance (degrees)")
    ax.set_yticks(range(len(STATION_DEG)), [f"{d}" for d in STATION_DEG])
    ax.set_xlim(0, t_max)
    ax.set_ylim(-tis.FILL - 0.1, len(STATION_DEG) - 1 + tis.FILL + 0.1)
    ax.text(1.005, 1.0, "peak\n(m/s)", transform=ax.transAxes, fontsize=6,
            va="bottom", ha="left")
    handles, names = ax.get_legend_handles_labels()
    order = sorted(range(len(names)),
                   key=lambda i: tis.PHASES.index(names[i]))
    ax.legend([handles[i] for i in order], [names[i] for i in order],
              loc="upper left", fontsize=6, framealpha=0.85, ncol=4)
    fig.tight_layout()
    save(fig, "fig4_selected_traces.png")


def fig5_ground_vs_air(model):
    """
    Ground vertical velocity and pressure at AIR_ALT_KM for each
    STATION_DEG distance; one equal-size figure each.

    :type model: obspy.taup.TauPyModel
    :param model: TauP model of the solid inner-core run
    """
    run = tic.RUNS["solid"]
    air = pfa.read_air(run)
    colors = {ph: plt.cm.tab10(i) for i, ph in enumerate(pfa.PHASES)}
    out = os.path.join(run, "OUTPUT_FILES")
    for dist in STATION_DEG:
        z_path = [p for p in os.listdir(out)
                  if p.startswith(f"VE.G{dist:03d}.") and
                  p.endswith("XZ.semv")][0]
        t_g, ground = tic.read_local_vertical(os.path.join(out, z_path),
                                              dist)
        t_a, press = pfa.read_sem(os.path.join(
            out, f"VE.A{dist:03d}H{AIR_ALT_KM:03d}.PRE.semp"))
        fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(4.0, 2.45),
                                       sharex=True)
        ax1.plot(t_g, ground, color="k", lw=0.6)
        ax2.plot(t_a, press, color="#1f4e9c", lw=0.6)
        ax1.set_title(f"{dist}° from the source", fontsize=8)
        ax1.set_ylabel("Ground\n$V_z$ (m/s)", fontsize=7)
        ax2.set_ylabel(f"Pressure at\n{AIR_ALT_KM} km (Pa)", fontsize=7)
        ax2.set_xlabel("Time (s)", fontsize=7)
        ax2.set_xlim(0, max(t_g[-1], t_a[-1]))
        arrivals = {}
        for a in model.get_travel_times(
                source_depth_in_km=pfa.EVENT_DEPTH_KM,
                distance_in_degree=dist, phase_list=pfa.PHASES):
            if a.name not in arrivals or a.time < arrivals[a.name][0]:
                arrivals[a.name] = (a.time, a.time + pfa.air_delay(
                    air, AIR_ALT_KM, a.ray_param))
        for ph, (tg, ta) in sorted(arrivals.items(), key=lambda kv: kv[1]):
            ax1.axvline(tg, color=colors[ph], lw=0.9, ls="--", label=ph)
            ax2.axvline(ta, color=colors[ph], lw=0.9, ls="--")
        if arrivals:
            ax1.legend(loc="upper right" if dist < 40 else "upper left",
                       fontsize=5.5, framealpha=0.85, ncol=2,
                       handlelength=1.5)
        for ax in (ax1, ax2):
            ax.grid(alpha=0.3)
            ax.tick_params(labelsize=6.5)
            ax.yaxis.get_offset_text().set_fontsize(6.5)
        fig.tight_layout(h_pad=0.3)
        fig.align_ylabels((ax1, ax2))
        save(fig, f"fig5_ground_vs_air_{dist}deg.png")


def read_mesh_edges(mesh_dir):
    """
    Corner coordinates of every element of a mesh.

    :type mesh_dir: str
    :param mesh_dir: folder with Nodes_ and Mesh_AK135F_NO_MUD
    :rtype: numpy.ndarray
    :return: (n_elements, 5, 2) closed corner outlines [km], x = distance
        from the axis, y = along the axis (source side up)
    """
    nodes = pd.read_csv(os.path.join(mesh_dir, "Nodes_AK135F_NO_MUD"),
                        sep=r"\s+", skiprows=1, header=None,
                        dtype=float).to_numpy() / 1e3
    elems = pd.read_csv(os.path.join(mesh_dir, "Mesh_AK135F_NO_MUD"),
                        sep=r"\s+", skiprows=1, header=None,
                        usecols=[0, 1, 2, 3], dtype=np.int64).to_numpy() - 1
    quads = nodes[elems]
    return np.concatenate([quads, quads[:, :1]], axis=1)


def fig6_density_disk():
    """
    Both density models as one disk: solid inner core on the left,
    liquid core on the right; source and stations marked.
    """
    profiles = [pdc.read_profile(p) for p in pdc.MODELS.values()]
    vmax = max(rho.max() for _, rho in profiles)
    fig, ax = plt.subplots(figsize=(3.4, 3.9))
    for side, (r, rho) in zip((-1, 1), profiles):
        r_edges = np.linspace(0.0, r.max(), pdc.N_RADIUS + 1)
        r_mid = 0.5 * (r_edges[1:] + r_edges[:-1])
        rho_mid = np.interp(r_mid, r, rho)
        th = np.linspace(0.0, np.pi, pdc.N_ANGLE // 2 + 1)  # from the top
        rr, tt = np.meshgrid(r_edges, th, indexing="ij")
        mesh = ax.pcolormesh(side * rr * np.sin(tt), rr * np.cos(tt),
                             np.repeat(rho_mid[:, None], len(th) - 1, 1),
                             cmap=pdc.CMAP, vmin=0.0, vmax=vmax,
                             shading="flat", rasterized=True)
    for side, key in ((-1, "solid"), (1, "liquid")):
        q = read_mesh_edges(COARSE_MESH[key])
        q[..., 0] = side * np.abs(q[..., 0])
        ax.add_collection(LineCollection(q, colors="k", linewidths=0.18,
                                         alpha=0.55, rasterized=True))
    r_g = 6051.9
    ax.plot([0, 0], [-r_g, r_g], color="w", lw=0.8)
    ax.plot(0, r_g - 10, marker="*", ms=11, color="yellow", mec="k",
            mew=0.6, zorder=5, clip_on=False)
    for side in (-1, 1):
        for dist in STATION_DEG:
            th = np.radians(dist)
            x, y = side * r_g * np.sin(th), r_g * np.cos(th)
            ax.plot(x, y, marker="v", ms=6, color="w", mec="k", mew=0.6,
                    zorder=5, clip_on=False,
                    transform=ax.transData)
            ax.annotate(f"{dist}°", (x, y), fontsize=9, ha="center",
                        va="center", annotation_clip=False,
                        xytext=(1.14 * x + side * (450 if dist == 175
                                                   else 0), 1.12 * y),
                        textcoords="data")
    ax.text(-0.5 * r_g, 1.25 * r_g, "Solid inner core", ha="center",
            fontsize=10)
    ax.text(0.5 * r_g, 1.25 * r_g, "Liquid core", ha="center",
            fontsize=10)
    ax.set_aspect("equal")
    lim = 1.12 * r_g
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, 1.3 * r_g)
    ax.axis("off")
    cbar = fig.colorbar(mesh, ax=ax, orientation="horizontal",
                        fraction=0.05, pad=0.02, shrink=0.85)
    cbar.set_label("Density (kg/m$^3$)", fontsize=8.5)
    cbar.ax.tick_params(labelsize=8)
    fig.subplots_adjust(left=0.02, right=0.98, top=0.99, bottom=0.12)
    save(fig, "fig6_density_disk.png")


def read_mesh_window(case_dir, center_deg, half_km, bottom_km, top_km):
    """
    Corner coordinates of the mesh elements near a surface point, in
    (distance along the surface, altitude) km.

    :type case_dir: str
    :param case_dir: run folder with MESH/Nodes_ and Mesh_AK135F_NO_MUD
    :type center_deg: float
    :param center_deg: angle of the window center from the source [deg]
    :type half_km: float
    :param half_km: half width of the window along the surface [km]
    :type bottom_km: float
    :param bottom_km: lowest altitude kept [km] (negative = depth)
    :type top_km: float
    :param top_km: highest altitude kept [km]
    :rtype: numpy.ndarray
    :return: (n_elements, 4, 2) corner coordinates [km]
    """
    mesh_dir = os.path.join(case_dir, "MESH")
    nodes = pd.read_csv(os.path.join(mesh_dir, "Nodes_AK135F_NO_MUD"),
                        sep=r"\s+", skiprows=1, header=None,
                        dtype=float).to_numpy()
    elems = pd.read_csv(os.path.join(mesh_dir, "Mesh_AK135F_NO_MUD"),
                        sep=r"\s+", skiprows=1, header=None,
                        usecols=[0, 1, 2, 3], dtype=np.int64).to_numpy() - 1
    r = np.hypot(nodes[:, 0], nodes[:, 1]) / 1e3
    th = np.degrees(np.arctan2(np.abs(nodes[:, 0]), nodes[:, 1]))
    r_g = 6051.9
    s = (np.radians(th - center_deg)) * r_g
    alt = r - r_g
    se, ae = s[elems], alt[elems]
    keep = ((np.abs(se).min(1) < half_km) & (ae.max(1) > bottom_km) &
            (ae.min(1) < top_km))
    return np.stack([se[keep], ae[keep]], axis=-1)


def fig7_atmosphere_mesh():
    """
    Atmosphere density with the T20 mesh element edges, the sponge and
    the ground and air stations.
    """
    alt, rho = pdc.read_atmosphere(pdc.ATM_MODEL)
    top = alt.max()
    half = 0.5 * (top + pdc.CRUST_KM)
    a_edges = np.linspace(0.0, top, 401)
    a_mid = 0.5 * (a_edges[1:] + a_edges[:-1])
    rho_mid = np.exp(np.interp(a_mid, alt, np.log(rho)))
    fig, ax = plt.subplots(figsize=(3.5, 3.9))
    pc = ax.pcolormesh([-half, half], a_edges, rho_mid[:, None],
                       cmap=pdc.ATM_CMAP,
                       norm=LogNorm(rho_mid.min(), rho_mid.max()),
                       shading="flat", rasterized=True)
    ax.add_patch(Rectangle((-half, -pdc.CRUST_KM), 2 * half, pdc.CRUST_KM,
                           fc=pdc.CRUST_COLOR, ec="none"))
    quads = read_mesh_window(MESH_RUN, 60, half + 5, -pdc.CRUST_KM - 5,
                             top + 5)
    ax.add_collection(LineCollection(
        np.concatenate([quads, quads[:, :1]], axis=1), colors="0.25",
        linewidths=0.25, alpha=0.7, rasterized=True))
    ax.axhline(0, color="k", lw=1.0)
    ax.axhline(SPONGE_KM, color="#d62728", lw=1.4, ls="--")
    ax.text(-half + 3, SPONGE_KM + 2.5, "Sponge layer (70–100 km)",
            color="w", fontsize=9, fontweight="bold")
    ax.plot(0, AIR_ALT_KM, marker="v", ms=8, color="#ffd400", mec="k",
            mew=0.7, zorder=5)
    ax.text(3.5, AIR_ALT_KM, "Air station", fontsize=9,
            va="center", color="w", fontweight="bold")
    ax.plot(0, 0, marker="v", ms=8, color="#ffd400", mec="k", mew=0.7,
            zorder=5, clip_on=False)
    ax.text(3.5, -4, "Ground station", fontsize=9, va="center")
    ax.text(0, -pdc.CRUST_KM + 4, "Crust", ha="center", fontsize=8.5)
    ax.set_aspect("equal")
    ax.set_xlim(-half, half)
    ax.set_ylim(-pdc.CRUST_KM, top)
    ax.set_yticks(np.arange(-20, top + 1, 20))
    ax.set_xlabel("Distance along the surface (km)", fontsize=9)
    ax.set_ylabel("Altitude (km)", fontsize=9)
    ax.tick_params(labelsize=8)
    cbar = fig.colorbar(pc, ax=ax, orientation="horizontal", fraction=0.05,
                        pad=0.16, shrink=0.85)
    cbar.set_label("Atmosphere density (kg/m$^3$)", fontsize=8.5)
    cbar.ax.tick_params(labelsize=8)
    fig.subplots_adjust(left=0.16, right=0.97, top=0.99, bottom=0.1)
    save(fig, "fig7_atmosphere_mesh.png")


def main():
    """Make every poster figure."""
    fig2_models()
    fig6_density_disk()
    fig7_atmosphere_mesh()
    traces, models = {}, {}
    for key, case_dir in tic.RUNS.items():
        traces[key] = tic.read_ground_traces(case_dir)
        models[key] = tic.build_taup(case_dir, tic.NAMES[key])
    fig3_record_section(traces, models)
    fig4_selected(traces, models)
    fig5_ground_vs_air(models["solid"])


if __name__ == "__main__":
    main()
