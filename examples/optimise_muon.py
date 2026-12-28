#!/usr/bin/env python3
from pathlib import Path

import awkward as ak
import matplotlib.pyplot as plt
import numpy as np

from sigmazerosearch import utils
from sigmazerosearch.alg import fv
from sigmazerosearch.general import Config
from sigmazerosearch.selection import (
    Cut,
    ParameterSet,
    Sample,
    SampleSet,
    SampleType,
    Selection,
    signal_def_no_thresholds,
)

plt.style.use("plots/sigmazerosearch.tex.mplstyle")

pset = ParameterSet(
    pid_cut=0.6,
    min_length=10,
    max_separation=1,
    proton_pid_cut=0.2,
    pion_pid_cut=0.2,
    separation_cut=3,
    w_lambda_min=1.1,
    w_lambda_max=1.20,
)

conf = Config(
    plot_save=True,
    plot_dir=Path("plots/"),
    plot_format=["png", "svg"],
    perf_percent=True,
    iterate=True,
    # iterate_step="50 MB",
    iterate_step="40 MB",
    branch_list=[
        "flash_match_nu_slice_ID",
        "reco_primary_vtx_inFV",
        "reco_primary_vtx_x",
        "reco_primary_vtx_y",
        "reco_primary_vtx_z",
        "pfp_trk_shr_score",
        "mc_nu_pdg",
        "mc_hyperon_pdg",
        "mc_nu_pos_x",
        "mc_nu_pos_y",
        "mc_nu_pos_z",
        "mc_mode",
        "mc_decay_pdg",
        "mc_decay_mom",
        "trk_llrpid",
        "trk_length",
        "trk_start_x",
        "trk_start_y",
        "trk_start_z",
        "pfp_photon_bdt_score",
        "pfp_true_pdg",
    ],
)

sel = Selection(
    config=conf,
    cuts=[
        Cut(
            "has-flash-match",
            lambda arr: arr["flash_match_nu_slice_ID"] != -1,
        ),
        Cut(
            "fv",
            # lambda arr: arr["reco_primary_vtx_inFV"],
            lambda arr: fv.in_active_tpc(
                arr.reco_primary_vtx_x,
                arr.reco_primary_vtx_y,
                arr.reco_primary_vtx_z,
                padding=3.0,
            ),
        ),
        Cut(
            "showers",
            lambda arr: ak.sum(arr["pfp_trk_shr_score"] < 0.5, axis=1) >= 1,
        ),
        Cut(
            "tracks",
            lambda arr: ak.sum(arr["pfp_trk_shr_score"] >= 0.5, axis=1) >= 3,
        ),
        # Cut(
        #     "muon-id",
        #     lambda arr: ak.sum(select_mu_candidate(arr, pset), axis=1) >= 1,
        # ),
    ],
    samples=SampleSet(
        Sample(
            "hyperon",
            "/home/niam/phd/data/hyperons/multiSlice/run3b_RHC/analysisOutputRHC_cttest_Hyperon_ana_hyperon_sigmazero_mSlice_prodgenie_run3b.root",
            SampleType.Hyperon,
            None,
        ),
        Sample(
            "background_all",
            "/home/niam/phd/data/hyperons/multiSlice/run3b_RHC/analysisOutputRHC_cttest_Background_prodgenie_numi_overlay_rhc_run3b_reco2.root",
            SampleType.Background,
            None,
        ),
        Sample(
            "dirt_all",
            "/home/niam/phd/data/hyperons/multiSlice/run3b_RHC/analysisOutputRHC_cttest_Dirt_prodgenie_numi_uboone_overlay_dirt_rhc_mcc9_run3b.root",
            SampleType.Dirt,
            None,
        ),
        base_dir="/home/niam/phd/data/hyperons/run3b_RHC",
        target_POT=4.9e20,
    ),
    params=pset,
    label="muon_sep_4",
)

sel.samples.as_table()
sel.open_files()

# def muon_signal(arr: ak.Array) -> ak.Array:
#     return arr["pfp_true_pdg"] == PDG.Muon.anti

# scan_range = np.linspace(-1, 1, 100)
scan_range = np.linspace(-1, 1, 20)

optimisation_results = sel.optimise_cut(
    lambda arr, vals: ak.sum(
        ak.fill_none(
            (
                (arr["trk_llrpid"] > vals["pid_cut"])
                & (arr["trk_length"] > vals["min_length"])
                & (
                    utils.displacement(arr, "trk_start_x", "trk_start_y", "trk_start_z")
                    < vals["max_separation"]
                )
            ),
            [],
            axis=0,
        ),
        axis=-1,
    ),
    {"pid_cut": scan_range},
    {"min_length": 10.0, "max_separation": 4.0},
    prev_cuts=sel.cuts[0:4],
    signal_def=signal_def_no_thresholds,
)

fig, ax = plt.subplots(layout="constrained")
(e,) = ax.plot(
    scan_range,
    optimisation_results[:, 0] * 100.0,
    label="Efficiency",
    color="tab:blue",
    # marker="o",
)
# ep_fill = ax.fill_between(
#     scan_range,
#     0,
#     (optimisation_results[:, 0] * optimisation_results[:, 1])
#     * (
#         (100 * np.max(optimisation_results[:, 0]))
#         / np.max(optimisation_results[:, 0] * optimisation_results[:, 1])
#     ),
#     label=r"$\epsilon p$ (norm.)",
#     color="lightgrey",
#     edgecolor="grey",
#     alpha=0.6,
# )
ax2 = ax.twinx()
(p,) = ax2.plot(
    scan_range,
    optimisation_results[:, 1] * 100.0,
    label="Purity",
    color="tab:orange",
    # marker="^",
)
ax.set_ylabel(
    "Efficiency{percent}".format(percent=r" [\%]" if sel.config.perf_percent else "")
)
ax2.set_ylabel(
    "Purity{percent}".format(percent=r" [\%]" if sel.config.perf_percent else "")
)
ax.legend([e, p], ["Efficiency", "Purity"], loc="upper left")
ax.set_ylim(0, 100)
ax.set_xlim(-1, 1)
ax.set_xlabel("Muon PID Cut")

utils._save_plot(sel.config, fig, "muon/muon_optimise_pid_cut")

plt.show()

fig, ax = plt.subplots(layout="constrained")

ax.plot(
    scan_range,
    optimisation_results[:, 0] * optimisation_results[:, 1],
    label=r"$\epsilon p$",
    color="tab:green",
    # marker="o",
)
ax.set_ylabel(r"Eff. $\times$ Pur.")
ax.set_xlabel("Muon PID Cut")
ax.set_xlim(-1, 1)

utils._save_plot(sel.config, fig, "muon/muon_optimise_pid_cut_ep")

plt.show()
