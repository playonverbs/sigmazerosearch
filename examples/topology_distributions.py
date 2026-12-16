#!/usr/bin/env python3
from collections import defaultdict
from pathlib import Path

import cycler
import hist
import matplotlib.pyplot as plt
import numpy as np
import particle as part

from sigmazerosearch import utils
from sigmazerosearch.alg import fv
from sigmazerosearch.general import Config
from sigmazerosearch.selection import (
    Cut,
    EventCategory,
    ParameterSet,
    Sample,
    SampleSet,
    SampleType,
    Selection,
    signal_def_no_thresholds,
)

cyl = cycler.cycler(lc=["green", "blue"])
styles = defaultdict(lambda: next(cyl()))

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
        "mc_ccnc",
        "mc_mode",
        "mc_hyperon_pdg",
        "mc_nu_pos_x",
        "mc_nu_pos_y",
        "mc_nu_pos_z",
        "mc_decay_pdg",
        "mc_decay_mom",
        "trk_llrpid",
        "trk_length",
        "trk_start_x",
        "trk_start_y",
        "trk_start_z",
        "pfpnplanehits_U",
        "pfpnplanehits_V",
        "pfpnplanehits_Y",
        "pfp_true_pdg",
        "pfp_x",
        "pfp_y",
        "pfp_z",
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
                arr["reco_primary_vtx_x"],
                arr["reco_primary_vtx_y"],
                arr["reco_primary_vtx_z"],
                padding=3.0,
            ),
        ),
        # Cut(
        #     "showers",
        #     lambda arr: ak.sum(arr["pfp_trk_shr_score"] < 0.5, axis=1) >= 1,
        # ),
        # Cut(
        #     "tracks",
        #     lambda arr: ak.sum(arr["pfp_trk_shr_score"] >= 0.5, axis=1) >= 3,
        # ),
        # Cut(
        #     "muon-id",
        #     lambda arr: ak.sum(select_mu_candidate(arr, pset), axis=1) >= 1,
        # ),
        # Cut(
        #     "ct-test",
        #     lambda arr: island.count_event_islands(arr, pset).ct_test_islands_plane0 <= 10,
        # )
        # Cut(
        #     "photon-bdt",
        #     # NOTE: do we need to require it
        #     lambda arr: ak.sum(arr.pfp_photon_bdt_score >= -0.0179, axis=1) >= 1,
        #     # lambda arr: ak.sum(
        #     #     np.logical_and.reduce(
        #     #         [
        #     #             arr.pfp_photon_bdt_score >= -0.0179,
        #     #             arr.pfp_trk_shr_score >= 0.5,
        #     #         ]
        #     #     ),
        #     #     axis=1,
        #     # )
        #     # >= 1,
        # ),
        # Cut("lambda-select-box", lambda arr: select_p_pi_candidates_box(arr, pset)),
        # Cut(
        #     "has-photon",
        #     lambda arr: np.logical_and.reduce([
        #         ak.sum(arr["trk_llrpid"] >= 0.0, axis=1) >= 1
        #     ])
        # )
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
    label="nominal",
)

sel.samples.as_table()
sel.open_files()

arr = sel.apply_cut(sel.cuts, accumulate=True)

sel.cut_summary(header=True, format="md")

h = (
    hist.Hist.new.Integer(0, 6, name="ntracks", label=r"\# Tracks")
    .Integer(0, 6, name="nshowers", label=r"\# Showers")
    .StrCategory([x.name for x in SampleType], name="sampletype", label="Sample")
    .StrCategory([ec.name for ec in EventCategory], name="eventcat", label="Category")
    .Bool(name="signal", label="Signal")
    .Weight()
)

h.fill(
    ntracks=utils.npfp(arr, "track"),
    nshowers=utils.npfp(arr, "shower"),
    sampletype=arr["sample"],
    eventcat=EventCategory.from_arr(arr),
    signal=signal_def_no_thresholds(arr),
    weight=arr["weight"],
)

h_signal = h[{"signal": 1}]
h_background = h[{"signal": 0}]

h_pfp = (
    hist.Hist.new.Regular(25, 0, 200, name="pfpnplanehits_U", label="PFP Hits in U")
    .Regular(25, 0, 200, name="pfpnplanehits_V", label="PFP Hits in V")
    .Regular(25, 0, 200, name="pfpnplanehits_Y", label="PFP Hits in Y")
    .Regular(10, 0, 1, name="trkshrscore", label="Track/Shower Score")
    .Regular(10, 0, 50, name="nusep", label=r"$\nu$ vertex separation")
    .Bool(name="signal", label="Signal")
    .IntCategory([1], name="truepdg", label="True PDG", growth=True)
    .Weight()
)

# h_pfp.fill_flattened(
#     **dict(
#         zip(
#             [
#                 "pfpnplanehits_U",
#                 "pfpnplanehits_V",
#                 "pfpnplanehits_Y",
#                 "trkshrscore",
#                 "nusep",
#                 "signal",
#                 "truepdg",
#                 "weight",
#             ],
#             [
#                 # map(
#                 #     ak.flatten,
#                 #     ak.broadcast_arrays(
#                 arr.pfpnplanehits_U,
#                 arr.pfpnplanehits_V,
#                 arr.pfpnplanehits_Y,
#                 arr.pfp_trk_shr_score,
#                 utils.displacement(arr, "pfp_x", "pfp_y", "pfp_z"),
#                 signal_def(arr),
#                 arr.pfp_true_pdg,
#                 arr.weight,
#                 # ),
#                 # ),
#             ],
#         )
#     )  # type: ignore
# )


def two_dimensional_plots():
    fig, ax = plt.subplots(layout="constrained")

    h_signal.project("ntracks", "nshowers").plot2d(ax=ax)

    ax.set_title("NuMI Run 3b (Signal)")

    ax.vlines(3, 1, 6, colors="red")
    ax.hlines(1, 3, 6, colors="red")

    utils._save_plot(sel.config, fig, "topology_distributions_signal")

    plt.show()

    fig, ax = plt.subplots(layout="constrained")

    h_background.project("ntracks", "nshowers").plot2d(ax=ax)

    ax.set_title("NuMI Run 3b (Background)")

    ax.vlines(3, 1, 6, colors="red")
    ax.hlines(1, 3, 6, colors="red")

    utils._save_plot(sel.config, fig, "topology_distributions_background")

    plt.show()


def track_plots():
    fig, ax = plt.subplots(layout="constrained")
    utils.hist_filter_stack(
        h_signal.project("ntracks", "sampletype").stack("sampletype")
    ).plot(
        ax=ax,
        histtype="fill",
        stack=True,  # , lw=0.5, ec="grey"
    )
    h_signal.project("ntracks").plot(ax=ax, histtype="band")

    ax.set_title("NuMI Run 3b (Signal)")
    ax.set_ylabel("Events")

    ax.legend(loc="upper right")
    # fig.legend(loc="outside upper left", ncols=5)
    utils._save_plot(sel.config, fig, "topology_tracks_signal")
    plt.show()

    fig, ax = plt.subplots(layout="constrained")

    utils.hist_filter_stack(
        h_background.project("ntracks", "sampletype").stack("sampletype")
    ).plot(ax=ax, histtype="fill", stack=True)
    h_background.project("ntracks").plot(ax=ax, histtype="band")

    ax.set_title("NuMI Run 3b (Background)")
    ax.set_ylabel("Events")
    ax.ticklabel_format(axis="y", style="sci", scilimits=(0, 0), useMathText=True)

    # ax.legend()
    ax.legend(loc="upper right")
    utils._save_plot(sel.config, fig, "topology_tracks_background")
    plt.show()

    fig, ax = plt.subplots(layout="constrained")

    h.project("ntracks", "eventcat").stack("eventcat").plot(
        ax=ax, histtype="fill", stack=True
    )
    h.project("ntracks").plot(ax=ax, histtype="band")

    ax.legend(loc="upper right")
    plt.show()


def shower_plots():
    fig, ax = plt.subplots(layout="constrained")
    utils.hist_filter_stack(
        h_signal.project("nshowers", "sampletype").stack("sampletype")
    ).plot(ax=ax, histtype="fill", stack=True)
    h_signal.project("nshowers").plot(ax=ax, histtype="band")

    ax.set_title("NuMI Run 3b (Signal)")
    ax.set_ylabel("Events")

    # ax.legend()
    ax.legend(loc="upper right")
    utils._save_plot(sel.config, fig, "topology_showers_signal")
    plt.show()

    fig, ax = plt.subplots(layout="constrained")

    utils.hist_filter_stack(
        h_background.project("nshowers", "sampletype").stack("sampletype")
    ).plot(
        ax=ax,
        histtype="fill",
        stack=True,
    )
    h_background.project("nshowers").plot(ax=ax, histtype="band")

    ax.set_title("NuMI Run 3b (Background)")
    ax.set_ylabel("Events")
    ax.ticklabel_format(axis="y", style="sci", scilimits=(0, 0), useMathText=True)

    # ax.legend()
    ax.legend(loc="upper right")
    utils._save_plot(sel.config, fig, "topology_showers_background")
    plt.show()

    fig, ax = plt.subplots(layout="constrained")

    h.project("nshowers", "eventcat").stack("eventcat").plot(
        ax=ax, histtype="fill", stack=True
    )
    h.project("nshowers").plot(ax=ax, histtype="band")

    ax.legend(loc="upper right")
    plt.show()


def pfp_hit_plots():
    for signal in (True, False):
        #     for axis in ("pfpnplanehits_U", "pfpnplanehits_V", "pfpnplanehits_Y"):
        #         fig, ax = plt.subplots(figsize=(8, 6), layout="constrained")
        #         st = utils.hist_filter_stack(
        #             h_pfp[{"trkshrscore": np.s_[0j:0.5j:sum], "signal": signal}]
        #             .project(axis, "truepdg")
        #             .stack("truepdg")
        #         )

        #         for i in st:
        #             i.name = (
        #                 f"${part.Particle.from_pdgid(i.name).latex_name}$"
        #                 if i.name != 1
        #                 else "N/A"
        #             )

        #         st.plot(ax=ax, histtype="fill", stack=True)
        #         h_pfp[{"trkshrscore": np.s_[0j:0.5j:sum], "signal": signal}].project(axis).plot(
        #             ax=ax, histtype="band"
        #         )
        #         title = "Signal" if signal else "Background"
        #         ax.set_title(f"NuMI Run 3b ({title})")
        #         ax.set_title("Showers", loc="left")
        #         fig.legend(loc="outside right center")
        #         utils._save_plot(sel.config, fig, f"topology_showers_{axis}_{title.lower()}")
        #         plt.show()

        fig, ax = plt.subplots(figsize=(8, 6), layout="constrained")

        st = utils.hist_filter_stack(
            h_pfp[{"trkshrscore": np.s_[0j:0.5j:sum], "signal": signal}]
            .project("nusep", "truepdg")
            .stack("truepdg")
        )

        for i in st:
            i.name = (
                f"${part.Particle.from_pdgid(i.name).latex_name}$"
                if i.name != 1
                else "N/A"
            )

        st.plot(ax=ax, histtype="fill", stack=True)
        h_pfp[{"trkshrscore": np.s_[0j:0.5j:sum], "signal": signal}].project(
            "nusep"
        ).plot(ax=ax, histtype="band")
        title = "Signal" if signal else "Background"
        ax.set_title(f"NuMI Run 3b ({title})")
        ax.set_title("Showers", loc="left")
        fig.legend(loc="outside right center")
        utils._save_plot(sel.config, fig, f"topology_showers_nusep_{title.lower()}")
        plt.show()


if __name__ == "__main__":
    # two_dimensional_plots()
    track_plots()
    shower_plots()
    # pfp_hit_plots()
