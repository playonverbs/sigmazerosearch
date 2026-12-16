#!/usr/bin/env python3
from pathlib import Path
from typing import Literal

import awkward as ak
import hist
import matplotlib.pyplot as plt
import particle as part

from sigmazerosearch import utils
from sigmazerosearch.general import PDG, Config
from sigmazerosearch.selection import (
    Cut,
    ParameterSet,
    Sample,
    SampleSet,
    SampleType,
    Selection,
    signal_def,
)
from sigmazerosearch.truth import OriginType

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
        "mc_hyperon_pdg",
        "mc_nu_pos_x",
        "mc_nu_pos_y",
        "mc_nu_pos_z",
        "mc_decay_pdg",
        "pfp_x",
        "pfp_y",
        "pfp_z",
        "pfp_true_pdg",
        "pfp_true_origin",
        "pfp_true_length",
        "pfp_completeness",
        "pfp_purity",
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
            lambda arr: arr["reco_primary_vtx_inFV"],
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
            "/home/niam/phd/data/hyperons/multiSlice/run3b_RHC/cttest/analysisOutputRHC_mSlice_cttest_nuslice_Hyperon_cthorpe_make_hyperon_events_numi_run3b_hyperon_reco2_reco2.root",
            SampleType.Hyperon,
            None,
        ),
        Sample(
            "background_all",
            "/home/niam/phd/data/hyperons/multiSlice/run3b_RHC/cttest/analysisOutputRHC_mSlice_cttest_nuslice_Background_all_prodgenie_numi_uboone_overlay_rhc_mcc9_run3b.root",
            SampleType.Background,
            None,
        ),
        Sample(
            "dirt_all",
            "/home/niam/phd/data/hyperons/multiSlice/run3b_RHC/cttest/analysisOutputRHC_Dirt_prodgenie_numi_uboone_overlay_dirt_rhc_mcc9_run3b_v28_all.root",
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
    hist.Hist.new.Regular(
        10, 0, 1, name="completeness", label="PFP Completeness", flow=True
    )
    .Regular(10, 0, 1, name="purity", label="PFP Purity")
    .Regular(50, 0, 1, name="trkshrscore", label="Track/Shower Score")
    # .StrCategory([x.name for x in SampleType], name="sampletype", label="Sample")
    .IntCategory([1] + list(PDG), name="truepdg", label="True PDG")
    .Bool(name="signal", label="Signal")
    .Regular(50, 0, 100, name="nusep", label=r"$\nu$ separation [cm]")
    .IntCategory(list(OriginType), name="origin")
    .Weight()
)

barr = ak.broadcast_arrays(
    arr.pfp_completeness,
    arr.pfp_purity,
    arr.pfp_trk_shr_score,
    arr.sample,
    arr.pfp_true_pdg,
    signal_def(arr),
    arr.weight,
    ak.drop_none(utils.displacement(arr, "pfp_x", "pfp_y", "pfp_z")),
    arr.pfp_true_origin,
)

h.fill(
    completeness=ak.flatten(barr[0]),
    purity=ak.flatten(barr[1]),
    trkshrscore=ak.flatten(barr[2]),
    # sampletype=ak.flatten(barr[3]),
    truepdg=ak.flatten(barr[4]),
    signal=ak.flatten(barr[5]),
    weight=ak.flatten(barr[6]),
    nusep=ak.flatten(barr[7]),
    origin=ak.flatten(barr[8]),
)


def hist_pfp(
    hist: hist.Hist | hist.BaseHist,
    _type: Literal["track", "shower"],
    tslabel: str = "trkshrscore",
):
    if _type == "track":
        return hist[{tslabel: slice(0.5j, 1j, sum)}]
    else:
        return hist[{tslabel: slice(0j, 0.5j, sum)}]


def plot_track_shower_scores():
    hss = utils.hist_filter_stack(
        h[{"signal": True}].project("trkshrscore", "truepdg").stack("truepdg")
    )
    hsb = utils.hist_filter_stack(
        h[{"signal": False}].project("trkshrscore", "truepdg").stack("truepdg")
    )

    for i in hss:
        i.name = (
            f"${part.Particle.from_pdgid(i.name).latex_name}$" if i.name != 1 else "N/A"
        )

    for i in hsb:
        i.name = (
            f"${part.Particle.from_pdgid(i.name).latex_name}$" if i.name != 1 else "N/A"
        )

    fig, ax = plt.subplots(layout="constrained")

    hss.plot(ax=ax, stack=True, histtype="fill")
    ax.set_yscale("log")
    ax.set_title("NuMI Run 3b (Signal)")
    ax.legend(ncols=4, fontsize="small")
    utils._save_plot(sel.config, fig, "pfps/signal_events_pfp_trk_shr_score")
    plt.show()

    fig, ax = plt.subplots(layout="constrained")

    hsb.plot(ax=ax, stack=True, histtype="fill")
    ax.set_yscale("log")
    ax.set_title("NuMI Run 3b (Background)")
    ax.legend(ncols=4, fontsize="small")
    utils._save_plot(sel.config, fig, "pfps/background_events_pfp_trk_shr_score")
    plt.show()


def plot_pandora_fractions():
    fig, axs = plt.subplots(ncols=2, figsize=(10, 6), layout="constrained")

    hs_shower = utils.hist_filter_stack(
        h[{"trkshrscore": slice(0j, 0.5j, sum)}]
        .stack("truepdg")
        .project("completeness")
    )

    for i in hs_shower:
        i.name = (
            f"${part.Particle.from_pdgid(i.name).latex_name}$" if i.name != 1 else "N/A"
        )

    hs_shower.plot(ax=axs[0])

    axs[0].set_title("Showers", loc="left")

    hs_track = utils.hist_filter_stack(
        h[{"trkshrscore": slice(0.5j, 1j, sum)}]
        .stack("truepdg")
        .project("completeness")
    )

    for i in hs_track:
        i.name = (
            f"${part.Particle.from_pdgid(i.name).latex_name}$" if i.name != 1 else "N/A"
        )

    hs_track.plot(ax=axs[1], label="_")

    axs[1].set_title("NuMI Run 3b")
    axs[1].set_title("Tracks", loc="left")

    fig.legend(loc="outside right center", frameon=False)
    utils._save_plot(sel.config, fig, "pfps/pfp_completeness_tracks_showers_fv")
    plt.show()

    fig, axs = plt.subplots(ncols=2, figsize=(10, 6), layout="constrained")

    hs_shower = utils.hist_filter_stack(
        h[{"trkshrscore": slice(0j, 0.5j, sum)}].stack("truepdg").project("purity")
    )

    for i in hs_shower:
        i.name = (
            f"${part.Particle.from_pdgid(i.name).latex_name}$" if i.name != 1 else "N/A"
        )

    hs_shower.plot(ax=axs[0])

    axs[0].set_title("Showers", loc="left")

    hs_track = utils.hist_filter_stack(
        h[{"trkshrscore": slice(0.5j, 1j, sum)}].stack("truepdg").project("purity")
    )

    for _h in hs_track:
        _h.name = (
            f"${part.Particle.from_pdgid(_h.name).latex_name}$"
            if h.name != 1
            else "N/A"
        )

    hs_track.plot(ax=axs[1], label="_")

    axs[1].set_title("NuMI Run 3b")
    axs[1].set_title("Tracks", loc="left")

    fig.legend(loc="outside right center", frameon=False)
    utils._save_plot(sel.config, fig, "pfps/pfp_purity_tracks_showers_fv")
    plt.show()


def plot_shower_separation():
    def wires_to_size(n_wires: int) -> float:
        wire_pitch = 0.3  # cm
        return (n_wires // 2) * wire_pitch

    # for (name, obj_type, signal) in [
    #         ("All Showers", "shower", sum),
    #         ("Showers in Signal Events", "shower", True),
    # ]:
    #     pass
    fig, ax = plt.subplots(layout="constrained")

    # h[sum, sum, 0j:0.5j:sum, sum, sum, sum, :].plot(ax=ax)
    hist_pfp(h, "shower").project("nusep").plot(ax=ax)
    ax.set_title("NuMI Run 3b")
    ax.set_title("All Showers", loc="left")
    ax.axvline(
        wires_to_size(100),
        color="lightgrey",
        linestyle="dashed",
        alpha=0.8,
        label=r"Window edge (100 wires)",
    )
    utils.hist_bin_label(
        ax,
        hist_pfp(
            h,
            "shower",
        ).project("nusep"),
        "Showers",
        "cm",
    )

    ax.legend(fontsize=14)
    utils._save_plot(sel.config, fig, "pfps/pfp_shower_nu_vertex_separation")
    plt.show()

    fig, ax = plt.subplots(layout="constrained")

    h[sum, sum, 0j:0.5j:sum, sum, True, :, sum].plot(ax=ax)
    ax.set_title("NuMI Run 3b")
    ax.set_title("Showers in Signal Events", loc="left")
    ax.axvline(
        wires_to_size(100),
        color="lightgrey",
        linestyle="dashed",
        alpha=0.8,
        label=r"Window edge (100 wires)",
    )
    utils.hist_bin_label(
        ax, h[sum, sum, 0j:0.5j:sum, sum, True, :, sum], "Showers", "cm"
    )

    ax.legend(fontsize=14)
    utils._save_plot(sel.config, fig, "pfps/pfp_shower_nu_vertex_separation_signal")
    plt.show()

    fig, ax = plt.subplots(layout="constrained")

    h[sum, sum, 0j:0.5j:sum, sum, True, :, 5j].plot(ax=ax)
    ax.set_title("NuMI Run 3b")
    ax.set_title("Signal Showers in Signal Events", loc="left")
    ax.axvline(
        wires_to_size(100),
        color="lightgrey",
        linestyle="dashed",
        alpha=0.8,
        label=r"Window edge (100 wires)",
    )
    utils.hist_bin_label(
        ax, h[sum, sum, 0j:0.5j:sum, sum, True, :, 5j], "Showers", "cm"
    )

    ax.legend(fontsize=14)
    utils._save_plot(
        sel.config, fig, "pfps/pfp_shower_nu_vertex_separation_signal_showers"
    )
    plt.show()

    # fig, ax = plt.subplots(layout="constrained")

    # h[:, sum, 0j:0.5j:sum, sum, True, :, 5j].plot(ax=ax)
    # ax.set_title("NuMI Run 3b")
    # ax.set_title("Signal Showers in Signal Events", loc="left")
    # ax.axvline(wires_to_size(100), color="lightgrey", linestyle="dashed", alpha=0.8, label=r"Window edge (100 wires)")
    # utils.hist_bin_label(ax, h[:, sum, 0j:0.5j:sum, sum, True, :, 5j], "Showers", "cm")

    # ax.legend(fontsize=14)
    # utils._save_plot(sel.config, fig, "pfps/pfp_shower_nu_vertex_separation_completeness_signal_showers")
    # plt.show()

    # repeat for tracks

    fig, ax = plt.subplots(layout="constrained")

    h[sum, sum, 0.5j:1j:sum, sum, sum, 0j:25j, sum].plot(ax=ax)
    ax.set_title("NuMI Run 3b")
    ax.set_title("All Tracks", loc="left")
    ax.axvline(
        wires_to_size(100),
        color="lightgrey",
        linestyle="dashed",
        alpha=0.8,
        label=r"Window edge (100 wires)",
    )
    utils.hist_bin_label(
        ax, h[sum, sum, 0.5j:1j:sum, sum, sum, 0j:25j, sum], "Tracks", "cm"
    )

    ax.legend(fontsize=14)
    utils._save_plot(sel.config, fig, "pfps/pfp_track_nu_vertex_separation")
    plt.show()

    fig, ax = plt.subplots(layout="constrained")

    h[sum, sum, 0.5j:1j:sum, sum, True, 0j:25j, sum].plot(ax=ax)
    ax.set_title("NuMI Run 3b")
    ax.set_title("Tracks in Signal Events", loc="left")
    ax.axvline(
        wires_to_size(100),
        color="lightgrey",
        linestyle="dashed",
        alpha=0.8,
        label=r"Window edge (100 wires)",
    )
    utils.hist_bin_label(
        ax, h[sum, sum, 0.5j:1j:sum, sum, True, 0j:25j, sum], "Tracks", "cm"
    )

    ax.legend(fontsize=14)
    utils._save_plot(sel.config, fig, "pfps/pfp_track_nu_vertex_separation_signal")
    plt.show()

    fig, ax = plt.subplots(layout="constrained")

    h[sum, sum, 0.5j:1j:sum, sum, True, 0j:25j, 1j:2j:sum].plot(ax=ax)
    ax.set_title("NuMI Run 3b")
    ax.set_title("Signal Tracks in Signal Events", loc="left")
    ax.axvline(
        wires_to_size(100),
        color="lightgrey",
        linestyle="dashed",
        alpha=0.8,
        label=r"Window edge (100 wires)",
    )
    utils.hist_bin_label(
        ax, h[sum, sum, 0.5j:1j:sum, sum, True, 0j:25j, 1j:2j], "Tracks", "cm"
    )

    ax.legend(fontsize=14)
    utils._save_plot(
        sel.config, fig, "pfps/pfp_track_nu_vertex_separation_signal_tracks"
    )
    plt.show()


if __name__ == "__main__":
    plot_track_shower_scores()
    plot_pandora_fractions()
    plot_shower_separation()
