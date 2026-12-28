#!/usr/bin/env python3

import awkward as ak
import hist
import matplotlib.pyplot as plt
import numpy as np

from sigmazerosearch import defaults, utils
from sigmazerosearch.alg import fv
from sigmazerosearch.general import PDG
from sigmazerosearch.selection import (
    Cut,
    ParameterSet,
    Sample,
    SampleSet,
    SampleType,
    Selection,
    signal_def,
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
    ct_island_size=6,
)

sel = Selection(
    config=defaults.config_no_window,
    cuts=[
        # Cut.null(),
        Cut(
            "has-flash-match",
            lambda arr: arr["flash_match_nu_slice_ID"] != -1,
        ),
        Cut(
            "fv",
            lambda arr: fv.in_active_tpc(
                arr["reco_primary_vtx_x"],
                arr["reco_primary_vtx_y"],
                arr["reco_primary_vtx_z"],
                3.0,
            ),
        ),
        Cut(
            "showers",
            lambda arr: ak.sum(arr["pfp_trk_shr_score"] < 0.5, axis=1) >= 1,
            # lambda arr: ak.sum(arr["pfp_trk_shr_score"] < 0.5, axis=1) == 1,
        ),
        # Cut(
        #     "enh-showers",
        #     # lambda arr: ak.sum(topo.enhanced_shower_cut(arr, pset), axis=1) == 1,
        #     lambda arr: ak.all(arr["pfpnplanehits_Y"] <= 400, axis=1),
        # ),
        # Cut(
        #     "tracks",
        #     lambda arr: ak.sum(arr["pfp_trk_shr_score"] >= 0.5, axis=1) >= 3,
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
            "dirt",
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

# sel.plot_eff_pur()

h = (
    hist.Hist.new.Regular(
        50, 0, 1, name="trkshrscore", label="Track/Shower Score", flow=True
    )
    .IntCat(list(PDG), name="truepdg", label="True PDG")
    # .Regular(100, 0, 500, name="pfpnplanehits_U", label="PFP Hits in U", flow=True)
    # .Regular(100, 0, 500, name="pfpnplanehits_V", label="PFP Hits in V", flow=True)
    # .Regular(100, 0, 300, name="nusep", label=r"$\nu$ vertex separation", flow=True)
    .Regular(100, -0.4, 0.2, name="photonbdt", label="Photon BDT Response")
    .Regular(100, 0, 500, name="pfpnplanehits_Y", label="PFP Hits in Y", flow=True)
    .Bool(name="signal")
    .Weight()
)

h.fill_flattened(
    trkshrscore=arr.pfp_trk_shr_score,
    # pfpnplanehits_U=arr.pfpnplanehits_U,
    # pfpnplanehits_V=arr.pfpnplanehits_V,
    # nusep=utils.displacement()
    photonbdt=arr.pfp_photon_bdt_score,
    pfpnplanehits_Y=arr.pfpnplanehits_Y,
    truepdg=arr.pfp_true_pdg,
    signal=signal_def(arr),
    weight=arr.weight,
)

h_distant = (
    hist.Hist.new.Regular(
        50, 0, 1, name="trkshrscore", label="Track/Shower Score", flow=True
    )
    .IntCat(list(PDG), name="truepdg", label="True PDG")
    # .Regular(100, 0, 500, name="pfpnplanehits_U", label="PFP Hits in U", flow=True)
    # .Regular(100, 0, 500, name="pfpnplanehits_V", label="PFP Hits in V", flow=True)
    # .Regular(100, 0, 300, name="nusep", label=r"$\nu$ vertex separation", flow=True)
    .Regular(100, -0.4, 0.2, name="photonbdt", label="Photon BDT Response")
    .Regular(100, 0, 500, name="pfpnplanehits_Y", label="PFP Hits in Y", flow=True)
    .Bool(name="signal")
    .Weight()
)

# 'displacement'/'distant' as defined by the PFP's distance from the neutrino vertex
max_disp = ak.from_regular(
    # ak.drop_none(ak.argmax(arr["trk_length"], axis=-1, keepdims=True))
    ak.drop_none(
        ak.argmax(
            utils.displacement(arr, "pfp_x", "pfp_y", "pfp_z"), axis=-1, keepdims=True
        )
    )
)

h_distant.fill_flattened(
    trkshrscore=arr.pfp_trk_shr_score[max_disp],
    # pfpnplanehits_U=arr.pfpnplanehits_U,
    # pfpnplanehits_V=arr.pfpnplanehits_V,
    # nusep=utils.displacement()
    photonbdt=arr.pfp_photon_bdt_score[max_disp],
    pfpnplanehits_Y=arr.pfpnplanehits_Y[max_disp],
    truepdg=arr.pfp_true_pdg[max_disp],
    signal=signal_def(arr),
    weight=arr.weight,
)

h_leading = (
    hist.Hist.new.Regular(
        50, 0, 1, name="trkshrscore", label="Track/Shower Score", flow=True
    )
    .IntCat(list(PDG), name="truepdg", label="True PDG")
    # .Regular(100, 0, 500, name="pfpnplanehits_U", label="PFP Hits in U", flow=True)
    # .Regular(100, 0, 500, name="pfpnplanehits_V", label="PFP Hits in V", flow=True)
    # .Regular(100, 0, 300, name="nusep", label=r"$\nu$ vertex separation", flow=True)
    .Regular(100, -0.4, 0.2, name="photonbdt", label="Photon BDT Response")
    .Regular(100, 0, 500, name="pfpnplanehits_Y", label="PFP Hits in Y", flow=True)
    .Bool(name="signal")
    .Weight()
)


def nth_leading(n: int):
    if n <= 0:
        raise ValueError

    return ak.from_regular(
        ak.drop_none(ak.argsort(arr["shr_length"], axis=-1, ascending=False)[n - 1])
    )


# 'leading' as defined by the most number of hits in the PFP in the Y plane
max_leading = ak.from_regular(
    # ak.drop_none(ak.argmax(arr["shr_length"], axis=-1, keepdims=True))
    ak.drop_none(ak.argmax(arr["pfpnplanehits_Y"], axis=-1, keepdims=True))
)

h_leading.fill_flattened(
    trkshrscore=arr.pfp_trk_shr_score[max_leading],
    # pfpnplanehits_U=arr.pfpnplanehits_U,
    # pfpnplanehits_V=arr.pfpnplanehits_V,
    # nusep=utils.displacement()
    photonbdt=arr.pfp_photon_bdt_score[max_leading],
    pfpnplanehits_Y=arr.pfpnplanehits_Y[max_leading],
    truepdg=arr.pfp_true_pdg[max_leading],
    signal=signal_def(arr),
    weight=arr.weight,
)

# second_leading = nth_leading(2)

# h_second_leading.fill_flattened(
#     trkshrscore=arr.pfp_trk_shr_score[second_leading],
#     # pfpnplanehits_U=arr.pfpnplanehits_U,
#     # pfpnplanehits_V=arr.pfpnplanehits_V,
#     # nusep=utils.displacement()
#     photonbdt=arr.pfp_photon_bdt_score[second_leading],
#     pfpnplanehits_Y=arr.pfpnplanehits_Y[second_leading],
#     truepdg=arr.pfp_true_pdg[second_leading],
#     signal=signal_def(arr),
# weight=arr.weight,
# )


def plot_all_showers():
    plot_pfpnplanehits_hists(
        h, "All Showers", save_title="showers/all_showers_pfpnplanehitsY"
    )


def plot_leading_showers():
    plot_pfpnplanehits_hists(
        h_leading,
        "Leading Showers",
        save_title="showers/leading_showers_pfpnplanehitsY",
    )


# def plot_second_leading_showers():
#     plot_pfpnplanehits_hists(
#         h_second_leading,
#         "Second Leading Showers",
#         # save_title="showers/leading_showers_pfpnplanehitsY",
#     )


def plot_distant_showers():
    plot_pfpnplanehits_hists(
        h_distant,
        "Most Distant Showers",
        save_title="showers/distant_showers_pfpnplanehitsY",
    )


def plot_pfpnplanehits_hists(
    _h: hist.BaseHist,
    left_title: str,
    right_title: str = "NuMI Run 3b",
    *,
    save_title: str | None = None,
):
    for axis in ("pfpnplanehits_Y",):
        fig, ax = plt.subplots(figsize=(10, 6), layout="constrained")

        st = utils.hist_filter_stack(
            _h[{"trkshrscore": np.s_[0j:0.5j], "signal": True}]
            # _h[{"signal": True}]
            .project(axis, "truepdg")
            .stack("truepdg")
        )

        st = utils.hist_label_per_particle(st)

        st.plot(ax=ax, flow="sum")

        ax.set_ylabel(r"\# Hits")
        ax.set_title(f"{right_title} (Signal)")
        ax.set_title(left_title, loc="left")
        ax.legend()

        if save_title:
            utils._save_plot(sel.config, fig, f"{save_title}_signal")

        fig, ax = plt.subplots(figsize=(10, 6), layout="constrained")

        st = utils.hist_filter_stack(
            _h[{"trkshrscore": np.s_[0j:0.5j], "signal": False}]
            # _h[{"signal": False}]
            .project(axis, "truepdg")
            .stack("truepdg")
        )

        st = utils.hist_label_per_particle(st)

        st.plot(ax=ax, flow="sum")

        ax.set_ylabel(r"\# Hits")
        ax.set_title(f"{right_title} (Background)")
        ax.set_title(left_title, loc="left")
        ax.legend()

        if save_title:
            utils._save_plot(sel.config, fig, f"{save_title}_background")

        plt.show()


def one_or_more_showers(arr):
    return ak.sum(arr["pfp_trk_shr_score"] < 0.5, axis=1) >= 1


if __name__ == "__main__":
    print(
        f"Total number of events: {ak.num(arr, axis=0)}\t Total number of signal events: {ak.sum(signal_def(arr))}"
    )
    print(
        f"Total number of signal events with 1 or more showers: {ak.sum(one_or_more_showers(arr[signal_def(arr)]))}"
    )
    plot_all_showers()
    plot_leading_showers()
    plot_distant_showers()
