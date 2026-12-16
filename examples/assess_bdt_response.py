from pathlib import Path

import awkward as ak
import hist
import matplotlib.pyplot as plt
import particle as part

from sigmazerosearch import utils
from sigmazerosearch.alg import fv
from sigmazerosearch.alg.muon import select_mu_candidate
from sigmazerosearch.general import PDG, Config
from sigmazerosearch.selection import (
    Cut,
    EventCategory,
    ParameterSet,
    Sample,
    SampleSet,
    SampleType,
    Selection,
    signal_def,
)
from sigmazerosearch.truth import OriginType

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

sel = Selection(
    config=Config(
        iterate=True,
        iterate_step="50 MB",
        plot_save=True,
        plot_dir=Path("plots"),
        plot_format="svg",
        branch_list=[
            "reco_primary_vtx_inFV",
            "reco_primary_vtx_x",
            "reco_primary_vtx_y",
            "reco_primary_vtx_z",
            "mc_ccnc",
            "mc_mode",
            "mc_nu_pdg",
            "mc_hyperon_pdg",
            "mc_nu_pos_x",
            "mc_nu_pos_y",
            "mc_nu_pos_z",
            "mc_decay_pdg",
            "mc_decay_mom",
            "flash_match_nu_slice_ID",
            "pfp_trk_shr_score",
            "trk_llrpid",
            "trk_length",
            "trk_start_x",
            "trk_start_y",
            "trk_start_z",
            "pfp_true_origin",
            "pfp_true_pdg",
            "pfp_photon_bdt_score",
        ],
    ),
    cuts=[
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
            lambda arr: utils.npfp(arr, "shower") >= 1,
        ),
        Cut(
            "tracks",
            lambda arr: utils.npfp(arr, "track") >= 3,
        ),
        Cut(
            "muon-id",
            lambda arr: ak.sum(select_mu_candidate(arr, pset), axis=1) == 1,
        ),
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
        target_POT=4.9e20,
    ),
    params=pset,
    label="bdt_prepare",
)


def main():
    sel.samples.as_table()
    sel.open_files()

    array = sel.apply_cut(sel.cuts, accumulate=True)

    if array is None:
        print("Could not get selected array")
        return

    sel.cut_summary(header=True, format="md")

    plt.style.use("plots/sigmazerosearch.tex.mplstyle")

    signal_cond = (array.pfp_trk_shr_score > 0.5) & (
        array.pfp_true_origin == OriginType.SigmaZero.value
    )

    background_cond = (array.pfp_trk_shr_score > 0.5) & (
        array.pfp_true_origin != OriginType.SigmaZero.value
    )

    n_signal = ak.sum(signal_cond)
    n_background = ak.sum(background_cond)

    print(f"final cut: {sel.cuts[-1].name}")
    print(f"num signal pfps: {n_signal}")
    print(f"num background pfps: {n_background}")

    h = (
        hist.Hist.new.Regular(
            50, -0.4, 0.2, name="photonbdt", label="Photon BDT Response"
        )
        .Regular(10, 0, 1, name="trkshrscore", label="Track/Shower Score")
        .IntCategory(list(PDG), name="truepdg", label="Backtracked PDG")
        .IntCategory(list(OriginType), name="trueorigin", label="Backtracked Origin")
        .Bool(name="signalevt", label="Signal Event")
        .Bool(name="signalpfp", label="Signal PFP")
        .Double()
    )

    h.fill_flattened(
        photonbdt=array.pfp_photon_bdt_score,
        trkshrscore=array.pfp_trk_shr_score,
        truepdg=array.pfp_true_pdg,
        trueorigin=array.pfp_true_origin,
        signalevt=signal_def(array),
        signalpfp=signal_cond,
    )

    fig, ax = plt.subplots(layout="constrained")

    st = utils.hist_filter_stack(
        h[{"trkshrscore": slice(0j, 0.5j)}]
        .project("photonbdt", "truepdg")
        .stack("truepdg")
    )

    for hi in st:
        hi.name = (
            f"${part.Particle.from_pdgid(hi.name).latex_name}$"
            if hi.name != 1
            else "N/A"
        )

    st.plot(ax=ax, histtype="fill", stack=True)

    ax.set_title("Photon BDT Response", loc="left")
    ax.set_title("NuMI Run 3b")
    ax.set_ylabel(rf"\# PFPs / {st.axes.widths[0][0]:.2f}")
    ax.axvline(-0.0179, color="gray", linestyle="dashed", alpha=0.4, zorder=-1)

    ax.legend(title=f"Showers after {sel.cuts[-1].name}", ncols=2, fontsize="small")
    utils._save_plot(sel.config, fig, "photon-bdt/all_events_pfp_photon_bdt_score")
    plt.show()

    fig, ax = plt.subplots(layout="constrained")

    signal_scale = 100
    st2 = (
        h[{"trkshrscore": slice(0j, 0.5j)}]
        .project("photonbdt", "signalpfp")
        .stack("signalpfp")
    )

    st2[True] *= signal_scale

    st2[True].name = rf"Signal (BDT) $\times {signal_scale}$"
    st2[False].name = r"Background (BDT)"

    st2.plot(ax=ax, histtype="fill", stack=True)
    ax.set_title("Photon BDT Response", loc="left")
    ax.set_title("NuMI Run 3b")
    ax.set_ylabel(rf"\# PFPs / {st.axes.widths[0][0]:.2f}")
    ax.axvline(-0.0179, color="gray", linestyle="dashed", alpha=0.4, zorder=-1)
    ax.legend(title=f"Showers after {sel.cuts[-1].name}", fontsize="small")
    utils._save_plot(
        sel.config, fig, "photon-bdt/all_events_by_bdt_cat_pfp_photon_bdt_score"
    )
    plt.show()

    h_event = (
        hist.Hist.new.Integer(
            0, 4, name="photoncandidates", label=r"\# Photon Candidates"
        )
        .StrCategory(
            [ec.name for ec in EventCategory], name="eventcat", label="Category"
        )
        .Bool(name="signal")
        .Weight()
    )

    h_event.fill(
        photoncandidates=ak.sum(array.pfp_photon_bdt_score >= -0.0179, axis=1),
        eventcat=EventCategory.from_arr(array),
        signal=signal_def(array),
        weight=array.weight,
    )

    he_signal = h_event[{"signal": True}]
    he_background = h_event[{"signal": False}]

    fig, ax = plt.subplots(layout="constrained")

    utils.hist_filter_stack(
        h_event.project("photoncandidates", "eventcat").stack("eventcat")
    ).plot(ax=ax, histtype="fill", stack=True)
    h_event.project("photoncandidates").plot(ax=ax, histtype="band")
    ax.set_title("NuMI Run 3b (All)")
    ax.legend()

    utils._save_plot(sel.config, fig, "photon-bdt/photon_bdt_candidates_all")
    plt.show()

    fig, ax = plt.subplots(layout="constrained")

    he_signal.project("photoncandidates").plot(ax=ax)

    ax.set_title("NuMI Run 3b (Signal)")

    utils._save_plot(sel.config, fig, "photon-bdt/photon_bdt_candidates_signal")
    plt.show()

    fig, ax = plt.subplots(layout="constrained")

    he_background.project("photoncandidates").plot(ax=ax)

    ax.set_title("NuMI Run 3b (Background)")

    utils._save_plot(sel.config, fig, "photon-bdt/photon_bdt_candidates_background")
    plt.show()


if __name__ == "__main__":
    main()
