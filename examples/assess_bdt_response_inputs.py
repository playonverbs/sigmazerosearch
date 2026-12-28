from pathlib import Path

import awkward as ak
import hist
import matplotlib.pyplot as plt

import sigmazerosearch.utils as utils
from sigmazerosearch.alg import fv
from sigmazerosearch.general import Config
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
            "pfp_x",
            "pfp_y",
            "pfp_z",
            "shr_open_angle",
            "shr_length",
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

    signal_cond = (array.pfp_trk_shr_score <= 0.5) & (
        array.pfp_true_origin == OriginType.SigmaZero.value
    )

    background_cond = (array.pfp_trk_shr_score <= 0.5) & (
        array.pfp_true_origin != OriginType.SigmaZero.value
    )

    n_signal = ak.sum(signal_cond)
    n_background = ak.sum(background_cond)

    print(f"final cut: {sel.cuts[-1].name}")
    print(f"num signal pfps: {n_signal}")
    print(f"num background pfps: {n_background}")

    # histogram containing PFP values after BDT score cut is applied
    h = (
        hist.Hist.new.Regular(
            50, 0, 0.5, name="trkshrscore", label="Track/Shower Score"
        )
        .Regular(50, 0, 600, name="nusep", label=r"$\nu$-shower separation [cm]")
        .Regular(50, -1, 1, name="llrpid", label="Track LLRPID")
        # .Regular(50, 0.0, 0.8, name="openangle", label="Shower Opening Angle [rad]")
        .Regular(50, 0, 500, name="shrlength", label="Shower Length [cm]")
        .Bool(name="signalevt", label="Signal Event")
        .Bool(name="signalpfp", label="Signal PFP")
        .Weight()
    )

    bdt_cond = (
        array.pfp_photon_bdt_score >= -0.0179
    )  # & (array.pfp_trk_shr_score <= 0.5)

    h.fill_flattened(
        trkshrscore=array.pfp_trk_shr_score[bdt_cond],
        nusep=utils.displacement(array, "pfp_x", "pfp_y", "pfp_z")[bdt_cond],
        llrpid=array.trk_llrpid[bdt_cond],
        # openangle=array.shr_open_angle[bdt_cond],
        shrlength=array.shr_length[bdt_cond],
        signalevt=signal_def(array),
        signalpfp=signal_cond[bdt_cond],
        weight=array.weight,
    )

    for axis, unit in (
        ("trkshrscore", None),
        ("nusep", "cm"),
        ("llrpid", None),
        # ("openangle", "rad"),
        ("shrlength", "cm"),
    ):
        fig, ax = plt.subplots(layout="constrained")

        st = h.project(axis, "signalpfp").stack("signalpfp")
        st[True].name = r"Signal"
        st[False].name = r"Background"

        # st.plot(ax=ax, histtype="band", alpha=0.2, hatch=None, density=True)
        # st.plot(ax=ax, yerr=False, density=True)

        st[False].plot(
            ax=ax, histtype="band", fc="tab:orange", alpha=0.2, hatch=None, density=True
        )
        st[False].plot(
            ax=ax, color="tab:orange", yerr=False, label="Background", density=True
        )

        st[True].plot(
            ax=ax, histtype="band", fc="tab:blue", alpha=0.2, hatch=None, density=True
        )
        st[True].plot(ax=ax, color="tab:blue", yerr=False, label="Signal", density=True)

        ax.set_title("NuMI Run 3b")
        ax.set_title("Photon BDT Outputs", loc="left")

        utils.hist_bin_label(ax, st, "PFPs (arb.)", unit)

        ax.legend()
        utils._save_plot(sel.config, fig, f"photon-bdt/showers_post_bdt_cut_{axis}")
        plt.show()


if __name__ == "__main__":
    main()
