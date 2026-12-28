#!/usr/bin/env python3
from pathlib import Path

import hist
import matplotlib.pyplot as plt

from sigmazerosearch import utils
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
        "mc_nu_pdg",
        "mc_hyperon_pdg",
        "mc_nu_pos_x",
        "mc_nu_pos_y",
        "mc_nu_pos_z",
        "mc_decay_pdg",
        "flash_match_nu_slice_ID",
        "reco_primary_vtx_inFV",
        "reco_primary_vtx_x",
        "reco_primary_vtx_y",
        "reco_primary_vtx_z",
    ],
)

sel = Selection(
    config=conf,
    cuts=[
        Cut("flash-match", lambda arr: arr["flash_match_nu_slice_ID"] != -1),
    ],
    samples=SampleSet(
        Sample(
            "hyperon",
            # "/home/niam/phd/data/hyperons/multiSlice/run3b_RHC/analysisOutputRHC_mSlice_cthorpe_make_hyperon_events_numi_rhc_run3b_hyperon_reco2_reco2.root",
            "/home/niam/phd/data/hyperons/multiSlice/run3b_RHC/cttest/analysisOutputRHC_mSlice_cttest_nuslice_Hyperon_cthorpe_make_hyperon_events_numi_run3b_hyperon_reco2_reco2.root",
            # "/home/niam/phd/data/hyperons/multiSlice/run3b_RHC/cttest/analysisOutputRHC_mSlice_Hyperon_cthorpe_make_hyperon_events_numi_run3b_hyperon_reco2_reco2.root",
            SampleType.Hyperon,
            None,
        ),
        Sample(
            "background_all",
            # "/home/niam/phd/data/hyperons/multiSlice/run3b_RHC/analysisOutputRHC_mSlice_Background_all.root",
            "/home/niam/phd/data/hyperons/multiSlice/run3b_RHC/cttest/analysisOutputRHC_mSlice_cttest_nuslice_Background_all_prodgenie_numi_uboone_overlay_rhc_mcc9_run3b.root",
            # "/home/niam/phd/data/hyperons/multiSlice/run3b_RHC/cttest/analysisOutputRHC_mSlice_Background_prodgenie_numi_uboone_overlay_rhc_mcc9_run3b.root",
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
    hist.Hist.new.Regular(100, -10, 265, name="reco_nu_x", label=r"Reco $\nu$ $x$ [cm]")
    .Regular(100, -120, 120, name="reco_nu_y", label=r"Reco $\nu$ $y$ [cm]")
    .Regular(100, -10, 1050, name="reco_nu_z", label=r"Reco $\nu$ $z$ [cm]")
    .Bool(name="inFV", label=r"Reco $\nu$ in FV")
    .StrCategory([x.name for x in SampleType], name="sampletype", label="Sample")
    .Bool(name="signal", label="Signal")
    .Double()
)

h.fill(
    reco_nu_x=arr.reco_primary_vtx_x,
    reco_nu_y=arr.reco_primary_vtx_y,
    reco_nu_z=arr.reco_primary_vtx_z,
    inFV=arr.reco_primary_vtx_inFV,
    sampletype=arr.sample,
    signal=signal_def(arr),
    weight=arr["weight"],
)

h_signal = h[{"signal": True}]
h_background = h[{"signal": False}]


def reco_nu_pos_plots():
    for var in ("reco_nu_x", "reco_nu_y", "reco_nu_z"):
        fig, ax = plt.subplots(layout="constrained")
        # fig, ax = plt.subplots(figsize=(8, 6), layout="constrained")

        hs = h.stack("sampletype").project(var)
        hs = hist.Stack.from_iter(filter(lambda s: not s.empty(), hs))

        hs.plot(ax=ax, histtype="fill", stack=True)
        h.project(var).plot(ax=ax, histtype="band")

        utils.hist_bin_label(ax, hs, "Events", "cm")
        ax.legend()

        utils._save_plot(sel.config, fig, f"fv/{var}_per_sample")
        plt.show()


reco_nu_pos_plots()
