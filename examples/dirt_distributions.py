#!/usr/bin/env python3
from pathlib import Path

import hist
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
        "flash_match_nu_slice_ID",
        "reco_primary_vtx_inFV",
        "reco_primary_vtx_x",
        "reco_primary_vtx_y",
        "reco_primary_vtx_z",
        "pfp_trk_shr_score",
        "mc_nu_pdg",
        "mc_ccnc",
        "mc_mode",
        "mc_decay_mom",
        "mc_decay_pdg",
        "mc_hyperon_pdg",
        "mc_nu_pos_x",
        "mc_nu_pos_y",
        "mc_nu_pos_z",
        "mc_decay_pdg",
        "trk_llrpid",
        "trk_length",
        "trk_start_x",
        "trk_start_y",
        "trk_start_z",
        "pfp_true_pdg",
        "pfp_true_length",
        "pfp_photon_bdt_score",
    ],
)

sel = Selection(
    config=conf,
    cuts=[
        Cut(
            "has-flash-match",
            lambda arr: arr["flash_match_nu_slice_ID"] != -1,
        ),
        # Cut(
        #     "fv",
        #     # lambda arr: arr["reco_primary_vtx_inFV"],
        #     lambda arr: fv.in_active_tpc(
        #         arr.reco_primary_vtx_x,
        #         arr.reco_primary_vtx_y,
        #         arr.reco_primary_vtx_z,
        #         padding=0.0,
        #     ),
        # ),
        # Cut(
        #     "tracks",
        #     lambda arr: utils.npfp(arr, "track") >= 3,
        # ),
        # Cut(
        #     "showers",
        #     lambda arr: utils.npfp(arr, "shower") >= 1,
        # ),
        # Cut(
        #     "muon-id",
        #     lambda arr: ak.sum(muon.select_mu_candidate(arr, pset), axis=1) >= 1,
        # ),
        # Cut(
        #     "photon-bdt",
        #     lambda arr: ak.sum(arr.pfp_photon_bdt_score >= -0.0179, axis=1) >= 1,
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
    label="nominal",
)

sel.samples.as_table()
sel.open_files()

arr = sel.apply_cut(sel.cuts, accumulate=True)

sel.cut_summary(header=True, format="md")

padded_fv = fv.fv_with_padding((fv.FV_x, fv.FV_y, fv.FV_z), 3.0)

h = (
    hist.Hist.new.Regular(
        100, 0, 257, name="reco_nu_x", label=r"Reco $\nu$ x [cm]", flow=True
    )
    .Regular(100, -116, 117.5, name="reco_nu_y", label=r"Reco $\nu$ y [cm]", flow=True)
    .Regular(100, 0, 1040, name="reco_nu_z", label=r"Reco $\nu$ z [cm]", flow=True)
    .StrCategory([x.name for x in SampleType], name="sampletype", label="Sample")
    .Bool(name="signal", label="Signal")
    .Weight()
)

h_r_wall = (
    hist.Hist.new.Regular(
        150, 0, 120, name="min_r", label=r"$R$ to wall [cm]", flow=True
    )
    .StrCategory([x.name for x in SampleType], name="sampletype", label="Sample")
    .Bool(name="signal", label="Signal")
    .Weight()
)

h.fill(
    reco_nu_x=arr.reco_primary_vtx_x,
    reco_nu_y=arr.reco_primary_vtx_y,
    reco_nu_z=arr.reco_primary_vtx_z,
    sampletype=arr.sample,
    signal=signal_def(arr),
    weight=arr.weight,
)

h_r_wall.fill(
    # reco_nu_x=arr.reco_primary_vtx_x,
    # reco_nu_y=arr.reco_primary_vtx_y,
    # reco_nu_z=arr.reco_primary_vtx_z,
    min_r=fv.r_to_closest_wall(
        arr.reco_primary_vtx_x, arr.reco_primary_vtx_y, arr.reco_primary_vtx_z
    ),
    sampletype=arr.sample,
    signal=signal_def(arr),
    weight=arr.weight,
)

for i, var in enumerate(("reco_nu_x", "reco_nu_y", "reco_nu_z")):
    # fig, ax = plt.subplots(figsize=(8, 6), layout="constrained")
    fig, ax = plt.subplots(layout="constrained")

    hs = h.stack("sampletype").project(var)
    hs = hist.Stack.from_iter(filter(lambda s: not s.empty(), hs))

    hs.plot(ax=ax, histtype="fill", stack=True)
    h.project(var).plot(ax=ax, histtype="band")

    ax.axvline(padded_fv[i][0], c="grey", linestyle="dashed", label="FV edges")
    ax.axvline(padded_fv[i][1], c="grey", linestyle="dashed")

    if i == 2:
        ax.axvspan(
            *fv.dead_region_z,
            color="gainsboro",
            alpha=0.65,
            zorder=-1,
            label="Dead Region",
        )

    utils.hist_bin_label(ax, hs, "Events", "cm")
    ax.legend()

    utils._save_plot(sel.config, fig, f"dirt_inv/{var}_per_sample")
    plt.show()

fig, ax = plt.subplots(figsize=(8, 6), layout="constrained")

hs = h_r_wall[{"min_r": np.s_[::3j]}].stack("sampletype").project("min_r")
hs = hist.Stack.from_iter(filter(lambda s: not s.empty(), hs))

hs.plot(ax=ax, histtype="fill", stack=True)
h_r_wall.project("min_r")[::3j].plot(ax=ax, histtype="band")

utils.hist_bin_label(ax, hs, "Events", "cm")
ax.legend()

utils._save_plot(sel.config, fig, "dirt_inv/min_r_per_sample")
plt.show()

fig, ax = plt.subplots(figsize=(8, 6), layout="constrained")

hs = h_r_wall[{"min_r": np.s_[0j:15j]}].stack("sampletype").project("min_r")
hs = hist.Stack.from_iter(filter(lambda s: not s.empty(), hs))

hs.plot(ax=ax, histtype="fill", stack=True)
h_r_wall.project("min_r")[0j:15j].plot(ax=ax, histtype="band")

utils.hist_bin_label(ax, hs, "Events", "cm")
ax.legend()

utils._save_plot(sel.config, fig, "dirt_inv/min_r_per_sample_zoomed")
plt.show()
