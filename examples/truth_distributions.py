#!/usr/bin/env python3
from fractions import Fraction as frac
from pathlib import Path

import awkward as ak
import hist
import matplotlib.pyplot as plt
import numpy as np
import particle as part
import scipy.stats
import vector
from matplotlib.ticker import FuncFormatter, MultipleLocator

from sigmazerosearch import utils
from sigmazerosearch.alg import fv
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
        "mc_sigmazero_photon_mom",
        "mc_sigmazero_photon_start_x",
        "mc_sigmazero_photon_start_y",
        "mc_sigmazero_photon_start_z",
        "mc_sigmazero_photon_end_x",
        "mc_sigmazero_photon_end_y",
        "mc_sigmazero_photon_end_z",
        "mc_sigmazero_lambda_mom",
        "mc_sigmazero_lambda_start_x",
        "mc_sigmazero_lambda_start_y",
        "mc_sigmazero_lambda_start_z",
        "mc_sigmazero_lambda_end_x",
        "mc_sigmazero_lambda_end_y",
        "mc_sigmazero_lambda_end_z",
        "mc_lepton_mom",
        "mc_lepton_start_x",
        "mc_lepton_start_y",
        "mc_lepton_start_z",
        "mc_lepton_end_x",
        "mc_lepton_end_y",
        "mc_lepton_end_z",
        "mc_nu_pos_x",
        "mc_nu_pos_y",
        "mc_nu_pos_z",
        "mc_decay_pdg",
        "mc_decay_start_x",
        "mc_decay_start_y",
        "mc_decay_start_z",
        "mc_decay_end_x",
        "mc_decay_end_y",
        "mc_decay_end_z",
        "mc_decay_mom",
        "trk_llrpid",
        "trk_length",
        "trk_start_x",
        "trk_start_y",
        "trk_start_z",
        "pfp_true_pdg",
        "pfp_true_length",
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
    hist.Hist.new.Regular(
        25, 0, 0.4, name="photonenergy", label=r"True $E_\gamma$ [GeV]", flow=True
    )
    .Regular(25, 0, 3, name="lambdamom", label=r"True $p_\Lambda$ [GeV]", flow=True)
    .Regular(
        25,
        0,
        np.pi,
        name="photonmu",
        label=r"True $\theta_{\gamma \mu}$ [rad]",
        flow=True,
    )
    .Regular(
        25,
        0,
        np.pi,
        name="lambdamu",
        label=r"True $\theta_{\Lambda \mu}$ [rad]",
        flow=True,
    )
    .Regular(25, 0, 10, name="muonmom", label=r"True $p_\mu$ [GeV]", flow=True)
    .Bool(name="signal", label="Signal")
    .Weight()
)

h2 = (
    hist.Hist.new.Regular(
        50, 0, 750, name="muonlength", label=r"True $\mu$ length [cm]", overflow=True
    )
    .Regular(
        50,
        0,
        25,
        name="lambdalength",
        label=r"True $\Lambda$ length [cm]",
        overflow=True,
    )
    # .Regular(25, 0, 100, name="protonlength", label=r"True $p$ length [cm]")
    # .Regular(25, 0, 100, name="pilength", label=r"True $\pi$ length [cm]")
    .Bool(name="signal", label="Signal")
    .Weight()
)

h3 = (
    hist.Hist.new
    # .Regular(
    #     50, 0, 25, name="nusepdecay", label=r"True $\nu - \Lambda$ daughter separation [cm]", overflow=True
    # )
    .Regular(
        50,
        0,
        40,
        name="decaylength",
        label=r"True $\Lambda$ daughter length [cm]",
        overflow=True,
    )
    .Regular(
        50,
        0,
        2,
        name="decaymom",
        label=r"True $\Lambda$ daughter momentum [GeV]",
        overflow=True,
    )
    .IntCategory(
        list(PDG),
        name="truedecaypdg",
        label=r"True $\Lambda$ daughter PDG",
        growth=True,
    )
    .Bool(name="signal", label="Signal")
    .Weight()
)

h4 = (
    hist.Hist.new.Regular(
        50,
        -1,
        1,
        name="nu_vtx_pull_x",
        label=r"$(x_\mathrm{true} - x_\mathrm{reco}) / x_\mathrm{true}$",
    )
    .Regular(
        50,
        -1,
        1,
        name="nu_vtx_pull_y",
        label=r"$(y_\mathrm{true} - y_\mathrm{reco}) / y_\mathrm{true}$",
    )
    .Regular(
        50,
        -1,
        1,
        name="nu_vtx_pull_z",
        label=r"$(z_\mathrm{true} - z_\mathrm{reco}) / z_\mathrm{true}$",
    )
    .Bool(name="signal", label="Signal")
    .Weight()
)

h5 = (
    hist.Hist.new.Regular(
        100,
        -50,
        50,
        name="nu_vtx_delta_x",
        label=r"$(x_\mathrm{true} - x_\mathrm{reco})$ [cm]",
    )
    .Regular(
        100,
        -50,
        50,
        name="nu_vtx_delta_y",
        label=r"$(y_\mathrm{true} - y_\mathrm{reco})$ [cm]",
    )
    .Regular(
        100,
        -50,
        50,
        name="nu_vtx_delta_z",
        label=r"$(z_\mathrm{true} - z_\mathrm{reco})$ [cm]",
    )
    .Bool(name="signal", label="Signal")
    .Weight()
)


def opening_angle(arr: ak.Array, idx_a: str, idx_b: str):
    v = vector.zip(
        {
            "x": arr[idx_a + "end_x"] - arr[idx_a + "start_x"],
            "y": arr[idx_a + "end_y"] - arr[idx_a + "start_y"],
            "z": arr[idx_a + "end_z"] - arr[idx_a + "start_z"],
        }
    )
    u = vector.zip(
        {
            "x": arr[idx_b + "end_x"] - arr[idx_b + "start_x"],
            "y": arr[idx_b + "end_y"] - arr[idx_b + "start_y"],
            "z": arr[idx_b + "end_z"] - arr[idx_b + "start_z"],
        }
    )

    return v.deltaangle(u)


def opening_angle_self(arr: ak.Array, idx: str, n_decays: int = 2):
    arr_decay_pairs = arr[ak.num(arr["mc_decay_pdg"], axis=1) == 2]
    v = vector.zip(
        {
            "x": arr_decay_pairs[idx + "end_x"] - arr_decay_pairs[idx + "start_x"],
            "y": arr_decay_pairs[idx + "end_y"] - arr_decay_pairs[idx + "start_y"],
            "z": arr_decay_pairs[idx + "end_z"] - arr_decay_pairs[idx + "start_z"],
        }
    )
    comb = ak.combinations(v, 2, axis=1)

    return comb[:, "0"].deltaangle(comb[:, "1"])


def true_track_length(arr: ak.Array, idx_a: str):
    v = vector.zip(
        {
            "x": arr[idx_a + "end_x"] - arr[idx_a + "start_x"],
            "y": arr[idx_a + "end_y"] - arr[idx_a + "start_y"],
            "z": arr[idx_a + "end_z"] - arr[idx_a + "start_z"],
        }
    )

    return v.mag


def nu_vtx_pull(arr: ak.Array, pull=True):
    if pull:
        return vector.zip(
            {
                "x": (arr["mc_nu_pos_x"] - arr["reco_primary_vtx_x"])
                / arr["mc_nu_pos_x"],
                "y": (arr["mc_nu_pos_y"] - arr["reco_primary_vtx_y"])
                / arr["mc_nu_pos_y"],
                "z": (arr["mc_nu_pos_z"] - arr["reco_primary_vtx_z"])
                / arr["mc_nu_pos_z"],
            }
        )
    else:
        return vector.zip(
            {
                "x": (arr["mc_nu_pos_x"] - arr["reco_primary_vtx_x"]),
                "y": (arr["mc_nu_pos_y"] - arr["reco_primary_vtx_y"]),
                "z": (arr["mc_nu_pos_z"] - arr["reco_primary_vtx_z"]),
            }
        )


# from: https://gist.github.com/vleugelcomplement/aa69e43c3d8b804864ede4a8c056e9cd
def pi_axis_formatter(val, pos, denomlim=10, pi=r"\pi"):
    """
    format label properly
    for example: 0.6666 pi --> 2π/3
               : 0      pi --> 0
               : 0.50   pi --> π/2
    """
    minus = "-" if val < 0 else ""
    val = abs(val)
    ratio = frac(val / np.pi).limit_denominator(denomlim)
    n, d = ratio.numerator, ratio.denominator

    fmt2 = "%s" % d
    if n == 0:
        fmt1 = "0"
    elif n == 1:
        fmt1 = pi
    else:
        fmt1 = r"%s%s" % (n, pi)

    fmtstring = "$" + minus + (fmt1 if d == 1 else r"{%s}/{%s}" % (fmt1, fmt2)) + "$"

    return fmtstring


h.fill(
    photonenergy=arr.mc_sigmazero_photon_mom,
    lambdamom=arr.mc_sigmazero_lambda_mom,
    muonmom=arr.mc_lepton_mom,
    photonmu=opening_angle(arr, "mc_sigmazero_photon_", "mc_lepton_"),
    lambdamu=opening_angle(arr, "mc_sigmazero_lambda_", "mc_lepton_"),
    # sampletype=arr.sample,
    signal=signal_def(arr),
    weight=arr.weight,
)

hs = h[{"signal": True}]

for axis, path in [
    ("photonenergy", "truth/truth_signal_egamma"),
    ("lambdamom", "truth/truth_signal_plambda"),
    ("muonmom", "truth/truth_signal_pmu"),
    ("photonmu", "truth/truth_signal_theta_photonmu"),
    ("lambdamu", "truth/truth_signal_theta_lambdamu"),
]:
    fig, ax = plt.subplots(figsize=(5, 5), layout="constrained")
    hs.project(axis).plot(ax=ax)

    ax.set_title("NuMI Run 3b")
    ax.set_title("Signal Events", loc="left")
    if "theta" in path:
        ax.xaxis.set_major_formatter(FuncFormatter(pi_axis_formatter))
        # setting ticks at proper numbers
        ax.xaxis.set_major_locator(MultipleLocator(base=np.pi / 2))
    utils._save_plot(sel.config, fig, path)
    plt.show()

ppi_cond = ak.any(arr.mc_decay_pdg == 2212, axis=-1) & ak.any(
    arr.mc_decay_pdg == -211, axis=-1
)

h2.fill(
    muonlength=true_track_length(arr, "mc_lepton_"),
    lambdalength=true_track_length(arr, "mc_sigmazero_lambda_"),
    signal=signal_def(arr),
    weight=arr.weight,
)

hs2 = h2[{"signal": True}]

for axis, path in [
    ("muonlength", "truth/truth_signal_muonlength"),
    ("lambdalength", "truth/truth_signal_lambdalength"),
]:
    fig, ax = plt.subplots(figsize=(5, 5), layout="constrained")
    hs2.project(axis).plot(ax=ax)

    ax.set_title("NuMI Run 3b")
    ax.set_title("Signal Events", loc="left")
    utils._save_plot(sel.config, fig, path)
    plt.show()

barr = ak.broadcast_arrays(
    arr.mc_decay_mom,
    true_track_length(arr, "mc_decay_"),
    arr.mc_decay_pdg,
    signal_def(arr),
    arr.weight,
)

h3.fill(
    decaymom=ak.flatten(barr[0]),
    decaylength=ak.flatten(barr[1]),
    truedecaypdg=ak.flatten(barr[2]),
    signal=ak.flatten(barr[3]),
    weight=ak.flatten(barr[4]),
)

p = fv.in_active_tpc(arr.mc_nu_pos_x, arr.mc_nu_pos_y, arr.mc_nu_pos_z)

pull = nu_vtx_pull(arr[p], pull=True)

h4.fill(
    nu_vtx_pull_x=pull.x,
    nu_vtx_pull_y=pull.y,
    nu_vtx_pull_z=pull.z,
    signal=signal_def(arr[p]),
    weight=arr[p].weight,
)

delta = nu_vtx_pull(arr[p], pull=False)

h5.fill(
    nu_vtx_delta_x=delta.x,
    nu_vtx_delta_y=delta.y,
    nu_vtx_delta_z=delta.z,
    signal=signal_def(arr[p]),
    weight=arr[p].weight,
)

for axis, path in [
    ("decaylength", "truth/truth_signal_lambdadaughterlength"),
    ("decaymom", "truth/truth_signal_plambdadaughter"),
]:
    fig, ax = plt.subplots(figsize=(5, 5), layout="constrained")
    h3s = h3[..., True].stack("truedecaypdg").project(axis)
    h3s = hist.Stack.from_iter(filter(lambda s: not s.empty(flow=True), h3s))

    for hi in h3s:
        hi.name = (
            f"${part.Particle.from_pdgid(hi.name).latex_name}$"
            if hi.name != 1
            else "N/A"
        )

    h3s.plot(ax=ax)
    ax.set_title("NuMI Run 3b")
    ax.set_title("Signal Events", loc="left")
    ax.legend()
    utils._save_plot(sel.config, fig, path)
    plt.show()

for axis, path in [
    ("nu_vtx_pull_x", "truth/nu_vtx_pull_x"),
    ("nu_vtx_pull_y", "truth/nu_vtx_pull_y"),
    ("nu_vtx_pull_z", "truth/nu_vtx_pull_z"),
]:
    fig, ax = plt.subplots(figsize=(5, 5), layout="constrained")
    h4.project(axis).plot(ax=ax)

    vals = h4.project(axis).values()

    mu, sigma = scipy.stats.rv_histogram(h4.project(axis).to_numpy()).stats()

    text = rf"$\mu = {mu:.2f}$" + "\n" + rf"$\sigma = {sigma:.2f}$"

    ax.text(0.05, 0.95, text, transform=ax.transAxes, va="top")

    ax.set_title("NuMI Run 3b")
    utils._save_plot(sel.config, fig, path)
    plt.show()

for axis, path in [
    ("nu_vtx_delta_x", "truth/nu_vtx_delta_x"),
    ("nu_vtx_delta_y", "truth/nu_vtx_delta_y"),
    ("nu_vtx_delta_z", "truth/nu_vtx_delta_z"),
]:
    fig, ax = plt.subplots(figsize=(5, 5), layout="constrained")
    h5.project(axis).plot(ax=ax)
    ax.set_title("NuMI Run 3b")
    utils._save_plot(sel.config, fig, path)
    plt.show()


print(f"{ak.min(arr.mc_nu_pos_x, axis=0) = }, {ak.max(arr.mc_nu_pos_x, axis=0) = }")
print(f"{ak.min(arr.mc_nu_pos_y, axis=0) = }, {ak.max(arr.mc_nu_pos_y, axis=0) = }")
print(f"{ak.min(arr.mc_nu_pos_z, axis=0) = }, {ak.max(arr.mc_nu_pos_z, axis=0) = }")
