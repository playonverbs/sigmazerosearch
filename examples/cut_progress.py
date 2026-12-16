#!/usr/bin/env python3

# import pickle

# import awkward as ak
# import hist
import matplotlib.pyplot as plt

from sigmazerosearch import defaults
from sigmazerosearch.selection import (
    Cut,
    ParameterSet,
    Sample,
    SampleSet,
    SampleType,
    Selection,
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

nuwro_test_sample = SampleSet(
    Sample(
        "nuwro_test_hyperons",
        "/home/niam/phd/today/2026-06-22/analysisOutput.root",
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
    target_POT=4.9e20,
)

sel = Selection(
    config=defaults.config,
    cuts=[
        Cut("null", defaults.null_cut_nb),
        Cut(
            "has-flash-match",
            defaults.has_flash_match_cut,
            # lambda arr: arr["flash_match_nu_slice_ID"] != -1,
        ),
        Cut(
            "fv",
            # lambda arr: fv.in_active_tpc(
            #     arr["reco_primary_vtx_x"],
            #     arr["reco_primary_vtx_y"],
            #     arr["reco_primary_vtx_z"],
            #     3.0,
            # ),
            defaults.fv_cut_nb,
        ),
        Cut(
            "showers",
            defaults.showers_cut,
            # lambda arr: ak.sum(arr["pfp_trk_shr_score"] < 0.5, axis=1) >= 1,
            # lambda arr: ak.sum(arr["pfp_trk_shr_score"] < 0.5, axis=1) == 1,
        ),
        # Cut(
        #     "enh-showers",
        #     lambda arr: topo.enhanced_shower_cut(arr, pset),
        # ),
        Cut(
            "tracks",
            # lambda arr: ak.sum(arr["pfp_trk_shr_score"] >= 0.5, axis=1) >= 3,
            defaults.tracks_cut,
        ),
        Cut(
            "muon-id",
            # lambda arr: ak.sum(select_mu_candidate(arr, pset), axis=1) >= 1,
            defaults.muon_id_cut_nb,
        ),
        Cut(
            "photon-bdt",
            # lambda arr: ak.sum(arr.pfp_photon_bdt_score >= -0.0179, axis=1) >= 1,
            defaults.photon_bdt_cut,
        ),
        # Cut("distances", defaults.distances_jn_numba),
    ],
    # samples=nuwro_test_sample,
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
# sel.apply_cut(sel.cuts)

sel.cut_summary(header=True, format="md")

# sel.save_pkl(arr, "test_save_state.pkl")

sel.plot_eff_pur()

sel.close_files()

# sel.save_state(arr, "test_save_state.root")

# h = (
#     hist.Hist.new.Integer(
#         0, 20, name="ct_islands_plane0", label="CT Islands (Plane 0)", flow=True
#     )
#     .Integer(0, 20, name="ct_islands_plane1", label="CT Islands (Plane 1)", flow=True)
#     .Integer(0, 20, name="ct_islands_plane2", label="CT Islands (Plane 2)", flow=True)
#     .Bool(name="signal")
#     .Weight()
# )

# isls = island.count_event_islands(
#     arr, pset, sel.dead_wire_map, arr.ct_test_primary_vtx_wires
# )

# h.fill(
#     ct_islands_plane0=isls.ct_test_islands_plane0,
#     ct_islands_plane1=isls.ct_test_islands_plane1,
#     ct_islands_plane2=isls.ct_test_islands_plane2,
#     signal=signal_def(arr),
#     weight=arr.weight,
# )

# fig, ax = plt.subplots(figsize=(10,6), layout="constrained")

# hs = h.stack("signal")

# hs[0].name = "Background"
# hs[1].name = "Signal"

# hs.plot(ax=ax, density=True)
# ax.legend()
# ax.set_title("NuMI Run 3b")
# ax.set_title("CT Test Islands", loc="left")

# utils._save_plot(sel.config, fig, "ct/ct_test_islands_minlength_norm")
# plt.show()

# with open("ct_island_count.pkl", "wb") as f:
#     pickle.dump(h, f)

# sel.plot_eff_pur()

# h = sel.hist_at(sel.cuts[-1:], dim="event")

# h.project("Tracks", "Showers").plot2d()
