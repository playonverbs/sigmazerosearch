"""
Provides default definitions for parameters and configuration options.

Currently the only additions here are the equivalent frozen 'tunes' created in the
Lambda analysis. These are prepended with `cthorpe_` to label as them being
from that analysis.
"""

from pathlib import Path

import awkward as ak
import numba as nb
import numpy as np
import vector as vec

from sigmazerosearch import utils
from sigmazerosearch.alg import fv
from sigmazerosearch.alg.muon import select_mu_candidate, select_mu_candidate_nb
from sigmazerosearch.general import Config
from sigmazerosearch.selection import ParameterSet

cthorpe_FHC_Tune_325 = ParameterSet(
    min_length=10,
    max_separation=1,
    separation_cut=3,
    pid_cut=0.6,
    proton_pid_cut=0.1,
    pion_pid_cut=-0.1,
    w_lambda_min=1,
    w_lambda_max=2,
)
"""
Corresponds to [Frozen FHC Tune 325](https://github.com/cthorpe123/HyperonAnalysis/blob/master/ParameterSets/Parameters.h#L29)
"""

cthorpe_RHC_Tune_397 = ParameterSet(
    min_length=10,
    max_separation=1,
    separation_cut=3,
    pid_cut=0.6,
    proton_pid_cut=0.1,
    pion_pid_cut=-0.1,
    w_lambda_min=1,
    w_lambda_max=2,
)
"""
Corresponds to [Frozen RHC Tune 397](https://github.com/cthorpe123/HyperonAnalysis/blob/master/ParameterSets/Parameters.h#L53)
"""

npatel_RHC_Tune = ParameterSet(
    min_length=10,
    max_separation=1,
    separation_cut=3,
    pid_cut=0.6,
    proton_pid_cut=0.1,
    pion_pid_cut=-0.1,
    w_lambda_min=1,
    w_lambda_max=2,
    ct_island_size=6,
)

config = Config(
    plot_save=True,
    plot_dir=Path("plots/"),
    data_dir=Path("data/"),
    plot_format=["png", "svg"],
    perf_percent=True,
    iterate=True,
    iterate_step="60 MB",
    branch_list=[
        "run",
        "subrun",
        "event",
        "flash_match_nu_slice_ID",
        "reco_primary_vtx_inFV",
        "reco_primary_vtx_x",
        "reco_primary_vtx_y",
        "reco_primary_vtx_z",
        "pfp_trk_shr_score",
        "mc_nu_pdg",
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
        # "trk_end_x",
        # "trk_end_y",
        # "trk_end_z",
        "pfp_x",
        "pfp_y",
        "pfp_z",
        "trk_dir_x",
        "trk_dir_y",
        "trk_dir_z",
        "shr_dir_x",
        "shr_dir_y",
        "shr_dir_z",
        "pfp_photon_bdt_score",
        # "pfpnplanehits_U",
        # "pfpnplanehits_V",
        # "pfpnplanehits_Y",
        # "ct_test_window_plane0",
        # "ct_test_window_plane1",
        # "ct_test_window_plane2",
        # "ct_test_primary_vtx_wires",
    ],
)

config_no_window = config.with_(
    {
        "branch_list": [
            "run",
            "subrun",
            "event",
            "flash_match_nu_slice_ID",
            "reco_primary_vtx_inFV",
            "reco_primary_vtx_x",
            "reco_primary_vtx_y",
            "reco_primary_vtx_z",
            "pfp_trk_shr_score",
            "mc_nu_pdg",
            "mc_mode",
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
            "pfp_photon_bdt_score",
            "pfp_true_pdg",
            "pfp_x",
            "pfp_y",
            "pfp_z",
            "pfpnplanehits_U",
            "pfpnplanehits_V",
            "pfpnplanehits_Y",
            "shr_length",
        ]
    }
)

config_no_bdt = config.with_(
    {
        "branch_list": [
            "run",
            "subrun",
            "event",
            "flash_match_nu_slice_ID",
            "reco_primary_vtx_inFV",
            "reco_primary_vtx_x",
            "reco_primary_vtx_y",
            "reco_primary_vtx_z",
            "pfp_trk_shr_score",
            "pfp_true_pdg",
            "pfp_true_origin",
            "mc_nu_pdg",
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
            "ct_test_window_plane0",
            "ct_test_window_plane1",
            "ct_test_window_plane2",
            "ct_test_primary_vtx_wires",
            "shr_length",
            "shr_open_angle",
            "pfpnplanehits_U",
            "pfpnplanehits_V",
            "pfpnplanehits_Y",
        ]
    }
)


def null_cut(arr):
    """A cut that accepts all input events"""
    return len(arr) * [True]


@nb.jit
def null_cut_nb(arr):
    return np.ones(len(arr), dtype=np.bool_)


def has_flash_match_cut(arr):
    """Ensures a microboone-IDed slice has been selected"""
    return arr["flash_match_nu_slice_ID"] != -1


# @nb.jit
# def has_flash_match_cut_nb(arr):
#     out = np.zeros(len(arr), dtype=np.bool_)
#
#     for i, records in enumerate(arr):
#         if records.flash_match_nu_slice_ID != -1:
#             out[i] = True
#
#     return out


def fv_cut(arr):
    return fv.in_active_tpc(
        arr["reco_primary_vtx_x"],
        arr["reco_primary_vtx_y"],
        arr["reco_primary_vtx_z"],
        3.0,
    )


@nb.jit
def fv_cut_nb(arr):
    return fv.in_active_tpc_nb(arr, 3.0)


def showers_cut(arr):
    return (ak.sum(arr["pfp_trk_shr_score"] < 0.5, axis=1) >= 1) & (
        ak.sum(arr["pfp_trk_shr_score"] < 0.5, axis=1) <= 2
    )


def tracks_cut(arr):
    return ak.sum(arr["pfp_trk_shr_score"] >= 0.5, axis=1) >= 3


def muon_id_cut(pset):
    def func(arr: ak.Array):
        return ak.sum(select_mu_candidate(arr, pset), axis=1) >= 1

    return func


@nb.jit
def muon_id_cut_nb(arr):
    return select_mu_candidate_nb(arr)


def photon_bdt_cut(arr):
    return (
        ak.sum(
            (arr.pfp_photon_bdt_score >= -0.0179) & (arr.pfp_trk_shr_score < 0.5),
            axis=1,
        )
        >= 1
    )


@nb.jit
def compute_dist(record, idx, idy):
    if (idx == -1) or (idy == -1):
        return 999.9
    return (
        vec.obj(
            x=record.trk_start_x[idx],
            y=record.trk_start_y[idx],
            z=record.trk_start_z[idx],
        )
        - vec.obj(
            x=record.trk_start_x[idy],
            y=record.trk_start_y[idy],
            z=record.trk_start_z[idy],
        )
    ).mag


@nb.jit
def compute_displacement(record, idx):
    if idx == -1:
        return 999.9
    return (
        vec.obj(
            x=record.trk_start_x[idx],
            y=record.trk_start_y[idx],
            z=record.trk_start_z[idx],
        )
        - vec.obj(
            x=record.reco_primary_vtx_x,
            y=record.reco_primary_vtx_y,
            z=record.reco_primary_vtx_z,
        )
    ).mag


@nb.jit
def distances_jn_numba(arr: ak.Array):
    out = np.zeros(len(arr), dtype=np.bool_)

    for i, records in enumerate(arr):
        muonc = -1
        pionc = -1
        protonc = -1
        showerc1 = -1
        # showerc2 = -1 # FIXME: fix lexical scoping issue here and in pfp loop

        # muon candidate
        for j in range(len(records.pfp_trk_shr_score)):
            if (
                (records.pfp_trk_shr_score[j] > 0.5)
                and (records.trk_length[j] > 10.0)
                and (compute_displacement(records, j) < 1.0)
                and (
                    (muonc == -1) or (records.trk_llrpid[j] > records.trk_llrpid[muonc])
                )
            ):
                muonc = j

        # pion candidate
        for j in range(len(records.pfp_trk_shr_score)):
            if j == muonc:
                continue
            if (records.pfp_trk_shr_score[j] > 0.5) and (
                (pionc == -1) or (records.trk_llrpid[j] > records.trk_llrpid[pionc])
            ):
                pionc = j

        # proton candidate
        for j in range(len(records.pfp_trk_shr_score)):
            if j == pionc:
                continue
            if (records.pfp_trk_shr_score[j] > 0.5) and (
                (protonc == -1) or (records.trk_llrpid[j] < records.trk_llrpid[protonc])
            ):
                protonc = j

        # shower candidate (based on being closest to the vertex)
        showerc_dist = 1e9
        for j in range(len(records.pfp_trk_shr_score)):
            if (j == pionc) or (j == muonc) or (j == protonc):
                continue
            if records.pfp_trk_shr_score[j] < 0.5:
                dist = compute_displacement(records, j)
                if showerc1 == -1:
                    showerc1 = j
                    showerc_dist = dist
                elif dist < showerc_dist:
                    # showerc2 = showerc1
                    showerc1 = j
                    showerc_dist = dist

        if (
            (compute_dist(records, pionc, protonc) < 20.0)
            and (compute_dist(records, muonc, pionc) < 30.0)
            and (compute_dist(records, muonc, protonc) < 20.0)
            and (compute_dist(records, showerc1, muonc) < 100.0)
            and (compute_dist(records, showerc1, pionc) < 100.0)
            and (compute_dist(records, showerc1, protonc) < 100.0)
        ):
            out[i] = True

    return out


def distances_jn_cut(arr: ak.Array):
    def disp_diff(disp: ak.Array, cond1: ak.Array, cond2: ak.Array):
        """Helper to get the difference between two subconditions of disp"""
        return ak.firsts(ak.drop_none(disp.mask[cond1], axis=1)) - ak.firsts(
            ak.drop_none(disp.mask[cond2], axis=1)
        )

    disps = vec.zip(
        {
            "x": arr.trk_start_x,
            "y": arr.trk_start_y,
            "z": arr.trk_start_z,
        }
    )

    muon_candidate = (
        (arr.trk_llrpid > 0.6)
        & (arr.trk_length > 10.0)
        & ak.fill_none(
            utils.displacement(arr, "trk_start_x", "trk_start_y", "trk_start_z") < 1.0,
            [],
            axis=0,
        )
    )

    # fails when muon candidate conflicts instead of choosing the lower valued PID score
    pion_candidate = (
        (arr.pfp_trk_shr_score > 0.5)
        # & (~muon_candidate)
        & (arr.trk_llrpid == ak.max(arr.trk_llrpid, axis=1, keepdims=True))
    )

    # fails when pion candidate conflicts instead of choosing the lower valued PID score
    proton_candidate = (
        (arr.pfp_trk_shr_score > 0.5)
        & (~pion_candidate)
        & (arr.trk_llrpid == ak.min(arr.trk_llrpid, axis=1, keepdims=True))
    )

    return ak.fill_none(
        (
            (disp_diff(disps, proton_candidate, pion_candidate).mag < 20)
            & (disp_diff(disps, proton_candidate, muon_candidate).mag < 20)
            & (disp_diff(disps, pion_candidate, muon_candidate).mag < 30)
        ),
        False,
    )
