import awkward as ak
import numba as nb
import numpy as np
import vector as vec

from sigmazerosearch.selection import ParameterSet
from sigmazerosearch.utils import displacement


def select_mu_candidate(arr: ak.Array, pset: ParameterSet) -> ak.Array:
    """
    Apply conditions for a muon ID cut using parameters.

    Parameters used:

    1. Muon PID cut: <project:#ParameterSet.pid_cut>
    2. Minimum length: <project:#ParameterSet.min_length>
    3. Max separation: <project:#ParameterSet.max_separation>
    """
    # XXX: Check that this works for one pfp that satisfies all conditions
    mask = ak.fill_none(
        (
            (arr["trk_llrpid"] > pset.pid_cut)
            & (arr["trk_length"] > pset.min_length)
            & (
                displacement(arr, "trk_start_x", "trk_start_y", "trk_start_z")
                < pset.max_separation
            )
        ),
        [],
        axis=0,
    )
    return mask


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
def select_mu_candidate_nb(arr):
    out = np.zeros(len(arr), dtype=np.bool_)

    for i, records in enumerate(arr):
        for j in range(len(records.pfp_trk_shr_score)):
            if (
                (records.pfp_trk_shr_score[j] > 0.5)
                and (records.trk_length[j] > 10.0)
                and (records.trk_llrpid[j] > 0.6)
                and (compute_displacement(records, j) < 1.0)
            ):
                out[i] = True

    return out
