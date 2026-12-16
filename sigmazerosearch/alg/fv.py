"""
Functions and definitions for a Fiducial Volume (FV) within the detector.

An FV aims to remove areas of suboptimal detector response and areas where
large amounts of 'Dirt' interactions occur.
"""

import awkward as ak
import numba as nb
import numpy as np

__all__ = ["in_active_tpc"]

TPC_CENTER = (126.625, 0.97, 518.5)
TPC_SIDE_LENGTHS = (236.35, 233.0, 1036.8)

Sides = tuple[float, float]
Fv = tuple[Sides, Sides, Sides]

FV_x: Sides = (0.0, 256.35)
FV_y: Sides = (-115.53, 117.47)
FV_z: Sides = (0.1, 1036.9)

dead_region_z = (675.1, 775.1)


def in_active_tpc(x, y, z, padding: float | None = None):
    """
    Given a set of scalar or vector values corresponding to x, y, z
    coordinates, returns if the point(s) are inside of the fiducial volume as
    currently defined by this file.
    """
    if padding is None:
        return np.logical_and.reduce(
            (
                x >= FV_x[0],
                x <= FV_x[1],
                y >= FV_y[0],
                y <= FV_y[1],
                z >= FV_z[0],
                z <= FV_z[1],
                np.logical_or(
                    z <= dead_region_z[0],
                    z >= dead_region_z[1],
                ),
            )
        )
    else:
        return np.logical_and.reduce(
            (
                x >= (FV_x[0] + padding),
                x <= (FV_x[1] - padding),
                y >= (FV_y[0] + padding),
                y <= (FV_y[1] - padding),
                z >= (FV_z[0] + padding),
                z <= (FV_z[1] - padding),
                np.logical_or(
                    z <= dead_region_z[0],
                    z >= dead_region_z[1],
                ),
            )
        )


@nb.jit
def in_active_tpc_nb(arr, padding=0.0):
    out = np.zeros(len(arr), dtype=np.bool_)

    for i, records in enumerate(arr):
        if (
            records.reco_primary_vtx_x >= (FV_x[0] + padding)
            and records.reco_primary_vtx_x <= (FV_x[1] - padding)
            and records.reco_primary_vtx_y >= (FV_y[0] + padding)
            and records.reco_primary_vtx_y <= (FV_y[1] - padding)
            and records.reco_primary_vtx_z >= (FV_z[0] + padding)
            and records.reco_primary_vtx_z <= (FV_z[1] - padding)
            and (
                (records.reco_primary_vtx_z <= dead_region_z[0])
                or records.reco_primary_vtx_z >= dead_region_z[1]
            )
        ):
            out[i] = True

    return out


def r_to_closest_wall(x, y, z):
    """
    Computes the distance from the given point to the closest TPC Fiducial
    Volume boundary as defined by the `FV_{x,y,z}` variables.

    The point is assumed to be in the detector coordinate frame and given in
    units of centimeters.
    """
    return ak.min(
        (
            ak.min((x - FV_x[0], FV_x[1] - x), axis=0),
            ak.min((y - FV_y[0], FV_y[1] - y), axis=0),
            ak.min((z - FV_z[0], FV_z[1] - z), axis=0),
        ),
        axis=0,
    )


def fv_with_padding(sides: Fv, padding: float) -> Fv:
    """
    Provides a new set of side boundaries given a fiducial volume and a padding.
    """
    return tuple([(side[0] + padding, side[1] - padding) for side in sides])
