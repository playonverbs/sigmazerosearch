"""
Mixed utility functions.
"""

import logging
import pathlib
import sys
from enum import IntEnum
from typing import Literal

import awkward as ak
import hist
import numba as nb
import numpy as np
import particle as part
import vector
from matplotlib.axes import Axes
from matplotlib.figure import Figure

from sigmazerosearch.general import Config

logger = logging.getLogger(__name__)


class WireGeometry:
    """
    A suite of methods to convert from MicroBooNE detector coordinates to
    wire,time coordinates for each anode plane. These have been converted from
    the C++ code in <github:cthorpe123/HyperonProduction>. Which is in turn based
    on <docdb:25505>.
    """

    A_W = 3.33328
    C_U = 338.140
    C_V = 2732.53
    C_Y = 4799.19
    A_T = 18.2148
    C_T = 818.351

    cos60 = 0.5
    sin60 = np.sqrt(3.0) / 2.0

    @classmethod
    def pos_to_u(cls, x, y, z):
        return cls.A_W * (-cls.sin60 * y + cls.cos60 * z) + cls.C_U

    @classmethod
    def pos_to_v(cls, x, y, z):
        return cls.A_W * (cls.sin60 * y + cls.cos60 * z) + cls.C_V

    @classmethod
    def pos_to_y(cls, x, y, z):
        return cls.A_W * z + cls.C_Y

    @classmethod
    def pos_to_time(cls, x, y, z):
        return cls.A_T * x + cls.C_T

    @classmethod
    def wire_time_to_window(cls, wire, nu_wire, window_width):
        window_origin = nu_wire - (window_width // 2)
        return wire - window_origin

    @classmethod
    def wire_boundaries(cls):
        """Returns plane wire ID boundaries starting from 1"""
        return np.array([0, 2400, 2400 + 2400, 2400 + 2400 + 3456])


class WireView(IntEnum):
    U = 0
    V = 1
    Y = 2

    def is_collection(self):
        return self is WireView.U

    def is_induction(self):
        return (self is WireView.V) or (self is WireView.Y)

    def to_suffix(self) -> str:
        return f"_plane{self.value}"

    @staticmethod
    def from_suffix(string: str, sep="_") -> "WireView":
        match string.split(sep):
            case [*_, "plane0"]:
                return WireView.U
            case [*_, "plane1"]:
                return WireView.V
            case [*_, "plane2"]:
                return WireView.Y
            case _:
                raise ValueError("could not match to wire plane")


def _save_plot(config: Config, fig: Figure, title: str):
    if config.plot_dir is None:
        raise ValueError("please provide a valid value of config.plot_dir")

    if isinstance(config.plot_format, list):
        for format in config.plot_format:
            fig.savefig(
                pathlib.Path(config.plot_dir / f"{title}.{format}"),
                dpi=300,
                bbox_inches="tight",
            )
            logger.info(
                "saved plot to %s", pathlib.Path(config.plot_dir / f"{title}.{format}")
            )
    else:
        fig.savefig(
            pathlib.Path(config.plot_dir / f"{title}.{config.plot_format}"),
            dpi=300,
            bbox_inches="tight",
        )
        logger.info(
            "saved plot to %s",
            pathlib.Path(config.plot_dir / f"{title}.{config.plot_format}"),
        )


def hist_filter_stack(stack: hist.Stack) -> hist.Stack:
    """
    Takes a stacked histogram and returns the stack with empty histograms
    removed. Useful when unfilled particle types exist.
    """
    return hist.Stack.from_iter(filter(lambda s: not s.empty(), stack))


def hist_label_per_particle(stack: hist.Stack) -> hist.Stack:
    for i in stack:
        i.name = (
            f"${part.Particle.from_pdgid(i.name).latex_name}$"
            if i.name != -1
            else "N/A"
        )
    return stack


def hist_bin_label(
    ax: Axes, hist: hist.Hist | hist.BaseHist, label: str, unit: str | None = None
):
    """Set an axes y-label to a string based on a histograms bin widths and label"""
    ax.set_ylabel(f"{label} / {hist.axes[0].widths[0]:.2g} {unit if unit else ''}")


def hist_exp_label(
    ax: Axes,
    pots: dict[str, float] | None = None,
    label: Literal["Simulation"] | Literal["Prelimiary"] = "Simulation",
    **kwargs,
):
    pot_label = (
        "\n" + "\n".join([f"{key}: {val:.2E}" for key, val in pots.items()])
        if pots
        else ""
    )

    ax.text(
        0.975,
        0.95,
        rf"$\bf{{MicroBooNE\ {label}}}${pot_label}",
        ha="right",
        va="top",
        transform=ax.transAxes,
        **kwargs,
    )


def hist_stats_count(h: hist.BaseHist | hist.Stack, ax: Axes):
    if isinstance(h, hist.Stack):
        pass
    return NotImplemented


def npfp(arr, opt: Literal["track", "shower", "both"] | None = None) -> ak.Array:
    """
    Returns the number of pfps in the given array that are either track-like,
    shower-like, or both.
    """
    trk = arr["pfp_trk_shr_score"] > 0.5
    shr = arr["pfp_trk_shr_score"] < 0.5

    if opt == "both" or opt is None:
        return ak.sum((trk | shr), axis=1)
    elif "track" in opt:
        return ak.sum(trk, axis=1)
    elif "shower" in opt:
        return ak.sum(shr, axis=1)
    else:
        raise TypeError


def displacement(arr, x_i, y_i, z_i) -> ak.Array:
    """
    Compute displacement array from given `x,y,z` array indices to
    `reco_primary_vtx` equivalents.
    """
    v = vector.zip(
        {
            "x": arr["reco_primary_vtx_x"],
            "y": arr["reco_primary_vtx_y"],
            "z": arr["reco_primary_vtx_z"],
        }
    )
    u = vector.zip(
        {
            "x": arr[x_i],
            "y": arr[y_i],
            "z": arr[z_i],
        }
    )

    res = (v - u).mag

    return ak.mask(res, ak.num(res) != 0)  # type: ignore


def separation(
    arr_i: ak.Array,
    arr_j: ak.Array,
    index: str,
    suffixes: list[str] = ["x", "y", "z"],
) -> ak.Array:
    """
    Compute the separation between two <inv:#ak.Array> subsets using the
    partial field name `index` + `suffixes`.
    """

    v = vector.zip(
        {
            "x": arr_i[index + suffixes[0]],
            "y": arr_i[index + suffixes[1]],
            "z": arr_i[index + suffixes[2]],
        }
    )

    u = vector.zip(
        {
            "x": arr_j[index + suffixes[0]],
            "y": arr_j[index + suffixes[1]],
            "z": arr_j[index + suffixes[2]],
        }
    )

    res = (v - u).mag

    return res.mask[ak.num(res) != 0]


def filter_by_rse(arr: ak.Array, run: int, subrun: int, event: int) -> ak.Array:
    """
    Takes an array and either three numbers corresponding to run, subrun, event
    numbers or a list of such numbers
    """
    cond = np.logical_and.reduce(
        (
            arr["run"] == run,
            arr["subrun"] == subrun,
            arr["event"] == event,
        )
    )
    return arr[cond]  # type: ignore


@nb.jit
def match_arrays_by_event(arr1, arr2):
    out = np.zeros(len(arr1) if len(arr1) < len(arr2) else len(arr2), dtype=np.bool_)

    if len(arr1) < len(arr2):
        for i, record_i in enumerate(arr1):
            for j, record_j in enumerate(arr2):
                if (
                    (record_i.event == record_j.event)
                    and (record_i.subrun == record_j.subrun)
                    and (record_i.run == record_j.run)
                ):
                    out[i] = True
    else:
        for i, record_i in enumerate(arr2):
            for j, record_j in enumerate(arr1):
                if (
                    (record_i.event == record_j.event)
                    and (record_i.subrun == record_j.subrun)
                    and (record_i.run == record_j.run)
                ):
                    out[i] = True

    return out


def merge_arrays_by_event(arr1, arr2):
    """arr2 is bigger than arr1"""
    match_arr2 = arr2[match_arrays_by_event(arr1, arr2)]

    out_fields = list(set(match_arr2.fields) - set(arr1.fields))

    out = arr1
    for field in out_fields:
        print("WOOP", field)
        out[field] = match_arr2[field]
        # out = ak.with_field(out, match_arr2[field], where=field)

    return out


def print_rse(arr: ak.Array, file=sys.stdout):
    """
    Print the event details in the format `run subrun event`, the `file`
    parameter can be used to pipe this output to a file (useful for filtering
    upstream).
    """
    for elem in arr:
        print(f"{elem.run} {elem.subrun} {elem.event}", file=file)  # type: ignore
    logger.info(f"output rse numbers for {len(arr)} events to {file.name}")


def file_ok(filename: str, mode: str = "read") -> bool:
    """
    Test file for read/write availability and convert Exceptions to boolean.

    Defaults to checking for read availability.
    """
    try:
        fp = open(filename) if mode == "read" else open(filename, "w")
    except FileNotFoundError:
        logger.warning(f"file {filename} not found")
        return False
    else:
        fp.close()

    return True
