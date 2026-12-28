import sys

import awkward as ak
import click
import matplotlib.pyplot as plt
import uproot as up

from sigmazerosearch import defaults, loader, utils
from sigmazerosearch.alg import island

BRANCH_LIST = [
    "run",
    "subrun",
    "event",
    "ct_test_window_plane0",
    "ct_test_window_plane1",
    "ct_test_window_plane2",
    "ct_test_primary_vtx_wires",
]

plt.style.use("plots/sigmazerosearch.tex.mplstyle")

DEAD_WIRE_MAP = loader.load_dead_wire_map("data/MCC9_channel_list.txt")


def plot_ct_test_window(arr: ak.Array, rse: tuple[int, int, int], save=False):
    time_bins = 500
    n_wires = 100
    run, subrun, event = rse

    fig, axs = plt.subplots(
        figsize=(9, 11),
        nrows=3,
        ncols=1,
        layout="constrained",
        squeeze=True,
        sharex=True,
    )

    for plane, ax in zip(("0", "1", "2"), axs):
        islands = island._window_to_map_numpy(
            arr[0][f"ct_test_window_plane{plane}"], time_bins, n_wires
        )
        ax.imshow(islands, norm="linear", interpolation="none", extent=(0, 250, 0, 100))

        ax.set_title(f"Plane {plane}", loc="left")
        ax.set_xticks(ax.get_xticks(), (30 * ax.get_xticks()).astype(int))
        ax.axhline(50, alpha=0.4, color="grey", linestyle="dashed")

    axs[0].set_title(f"Raw: RSE{rse}")
    axs[2].set_xlabel("Time Tick")
    fig.supylabel("Relative Wire Number")

    if save:
        utils._save_plot(
            defaults.config, fig, f"ct/events/ct_test_map_event_{run}_{subrun}_{event}"
        )

    plt.show()

    # Now plot with dead-wire removal

    fig, axs = plt.subplots(
        # figsize=(9, 11),
        nrows=3,
        ncols=1,
        layout="constrained",
        squeeze=True,
        sharex=True,
    )

    for plane, ax in zip(("0", "1", "2"), axs):
        map = island._window_to_map_numpy(
            arr[0][f"ct_test_window_plane{plane}"], time_bins, n_wires
        )
        map = island.remove_dead_window_channels(
            map,
            DEAD_WIRE_MAP[int(plane)],
            # arr.ct_test_primary_vtx_wires[0][-int(plane) - 1],
            arr.ct_test_primary_vtx_wires[0][int(plane)],
        )
        ax.imshow(map, norm="linear", interpolation="none")

        ax.set_title(f"Plane {plane}", loc="left")
        ax.set_xticks(ax.get_xticks(), (30 * ax.get_xticks()).astype(int))
        # ax.axhline(50, alpha=0.4, color="grey", linestyle="dashed")

    axs[0].set_title(f"Dead Wire Removal: RSE{rse}")
    axs[2].set_xlabel("Time Tick")
    fig.supylabel("Relative Wire Number")

    if save:
        utils._save_plot(
            defaults.config,
            fig,
            f"ct/events/ct_test_map_event_{run}_{subrun}_{event}_no_dead_wires",
        )

    plt.show()

    # Now plot with dead-wire removal and island finding

    fig, axs = plt.subplots(
        # figsize=(9, 11),
        nrows=3,
        ncols=1,
        layout="constrained",
        squeeze=True,
        sharex=True,
    )

    for plane, ax in zip(("0", "1", "2"), axs):
        map = island._window_to_map_numpy(
            arr[0][f"ct_test_window_plane{plane}"], time_bins, n_wires
        )
        map = island.remove_dead_window_channels(
            map,
            DEAD_WIRE_MAP[int(plane)],
            # arr.ct_test_primary_vtx_wires[0][-int(plane) - 1],
            arr.ct_test_primary_vtx_wires[0][int(plane)],
        )
        map = island._find_map_islands(map)
        map, _ = island.filter_window_sizes(map, defaults.npatel_RHC_Tune)
        ax.imshow(map, norm="linear", interpolation="none")

        ax.set_title(f"Plane {plane}", loc="left")
        ax.set_xticks(ax.get_xticks(), (30 * ax.get_xticks()).astype(int))
        # ax.axhline(50, alpha=0.4, color="grey", linestyle="dashed")

    axs[0].set_title(f"Dead Wire Removal: RSE{rse}")
    axs[2].set_xlabel("Time Tick")
    fig.supylabel("Relative Wire Number")

    if save:
        utils._save_plot(
            defaults.config,
            fig,
            f"ct/events/ct_test_map_event_{run}_{subrun}_{event}_no_dead_wires_small_islands",
        )

    plt.show()


@click.command
@click.argument("filename")
@click.option("--rse", nargs=3, required=True, type=int)
@click.option("--save", is_flag=True)
def main(filename: str, rse: tuple[int, int, int], save: bool):
    """
    USAGE:
    uv run scripts/plot_ct_window.py /home/niam/phd/data/hyperons/multiSlice/run3b_RHC/analysisOutputRHC_cttest_Hyperon_ana_hyperon_sigmazero_mSlice_prodgenie_run3b.root --rse $(head -n 1 eventlists/events_with_0_islands_plane0_signal.list)
    """
    run, subrun, event = rse

    print(f"Searching for event with RSE = {run}, {subrun}, {event}")

    with up.open(filename) as fd:
        arr = fd.get("ana/OutputTree").arrays(
            BRANCH_LIST,
            cut=f"(run=={run}) & (subrun=={subrun}) & (event=={event})",
        )

        if ak.num(arr, axis=0) == 0:
            print("No entries found!", file=sys.stderr)
            return

    plot_ct_test_window(arr, rse, save)


if __name__ == "__main__":
    main()
