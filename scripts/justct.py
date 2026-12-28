import logging

import awkward as ak
import click
import hist
import matplotlib.pyplot as plt

from sigmazerosearch import defaults, loader, utils
from sigmazerosearch.alg import island
from sigmazerosearch.selection import Selection, signal_def

plt.style.use("plots/sigmazerosearch.tex.mplstyle")


sel, arr = Selection.load_pkl("test_save_state.pkl")

pset = sel.parameters


dead_wire_map = loader.load_dead_wire_map("data/MCC9_channel_list.txt")

logger = logging.getLogger("sigmazerosearch")


@click.group()
def justct():
    # subcommand wrapper
    pass


@justct.command()
@click.option(
    "--eventlists", is_flag=True, help="Write some eventlists for key islands bins"
)
@click.option(
    "--save-ntuple",
    is_flag=True,
    help="Merge island counts with input and save the output",
)
@click.option("--plot", is_flag=True, help="Plot histograms")
@click.option("--small-island-remove", is_flag=True, help="Remove small island")
@click.option("--remove-dead-wires", is_flag=True, help="Remove dead wires")
def count_islands(
    eventlists: bool,
    save_ntuple: bool,
    plot: bool,
    small_island_remove: bool,
    remove_dead_wires: bool,
):
    """
    Calculate islands per event for all planes split by signal and
    background.

    Optionally plots these island distributions as histograms.
    """
    bin_up = 20
    if not small_island_remove:
        pset.ct_island_size = None
        bin_up = 40

    if not remove_dead_wires:
        pset.ct_dead_wire_removal = False

    island_counts = island.count_event_islands(
        arr, pset, dead_wire_map, nu_wires=arr.ct_test_primary_vtx_wires, merge=False
    )

    assert len(island_counts) == len(arr)

    if "weight" not in arr.fields:
        arr["weight"] = 1

    if save_ntuple:
        arr["ct_islands_plane0"] = island_counts.ct_test_islands_plane0
        arr["ct_islands_plane1"] = island_counts.ct_test_islands_plane1
        arr["ct_islands_plane2"] = island_counts.ct_test_islands_plane2

        sel.save_pkl(arr, "test_save_state_withct.pkl")

        # with up.recreate("test_ct_selection_data.root") as fd:
        #     fd.mkrntuple("ct/MergedOutput", arr)

        logger.info(
            "output merged ntuple + CT test output to test_save_state_withct.pkl"
        )

    if plot:
        h = (
            hist.Hist.new.Integer(
                0,
                bin_up,
                name="ct_islands_plane0",
                label="CT Islands (Plane 0)",
                flow=True,
            )
            .Integer(
                0,
                bin_up,
                name="ct_islands_plane1",
                label="CT Islands (Plane 1)",
                flow=True,
            )
            .Integer(
                0,
                bin_up,
                name="ct_islands_plane2",
                label="CT Islands (Plane 2)",
                flow=True,
            )
            .Bool(name="signal")
            .Weight()
        )

        h.fill(
            ct_islands_plane0=island_counts.ct_test_islands_plane0,
            ct_islands_plane1=island_counts.ct_test_islands_plane1,
            ct_islands_plane2=island_counts.ct_test_islands_plane2,
            signal=signal_def(arr),
            weight=arr.weight,
        )

        fig, axs = plt.subplots(
            ncols=1,
            nrows=3,
            figsize=(10, 12.5),
            layout="constrained",
            squeeze=True,
            sharex=True,
        )

        for plane, ax in zip(["0", "1", "2"], axs):
            hs = h.project(f"ct_islands_plane{plane}", "signal").stack("signal")

            hs[0].name = "Background"
            hs[1].name = "Signal"

            hs.plot(ax=ax, density=True)

        axs[0].set_title("NuMI Run 3b")
        axs[0].set_title(
            "CT Test Islands ($> 6$ hits)\nw/ Dead Wire removal",
            loc="left",
        )
        axs[0].legend()

        fig.supylabel("Normalised Event Counts")

        utils._save_plot(defaults.config, fig, "ct/ct_test_islands")
        plt.show()

    if eventlists:
        for name, cond in [
            (
                "events_with_0_islands_plane0_all.list",
                island_counts.ct_test_islands_plane0 == 0,
            ),
            (
                "events_with_0_islands_plane0_background.list",
                (island_counts.ct_test_islands_plane0 == 0) & (~signal_def(arr)),
            ),
            (
                "events_with_0_islands_plane0_signal.list",
                (island_counts.ct_test_islands_plane0 == 0) & (signal_def(arr)),
            ),
            (
                "events_with_geq_10_islands_plane0_signal.list",
                (island_counts.ct_test_islands_plane0 >= 10) & (signal_def(arr)),
            ),
            (
                "events_with_4_islands_plane0_signal.list",
                (island_counts.ct_test_islands_plane0 == 4) & (signal_def(arr)),
            ),
        ]:
            with open(f"eventlists/{name}", "w") as fd:
                utils.print_rse(arr[cond], fd)


@justct.command()
def count_hits():
    """
    Produce histograms of hits per island for all planes split by signal and
    background.
    """
    hit_counts = island.count_island_hits(arr, pset)

    h0 = hist.Hist.new.Integer(
        1, 25, label="Hits per Island (Plane 0)", flow=True
    ).Weight()
    h1 = hist.Hist.new.Integer(
        1, 25, label="Hits per Island (Plane 1)", flow=True
    ).Weight()
    h2 = hist.Hist.new.Integer(
        1, 25, label="Hits per Island (Plane 2)", flow=True
    ).Weight()

    h0.fill(ak.flatten(hit_counts["plane0"]))
    h1.fill(ak.flatten(hit_counts["plane1"]))
    h2.fill(ak.flatten(hit_counts["plane2"]))

    fig, axs = plt.subplots(
        ncols=1,
        nrows=3,
        figsize=(10, 10.5),
        layout="constrained",
        squeeze=True,
        sharex=True,
    )

    for plane, ax in zip(
        [h0, h1, h2],
        axs,
    ):
        plane.plot(ax=ax, flow="sum", yerr=True)

    axs[0].set_title("NuMI Run 3b")

    fig.supylabel("Number of Hits")

    utils._save_plot(defaults.config, fig, "ct/ct_test_hits_per_island")
    plt.show()


if __name__ == "__main__":
    justct()
    # count_hits()
    # count_islands()
