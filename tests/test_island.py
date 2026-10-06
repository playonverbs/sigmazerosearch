import matplotlib.pyplot as plt
import numpy as np
import pytest
import uproot as up

from sigmazerosearch import defaults, loader, utils
from sigmazerosearch.alg import island


@pytest.fixture(
    scope="session",
    params=[
        (0, 100),
        (100, 125),
    ],
)
def event_sample(request):
    entry_low, entry_high = request.param
    with up.open(
        "/home/niam/phd/today/2025-05-29/analysisOutputRHC_mSlice_newflux_Hyperon_cthorpe_make_hyperon_events_numi_run3b_hyperon_reco2_reco2.root"
    ) as fd:
        yield fd.get("ana/OutputTree").arrays(
            entry_start=entry_low, entry_stop=entry_high
        )


@pytest.fixture
def dead_wire_map():
    return loader.load_dead_wire_map("data/MCC9_channel_list.txt")


def test_window_to_map_single(event_sample, benchmark):
    windows = event_sample.ct_test_window_plane0
    benchmark(island._window_to_map, windows[0], 250, 100)


def test_window_to_map_numpy(event_sample, benchmark):
    windows = event_sample.ct_test_window_plane0
    map = benchmark(island._window_to_map_numpy, windows[0], 250, 100)

    # assert np.array_equal(map, island._window_to_map(windows[0], 250, 100))
    plt.matshow(map)
    plt.gca().set_title("_window_to_map")
    plt.matshow(island._window_to_map(windows[0], 250, 100))
    plt.gca().set_title("_window_to_map_numpy")
    plt.show()


def test_window_to_map_diff(event_sample):
    windows = event_sample.ct_test_window_plane0

    map_single = island._window_to_map(windows[0], 250, 100)
    map_numpy = island._window_to_map_numpy(windows[0], 250, 100)

    diff = np.abs(map_numpy - map_single)
    plt.matshow(diff)
    plt.gca().set_title(rf"$|\Delta \mathrm{{map}}|$ [{np.min(diff)}, {np.max(diff)}]")
    plt.show()


def test_simple_island_merge(event_sample):
    rse: tuple[int, ...] = (
        event_sample.run[0],
        event_sample.subrun[0],
        event_sample.event[0],
    )
    windows = event_sample.ct_test_window_plane0

    map_numpy = island._window_to_map_numpy(windows[0], 250, 100)

    islands, n_labels = island._find_map_islands(map_numpy)

    fig, ax = plt.subplots(figsize=(10, 5), layout="constrained")

    ax.matshow(islands)
    ax.axhline(50, color="lightgrey", linestyle="dashed", alpha=0.4)
    ax.set_title("_simple_island_merging -- before")

    utils._save_plot(
        defaults.config,
        fig,
        f"ct/before_island_merging_{'-'.join([str(e) for e in rse])}",
    )  # TODO: add per element labels to show z-values.

    print(islands.dtype)
    print(islands.shape)
    merged_islands, _, combos = island.simple_island_merge(islands, n_labels)

    del fig, ax

    fig, ax = plt.subplots(layout="constrained")

    im = ax.matshow(combos)  # , vmax=30)
    im.set_clim(0, 30)
    ax.set_title("Distance Matrix")
    ax.set_ylabel(r"Island $i_\mathrm{min}$")
    ax.set_xlabel(r"Island $i_\mathrm{max}$")
    fig.colorbar(im, label="Chebyshev distance", extend="max", extendfrac=0.01)

    # annotate each matrix element value
    for i in range(combos.shape[0]):
        for j in range(combos.shape[1]):
            color = "w" if combos[i, j] < 20.0 else "black"
            ax.text(j, i, f"{combos[i, j]:.0f}", ha="center", va="center", color=color)
    utils._save_plot(
        defaults.config, fig, f"ct/distance_matrix_{'-'.join([str(e) for e in rse])}"
    )  # TODO: add per element labels to show z-values.

    del fig, ax

    fig, ax = plt.subplots(figsize=(10, 5), layout="constrained")

    ax.matshow(merged_islands)
    ax.axhline(50, color="lightgrey", linestyle="dashed", alpha=0.4)

    ax.set_title("_simple_island_merging -- after")
    plt.show()


def test_chained_island_methods(event_sample, dead_wire_map):
    rse: tuple[int, ...] = (
        event_sample.run[0],
        event_sample.subrun[0],
        event_sample.event[0],
    )

    def quick_plot(
        map,
        title: str | tuple[str, str],
        figsize: tuple = (10, 5),
        cbar: bool = False,
    ):
        fig, ax = plt.subplots(figsize=figsize, layout="constrained")
        im = ax.matshow(map)

        match title:
            case [main, sub]:
                ax.set_title(main)
                ax.set_title(sub, loc="left")
            case main:
                ax.set_title(main)

        if cbar:
            fig.colorbar(im, ax=ax)

        return ax

    def get_extrema_positions(window, labels):
        maxs = np.zeros((len(labels), 2), dtype=int)
        mins = np.zeros((len(labels), 2), dtype=int)

        for i, label in enumerate(labels):
            coords = np.argwhere(window == label)
            maxs[i] = coords[-1]
            mins[i] = coords[0]
            # maxs[i] = np.max(coords, axis=0)
            # mins[i] = np.min(coords, axis=0)
            # print(i, coords, maxs[i], mins[i])

        return mins, maxs

    windows = event_sample.ct_test_window_plane0
    nu_wires = event_sample.ct_test_primary_vtx_wires

    print(f"Event RSE: {rse}")

    map_numpy = island._window_to_map_numpy(windows[0], 250, 100)
    quick_plot(map_numpy, title="Raw Map")

    map_numpy = island.remove_dead_window_channels(
        map_numpy, dead_wire_map[0], nu_wires[0, 0]
    )
    quick_plot(map_numpy, title="After Dead Wire Removal")

    print(f"{100 - map_numpy.shape[0]} Wires removed")

    islands, n_labels = island._find_map_islands(map_numpy)
    quick_plot(islands, title=("After Island Finding", f"{len(n_labels)} Islands"))
    print(f"Islands found: {n_labels}")

    labelled, n_labels = island.filter_window_sizes(
        (islands, n_labels), defaults.npatel_RHC_Tune
    )
    mins, maxs = get_extrema_positions(labelled, n_labels)
    ax1 = quick_plot(
        labelled,
        title=(r"After Small Island Removal ($< 6$ hits)", f"{len(n_labels)} Islands"),
    )
    ax1.scatter(maxs[:, 1], maxs[:, 0], c="red", marker="x", label="maxs")
    ax1.scatter(mins[:, 1], mins[:, 0], c="green", marker="x", label="maxs")

    print(f"Islands found (after small-island removal): {n_labels}")

    merged_islands, n_labels, dmatrix = island.simple_island_merge(labelled, n_labels)
    ax2 = quick_plot(dmatrix, figsize=(5.5, 5), title="Chebyshev Distance", cbar=True)
    for i in range(dmatrix.shape[0]):
        for j in range(dmatrix.shape[1]):
            color = "w" if dmatrix[i, j] < 20.0 else "black"
            ax2.text(
                j, i, f"{dmatrix[i, j]:.0f}", ha="center", va="center", color=color
            )
    quick_plot(
        merged_islands, title=("After Island Merging", f"{len(n_labels)} Islands")
    )

    print(f"Islands found (after island merging): {len(n_labels)}")
    plt.show()


def test_compare_island_extrema_finding():
    def quick_plot(
        map,
        title: str | tuple[str, str],
        figsize: tuple = (10, 5),
        cbar: bool = False,
    ):
        fig, ax = plt.subplots(figsize=figsize, layout="constrained")
        im = ax.matshow(map)

        match title:
            case [main, sub]:
                ax.set_title(main)
                ax.set_title(sub, loc="left")
            case main:
                ax.set_title(main)

        if cbar:
            fig.colorbar(im, ax=ax)

        return ax

    def get_extrema_positions(window, labels):
        maxs = np.zeros((len(labels), 2), dtype=int)
        mins = np.zeros((len(labels), 2), dtype=int)

        for i, label in enumerate(labels):
            coords = np.argwhere(window == label)
            maxs[i] = coords[-1]
            mins[i] = coords[0]
            # maxs[i] = np.max(coords, axis=0)
            # mins[i] = np.min(coords, axis=0)
            # print(i, coords, maxs[i], mins[i])

        return mins, maxs
