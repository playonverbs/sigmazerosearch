import os
import sys

import awkward as ak
import click
import hist
import matplotlib.pyplot as plt
import mplhep as mh
import tabulate as tab
import uproot as up

from sigmazerosearch.alg import fv
from sigmazerosearch.selection import signal_def

plt.style.use("plots/sigmazerosearch.tex.mplstyle")

SHARED_FIELDS = [
    "flash_match_nu_slice_ID",
    "mc_hyperon_mom",
    "mc_hyperon_pdg",
    "reco_primary_vtx_x",
    "reco_primary_vtx_y",
    "reco_primary_vtx_z",
    "mc_nu_pos_x",
    "mc_nu_pos_y",
    "mc_nu_pos_z",
    "mc_mode",
    "mc_nu_pdg",
    "mc_decay_pdg",
    "mc_decay_mom",
]
"""Branches to compare or filter prior to comparison"""

TARGET_POT = 4.9e20


@click.group()
@click.version_option()
def cli():
    """d"""


def ratio_plot(
    h1: hist.BaseHist,
    h2: hist.BaseHist,
    axis: str,
    label1: str,
    label2: str,
    integral=False,
):
    num_label = rf"{label1} ({h1.project(axis).sum().value:.2f} $\pm$ {h1.project(axis).sum().variance:.2f})"
    denom_label = rf"{label2} ({h2.project(axis).sum().value:.2f} $\pm$ {h2.project(axis).sum().variance:.2f})"

    h1.project(axis).plot_ratio(
        h2.project(axis),
        rp_ylabel=r"Ratio",
        rp_num_label=num_label,
        rp_denom_label=denom_label,
        rp_uncert_draw_type="bar",
    )


@cli.command("compare-reco")
@click.argument("file1", type=click.Path(exists=True))
@click.argument("file2", type=click.Path(exists=True))
@click.option("--sigmazero", default=True, help="show only sigmazero signal events")
@click.option("--label1", type=str, default="NuWro", help="Plot label for file1")
@click.option("--label2", type=str, default="GENIE", help="Plot label for file2")
def compare_reco(file1, file2, sigmazero, label1, label2):
    arr1 = up.open(file1 + ":ana/OutputTree").arrays(SHARED_FIELDS)
    arr2 = up.open(file2 + ":ana/OutputTree").arrays(SHARED_FIELDS)

    arr1 = arr1[
        (arr1.flash_match_nu_slice_ID != -1)
        & fv.in_active_tpc(
            arr1.reco_primary_vtx_x, arr1.reco_primary_vtx_y, arr1.reco_primary_vtx_z, 3
        )
        & (signal_def(arr1) if sigmazero else True)
    ]
    arr2 = arr2[
        (arr2.flash_match_nu_slice_ID != -1)
        & fv.in_active_tpc(
            arr2.reco_primary_vtx_x, arr2.reco_primary_vtx_y, arr2.reco_primary_vtx_z, 3
        )
        & (signal_def(arr2) if sigmazero else True)
    ]

    pot1 = ak.sum(up.open(file1 + ":ana/MetaTree").arrays("POT").POT)
    pot2 = ak.sum(up.open(file2 + ":ana/MetaTree").arrays("POT").POT)

    print(f"file_1 POT = {pot1}")
    print(f"file_2 POT = {pot2}")

    # nuwro
    h1 = (
        hist.new
        # .IntCat([3212, 3122, 3112], name="hyp_pdg", label="Hyperon PDG")
        .Regular(20, 0, 2.9, name="hyp_mom", label="True $p_Y$ [GeV]")
        # .Regular(100, 0, 257, name="mc_nu_x", label=r"True $\nu$ $x$ [cm]")
        # .Regular(100, -116, 117.5, name="mc_nu_y", label=r"True $\nu$ $y$ [cm]")
        # .Regular(100, 0, 1040, name="mc_nu_z", label=r"True $\nu$ $z$ [cm]")
        .Regular(100, 0, 257, name="reco_nu_x", label=r"Reco $\nu$ $x$ [cm]")
        .Regular(100, -116, 117.5, name="reco_nu_y", label=r"Reco $\nu$ $y$ [cm]")
        .Regular(100, 0, 1040, name="reco_nu_z", label=r"Reco $\nu$ $z$ [cm]")
        .Weight()
    )
    # genie
    h2 = h1.copy()

    h1.fill(
        # hyp_pdg=arr1.mc_hyperon_pdg,
        hyp_mom=arr1.mc_hyperon_mom,
        reco_nu_x=arr1.reco_primary_vtx_x,
        reco_nu_y=arr1.reco_primary_vtx_y,
        reco_nu_z=arr1.reco_primary_vtx_z,
        # mc_nu_x=arr1.mc_nu_pos_x,
        # mc_nu_y=arr1.mc_nu_pos_y,
        # mc_nu_z=arr1.mc_nu_pos_z,
        # weight=TARGET_POT / pot1,
    )
    h2.fill(
        # hyp_pdg=arr2.mc_hyperon_pdg,
        hyp_mom=arr2.mc_hyperon_mom,
        reco_nu_x=arr2.reco_primary_vtx_x,
        reco_nu_y=arr2.reco_primary_vtx_y,
        reco_nu_z=arr2.reco_primary_vtx_z,
        # mc_nu_x=arr2.mc_nu_pos_x,
        # mc_nu_y=arr2.mc_nu_pos_y,
        # mc_nu_z=arr2.mc_nu_pos_z,
        # weight=TARGET_POT / pot2 * (1 / 50.0),
    )

    # scale = (1 / 50.0) if sigmazero else (1 / 1.0)

    h1 *= TARGET_POT / pot1  # * scale
    h2 *= TARGET_POT / pot2  # * scale

    ratio_plot(h1, h2, "reco_nu_x", label1, label2)
    # ratio_plot(h1, h2, "mc_nu_x")
    plt.gcf().axes[0].set_title(r"$4.9 \times 10^{20}$ POT")
    plt.gcf().axes[0].set_title("Hyperon Enriched", loc="left")
    plt.gcf().tight_layout()
    plt.show()

    ratio_plot(h1, h2, "reco_nu_y", label1, label2)
    # ratio_plot(h1, h2, "mc_nu_y")
    plt.gcf().axes[0].set_title(r"$4.9 \times 10^{20}$ POT")
    plt.gcf().axes[0].set_title("Hyperon Enriched", loc="left")
    plt.gcf().tight_layout()
    plt.show()

    ratio_plot(h1, h2, "reco_nu_z", label1, label2)
    # ratio_plot(h1, h2, "mc_nu_z")
    plt.gcf().axes[0].set_title(r"$4.9 \times 10^{20}$ POT")
    plt.gcf().axes[0].set_title("Hyperon Enriched", loc="left")
    plt.gcf().tight_layout()
    plt.show()

    ratio_plot(h1, h2, "hyp_mom", label1, label2)
    plt.gcf().axes[0].set_title(r"$4.9 \times 10^{20}$ POT")
    plt.gcf().axes[0].set_title("Hyperon Enriched", loc="left")
    plt.gcf().tight_layout()
    plt.show()


@cli.command("compare-POT")
@click.argument("file1", type=click.Path(exists=True))
@click.argument("file2", type=click.Path(exists=True))
@click.option("--label1", type=str, default="NuWro", help="Plot label for file1")
@click.option("--label2", type=str, default="GENIE", help="Plot label for file2")
def compare_POT(file1, file2, label1, label2):
    pot1 = up.open(file1 + ":ana/MetaTree").arrays("POT").POT
    pot2 = up.open(file2 + ":ana/MetaTree").arrays("POT").POT

    h1 = hist.new.Regular(
        20, 1e18, 3.5e21, name="pot", label="Protons on Target"
    ).Weight()
    h2 = h1.copy()

    h1.fill(pot=pot1)
    h2.fill(pot=pot2)

    # h1.plot()
    h1.plot_ratio(
        h2,
        rp_ylabel=r"Ratio",
        rp_num_label=label1,
        rp_denom_label=label2,
    )
    plt.show()


@cli.command("compare-many")
@click.argument("files", nargs=-1, type=click.Path(exists=True))
@click.option(
    "--sigmazero", "-s", default=True, help="show only sigmazero signal events"
)
@click.option("--label", multiple=True)
def compare_many(files, sigmazero, label):
    def make_hist() -> hist.BaseHist:
        return (
            hist.new
            # .IntCat([3212, 3122, 3112], name="hyp_pdg", label="Hyperon PDG")
            .Regular(20, 0, 2.9, name="hyp_mom", label="True $p_Y$ [GeV]")
            # .Regular(100, 0, 257, name="mc_nu_x", label=r"True $\nu$ $x$ [cm]")
            # .Regular(100, -116, 117.5, name="mc_nu_y", label=r"True $\nu$ $y$ [cm]")
            # .Regular(100, 0, 1040, name="mc_nu_z", label=r"True $\nu$ $z$ [cm]")
            .Regular(100, 0, 257, name="reco_nu_x", label=r"Reco $\nu$ $x$ [cm]")
            .Regular(100, -116, 117.5, name="reco_nu_y", label=r"Reco $\nu$ $y$ [cm]")
            .Regular(100, 0, 1040, name="reco_nu_z", label=r"Reco $\nu$ $z$ [cm]")
            .Weight()
        )

    if len(files) == 0:
        print("please provide at least one file")
        sys.exit(1)

    arrays = [up.open(f + ":ana/OutputTree").arrays(SHARED_FIELDS) for f in files]

    arrays = [
        arr[
            (arr.flash_match_nu_slice_ID != -1)
            & fv.in_active_tpc(
                arr.reco_primary_vtx_x,
                arr.reco_primary_vtx_y,
                arr.reco_primary_vtx_z,
                3,
            )
            & (signal_def(arr) if sigmazero else True)
        ]
        for arr in arrays
    ]

    pots = [up.open(f + ":ana/MetaTree").arrays("POT").POT for f in files]
    pots = [sum(p) for p in pots]

    print(
        tab.tabulate(
            zip(
                label,
                [os.path.basename(file) for file in files],
                pots,
                [ak.count(arr.flash_match_nu_slice_ID) for arr in arrays],
            ),
            headers=("Label", "File", "POT", "Raw Events"),
            tablefmt="github",
        )
    )

    hists = [
        make_hist().fill(
            # hyp_pdg=arr1.mc_hyperon_pdg,
            hyp_mom=arr.mc_hyperon_mom,
            reco_nu_x=arr.reco_primary_vtx_x,
            reco_nu_y=arr.reco_primary_vtx_y,
            reco_nu_z=arr.reco_primary_vtx_z,
            # mc_nu_x=arr1.mc_nu_pos_x,
            # mc_nu_y=arr1.mc_nu_pos_y,
            # mc_nu_z=arr1.mc_nu_pos_z,
            # weight=TARGET_POT / pot,
        )
        for arr, pot in zip(arrays, pots)
    ]

    # TODO: check why this works when sigmazero=True but not otherwise
    hists = [h * (TARGET_POT / pot) for h, pot in zip(hists, pots)]

    label = label if len(label) == len(files) else [str(i) for i, f in enumerate(files)]

    for axis in ("reco_nu_x", "reco_nu_y", "reco_nu_z", "hyp_mom"):
        fig, ax = plt.subplots(figsize=(8, 6))

        mh.histplot(
            [hist.project(axis) for hist in hists],
            stack=False,
            label=label,
            ax=ax,
        )

        # mh.histplot(
        #     [hist.project(axis) for hist in hists], stack=False, histtype="band", ax=ax
        # )

        # for h, l in zip(hists, label):
        #     h.project(axis).plot(ax=ax, label=l)
        #     h.project(axis).plot(ax=ax, histtype="band")

        ax.set_title(r"$4.9 \times 10^{20}$ POT", loc="right")
        ax.legend()
        plt.show()


if __name__ == "__main__":
    cli()
