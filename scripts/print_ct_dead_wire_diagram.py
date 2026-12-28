import matplotlib.pyplot as plt
import numpy as np
import scipy.ndimage as ndi

plt.style.use("plots/sigmazerosearch.tex.mplstyle")

WIRES_DEAD = [
    slice(10, 30),
]


def show_removal():
    fig, ax = plt.subplots(figsize=(5, 5), layout="constrained")

    m = np.eye(100)
    for region in WIRES_DEAD:
        m[region] = 0

    ax.imshow(m)
    ax.axhline(50, color="lightgrey", linestyle="dashed", alpha=0.4)
    ax.axhspan(WIRES_DEAD[0].start, WIRES_DEAD[0].stop, fc="white", alpha=0.15)
    ax.set_axis_off()
    plt.savefig("plots/diagrams/ct_heatmap_diagonal_line.svg", bbox_inches="tight")

    plt.show()

    fig, ax = plt.subplots(figsize=(5, 5), layout="constrained")

    ax.imshow(np.delete(m, WIRES_DEAD[0], 0))
    ax.axhline(
        50 - (WIRES_DEAD[0].stop - WIRES_DEAD[0].start),
        color="lightgrey",
        linestyle="dashed",
        alpha=0.4,
    )
    ax.set_axis_off()
    plt.savefig(
        "plots/diagrams/ct_heatmap_diagonal_line_collapsed.svg", bbox_inches="tight"
    )
    plt.show()

    fig, ax = plt.subplots(figsize=(5, 5), layout="constrained")

    m = np.zeros((100, 100))

    m[:, 40] = 1
    m = np.rint(ndi.rotate(m, 10, (1, 1), reshape=False))
    for region in WIRES_DEAD:
        m[region] = 0

    ax.imshow(m)
    ax.set_axis_off()
    ax.axhspan(WIRES_DEAD[0].start, WIRES_DEAD[0].stop, fc="white", alpha=0.15)
    ax.axhline(
        50,
        color="lightgrey",
        linestyle="dashed",
        alpha=0.4,
    )
    plt.savefig("plots/diagrams/ct_heatmap_vertical_line.svg", bbox_inches="tight")
    plt.show()

    fig, ax = plt.subplots(figsize=(5, 5), layout="constrained")

    ax.imshow(
        np.delete(np.rint(ndi.rotate(m, 10, (1, 1), reshape=False)), WIRES_DEAD[0], 0)
    )
    ax.set_axis_off()
    ax.axhline(
        50 - (WIRES_DEAD[0].stop - WIRES_DEAD[0].start),
        color="lightgrey",
        linestyle="dashed",
        alpha=0.4,
    )
    plt.savefig(
        "plots/diagrams/ct_heatmap_vertical_line_collapsed.svg", bbox_inches="tight"
    )
    plt.show()


if __name__ == "__main__":
    show_removal()
