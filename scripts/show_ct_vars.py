import matplotlib.pyplot as plt

from sigmazerosearch import defaults, utils

plt.style.use("plots/sigmazerosearch.tex.mplstyle")


def main():
    fig, ax = plt.subplots(figsize=(12, 2), layout="constrained")
    ax.plot(utils.WireGeometry.C_U, 0, "ko", label=r"$C_U$")
    ax.plot(utils.WireGeometry.C_V, 0, "kx", label=r"$C_V$")
    ax.plot(utils.WireGeometry.C_Y, 0, "kv", label=r"$C_Y$")

    ax.axvline(0, color="lightgrey", linestyle="dashed", alpha=0.5)
    ax.axvline(8256, color="lightgrey", linestyle="dashed", alpha=0.5)

    ax.set_xlabel("Wire Number")
    ax.set_yticks([])
    ax.margins(x=0.175)
    ax.legend()

    utils._save_plot(defaults.config, fig, "ct/vars")

    plt.show()


if __name__ == "__main__":
    main()
