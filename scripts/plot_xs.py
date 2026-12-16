"""
Plots the equivalent graphic from `scripts/calc_xs.cc` using this analyses'
plot standards.

Reads the hard-coded filepath `./scripts/calc_xs.root` for the output of
`scripts/calc_xs.root` and reads relevant cross-section limits, values for the
posterior curve and other parameters.
"""

import matplotlib.pyplot as plt
import numpy as np
import uproot as up

from sigmazerosearch import defaults, utils

plt.style.use("./plots/sigmazerosearch.tex.mplstyle")

# suffix = "_after_bdt_BDT"
# suffix = "_after_bdt_BDTg"
# suffix = "_after_bdt_Likelihood"
suffix = "_after_bdt_KNN"


def get_pair_param(fd, name: str) -> tuple:
    names = [name, name]
    if "LL" in name:
        names[1] = name.replace("LL", "UL")
    elif "UL" in name:
        names[0] = name.replace("UL", "LL")

    return (fd[names[0]].value / 1e-40, fd[names[1]].value / 1e-40)


def label_template(
    lower: float,
    upper: float,
    pre: str,
    post: str | None = None,
    one_sided: bool = False,
) -> str:
    if not one_sided:
        return rf"${pre} = [{lower:0.2f}, {upper:0.2f}] \times 10^{{-40}} \mathrm{{cm}}^2/\mathrm{{Ar}}$ ({post})"
    else:
        return rf"${pre} = {upper:0.2f} \times 10^{{-40}} \mathrm{{cm}}^2/\mathrm{{Ar}}$ ({post})"


def plot_variations():
    fig, ax = plt.subplots(figsize=(8, 5), layout="constrained")

    with up.open("./scripts/calc_xs.root") as fd:
        scale = fd["posterior_n_obs_0"].values()[1][0]

        for key, graph in fd.items(filter_name="posterior_n_obs*"):
            n_obs = int(key[0 : key.find(";")].split("_")[-1])
            posterior = graph.values()

            ax.plot(
                posterior[0],
                posterior[1] / scale,
                label=rf"$N_\mathrm{{obs}} = {n_obs}$",
            )

    ax.set_xlabel(
        r"$\sigma ( \overline{\nu}_\mu + \mathrm{Ar} \rightarrow \mu^+ + \Sigma^0 + X )$ "
        r"[$10^{-40} \mathrm{cm}^2/\mathrm{Ar}$]"
    )
    ax.set_ylabel(r"Normalised Posterior PDF")

    ax.set_ylim(0)
    ax.legend(fontsize=13)

    utils._save_plot(defaults.config, fig, "xs/xs_posterior_variations")
    plt.show()


def main():
    fd = up.open("./scripts/calc_xs.root")

    gr_posterior = fd["posterior"].values()
    gr_ci_90 = fd["conf_interval_90"].values()
    gr_ci_68 = fd["conf_interval_68"].values()

    n_obs = fd["param_N_obs"].value
    n_bkg = fd["param_N_bkg"].value
    efficiency = fd["param_efficiency"].value * 100
    cl = fd["param_CL"].value * 100

    # one_sided = n_obs != 0  # flag to say if this is an upper-limit only estimation
    one_sided = True

    lll_bayes_90, lul_bayes_90 = get_pair_param(fd, "param_lUL_Bayes_90")
    lll_bayes_68, lul_bayes_68 = get_pair_param(fd, "param_lUL_Bayes_68")

    lll_fc_90, lul_fc_90 = get_pair_param(fd, "param_lUL_FC_90")
    lll_fc_68, lul_fc_68 = get_pair_param(fd, "param_lUL_FC_68")

    mc_ref = fd.get("param_MC_ref").value / 1e-40

    fig, ax = plt.subplots(figsize=(8, 5), layout="constrained")

    ax.plot(*gr_posterior, c="tab:blue")
    ax.fill_between(
        gr_ci_90[0],
        np.interp(gr_ci_90[0], *gr_posterior),
        fc="tab:blue",
        alpha=0.4,
        label=rf"{90}\% CL region",
    )
    ax.fill_between(
        gr_ci_68[0],
        np.interp(gr_ci_68[0], *gr_posterior),
        fc="tab:blue",
        alpha=0.8,
        label=rf"{68}\% CL region",
    )

    ax.vlines(
        lul_bayes_90 if one_sided else [lll_bayes_90, lul_bayes_90],
        0,
        1,
        color="tab:blue",
        transform=ax.get_xaxis_transform(),
        label=label_template(
            lll_bayes_90,
            lul_bayes_90,
            r"\sigma^\mathrm{Bayes}",
            rf"{cl:.0f}\% CL",
            one_sided=one_sided,
        ),
    )

    ax.vlines(
        lul_bayes_68 if one_sided else [lll_bayes_68, lul_bayes_68],
        0,
        1,
        color="tab:blue",
        ls="dotted",
        transform=ax.get_xaxis_transform(),
        label=label_template(
            lll_bayes_68, lul_bayes_68, r"\sigma^\mathrm{Bayes}", r"68\% CL", one_sided
        ),
    )

    ax.vlines(
        lul_fc_90 if one_sided else [lll_fc_90, lul_fc_90],
        0,
        1,
        transform=ax.get_xaxis_transform(),
        label=label_template(
            lll_fc_90,
            lul_fc_90,
            r"\sigma^\mathrm{FC}",
            rf"{cl:.0f}\% CL stat.",
            one_sided,
        ),
        alpha=0.7,
        color="red",
        ls="solid",
    )

    ax.vlines(
        lul_fc_68 if one_sided else [lll_fc_68, lul_fc_68],
        0,
        1,
        transform=ax.get_xaxis_transform(),
        label=label_template(
            lll_fc_68, lul_fc_68, r"\sigma^\mathrm{FC}", r"68\% CL stat.", one_sided
        ),
        alpha=0.7,
        color="red",
        ls="dotted",
    )

    ax.axvline(
        mc_ref,
        label=rf"$\sigma_\mathrm{{MC\;Ref}} = {mc_ref:0.2f} \times 10^{{-40}} \mathrm{{cm}}^2/\mathrm{{Ar}}$",
        alpha=0.7,
        c="orange",
        ls="dashed",
    )

    ax.set_xlabel(
        r"$\sigma ( \overline{\nu}_\mu + \mathrm{Ar} \rightarrow \mu^+ + \Sigma^0 + X )$ "
        r"[$10^{-40} \mathrm{cm}^2/\mathrm{Ar}$]"
    )
    ax.set_ylabel(r"Posterior PDF [$10^{40}\;\mathrm{cm}^2 \mathrm{Ar}^{-1}$]")

    ax.set_title("NuMI Run 3b (RHC)")
    ax.set_title(r"$4.9 \times 10^{20}$ POT", loc="left")

    ax.set_ylim(0)
    # ax.set_xlim(0, 10)

    ax.legend(
        title=rf"$N_\mathrm{{obs}} = {n_obs}$, $N_\mathrm{{bkg}} = {n_bkg}$, $\epsilon = {efficiency:0.2f}\%$",
        title_fontsize=13,
        fontsize=13,
    )
    utils._save_plot(defaults.config, fig, f"xs/xs_estimation{suffix}")
    plt.show()


if __name__ == "__main__":
    plot_variations()
    main()
