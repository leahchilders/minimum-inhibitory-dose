# src/functions.py
import matplotlib.pyplot as plt
import numpy as np
from ceftriaxone_pd_params import get_pd_params
from ceftriaxone_pk_params import get_pk_factor
from matplotlib.legend_handler import HandlerTuple
from matplotlib.lines import Line2D


def Regoes(params, conc):
    PM = params.psi_max
    Pm = params.psi_min
    MIC = params.MIC
    n = params.n

    ratio = (conc / MIC) ** n
    k = -Pm / PM
    return PM - (PM - Pm) * (ratio / (k + ratio))

# MID calculation using Eq. 4.
# This function also calculates the generalized MID^{(\mu)} where the sub 
# parameter is given by the `get_sub_value` function. The default value of 
# sub=1 corresponds to the standard MID calculation.
def MID(params, treat_len, location=None, sub=1):
    lam = params.lam
    T = treat_len
    PM = params.psi_max
    Pm = params.psi_min
    MIC = params.MIC
    n = params.n

    k = -Pm / PM
    factor = 1.0

    if location is not None:
        factor = get_pk_factor(location)

    value1 = MIC * (1 - np.exp(-lam * T))
    value2 = np.exp((lam * n * T) / (k + 1))
    value3 = np.exp((-k * lam * n * T) / (k + 1))

    num = value2 - sub
    denom = sub - value3
    exponent = 1 / n
    return factor * value1 * (k * (num / denom)) ** exponent

# MID without using steady state concentration assumption.
def MID_initial(params, treat_len, location, sub=1):
    lam = params.lam
    T = treat_len
    PM = params.psi_max
    Pm = params.psi_min
    MIC = params.MIC
    n = params.n

    k = -Pm / PM

    factor = get_pk_factor(location)

    value1 = MIC
    value2 = np.exp((lam * n * T) / (k + 1))
    value3 = np.exp((-k * lam * n * T) / (k + 1))

    num = value2 - sub
    denom = sub - value3
    exponent = 1 / n
    return factor * value1 * (k * (num / denom)) ** exponent

# MID divided by treatment length T
def MID_T(params, treat_len, location=None):
    return MID(params, treat_len, location=location) / treat_len

# Value of the sub parameter used in the generalized MID^{(\mu)} calculation, 
# dependent on the number of doses and desired TOTAL reduction in bacterial 
# population. The default value of sub=1 corresponds to the standard MID 
# calculation.
def get_sub_value(params, num_doses, total_reduction):
    exp_num = params.lam * params.n
    exp_den = num_doses * (params.psi_max - params.psi_min)
    return total_reduction ** (exp_num / exp_den)


# ===========================
# Graphing functions
# ===========================


def graph_MID(params, location, MIDT=False):
    T_max = 150
    T_vals = np.linspace(0.00001, T_max, 10000)
    MID_vals = MID(params, T_vals, location)

    fig, ax1 = plt.subplots(figsize=(10, 6))

    # Primary y-axis for MID
    ax1.plot(T_vals, MID_vals, label="MID", color="blue")
    ax1.set_xlabel("Treatment Length (T)")
    ax1.set_ylabel("MID")
    ax1.set_xlim(0, T_max)
    ax1.set_ylim(0, np.max(MID_vals) * 1.05)

    # Add secondary y-axis for MID/T if needed
    if MIDT:
        MIDT_vals = MID_T(params, T_vals)
        min_MIDT_index, min_MIDT = np.argmin(MIDT_vals), np.min(MIDT_vals)
        min_MIDT_T = T_vals[min_MIDT_index]
        print(min_MIDT_T)
        min_MIDT_MID = MID_vals[min_MIDT_index]

        ax2 = ax1.twinx() 
        ax2.plot(T_vals, MIDT_vals, label="MID/T", color="red", alpha=0.7)
        ax2.scatter(
            min_MIDT_T,
            min_MIDT,
            color="red",
            s=100,
            zorder=5,
            label=f"Min MID/T at T={min_MIDT_T:.2f}, MID/T={min_MIDT:.4f}",
        )
        ax1.scatter(
            min_MIDT_T,
            min_MIDT_MID,
            color="blue",
            s=100,
            zorder=5,
            label=f"MID at T={min_MIDT_T:.2f}, MID={min_MIDT_MID:.4f}",
        )
        ax2.set_ylabel("MID/T")
        ax2.set_ylim(0, np.max(MIDT_vals) * 1.05)

    plt.title("MID vs Treatment Length")
    lines1, labels1 = ax1.get_legend_handles_labels()
    if MIDT:
        lines2, labels2 = ax2.get_legend_handles_labels()
        lines = lines1 + lines2
        labels = labels1 + labels2
        fig.legend(lines, labels, loc="lower right", bbox_to_anchor=(0.91, 0.1))
    else:
        ax1.legend()

    plt.tight_layout()
    plt.show()


# Specific plotting function for NG strains against ceftriaxone
def plot_MIDT_strains(
    strain_names,
    location,
    T_max=96,
    T_min=1e-5,
    n_points=10000,
    show_minima=True,
    show_MIC=False,
    show_year=False,
    use_log_scale=True,
    figsize=(6, 4),
    linewidth=2,
    marker_size=50,
    alpha_MIC=0.4,
    grid=True,
    grid_alpha=0.3,
    title="MID/T vs Treatment Length",
):

    all_params = get_pd_params()

    adjusted_figsize = (figsize[0] + 1, figsize[1])
    T_vals = np.linspace(T_min, T_max, n_points)
    plt.figure(figsize=adjusted_figsize)

    colors = plt.cm.tab10(np.linspace(0, 1, 10))

 
    factor = get_pk_factor(location)

    for idx, strain_name in enumerate(strain_names):
        if strain_name not in all_params:
            continue

        params = all_params[strain_name]
        color = colors[idx % len(colors)]

        if show_year and params.year_isolated is not None:
            label = f"{strain_name} ({params.year_isolated})"
        else:
            label = strain_name

        MIDT_vals = MID_T(params, T_vals, location)

        if use_log_scale:
            plt.semilogy(
                T_vals,
                MIDT_vals,
                color=color,
                label=label,
                linewidth=linewidth,
            )
        else:
            plt.plot(
                T_vals,
                MIDT_vals,
                color=color,
                label=label,
                linewidth=linewidth,
            )

        if show_MIC:
            plt.axhline(
                params.MIC * factor,
                color=color,
                linestyle="--",
                alpha=alpha_MIC,
            )

        if show_minima:
            min_idx = np.argmin(MIDT_vals)
            min_MIDT = MIDT_vals[min_idx]
            min_T = T_vals[min_idx]

            # Only show if minimum is not at the boundary
            if min_T > T_min * 1.1:
                plt.scatter(
                    min_T,
                    min_MIDT,
                    color=color,
                    s=marker_size,
                    zorder=5,
                    marker="o",
                )

    plt.title(title)
    plt.xlabel("Treatment Length (T)")
    plt.ylabel("MID/T")
    plt.xlim(0, T_max)

    all_MIDT_vals = []
    for strain_name in strain_names:
        if strain_name in all_params:
            params = all_params[strain_name]
            MIDT_vals = MID_T(params, T_vals, location)
            all_MIDT_vals.extend(MIDT_vals)

    if all_MIDT_vals:
        min_val = np.min(all_MIDT_vals)
        max_val = np.max(all_MIDT_vals)
        plt.ylim(0.1 * min_val, 10 * max_val)

    handles, labels = plt.gca().get_legend_handles_labels()
    if show_minima:

        minima_markers = tuple(
            [
                Line2D(
                    [0],
                    [0],
                    marker="o",
                    color="w",
                    markerfacecolor=colors[i % len(colors)],
                    markersize=8,
                    linestyle="None",
                )
                for i in range(len(strain_names))
            ]
        )

        handles.append(minima_markers)
        labels.append("Minima")

    plt.legend(
        handles,
        labels,
        bbox_to_anchor=(1.05, 1),
        loc="upper left",
        handler_map={tuple: HandlerTuple(ndivide=None)},
    )
    plt.tight_layout()

    if grid:
        plt.grid(alpha=grid_alpha)

    plt.show()

# Specific plotting function for NG strains against ceftriaxone
def plot_MID_strains(
    strain_names,
    location,
    T_max=96,
    T_min=1e-5,
    n_points=10000,
    show_MIC=True,
    show_year=False,
    use_log_scale=True,
    figsize=(6, 4),
    linewidth=2,
    alpha_MIC=0.4,
    grid=True,
    grid_alpha=0.3,
    ylim=None,
    title="MID vs Treatment Length",
):
  
    all_params = get_pd_params()

  
    adjusted_figsize = (figsize[0] + 1, figsize[1])
    T_vals = np.linspace(T_min, T_max, n_points)
    plt.figure(figsize=adjusted_figsize)

    colors = plt.cm.tab10(np.linspace(0, 1, 10))

    factor = get_pk_factor(location)

    has_intersections = False

    for idx, strain_name in enumerate(strain_names):
        if strain_name not in all_params:
            print(
                f"Warning: Strain '{strain_name}' not found in parameters. Skipping."
            )
            continue

        params = all_params[strain_name]
        color = colors[idx % len(colors)]

        if show_year and params.year_isolated is not None:
            label = f"{strain_name} ({params.year_isolated})"
        else:
            label = strain_name

        # Calculate MID
        MID_vals = MID(params, T_vals, location)

        if use_log_scale:
            plt.semilogy(
                T_vals,
                MID_vals,
                color=color,
                label=label,
                linewidth=linewidth,
            )
        else:
            plt.plot(
                T_vals,
                MID_vals,
                color=color,
                label=label,
                linewidth=linewidth,
            )


        if show_MIC:
            scaled_MIC = params.MIC * factor
            plt.axhline(
                scaled_MIC, color=color, linestyle="--", alpha=alpha_MIC
            )

            diff = MID_vals - scaled_MIC
            sign_changes = np.diff(np.sign(diff))

            intersections = np.where(sign_changes != 0)[0]

            if len(intersections) > 0:
                has_intersections = True

                for intersection_idx in intersections:
                    idx1, idx2 = intersection_idx, intersection_idx + 1
                    T1, T2 = T_vals[idx1], T_vals[idx2]
                    MID1, MID2 = MID_vals[idx1], MID_vals[idx2]
                    T_intersect = T1 + (scaled_MIC - MID1) * (T2 - T1) / (
                        MID2 - MID1
                    )

                    plt.scatter(
                        T_intersect,
                        scaled_MIC,
                        color=color,
                        s=121,
                        zorder=6,
                        marker="*",
                        # edgecolors="black",
                        linewidths=0.5,
                    )

    plt.title(title)
    plt.xlabel("Treatment Length (T)")
    plt.ylabel("MID")
    plt.xlim(0, T_max)

    if ylim is not None:
        plt.ylim(ylim)
    else:

        all_MID_vals = []
        for strain_name in strain_names:
            if strain_name in all_params:
                params = all_params[strain_name]
                MID_vals_temp = MID(params, T_vals, location)
                all_MID_vals.extend(MID_vals_temp)

        if all_MID_vals:
            min_val = np.min(all_MID_vals)
            max_val = np.max(all_MID_vals)
            plt.ylim(0.1 * min_val, 10 * max_val)


    handles, labels = plt.gca().get_legend_handles_labels()
    if show_MIC and has_intersections:

        intersection_markers = tuple(
            [
                Line2D(
                    [0],
                    [0],
                    marker="*",
                    color="w",
                    markerfacecolor=colors[i % len(colors)],
                    markersize=10,
                    # markeredgecolor="black",
                    markeredgewidth=0.5,
                    linestyle="None",
                )
                for i in range(len(strain_names))
            ]
        )

        handles.append(intersection_markers)
        labels.append("MID = MIC")

    plt.legend(
        handles,
        labels,
        bbox_to_anchor=(1.05, 1),
        loc="upper left",
        handler_map={tuple: HandlerTuple(ndivide=None)},
    )
    plt.tight_layout()

    if grid:
        plt.grid(alpha=grid_alpha)

    plt.show()
