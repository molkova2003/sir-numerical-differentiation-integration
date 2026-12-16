"""
Functions for reading and plotting the Project Two epidemic data.

Run this file to see the data:

    python read_and_plot_data.py

or import the functions into your own code:

    from read_and_plot_data import read_sir_simulation, read_reported_cases
"""
import os

import numpy as np
import matplotlib.pyplot as plt


def read_sir_simulation(path):
    """
    Read the clean SIR simulation data.

    Parameters
    ----------
    path : str
        Location of sir_simulation.csv.

    Returns
    -------
    t : numpy.ndarray
        Times in days, t = 0, 0.25, 0.5, ..., 128.
    S : numpy.ndarray
        Fraction of the population that is susceptible at each time.
    I : numpy.ndarray
        Fraction of the population that is infectious at each time.
    R : numpy.ndarray
        Fraction of the population that is recovered at each time.
    """
    data = np.loadtxt(path, delimiter=",", skiprows=1)
    return data[:, 0], data[:, 1], data[:, 2], data[:, 3]


def read_reported_cases(path):
    """
    Read the reported active case counts.

    Parameters
    ----------
    path : str
        Location of reported_active_cases.csv.

    Returns
    -------
    day : numpy.ndarray
        Days 0, 1, 2, ..., 128.
    cases : numpy.ndarray
        Reported number of currently infectious people on each day.
    """
    data = np.loadtxt(path, delimiter=",", skiprows=1)
    return data[:, 0], data[:, 1]


def plot_sir(t, S, I, R, R0=None):
    """
    Plot S(t), I(t), and R(t) on one set of axes.

    Parameters
    ----------
    t, S, I, R : numpy.ndarray
        Times and population fractions, as returned by read_sir_simulation.
    R0 : float, optional
        Basic reproduction number. If given, a dotted line is drawn at S = 1/R0.

    Returns
    -------
    fig : matplotlib.figure.Figure
        The figure, which you can save with fig.savefig("name.pdf").
    """
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.plot(t, S, linewidth=2, color="blue", label=r"$S(t)$ susceptible")
    ax.plot(t, I, linewidth=2, color="red", linestyle="--", label=r"$I(t)$ infectious")
    ax.plot(t, R, linewidth=2, color="green", linestyle="-.", label=r"$R(t)$ recovered")
    if R0 is not None:
        ax.axhline(1 / R0, linewidth=1, color="gray", linestyle=":", label=r"$1/\mathcal{R}_0$")
    ax.set_xlabel(r"$t$ (days)")
    ax.set_ylabel("fraction of population")
    ax.set_title("SIR simulation data")
    ax.legend(loc="center right")
    ax.grid(alpha=0.3)
    fig.tight_layout()
    return fig


def plot_reported_cases(day, cases, t_exact=None, cases_exact=None):
    """
    Plot the reported active cases as dots, optionally with exact values as a line.

    Parameters
    ----------
    day, cases : numpy.ndarray
        Days and reported cases, as returned by read_reported_cases.
    t_exact, cases_exact : numpy.ndarray, optional
        Times and exact numbers of infectious people (for example t and N * I) to draw as a line.

    Returns
    -------
    fig : matplotlib.figure.Figure
        The figure, which you can save with fig.savefig("name.pdf").
    """
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.plot(day, cases, linestyle="none", marker="o", markersize=3, color="black", label="reported active cases")
    if t_exact is not None and cases_exact is not None:
        ax.plot(t_exact, cases_exact, linewidth=2, color="red", label=r"exact $N \cdot I(t)$")
    ax.set_xlabel("day")
    ax.set_ylabel("active cases")
    ax.set_title("Reported active cases in Georgia")
    ax.legend(loc="upper right")
    ax.grid(alpha=0.3)
    fig.tight_layout()
    return fig


def plot_step_sizes(t, y, k_values):
    """
    Plot equally spaced data with its original spacing and using only every kth point.

    Parameters
    ----------
    t, y : numpy.ndarray
        Equally spaced times and data values, for example t and I.
    k_values : list of int
        Values of k to show. Using every kth point multiplies the step size h by k.

    Returns
    -------
    fig : matplotlib.figure.Figure
        The figure, which you can save with fig.savefig("name.pdf").
    """
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.plot(t, y, linewidth=2, color="red", label=f"h = {t[1] - t[0]:g}")
    for k in k_values:
        t_k = t[::k]  # every kth point, starting with the first
        y_k = y[::k]
        ax.plot(t_k, y_k, marker="o", linestyle=":", label=f"h = {t_k[1] - t_k[0]:g} (every {k}th point)")
    ax.set_xlabel(r"$t$ (days)")
    ax.set_title("The same data with larger step sizes h")
    ax.legend(loc="upper right")
    ax.grid(alpha=0.3)
    fig.tight_layout()
    return fig


def main():
    # Folder that contains the two .csv files. Change this if your data is somewhere else.
    data_directory = "data"

    # Parameters from the project handout.
    R0 = 2.5
    N = 11_000_000

    t, S, I, R = read_sir_simulation(os.path.join(data_directory, "sir_simulation.csv"))
    day, cases = read_reported_cases(os.path.join(data_directory, "reported_active_cases.csv"))

    plot_sir(t, S, I, R, R0)
    plot_reported_cases(day, cases, t[::4], N * I[::4])  # every 4th point of the clean data is at whole days
    plot_step_sizes(t, I, [16, 32])
    plt.show()


if __name__ == "__main__":
    main()
