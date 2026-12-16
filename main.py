import os

import numpy as np
import matplotlib.pyplot as plt
import pandas as pd

from methods import *
from read_and_plot_data import *

def main():
    # Folder that contains the two .csv files.
    data_directory = "data"

    #Folder for tables and figures
    os.makedirs("results", exist_ok=True)

    # Given parameters
    R0 = 2.5
    N = 11_000_000
    B = R0 / 7
    g = 1 / 7

    #Load data
    t, S, I, R = read_sir_simulation(os.path.join(data_directory, "sir_simulation.csv"))
    day, cases = read_reported_cases(os.path.join(data_directory, "reported_active_cases.csv"))

    #Visualize data
    plot_sir(t, S, I, R, R0)
    plot_reported_cases(day, cases, t[::4], N * I[::4])  # every 4th point of the clean data is at whole days
    plot_step_sizes(t, I, [16, 32])
    plt.show()

    # Accuracy of the midpoint formula
    results = []
    previous_errors = None
    for h in (0.25, 0.5, 1, 2, 4, 8):
        t_new, S_new = slice_array(t, S, h)
        t_new, I_new = slice_array(t, I, h)
        t_new, R_new = slice_array(t, R, h)

        S_prime = midpoint_derivative(t_new, S_new)
        I_prime = midpoint_derivative(t_new, I_new)
        R_prime = midpoint_derivative(t_new, R_new)

        S_exact = -B * S_new[1:-1] * I_new[1:-1]
        I_exact = B * S_new[1:-1] * I_new[1:-1] - g * I_new[1:-1]
        R_exact = g * I_new[1:-1]

        errors = {
            "S error": np.max(np.abs(S_prime - S_exact)),
            "I error": np.max(np.abs(I_prime - I_exact)),
            "R error": np.max(np.abs(R_prime - R_exact))
        }

        if previous_errors is None:
            ratios = {
                "S ratio": np.nan,
                "I ratio": np.nan,
                "R ratio": np.nan
            }
        else:
            ratios = {
                "S ratio": errors["S error"] / previous_errors["S error"],
                "I ratio": errors["I error"] / previous_errors["I error"],
                "R ratio": errors["R error"] / previous_errors["R error"]
            }

        results.append({
            "h": h,
            **errors,
            **ratios
        })

        previous_errors = errors

    # Display results
    accuracy_table = pd.DataFrame(results)

    print("\nAccuracy of the Midpoint Formula")
    print(accuracy_table.to_string(index=False))

    # Save the table
    accuracy_table.to_csv("results/midpoint_accuracy.csv", index=False)

    # Estimation of disease parameters
    parameter_results = []
    S_prime = midpoint_derivative(t, S)
    I_prime = midpoint_derivative(t, I)
    R_prime = midpoint_derivative(t, R)

    for j in (10, 30, 56, 80, 120):
        i = 4 * j #Converts day j to its index in the original data
        prime_i = i - 1 #Adjusts index for accessing derivative list
        parameters = {
            "Day": j,
            "1/gamma": I[i] / R_prime[prime_i],
            "beta": -S_prime[prime_i] / (S[i] * I[i]),
            "Basic Reproduction Number": -S_prime[prime_i] / (S[i] * R_prime[prime_i]),

        }
        parameter_results.append(parameters)

    # Display and save parameter estimates.
    parameter_table = pd.DataFrame(parameter_results)

    print("\nEstimation of Disease Parameters")
    print(parameter_table.to_string(index=False))

    parameter_table.to_csv("results/parameter_estimates.csv", index=False)

    # Peak of the epidemic
    print("\nPeak of the Epidemic")

    for i in range(len(I_prime) - 1):
        if I_prime[i] * I_prime[i + 1] < 0:
            peak = i
            peak_day = (i + 1) / 4
            print("Day before peak:", peak_day, "Day after peak:", peak_day + 0.25, "I' before peak:", I_prime[peak],
                  "I' after peak:", I_prime[peak + 1], "S before peak:", S[peak + 1], "S after peak:", S[peak + 2])

    # Accuracy of Composite Simpson's Rule

    New_Infections_exact = S[0] - S[-1]
    Person_Days_exact = (R[-1] - R[0]) * 7

    results = []
    previous_errors = None
    for h in (0.25, 0.5, 1, 2, 4, 8, 16):
        t_new, S_new = slice_array(t, S, h)
        t_new, I_new = slice_array(t, I, h)
        t_new, R_new = slice_array(t, R, h)

        BSI = B * S_new * I_new

        New_Infections = composite_simpsons_rule(t_new, BSI)
        Person_Days = composite_simpsons_rule(t_new, I_new)



        errors = {
            "New_Infections error": np.abs(New_Infections - New_Infections_exact),
            "Person_Days error": np.abs(Person_Days - Person_Days_exact),
        }

        if previous_errors is None:
            ratios = {
                "New_Infections ratio": np.nan,
                "Person_Days ratio": np.nan,

            }
        else:
            ratios = {
                "New_Infections ratio": errors["New_Infections error"] / previous_errors["New_Infections error"],
                "Person_Days ratio": errors["Person_Days error"] / previous_errors["Person_Days error"],

            }

        results.append({
            "h": h,
            "New_Infections": New_Infections,
            "Person_Days": Person_Days,
            **errors,
            **ratios
        })

        previous_errors = errors

    # Display results
    accuracy_table = pd.DataFrame(results)

    print("\nAccuracy of Composite Simpson's Rule")
    print(accuracy_table.to_string(index=False))

    # Save the table
    accuracy_table.to_csv("results/composite_simpson_accuracy.csv", index=False)

    # Integration of noisy data

    Person_Days_exact_N = N * (R[-1] - R[0]) * 7

    results = []
    previous_errors = None
    for h in (1, 2, 4, 8, 16, 32, 64):
        day_new, cases_new = slice_array(day, cases, h)

        Person_Days = composite_simpsons_rule(day_new, cases_new)

        errors = {

            "Person_Days rel error": np.abs(Person_Days - Person_Days_exact_N) / Person_Days_exact_N,
        }

        results.append({
            "h": h,
            "Person_Days": Person_Days,
            **errors

        })



    # Display and save results
    noisy_table = pd.DataFrame(results)

    print("\nIntegration of Noisy Data")
    print(noisy_table.to_string(index=False))
    noisy_table.to_csv("results/composite_simpson_noisy_table.csv", index=False)

    # Differentiation of noisy data

    results = []

    for h in (1, 2, 3, 4, 6, 8, 12, 16):
        day_new, cases_new = slice_array(day, cases, h)
        t_new, I_new = slice_array(t, I, h)
        t_new, S_new = slice_array(t, S, h)
        Active_cases_prime = midpoint_derivative(day_new, cases_new)
        N_I_prime = midpoint_derivative(t_new, N * I_new)
        N_I_prime_exact = N * (B * S_new[1:-1] * I_new[1:-1] - I_new[1:-1] / 7)

        errors = {

            "Noisy RMS error": np.sqrt((np.mean((N_I_prime_exact - Active_cases_prime) ** 2))),
            "Clean RMS error": np.sqrt((np.mean((N_I_prime_exact - N_I_prime) ** 2))),
        }

        results.append({
            "h": h,
            **errors,

        })



    # Display and save results
    noisy_diff_table = pd.DataFrame(results)

    print("\nDifferentiation of Noisy Data")
    print(noisy_diff_table.to_string(index=False))
    noisy_diff_table.to_csv("results/noisy_diff_table.csv", index=False)

    # Log-log plot of RMS errors

    plt.figure(figsize=(8, 5))

    plt.loglog(noisy_diff_table["h"], noisy_diff_table["Noisy RMS error"],
               marker="o", label="Reported Data")

    plt.loglog(noisy_diff_table["h"], noisy_diff_table["Clean RMS error"],
               marker="o", label="Exact Data")

    plt.xlabel("Step size h (days)")
    plt.ylabel("RMS Error (cases/day)")
    plt.title("RMS Error vs. Step Size")
    plt.legend()
    plt.grid(True, which="both")

    plt.savefig("results/rms_errors_loglog.png")
    plt.show()

    # Plot derivative approximations

    # Get reported data with h = 1 and h = 4
    day_1, cases_1 = slice_array(day, cases, 1)
    day_4, cases_4 = slice_array(day, cases, 4)

    # Approximate derivatives using the midpoint formula
    derivative_h1 = midpoint_derivative(day_1, cases_1)
    derivative_h4 = midpoint_derivative(day_4, cases_4)

    # Get exact SIR values at integer days
    t_daily, S_daily = slice_array(t, S, 1)
    _, I_daily = slice_array(t, I, 1)

    # Calculate the exact derivative N*I'(t)
    exact_derivative = N * (B * S_daily * I_daily - g * I_daily)

    # Plot the three derivative curves
    plt.figure(figsize=(10, 6))

    plt.plot(
        t_daily[1:-1],
        exact_derivative[1:-1],
        label="Exact derivative",
        linewidth=2
    )

    plt.plot(
        day_1[1:-1],
        derivative_h1,
        label="Reported data (h = 1)",
        alpha=0.8
    )

    plt.plot(
        day_4[1:-1],
        derivative_h4,
        marker="o",
        linestyle="none",
        label="Reported data (h = 4)"
    )

    plt.xlabel("Day")
    plt.ylabel("Rate of change in active cases (cases/day)")
    plt.title("Midpoint Derivative Approximations vs. Exact Derivative")
    plt.legend()
    plt.grid(True)
    plt.tight_layout()
    plt.savefig("results/derivative_approximations.pdf")
    plt.show()

    # Accuracy of the endpoint formulas

    results = []
    previous_errors = None
    for h in (0.25, 0.5, 1, 2, 4, 8):
        t_new, S_new = slice_array(t, S, h)
        t_new, I_new = slice_array(t, I, h)
        t_new, R_new = slice_array(t, R, h)

        I_prime = derivative_with_endpoints(t_new, I_new)

        I_prime_exact = B * S_new * I_new - g * I_new
        errors = np.abs(I_prime - I_prime_exact)

        errors = {
            "Error at t=0": errors[0],
            "Error at t=128": errors[-1],
            "Maximum Interior Error": np.max(errors[1:-1])
        }

        if previous_errors is None:
            ratios = {
                "Ratio at t=0": np.nan,
                "Ratio at t=128": np.nan,
                "Ratio Interior Error": np.nan,

            }
        else:
            ratios = {
                "Ratio at t=0": errors["Error at t=0"] / previous_errors["Error at t=0"],
                "Ratio at t=128": errors["Error at t=128"] / previous_errors["Error at t=128"],
                "Ratio Interior Error": errors["Maximum Interior Error"] / previous_errors["Maximum Interior Error"],

            }

        results.append({
            "h": h,
            **errors,
            **ratios
        })

        previous_errors = errors

    # Display results
    endpoint_accuracy_table = pd.DataFrame(results)

    print("\nAccuracy of the Endpoint Formulas")
    print(endpoint_accuracy_table.to_string(index=False))

    # Save the table
    endpoint_accuracy_table.to_csv("results/endpoint_accuracy.csv", index=False)

    # Optimal step size for noisy differentiation
    delta = np.max(np.abs(cases - N * I_daily))

    # Error bound on M
    third = third_derivative(t, N * I)

    M = max(abs(value) for value in third)

    print("\nOptimal Step Size for Noisy Differentiation")
    print("Estimated M:", M, "Estimated delta:", delta)


if __name__ == "__main__":
    main()