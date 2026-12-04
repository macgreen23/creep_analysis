import numpy as np
import pandas as pd

TEMP = 1166 # Hold temperature in °F
C = 0.24 # Material constant for 304H SS
DATA_FILE = "CreepDataforNoram-Updated.xlsx" # Abaqus output file with stress history
K_PRIME = 0.9 # K' value for the selected analysis method
CREEP_DAMAGE_LIMIT = 1.0 # Creep damage limit for failure

# Add the material rupture data and weld factor CSV files to the same directory as this script.
# The material rupture data file should have the following format:


################################################################################################
# Functions for creep damage analysis
################################################################################################

def get_equivalent_stress(princ, mises, triax, C):
    Ss = np.linalg.norm(princ, axis=1)
    return mises * np.exp(C*((3*triax*mises)/Ss - 1))

def interpolate_at_temperature(temp_f, temperatures_f, table):
    if not np.isfinite(temp_f) or not temperatures_f[0] <= temp_f <= temperatures_f[-1]:
        raise ValueError(f"{temp_f} °F is outside the table range [{temperatures_f[0]}, {temperatures_f[-1]}] °F")
    return np.array([np.interp(temp_f, temperatures_f, column) for column in table.T])

def get_creep_time(lookup_stress_ksi, stresses, times_h):
    # np.interp requires ascending stress.
    sorted_indices = np.argsort(stresses)
    sorted_stresses = stresses[sorted_indices]
    sorted_times = times_h[sorted_indices]

    # Check if the lookup stress is within the range of the rupture curve
    if lookup_stress_ksi < sorted_stresses[0] or lookup_stress_ksi > sorted_stresses[-1]:
        raise ValueError(f"Lookup stress {lookup_stress_ksi} ksi is outside the rupture curve range "
                         f"({sorted_stresses[0]:.3g}–{sorted_stresses[-1]:.3g} ksi); no extrapolation.")

    # Interpolate to find the corresponding time for the given stress
    return np.exp(np.interp(np.log(lookup_stress_ksi), np.log(sorted_stresses), np.log(sorted_times)))

#################################################################################################
# Process the creep damage analysis
################################################################################################

# Load the material rupture data and weld factor CSV files
rupture_stress = pd.read_csv("rupture_stress.csv", index_col=0)
weld_factor = pd.read_csv("stress_rupture_factor.csv", index_col=0)

# Multiply the rupture stress by the weld factor to get the weld rupture stress
# Missing values in the combined table will be filled with NaN
rupture_limits = rupture_stress * weld_factor

# Remove Nan rows
rupture_limits.dropna(how="all", inplace=True)
# Remove Nan columns
rupture_limits.dropna(axis=1, how="all", inplace=True)
# Sort the rupture limits DataFrame by the duration (column names) in ascending order
rupture_limits = rupture_limits.sort_index(axis=1, key=lambda durations: durations.astype(float))

# Load the stress history data from the Abaqus output file
if ".xlsx" in DATA_FILE:
    data = pd.read_excel(DATA_FILE)
elif ".csv" in DATA_FILE:
    data = pd.read_csv(DATA_FILE)

# Extract the time and stress data from the DataFrame
time_h = data["Time"].to_numpy() / 3600
principal_stress = data[["MaxPrinc", "MidPrinc", "MinPrinc"]].to_numpy()
vonmises_stress = data["VM"].to_numpy()
triax = data["TRIAX"].to_numpy()

# Compute the equilivalent stress
sigma_eq = get_equivalent_stress(principal_stress, vonmises_stress, triax, C)

# Apply the K' factor to the equivalent stress
sigma_lookup = sigma_eq / (1000 * K_PRIME) # Convert to ksi

# Get time from the rupture limits DataFrame column names
rupture_times_h = rupture_limits.columns.to_numpy(dtype=float)

# Interpolate the rupture limits to determine the rupture stresses at the given temperature
rupture_limits_at_temp = interpolate_at_temperature(TEMP, rupture_limits.index.to_numpy(dtype=float), rupture_limits.to_numpy(dtype=float))

# Calculate the creep times for each stress value in sigma_lookup using the rupture limits and times
creep_times_h = np.array([get_creep_time(stress, rupture_limits_at_temp, rupture_times_h) for stress in sigma_lookup])

# Calculate the time intervals (dt) between each time step in hours
dt_h = np.diff(time_h, prepend=0.0)

# Calculate the creep damage
damage = dt_h / creep_times_h

# Calculate the cumulative creep damage at each time step
cumulative_damage = np.cumsum(damage)

# Determine the time at which the cumulative creep damage reaches the limit
creep_limit_time_h = np.interp(CREEP_DAMAGE_LIMIT, cumulative_damage, time_h, left=np.nan, right=np.nan)
print(f"Creep damage reaches {CREEP_DAMAGE_LIMIT} at t ≈ {creep_limit_time_h:,.2f} h ({creep_limit_time_h/24/365:,.2f} years).")


#################################################################################################
# Plotting the creep damage history
################################################################################################

import matplotlib.pyplot as plt

# Plot the creep damage history
fig, ax = plt.subplots()
ax.plot(time_h, cumulative_damage, label="Creep Damage")
if not np.isnan(creep_limit_time_h):
    ax.axvline(creep_limit_time_h, color="red", linestyle="--", label="Damage Limit Time")
ax.axhline(CREEP_DAMAGE_LIMIT, color="black", linestyle=":", label="Damage Limit")
ax.set_xlabel("Time (h)")
ax.set_ylabel("Creep Damage")
ax.set_title("Creep Damage History")
ax.legend()
ax.grid()
fig.savefig("creep_damage_plot.png")
fig.show()

# Plot the equivalent stress history
fig2, ax2 = plt.subplots()
ax2.plot(time_h, sigma_eq/1000, label="Equivalent Stress (ksi)")
ax2.set_xlabel("Time (h)")
ax2.set_ylabel("Equivalent Stress (ksi)")
ax2.set_title("Equivalent Stress History")
# ax2.legend()
ax2.grid()
fig2.savefig("equivalent_stress_plot.png")