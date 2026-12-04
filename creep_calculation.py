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

def get_creep_time(
    lookup_stress_ksi, log_rupture_stresses, log_rupture_times_h,
    log_weld_times_h, weld_factors, rtol=1e-8, max_iterations=100,
):
    if not np.isfinite(lookup_stress_ksi) or lookup_stress_ksi <= 0:
        raise ValueError(f"Lookup stress must be finite and positive, got {lookup_stress_ksi} ksi.")

    log_lookup_stress = np.log(lookup_stress_ksi)
    weld_factor = 1.0
    previous_log_duration = None

    for _ in range(max_iterations):
        # Dividing by the weld factor gives the corresponding parent-material stress.
        log_parent_stress = log_lookup_stress - np.log(weld_factor)
        # During iteration, allow endpoint values to seed the next update.
        log_duration = np.interp(log_parent_stress, log_rupture_stresses, log_rupture_times_h)
        new_weld_factor = np.interp(log_duration, log_weld_times_h, weld_factors)

        if (
            previous_log_duration is not None
            and abs(log_duration - previous_log_duration) <= rtol
            and abs(np.log(new_weld_factor / weld_factor)) <= rtol
        ):
            # Check bounds before accepting a result obtained with endpoint values.
            if not (
                log_rupture_stresses[0] - rtol <= log_parent_stress <= log_rupture_stresses[-1] + rtol
                and log_weld_times_h[0] - rtol <= log_duration <= log_weld_times_h[-1] + rtol
            ):
                raise ValueError(
                    f"Lookup stress {lookup_stress_ksi:.6g} ksi gives a solution outside "
                    "the rupture stress or weld factor table range."
                )
            return np.exp(log_duration)

        previous_log_duration = log_duration
        weld_factor = new_weld_factor

    raise RuntimeError(
        f"Rupture time for lookup stress {lookup_stress_ksi:.6g} ksi did not "
        f"converge after {max_iterations} iterations."
    )

#################################################################################################
# Process the creep damage analysis
################################################################################################

# Load the material rupture data and weld factor CSV files
rupture_stress = pd.read_csv("rupture_stress.csv", index_col=0)
weld_factor = pd.read_csv("stress_rupture_factor.csv", index_col=0)

# Interpolate the parent-material rupture stresses and weld factors separately.
rupture_stress = rupture_stress.sort_index()
weld_factor = weld_factor.sort_index()
rupture_times_h = rupture_stress.columns.to_numpy(dtype=float)
weld_times_h = weld_factor.columns.to_numpy(dtype=float)
rupture_stresses = interpolate_at_temperature(
    TEMP, rupture_stress.index.to_numpy(dtype=float), rupture_stress.to_numpy(dtype=float),
)
weld_factors = interpolate_at_temperature(
    TEMP, weld_factor.index.to_numpy(dtype=float), weld_factor.to_numpy(dtype=float),
)

# The inverse rupture curve uses ascending stress. The weld curve uses ascending duration.
rupture_order = np.argsort(rupture_stresses)
weld_order = np.argsort(weld_times_h)
log_rupture_stresses = np.log(rupture_stresses[rupture_order])
log_rupture_times_h = np.log(rupture_times_h[rupture_order])
log_weld_times_h = np.log(weld_times_h[weld_order])
weld_factors = weld_factors[weld_order]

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

# Solve for the rupture time at each lookup stress.
creep_times_h = np.array([
    get_creep_time(
        stress, log_rupture_stresses, log_rupture_times_h, log_weld_times_h, weld_factors,
    )
    for stress in sigma_lookup
])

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