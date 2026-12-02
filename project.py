"""Run the 304H stainless steel weld creep analysis from the command line."""

import argparse
import json
from pathlib import Path

import pandas as pd

from creep_functions import (
    calculate_creep_damage,
    get_damage_limit_time,
    get_rupture_limits,
)

PROJECT_DIR = Path(__file__).resolve().parent
MATERIAL_DIR = PROJECT_DIR / "materials" / "304H_SS"

def plot_creep_damage(time, damage, limit_time=None):
    """Plot the creep damage history and optional limit time."""
    import matplotlib.pyplot as plt

    plt.figure()
    plt.plot(time, damage, label="Creep Damage")
    if limit_time is not None:
        plt.axvline(limit_time, color="red", linestyle="--", label="Damage Limit Time")
    plt.axhline(1.0, color="black", linestyle=":", label="Damage Limit")
    plt.xlabel("Time (h)")
    plt.ylabel("Creep Damage")
    plt.title("Creep Damage History")
    plt.legend()
    plt.grid()
    plt.savefig(PROJECT_DIR / "creep_damage_plot.png")


def main():
    with (MATERIAL_DIR / "properties.json").open(encoding="utf-8") as material_file:
        properties = json.load(material_file)
    stress_factors = properties["creep_stress_factors"]

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "workbook", nargs="?", type=Path, default=PROJECT_DIR / "CreepDataforNoram-Updated.xlsx",
        help="Excel stress history (defaults to the bundled workbook)",
    )
    parser.add_argument("--temperature-f", type=float, default=1166, help="Hold temperature in °F")
    parser.add_argument(
        "--analysis-method", choices=stress_factors, default="elastic_perfectly_plastic",
        help="Analysis method used to select K′",
    )
    parser.add_argument("--output", type=Path, help="Write the per-sample damage table to this CSV")
    args = parser.parse_args()

    data = pd.read_excel(args.workbook)
    rupture_stress = pd.read_csv(MATERIAL_DIR / properties["rupture_data"]["file"], index_col=0)
    weld_factor = pd.read_csv(MATERIAL_DIR / "stress_rupture_factor_US.csv", index_col=0)
    rupture_limits = get_rupture_limits(args.temperature_f, rupture_stress, weld_factor)
    damage = calculate_creep_damage(
        data,
        rupture_limits["weld_rupture_ksi"],
        C=properties["equivalent_stress"]["C"],
        k_prime=stress_factors[args.analysis_method],
    )

    elapsed_h = damage["dt_h"].sum()
    total_damage = damage["dt_over_Td"].sum()
    print(f"Total creep damage over {elapsed_h:,.2f} hours: {total_damage:.6g}")

    damage_limit = 1.0  # Creep-only limit (zero fatigue damage).
    limit_time_h = get_damage_limit_time(damage, damage_limit)
    if limit_time_h is None:
        print(f"Creep damage does not reach {damage_limit:g} within the available history.")
    else:
        print(f"Creep damage reaches {damage_limit:g} at t ≈ {limit_time_h:,.2f} h.")

    if args.output is not None:
        damage.to_csv(args.output, index=False)

    plot_creep_damage(damage["time_h"], damage["cumulative_damage"], limit_time=limit_time_h)

    damage.to_csv(PROJECT_DIR / "damage_table.csv", index=False)

if __name__ == "__main__":
    main()
