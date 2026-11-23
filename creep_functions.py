"""Numerical functions for weld creep damage analysis."""

import numpy as np
import pandas as pd


def get_equivalent_stress(princ, mises, triax, C):
    principal_norm = np.linalg.norm(princ, axis=1)
    return mises * np.exp(C * ((3 * triax * mises) / principal_norm - 1))


def interpolate_at_temperature(temp_f, temperatures_f, table):
    if not np.isfinite(temp_f) or not temperatures_f[0] <= temp_f <= temperatures_f[-1]:
        raise ValueError(
            f"{temp_f} °F is outside the table range "
            f"[{temperatures_f[0]}, {temperatures_f[-1]}] °F"
        )
    return np.array([np.interp(temp_f, temperatures_f, column) for column in table.T])


def get_rupture_limits(temp_f, rupture_stress, weld_factor):
    parent_values = interpolate_at_temperature(
        temp_f, rupture_stress.index.to_numpy(dtype=float), rupture_stress.to_numpy(dtype=float)
    )
    weld_values = interpolate_at_temperature(
        temp_f, weld_factor.index.to_numpy(dtype=float), weld_factor.to_numpy(dtype=float)
    )
    limits = pd.DataFrame(
        {"parent_rupture_ksi": parent_values},
        index=pd.Index(rupture_stress.columns.to_numpy(dtype=float), name="duration_h"),
    )
    limits["weld_factor"] = pd.Series(weld_values, index=weld_factor.columns.to_numpy(dtype=float))
    limits["weld_rupture_ksi"] = limits["parent_rupture_ksi"] * limits["weld_factor"]
    return limits


def get_rupture_life(lookup_stress_ksi, rupture_curve):
    curve = rupture_curve.dropna().sort_index()
    curve_stress_ksi = curve.to_numpy()
    curve_life_h = curve.index.to_numpy(dtype=float)
    if curve.size < 2 or not np.all(np.diff(curve_stress_ksi) < 0):
        raise ValueError("Rupture stress must decrease with life to invert this curve.")

    in_range = (lookup_stress_ksi >= curve_stress_ksi[-1]) & (
        lookup_stress_ksi <= curve_stress_ksi[0]
    )
    if not np.all(in_range):
        raise ValueError(
            f"{np.count_nonzero(~in_range)} stress samples fall outside the weld rupture curve "
            f"({curve_stress_ksi[-1]:.3g}–{curve_stress_ksi[0]:.3g} ksi); no extrapolation."
        )

    # np.interp requires ascending stress.
    return np.exp(np.interp(
        np.log(lookup_stress_ksi), np.log(curve_stress_ksi[::-1]), np.log(curve_life_h[::-1])
    ))


def calculate_creep_damage(data, rupture_curve, C, k_prime):
    time_h = data["Time"].to_numpy() / 3600
    # The hold starts at t = 0 and each interval uses its right-endpoint rupture life.
    dt_h = np.diff(time_h, prepend=0.0)
    if not np.isfinite(time_h).all() or np.any(dt_h < 0):
        raise ValueError("Timestamps must be finite and nondecreasing.")

    principal = data[["MaxPrinc", "MidPrinc", "MinPrinc"]].to_numpy()
    equivalent_stress_psi = get_equivalent_stress(
        principal, data["VM"].to_numpy(), data["TRIAX"].to_numpy(), C
    )
    lookup_stress_ksi = equivalent_stress_psi / (1_000 * k_prime)
    rupture_life_h = get_rupture_life(lookup_stress_ksi, rupture_curve)

    damage = pd.DataFrame({
        "time_h": time_h,
        "dt_h": dt_h,
        "lookup_stress_ksi": lookup_stress_ksi,
        "Td_h": rupture_life_h,
        "dt_over_Td": dt_h / rupture_life_h,
    }, index=data.index)
    damage["cumulative_damage"] = damage["dt_over_Td"].cumsum()
    return damage


def get_damage_limit_time(creep_damage, damage_limit=1.0):
    crossings = np.flatnonzero(creep_damage["cumulative_damage"].to_numpy() >= damage_limit)
    if crossings.size == 0:
        return None

    row = creep_damage.iloc[crossings[0]]
    return row["time_h"] - (row["cumulative_damage"] - damage_limit) * row["Td_h"]
