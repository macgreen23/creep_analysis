# Creep Analysis

`creep_calculation.py` estimates cumulative creep damage using the provided rupture stress and rupture factor tables.

## Run the analysis

From the project directory, install the dependencies and run the script.
The default run reads the Abaqus stress history from
[`CreepDataforNoram-Updated.xlsx`](CreepDataforNoram-Updated.xlsx).
This can be changed by changing the `DATA_FILE` to match the input data.

```sh
python -m pip install numpy pandas openpyxl matplotlib
python creep_calculation.py
```

## Input files

Keep these files in the project directory.

| File | Contents |
| --- | --- |
| `rupture_stress.csv` | Parent-material rupture stress in ksi. Rows are temperatures in °F, and columns are rupture durations in hours. Values come from Table HBB-II-2300|
| `stress_rupture_factor.csv` | Dimensionless weld rupture factors using the same temperature and duration labels. The tables can cover different ranges. Values comes from Table HBB-II-2400|
| `CreepDataforNoram-Updated.xlsx` | Abaqus stress history. Set `DATA_FILE` to use a different `.xlsx` or `.csv` file. |

The stress history must include `Time` in seconds, `MaxPrinc`, `MidPrinc`,
`MinPrinc`, and `VM` in psi, and dimensionless `TRIAX`. Provide the rows in
time order, with time measured from the start of the hold.

## Settings

Edit the constants at the top of `creep_calculation.py`.

| Constant | Default | Meaning |
| --- | --- | --- |
| `TEMP` | 1166 °F | Hold temperature |
| `C` | 0.24 | 304H material constant for the equivalent stress calculation |
| `DATA_FILE` | `"CreepDataforNoram-Updated.xlsx"` | Abaqus stress history file |
| `K_PRIME` | 0.9 | Analysis factor used to convert equivalent stress to lookup stress |
| `CREEP_DAMAGE_LIMIT` | 1.0 | Cumulative damage threshold |

## Output

The script prints the interpolated time when cumulative damage reaches the
threshold. It reports `nan` when the supplied history does not bracket the
threshold. It saves the damage history plot as `creep_damage_plot.png` and
marks the threshold crossing when one is available.

![Cumulative creep damage versus time in hours, with the damage threshold marked](creep_damage_plot.png)
