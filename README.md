# Creep analysis

Install the Python dependencies and run the analysis from the project directory.

```sh
python -m pip install numpy pandas openpyxl
python project.py
```

The defaults use the bundled workbook, a hold temperature of 1166 °F, and the
elastic-perfectly-plastic analysis method. The script reports total creep damage
and when it reaches the creep-only limit of 1, if the history reaches that limit.
Use `--output` to save the per-sample damage table.

```sh
python project.py --output creep_damage.csv
python project.py --help
```

The workbook uses seconds for `Time` and psi for the principal and von Mises
stresses. It must include `Time`, `MaxPrinc`, `MidPrinc`, `MinPrinc`, `VM`,
and `TRIAX` columns. `creep_functions.py` contains the reusable calculations.
