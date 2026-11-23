# %%
# from abaqus import *
# from abaqusConstants import *
import numpy as np
import pandas as pd

file = "CreepDataforNoram-Updated.xlsx"
data = pd.read_excel(file)
print(data.columns)

C = 0.24
time = data["Time"].to_numpy()
max_princ = data["MaxPrinc"].to_numpy()
mid_princ = data["MidPrinc"].to_numpy()
min_princ = data["MinPrinc"].to_numpy()
princ = data[["MaxPrinc", "MidPrinc", "MinPrinc"]].to_numpy()
vonmises = data["VM"].to_numpy()
triax = data["TRIAX"].to_numpy()
sigma_e = data["Sigma-e"].to_numpy()

def get_equivalent_stress(princ, mises, triax, C):
    Ss = np.linalg.norm(princ, axis=1)
    return mises * np.exp(C*((3*triax*mises)/Ss - 1))

# sigma_e_star = get_equivalent_stress(max_princ, mid_princ, min_princ, vonmises, C, triax)
sigma_e_star = get_equivalent_stress(princ, vonmises, triax, C)
error = sigma_e_star - sigma_e

print("Maximum absolute error:", np.max(np.abs(error)))
print("Mean absolute error:", np.mean(np.abs(error)))

print("All close:", np.allclose(
    sigma_e_star,
    sigma_e,
    rtol=1e-5,
    atol=1e-8
))

df = pd.read_csv("materials/304H_rupture_stress.csv", index_col=0)

temperatures = df.index.to_numpy(dtype=float)
rupture_times = df.columns.to_numpy(dtype=float)
rupture_stresses = df.to_numpy(dtype=float)
