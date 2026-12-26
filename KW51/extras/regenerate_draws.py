"""Optional provenance for layout_draws.mat. No bridge inputs or results.
NumPy 2.3.5 and SciPy 1.17.0. MATLAB loads the distributed draws directly.
Run this utility only to recreate the random design.
"""
from pathlib import Path
import numpy as np
from scipy.io import savemat
from scipy.stats import qmc

def generate():
    data = {"permutation": np.random.default_rng(90131).permutation(916) + 1}
    for n in (6, 12):
        data[f"points{n}"] = qmc.Sobol(n, scramble=True, seed=455).random_base2(9)
    # Prefix of the noise field is sufficient for the published layouts.
    # Up to 3 installed and 1+2+3+4+5+6 selected positions may be distinct.
    for i in range(8):
        n = (6, 12)[(i // 2) % 2]
        v, a = [(29, -.38), (34, .12)][i % 2]
        length = 116.316 + 73.1 + (79. if n == 12 else 0.)
        exit_time = 2 * length / (v + np.sqrt(v*v + 2*a*length))
        count = len(np.arange(0., exit_time, .02)[::10])
        data[f"design{i}"] = np.random.default_rng(1000+i).random((600,n))
        data[f"train{i}"] = np.random.default_rng(5000+i).random((600,n))
        rng = np.random.default_rng(511808+i)
        data[f"test{i}"] = rng.random((316,n))
        data[f"coeff{i}"] = rng.normal(size=(23,316))
        data[f"noise{i}"] = rng.normal(size=(24,count,316))
    return data

if __name__ == "__main__":
    savemat(Path(__file__).with_name("layout_draws.mat"), generate(), do_compression=True)
