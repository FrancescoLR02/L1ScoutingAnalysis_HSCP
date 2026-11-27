"""
Fit limit(k) = A * k^(-xi) for each mass point, using the jsons written by lumi_scaling.sh,
and convert the improvement of imprKBMTF into an equivalent luminosity factor.

    python3 fit_xi.py
"""
import json
import numpy as np

LUMI_DIR = '/eos/user/f/flarover/HSCP_2025/COMBINE/CMSSW_15_0_10/src/CombineHarvester/newDatacard/datacardsTest/lumi_scaling'
KS = [1, 2, 4, 10]
IMPR_JSON = '/eos/user/f/flarover/HSCP_2025/COMBINE/CMSSW_15_0_10/src/CombineHarvester/imprKBMTF_Datacard/datacards/cmb/limits_cmb_default.json'   

lim = {k: json.load(open(f'{LUMI_DIR}/limits_lumi{k}.json')) for k in KS}
impr = json.load(open(IMPR_JSON))

masses = sorted(lim[1].keys(), key=float)

print(f"{'mass':>6} {'xi':>6} {'mod/impr':>9} {'L_equiv':>8}")
xis = []
for m in masses:
    y = np.array([lim[k][m]['exp0'] for k in KS])
    # straight-line fit in log-log: log(limit) = log(A) - xi * log(k)
    slope, _ = np.polyfit(np.log(KS), np.log(y), 1)
    xi = -slope
    xis.append(xi)

    ratio = lim[1][m]['exp0'] / impr[m]['exp0']
    print(f"{float(m):6.0f} {xi:6.3f} {ratio:9.2f} {ratio ** (1 / xi):8.1f}")

print(f"\nmean xi = {np.mean(xis):.3f}")