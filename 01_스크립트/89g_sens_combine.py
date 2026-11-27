#!/usr/bin/env python3
# 89g_sens_combine.py - Combines sensitivity-suite outputs into summary tables. Usage: python3 89g_sens_combine.py HTN <version>
# Part of the code for: Analysis code for a district-level spatiotemporal study of physical activity, sports facilities and hypertension treatment in Korea, 2011-2024. License: MIT.
import os, sys, glob, math, numpy as np, pandas as pd
from decimal import Decimal, ROUND_HALF_UP
TAG, VER = sys.argv[1], sys.argv[2]; SUF = f"_{VER}" if VER else ""
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); R = os.path.join(ROOT, "04_분석", TAG, f"results{SUF}")
P = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(f"{R}/S41_part_*.csv"))], ignore_index=True)
S7 = pd.read_csv(f"{R}/S7_multiverse_summary.csv"); ROB = S7.loc[S7.robust, "cov"].tolist()
M3 = pd.read_csv(f"{R}/S3_main_IRR.csv").set_index("cov"); sgn = np.sign(np.log(M3.IRR))
alt = P[~P.analysis.str.startswith(("G2_noise", "H1_nco", "bw_twoway"))]
rows = []
for v in ROB:
    a = alt[alt["cov"] == v]; ok = (a.cred & (np.sign(np.log(a.IRR)) == sgn[v])).sum()
    rows.append(dict(cov=v, kept=int(ok), n_specs=a.analysis.nunique(), IRR_main=M3.IRR[v], IRR_min=a.IRR.min(), IRR_max=a.IRR.max()))
ret = pd.DataFrame(rows); ret.to_csv(f"{R}/S41_retention_by_cov.csv", index=False)
lo = []
for pre, lab in (("F1_drop_sido", "province"), ("F2_drop_year", "year")):
    a = P[P.analysis.str.startswith(pre)]
    for v in ROB:
        b = a[a["cov"] == v]; lo.append(dict(set=lab, cov=v, n=b.analysis.nunique(), n_cred_same_sign=int((b.cred & (np.sign(np.log(b.IRR)) == sgn[v])).sum())))
    k = a.groupby("analysis").first(); lo.append(dict(set=lab, cov="__robust_kept", n=len(k), n_cred_same_sign=f"{k.robust_kept.min()}-{k.robust_kept.max()} (median {k.robust_kept.median():g})", hotJ=f"{k.hot_jaccard_vs_main.min():.3f}-{k.hot_jaccard_vs_main.max():.3f}"))
pd.DataFrame(lo).to_csv(f"{R}/S41_leaveout_ranges.csv", index=False)
N = P[P.analysis.str.startswith("G2_noise")]; rr = []
for v in sorted(set(N["cov"])):
    b = N[N["cov"] == v]; q = np.log(b.IRR); se = (np.log(b.hi) - np.log(b.lo)) / (2 * 1.96); m = len(b)
    qb = q.mean(); W = (se ** 2).mean(); B = q.var(ddof=1); T = W + (1 + 1 / m) * B
    rr.append(dict(cov=v, m=m, IRR_pooled=round(math.exp(qb), 3), lo=round(math.exp(qb - 1.96 * math.sqrt(T)), 3), hi=round(math.exp(qb + 1.96 * math.sqrt(T)), 3), n_cred=int(b.cred.sum())))
nz = pd.DataFrame(rr) if rr else pd.DataFrame(columns=['cov', 'note']); nz.to_csv(f"{R}/S41_noise_rubin.csv", index=False)
nc = P[P.analysis.str.startswith("H1_nco") & P["cov"].isin(ROB)][["analysis", "cov", "IRR", "lo", "hi", "cred"]]; nc.to_csv(f"{R}/S41_nco_detail.csv", index=False)
def ev(r):
    r = 1 / r if r < 1 else r; return r + math.sqrt(r * (r - 1))
def r2(x): return float(Decimal(str(x)).quantize(Decimal("0.01"), rounding=ROUND_HALF_UP))
EV_SRC = "S3_main_IRR.csv (3 decimals)"; MV = M3[["IRR", "lo", "hi"]].copy()
_c = f"{R}/S1c_likelihood5_coef.csv"; _fam = str(M3["family"].iloc[0]) if "family" in M3 else "nbinomial"
if os.path.exists(_c):
    _C = pd.read_csv(_c); _C = _C[_C.model == _fam].set_index("cov")
    if set(ROB) <= set(_C.index): MV = _C.rename(columns={"est": "IRR"})[["IRR", "lo", "hi"]]; EV_SRC = f"S1c_likelihood5_coef.csv model={_fam} (4 decimals, refit of the principal model)"
print("E-value input:", EV_SRC)
E = []
for v in ROB:
    r, l, h = MV.IRR[v], MV.lo[v], MV.hi[v]; lim = l if r > 1 else h
    E.append(dict(cov=v, IRR=M3.IRR[v], E_point=r2(ev(r)), E_limit=r2(ev(lim)) if (lim > 1) == (r > 1) and lim != 1 else 1.0))
pd.DataFrame(E).to_csv(f"{R}/S41_evalues.csv", index=False)
