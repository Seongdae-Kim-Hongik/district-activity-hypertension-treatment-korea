#!/usr/bin/env python3
# build_pool_htn.py - Builds the covariate pool and outcome (people treated for hypertension, I10-I15; resident population denominator; age-standardised expected counts; Medical Aid share for a sensitivity version) from the reference dataset (ST_REF_DATASET, read-only). Village sports facility counts are corrected with gate/code/06_village_corrections.py output.
# Part of the code for: Analysis code for a district-level spatiotemporal study of physical activity, sports facilities and hypertension treatment in Korea, 2011-2024. License: MIT.
import os, hashlib, sqlite3, unicodedata
import numpy as np, pandas as pd
NFC = lambda s: unicodedata.normalize("NFC", str(s))
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); PAN = os.path.join(ROOT, "02_패널"); GT = os.path.join(HERE, "gate")
DB = os.environ["ST_REF_DATASET"]
sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()
h0 = sha(DB); m0 = os.stat(DB).st_mtime
con = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)
M = {"walking_rate": "walking_practice_rate", "moderate_pa_rate": "moderate_pa_rate", "public_sport_fac_per100k": "public_sports_facilities_per_100k", "village_sport_fac_per100k": "village_sports_facilities_per_100k",
     "obesity_rate": "obesity_rate", "high_risk_drinking": "high_risk_drinking_rate", "smoking_rate": "current_smoking_rate", "screening_uptake": "screening_uptake",
     "basic_livelihood_rate": "basic_livelihood_rate", "urban_population_share": "urban_population_share", "physicians_per_1000": "physicians_per_1000", "sex_ratio": "sex_ratio", "fiscal_independence": "fiscal_independence",
     "pop80_share": "pop80_share", "hit_and_run_rate": "hit_and_run_rate", "traffic_culture_index": "traffic_culture_index", "fires_per_10000": "fires_per_10000", "tertiary_educated_share": "tertiary_educated_share",
     "perceived_stress_rate": "perceived_stress_rate", "clinics_per_100k": "clinics_per_100k", "older_single_household_share": "older_single_household_share",
     "employment_rate": "employment_rate", "green_area_share": "green_area_share", "nutrition_label_use_rate": "nutrition_label_use_rate", "monthly_drinking_rate": "monthly_drinking_rate"}
cols = ",".join(f'"{v}_raw"' for v in M.values())
D = pd.read_sql(f'select tag, year, fbd_region, sigungu_cd, population, {cols} from disease_panel where year between 2011 and 2024', con); D["fbd_region"] = D.fbd_region.map(NFC)
D["sigungu_cd"] = D.sigungu_cd.astype(str).str.replace(r"\.0$", "", regex=True)
B = pd.read_sql("select year, fbd_region, sigungu_cd, population, offset, cases, E, E_crude from disease_panel where tag='HTN' and year between 2011 and 2024", con)
B["fbd_region"] = B.fbd_region.map(NFC); B["sigungu_cd"] = B.sigungu_cd.astype(str).str.replace(r"\.0$", "", regex=True)
assert len(B) == 229 * 14 and B.fbd_region.nunique() == 229 and B[["cases", "E", "E_crude", "offset"]].notna().all().all() and (B.E > 0).all() and (B.offset > 0).all() and (B.cases >= 0).all()
for y, g in B.groupby("year"): assert abs(g.E.sum() - g.cases.sum()) < 1e-6 * g.cases.sum(), y
P = B[["year", "fbd_region", "sigungu_cd", "population"]].sort_values(["year", "fbd_region"]).reset_index(drop=True); log = []
for k, v in M.items():
    c = v + "_raw"; n = D.groupby("tag")[c].apply(lambda s: s.notna().sum())
    full = [t for t in n[n == 3206].index if not (k == "public_sport_fac_per100k" and t == "BRCA")]
    tags = full or [n.idxmax()]
    W = D[D.tag.isin(tags)].pivot_table(index=["year", "fbd_region"], columns="tag", values=c, dropna=False)
    spread = float((W.max(1) - W.min(1)).abs().max(skipna=True) or 0); assert spread < 1e-9, (k, spread)
    s = W.iloc[:, 0].rename(k); P = P.merge(s.reset_index(), on=["year", "fbd_region"], how="left", validate="one_to_one")
    log.append((k, c, len(tags), tags[0], spread, int(P[k].notna().sum())))
V = pd.read_csv(os.path.join(GT, "tables", "T07b_village_facilities_corrected.csv"), dtype={"sigungu_cd": str}, encoding="utf-8-sig")
P = P.merge(V, on=["sigungu_cd", "year"], how="left", validate="one_to_one"); assert P.loc[P.year != 2015, "vil_n_sqlite"].notna().all()
chk = (P.vil_n_sqlite / P.population * 1e5 - P.village_sport_fac_per100k).abs().max(); assert chk < 1e-6, chk
P["village_sport_fac_per100k_sqlite"] = P.village_sport_fac_per100k
P["village_sport_fac_per100k"] = P.vil_n_corrected / P.population * 1e5
P["village_sport_fac_per100k"] = P.groupby("fbd_region").village_sport_fac_per100k.transform(lambda s: s.interpolate(method="linear", limit_area="inside"))
assert P.village_sport_fac_per100k.notna().all()
ch = P[(P.village_sport_fac_per100k - P.village_sport_fac_per100k_sqlite).abs() > 1e-9]
ch[["year", "fbd_region", "sigungu_cd", "population", "vil_n_sqlite", "vil_n_corrected", "village_sport_fac_per100k_sqlite", "village_sport_fac_per100k"]].assign(var="village_sport_fac_per100k", rule="village facility correction + within-district linear interpolation").to_csv(
    os.path.join(GT, "tables", "G00_village_changed_cells.csv"), index=False, encoding="utf-8-sig")
print("village facility cells changed:", len(ch))
MA = pd.read_sql('select year, fbd_region, "nhis__의료급여1종__진료실인원수" as ma1, "nhis__의료급여2종__진료실인원수" as ma2 from region_year where year between 2011 and 2024', con); MA["fbd_region"] = MA.fbd_region.map(NFC)
P = P.merge(MA, on=["year", "fbd_region"], how="left", validate="one_to_one"); assert P[["ma1", "ma2"]].notna().all().all()
P["medical_aid_care_share"] = (P.ma1 + P.ma2) / P.population * 100; P = P.drop(columns=["ma1", "ma2"])
log.append(("medical_aid_care_share", "region_year nhis__의료급여1종+2종__진료실인원수 / population", 1, "region_year", 0.0, int(P.medical_aid_care_share.notna().sum())))
P = P.merge(B[["year", "fbd_region", "cases", "offset"]].rename(columns={"cases": "htn_cases", "offset": "htn_pop"}), on=["year", "fbd_region"], how="left", validate="one_to_one")
assert P.htn_cases.notna().all() and (P.htn_pop > 0).all() and np.allclose(P.htn_pop, P.population)
P.drop(columns=["vil_n_sqlite", "vil_n_corrected"]).to_csv(os.path.join(PAN, "EXT_canonical_pool_HTN.csv"), index=False, encoding="utf-8-sig")
B.rename(columns={"E": "E_std"})[["year", "fbd_region", "sigungu_cd", "cases", "offset", "E_std", "E_crude"]].to_csv(os.path.join(PAN, "HTN_Estd.csv"), index=False, encoding="utf-8-sig")
cov = pd.DataFrame(log, columns=["var", "source", "n_tags", "rep_tag", "max_spread", "n_nonnull"]); cov.to_csv(os.path.join(GT, "tables", "G00_pool_coverage.csv"), index=False, encoding="utf-8-sig")
print(cov.to_string(index=False))
for t2 in ["DROWN", "TRANS"]:
    X = pd.read_sql(f"select year, fbd_region, cases, E from disease_panel where tag='{t2}' and year between 2011 and 2024", con); X["fbd_region"] = X.fbd_region.map(NFC)
    assert len(X) == 3206 and X.notna().all().all()
    os.makedirs(os.path.join(ROOT, "04_분석", t2), exist_ok=True)
    X[["year", "fbd_region", "cases"]].to_csv(os.path.join(ROOT, "04_분석", t2, f"panel_{t2}.csv"), index=False, encoding="utf-8-sig")
    X.rename(columns={"E": "E_std"})[["year", "fbd_region", "E_std"]].to_csv(os.path.join(PAN, f"{t2}_Estd.csv"), index=False, encoding="utf-8-sig")
con.close(); h1 = sha(DB); m1 = os.stat(DB).st_mtime
open(os.path.join(GT, "G00_base_hash.txt"), "w").write(f"reference dataset {DB}\nbefore sha256={h0} mtime={m0}\nafter sha256={h1} mtime={m1}\nsame={h0 == h1 and m0 == m1}\n")
print("pool", P.shape, "missing cells", int(P.drop(columns=["vil_n_sqlite", "vil_n_corrected"]).isna().sum().sum()), "reference hash unchanged:", h0 == h1 and m0 == m1)
