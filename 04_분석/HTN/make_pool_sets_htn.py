#!/usr/bin/env python3
# make_pool_sets_htn.py - Writes the pre-specified model-settings files (main and sensitivity versions) and the hypothesis table before model fitting.
# Part of the code for: Analysis code for a district-level spatiotemporal study of physical activity, sports facilities and hypertension treatment in Korea, 2011-2024. License: MIT.
import os, json, hashlib
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); PAN = os.path.join(ROOT, "02_패널")
POOL = "EXT_canonical_pool_HTN.csv"
P = pd.read_csv(os.path.join(PAN, POOL), encoding="utf-8-sig"); assert len(P) == 229 * 14 and P.notna().all().all()
FORCED = ["urban_population_share", "physicians_per_1000", "sex_ratio", "fiscal_independence", "pop80_share"]
NEG = ["hit_and_run_rate", "traffic_culture_index", "fires_per_10000"]
HYP = ["walking_rate", "moderate_pa_rate", "public_sport_fac_per100k", "village_sport_fac_per100k", "obesity_rate", "smoking_rate", "high_risk_drinking", "basic_livelihood_rate", "screening_uptake"]
SENS = ["tertiary_educated_share", "medical_aid_care_share"]
OTHER = ["perceived_stress_rate", "older_single_household_share", "clinics_per_100k", "moderate_pa_rate", "monthly_drinking_rate", "nutrition_label_use_rate", "employment_rate", "green_area_share"]
X = lambda L: ["ext__" + v for v in L]; XK = lambda v: "ext__" + v
LAB = {"urban_population_share": "Urban population share (%)", "physicians_per_1000": "Physicians per 1,000", "sex_ratio": "Sex ratio (men per 100 women)", "fiscal_independence": "Fiscal independence (%)",
       "pop80_share": "Population aged 80+ (%)", "hit_and_run_rate": "Hit-and-run rate", "traffic_culture_index": "Traffic culture index", "fires_per_10000": "Fires per 10,000",
       "walking_rate": "Walking practice rate (%)", "moderate_pa_rate": "Moderate physical activity rate (%)", "public_sport_fac_per100k": "Public sports facilities per 100,000",
       "village_sport_fac_per100k": "Village sports facilities per 100,000", "obesity_rate": "Self-reported obesity (%)", "smoking_rate": "Current smoking (%)", "high_risk_drinking": "High-risk drinking (%)",
       "basic_livelihood_rate": "Basic livelihood security recipients (%)", "screening_uptake": "General health screening uptake (%)", "tertiary_educated_share": "Tertiary-educated share (%)",
       "medical_aid_care_share": "Medical Aid beneficiaries treated (% of residents)"}
EXP = {"walking_rate": "-", "moderate_pa_rate": "-", "public_sport_fac_per100k": "-", "village_sport_fac_per100k": "-", "obesity_rate": "+", "smoking_rate": "+", "high_risk_drinking": "+", "basic_livelihood_rate": "+", "screening_uptake": "+"}
WIN = {"W1_2011-15": [2011, 2015], "W2_2016-19": [2016, 2019], "W3_2020-24": [2020, 2024]}
pov = [{"year": 2023, "fbd_region": "경상남도창원시", "population": 1009038, "source": "KOSIS 2023 resident registration total, integrated Changwon city (corrected 2023 population)"}]
SETS = {"S1_narrative_full": X(HYP), "S2_core": X(["walking_rate", "public_sport_fac_per100k", "obesity_rate", "basic_livelihood_rate", "screening_uptake"]),
        "S3_physical_activity": X(["walking_rate", "moderate_pa_rate", "public_sport_fac_per100k", "village_sport_fac_per100k"]), "S4_lifestyle_risk": X(["obesity_rate", "smoking_rate", "high_risk_drinking"]),
        "S5_deprivation_care": X(["basic_livelihood_rate", "screening_uptake"]), "S6_risk_deprivation": X(["obesity_rate", "smoking_rate", "high_risk_drinking", "basic_livelihood_rate", "screening_uptake"])}
ALLV = ["htn_cases", "htn_pop"] + FORCED + NEG + sorted(set(HYP + SENS + OTHER))
def make():
    return {"tag": "HTN", "outcome_column": "ext__htn_cases", "outcome_label_en": "People treated for hypertension (ICD-10 I10-I15), NHIS regional health care utilisation statistics, annual, 2011-2024",
            "disease_en": "Hypertension (treated people)", "disease_ko": "Hypertension (treated people)", "pathway": "physical activity and facilities, lifestyle risk, deprivation and screening",
            "offset": "ext__htn_pop", "exclude_years": [], "forced": X(FORCED), "negative_controls": X(NEG), "offset_E_column": "E_std", "offset_E_file": "HTN_Estd.csv",
            "offset_E_label": "age-standardised expected treated people (indirect standardisation to national annual rates)", "graph": "593-edge contact graph (ST_GRAPH)",
            "population_override": pov, "sensitivity_only_extra": X(SENS), "version": "main", "main_set": "S1_narrative_full", "fixed_on": "before model fitting",
            "sets": SETS, "transform": {XK(v): "none" for v in FORCED + NEG + HYP + SENS + OTHER}, "expected_direction": {XK(k): v for k, v in EXP.items()},
            "rules": {"vif_action": "drop", "likelihood": "lower WAIC of the forced-only Poisson and negative binomial models", "set_choice": "principal model fixed in advance (main_set)", "credible": "95% CrI excludes 1",
                      "vif_drop": 10, "multiverse_specs": 200, "main_model_note": "Principal model = S1_narrative_full (hypothesis variables + five fixed controls).", "years": [2011, 2024], "windows": WIN, "covid_post_from": 2020,
                      "windows_note": "three periods fixed before fitting"},
            "note": "HTN = people treated for hypertension (I10-I15), resident population denominator, reference dataset outcome HTN.",
            "extra_columns": {"ext__" + v: [POOL, v] for v in ALLV}}
VERS = {"main": None, "s577": ("graph: queen contiguity, 577 edges", {}), "s2": ("no aged-80+ fixed control", {"forced": X(FORCED[:4])}),
        "sc": ("crude expected counts", {"offset_E_column": "E_crude", "offset_E_label": "crude E (population x national annual rate)"}),
        "x2021": ("2020-2021 excluded", {"exclude_years": [2020, 2021]}), "y1524": ("2015-2024 only", {"exclude_years": [2011, 2012, 2013, 2014]}),
        "ma": ("Medical Aid share as fixed control", {"forced": X(FORCED + ["medical_aid_care_share"])})}
H = []
for ver, spec in VERS.items():
    j = make()
    if spec:
        j["sens_note"] = spec[0]; j.update(spec[1]); j["version"] = ver
        if "forced" in spec[1]: j["sensitivity_only_extra"] = [v for v in j["sensitivity_only_extra"] if v not in j["forced"]]
    fp = os.path.join(HERE, f"sets_HTN_{ver}.json"); json.dump(j, open(fp, "w"), ensure_ascii=False, indent=1)
    H.append(f"sets_HTN_{ver}.json sha256={hashlib.sha256(open(fp, 'rb').read()).hexdigest()}")
rows = [dict(variable=XK(v), label_en=LAB[v], role=("forced_control" if v in FORCED else "negative_control" if v in NEG else "hypothesis" if v in HYP else "sensitivity"), expected_direction=EXP.get(v, "")) for v in FORCED + NEG + HYP + SENS]
hp = os.path.join(HERE, "hypothesis_table_HTN.csv"); pd.DataFrame(rows).to_csv(hp, index=False, encoding="utf-8-sig")
H.append("hypothesis_table_HTN.csv sha256=" + hashlib.sha256(open(hp, "rb").read()).hexdigest())
open(os.path.join(HERE, "sets_HTN_sha256.txt"), "w").write("\n".join(H) + "\n"); print("\n".join(H))
