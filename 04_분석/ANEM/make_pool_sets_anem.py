#!/usr/bin/env python3
# Part of the public analysis code for anaemia flags from national health screening in Korean districts, 2011-2024 (MIT licence). Inputs are read from environment variables; see README.md.
import os, json, hashlib, sys
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); PAN = os.path.join(ROOT, "02_패널")
POOL = "EXT_canonical_pool_ANEM.csv"
P = pd.read_csv(os.path.join(PAN, POOL), encoding="utf-8-sig"); assert len(P) == 229 * 14 and P.drop(columns=["vil_n_sqlite", "vil_n_v2"], errors="ignore").notna().all().all()
FORCED = ["urban_population_share", "physicians_per_1000", "sex_ratio", "fiscal_independence", "pop80_share"]
NEG = ["hit_and_run_rate", "traffic_culture_index", "fires_per_10000"]
X = lambda L: ["ext__" + v for v in L]; XK = lambda v: "ext__" + v
PATH = {
 "v1": dict(
  HYP=["walking_rate", "moderate_pa_rate", "public_sport_fac_per100k", "village_sport_fac_per100k", "obesity_rate", "smoking_rate", "high_risk_drinking", "basic_livelihood_rate", "screening_uptake"],
  SENS=["tertiary_educated_share", "medical_aid1_per100k", "hospitals_per100k", "public_health_use_rate", "living_alone_elderly", "general_hosp_per100k"],
  EXPECT={
   "walking_rate": "- (걷기 실천율: 신체활동·전반 건강 → 만성질환성 빈혈 감소; 체육 경로 주 가설)",
   "moderate_pa_rate": "- (중강도 신체활동: 위와 같음; 대안 + = 지구력 운동 희석성 빈혈은 지역 수준에서 작다고 봄)",
   "public_sport_fac_per100k": "- (공공체육시설: 신체활동 기회 구조)",
   "village_sport_fac_per100k": "- (마을체육시설, 정정판)",
   "obesity_rate": "± (비만율: 만성 염증성 빈혈(+) 또는 영양 과잉·높은 혈색소(−))",
   "smoking_rate": "- (흡연율: 일산화탄소 노출로 혈색소 상승 → 판정 감소)",
   "high_risk_drinking": "± (고위험음주: 대적혈구·출혈(+) 또는 혈색소 영향 작음)",
   "basic_livelihood_rate": "+ (수급률: 영양 결핍·만성질환 부담)",
   "screening_uptake": "± (수검률: 수검 집단 구성 선택)"},
  SETS=lambda: {"S1_narrative_full": "ALL",
        "S2_core": ["walking_rate", "public_sport_fac_per100k", "obesity_rate", "basic_livelihood_rate", "screening_uptake"],
        "S3_physical_activity": ["walking_rate", "moderate_pa_rate", "public_sport_fac_per100k", "village_sport_fac_per100k"],
        "S4_lifestyle_risk": ["obesity_rate", "smoking_rate", "high_risk_drinking"],
        "S5_deprivation_care": ["basic_livelihood_rate", "screening_uptake"],
        "S6_risk_deprivation": ["obesity_rate", "smoking_rate", "high_risk_drinking", "basic_livelihood_rate", "screening_uptake"]}),
 "v2": dict(
  HYP=["living_alone_elderly", "basic_livelihood_rate", "tertiary_educated_share", "screening_uptake", "hospitals_per100k", "public_health_use_rate", "smoking_rate", "high_risk_drinking", "obesity_rate"],
  SENS=["medical_aid1_per100k", "general_hosp_per100k", "walking_rate", "moderate_pa_rate", "public_sport_fac_per100k", "village_sport_fac_per100k"],
  EXPECT={
   "living_alone_elderly": "+ (독거 노인 가구 비율: 식사 질·영양 결핍, 만성질환 관리 공백)",
   "basic_livelihood_rate": "+ (수급률: 경제적 박탈 → 철 결핍·만성질환성 빈혈)",
   "tertiary_educated_share": "- (고등교육 비율: 건강 문해·식이 질)",
   "screening_uptake": "± (수검률: 넓은 수검은 건강한 수검자 포함(−) 또는 발견 확대(+))",
   "hospitals_per100k": "± (병원 10만 명당: 이전 진단·치료로 검진 시점 빈혈 감소(−) 또는 만성질환 집중(+))",
   "public_health_use_rate": "± (보건기관 이용률: 공공 1차 의료 연결)",
   "smoking_rate": "- (흡연율: 일산화탄소 노출로 혈색소 상승 → 판정 감소)",
   "high_risk_drinking": "± (고위험음주: 출혈·영양(+) 또는 영향 작음)",
   "obesity_rate": "± (비만율: 염증성 빈혈(+) 또는 영양 상태(−))"},
  SETS=lambda: {"S1_narrative_full": "ALL",
        "S2_core": ["living_alone_elderly", "basic_livelihood_rate", "tertiary_educated_share", "screening_uptake", "smoking_rate"],
        "S3_social_deprivation": ["living_alone_elderly", "basic_livelihood_rate", "tertiary_educated_share"],
        "S4_care_access": ["screening_uptake", "hospitals_per100k", "public_health_use_rate"],
        "S5_lifestyle": ["smoking_rate", "high_risk_drinking", "obesity_rate"],
        "S6_deprivation_lifestyle": ["living_alone_elderly", "basic_livelihood_rate", "smoking_rate", "high_risk_drinking", "obesity_rate"]}),
}
pov = [{"year": 2023, "fbd_region": "경상남도창원시", "population": 1009038, "source": "KOSIS DT_1YL20651E 2023 통합창원시 계(교정 인구 ~/sk_popfix)"}]
LAB_M = "indirectly sex-and-age-standardised expected number of screening attendees flagged for suspected anaemia: national sex- and age-specific proportions (2 sexes x 16 age bands, KOSIS DT_35007_N104/N099, same year) applied to the estimated sex-age structure of district attendees (district resident population by sex and age x national sex-age attendance rate, rescaled to the observed district attendee count by sex), rescaled so that annual expected equals observed totals, 2011-2024"
WIN = {"W1_2011-15": [2011, 2015], "W2_2016-19": [2016, 2019], "W3_2020-24": [2020, 2024]}
def make(pw):
    D = PATH[pw]; HYP, SENS, EXPECT = D["HYP"], D["SENS"], D["EXPECT"]
    sets = {k: X(HYP if v == "ALL" else v) for k, v in D["SETS"]().items()}
    allv = ["anem_cases", "anem_exam"] + FORCED + NEG + SENS + HYP
    return {"tag": "ANEM", "outcome_column": "ext__anem_cases",
     "outcome_label_en": "Number of general health screening attendees flagged as suspected anaemia (haemoglobin <12.0 g/dL in men, <10.0 g/dL in women; NHIS general health screening judgement, KOSIS DT_35007_N103, annual)",
     "disease_en": "Screening-flagged suspected anaemia", "disease_ko": "검진 빈혈 의심(질환의심 빈혈증)",
     "pathway": ("체육 경로 std3(비감염 결과): 체육 세트 + 생활습관 + 박탈·수검 구성. 신체활동 4지표 전부 null이면 v2." if pw == "v1" else "v2 빈혈 역학 세트(체육 4지표 전부 null일 때): 사회적 박탈·독거·교육 + 의료 접근 + 생활습관(흡연 혈색소 상승 포함)."),
     "selection_basis": "데스크 리젝 재투고(33 §1): N0 선별 건너뜀, 종속변수 정의만 36 자료지도에서 가져옴",
     "offset": "ext__anem_exam", "exclude_years": [], "forced": X(FORCED), "negative_controls": X(NEG),
     "offset_E_column": "E_std", "offset_E_file": "ANEM_Estd3.csv", "offset_E_label": LAB_M,
     "graph": "593-edge contact graph, ST_GRAPH=04_분석/ANEM/graph_593.graph", "population_override": pov, "sensitivity_only_extra": X(SENS),
     "version": f"std3 {pw} (screening-flagged suspected anaemia), 2011-2024",
     "fixed_on": "2026-11-28 (공변량 모형 적합 전 고정; 열람한 것 = E 빌더 출력·판정 구성 게이트·칸 게이트·풀 기술통계뿐, 계수 미열람)",
     "sets": sets, "transform": {XK(v): "none" for v in FORCED + NEG + SENS + HYP},
     "expected_direction": {XK(k): v for k, v in EXPECT.items()},
     "evidence": {XK(k): "근거 문헌은 정독 단계에서 확정(적합 전에는 방향과 기전만 고정)" for k in HYP},
     "rules": {"likelihood": "forced-only 모형 WAIC 낮은 쪽(Poisson/NB)", "set_choice": "WAIC 최소, 4 이내면 변수 적은 세트", "credible": "95% CrI 1 제외", "vif_drop": 10, "vif_action": "drop", "multiverse_specs": 200,
               "main_model_note": "주모형 = S1_narrative_full(가설 9 + 강제통제 5). 세트를 다시 바꾸지 않음.", "years": [2011, 2024], "windows": WIN, "covid_post_from": 2020, "windows_note": "시리즈 표준 3창(결과 전 고정)."},
     "note": "ANEM = 일반건강검진 판정 수검자 중 혈색소 기준 질환의심 빈혈증. 원표 시군구 합 = 전국 값(성별·연도별 차 0, numbers_anem_source.json). 판정 기준 원문 행 2012–2019판 동일, 전국 판정/기준미만 비 연도 계단(G09) → 연도별 ΣE=Σcases 재척도로 흡수, s1824 민감도. 시군구 성×연령 교차표 없음 → 수검자 연령구조는 인구×전국 수검률로 추정(sexE·sc 민감도).",
     "extra_columns": {"ext__" + v: [POOL, v] for v in allv}}
VERS = {"std3": None, "s577": ("민감도: 그래프만 queen 577", {}), "s2": ("민감도: 80세 이상 비율 강제통제 없음", {"forced": X(FORCED[:4])}),
 "sc": ("민감도: 비표준화(조) E(수검자 × 전국 연도 율)", {"offset_E_column": "E_crude_exam", "offset_E_label": "crude E (attendees x national annual proportion)"}),
 "sexE": ("민감도: 대안 E(성별만 표준화, 관측 성별 수검자)", {"offset_E_column": "E_sex", "offset_E_label": "sex-only standardised E (observed attendees by sex)"}),
 "x2021": ("민감도: 2020–2021 제외(코로나19 시기 수검 감소)", {"exclude_years": [2020, 2021]}),
 "smaid": ("민감도: 결과 구성 변수 강제 추가(의료급여 1종 10만 명당, 33 §0.7 B-6)", {"forced": X(FORCED + ["medical_aid1_per100k"])}),
 "s1824": ("민감도: 2018–2024만(판정/기준미만 비 안정 구간, G09)", {"exclude_years": list(range(2011, 2018))}),
 "soutl": ("민감도: 자기 중앙값 1.5배 밖 43칸 cases=NA(G03, 행 유지·INLA 예측)", {})}
H = []
for pw in ["v1", "v2"]:
    for ver, spec in VERS.items():
        j = make(pw)
        if spec:
            j["sens_note"] = spec[0]; j.update(spec[1])
            if "forced" in spec[1]: j["sensitivity_only_extra"] = [v for v in j["sensitivity_only_extra"] if v not in j["forced"]]
        name = ver if pw == "v1" else "v2" + ver
        fp = os.path.join(HERE, f"sets_ANEM_{name}.json"); json.dump(j, open(fp, "w"), ensure_ascii=False, indent=1)
        H.append(f"sets_ANEM_{name}.json sha256={hashlib.sha256(open(fp, 'rb').read()).hexdigest()}")
    D = PATH[pw]; rows = [dict(variable=XK(v), role="hypothesis", expected_direction=D["EXPECT"][v]) for v in D["HYP"]] + [dict(variable=XK(v), role="forced_control", expected_direction="통제") for v in FORCED] + \
        [dict(variable=XK(v), role="negative_control", expected_direction="0 기대") for v in NEG] + [dict(variable=XK(v), role="sensitivity_only", expected_direction="민감도 전용") for v in D["SENS"]]
    hp = os.path.join(HERE, f"hypothesis_table_ANEM_{pw}_prefit.csv"); pd.DataFrame(rows).to_csv(hp, index=False, encoding="utf-8-sig")
    H.append(f"{os.path.basename(hp)} sha256=" + hashlib.sha256(open(hp, "rb").read()).hexdigest())
open(os.path.join(HERE, "sets_ANEM_hash_before_fit.txt"), "w").write("# sets_ANEM json and hypothesis table SHA-256, before fitting\n" + "\n".join(H) + "\n")
print("\n".join(H))
