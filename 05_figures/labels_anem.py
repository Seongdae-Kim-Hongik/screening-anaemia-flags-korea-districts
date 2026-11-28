# Part of the public analysis code for anaemia flags from national health screening in Korean districts, 2011-2024 (MIT licence). Inputs are read from environment variables; see README.md.
# labels_anem.py — covariate display labels (no manuscript text).
_L = {"walking_practice_rate": "Walking practice (%)", "moderate_pa_rate": "Moderate-or-higher physical activity (%)", "public_sports_facilities_per_100k": "Public sports facilities per 100,000",
      "village_sports_facilities_per_100k": "Village sports facilities per 100,000", "obesity_rate_sr": "Obesity, self-reported (%)", "current_smoking_rate": "Current smoking (%)",
      "high_risk_drinking_rate": "High-risk drinking (%)", "basic_livelihood_rate": "Basic livelihood security recipients (%)", "screening_uptake": "General health screening uptake (%)",
      "urban_population_share": "Urban population share (%)", "physicians_per_1000": "Physicians per 1,000", "sex_ratio": "Sex ratio (men per 100 women)",
      "fiscal_independence": "Fiscal autonomy (%)", "pop80_share": "Residents aged 80 years or older (%)",
      "hit_and_run_rate": "Hit-and-run crashes", "traffic_culture_index": "Traffic culture index", "fires_per_10000": "Fires per 10,000"}
def _cov_label(c):
    return _L[c]
