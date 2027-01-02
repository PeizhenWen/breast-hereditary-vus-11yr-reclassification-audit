# Conflicting Interpretations of Uncertain Variants in Hereditary Breast Cancer Genes

Reproducible Python (3.10) and R (4.5.3) analysis scripts, multi-state Aalen-Johansen competing-risk models, conflict-polarity forensics, staggered difference-in-differences with exact 1,024-draw Rademacher wild cluster bootstrapping, cross-ancestry restricted cubic spline and Fine-Gray survival models, publication figure-generation scripts, and frozen aggregate summary tables analyzing 11-year ClinVar reclassification trajectories (2015-2026) and gnomAD v4.1 cross-ancestry equity across ten NCCN-listed hereditary breast cancer susceptibility genes.

## Contents

### `code/`
- `code/01a_download_clinvar_longitudinal.py` — Streams 25 semi-annual ClinVar variant summary archives (2015-2026) and clinical submission summary with SHA-256 verification.
- `code/01b_download_gnomad_enigma_clingen_civic.py` — Retrieves QC-annotated gnomAD v4.1, BRCA Exchange ENIGMA, ClinGen eRepo, and CIViC datasets.
- `code/02_analyze_vus_trajectories.py` — Primary harmonization engine with *RAD51D*/*RAD51L3-RFFL* readthrough rescue, permanent *AlleleID* bridging, and exact Whiffin FAF95 screening.
- `code/02b_r_mstate_its.R` — Core R 4.5.3 Aalen-Johansen competing-risk, Fine-Gray regression, TWFE DiD, and Newey-West ITS engine.
- `code/02c_consensus_sensitivities.py` — 100%-matched (40,372/40,372) >=2-star consensus, baseline star, and oscillation audit.
- `code/02d_temporal_benchmark_and_horizon_sensitivities.py` — Temporal benchmarking CIs (ENIGMA/eRepo), 10-year potential follow-up, lag-truncated DiD, and gnomAD coverage audit.
- `code/02e_comprehensive_polarity_and_policy_audit.py` — June 2023 *BRCA1*/*BRCA2* coldspot conflict wave forensics, clinical polarity disaggregation (benign lag vs LP/P-involving), complete 399-variant BA1/BS1 catalog with strict high-coverage sensitivity, and immutable archived snapshot transition-rate panel builder.
- `code/02f_r_comprehensive_sensitivities.R` — Wave-robust Aalen-Johansen CIFs, exact 1,024-draw Rademacher wild cluster bootstrap, updated *CHEK2*/*ATM* MAVE and standardized VCEP publication-date DiD, BJS imputation with jackknife CIs, dynamic Sun-Abraham, clean-panel all-gene ITS, and restricted cubic spline / gene-stratified cross-ancestry survival models.
- `code/04_make_figures.py` — Generates all publication-grade vector PDFs and 300-DPI PNGs (Figures 1-3 and Supplementary Figures S1-S4).

### `results/`
- `results/master_results.json` — Primary census, competing-risk, gnomAD v4.1, and 3-star external benchmark outputs.
- `results/r_mstate_its_results.json` — Core R 4.5.3 competing-risk and policy outputs.
- `results/consensus_sensitivities.json` — 100%-matched consensus-tier and oscillation sensitivities.
- `results/temporal_benchmark_and_horizon_sensitivities.json` — Exact Clopper-Pearson benchmarking CIs and cohort-horizon sensitivities.
- `results/comprehensive_sensitivity_and_polarity_audit.json` — Conflict-polarity disaggregation, wave-robust CIFs, WCB-1,024 policy suite, snapshot-rate DiD, RCS/gene-stratified survival, and strict BA1/BS1 audit.
- `results/monthly_gene_resolution_panel.csv` — 143-month gene-by-month recorded definitive evaluation panel.
- `results/ba1_bs1_pure_vus_review_catalog.csv` — Complete 18-variant QC-PASS pure VUS BA1/BS1 expert-review catalog.
- `results/ba1_bs1_all399_review_catalog.csv` — Complete 399-variant QC-PASS BA1/BS1 expert-review catalog (18 pure VUS + 381 conflicting with polarity and strict coverage flags).
- `results/raw_data_sha256.json` — Cryptographic SHA-256 digests for all 70 locked raw archival files (155.13 MB).

### `environment/`
- `environment/python_environment.txt`
- `environment/r_session_info.txt`
- `environment/manifest_sha256.json`

## Reproduction

1. Install Python (3.10) and R (4.5.3) dependencies recorded in `environment/python_environment.txt` and `environment/r_session_info.txt`.
2. Run `code/01a_download_clinvar_longitudinal.py` and `code/01b_download_gnomad_enigma_clingen_civic.py` to retrieve raw public archives.
3. Run `code/02_analyze_vus_trajectories.py`, `code/02c_consensus_sensitivities.py`, `code/02d_temporal_benchmark_and_horizon_sensitivities.py`, and `code/02e_comprehensive_polarity_and_policy_audit.py` (which invokes the R 4.5.3 scripts).
4. Run `code/04_make_figures.py` to regenerate all figures.
5. Verify cryptographic integrity against `environment/manifest_sha256.json`.
