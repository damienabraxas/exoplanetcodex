# P_BERZINSH1997 — Theoretical Codex P I set (RYA-717, 2026-11-29)

Three P I lines outside both published solar sets (P_AGSS21, P_AK26), chosen so that every
telluric-correctable IR holding gets a P measurement. Selection, applied to every P I line in
`vald_solar_ir_9500_17000_hfson_raw.txt` (VALD3, Vmicro 1 central depth) plus the GES v6 optical list:

1. gf is a CALCULATION: Berzinsh et al. 1997 HFR (VALD `BSB`) or Kurucz-Peytremann (`KP`).
   Bell `GUES` gf (estimates, not calculations) are excluded: all K-band lines, and 16590.05/16803.37 in H.
2. VALD central depth >= 0.009, the weakest published-set line that measures consistently
   (9903.67: 5.42/5.43/5.42 on KP Kurucz/KP molecfit/IAG). Lines below 0.005 fail (9790.19,
   10769.51 read 6.06-6.46 everywhere). This removes every VIS, near-UV and red-optical line
   (GES theoretical EW <= 1.18 mA; 9175.81 is the deepest) and 10932.72/11572.37/10204.71-class lines.
3. Telluric: the RYA-1214 product criterion (window min molecfit transmission >= 0.80, +-1 A),
   per holding, from `data/audit/rya717/p_theoretical_telluric_verification.csv`.
   Dropped: 9563.44, 9593.51, 9734.76 (0.95 um H2O, window T ~0), 11186.75 (CRIRES J 0.50),
   15711.52 (CRIRES H 0.51). 11183.24 passes on CRIRES J (0.85). On Kitt Peak (window T 0.60)
   the ORCH's own KP method applies instead: the RYA-1079 per-pixel telluric mask (raw/corrected
   pair) removes the absorbed pixels from the fit. Fixed before any measurement.

Candidates and verdicts: `data/audit/rya717/p_theoretical_candidates.csv`.
Blind: no abundance from any of these lines was seen before adoption.
