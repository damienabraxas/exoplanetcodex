# Solar K: Asplund, Amarsi & Grevesse (2021)

RYA-734. Source: A&A 653, A141, DOI 10.1051/0004-6361/202140445, local `aa40445-21.pdf`,
Table A.1 on printed page 27 (K I block, three lines), all eight model columns, as RYA-1251
did for Na (`data/reference/na_agss21/`). Wavelengths are the printed nm x 10; EW in pm.
Re-read from the PDF 2026-12-16 against the transcription in docs/audit/rya734/k_campaign.md.
The K discussion is Sect. 3 (page 10): 3D non-LTE with the Reggiani+2019 atom, EWs of the
three weak lines 693.9, 1177.0, 1252.2 nm; the 769.9 nm resonance line is excluded for its
strength and NLTE effect but "fully consistent". Recommended 5.07 +/- 0.01 (stat) +/- 0.03 (syst).

Canonical joins: species, wavelength within 0.1 A, lower energy within 0.001 eV; one row each
(gf_086476, gf_167606, gf_167692); canonical log gf equals the printed value for all three
(-1.145, -0.481, -0.128).

Registered in `data/reference/solar_nlte_tables.yaml` as the cited solar correction for these
lines: 1D leg = MARCS non-LTE minus MARCS LTE (ENGINE-A), 3D leg = 3D non-LTE minus MARCS LTE
(ENGINE-A-3DNLTE). AGSS21's EWs are DISC-CENTRE INTENSITY; our product is FLUX, where NLTE is
larger (AG26; Zhang+2006 Table 2 flux corrections 6939 -0.07, 11769 -0.13, 12522 -0.22 vs
AGSS21's intensity 3D NLTE-LTE -0.03 / -0.05 / -0.06). Additive corrections to our 1D-LTE fit,
not our own 3D transfer; the geometry difference is priced the Asplund way (k_campaign.md).
