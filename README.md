# MPC 309 TNO Archival Recovery & MPC 608 ITF Astrometric Forensics

**Author:** Karan Singh (`@krn17`, ORCID `0009-0001-9422-5934`)  
**Builds directly on:** [`10.5281/zenodo.25496743`](https://doi.org/10.5281/zenodo.25496743) / [`skydex.org/mpc309-itf-bug-and-rescued-tnos`](https://skydex.org/mpc309-itf-bug-and-rescued-tnos)

## Verified Findings
1. **`2025 NK560` (`K25Nu0K`)  -  11.05-Year 3-Opposition Rubin + VST/KiDS + DECam Rescue (MPC `vmsops` ACCEPTED `0000CRPd`):**
   - Linked to rescued `MPC 309` `K309_21577 / M002501` (`2014-07-20`, `RA 54h -> 21h`) + 3 deep `2016B-0288` CTIO DECam `VR` exposures (`ON 3×3 SNR = 22.5, 11.9, 14.6` vs same-filter `OFF = -0.27, -0.97, -0.07`; sky motion `330.06"` in `3.961 d`).
   - 20-obs 11-body REBOUND IAS15 `1D RMS = 0.0785"` ($a = 47.2036$ AU, $e = 0.2831$, $q = 33.84$ AU, $i = 28.67^\circ$); blind LOO predicts `2014 309` to `6.754"` (`1,153×` collapse).
   - **Live MPC Receipt:** `2026-12-21T20:42:43.063_0000CRPd` (`vmsops_status: ACCEPTED`, obsIDs `LxpJOd110000CRPd010000001..3`).
2. **`2015 KY418` (`K15Kf8Y`)  -  3.09-Year 3-Opposition Candidate 5:2-Resonant SDO Rescue via 6 Consecutive Gaia-DR3 CFHT MegaPrime Exposures:**
   - Linked to rescued `MPC 309` `K309_19933 / M002302` (`2014-03-26`, `RA 47h -> 14h`) + **6 consecutive `2017-04-27` CFHT 3.6m MegaPrime (`568`) exposures** recalibrated onto proper-motion-propagated Gaia DR3 (`15-48` Gaia3 stars/frame, plate RMS `0.033"-0.072"`): `3× 320s g` + `3× 300s r`, `ON SNR = 16.9-23.3`, `FWHM = 0.49"-0.55"`, vs Gaia3-registered `2007-04-12` CFHT `OFF` (`3×3 = -1.29..+1.42`, circular `ap = -3.10..-0.67`) and empty `LSDR10 = -0.47..-2.63`; sky motion `1.842"` in `31.0 min` (`3.568"/hr`); JPL `SBIdent 5' = 0`.
   - 29-obs 11-body REBOUND IAS15 `1D RMS = 0.0901"` (`309` RMS `= 0.0305"`, `568` RMS `= 0.0262"`; $a = 55.3085$ AU, $e = 0.4408$, $q = 30.93$ AU, $Q = 79.69$ AU, $i = 14.92^\circ$); blind LOO (`2015+2017` Gaia3 only) predicts `2014 309` to **`0.372"`**!
3. **`MPC 608` (Haleakala-AMOS) Forensic Crack  -  `2004-04-21` `+3.000 hr` Bug + `34.3%` Full-ITF Corruption:**
   - Exact `+3.000 hr` (`+10,800 s`, PDT vs HST) forward timestamp error on `2004-04-21` (`153` obs / `51` physical tracklets; `140/140` daytime `SunAlt > 0°` → `153/153` night). `49/51` (`96.1%`) verified on live JPL Horizons (`608@399`): **`0.597"` vs `72.82"` uncorrected negative control (`122×` collapse)** + Haleakala parallax (`0.561"` vs `644 = 1.943"`, `500 = 2.762"`).
   - Full 2,726-line `MPC 608` ITF audit adds 6 WCS-shifted nights (`2003-08-09`: `651/657`; `2000-04-29`: `54` obs exact `+88.016 s` RA → `874.94"` to `0.764"`; 4 nights `78` obs) = **`936 / 2,726` (`34.3%`) affected observations** across 7 nights (`942` obs night-total).

## Offline Verification
```bash
python3 reproduce_all_findings.py
```


### Live MPC Submission Receipts
- `2025 NK560` (W84 DECam, 3 obs): `2026-12-21T20:42:43.063_0000CRPd` (`vmsops` ACCEPTED, 3/3 unique obsIDs `LxpJOd110000CRPd010000001..3`)
- `2015 KY418` (568 CFHT MegaPrime, 6 Gaia-DR3 obs): `2026-12-22T04:17:01.220_0000CRT9` (`vmsops` ACCEPTED, 6/6 unique obsIDs `Lxq40j3Y0000CRT9010000001..6`)

- **Permanent Zenodo Archive (ORCID 0009-0001-9422-5934):** https://doi.org/10.5281/zenodo.25513030
- **Skydex Finding:** https://skydex.org/horizon1-2025nk560-2015ky418-mpc608-forensics
