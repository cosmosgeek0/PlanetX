# Reassessing published far-infrared candidates for a distant Solar System planet: orbital direction, archival scan geometry, and color selection

**Technical research report — version 0.1, 11 December 2026**  
**Correspondence:** admin@cosmosgeek.org · b321014@iiit-bh.ac.in. AI-assisted analysis and drafting; not peer reviewed.

## Abstract

We reassess previously published IRAS and AKARI distant-planet candidates using their reported catalogue coordinates, observation windows, instrumental response and public archival pointing metadata. For the IRAS/AKARI pair F02211−4844 and J0220440−491247, a grid of independent heliocentric endpoint distances between 200 and 800 AU and daily effective IRAS epochs gives a heliocentric ecliptic longitude difference of −1.135° to −0.263°. Under the sampled distant, short-arc, bound-orbit assumptions, this direction is inconsistent with a prograde Planet Nine interpretation. Two separately reported AKARI candidates from Chen et al. have ecliptic latitudes near −30° and −32°; their separation across approximately one year is inconsistent with their representing the same object remaining beyond 200 AU. The published opposite-season images cannot test a 200 AU object at the corresponding displaced location for the first candidate. Public IRAS spacecraft pointing records identify specific scan and detector retrieval targets, but detector-level fluxes are not available in this analysis. A separate bandpass calculation shows that the published IRAS 100/60 µm flux-ratio criterion of 3 rejects ideal gray blackbody spectra colder than about 37.15 K, even when accounting for the measured IRAS spectral response. This is a conditional selection effect, not a measured survey completeness or an accusation of a software error. We provide numerical inputs, reproducible calculations and a prioritized list of missing evidence. No new planet is detected or excluded from the sky by this work.

## 1. Scope and evidence standards

The label Planet Nine refers here to the proposed distant prograde perturber of trans-Neptunian objects. PX2 denotes a narrower working search hypothesis with inclination ≤15° and illustrative distance 200–800 AU. These are search models, not established objects. The chosen 1.3-Earth-radius thermal model is a sensitivity example, not a measured radius or a unique prediction. The original literature sometimes tests more massive, warmer planets, so failure of a smaller, colder model to meet a cut is not necessarily a flaw in a search designed for another population.

The investigation distinguishes (i) real published numerical measurements, (ii) real pointing or instrument metadata, (iii) model-derived positions, colors and selection estimates, and (iv) inaccessible data. A published catalogue centroid can combine many exposures; an observation pointing is not a detection. A missing HTTP response is not an astronomical nondetection. A two-point orbit fit is not independent confirmation. All numerical results identified below as rerun can be reproduced with `../analysis/reproduce.py`. Historical computations not regenerated in this package are explicitly marked ledger-only. No claim depends on the availability of a private ledger to a reader of this report.

## 2. Candidate astrometry and photometry

### 2.1 Inputs

The Phan et al. (2025) and Chen et al. (2025) source rows are transcribed in `../data/candidates.csv`. These are published, not newly extracted detector data.

| Source | RA (deg) | Dec (deg) | Observational timing | Published flux densities (Jy) |
|---|---:|---:|---|---|
| F02211−4844 | 35.74075 | −48.51250 | IRAS 1983-06-26 to 1983-09-01; effective centroid time unknown | 0.24 at 60 µm; 0.52 at 100 µm |
| J0220440−491247 | 35.18379 | −49.21350 | AKARI 2006-12-26, 15:59:18.072 and 17:38:34.553 UTC | 0.09 at 65 µm; 0.27 at 90 µm |
| J0250422−150114 | 42.676 | −15.021 | AKARI 2007-07-28, 12:32:21.522 and 14:11:48.346 UTC | 0.61 and 1.62 at 90 µm |
| J0301112−164240 | 45.297 | −16.711 | AKARI 2006-07-30; individual times not recovered | 1.27 and 0.51 at 90 µm |

The Chen catalogue ellipses have reported axes 3.5 × 2.3 arcsec, with position angles 340.3° and 340.7°, respectively. They are not exposure-specific covariances. Individual IRAS and AKARI flux errors and scan-specific centroids are missing. The 65 µm Phan measurement is explicitly unreliable. No significance is assigned to the resulting colors or flux changes without an error model.

### 2.2 Heliocentric direction test

Let **u** be a unit J2000 equatorial source direction, **E** an observer's heliocentric vector (AU), and r the assumed heliocentric endpoint distance. Intersect the positive line of sight with the heliocentric sphere:

$$\rho=-\mathbf E\cdot\mathbf u+\sqrt{(\mathbf E\cdot\mathbf u)^2+r^2-|\mathbf E|^2},\qquad \mathbf x=\mathbf E+\rho\mathbf u.$$

Rotate **x** into the ecliptic frame. Its longitude is λ. The sign of the z component of angular momentum equals the sign of instantaneous longitude motion except at the pole. Under an unwrapped short arc with no complete revolution and a fixed two-body orbit plane, the sign of the observed heliocentric longitude difference therefore supplies a necessary directional condition. It does not determine the full orbit.

The rerun uses daily noon UTC IRAS effective epochs spanning 1983-06-26 through 1983-09-01, a single published AKARI time on 2006-12-26, independent r values 200–800 AU in 2 AU steps, and analytical Swiss Ephemeris/Moshier Earth heliocentric positions in J2000. These are geocentric substitutes, not spacecraft positions. The sampled IRAS longitude range is 5.51765–5.99495° and the AKARI range 4.86005–5.25447°. Their independent endpoint difference is −1.13490 to −0.26318°. A synthetic prograde 500 AU control recovers +0.70000°, validating the sign convention. The smallest negative margin is about 947 arcsec.

**Interpretation:** the pair is inconsistent with the prograde distant short-arc model over the tested domain. This is not an all-orbits impossibility proof: assumptions include a correctly associated pair, correct catalogue coordinate frames, no full revolution, and the stated endpoint distances. A highly eccentric orbit passing near the Sun or a different distance domain is not excluded by the screen alone. An exact covariance treatment requires native astrometry.

**Historical orbit reconstruction (A001, not regenerated by the included script).** The ledger describes a two-body shooting calculation using three candidate IRAS epochs (June 26, July 29, September 1), r=200:2:800 AU, and 81 line-of-sight velocity fractions of local escape speed; two transverse components were adjusted with a five-iteration RK4 endpoint correction (80 equal time steps). It reported 45,774 bound fitted solutions, initial radii 200–700 AU, inclinations 100.12–117.34°. For the initial 500–700 AU subset, the modeled June 26, 2006 position envelope was RA 35.39029–35.47220°, Dec −49.10117 to −49.05754°, with inclinations 115.18–117.34°. These are historical numerical outputs, not reproducible orbit counts in this release, and rectangular extrema are not credible intervals. A fitted two-epoch solution has no independent predictive validation. The much simpler direction test above is reproduced and does not require accepting the historical orbit count.

### 2.3 Chen candidates and seasonal coverage

The two Chen positions lie at ecliptic latitudes −29.881° and −32.317°. Both fail the illustrative low-inclination PX2 latitude gate, allowing for the small annual reflex offset at these distances. They need not fail a broader inclined-planet hypothesis individually.

Their great-circle separation is 3.03507° over 363 days. For an object remaining at radius ≥200 AU, the escape-speed ceiling is approximately $k\sqrt{2/r}$ AU/day, with $k=0.01720209895$ AU^(3/2)/day. Adding the calculated Earth baseline to the conservative traveled distance and dividing by a minimum observer distance of 199 AU gives an angular upper envelope of approximately 0.19080°. Therefore the two reported candidates cannot be one object in that stated distant bound class. They were not assumed to be the same object by the original authors.

Chen Fig. 6 gives six actual UTC scan labels, included in `../data/chen_scan_times.csv`. For J0250422−150114 the first July detection to first January scan is separated by about 184.06 days. With tangent east/north basis **e**, **n**, the first-order fixed-heliocentric reflex is $206264.806 [(\mathbf E_{July}-\mathbf E_{Jan})\cdot\mathbf e,(\mathbf E_{July}-\mathbf E_{Jan})\cdot\mathbf n]/r$ arcsec. The following values are rerun results, not measured centroid shifts.

| r (AU) | East (arcsec) | North (arcsec) | Reflex magnitude (arcsec) | Illustrative bound drift allowance (arcsec) |
|---:|---:|---:|---:|---:|
| 200 | −1941.49 | −696.26 | 2062.56 | 330.67 |
| 300 | −1294.33 | −464.18 | 1375.04 | 179.24 |
| 400 | −970.74 | −348.13 | 1031.28 | 116.18 |
| 500 | −776.60 | −278.51 | 825.02 | 83.02 |
| 800 | −485.37 | −174.07 | 515.64 | 40.95 |

The allowance uses an approximate escape-speed model at nearly constant distance; it is not a rigorous arbitrary-orbit envelope. At 200 AU the model's minimum separation is about 1732 arcsec, exceeding the 1273 arcsec half-diagonal of the published 30 arcmin square. A stationary-position absence in that figure does not test the 200 AU scenario. At 800 AU the position can fall in the square, but whether it lies in an actual valid scan strip depends on the original WCS and masks. The historical manual strip inspection suggested a possible intersection with one January strip, conditional on image orientation. No counterpart was measured. The two July detections are separated by 99.447 min, with model reflex of 0.601 arcsec at 200 AU and 0.150 arcsec at 800 AU. The observed flux ratio is 2.656; changes in distance alone cannot plausibly explain it, but noise, variable response, confusion and source variability remain. No formal rejection is derived from the flux ratio.

## 3. Candidate-specific archive retrieval targets

### 3.1 IRAS historical pointing records

NASA PDS `SCAN.TAB` provides real pointing records, with SOP/OBS, native start/stop seconds since 1981-01-01 UTC, scan elongation, clock angle and rate. A035 recovered selected rows in a bounded subset of a 5749-record table. It did not ingest every row or obtain native candidate photometry. For F02211−4844, an approximate B1950 conversion and scan-clock calculation identifies the following nominal crossings (derived, not directly observed times):

| SOP/OBS | Predicted UTC 1983-06-26 | Signed cross-track distance (arcmin) |
|---|---|---:|
| 303.31 | 14:39:54 | −19.060 |
| 303.38 | 16:22:44 | −6.778 |
| 304.05 | 18:05:30 | +5.512 |
| 304.10 | 19:48:18 | +17.827 |
| 304.15 | 21:31:07 | +30.092 |

Using the instrument focal-plane mask geometry, A036 derived five possible detector interceptions in each of the middle scans. The useful nominal 60 µm targets are 303.38 detectors 13/32 and 304.05 detector 37; the nominal 100 µm targets with larger edge margin include detectors 56/61. All ten derived detector targets, including less robust near-edge cases, are in `../data/iras_detector_targets.csv`. Native scan table values and derived crossing fields are separated in `../data/iras_scan_targets.csv`. These computations used approximate frame conversion, mean scan rate and evolving solar longitude. Detector masks, pointing history, response and flags must be independently verified. A nominal crossing is not evidence of a source.

### 3.2 Unresolved 2026 triplet

The 25 March 2026 Phan poster reports a three-position configuration, but the rendered figure does not expose absolute WCS, individual epochs or reliable centroids. A052 measured a rough geometric fingerprint from the poster: triangle sides approximately 142.7, 23.5 and 163.5 arcmin, and a common bright feature approximately 56.5 arcmin from the second-position anchor along the long side. This is a reading of a rendered illustration, not independent astrometry. Rotation/reflection, scale and identification are ambiguous. A053's toy model predicts about 1.17 accidental triangle-and-anchor matches for a 2 arcmin anchor radius under strong uniform-density and independent-angle assumptions; this is not an empirical false-alarm probability. The revised May poster was access-gated; the 2025 paper states that the dedicated AKARI-MUSL list is available by request. No request or access circumvention was attempted. Triplet 17 cannot yet be assigned a defensible absolute position or orbital solution from these data.

### 3.3 Previously published historical pairs

Five pairs digitized from Sedgwick & Serjeant's figures are included in `../data/sedgwick_pairs.csv`. With a shared J2000 assumption their apparent separations are 18.88–24.02 arcmin. Four lie outside the preferred 15° PX2 latitude region. The remaining pair #98 is near the ecliptic. Historical A002 also tested necessary angular-momentum and plane-slope bounds for two specifically chosen orbit families (a,q)=(350,200) and (500,200) AU; neither survived that numerical test. That detailed grid is not regenerated here. These objects were already rejected in the source paper; this is a conditional independent geometry check, not newly discovered candidates. Rowan-Robinson's high-latitude surviving IRAS triplet likewise does not fit the narrow PX2 gate. Its 75 reported SCANPI entries produce 10/18 above 2.5 at author-selected trajectory positions versus 9/57 at other trial positions (rerun from `rowan_scan_counts.csv`). Since the trial trajectory was selected on these data, neither the ratio nor its odds ratio constitutes independent evidence or a calibrated false-alarm rate.

## 4. Cold-spectrum selection in IRAS and AKARI

The 2024 predecessor poster used several infrared ratios, including upper limits on the longer-to-shorter flux-density ratio. A monochromatic blackbody test gives threshold temperatures of 29.69 K for F90/F65 ≤3, 36.72 K for F100/F60 ≤3, 45.89 K for F140/F90 ≤1 and 43.23 K for F160/F90 ≤1. A gray 30 K blackbody would fail the latter three cuts if reliable detections exist in all relevant bands. In particular, a wavelength-density spectrum $B_\lambda$ should not be directly interpreted as a Jy spectrum, which is a frequency-density spectrum $B_\nu$. At 30 K their maxima plotted against wavelength differ. This is a reason to verify units, not proof of an implementation error.

The later Phan 2025 preprint §3.3 retains the within-mission flux-ratio limit of 3, but does not retain the predecessor's stated long-band conditions. To assess the IRAS cut properly, we use the public relative spectral responses R(λ) and NASA's reference spectrum $F_\nu\propto\nu^{-1}$. For temperature T, the color factor mapping true monochromatic flux to quoted catalogue flux is

$$K_b(T)=\frac{\int B_\nu(\lambda,T)R_b(\lambda)\lambda^{-2}d\lambda}{B_\nu(\lambda_b,T)\int (\lambda/\lambda_b)R_b(\lambda)\lambda^{-2}d\lambda}.$$

Numerical trapezoid integration of the published response samples gives K60=0.92702 and K100=0.97536 at 40 K, and 0.91216 and 0.99035 at 50 K, consistent with the rounded published correction table. The corrected catalogue ratio crosses 3 at 37.14771 K, rather than the monochromatic 36.71547 K. At 30 K the modeled ratio is 4.96493; at 50 K it is 1.67826. The bandpass model therefore preserves the qualitative cold-spectrum selection effect. Noise, non-gray emissivity, nondetections and the exact treatment of missing bands may alter actual acceptance. The IRAS response calibration has its own uncertainties, especially for cold spectra. No claim is made about the unrecovered 2026 implementation.

![Model IRAS color-selection curves](iras_color_selection.png)

*Figure 1. Reproduced model ratio and published threshold; neither curve is measured planetary photometry.*

For the reported Phan pair, the nominal 100/60 ratio 0.52/0.24 gives 43.51 K in this idealized bandpass model. The nominal AKARI 90/65 ratio 3 does not agree with the corresponding simple gray model using approximate BSC corrections. The unreliable 65 µm measurement and unknown errors prevent a statistical thermal veto. The ratio result is also conditional on treating both IRAS bands as originating from a single source.

The flux scaling used in this report is $F_\nu=\pi(R_p/\Delta)^2 B_\nu(T)$ with unit emissivity. For example, a 1.3 Earth-radius, 30 K body at 200 AU produces far less than 0.2 Jy in the IRAS 60 µm band. At 800 AU flux is another factor of 16 lower. Survey cutoffs for larger and warmer planets do not directly describe such smaller objects.

## 5. Limitations and specific next observations

1. Obtain calibrated IRAS detector profiles for the exact SOP/OBS/detector targets, including local noise, saturation and scan direction. Retrieve the corresponding `IRASPOS.TAB` state records (documented as B1950 ecliptic vectors, 200 s sampling), correctly transform frames, and verify timing. The source flux at the predicted crossing has not yet been measured in this work.
2. For AKARI, obtain each candidate's actual scan WCS, date, independent centroid and covariance, per-band photometry and observer state. Search the displaced January corridor, not just the catalogue position, using the actual coverage and a physically bound trajectory ensemble. Determine the individual scan response before interpreting flux variability.
3. Recover absolute timed astrometry for Triplet 17 and verify any proposed geometric fingerprint with original WCS. Do not count same-figure cross-band image registration as a separate observing epoch.
4. Test known-asteroid ephemerides with the correct observer and exposure time. Compare stationary objects and cirrus with same-band matched displaced controls, not merely a generic catalogue match. Require a genuinely independent held-out detection and a bound orbit with uncertainties before any candidate promotion.

Direct SCANPI, individual AKARI and Herschel scan, and spacecraft-state retrieval attempts failed during the preceding investigations; see `../notes/archive_handoff.md`. These failures are not source absence. The candidate registry remained unchanged. This paper supplies a reproducible rejection/selection diagnostic, not a blind completeness measurement or a planet detection.

## References and data availability

- Phan, T. L., et al. (2025), *A Search for Planet Nine with IRAS and AKARI Data*. [Journal DOI](https://doi.org/10.1017/pasa.2025.10024); [preprint §3.3, Table 2](https://arxiv.org/html/2504.17288v1).
- Chen et al. (2025), [journal DOI](https://doi.org/10.1017/pasa.2025.10037); [preprint and Fig. 6](https://arxiv.org/abs/2506.12854).
- Sedgwick & Serjeant (2022), [DOI](https://doi.org/10.1093/mnras/stac2044); [paper](https://oro.open.ac.uk/84507/1/stac2044.pdf).
- Rowan-Robinson (2021 preprint), [IRAS distant-planet search](https://arxiv.org/abs/2111.03831).
- Phan, [2024 poster](https://indico.phys.nthu.edu.tw/event/89/contributions/111/attachments/53/94/Terry_L_Phan-Poster.pdf); [March 2026 poster](https://indico.phys.nthu.edu.tw/event/188/contributions/912/attachments/304/461/Terry_Long_Phan-Poster_Competition-2026.pdf).
- NASA IRAS Explanatory Supplement, [response functions](https://lambda.gsfc.nasa.gov/data/interfaces/iras/spectral_resp.html), [color correction](https://lambda.gsfc.nasa.gov/data/interfaces/iras/colorcorr.html), [detector geometry](https://irsa.ipac.caltech.edu/IRASdocs/exp.sup/ch2/C4.html); [PDS scan archive](https://sbnarchive.psi.edu/pds3/iras/IRAS_6_SDR_SATELLITE_STATUS_V1_1/data/).
- AKARI [FIS Bright Source Catalogue release notes](https://data.darts.isas.jaxa.jp/pub/akari/AKARI-FIS_Catalogue_AllSky_BrightSource_1.0/AKARI-FIS_BSC_V1_RN.pdf).

Small numerical transcriptions, their source metadata, regenerated figures and code are included in this repository. The original catalogue/scan data remain with their source archives; no unpublished third-party data are distributed. Historical calculations without code or complete inputs are marked accordingly. No final claim of novelty relative to all literature is made; scholarly review and source verification are required before formal submission.
