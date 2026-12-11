# Motion-aware searches for cold distant planets in existing infrared and submillimeter observations: empirical contaminants and feasibility of archival stacking

**Technical research report — version 0.1, 11 December 2026**  
**Correspondence:** admin@cosmosgeek.org · b321014@iiit-bh.ac.in. AI-assisted analysis and drafting; not peer reviewed.

## Abstract

Searches for slowly moving cold Solar System bodies in far-infrared maps face several distinct selection effects: stationary catalogues merge observations, background galaxies and cirrus mimic cold colors, and differencing or coaddition suppresses sources whose apparent positions vary. We test a bounded set of 35 published Herschel source centroids in the 4C+41.17 field observed at two epochs. A frozen-heliocentric 200–800 AU reflex grid produces five apparent links within 5 arcsec among 216 comparisons. Artificially displaced positions produce zero to four comparable links; five of eight distinct endpoints have older independent 1.2 mm counterparts within 5 arcsec, and all five apparent pairs have a plausible stationary alternative. Using 23 usable actual JCMT observation dates and measured noise values in M17SWex, a simulated circular-orbit grid produces fixed-position stack responses of only 6.4–10.5% of intrinsic flux, while ideal track-aligned sensitivity can be useful near 200 AU for an illustrative 1.3-Earth-radius, 30–50 K body. A separate GASTON-GP dual-band calculation gives ideal aligned signal-to-noise ratios of 10.3–18.4 at 200 AU but below 5 at 400–800 AU for the same model. None of these signals is measured in the native maps; calibrated observation-level products are necessary to test these forecasts. We provide selected data, code, negative controls and a practical archival search protocol. No planetary candidate is independently confirmed and no empirical sky exclusion is claimed.

## 1. Why a stationary catalogue is not a moving-object survey

For an object at heliocentric distance r AU, the maximum approximate opposite-season annual reflex displacement is $2\times206264.806/r$ arcsec, i.e. about 2063, 1031 and 516 arcsec at 200, 400 and 800 AU. Actual displacement depends on observing geometry. Intrinsic motion can add or subtract from that reflex. These scales exceed the beams of many infrared/submillimeter instruments, while within-hour apparent motion can be much smaller than the beam. Both limits matter: long-baseline coadds spread a moving source across the sky; short-baseline differencing intended to remove the stationary background can also remove a distant moving source.

For a circular Gaussian beam with FWHM w and displacement d, the matched-filter response of a positive image minus a displaced negative image, normalized to an isolated positive peak, is

$$1-\exp[-2\ln(2)(d/w)^2].$$

This expression uses the autocorrelation of the Gaussian template and white, spatially independent noise. It is not the raw difference-map peak or a universal sensitivity law. At d≪w it approaches zero quadratically. Real data have correlated background, beam asymmetry and filtering; injection/recovery in the actual reduction is needed. The ledger experiments A003, A006, A017, A056 and A081 explored related effects with real observing cadences and idealized models. No original-pixel injection is included here.

## 2. Empirical cold-color contaminants

The historical IRAS minisurvey sample of nine initially unidentified sources (Houck et al. 1984, 1985) gives a useful retrospective challenge set. A061 recovered published 60 and 100 µm measurements and follow-up classifications. Eight objects were associated with galaxies and the ninth with cirrus. Nominal monochromatic gray blackbody temperatures for eight of nine fell between 25 and 50 K, despite nonplanetary explanations. Four objects were within the working ±15° ecliptic gate. One source (0422+009) had pointlike 60 µm emission in eight scans but pointlike 100 µm emission in only two; the extended and displaced long-wavelength feature makes its cold color unreliable. These are source-paper follow-up identities, not new spectroscopy. This selected sample does not estimate a population contamination fraction. See the separate experiment index for additional galaxy, dust and asteroid controls.

The model for thermal flux density uses

$$B_\nu(T)=\frac{2h\nu^3}{c^2}\frac{1}{e^{h\nu/k_BT}-1},\qquad F_\nu=\pi(R_p/\Delta)^2 B_\nu(T).$$

The analysis uses unit emissivity and a spatially unresolved isothermal disk with observer distance Δ approximated by heliocentric distance. A plausible color is not unique to planets; a color inconsistent with this model need not reject every physically possible planet. Treat upper limits as censored information, not zero or a detection with an arbitrary error. Instrument response and beam-specific flux extraction should be matched before comparing spectra.

## 3. Real two-epoch linkage test: 4C+41.17

### 3.1 Published inputs

Wylezalek et al. (2013) report SPIRE observations on 21 September 2010 (ObsID 1342204958, 250/350/500 µm, 721 s) and PACS observations on 12 October 2010 (ObsIDs 1342206336/7, 70/160 µm, 1404 s per scan). We use eight actual PACS 160 µm centroids and 27 actual SPIRE 250 µm centroids from their Table 3. They are band-level centroids, not exposure-level measurements; their individual uncertainties are unavailable. The field has ecliptic latitude about +18.5°, so it serves as a methodological test rather than a priority narrow-PX2 field.

The source coordinates are included in `../data/4c41_centroids.csv`. We construct tangent coordinates using the scale 15 cos(41.509°) arcsec per second of right ascension and declination offsets in arcsec. The two observation dates are approximated by noon UTC. Analytical Earth ephemerides substitute for the Herschel spacecraft trajectory; they must not be used for a precision orbit claim.

### 3.2 Reproduced linking and controls

The calculated frozen-heliocentric reflex vector for the later relative to the earlier visit is (2808.8804, 23345.7271) arcsec·AU in east and north coordinates. For every one of the 216 cross-epoch pairs we search integer distances r=200–800 AU, using the Euclidean residual between the observed displacement and this vector divided by r. The fixed residual threshold is 5 arcsec. It is not a measured covariance or a fitted bound-orbit likelihood. This toy selection is deliberately simple; a true candidate requires motion and orbit fitting.

| PACS source | SPIRE source | Best grid distance (AU) | Minimum residual (arcsec) |
|---:|---:|---:|---:|
| 9 | 12 | 219 | 1.64 |
| 16 | 12 | 218 | 0.54 |
| 17 | 15 | 527 | 2.55 |
| 17 | 16 | 800 | 4.68 |
| 20 | 19 | 322 | 4.26 |

These are five apparent positional matches, not detections. Shift the PACS positions by +60 arcsec east, −60 east, +60 north and −60 north, retaining the real source pattern and repeating the full grid. The counts are 0, 1, 4 and 3. The unshifted five links are therefore not obviously exceptional relative to these limited controls. Four arbitrary shifts are not independent sky samples, and do not yield a meaningful discovery p-value.

![Shifted coordinate controls](shifted_controls.png)

*Figure 1. Apparent links from real catalogued coordinates and artificial coordinate displacements. These controls are transformations, not separate observations.*

### 3.3 Independent older submillimeter counterparts

Greve et al. (2007) report 12 1200 µm MAMBO sources in the same field, measured from combined March 2004 and winter 2004–2005 observations. We compare all eight distinct endpoints of the five apparent links with all 12 MAMBO coordinates. Five endpoints have a counterpart within 5 arcsec; four shifted-coordinate controls produce zero matches each. The coordinate table and reconstruction are included. The positions of PACS 9 and 16 are blended/close, so their matches are not five independent galaxies. Other reported FIR/MIR counterparts supply a plausible stationary explanation for the fifth pair (PACS20–SPIRE19), even though neither endpoint of that pair has a MAMBO match within 5 arcsec. This is an empirical stationary-contamination demonstration, not proof that no moving object is superposed in the field.

The historical ledger gave 46.655 arcsec as SPIRE19's nearest MAMBO separation; the rebuilt table calculation yields 44.380 arcsec. The discrepancy does not change the 5 or 10 arcsec classification. We use the rerun value and flag the transcription/reconstruction discrepancy. No independent third planetary centroid is present.

## 4. Feasibility example: M17SWex at 850 µm

### 4.1 Observations and model

Park et al. (2024, AJ 168:122) provide 24 actual JCMT visit dates (MJD), scan identifiers and 850 µm RMS values, February 2020–August 2023. One poor-quality visit is excluded as in the source paper. The field center is RA=274.625°, Dec=−16.8566667°, ecliptic latitude +6.51°. The numerical input table is `../data/m17swex_visits.csv`. The paper's source catalogue is derived from stationary maps; it does not provide an independent list of all moving detections.

To test geometry and sensitivity, initialize a model at the field center in the first visit at heliocentric radius r. Intersect the ray with the radius-r sphere as in Paper 1. Generate 32 equally spaced circular-velocity directions in the plane perpendicular to the initial heliocentric radial vector. Propagate analytically with angular rate $0.01720209895/r^{3/2}$ radians/day. These circular trajectories span many inclinations, including retrograde, with no population weighting. Subtract the model Earth vector at each date, project into the first epoch tangent plane and retain positions within an assumed circular radius of 900 arcsec (nominal PONG1800). Actual WCS/masks and individual scan timing are absent.

The assumed beam is Gaussian with FWHM 14.6 arcsec. For weights $w_i=\sigma_i^{-2}$, the modeled static-stack response at position x is

$$A(x)=\frac{\sum_i w_i I_i\exp[-4\ln 2\,|x-p_i|^2/14.6^2]}{\sum_i w_i},$$

where $I_i$ is the nominal footprint indicator. The reported response is the maximum evaluated at individual visit centroids, not a continuous global optimum. The ideal aligned RMS is $1/\sqrt{\sum_{I_i=1} w_i}$. This assumes independent noise, constant flux, a stable beam, accurate alignment and no filtering losses. A stationary control at the center has response 1 and all-visit nominal RMS 2.0685 mJy.

### 4.2 Reproduced results

| r (AU) | In-footprint visits (min/median/max) | Ideal aligned RMS range (mJy) | Static peak recovery (fraction) | 850 µm modeled flux at 30/40/50 K (mJy) |
|---:|---|---|---|---|
| 200 | 5/7/14 | 2.573–4.356 | 0.0636–0.0849 | 20.54 / 29.56 / 38.65 |
| 400 | 13/16/23 | 2.069–2.634 | 0.0849–0.0864 | 5.14 / 7.39 / 9.66 |
| 800 | 23/23/23 | 2.069–2.069 | 0.0849–0.1051 | 1.28 / 1.85 / 2.42 |

The historical A085 maximum at 800 AU was 0.1071; the rebuilt code evaluates a slightly different sampled-direction/visit-centroid grid and gives 0.1051. The qualitative result is robust to that small difference. At 200 AU, ideal track-aligned 5σ thresholds are roughly 12.86–21.78 mJy, compared with 20.54–38.65 mJy for the assumed 30–50 K planet model. The ordinary unshifted coadd would retain at most about 3.28 mJy for the 50 K 200 AU example. At 400–800 AU the tested model falls below the corresponding 5σ thresholds. Larger radii, higher temperatures, different trajectories or observing coverage change these results.

This is a strong motivation to inspect individual calibrated maps in the M17SWex field (proposal M20AL007), but not evidence of a planet, a statement of completeness or a detection limit applicable to every orbit. Real cloud emission, map filtering, covariance, local noise and the number of searched tracks must be modeled. Actual per-visit FITS products were not obtained.

## 5. Feasibility example: GASTON-GP dual-band data

Zhou et al. (2026) provide actual median RMS per run for 11 GASTON-GP observing campaigns from 2017 to 2021 at 260 and 150 GHz. The `gaston_runs.csv` table lists them. Assuming complete common coverage and independent Gaussian noise, combining all runs gives ideal RMS values 1.8151 and 0.5593 mJy. For model flux F in each band, the ideal joint significance is $\sqrt{\sum_{i,b}(F_b/\sigma_{ib})^2}$.

| Distance (AU) | Joint modeled SNR, T=30 K | T=40 K | T=50 K |
|---:|---:|---:|---:|
| 200 | 10.33 | 14.36 | 18.40 |
| 400 | 2.58 | 3.59 | 4.60 |
| 800 | 0.65 | 0.90 | 1.15 |

The eighth-highest optimistic *single-run joint* SNR at 200 AU is only 2.35, 3.26 or 4.17 for these temperatures. Thus the published eight-of-eleven detection requirement for stationary variability analysis would not select these hypothetical models, even before the stricter per-band condition and positional motion. It should not be interpreted as a completeness statement for moving bodies.

The reported variable S174/G024.485+0.614 supplies a control: measured deep-map peaks 19.9 and 40.6 mJy/beam yield a 260/150 GHz ratio of 0.490 and a spectral index −1.296. Gray 30–50 K blackbodies predict the opposite spectral slope (ratio roughly 2.74–2.85). Published repeated compact position and radio counterparts favor a stationary radio source. These are source-paper observations and interpretations, not new independently retrieved radio centroids; beam and variability weighting may affect the ratio. The model and literature evidence do not constitute a planetary candidate.

## 6. A single-epoch lead that requires displaced-position tests

A078 recorded a previously published JCMT point source in the IC220115A field (Urata & Huang, 2026): RA=357.527329°, Dec=+26.442072°, 850 µm flux 16.9 mJy/beam and local RMS 3.2 mJy/beam, reported at a delay of about 3.67 d after the 15 January 2022 neutrino trigger. The 19 January observation time is inferred from a rounded delay, not an independently recovered integration midpoint. The subsequent January 30–31 observations reported no source at the original position; the combined local limit is 9.4 mJy/beam at 3σ. These measurements were previously published and are not independently verified map extractions in this package.

The historical analytical model predicts the following approximate east/north shifts (arcsec) from the initial point. It assumes geocentric ephemerides, a fixed heliocentric point, approximate visit times and no intrinsic motion.

| Distance (AU) | Jan 30 | Jan 31 |
|---:|---|---|
| 200 | (+112.08, −32.26) | (+123.36, −34.01) |
| 400 | (+56.04, −16.13) | (+61.68, −17.00) |
| 800 | (+28.02, −8.06) | (+30.84, −8.50) |

These positions may still be inside the nominal follow-up field, but actual maps were unavailable, and intrinsic orbital velocity widens the search. The ecliptic latitude is approximately +25°, outside the favored low-inclination PX2 region. A transient astrophysical source or noise is a viable explanation; the original authors favor fading. A single detection and later stationary-position absence do not establish moving-object identity. This lead is *unpromoted*. Verify the published reference and original data before further use. It is included as a specific example of a missing test rather than a new candidate claim.

## 7. Proposed reproducible search and validation protocol

- Start with verified individual calibrated maps rather than survey coadds; record observation start/end and exact observer ephemerides, WCS, map masks, units, PSF and noise/covariance. Keep same-visit simultaneous bands distinct from independent dates.
- Generate a bound-orbit hypothesis bank with explicit distance/inclination/velocity domain and propagate each orbit to exposure-specific times. Include observer displacement, light time and reference-frame conventions. Prune only with verified coverage and defensible necessary conditions.
- Measure matched-filter flux along each track in individual sky-frame products; avoid suppressing a cold slow source with untested subtraction or high-pass filtering. Combine bands with a forward model and include correlated confusion and upper limits.
- Use real local offset tracks, time scrambles, known moving bodies, stationary sources, and artificial source injections through the full reduction. Hold out at least one independent observing epoch; account for the search trial factor and selection of candidate tracks. A modeled ideal SNR is not a recovered-source significance.
- Promote only an independently measured source trajectory compatible with a bound orbit, after verifying instrumental, background, and known-object alternatives. Publish search coverage and actual recovery probabilities if claiming exclusions.

## 8. Conclusions and limitations

The numerical controls establish that cold colors, apparent two-epoch geometric links and fixed-position survey selection are insufficient alone. The M17SWex and GASTON-GP observations are particularly useful **conditional** near-200 AU testbeds because their real multi-epoch timing and noise metadata are accessible. Native pixel access, exact observer geometry, image transfer functions, candidate-level uncertainties and independent astrometry are missing. No existing sky region was observationally ruled out by the feasibility simulations. No new planet or independently corroborated candidate was found. All public release material should preserve that distinction.

## References and data availability

- Houck et al. (1984), [unidentified IRAS minisurvey sources](https://doi.org/10.1086/184224); Houck et al. (1985), [follow-up](https://doi.org/10.1086/184431).
- Wylezalek et al. (2013), [4C+41.17 Herschel imaging](https://doi.org/10.1093/mnras/sts264), [source Table 3](https://academic.oup.com/view-large/91772824).
- Greve et al. (2007), [4C+41.17 wide-field millimeter imaging](https://doi.org/10.1111/j.1365-2966.2007.12292.x).
- Park et al. (2024), [M17SWex submillimeter and mid-infrared variability](https://arxiv.org/abs/2407.03445), AJ 168:122.
- Zhou et al. (2026), [GASTON-GP](https://doi.org/10.1093/mnras/stag459), [preprint](https://arxiv.org/abs/2603.05351).
- Urata & Huang (2026), [JCMT neutrino counterpart pilot](https://doi.org/10.1093/pasj/psag163), [preprint](https://arxiv.org/abs/2609.07863); [trigger circular](https://gcn.nasa.gov/circulars/31451). These citations were recorded in A078 and have not been independently re-opened during package preparation.
- Valiante et al., [H-ATLAS](https://doi.org/10.1093/mnras/stw1806); [CADC JCMT archive data access](https://www.cadc.hia-iha.nrc-cnrc.gc.ca/en/doc/data/); [IRAM data archive](https://iram-institute.org/science-portal/data-archive/).

The analysis code and small factual data transcriptions are included, together with the experiment index. No raw images or exact spacecraft state vectors are distributed. The feasibility examples have been rerun; historical estimates without complete inputs remain identified as ledger-derived. Formal publication requires independent source checks and authorship/licensing decisions.
