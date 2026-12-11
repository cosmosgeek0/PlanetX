# PlanetX

## Papers

[Far-infrared candidate reconstruction and motion-aware searches (PDF)](planetx-infrared.pdf) · [LaTeX](planetx-infrared.tex). This paper reconstructs reported candidate positions, uses actual IRAS response curves to evaluate infrared selection and quantifies signal loss when moving sources are stacked at a fixed position.

[Spectral and optical source association (PDF)](planetx-observational-controls.pdf) · [LaTeX](planetx-observational-controls.tex). The controls include SPHEREx chance associations, a false DECam linkage ruled out by simultaneous detections and an occultation test with independent observing sites.

## Infrared and submillimeter searches

These studies examine how survey selection, motion between visits and stationary background sources affect searches for a distant Solar System planet. They use published observations, finite numerical checks and explicitly labeled simulations. No candidate in this release has independent observational confirmation.

- [Reassessing published far-infrared candidates](01_candidate_reconstruction.md). Reconstructs the geometry of two published candidate positions and the IRAS color selection. For the response curves and gray spectrum used here, the modeled 100-to-60 μm flux ratio crosses three at 37.15 K. This is a selection threshold in the model, not an empirical completeness limit.
- [Motion-aware searches in existing observations](02_motion_aware_search.md). Uses observed background-source centroids and survey visit times to examine false matches and quantify signal loss in simulated stationary stacks.

[Analysis program](analysis/reproduce.py) · [Input tables and provenance](data/README.md) · [Recorded numerical output](results/reproduction.json) · [Dependencies](requirements.txt)

To reproduce the selected results from a checkout, install the dependencies listed in `requirements.txt` in a Python environment and run `python analysis/reproduce.py` from the repository root.

[Download the complete infrared research package](infrared-research.zip). It contains both manuscripts, 11 input CSVs with a provenance guide, the analysis program, figures, numerical results, and the experiment index. Extract it and follow the enclosed README to repeat the selected calculations. The handoff identifies which archival observations would be needed to test the remaining interpretations.

## Survey follow-up and controls

[Source association, spectral flux and archival footprints](03_source_association_and_survey_controls.md) examines how often two unrelated detections pass a proposed matching rule. In two versions of a SPHEREx analysis, randomly shifted positions produced a passing match in 36 of 50 and 31 of 50 trials. The note also gives the measurements from four exposures in a separate case, a conditional orbital test for an optical pair, and a correction to the assumed size of historical photographic plates.

[Data and reproduction programs](follow-up-data.zip) · [Observational sources and verification status](follow-up-sources.md)

Correspondence: admin@cosmosgeek.org · b321014@iiit-bh.ac.in. Research and drafting involved ChatGPT.

## Independent observational controls

[Two observational controls for moving-source verification](04_observational_controls.md) supplies the DECam positions that expose a false three-source association. All three objects appear in the same withheld exposures, at different positions. A second example uses a known trans-Neptunian object's occultation to test predicted near misses against observations from independent sites. The model passes the four near-miss tests while retaining sizeable timing errors at held-out sites. [Tables, reproduction code and results](observational-controls.zip).
