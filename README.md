# PlanetX

## Infrared and submillimeter searches

These studies examine how survey selection, motion between visits and stationary background sources affect searches for a distant Solar System planet. They use published observations, finite numerical checks and explicitly labeled simulations. No candidate in this release has independent observational confirmation.

- [Reassessing published far-infrared candidates](01_candidate_reconstruction.md). Reconstructs the geometry of two published candidate positions and the IRAS color selection. For the response curves and gray spectrum used here, the modeled 100-to-60 μm flux ratio crosses three at 37.15 K. This is a selection threshold in the model, not an empirical completeness limit.
- [Motion-aware searches in existing observations](02_motion_aware_search.md). Uses observed background-source centroids and survey visit times to examine false matches and quantify signal loss in simulated stationary stacks.

[Analysis program](analysis/reproduce.py) · [Input tables and provenance](data/README.md) · [Recorded numerical output](results/reproduction.json) · [Dependencies](requirements.txt)

To reproduce the selected results from a checkout, install the dependencies listed in `requirements.txt` in a Python environment and run `python analysis/reproduce.py` from the repository root.

[Download the complete infrared research package](infrared-research.zip). It contains both manuscripts, 11 input CSVs with a provenance guide, the analysis program, figures, numerical results, and the experiment index. Extract it and follow the enclosed README to repeat the selected calculations. The handoff identifies which archival observations would be needed to test the remaining interpretations.

Correspondence: admin@cosmosgeek.org · b321014@iiit-bh.ac.in. Research and drafting involved ChatGPT.
