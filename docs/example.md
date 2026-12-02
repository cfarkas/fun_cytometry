# The KG1a acquisition

The example contains eight KG1a cell-line samples and five controls from one acquisition at the Universidad Católica de la Santísima Concepción. The laboratory experiment is labeled 25 November 2026. The cytometer recorded the acquisition on 26 November. C1–C4 are independent vehicle-treated samples. T1–T4 are independent samples treated with 2.5 µM teniposide.

| Stain | Detector in FCS file | Use |
| --- | --- | --- |
| CD13 | PE-Cy7-A | Myeloid marker |
| CD34 | APC-Cy7-A | Immaturity marker |
| CD11b | FITC-A | Myeloid marker |
| Zombie Aqua | Pacific Blue-A | Membrane integrity |

The example includes a separate tube for each single stain and one unstained tube. The public files retain the acquired channel values for all 295,771 events. The export preserves the original FCS DATA segments, detector settings, instrument model and acquisition dates. Operator names, export accounts, instrument serial numbers and internal identifiers have been removed. Each event matrix was read back and compared with its source. [Event counts and DATA-segment SHA-256 checksums](../fun_cytometry/demo_data/event_checksums.csv) · [Export script](../tools/prepare_kg1a_example.py)

## What the example runs

The demo validates the manifest against all 13 FCS headers, uses the unstained and single-stain controls, tests residual compensation in best-effort mode, and retains viability-dye staining if the viability control cannot establish a live/dead gate. These choices are specific to these controls. The seed is 20261125. The demo uses the standard figure set and includes the complete event counts. Its settings differ from the additional intensity-stratum and acquisition-specific analyses used in the conference posters.

After `fun-cytometry demo`, this command reruns the same analysis explicitly.

```bash
fun-cytometry run fun-cytometry-demo/input -o fun-cytometry-demo/results \
  --compensate best-effort --viability-fallback stain-only --seed 20261125
```

The default report contains eight measured samples and six marker-pair quadrant figures. For a numerical check, find sample C1 and marker CD34 in `tables/marker_statistics.csv`. It has 27,449 gated singlets, of which 26,905 are CD34-positive (98.0181%). This summarizes the positivity gate. The proportion of CD34-high cells requires a separate intensity gate.

The MIT software license excludes the experimental FCS data.

## Concentration series shown on the repository front page

The front-page figure comes from the 27 November KG1a acquisition, which included vehicle, 1.75 µM and 2.5 µM teniposide. It is the original exported CD34-versus-forward-scatter panel. The percentages on the maps average all four tube-level measurements in each condition. The statistical comparison excluded one vehicle measurement under the predefined endpoint-specific interquartile-range rule. The resulting mean CD34-high fractions were 30.54%, 61.95% and 51.49%, respectively. Each exposure differed from vehicle (Benjamini–Hochberg q = 0.00699). The two exposures gave q = 0.0613. The downloadable table identifies the excluded observation. [Original figure](assets/kg1a-cd34-high.pdf) · [Replicate values](assets/kg1a-cd34-high.csv)
