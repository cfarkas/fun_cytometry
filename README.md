# fun_cytometry

<img src="docs/assets/avatar.png" width="140" alt="Three cells in a flow stream crossing a laser" />

Analyze a flow cytometry experiment from its FCS files, staining controls and sample assignments. The report includes gated cell counts, marker-positive fractions, median fluorescence intensity (MFI), two-marker quadrant plots and replicate-level comparisons. Each figure has an accompanying table of plotted values.

## A CD34 response to teniposide

In the KG1a concentration series, CD34-high cells accounted for **31.85%** of gated singlets with vehicle, **61.95%** with 1.75 µM teniposide and **51.49%** with 2.5 µM. The flow-density plots retain all four biological replicates per condition and use the same CD34 gates throughout. The higher dose produced no further increase. [Full-resolution figure](docs/assets/kg1a-cd34-high.pdf) · [Per-replicate percentages](docs/assets/kg1a-cd34-high.csv)

![KG1a CD34 versus forward scatter at vehicle, 1.75 and 2.5 µM teniposide, with more CD34-high cells at both doses](docs/assets/kg1a-cd34-high.png)

## Run the example

Use Python 3.10–3.12. Install the package from GitHub and run the included acquisition.

```bash
python -m pip install "git+https://github.com/cfarkas/fun_cytometry.git"
fun-cytometry demo
```

Open **`fun-cytometry-demo/results/index.html`** in a browser or **`fun-cytometry-demo/results/cytometry_report.pdf`** in a PDF reader. The command prints the report location. It copies the FCS files into your working directory and runs locally. To calculate the tables alone, use `fun-cytometry demo --no-plots`. To choose a working directory, use `fun-cytometry demo my-example`.

The bundled two-group example is a separate KG1a cell-line experiment with four biological replicates each of vehicle and 2.5 µM teniposide, an unstained control and four single-stain controls. The 13 FCS files contain 295,771 acquired events. The panel comprises CD13, CD34, CD11b and Zombie Aqua. [Example data, panel and processing settings](docs/example.md) · [FCS files and manifest](fun_cytometry/demo_data/)


## Analyze your own experiment

1. Put the FCS files from one acquisition in a working directory, for example `my-run/`. Inspect the recorded detector names.

   ```bash
   fun-cytometry inspect my-run
   ```

   Open `my-run/inspection/channel_inventory.csv`. The file lists each detector, recorded stain and observed signal range by tube.

2. Copy the [example manifest](fun_cytometry/demo_data/manifest.json) into `my-run/manifest.json`. Replace the example panel, conditions, sample IDs, replicate designations and control assignments with your own. List every FCS file once. Use the detector names from the inventory and the stain identities from your experiment record. [Guide to the manifest](docs/manifest.md)

3. Run the analysis and open `my-run/results/index.html`.

   ```bash
   fun-cytometry run my-run
   ```

   Use `-o PATH` to choose an output directory. The engine also writes `methods.txt` in the input directory, so use a writable working copy. On a repeat run, the default replaces files listed in the previous run’s output manifest.

## Choose the level of detail

| Task | Command |
| --- | --- |
| Brief help | `fun-cytometry --help` |
| Validate sample, control and detector assignments | `fun-cytometry run my-run --metadata-only` |
| Add CD34 intensity strata using condition C as reference | `fun-cytometry run my-run --subpopulations --intensity-reference C` |
| Export individual figure panels | `fun-cytometry run my-run --export-subpanels` |
| List every analysis option | `fun-cytometry --help-all` |
| Run the numerical self-test | `fun-cytometry --self-test` |

The complete reference gives every option, alias, choice and parser default. It covers compensation, positivity thresholds, MFI, replicate filters, t-SNE, batch analysis and figure export. [Complete flag reference](docs/cli.md)

For an existing command that uses `cytometry.py`, replace `python cytometry.py` with `fun-cytometry` and keep the arguments. The original standalone entry point is included. A reviewed manifest works offline. A metadata-processing service is optional.

## Read the results

| Output | Contents |
| --- | --- |
| `index.html`, `cytometry_report.pdf` | Figure index and printable report for a run with plots |
| `tables/marker_statistics.csv` | Per-sample counts, denominators, positive fractions and MFI |
| `tables/marker_pair_quadrants.csv` | Per-sample quadrant counts, percentages and gate values |
| `plots/`, `legends/` | Individual figures, plotted data and figure legends |
| `compensation/`, `tables/thresholds.csv` | Compensation diagnostics and the thresholds applied |
| `methods.txt`, `run_status.txt` | Recorded command, settings and completion status |

Percentages use all eligible gated events. Display subsampling changes the rendering only. Review the compensation diagnostics, controls and replicate design before interpreting comparisons. The standard demo uses a single rendering process. Optional parallel figure export (`--figure-jobs` greater than one) uses POSIX fork and Poppler’s `pdfunite`. Optional CytoNorm correction uses a separate environment with the [pinned requirements](requirements-cytonorm.txt).

## From a source checkout

```bash
git clone https://github.com/cfarkas/fun_cytometry.git
cd fun_cytometry
python -m pip install .
python -m unittest discover -s tests
```

## License

The [MIT License](LICENSE) applies to the software code. The experimental FCS files in [the example dataset](fun_cytometry/demo_data/) are excluded from the software license.
