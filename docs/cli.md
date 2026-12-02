# Complete command-line reference

The short interface provides `demo [DIRECTORY] [--no-plots]`, `inspect DIRECTORY [-o OUTPUT]`, and `run DIRECTORY [-o OUTPUT] [--manifest FILE]`. Use `fun-cytometry --version` for the installed version. The table below is generated from the standalone engine. Every listed flag is available through `fun-cytometry`; `fun-cytometry --help-all` prints the corresponding terminal help.

The defaults are parser defaults. Some choices acquire their values from the reviewed manifest, the controls, or the figure style at run time. The bundled demo sets its own viability, compensation and seed options. For a joined analysis, supply the acquisition registry with `--batch-manifest`. See the [example](example.md) for the exact demo command.

## Files, study design and commands

| Option and aliases | Default | Meaning |
| --- | --- | --- |
| `--analysis-mode` | `experiment` | Baseline: per-specimen characterization, no treatment hypothesis tests. Accepts `experiment`, `baseline`. |
| `--condition-label` | `[]` | Full condition label used in every figure and legend; repeat per condition. |
| `--condition-order` | — | Comma-separated group codes in the requested display/statistical order. |
| `-h`, `--help` | — | show this help message and exit. |
| `--input` | `.` | Directory containing FCS files (FCS bytes stay read only; a methods.txt is written here). |
| `--inspect` | `False` | Export FCS detector/stain metadata and observed signal ranges without gates. |
| `--manifest` | — | Reviewed JSON manifest with sample, control and channel assignments, verified against the FCS inventory. |
| `--matched-control-report` | `False` | Descriptive report from a reviewed metadata manifest with condition-matched antibody-minus controls; no inferential tests. |
| `--metadata` | — | DOCX or agnostic UTF-8 TXT metadata; repeat for supplemental corrections. |
| `--metadata-llm-command` | — | Provider-independent adapter: command reads JSON request on stdin and returns JSON manifest on stdout; no shell execution. |
| `--metadata-only` | `False` | Generate/validate manifest.txt and CSV assignments without gating or statistical analysis. |
| `--no-plots` | `False` | Write quantification/diagnostic tables and text only. |
| `--note` | `[]` | Run-specific provenance or interpretation, written to TXT only. May be repeated. |
| `--output`, `--out` | `results` | Analysis output directory. |
| `--previous-results` | `replace` | replace removes manifest-listed outputs; clear empties the entire output directory after protecting raw FCS/ZIP files; archive is explicit opt-in. Accepts `replace`, `clear`, `archive`. |
| `--replicates` | `unconfirmed` | Experimental unit used to interpret repeated measurements. Accepts `biological`, `technical`, `unconfirmed`. |
| `--sample-pattern` | `(?:^\|_)([A-Za-z]+)(\d+)$` | Two capture groups: treatment code, replicate number. |
| `--samples` | — | CSV: file,sample,group,treatment,replicate. |
| `--self-test` | `False` | Run embedded mathematical and channel-resolution checks. |
| `--title` | — | Experiment title; default is input-directory name. |

## Detectors, controls, compensation and gating

| Option and aliases | Default | Meaning |
| --- | --- | --- |
| `--allow-proxy-backgrounds` | `False` | Allow omitted-dye channels of matched single stains when unstained settings differ. |
| `--assess-compensation` | `False` | Optional robust-regression assessment; CSV/TXT only, never applied. |
| `--benchmark-compensation` | `False` | Compare robust-regression and gated-median candidates using controls only; diagnostic, does not override the applied matrix. |
| `--bootstrap-repeats` | `100` | Number of control resamples for compensation diagnostics. |
| `--channel-alias` | `[]` | Explicit detector-name alias, never inferred from dye colors. May be repeated. |
| `--channels` | — | Comma-separated detector names; -A may be omitted when unambiguous. |
| `--cofactor` | `5.0` | Cofactor used for the inverse hyperbolic sine fluorescence transformation. |
| `--compensate` | `none` | Apply supported control-derived residual coefficients or a recorded spillover matrix before gating. Accepts `none`, `best-effort`, `metadata`. |
| `--compensation-background-role` | `unstained` | Control-manifest role for the matched compensation-negative tube; marker positivity still uses unstained. Useful when shared single stains and cell-specific unstained tubes differ. |
| `--compensation-matrix` | — | CSV spillover matrix, source rows/detector columns, measured Y = X @ S; explicitly applied. |
| `--compensation-state` | `unknown` | Recorded status of compensation before this analysis. Accepts `unknown`, `raw`, `attempted`, `applied`. |
| `--control` | `[]` | Single-stain control assignment MARKER=FILE. Repeat for each marker. |
| `--controls` | — | CSV: marker,file (use unstained for the negative tube). |
| `--export-masks` | `False` | Also save event masks in NPZ files. |
| `--gate-linear` | `[]` | Manual positivity cutoff in analysis fluorescence units. May be repeated. |
| `--gate-raw` | `[]` | Override a marker threshold in recorded FCS units using MARKER=VALUE. Repeat for additional markers. |
| `--markers` | — | Comma-separated marker names, in the same order as --channels. |
| `--max-neg-pos` | `0.05` | Maximum background-positive percentage. |
| `--singlet-tolerance` | `0.2` | Fractional tolerance around the median FSC-H/FSC-A ratio for singlet gating. |
| `--unstained` | — | Unstained FCS file, relative to --input or absolute. |
| `--viability-control` | — | Single-stain viability FCS file. |
| `--viability-fallback` | `error` | If the viability control lacks two modes, retain dye positivity without calling cells live/dead. Accepts `error`, `stain-only`. |
| `--viability-gate-linear` | — | Manual viability cutoff in analysis fluorescence units. |
| `--viability-gate-raw` | — | Reviewed common live/dead cutoff in recorded FCS units. |
| `--viability-marker`, `--viavility-marker` | `auto` | Marker used for live/dead; auto recognizes a unique Zombie dye; none disables viability. |

## Acquisitions and normalization

| Option and aliases | Default | Meaning |
| --- | --- | --- |
| `--batch-jobs` | `1` | Concurrent independent acquisition jobs in separate or --join mode. |
| `--batch-manifest` | — | CSV: batch,input,samples,controls,optional compensation_matrix. Run each acquisition separately and combine matching conditions using stratified contrasts; paths are relative to the launch directory. |
| `--batch-normalization` | `none` | Optional CytoNormPy correction of joined fluorescence using reference samples only; native population membership remains fixed. Accepts `none`, `cytonorm`. |
| `--batch-normalization-markers` | — | Comma-separated biological markers; default markers passing the staining screen in every acquisition; excludes viability and scatter. |
| `--batch-normalization-reference` | `DMSO` | Biological reference group present in every acquisition; never train on drug arms. |
| `--batch-normalization-target` | — | Target acquisition name; default latest date (independent of --show). |
| `--batch-report-mode` | `combined` | With --batch-manifest: separate produces independent date reports; combined adds acquisition-stratified integration. Accepts `combined`, `separate`. |
| `--cytonorm-min-improvement` | `0.2` | Minimum fractional reduction in median held-out EMD for applying each channel (default 0.20); at least 75% of folds must improve. |
| `--cytonorm-python` | — | Python with cytonormpy 1.0.2 installed; default local .venv-cytonorm/bin/python or current interpreter. |
| `--cytonorm-reference-events` | `10000` | Maximum reference singlets per biological sample; equal numbers per sample. |
| `--join` | — | Join acquisition directories using their manifest registry; write individual reports to each input/results and retain only shared treatment groups in the joined output. |
| `--join-normalization` | `dmso-relative` | Normalize each sample median to the geometric mean of same-acquisition DMSO medians; test within-acquisition log contrasts with equal acquisition weights. Accepts `dmso-relative`. |
| `--show` | — | Acquisition used for joined t-SNE/Density maps; statistics still include all joined acquisitions. |
| `--show-latest-exp`, `--show-latest-exp-` | `False` | Use the latest joined acquisition for t-SNE/Density maps (default when --show is omitted). |

## Statistics and selection of results

| Option and aliases | Default | Meaning |
| --- | --- | --- |
| `--IQR`, `--iqr` | — | Single-pass endpoint-only exclusion outside Q1-k*IQR and Q3+k*IQR, e.g. --IQR 1.5; within acquisition/condition, minimum four biological replicates; all-data sensitivity retained. |
| `--comparison-scope` | `vehicle-and-teniposide` | Show vehicle comparisons and, by default, teniposide-alone versus every matching combination using the existing complete pairwise tests. Accepts `vehicle`, `vehicle-and-teniposide`. |
| `--filter-policy` | `complete-group` | Discard an endpoint/group if any replicate fails either cutoff; preserve all audit rows. Accepts `complete-group`. |
| `--interaction` | `[]` | Four-arm drug interaction, repeat for each dose; includes exploratory Bliss when a defensible viability gate is available. |
| `--marker-positive-policy` | `any-complete-condition` | Retain a marker when all replicates in at least one condition meet the staining threshold. Accepts `any-complete-condition`. |
| `--min-effect-pp` | `5.0` | Minimum absolute percentage-point effect for stars/highlights/significant export, in addition to the selected p or BH q &lt;0.05. |
| `--min-marker-positive-percent` | `1.0` | Minimum positivity in every replicate of at least one complete condition for significant paper selection; full reports retain low-staining findings. |
| `--min-mfi-effect-percent` | `5.0` | Minimum relative MFI change (%) for stars/highlights/significant export; group means are back-transformed from the asinh test scale. |
| `--min-percent-total` | `0.5` | Minimum qualifying events as a percentage of ALL gated singlets; both count and percentage cutoffs must pass. |
| `--min-positive`, `--min-stained-cells` | `100` | Minimum stained events or defined-population members per biological replicate. |
| `--min-replicates` | `3` | Minimum independent replicates per condition for inferential comparisons. |
| `--outlier-min-n` | `4` | Minimum biological replicates for IQR/SD screening; must be at least four. |
| `--outlier-sd` | `3.0` | Review values outside mean ± this many sample standard deviations, within acquisition and condition; no automatic removal (default 3). |
| `--outlier-sensitivity` | `False` | Screen endpoint families within conditions using sample SD; run omission sensitivity only for flagged biological samples; primary results are unchanged. |
| `--p-value-mode` | `raw` | Probability basis for all pairwise and additive/Bliss interaction results: raw is unadjusted p (--use-p), bh is within-family BH q (--use-q). Controls displays, classifications, stars and significant exports; both probabilities remain in tables. Accepts `raw`, `bh`. |
| `--permutations` | `19999` | Maximum random permutations for the permutation test. |
| `--report-scope` | `full` | Full restores all complete endpoint figures and descriptive marker overlays; positive-only limits report figures to the paper positivity screen. Accepts `full`, `positive-only`. |
| `--require-complete-conditions` | `False` | Omit an entire endpoint unless every condition passes all cutoffs and, for experiments, every pairwise comparison is testable. |
| `--significant-export` | `eligible` | Copy eligible significant figures with subpanels, or omit biological significant exports; compensation QC is retained when controls exist. Accepts `eligible`, `none`. |
| `--test-recorded-counts` | `False` | Opt in to acquired-count tests only when acquisition comparability is established; counts are descriptive by default. |
| `--use-p` | `raw` | Use unadjusted p-values for all pairwise and additive/Bliss interaction displays, classifications, stars and significant exports. Alias for --p-value-mode raw; the default. Both p and BH q remain in CSV. |
| `--use-q` | `raw` | Use within-family BH-adjusted q-values for all pairwise and additive/Bliss interaction displays, classifications, stars and significant exports. Alias for --p-value-mode bh. Both p and BH q remain in CSV. |

## Intensity strata, populations and embeddings

| Option and aliases | Default | Meaning |
| --- | --- | --- |
| `--clusters` | `0` | Exploratory marker-space k-means clusters (requires --tsne); zero disables. |
| `--intensity-gate` | `[]` | Fixed linear intensity boundaries, both above the positivity cutoff. May be repeated. |
| `--intensity-reference` | `auto` | Group code for shared positive-intensity tertiles; auto uses DMSO, or balanced specimens in baseline mode. |
| `--merge-identical-phenotypes` | `False` | Pool numerical clusters with the same marker-intensity phenotype before full-event quantification and statistics. |
| `--reuse-tsne` | — | Previous results directory; reuse coordinates only if events, features and parameters match. |
| `--seed` | `20261113` | Random seed for sampling, permutation and embedding. |
| `--subpopulations` | `False` | All marker Boolean combinations and fixed negative/dim/mid/high strata. |
| `--tsne` | `False` | One joint marker-only embedding per experiment; viability overlaid separately. |
| `--tsne-events-per-sample` | `1000` | Maximum events contributed by each biological sample to the embedding. |
| `--tsne-iterations` | `1000` | Maximum number of t-SNE optimization iterations. |
| `--tsne-max-events` | `24000` | Maximum number of events in the joint t-SNE embedding. |
| `--tsne-parent` | `auto` | auto uses Live when a gate is available, otherwise Total. Accepts `auto`, `Total`, `Live`, `Dead`. |
| `--tsne-perplexity` | `30.0` | Requested t-SNE perplexity. It is reduced for small event sets. |

## Figures, layout and exports

| Option and aliases | Default | Meaning |
| --- | --- | --- |
| `--asterisk-scale` | `2.0` | Multiplier for significance asterisks; NS and other labels keep their size (default 2). |
| `--bar-gap-ratio` | `0.55` | Gap between adjacent Figure-2 bars divided by bar width; compact axes preserve physical bar width (default 0.55, approximating the reference). |
| `--bar-replicates` | `show` | Show or hide retained biological-replicate dots on Figure-2 bars; original measurements remain in CSV and IQR exclusions use crosses. Accepts `show`, `hide`. |
| `--bar-width` | `0.4` | Width of bars in condition-index units (default .40). |
| `--barplots-per-row` | `4` | Maximum quantitative panels per footer row. |
| `--composition-markers` | — | Comma-separated biological markers shown in Figure 1A signal compositions; all markers remain in source tables and diagnostic figures. |
| `--density-gamma` | `0.7` | Power normalization exponent for Turbo density colors; scales are shared across conditions. |
| `--density-panels-per-page` | `12` | Maximum number of density panels per page. |
| `--density-point-size` | `8.0` | Density-map event marker area in points squared. |
| `--density-population` | `context` | Density B shows surrounding parent cells with the target outlined (default); target shows only selected cells. Accepts `target`, `context`. |
| `--density-upper-quantile` | `0.995` | Pooled density quantile used as the shared upper color endpoint. |
| `--dpi` | `160` | Resolution in dots per inch for raster figure output. |
| `--export-subpanels` | `False` | Export every panel and color key as PDF/PNG/CSV under plots/FIGURE_NAME, with a legend and panel index. |
| `--expression-colorbar-height` | `0.1` | Approximate expression color-bar thickness in inches. |
| `--expression-colorbar-width` | `0.42` | Fraction of figure width reserved for the centered expression color bar. |
| `--expression-point-size` | `8.0` | Marker-expression event marker area in points squared. |
| `--figure-height-scale` | `1.0` | Multiply the automatic figure height by this positive factor. |
| `--figure-jobs` | `1` | Concurrent isolated figure exports (1–32); changes rendering speed only. |
| `--figure-linewidth` | `2.0` | Width of figure lines in points. |
| `--figure-statistics` | `inline` | Keep numeric p/q panels inline or export exact statistics to each figure CSV. Accepts `inline`, `csv`. |
| `--figure-style` | `classic` | figure2: t-SNE A and Density B at left, 3D C vertically at right, compact quantitative panels underneath; frontiers: compact strips and fluorescence diagnostics. Neither changes inference. Accepts `classic`, `frontiers`, `figure2`. |
| `--final-panel` | `density-surfaces` | Final panels: measured-cell 3D density surfaces (default), or legacy profiles. Accepts `density-surfaces`, `stacked-histogram`, `scatter-marginals`. |
| `--fsc-size-plot` | `hide` | Optional descriptive per-sample median FSC-A summary; hidden by default in favor of population abundance. Accepts `show`, `hide`. |
| `--histogram-bins` | `100` | Shared full-source bins for the stacked fluorescence histograms (default 100). |
| `--histogram-smoothing` | `0.5` | Gaussian smoothing in histogram-bin units, applied to equal-sample mean frequencies (0 disables). |
| `--map-panel-height` | `2.6` | Height allocation in inches for each row of t-SNE/flow panels, before the overall height factor. |
| `--marginal-column-fraction`, `--right-column-fraction` | `0.38` | Fraction of figure width allocated to the right-column quantitative profiles (0.30 to 0.45); this flag preserves bar widths. |
| `--marginal-dotplot` | `overlay` | Overlay all displayed conditions or show only vehicle in the real-cell dot plot with source marginal distributions. Accepts `overlay`, `reference`. |
| `--marginal-max-points` | `300` | Maximum displayed target events per condition in the marginal dot plot; full source cells determine its histograms. |
| `--marginal-view-quantile`, `--histogram-view-quantile` | `0.995` | Upper within-sample quantile for a shared final-profile viewport; lower is 1-q, with 4% padding and a near-zero lower-limit anchor. Use 1 for the full range. This only crops the view; full cells, histograms and statistics are retained and tail counts are exported. |
| `--max-figure-width` | `7.2` | Maximum report figure width in inches. |
| `--max-points` | `10000` | Maximum sampled events in a density plot panel. |
| `--morphology-columns` | `4` | Conditions per FSC-A/SSC-A row; larger sets wrap. |
| `--morphology-context` | `separate` | Separate FSC-A/SSC-A figure showing all existing populations in distinct colors. Accepts `separate`, `hide`. |
| `--morphology-max-points` | `2500` | Balanced total-singlet dots per FSC-A/SSC-A condition; source counts stay complete. |
| `--panel-letter-size` | `16.0` | Bold panel-letter size in points, independent of condition headings. |
| `--paper-bar-height` | `1.953125` | Compact Figure-2 bar plotting height in inches, before statistics-height-scale (default 1.953125, 56.25% taller than the original). |
| `--paper-bar-width-inches` | `0.2` | Physical width of each Figure-2 bar in inches; condition count determines compact axis width. |
| `--percent-fontsize` | `10.0` | Small bold percentages inside density plots. |
| `--population-map-height` | `1.75` | Height in inches of 2D overview and individual-population density panels. |
| `--population-outline-width` | `2.4` | Width in points of dashed population contours. |
| `--quant-panel-height` | `3.6` | Base quantitative row allocation in inches, before statistics-height-scale. |
| `--replicate-point-size` | `80.0` | Biological-replicate dot area in points squared. |
| `--response-panel` | `none` | Add Figure-4-style response panels inside each figure, using measured doses and existing replicate summaries; baseline specimens remain unordered. Accepts `dose`, `none`. |
| `--statistics-height-scale` | `1.4` | Multiply only statistical plotting-area heights after layout (default 1.4); widths, t-SNE/Density maps, color keys and Figure 1A trends stay unchanged. Use 1 for the previous height. |
| `--summary-height` | — | Optional marker-summary figure height. |
| `--surface-azimuth` | `-55.0` | Surface camera azimuth in degrees. |
| `--surface-bins` | `24` | Shared bins per surface axis (12–100). |
| `--surface-columns` | `1` | 3D facets per row (1–4); default stacks conditions vertically beside A/B. |
| `--surface-contour` | `hide` | Show or hide the curved 80% density outline on the 3D floor; threshold guides are independent. Accepts `show`, `hide`. |
| `--surface-elevation` | `28.0` | Surface camera elevation in degrees. |
| `--surface-gate-labels` | `hide` | Optional a/b/c labels on the 3D threshold lines; hidden by default. Accepts `show`, `hide`. |
| `--surface-gates` | `show` | Draw existing a/b/c marker thresholds as open guides on the 3D densities. Accepts `show`, `hide`. |
| `--surface-marker-pair` | `auto` | auto: endpoint marker × FSC-A, or two markers for a combined phenotype; override with one or two comma-separated marker names. |
| `--surface-max-points` | `0` | Maximum projected source-cell dots per condition. |
| `--surface-panel-height` | `2.3` | Surface facet plotting height in inches. |
| `--surface-population-bar` | `show` | Retain one population-abundance panel in the bottom quantitative row, preserving existing statistics. Accepts `show`, `hide`. |
| `--surface-smoothing` | `1.0` | Gaussian smoothing sigma in grid bins (0–5). |
| `--surface-titles` | `left` | Put condition titles beside each 3D view to enlarge the surface. Accepts `left`, `above`. |
| `--surface-view-quantile` | `0.995` | Per-sample Total-singlet display quantile; cropped tails remain in counts. |
| `--surface-views` | `marker` | Relevant marker projection by default; optionally show FSC-A/SSC-A morphology. Accepts `marker`, `scatter`, `both`. |
| `--tick-fontsize` | `10.0` | Axis tick label size in points. |
| `--trend-panel-height` | `1.5` | Fixed plotting-area height in inches for Figure 1A composition and MFI trend panels, with condition labels on every panel. |
