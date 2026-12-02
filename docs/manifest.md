# Describe an acquisition

A manifest connects the detector names in the FCS files to the recorded stains, conditions, controls and replicate design. The bundled example is a complete template and can be edited in a text editor. [Download the example manifest](../fun_cytometry/demo_data/manifest.json)

| Field | What to enter |
| --- | --- |
| `schema_version` | Use `1`. |
| `experiment` | A title, the replicate type (`biological`, `technical`, or `unconfirmed`) and any notes. |
| `panel` | One row per marker with a unique short name, exact recorded channel, role (`marker`, `reporter`, or `viability`), and the record that establishes its assignment. |
| `conditions` | A unique short code, a readable label and relevant treatment factors for each condition. |
| `files` | One entry per real FCS filename, including controls and excluded tubes. Give each a unique sample ID. For a sample, specify the condition, staining status and replicate identity. For a shared control, use `role: control` and `condition: null`. |
| `control_map` | Map `unstained` and each available single-stain marker to its control filename. Describe condition-matched controls under `control_relationships`. |
| `objectives`, `unresolved` | Record the intended comparisons and outstanding assignments. |
| `analysis` | List the sample condition codes in display order. `experiment` mode requires confirmed biological replicates. Use `baseline` for descriptive work. Set `ready` to true once the experimental assignments support the requested analysis. |

Confirm the assignments before running the full analysis.

```bash
fun-cytometry inspect my-run
fun-cytometry run my-run --metadata-only
fun-cytometry run my-run
```

Use `--manifest PATH` for a manifest in a different location. Validation writes a file inventory, the resolved manifest, `samples.csv`, `controls.csv` and a validation record in the output directory. Separate CSV sample and control sheets can be passed directly with `--samples`, `--controls`, `--markers` and `--channels`. Each sample row uses the headers `file,sample,group,treatment,replicate`. Control rows use `marker,file`. [All input options](cli.md)

For an optional document-based workflow, the engine can read a DOCX, TXT or Markdown laboratory description through an explicitly configured metadata adapter. The ordinary manifest workflow does not require an adapter, a network connection or credentials. [Laboratory metadata template](metadata_template.txt)

For figure layouts that display drug doses, use explicit condition labels such as `Teniposide 2.5 µM` or `SP2509 1 µM then teniposide 2.5 µM`. Other conditions retain their supplied labels on the figure axes.
