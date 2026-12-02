"""Prepare the public KG1a example from a lab acquisition and verify its event matrices."""
import argparse
import csv
import hashlib
import json
import re
from pathlib import Path

from fcsparser import parse
import numpy as np


def export_fcs(source, target):
    meta, measured = parse(str(source), reformat_meta=False)
    raw = source.read_bytes()
    payload = raw[int(raw[26:34]):int(raw[34:42]) + 1]
    bits = sum(int(meta[f"$P{i}B"]) for i in range(1, int(meta["$PAR"]) + 1))
    assert bits * int(meta["$TOT"]) == 8 * len(payload)
    # Keep acquisition and detector settings while dropping account names, paths and serial numbers.
    keep = {"$TOT", "$PAR", "$MODE", "$BYTEORD", "$DATATYPE", "$CYT", "$DATE", "$BTIM",
            "$ETIM", "$TIMESTEP", "$SPILLOVER", "SPILL", "SPILLOVER", "$COMP",
            "FSC ASF", "AUTOBS", "TIMETICKS", "WINDOW EXTENSION"}
    fields = {k: str(v).strip() for k, v in meta.items()
              if k in keep or re.fullmatch(r"\$P\d+[A-Z]+|P\d+(BS|MS)|LASER\d+(NAME|DELAY|ASF)", k)}
    fields.update({"$FIL": target.name, "$NEXTDATA": "0", "$BEGINSTEXT": "0", "$ENDSTEXT": "0",
                   "$BEGINANALYSIS": "0", "$ENDANALYSIS": "0", "$BEGINDATA": "0000000000",
                   "$ENDDATA": "0000000000"})

    def text_segment():
        values = (part.replace("|", "||") for pair in fields.items() for part in pair)
        return ("|" + "|".join(values) + "|").encode("ascii")

    text_offset = 256
    data_offset = text_offset + len(text_segment())
    data_end = data_offset + len(payload) - 1
    fields.update({"$BEGINDATA": f"{data_offset:010d}", "$ENDDATA": f"{data_end:010d}"})
    header = b"FCS3.0    " + "".join(f"{v:8d}" for v in
            [text_offset, data_offset - 1, data_offset, data_end, 0, 0]).encode("ascii")
    target.write_bytes(header.ljust(text_offset, b" ") + text_segment() + payload)
    public_meta, public = parse(str(target), reformat_meta=False)
    assert list(public.columns) == list(measured.columns)
    np.testing.assert_array_equal(public.values, measured.values)
    assert "$OP" not in public_meta and target.read_bytes()[data_offset:] == payload
    return {"file": target.name, "events": len(public), "data_sha256": hashlib.sha256(payload).hexdigest()}


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("acquisition", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    dest, src = args.destination, args.acquisition
    if src.resolve() == dest.resolve():
        parser.error("Choose a separate export directory.")
    dest.mkdir(parents=True, exist_ok=True)
    samples, controls = rows(src / "samples.csv"), rows(src / "controls.csv")
    assert len(samples) == 8 and len(controls) == 5
    records, checks = [], []
    for row in samples:
        records.append(dict(file=row["file"], sample=row["sample"], condition=row["group"],
                            role="sample", replicate=row["replicate"], staining="stained",
                            factors={"teniposide_uM": float(row["teniposide_uM"])},
                            evidence="Acquisition sample sheet, four biological replicates per condition."))
    for row in controls:
        stain = row["marker"]
        records.append(dict(file=row["file"], sample="control_" + stain, condition=None, role="control",
                            replicate=None, staining="unstained" if stain == "unstained" else "single_stain",
                            factors={}, evidence="Acquisition control sheet: " + stain))
    for record in records:
        filename = record["file"]
        assert Path(filename).name == filename and filename.startswith("KG1a_2026-11-25_")
        checks.append(export_fcs(src / filename, dest / filename))
    panel = [("CD13", "PE-Cy7-A"), ("CD34", "APC-Cy7-A"), ("CD11b", "FITC-A"),
             ("Zombie_Aqua", "Pacific Blue-A")]
    manifest = dict(schema_version=1, experiment={
        "title": "KG1a | vehicle and 2.5 µM teniposide", "replicate_type": "biological",
        "notes": ["Experiment label: 25 November 2026. FCS acquisition date: 26 November 2026."]},
        panel=[dict(marker=m, channel=c, role="viability" if m == "Zombie_Aqua" else "marker",
                    evidence="Named single-stain control and recorded FCS detector.") for m, c in panel],
        conditions=[dict(code="C", label="DMSO", factors={"teniposide_uM": 0}),
                    dict(code="T", label="Teniposide 2.5 µM", factors={"teniposide_uM": 2.5})],
        files=records, control_map={r["marker"]: r["file"] for r in controls}, control_relationships=[],
        objectives=["Compare CD34 staining between vehicle and teniposide."], unresolved=[],
        analysis=dict(ready=True, mode="experiment", condition_order=["C", "T"],
            reason="The sample sheet specifies independent biological replicates and shared controls."))
    (dest / "manifest.json").write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    with (dest / "event_checksums.csv").open("w", newline="", encoding="utf-8") as handle:
        table = csv.DictWriter(handle, fieldnames=checks[0].keys(), lineterminator="\n")
        table.writeheader()
        table.writerows(checks)
    print(f"Verified {len(checks)} FCS files and {sum(c['events'] for c in checks):,} measured events.")


if __name__ == "__main__":
    main()
