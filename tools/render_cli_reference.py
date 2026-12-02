"""Render the complete engine flag reference directly from the argparse definition."""
import argparse
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import cytometry


def section(name):
    if name in {"help", "inspect", "self-test", "input", "output", "previous-results", "metadata", "manifest",
                "metadata-only", "metadata-llm-command", "matched-control-report", "samples", "sample-pattern",
                "replicates", "condition-order", "condition-label", "analysis-mode", "note", "title", "no-plots"}:
        return "Files, study design and commands"
    if name.startswith(("join", "batch", "cytonorm", "show")):
        return "Acquisitions and normalization"
    if name.startswith(("compens", "assess-comp", "benchmark-comp", "viability", "gate-", "control", "channel",
                        "allow-proxy", "bootstrap", "singlet", "max-neg", "unstained")) or name in {"markers", "cofactor", "export-masks"}:
        return "Detectors, controls, compensation and gating"
    if name.startswith(("outlier", "min-", "use-", "filter", "significant", "p-value", "require-complete",
                        "marker-positive", "interaction", "test-recorded")) or name in {"IQR", "permutations", "report-scope", "comparison-scope"}:
        return "Statistics and selection of results"
    if name.startswith(("tsne", "reuse-tsne", "cluster", "intensity-", "subpop", "merge-identical")) or name == "seed":
        return "Intensity strata, populations and embeddings"
    return "Figures, layout and exports"


def literal(value):
    return "`" + str(value).replace("|", "\\|").replace("`", "'") + "`"


def render():
    parser = cytometry.create_parser()
    items = {}
    for action in parser._actions:
        name = action.option_strings[-1].lstrip("-") if action.dest == "help" else action.option_strings[0].lstrip("-")
        if name == "h":
            name = "help"
        value = parser.get_default(action.dest)
        default = "—" if value is None or value == argparse.SUPPRESS else literal(value)
        flags = ", ".join(literal(k) for k in action.option_strings)
        details = parser._get_formatter()._expand_help(action).replace("|", "\\|").replace("<", "&lt;")
        if details and details[-1] not in ".!?":
            details += "."
        if action.choices:
            details += " Accepts " + ", ".join(literal(c) for c in action.choices) + "."
        if isinstance(action, argparse._AppendAction) and "repeat" not in details.lower():
            details += " May be repeated."
        items.setdefault(section(name), []).append((name, f"| {flags} | {default} | {details} |"))
    lines = ["# Complete command-line reference", "",
             "The short interface provides `demo [DIRECTORY] [--no-plots]`, `inspect DIRECTORY [-o OUTPUT]`, "
             "and `run DIRECTORY [-o OUTPUT] [--manifest FILE]`. Use `fun-cytometry --version` for the installed version. "
             "The table below is generated from the standalone engine. Every listed flag is available through "
             "`fun-cytometry`; `fun-cytometry --help-all` prints the corresponding terminal help.", "",
             "The defaults are parser defaults. Some choices acquire their values from the reviewed manifest, the controls, "
             "or the figure style at run time. The bundled demo sets its own viability, compensation and seed options. "
             "For a joined analysis, supply the acquisition registry with `--batch-manifest`. "
             "See the [example](example.md) for the exact demo command.", ""]
    for title, rows in items.items():
        lines.extend(["## " + title, "", "| Option and aliases | Default | Meaning |", "| --- | --- | --- |"])
        lines.extend(row for _, row in sorted(rows))
        lines.append("")
    return "\n".join(lines)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--check", action="store_true", help="fail if docs/cli.md is out of date")
    args = cli.parse_args()
    target = ROOT / "docs/cli.md"
    rendered = render()
    if args.check:
        if target.read_text(encoding="utf-8") != rendered:
            cli.exit(1, "Regenerate docs/cli.md with python tools/render_cli_reference.py\n")
    else:
        target.write_text(rendered, encoding="utf-8")
