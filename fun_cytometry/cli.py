"""A short entry point for a reviewed experiment or the included KG1a acquisition."""

import argparse
from importlib.metadata import PackageNotFoundError, version
from importlib.resources import files
from importlib.util import find_spec
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


def engine(arguments):
    script = find_spec("cytometry").origin
    return subprocess.call([sys.executable, script, *map(str, arguments)])


def arguments_parser():
    parser = argparse.ArgumentParser(
        prog="fun-cytometry",
        description="Inspect FCS detectors, analyze an experiment or run the included KG1a data.",
        epilog="All engine options also work directly, e.g. fun-cytometry --self-test. "
               "Use --help-all to display the complete interface.",
        allow_abbrev=False,
    )
    try:
        release = version("fun-cytometry")
    except PackageNotFoundError:
        from cytometry import VERSION as release
    parser.add_argument("--version", action="version", version=release)
    parser.add_argument("--help-all", action="store_true", help="show every analysis flag")
    commands = parser.add_subparsers(dest="command", metavar="{demo,inspect,run}")
    demo = commands.add_parser("demo", help="analyze the bundled KG1a acquisition")
    demo.add_argument("directory", nargs="?", type=Path, default=Path("fun-cytometry-demo"),
                      help="working directory (default: fun-cytometry-demo)")
    demo.add_argument("--no-plots", action="store_true", help="calculate tables only")
    for name, help_text in [("inspect", "list detectors and signal ranges"),
                            ("run", "analyze an FCS directory")]:
        command = commands.add_parser(name, help=help_text, description=help_text, allow_abbrev=False,
            epilog="Use fun-cytometry --help-all for advanced flags." if name == "run" else None)
        command.add_argument("directory", type=Path, help="directory containing FCS files")
        command.add_argument("-o", "--output", "--out", type=Path, help="result directory")
        if name == "run":
            command.add_argument("--manifest", type=Path, help="sample and control assignments (default: DIRECTORY/manifest.json)")
    return parser


def demo_inputs(work):
    work.mkdir(parents=True, exist_ok=True)
    destination = work / "input"
    assets = files("fun_cytometry").joinpath("demo_data")
    inputs = sorted((r for r in assets.iterdir() if r.is_file()), key=lambda r: r.name)
    if not destination.exists():
        with tempfile.TemporaryDirectory(dir=work) as temporary:
            stage = Path(temporary) / "input"
            stage.mkdir()
            for resource in inputs:
                with resource.open("rb") as src, (stage / resource.name).open("wb") as out:
                    shutil.copyfileobj(src, out)
            try:
                stage.rename(destination)
            except OSError:
                if not destination.is_dir():
                    raise
    # Re-running the demo may encounter the engine's methods.txt. Preserve user-edited data.
    for resource in inputs:
        target = destination / resource.name
        if not target.is_file() or target.read_bytes() != resource.read_bytes():
            raise ValueError(f"Example input differs at {target}. Choose a new demo directory.")
    return destination


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    parser = arguments_parser()
    if not argv:
        parser.print_help()
        return 0
    if argv[0] == "--help-all":
        return engine(["--help"])
    if argv[0].startswith("-") and argv[0] not in ("-h", "--help", "--version"):
        return engine(argv)
    args, extra = parser.parse_known_args(argv)
    if args.command != "run" and extra:
        parser.error("unrecognized arguments: " + " ".join(extra))
    if args.command == "demo":
        try:
            source = demo_inputs(args.directory)
        except (OSError, ValueError) as error:
            parser.error(str(error))
        output = args.directory / "results"
        options = ["--manifest", source / "manifest.json", "--viability-fallback", "stain-only",
                   "--compensate", "best-effort", "--seed", "20261125"]
        if args.no_plots:
            options.append("--no-plots")
    else:
        source = args.directory
        if not source.is_dir():
            parser.error(f"FCS directory does not exist: {source}")
        output = args.output or source / ("inspection" if args.command == "inspect" else "results")
        if args.command == "inspect":
            options = ["--inspect"]
        else:
            keys = {item.split("=", 1)[0] for item in extra}
            if "--input" in keys:
                parser.error("Supply the input directory as the positional argument to run.")
            manifest = args.manifest
            if manifest is None and keys.isdisjoint({"--samples", "--markers", "--metadata"}):
                manifest = source / "manifest.json"
            if manifest is not None and not manifest.is_file():
                parser.error(f"Manifest missing: {manifest}. See the example manifest or supply --samples, --controls, --markers and --channels.")
            options = (["--manifest", manifest] if manifest is not None else []) + extra
    result = engine(["--input", source.resolve(), "--output", output.resolve(), *options])
    if result == 0:
        print(f"Output: {output.resolve()}", flush=True)
        report = output / "index.html"
        if args.command != "inspect" and report.is_file():
            print(f"Report: {report.resolve().as_uri()}", flush=True)
    return result
