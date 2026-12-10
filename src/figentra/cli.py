"""Command-line entry point for Figentra."""
import argparse
import csv
import importlib.util
import json
from pathlib import Path
import sys

from . import __version__, APPROVED_STYLE


def _outputs(fig, args):
    from . import save_figure
    for path in save_figure(fig, args.name, output_dir=args.output_dir,
                            formats=args.formats, close=True):
        print(path)


def _figure_options(parser, name):
    parser.add_argument("--name", default=name, help="Output filename stem")
    parser.add_argument("--output-dir", default=".")
    parser.add_argument("--formats", nargs="+", choices=["png", "pdf", "svg", "tiff"],
                        default=["png", "pdf", "svg"])


def main(argv=None):
    parser = argparse.ArgumentParser(prog="figentra", description="Scientific figures and diagrams.")
    parser.add_argument("--version", action="version", version=f"Figentra {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("doctor", help="Check Python, Matplotlib and optional chemistry dependencies")
    sub.add_parser("info", help="Show approved style specifications")
    p = sub.add_parser("gantt", help="Generate Gantt chart from CSV (label,start,duration)")
    p.add_argument("csv_file", type=Path)
    p.add_argument("--xlabel", default="Time")
    _figure_options(p, "gantt")
    p = sub.add_parser("venn", help="Generate conceptual three-circle Venn diagram")
    p.add_argument("labels", nargs=3)
    p.add_argument("--center", default="")
    _figure_options(p, "venn")
    p = sub.add_parser("workflow", help="Generate sequential research workflow")
    p.add_argument("steps", nargs="+")
    _figure_options(p, "workflow")
    p = sub.add_parser("demo", help="Generate a demonstration scientific plot")
    _figure_options(p, "demo")
    p = sub.add_parser("chemistry", help="Export an XYZ geometry schematic (explicit atoms)")
    p.add_argument("xyz", type=Path)
    p.add_argument("--charge", type=int, default=0)
    p.add_argument("--output", type=Path, default=Path("molecule.svg"))
    args = parser.parse_args(argv)
    try:
        if args.command == "doctor":
            import matplotlib
            print(f"Figentra: {__version__}\nPython: {sys.version.split()[0]}\nMatplotlib: {matplotlib.__version__}")
            for name in ("rdkit", "cairosvg", "PIL", "numpy"):
                print(f"{name}: {'available' if importlib.util.find_spec(name) else 'not installed (optional)'}")
            return 0
        if args.command == "info":
            print(json.dumps(APPROVED_STYLE, indent=2))
            return 0
        import matplotlib
        matplotlib.use("Agg")
        if args.command == "chemistry":
            from .chemistry import read_xyz, assign_bond_orders, geometry_interaction, export_chemistry
            atoms = read_xyz(args.xyz)
            bonds = assign_bond_orders(atoms, charge=args.charge)
            export_chemistry(geometry_interaction(atoms, bonds), args.output)
            print(args.output)
            return 0
        from .diagrams import gantt_chart, venn_diagram, research_workflow
        if args.command == "gantt":
            with args.csv_file.open(encoding="utf-8-sig", newline="") as handle:
                reader = csv.DictReader(handle)
                if not {"label", "start", "duration"}.issubset(reader.fieldnames or []):
                    raise ValueError("CSV must contain label,start,duration")
                tasks = [(r["label"], float(r["start"]), float(r["duration"])) for r in reader]
            from math import isfinite
            if any(not label.strip() or not isfinite(start) or not isfinite(duration)
                   for label, start, duration in tasks):
                raise ValueError("Task labels must be nonempty and times finite")
            fig, _ = gantt_chart(tasks, xlabel=args.xlabel)
        elif args.command == "venn":
            fig, _ = venn_diagram(args.labels, center=args.center)
        elif args.command == "workflow":
            fig, _ = research_workflow(args.steps)
        else:
            from . import new_figure, style_axes
            from math import exp
            x = list(range(101))
            fig, ax = new_figure()
            ax.plot(x, [exp(-v / 30) for v in x])
            style_axes(ax, xlabel="Time [s]", ylabel="Illustrative response [a.u.]")
            fig.tight_layout()
        _outputs(fig, args)
        return 0
    except (ValueError, OSError, ImportError, TypeError, KeyError) as exc:
        print(f"figentra: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
