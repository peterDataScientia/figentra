# Figentra

**Scientific figures. Consistently refined.**

Figentra is a lightweight Matplotlib styling package that reproduces the approved scientific figure settings from the `SNT100_MASTER_STYLE_1_TO_11.ipynb` research notebook.

**Figentra only changes presentation**. It does not modify data, fit models, smooth curves, normalize measurements or fabricate experimental results.

## Installation

Install the stable release from PyPI:

```bash
python -m pip install --upgrade figentra
```

Or install the development version directly from GitHub:

```bash
pip install git+https://github.com/peterDataScientia/figentra.git
```

For local development:

```bash
git clone https://github.com/peterDataScientia/figentra.git
cd figentra
pip install -e ".[dev]"
pytest -q
```

The package is publicly available on PyPI.

## Usage

```python
import numpy as np
from figentra import new_figure, style_axes, legend_bold, save_figure

x = np.linspace(0, 120, 200)
y = np.exp(-x / 40)  # illustration, not experimental data

fig, ax = new_figure()
ax.plot(x, y, lw=2, label="Example")
style_axes(ax, xlabel="Time [s]", ylabel="Response [a.u.]")
legend_bold(ax)
fig.subplots_adjust(left=.22, right=.92, bottom=.15, top=.81)
save_figure(fig, "Figure_01", output_dir="figures", close=True)
```

To style an existing Matplotlib figure:

```python
from figentra import apply_style, style_axes
apply_style()
# draw with Matplotlib
style_axes(ax)
```

For temporary style changes without altering global configuration, use `with style_context():`.

## Approved visual standards

| Setting | Value |
|---|---|
| Canvas | 130 × 100 mm |
| Font | DejaVu Sans |
| Base font | 12 pt |
| Axis labels | 15 pt, bold; recognized unit labels use square brackets |
| Tick labels | 12 pt, bold |
| Legend | 11 pt, bold, no frame |
| Axes | Left/bottom 2 pt; top/right hidden |
| Major ticks | 2 pt wide, 6 pt long, outward |
| Minor ticks and grid | Disabled |
| Background | White |
| Export formats | PNG, PDF and SVG |
| Raster export | 600 dpi |
| Vector font settings | PDF fonttype 42; SVG fonttype none |

Approved figure-specific colors, data scales, legend positioning and `subplots_adjust` are deliberately controlled by each plot rather than forced globally.

## v0.1.1: approved unit brackets

`style_axes(ax, xlabel="Concentration (uM)", ylabel="Response (%)")` now renders **Concentration [µM]** and **Response [%]**. It also normalizes existing axis labels when called without explicit labels. Unrecognized parentheses (such as a sample descriptor) are preserved.

## Python API

- `apply_style()`: enable approved global Matplotlib styling
- `style_context()`: temporary styling context
- `new_figure(size_mm=None)`: create a 130 × 100 mm figure and axes
- `style_axes(ax, xlabel=None, ylabel=None)`: standardize labels, ticks, spines
- `legend_bold(ax, **kwargs)`: frame-free bold legend
- `save_figure(fig, stem, output_dir=".", formats=None, dpi=None, close=False)`: export all formats

## Release and PyPI

GitHub Actions tests Python 3.9, 3.11 and 3.13 on push/PR. A separate release workflow builds and publishes using PyPI Trusted Publishing. The GitHub Release workflow publishes new versions through the configured PyPI Trusted Publisher. A release tag alone does not activate publication until the workflow succeeds.

## License

MIT — see [LICENSE](LICENSE).


## Scientific diagrams (0.2.0)

All diagram functions return a Matplotlib `(fig, ax)` pair. Use explicit line breaks for long labels. The three-circle diagram is conceptual, not area-proportional.

```python
from figentra.diagrams import venn_diagram, gantt_chart
from figentra import save_figure

fig, ax = venn_diagram(
    ["HOST\nImmunity", "PATHOGEN\nBacteria", "ENVIRONMENT\nWater quality"],
    center="DISEASE", size_mm=(180, 160)
)
save_figure(fig, "disease_triangle", formats=("svg", "pdf", "png", "tiff"))

fig, ax = gantt_chart([
    ("Literature review", 0, 2),
    ("Data collection", 1, 3),
    ("Analysis", 3, 2),
    ("Writing", 4, 2),
], xlabel="Month")
save_figure(fig, "schedule")
```

Other functions: `research_workflow(steps)`, `problem_tree(problem, causes, consequences)`, `network_diagram(nodes, edges)`, `conceptual_framework(nodes, edges)`, `biological_pathway(steps)`, and `mechanism_diagram(steps)`. The last two are linear conceptual sequences, not biochemical structure renderers. Gantt tasks use numeric start and duration in the same units. TIFF is optional; the original default formats are unchanged.


## Native SVG chemistry (development)

Install optional chemistry dependencies: `pip install -e ".[chemistry,dev]"`.
CairoSVG requires a working system Cairo installation. SVG-only primitives do not require RDKit.

```python
from figentra.chemistry import read_xyz, assign_bond_orders, geometry_interaction, export_chemistry
atoms = read_xyz("optimized.xyz")
bonds = assign_bond_orders(atoms, charge=0)
svg = geometry_interaction(atoms, bonds)
export_chemistry(svg, "molecule.svg")
```

For aligned receptor PDB and ligand SDF:

```python
from figentra.chemistry import screen_protein_ligand, protein_ligand_map, write_contact_csv, export_chemistry
contacts = screen_protein_ligand("protein.pdb", "ligand.sdf")
write_contact_csv(contacts, "contacts.csv")
svg = protein_ligand_map("ligand.sdf", contacts, height=1000)
export_chemistry(svg, "contacts.svg")
```

The chemistry engine also provides SMILES/SDF feature perception, explicit reaction schemes, electron arrows, and geometric contact screening. Distances come from supplied Cartesian coordinates; 2D diagrams are schematic. XYZ bond orders require complete explicit-hydrogen geometry and correct total charge. Protein templates assume conventional protonation; polar proximity and water bridges are candidates, not confirmed hydrogen bonds. No automatic docking, pH prediction, energetic inference or periodic boundary handling. Dense diagrams may contain connector crossings. Chemistry functionality is under validation, and is not represented as an independently benchmarked stable release.

Run full tests with `python -m pytest -q` after installing chemistry and development extras.

## Command-line interface (0.2.1)

Install with `python -m pip install --upgrade figentra`. Use either
`figentra` or `python -m figentra` (the latter also works if the scripts
directory is not on PATH).

```bash
figentra --version
figentra --help
figentra doctor
figentra info
figentra demo --output-dir figures
figentra venn Host Pathogen Environment --center Disease
figentra workflow "Data collection" "Model training" "Validation"
figentra gantt schedule.csv --xlabel Month --output-dir figures
figentra chemistry optimized.xyz --charge 0 --output molecule.svg
```

Gantt CSV example (numeric start and duration in the same units):

```csv
label,start,duration
Literature review,0,8
Data collection,1,3
Validation,4,2
```

Diagram commands accept `--name`, `--output-dir` and `--formats png pdf svg tiff`.
Chemistry requires the optional chemistry extras (`pip install "figentra[chemistry]"`);
XYZ bond-order inference requires explicit hydrogens and the correct total charge.
The demo is illustrative, not experimental data.
