#!/usr/bin/env python3

# Plot the spectra from csv files.

import argparse
import csv
import numpy as np
import os
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
#from matplotlib.offsetbox import OffsetImage
#from matplotlib.offsetbox import AnnotationBbox
#from matplotlib.transforms import Bbox
#from matplotlib.transforms import TransformedBbox
import textwrap
from scipy.signal import find_peaks
from spectrum_utils import parse_keywords
from spectrum_utils import keyword_match
from spectrum_utils import get_display_name
from spectrum_utils import reformat
import sys

def parse_bool(value):
    if value.lower() == "true":
        return True
    if value.lower() == "false":
        return False
    raise argparse.ArgumentTypeError("Expected true or false")

parser = argparse.ArgumentParser(
  description=(
    "Plot experimental and calculated absorption and emission spectra "
    "from one or more CSV files. Spectra are selected by matching "
    "keywords extracted from CSV column names and input filenames. "
    "Intensities are normalized collectively within each combination "
    "of source and spectrum type over the specified wavelength range."
  ),
  epilog=(
    "All spectrum selection filters accept comma-separated keywords. "
    "Multiple keywords within a filter are combined using OR; "
    "different filters are combined using AND. "
    "Prefix a keyword with '!' to exclude it. "
    "An unspecified filter accepts all values. "
    "Example: --molecule daota,atota --solvent h2o "
  ),
  formatter_class=argparse.ArgumentDefaultsHelpFormatter
)
parser.add_argument("--outfile", required=True, help="Output PNG file")
parser.add_argument("--infile", nargs="+", required=True, help="Input CSV file(s)s")
parser.add_argument("--images", nargs="+", default=[], help="Molecular PNG image(s)")
parser.add_argument("--min_wavelen", type=int, default=285)
parser.add_argument("--max_wavelen", type=int, default=600)
parser.add_argument('--normalize',
                    type=parse_bool, default=True,
                    help='Normalize spectra by source and spectrum type')
parser.add_argument(
  "--molecule", default="", help=(
    "If specified, selects spectra belonging to the specified molecules. "
    "Accepts comma-separated molecule identifiers, such as "
    "daota, atota, nbi-327, nbi-526, or atp. "
    "The molecule identifier must be present in the CSV column name. "
    "Example: --molecule daota,nbi-327.")
)
parser.add_argument(
  "--method", default="", help=(
    "If specified, select spectra calculated using the specified electronic "
    "structure methods or density functionals. "
    "Examples include b3lyp, cam-b3lyp, pbe0, hf, and xtb. "
    "Example: --method b3lyp,pbe0."
  )
)
parser.add_argument(
  "--basis", default="", help=(
    "If specified, select spectra calculated using the given basis sets. "
    "Accepts comma-separated basis set identifiers recognized by "
    "spectrum_utils.py, such as def2-tzvpd and 631pgs (6-31+G*). "
    "Example: --basis def2-tzvpd,631pgs. "
    "If omitted or empty, no basis set filtering is performed."
  )
)
parser.add_argument(
  "--solvent", default="", help=(
    "If specified, select spectra obtained in the given solvents "
    "or in vacuum. Accepts comma-separated solvent identifiers, "
    "such as h2o, ch3cn, mecn, dcm, etoh, toluene, and vacuum. "
    "The keyword 'water' in column names is normalized to 'h2o'. "
    "Example: --solvent h2o,ch3cn. "
    "If omitted or empty, no solvent filtering is performed."
  )
)
parser.add_argument(
  "--sample", default="", help=(
    "If specified, select spectra with the given sample identifiers. "
    "Accepts comma-separated identifiers recognized by "
    "spectrum_utils.py, such as s-1, s-2, s-10, and atp-1. "
    "Sample identifiers are extracted from CSV column names "
    "and do not refer to column positions. "
    "Example: --sample s-1,s-2,s-3,s-4. "
    "If omitted or empty, no sample filtering is performed."
  )
)
parser.add_argument(
  "--source", default="", help=(
    "If specified, select spectra from the given sources: "
    "experimental, calculated, or both. "
    "The source identifier is extracted from the input filename "
    "rather than the CSV column name. Experimental and calculated "
    "spectra are normalized independently. "
    "Example: --source experimental. "
    "If omitted or empty, no source filtering is performed."
  )
)
parser.add_argument(
  "--spectrum_type", default="", help=(
    "If specified, select spectra of the given types: "
    "absorption, emission, or both. "
    "The spectrum type is extracted from the input filename "
    "rather than the CSV column name. Absorption and emission "
    "spectra are normalized independently. "
    "Example: --spectrum_type absorption,emission. "
    "If omitted or empty, no spectrum type filtering is performed."
  )
)
parser.add_argument(
  "--title", default="", help=(
    "If specified, display the given title above the spectral plot. "
    "Enclose titles containing spaces in quotation marks. "
    "Selected chemical formulas are automatically formatted "
    "with subscripts. If omitted or empty, no title is displayed."
  )
)
parser.add_argument(
  "--legend", default="solvent", help=(
    "If specified, construct each spectrum's legend label using "
    "the given comma-separated fields. Supported fields are "
    "molecule, method, basis, solvent, sample, source, and "
    "spectrum_type. Fields are displayed in the specified order, "
    "separated by ' / '. Fields with empty values are omitted. "
    "Example: --legend molecule,method,basis,solvent. "
    "If omitted, the solvent is used as the legend label."
  )
)
parser.add_argument(
  "--show_wavelength_table", type=parse_bool, default=True,
  help=(
    "If specified, control whether a table of detected spectral "
    "peaks is displayed alongside the plot. Accepts true or false. "
    "Peaks are detected using a minimum normalized prominence "
    "of 0.05 and ordered by decreasing wavelength. Spectra with "
    "at least two detected peaks are included in the table, "
    "which reports their wavelengths, energies, wavelength "
    "differences, and energy differences. Disabling the table "
    "does not disable peak detection or terminal peak reporting. "
    "If omitted, the table is enabled."
  )
)
parser.add_argument(
  "--caption", default="", help=(
    "If specified, display a caption below the plot."
  )
)
def parse_figsize(value):
    try:
        w, h = map(float, value.split(','))
        if not (w > 0 and h > 0):
            raise ValueError
        return w, h
    except ValueError:
        raise argparse.ArgumentTypeError(
            "Expected two positive numbers separated by a comma"
        )

parser.add_argument(
    '--figsize',
    type=parse_figsize,
    default=(6, 4),
    help='Figure width and height in inches, separated by a comma.'
)
args = parser.parse_args()

fields = ["molecule", "method", "basis", "solvent", "sample", "source", "spectrum_type"]
filters = {}

for field in fields:
  values = getattr(args, field).split(',')
  values = [v.strip() for v in values if v.strip()]
  if values:
    filters[field] = values

legend_fields = args.legend.split(",")

if any(field not in fields for field in legend_fields):
    parser.error("--legend must contain molecule, method, basis, or solvent")

spectra = []

for infile in args.infile:
    print('Reading', infile)

    with open(infile, newline="") as f:
        reader = csv.DictReader(f)

        if not reader.fieldnames or reader.fieldnames[0] != "wavelength":
            parser.error(f"{infile}: first column must be 'wavelength'")

        rows = list(reader)

    wl = np.array([float(row["wavelength"]) for row in rows])

    # Take the source and spectrum_type only from the filename
    source = parse_keywords(infile)['source']
    spectrum_type = parse_keywords(infile)['spectrum_type']

    for column in reader.fieldnames[1:]:
        values = parse_keywords(column)
        values['source'] = source
        values['spectrum_type'] = spectrum_type

        if not keyword_match(values, filters):
            continue

        intensity = np.array([float(row[column]) if row[column] else np.nan for row in rows])
        label = " / ".join(get_display_name(values[field]) for field in legend_fields if values[field])
        label = label.replace("Calculated / ", "")
        spectra.append((wl, intensity, label, source, spectrum_type))

if not spectra:
    sys.exit("ERROR: No matching spectra found, check command-line arguments.")


# The max value for normalization is performed separately for
# experimental vs. calculated, because these use different scales.

source_max = {}

for wl, intensity, label, source, spectrum_type in spectra:
    mask = (wl >= args.min_wavelen) & (wl <= args.max_wavelen)

    if np.any(np.isfinite(intensity[mask])):
        maximum = np.nanmax(intensity[mask])
        source_max[(source, spectrum_type)] = max(source_max.get((source, spectrum_type), 0), maximum)

if not source_max or any(value <= 0 for value in source_max.values()):
    sys.exit("No positive intensities for one or more sources")


fig = plt.figure(figsize=args.figsize)

if args.show_wavelength_table or args.images:
    gs = fig.add_gridspec(1, 2, width_ratios=[1, 1])

    # fig = plt.figure(figsize=(9, 4))
    # gs = fig.add_gridspec(1, 2, width_ratios=[2, 1])

    ax = fig.add_subplot(gs[0, 0])
    ax_table = fig.add_subplot(gs[0, 1])
    ax_table.axis("off")
else:
    ax = fig.add_subplot(111)
    ax_table = None

rows = []

ymax = 0.0
for wl, intensity, label, source, spectrum_type in spectra:
    if label == "":
        label = "Other"

    normalized = (intensity / source_max[(source, spectrum_type)]
                  if args.normalize else intensity)

    ax.plot(wl, normalized, label=label, linewidth=0.7)

    mask = np.isfinite(normalized) & (wl >= args.min_wavelen) & (wl <= args.max_wavelen)
    x = wl[mask]
    y = normalized[mask]
    ymax = max(ymax, np.max(y))

    peaks, _ = find_peaks(y, prominence=0.05 * np.max(y))
    peaks = peaks[np.argsort(x[peaks])[::-1]]
    peak_wavelengths = x[peaks]
    peak_intensities = intensity[mask][peaks]

    if len(peak_wavelengths) > 0:
        print(label, 'peak 1',
              f'{peak_wavelengths[0]:.2f} nm',
              f'{peak_intensities[0]:.6f} AU')

    if len(peak_wavelengths) >= 2:
        w1 = peak_wavelengths[0]
        w2 = peak_wavelengths[1]
        e1 = 1239.84 / w1
        e2 = 1239.84 / w2

        rows.append([
            label,
            f"{w1:.1f}",
            f"{e1:.1f}",
            f"{w2:.1f}",
            f"{e2:.1f}",
            f"{w1-w2:.1f}",
            f"{e2-e1:.3f}"
        ])

if args.show_wavelength_table and len(rows) > 0:
    table = ax_table.table(
        cellText=rows,
        colLabels=["Spectrum", "Peak 1 (nm)", "Peak 1 (eV)", "Peak 2 (nm)", "Peak 2 (eF)", "ΔV (nm)", "ΔE (eV)"],
        colWidths=[0.29, 0.13, 0.13, 0.13, 0.13, 0.13, 0.13],
        cellLoc="center",
        loc="upper left",
    )

    table.auto_set_font_size(False)
    table.set_fontsize(5)
    table.scale(1, 1.2)

if args.title:
    ax.set_title(reformat(args.title), fontsize=7)

ax.set_xlim(args.min_wavelen, args.max_wavelen)
if args.normalize:
  ax.set_ylim(0.0, 1.05)
else:
  ax.set_ylim(0.0, 1.05 * ymax)

ax.set_xlabel("Wavelength (nm)", fontsize=6)
if args.normalize:
  ylabel = "Normalized Absorbance / Intensity (au)"
else:
  ylabel = "Absorbance / Intensity (au)"
ax.set_ylabel("Normalized Absorbance / Intensity (au)", fontsize=6)
ax.legend(frameon=False, fontsize=6)
ax.xaxis.set_minor_locator(MultipleLocator(10))
ax.tick_params(axis='both', labelsize=6)

if args.caption:
  ax.annotate(
    textwrap.fill(reformat(args.caption), width=110),
    xy=(0.5, 0),
    xycoords=ax.xaxis.label,
    xytext=(0, -5),
    textcoords='offset points',
    fontsize=5,
    ha='center',
    va='top',
    annotation_clip=False
  )

fig.tight_layout()
fig.canvas.draw()

renderer = fig.canvas.get_renderer()

if args.show_wavelength_table and rows:
  bbox = table.get_window_extent(renderer)
  bbox = bbox.transformed(ax_table.transAxes.inverted())
  x = bbox.x0
  y = bbox.y0 - 0.03
else:
  x = 0.0
  y = 1.0

for filename in args.images:
  image = plt.imread(filename)
  zoom = 0.16
  artist = OffsetImage(image, zoom=zoom)

  ax_table.add_artist(AnnotationBbox(
    artist,
    (x, y),
    xycoords="axes fraction",
    box_alignment=(0, 1),
    frameon=False,
    annotation_clip=False,
    pad=0
  ))
  x += artist.get_window_extent(renderer).width / ax_table.bbox.width

print('Writing', args.outfile)

dirname = os.path.dirname(args.outfile)

if dirname:
    os.makedirs(dirname, exist_ok=True)

fig.savefig(args.outfile, dpi=300)
plt.close(fig)
