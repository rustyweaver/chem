#!/usr/bin/env python3

import argparse
import html
from pathlib import Path
from rdkit import Chem
from rdkit.Chem import rdDetermineBonds
from rdkit.Chem.Draw import rdMolDraw2D
from spectrum_utils import get_charge

parser = argparse.ArgumentParser(
  description="Render a single HTML page of 2D molecule images from XYZ files."
)
parser.add_argument("inputfiles", nargs="+", help="List of input .xyz files")
parser.add_argument("outputfile", help="Path to output .html file")
parser.add_argument(
  "--show_atom_labels",
  action="store_true",
  help="Show zero-based atom indices",
)
parser.add_argument(
  "--cols", type=int, default=3, help="Number of grid columns (default: 3)"
)
parser.add_argument(
  "--cell_width", type=int, default=360, help="SVG width per molecule"
)
parser.add_argument(
  "--cell_height", type=int, default=320, help="SVG height per molecule"
)

args = parser.parse_args()


def mol_to_svg(xyz_path: str, charge: int, show_labels: bool, width: int, height: int) -> str:
  mol = Chem.MolFromXYZFile(xyz_path)
  assert mol, f"Unable to parse mol from {xyz_path}"
  rdDetermineBonds.DetermineBonds(mol, charge=charge)

  drawer = rdMolDraw2D.MolDraw2DSVG(width, height)
  opts = drawer.drawOptions()
  opts.addAtomIndices = show_labels
  drawer.DrawMolecule(mol)
  drawer.FinishDrawing()
  return drawer.GetDrawingText()


cards = []
for filepath in args.inputfiles:
  charge = get_charge(filepath)
  svg_text = mol_to_svg(
    filepath,
    charge=charge,
    show_labels=args.show_atom_labels,
    width=args.cell_width,
    height=args.cell_height,
  )
  label = html.escape(Path(filepath).name)
  cards.append(
    f'  <div class="card">\n'
    f'    <div class="title">{label}</div>\n'
    f'    <div class="mol">{svg_text}</div>\n'
    f'  </div>'
  )

html_doc = f"""<!DOCTYPE html>
<html lang="en">
<head>
  <meta charset="utf-8" />
  <title>Molecules Grid</title>
  <style>
    body {{
      font-family: system-ui, -apple-system, sans-serif;
      margin: 24px;
      background: #f8fafc;
      color: #0f172a;
    }}
    .grid {{
      display: grid;
      grid-template-columns: repeat({args.cols}, minmax(240px, 1fr));
      gap: 16px;
      max-width: 1400px;
      margin: 0 auto;
    }}
    .card {{
      background: #ffffff;
      border: 1px solid #e2e8f0;
      border-radius: 10px;
      padding: 12px;
      box-shadow: 0 1px 2px rgba(0, 0, 0, 0.04);
      display: flex;
      flex-direction: column;
      align-items: center;
    }}
    .title {{
      font-size: 0.9rem;
      font-weight: 600;
      margin-bottom: 8px;
      word-break: break-all;
    }}
    .mol svg {{
      max-width: 100%;
      height: auto;
    }}
  </style>
</head>
<body>
  <div class="grid">
{chr(10).join(cards)}
  </div>
</body>
</html>
"""

print("Writing:", args.outputfile)
with open(args.outputfile, "w", encoding="utf-8") as f:
  f.write(html_doc)
