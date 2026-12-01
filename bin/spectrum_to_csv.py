#!/usr/bin/env python3

# Convert orca esd foo.spectrum file, to foo.csv file that includes
# the wavelength, energy and TotalSpectrum column.

import argparse
import csv
from pathlib import Path

parser = argparse.ArgumentParser()
parser.add_argument("infile")
parser.add_argument("outfile")
args = parser.parse_args()

name = Path(args.infile).stem

print('Reading', args.infile)
with open(args.infile) as fin, open(args.outfile, "w", newline="") as fout:

  lines = (line.strip() for line in fin if line.strip())

  header = next(lines).split()
  energy_idx = header.index("Energy")
  spectrum_idx = header.index("TotalSpectrum")

  print('Writing', args.outfile)
  writer = csv.writer(fout)
  writer.writerow(["wavelength", name])

  for line in lines:
    columns = line.split()

    energy = float(columns[energy_idx])
    wavelength = 1e7 / energy
    intensity = float(columns[spectrum_idx])

#    writer.writerow([f"{wavelength:.6f}", energy, intensity])
    writer.writerow([f"{wavelength:.6f}", intensity])
