#!/usr/bin/env python3

#!/usr/bin/env python3

import argparse
import sys
import pandas as pd


def tail_mean(df, od_col, min_wavelen, max_wavelen):
  return df[
    (df['wavelength'] >= min_wavelen) &
    (df['wavelength'] <= max_wavelen)
  ][od_col].mean()


# For debugging
def get_corrected_spectrum_without_tail_correction(
    df, soln_col, solv_col,
    min_tail_correction, max_tail_correction):
  return df[soln_col] - df[solv_col]

def get_corrected_spectrum(
    df, soln_col, solv_col,
    min_tail_correction, max_tail_correction):

  soln_tail_mean = tail_mean(
    df, soln_col, min_tail_correction, max_tail_correction)

  solv_tail_mean = tail_mean(
    df, solv_col, min_tail_correction, max_tail_correction)

  solv_mean_offset = solv_tail_mean - soln_tail_mean

  return df[soln_col] - df[solv_col] + solv_mean_offset


def get_corrected_spectra(
    df, solvent_col, sample_cols,
    min_tail_correction=630, max_tail_correction=700):

  corrected_df = df.copy()

  for col in sample_cols:
    corrected_df[col] = get_corrected_spectrum(
      df, col, solvent_col,
      min_tail_correction, max_tail_correction)

  return corrected_df


def main():
  parser = argparse.ArgumentParser(
    description='Apply solvent and baseline corrections to spectra')

  parser.add_argument('--infile', required=True)
  parser.add_argument('--outfile', required=True)
  parser.add_argument('--solvent', required=True)
  parser.add_argument('--columns', required=True)
  parser.add_argument('--min-tail', type=float, default=630)
  parser.add_argument('--max-tail', type=float, default=700)

  args = parser.parse_args()

  sample_cols = [col.strip() for col in args.columns.split(',')]

  print('Reading', args.infile)
  df = pd.read_csv(args.infile)

  required_cols = ['wavelength', args.solvent] + sample_cols
  missing_cols = [col for col in required_cols if col not in df.columns]

  if missing_cols:
    sys.exit(f"Error: missing columns: {', '.join(missing_cols)}")

  if args.solvent in sample_cols:
    sys.exit("Error: cannot correct the solvent column itself")

  tail = df['wavelength'].between(args.min_tail, args.max_tail)

  if not tail.any():
    sys.exit("Error: no data in tail correction range")

  corrected_df = get_corrected_spectra(
    df, args.solvent, sample_cols,
    args.min_tail, args.max_tail)

  print('Correcting', ', '.join(sample_cols))
  print('Writing', args.outfile)

  corrected_df.to_csv(args.outfile, index=False)


if __name__ == '__main__':
  main()
