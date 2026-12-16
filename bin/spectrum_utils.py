#!/usr/bin/env python3

from __future__ import annotations
import re

MOLECULES = [
  "nbi-327",
  "nbi-526",
  "daota",
  "atota",
  "htota",
  "tota",
  "tata",
  "aadota",
  "adota",
  "atp",
  "gtp",
  "s",
]

CHARGES = {
  "nbi-327" : 3,
  "nbi-526" : 1,
  "daota" : 1,
  "atota" : 1,
  "tota" : 1,
  "tata" : 1,
  "aadota" : 1,
  "adota" : 1,
  "htota" : 1,
  "atp" : -4,
  "gtp" : -4,
}

METHODS = [
  "hf",
  "cam-b3lyp",
  "b3lyp",
  "xtb",
  "pbe0"
]

BASIS_SETS = [
  "def2-tzvpd",
  "631pgs",
  "pbe0",
]

SOLVENTS = [
  "dcm",
  "water",
  "h2o",
  "mecn",
  "toluene",
  "ch3cn",
  "vacuum",
  "etoh",
]

SAMPLES = [
  "s-10",
  "s-11",
  "s-12",
  "s-13",
  "s-14",
  "s-15",
  "s-16",
  "s-17",
  "s-18",
  "s-19",
  "s-20",
  "s-21",
  "s-22",
  "s-23",
  "s-24",
  "s-25",
  "s-26",
  "s-27",
  "s-28",
  "s-29",
  "s-30",
  "s-31",
  "s-32",
  "s-33",
  "s-34",
  "s-35",
  "s-36",
  "s-37",
  "s-38",
  "s-39",
  "s-40",
  "s-1",
  "s-2",
  "s-3",
  "s-4",
  "s-5",
  "s-6",
  "s-7",
  "s-8",
  "s-9",
  "s-01",
  "s-02",
  "s-03",
  "s-04",
  "s-05",
  "s-06",
  "s-07",
  "s-08",
  "s-09",
  "atp-10",
  "atp-11",
  "atp-12",
  "atp-13",
  "atp-14",
  "atp-15",
  "atp-16",
  "atp-17",
  "atp-18",
  "atp-19",
  "atp-1",
  "atp-2",
  "atp-3",
  "atp-4",
  "atp-5",
  "atp-6",
  "atp-7",
  "atp-8",
  "atp-9",
]

SOURCES = [
  "experimental",
  "calculated",
]

SOURCES = [
  "experimental",
  "calculated",
]

SPECTRUM_TYPES = [
  "absorption",
  "emission",
]

DISPLAY_NAMES = {
  "nbi-327" : "NBI-327",
  "nbi-526" : "NBI-526",
  "daota" : "DAOTA+",
  "atota": "ATOTA+",
  "tota": "TOTA+",
  "tata": "TATA+",
  "adota": "ADOTA+",
  "aadota": "AADOTA+",
  "ch3cn" : "CH3CN",
  "water" : "H2O",
  "h2o" : "H2O",
  "dcm" : "DCM",
  "vacuum" : "Vacuum",
  "etoh" : "EtOH",
  "b3lyp" : "B3LYP",
  "cam-b3lyp" : "CAM-B3LYP",
  "pbe0" : "PBE0",
  "def2-tzvpd" : "def2-TZVPD",
  "631pgs" : "6-31+G*",
  "s-1" : "Sample 1",
  "s-2" : "Sample 2",
  "s-3" : "Sample 3",
  "s-4" : "Sample 4",
  "s-5" : "Sample 5",
  "s-6" : "Sample 6",
  "s-7" : "Sample 7",
  "s-8" : "Sample 8",
  "s-9" : "Sample 9",
  "s-01" : "Sample 1",
  "s-02" : "Sample 2",
  "s-03" : "Sample 3",
  "s-04" : "Sample 4",
  "s-05" : "Sample 5",
  "s-06" : "Sample 6",
  "s-07" : "Sample 7",
  "s-08" : "Sample 8",
  "s-09" : "Sample 9",
  "s-10" : "Sample 10",
  "s-11" : "Sample 11",
  "s-12" : "Sample 12",
  "s-13" : "Sample 13",
  "s-14" : "Sample 14",
  "s-15" : "Sample 15",
  "s-16" : "Sample 16",
  "s-17" : "Sample 17",
  "s-18" : "Sample 18",
  "s-19" : "Sample 19",
  "s-20" : "Sample 20",
  "s-21" : "Sample 21",
  "s-22" : "Sample 22",
  "s-23" : "Sample 23",
  "s-24" : "Sample 24",
  "s-25" : "Sample 25",
  "s-26" : "Sample 26",
  "s-27" : "Sample 27",
  "s-28" : "Sample 28",
  "s-29" : "Sample 29",
  "s-20" : "Sample 20",
  "s-31" : "Sample 31",
  "s-32" : "Sample 32",
  "s-33" : "Sample 33",
  "s-34" : "Sample 34",
  "s-35" : "Sample 35",
  "s-36" : "Sample 36",
  "s-37" : "Sample 37",
  "s-38" : "Sample 38",
  "s-39" : "Sample 39",
  "s-40" : "Sample 40",
  "calculated" : "Calculated",
  "experimental" : "Experimental",
  "atp-1" : "ATP-1",
  "atp-2" : "ATP-2",
  "atp-3" : "ATP-3",
  "atp-4" : "ATP-4",
  "atp-5" : "ATP-5",
  "atp-6" : "ATP-6",
  "atp-7" : "ATP-7",
  "atp-8" : "ATP-8",
  "atp-9" : "ATP-9",
  "atp-10" : "ATP-10",
  "atp-11" : "ATP-11",
  "atp-12" : "ATP-12",
  "atp-13" : "ATP-13",
  "atp-14" : "ATP-14",
  "atp-15" : "ATP-15",
  "atp-16" : "ATP-16",
  "atp-17" : "ATP-17",
  "atp-18" : "ATP-18",
  "atp-19" : "ATP-19",
}

def check_keywords(keywords):
  n = len(keywords)
  for i in range(n):
    for j in range(i + 1, n):
      assert keywords[i] not in keywords[j], "%s in %s" % (keywords[i], keywords[j])

def get_keyword(s, keywords):

  def normalize(keyword):
    return "h2o" if keyword == "water" else keyword

  for keyword in keywords:
    if re.search(r"(^|-|/)" + re.escape(keyword) + r"(-|/|$)", s):
      return normalize(keyword)
  return ""

check_keywords(MOLECULES)
check_keywords(METHODS)
check_keywords(BASIS_SETS)
check_keywords(SOLVENTS)
check_keywords(SAMPLES)
check_keywords(SOURCES)
check_keywords(SPECTRUM_TYPES)

def reformat(s):
  return (s.replace('CH3CN', '$\mathrm{CH}_3\mathrm{CN}$')
          .replace('H2O', '$\mathrm{H}_2\mathrm{O}$'))


# Returns the name to display.
def get_display_name(keyword):
  if keyword not in DISPLAY_NAMES:
    print("No display mapping for \"%s\"" % keyword)
  display_name = DISPLAY_NAMES.get(keyword, keyword)
  return reformat(display_name)


# Parse molecule-method-basis-solvent from a string.
def parse_keywords(name):
  keywords = {
    'molecule' : get_keyword(name, MOLECULES),
    'solvent' : get_keyword(name, SOLVENTS),
    'method' : get_keyword(name, METHODS),
    'basis' : get_keyword(name, BASIS_SETS),
    'sample' : get_keyword(name, SAMPLES),
    'source' : get_keyword(name, SOURCES),
    'spectrum_type' : get_keyword(name, SPECTRUM_TYPES),
  }
  return keywords


def keyword_match(values, filters):
  for key, allowed in filters.items():
    value = values.get(key, "")

    included = [v for v in allowed if not v.startswith('!')]
    excluded = [v[1:] for v in allowed if v.startswith('!')]

    if value in excluded:
      return False

    if included and value not in included:
      return False

  return True


# Apply subscripting to selected chemical names in strings used in the
# figures.
def reformat(s):
  return (s.replace('CH3CN', '$\mathrm{CH}_3\mathrm{CN}$')
          .replace('H2O', '$\mathrm{H}_2\mathrm{O}$'))


# Find map keys that contain the pattern.
def find_matching_keys(map, pattern: str | list[str]):
  patterns = [pattern] if isinstance(pattern, str) else pattern
  return [k for k in map if any(re.search(p, k) for p in patterns)]


def get_solvent_of(soln, solvents):
  for solv in solvents:
    match_string = ' in ' + solv
    if match_string in soln:
      return solv
  assert False, 'Unable to determine solvent for "' + soln + '"' 

# Find the molecule and then find the charge
def get_charge(name):
  keywords = parse_keywords(name)
  molecule = keywords['molecule']
  assert molecule in CHARGES, "Cannot find charge for %s" % name
  return CHARGES[molecule]
