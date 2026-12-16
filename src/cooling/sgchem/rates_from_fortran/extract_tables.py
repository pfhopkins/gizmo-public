#!/usr/bin/env python3
"""Generate the numbers behind the interpolated SGCHEM tables from the SGChem Fortran.

usage: extract_tables.py FORTRAN_DIR [--out DIR] [--check]

Writes chem_tables_data.h into the directory above or DIR and its hash into generated_tables.sha256. --check writes nothing and
fails if a file would change. Like extract_rates.py (README.md) it stops if a Fortran file is not the pinned one.

Only what networks 5 and 17 read is written. No number is typed by hand: each list below is taken from one statement of the
Fortran. A number without a d exponent is a single-precision number there; it is written as the double of the same value.
"""

import argparse, os, re, struct, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.dont_write_bytecode = True
sys.path.insert(0, HERE)
import extract_rates

# file, name, length, what it is
ARRAYS = (
    ("mol_data.h", "h2_lte", 41, "H2 cooling in LTE, log10 [erg/s], at log10 T = 2, 2.05, .. 4 (Le Bourlot et al. 1999)"),
    ("mol_data.h", "h2_h_rate", 41, "H2 cooling by H at low density, log10 [erg cm^3/s], same temperatures"),
    ("mol_data.h", "h2_h2_rate", 41, "H2 cooling by H2 at low density, log10 [erg cm^3/s], same temperatures"),
    ("mol_data.h", "co_temp", 12, "CO rotational cooling: temperatures [K]"),
    ("mol_data.h", "co_column", 10, "log10 of the column density per velocity [cm^-2 / (km/s)]"),
    ("mol_data.h", "co_data_L0", 12, "-log10 of the low-density rate"),
    ("mol_data.h", "co_data_LTE", 120, "-log10 of the LTE rate, [column][temperature]"),
    ("mol_data.h", "co_data_n05", 120, "log10 of the density where the rate is half the low-density one"),
    ("mol_data.h", "co_data_alp", 120, "exponent of the fit between the limits"),
    ("mol_data.h", "co_vib_temp", 6, "CO vibrational cooling: temperatures [K]"),
    ("mol_data.h", "co_vib_column", 8, "log10 of the column density per velocity"),
    ("mol_data.h", "co_vib_LTE", 48, "-log10 of the LTE rate without exp(-3080 K / T), [column][temperature]"),
    ("coolinmo.F", "HeI_tbl", 51, "share of He in collisional ionization equilibrium at log10 T = 4, 4.06, .. 7"),
    ("coolinmo.F", "HeII_tbl", 51, "share of He+"),
    ("isrf.h", "chi_tab_mathis", 200, "heating of grains behind A_V = 1, 2, .. 200 relative to A_V = 0"),
    ("h2heat.h", "h2_rv_heat", 1914, "share of the H2 formation energy that becomes heat, [H2 abundance][temperature][density]"),
    ("shield_data_visser.h", "vis_co_columns", 47, "shielding of CO (Visser et al. 2009): CO column densities [cm^-2]"),
    ("shield_data_visser.h", "vis_h2_columns", 42, "H2 column densities [cm^-2]"),
    ("shield_data_visser.h", "vis_co_factors", 1974, "factors, [H2 column][CO column]"),
)
PHOTO_FILE = "photoinit_ism.F"
PHOTO_RATES = {1: "H2 dissociation", 4: "H- detachment", 5: "H2+ dissociation", 8: "heating by 4", 9: "heating by 5", 10: "CO dissociation", 35: "HD dissociation",
               38: "H ionization", 39: "He ionization", 40: "He+ ionization", 41: "H2 ionization", 42: "heating by 38", 43: "heating by 39",
               44: "heating by 40", 45: "heating by 41"}
NUMBER = re.compile(r"[-+]?(\d+\.?\d*|\.\d+)([dDeE][-+]?\d+)?")

def value(token, where):
    """The value that the Fortran compiler gives a literal."""
    token = token.strip()
    if not NUMBER.fullmatch(token):
        sys.exit("extract_tables: %s: %r is not a plain number" % (where, token))
    v = float(re.sub("[dD]", "e", token))
    return v if re.search("[dD]", token) else struct.unpack("f", struct.pack("f", v))[0]

def statements(name, network):
    return [s.text for s in extract_rates.read_statements(os.path.join(extract_rates.CANON, name), extract_rates.NETWORK_MACROS[network])]

def only_one(found, what):
    if len(found) != 1:
        sys.exit("extract_tables: %d statements set %s, expected one" % (len(found), what))
    return found[0]

def array(name, variable, length, network):
    forms = r"DATA\s+%s\s*/(.*)/|%s\s*=\s*\(/(.*)/\)" % (variable, variable)
    m = only_one([m for m in (re.fullmatch(forms, s.strip(), re.I) for s in statements(name, network)) if m], variable)
    v = [value(t, variable) for t in (m.group(1) or m.group(2)).split(",")]
    if len(v) != length:
        sys.exit("extract_tables: %s has %d values, expected %d" % (variable, len(v), length))
    return v

def photo_rate(number, network):
    found = [m for m in (re.fullmatch(r"phtab\s*\(\s*%d\s*\)\s*=\s*(.*)" % number, s.strip(), re.I) for s in statements(PHOTO_FILE, network)) if m]
    return value(only_one(found, "phtab(%d)" % number).group(1), "phtab(%d)" % number)

def generate(network):
    out = [HEADER]
    for name, variable, length, what in ARRAYS:
        v = ["%.17g" % x for x in array(name, variable, length, network)]
        out.append("/* %s */\nstatic const double data_%s[%d] = {\n%s};\n" % (
            what, variable, length, "".join("    " + ", ".join(v[i:i + 6]) + ",\n" for i in range(0, length, 6))))
    out.append("/* photochemical rates [s^-1] (heating rates [erg/s]) in the far-UV field of G0 = 1 without shielding, with their numbers in the Fortran */\n"
               "static const struct {int number; double rate;} data_photo_rates[%d] = {\n%s};\n" % (
        len(PHOTO_RATES), "".join("    {%d, %.17g}, /* %s */\n" % (k, photo_rate(k, network), what) for k, what in PHOTO_RATES.items())))
    return "\n".join(out) + "\n#endif\n"

def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("fortran_dir")
    ap.add_argument("--out", default=os.path.dirname(HERE))
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()
    extract_rates.CANON = args.fortran_dir
    extract_rates.check_source()
    text = generate(5)
    if generate(17) != text:
        sys.exit("extract_tables: networks 5 and 17 give different numbers; one file cannot serve both")
    digest = extract_rates.hashlib.sha256(text.encode()).hexdigest()
    hash_dir = HERE if args.out == os.path.dirname(HERE) else args.out
    changed = []
    for path, new in ((os.path.join(args.out, "chem_tables_data.h"), text),
                      (os.path.join(hash_dir, "generated_tables.sha256"), "%s  chem_tables_data.h\n" % digest)):
        if not os.path.isfile(path) or open(path).read() != new:
            changed.append(os.path.basename(path))
            if not args.check:
                with open(path, "w") as f:
                    f.write(new)
    if args.check and changed:
        sys.exit("extract_tables: would change " + ", ".join(changed))
    print("%d arrays, %d photochemical rates; %s" % (len(ARRAYS), len(PHOTO_RATES), "written: " + ", ".join(changed) if changed else "unchanged"))

HEADER = """// Generated by rates_from_fortran/extract_tables.py: do not edit. Origin and terms: NOTICE in this directory.
// The numbers behind the interpolated SGCHEM tables, with the names and the single-precision rounding of the Fortran source.
#ifndef CHEM_TABLES_DATA_H
#define CHEM_TABLES_DATA_H
"""

if __name__ == "__main__":
    main()
