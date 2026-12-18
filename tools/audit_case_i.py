"""Reproduce the reported Case I Eckart sum from the private February files.

Run locally with python -m tools.audit_case_i [path/to/Files_From_Jeremy].
The chemistry solver and public reports never need the private workbook.
"""
import argparse
from collections import Counter
from math import exp, fsum, isclose, isfinite
from pathlib import Path
import re
from xml.etree import ElementTree as ET
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
DEFAULT = ROOT.parents[1] / "Files_From_Jeremy"


def sheet(book, number):
    """Read literal values and cached results without recalculating broken links."""
    data = ET.fromstring(book.read(f"xl/worksheets/sheet{number}.xml"))
    return {c.get("r"): c.findtext("{*}v") for c in data.iterfind(".//{*}c")
            if c.get("t", "n") == "n" and c.findtext("{*}v") is not None}


def column(cells, key, start, stop):
    return [float(cells[f"{key}{i}"]) for i in range(start, stop+1)]


def check(value, expected, what, atol=1e-12):
    if not isclose(value, expected, rel_tol=1e-11, abs_tol=atol):
        raise ValueError(f"{what} changed from {expected:.12g} to {value:.12g}")


def eckart(g_ts, g_z, kappa, reference, rt, prefactor):
    """All G in hartree. RT in cal/mol, as stored in Sheet7."""
    def weight(g):
        return exp(-(g-reference)*627509/rt)

    if (len(g_ts) != len(kappa) or not g_ts or not g_z or min(kappa) <= 0
            or min(rt, prefactor) <= 0.
            or not all(map(isfinite, [*g_ts, *g_z, *kappa, reference, rt, prefactor]))):
        raise ValueError("Check the transition states, tunnelling factors and reactant list")
    z = fsum(weight(g) for g in g_z)
    return z, [prefactor * k * weight(g) / z for g, k in zip(g_ts, kappa)]


def equilibrium_checks(energies, s3, s4, g_z, ref, rt):
    """Trace both working K values to the populated energy rows and offset."""
    if sorted(set(column(s3, "C", 1, 52))) != sorted(g_z):
        raise ValueError("Check the repeated Z free energies on Sheet3")
    # Both sets of G differences have already been referred to beta's minimum.
    for row in range(1, 53):
        check(float(s3[f"K{row}"]), (float(s3[f"C{row}"])-ref)*627.509, "Sheet3 Z offset")
    for row in range(1, 58):
        check(float(s3[f"L{row}"]), (float(s3[f"A{row}"])-ref)*627.509, "Sheet3 beta offset")
    # Sheet4 has 36 Z rows, but one value in the shift denominator is
    # absent and another appears twice. Compare multisets before summing.
    dz = Counter((g-ref)*627.509 for g in g_z)
    sheet4_z = Counter(float(s4[f"H{i}"]) for i in range(1, 53) if f"H{i}" in s4)
    if not (len(sheet4_z) == 35 and sum((dz-sheet4_z).values()) == 1
            and sum((sheet4_z-dz).values()) == 1):
        raise ValueError("Check the Sheet4 Z inventory")
    missing, repeated = next(iter(dz-sheet4_z)), next(iter(sheet4_z-dz))
    print(f"Sheet4 Z energies relative to beta omit {missing:.6f} and repeat "
          f"{repeated:.6f} kcal/mol compared with the rate sheet.")
    if sorted(column(s4, "A", 1, 57)) != sorted(column(energies, "C", 1, 57)):
        raise ValueError("Sheet4 A no longer matches Sheet2 DFT E+ZPE")
    gap = (float(s4["B1"])-float(s4["A1"]))*627.509
    check(gap, float(s4["D1"]), "Sheet4 first-row energy gap")
    offset = exp(-gap*1000/rt)
    check(offset, float(s4["F1"]), "Sheet4 first-row Boltzmann factor")
    print(f"Sheet4 B1 minus A1 = {gap:.8f} kcal/mol, extra factor = {offset:.10f}")
    for tab, name, cell, a, b, factor, z, beta, counts in (
            (s3, "Sheet3", "S1", "O1", "Q1", "R2", "K", "L", (52, 56)),
            (s4, "Sheet4", "O1", "K1", "M1", "N2", "H", "I", (36, 55))):
        def occupied(key, start, end):
            return [float(tab[f"{key}{i}"]) for i in range(start, end+1) if f"{key}{i}" in tab]

        gz, gb = occupied(z, 1, 52), occupied(beta, 2, 57)
        if (len(gz), len(gb)) != counts or float(tab[beta+"1"]) != 0. or min(gb) <= 0.:
            raise ValueError(f"{name} conformer selection has changed")
        for values, total in ((gz, a), (gb, b)):
            check(fsum(exp(-g*1000/rt) for g in values), float(tab[total]), f"{name} {total}")
        check(offset, float(tab[factor]), name+" factor")
        result = float(tab[a])/float(tab[b])*offset
        check(result, float(tab[cell]), name)
        print(f"{name}!{cell} = {result:.10f} from {len(gz)} Z and {len(gb)} beta weights "
              "(unit beta term omitted)")


def log_data(archive, name):
    text = archive.read(name).decode(errors="replace")
    g = re.findall(r"thermal Free Energies=\s+(-?\d+\.\d+)", text)
    freqs = re.findall(r"Frequencies --\s+(-?\d+\.\d+)", text)
    if not g or not freqs or "Normal termination" not in text:
        raise ValueError(f"Missing Gaussian output in {name}")
    return float(g[-1]), float(freqs[0])


def audit(folder):
    base = folder/"Some_files"
    with ZipFile(base/"Aims_summary_14_Feb_Debdutta.docx") as doc:
        word = ET.fromstring(doc.read("word/document.xml"))
        text = "\n".join("".join(p.itertext()) for p in word.iterfind(".//{*}p"))
    reported = float(re.search(r"computed value is:\s+([\d.]+)", text)[1])
    rate = float(re.search(r"([\d.]+)\s+sec-1\s+\(298 K,\s+ECKART\)", text)[1])
    with ZipFile(base/"rate_w_jnh_comments_7feb.xlsx") as book:
        workbook = ET.fromstring(book.read("xl/workbook.xml"))
        names = [s.get("name") for s in workbook.iterfind(".//{*}sheet")]
        if names[:7] != ["Reaction from A", *(f"Sheet{i}" for i in range(2, 8))]:
            raise ValueError("Check the February workbook sheet order")
        rx_xml = ET.fromstring(book.read("xl/worksheets/sheet1.xml"))
        pref = rx_xml.findtext(".//{*}c[@r='P9']/{*}f")
        if pref != "(6.2125*10^12)*P8":
            raise ValueError("Check the thermal prefactor in Reaction from A!P9")
        rx, energies, s3, s4, s7 = (sheet(book, i) for i in (1, 2, 3, 4, 7))
    g_ts = column(rx, "D", 7, 13)
    g_z = column(rx, "B", 7, 42)
    g_beta = column(energies, "G", 1, 57)
    kappa = column(rx, "G", 7, 13)
    ref = float(rx["I1"])
    rt = float(s7["J1"])
    if g_ts != column(s7, "C", 1, 7) or g_z != column(s7, "A", 1, 36):
        raise ValueError("Free energy lists disagree between Reaction from A and Sheet7")
    if min(g_beta) != ref or sorted(g_beta) != column(s3, "A", 1, 57):
        raise ValueError("Check the beta reference and the Sheet3 list")
    # Use Sheet7 for the thermal weights only. Apply the Eckart factors
    # from Reaction from A. No second tunnelling factor belongs here.
    z, terms = eckart(g_ts, g_z, kappa, ref, rt, 6.2125e12)
    check(z, float(s7["N1"]), "Z sum")
    check(z, fsum(column(s7, "M", 1, 36)), "Cached Z weights")
    for term, weight, k in zip(terms, column(s7, "L", 1, 7), kappa):
        check(term, 6.2125e12 * k * weight / z, "Cached TS weight")
    with ZipFile(base/"path1TS.zip") as paths:
        print("TS log     |imaginary frequency| (cm^-1)   Eckart factor   rate (s^-1)")
        for i, (g, k, term) in enumerate(zip(g_ts, kappa, terms), 1):
            calc, freq = log_data(paths, f"path1TS/{i}.gjf.log")
            check(calc, g, f"TS {i} G")
            if freq >= 0:
                raise ValueError(f"Missing imaginary mode for TS {i}")
            print(f"{i:6} {abs(freq):33.4f} {k:15.2f} {term:13.9f}")
    with ZipFile(base/"APRIME.zip") as ensemble:
        for i, g in zip(column(energies, "B", 1, 57), g_beta):
            calc, freq = log_data(ensemble, f"APRIME/{int(i)}.gjf.log")
            check(calc, g, f"Beta {int(i)} G")
            if freq <= 0:
                raise ValueError(f"Check minimum {int(i)}")
    check(fsum(terms), rate, "Reported Eckart sum", atol=5e-7)
    check(rate, 1.198045, "Case I rate")
    check(reported, .005, "Equilibrium ratio from the summary")
    print(f"Eckart sum = {fsum(terms):.10f} s^-1, reported = {rate:.6f} s^-1")
    print(f"Reported K = {reported:g}. The two worksheet estimates are diagnostics only.")
    equilibrium_checks(energies, s3, s4, g_z, ref, rt)
    beta_sum = fsum(exp(-(g-ref)*627509/rt) for g in g_beta)
    print(f"Unscreened weight ratio, 36 Z / 57 beta rows = {z/beta_sum:.8f}")
    print("Different conformer lists and offsets prevent independent confirmation of K.")
    return rate, reported


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, nargs="?", default=DEFAULT)
    audit(parser.parse_args().folder)
