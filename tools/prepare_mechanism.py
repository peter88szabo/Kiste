"""Make KPP input and diagnostic indices from the checked-in MCM isoprene export.

KPP's stock MCM interface computes RO2 from the global concentration array.
That misses concentrations at internal Rosenbrock stages and the derivatives
of every RO2-dependent rate. Instead, advance the sum as a redundant variable
with exactly the stoichiometry of its member species. KPP then generates the
couplings in the sparse Jacobian. The external box sources obey the same sum.
"""
from hashlib import sha256
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parents[1]
RXN = re.compile(r"^<(\d+)>\s*(.*?)\s*=\s*(.*?)\s*:\s*(.*?)\s*;\s*$")
ISOPOOH = {"ISOPAOOH", "ISOPBOOH", "ISOPCOOH", "ISOPDOOH", "ISOP34OOH"}
SECONDARY = {"MVK", "MACR", "HC4ACHO", "HC4CCHO"}
IEPOX = {"IEPOXA", "IEPOXB", "IEPOXC", "HIEPOXB", "IEACHO", "IEBCHO", "IECCHO"}
LATER = {"HVMK", "HMAC", "C5PACALD1", "C5PACALD2", "DHPMPAL", "DHPMEK",
         "MGLYOX", "GLYOX", "ACETOL", "HOCH2CHO", "HMACR", "C4MDIAL",
         "HCOC5", "C524CO", "HC4CHO", "ME3BU3ECHO", "PE4E2CO", "M3F"}

# Integrals of gross production. KPP advances these counters with the
# same internal stages and Jacobian as the chemical concentrations. The
# order matches the cumulative columns in diagnostics.f90.
COUNTERS = {
    "EXTSHIFT1": (1580, 1904, 1945), "EXTSHIFT4": (1581, 1905, 1946),
    "EXTHPALD1": (1580, 1947), "EXTHPALD4": (1581, 1948),
    "EXTDHP1": (1904, 1949), "EXTDHP4": (1905, 1950),
    "EXTHPCE1": (1951,), "EXTHPCE4": (1952,),
    "EXTOTHER1": (1958,), "EXTOTHER4": (1959,),
}


def array(name, entries):
    if not entries:
        raise ValueError(f"Empty diagnostic group {name}")
    entries = list(map(str, entries))
    body = ", &\n    ".join(", ".join(entries[i:i + 5]) for i in range(0, len(entries), 5))
    return f"  integer, parameter :: {name}({len(entries)}) = [ &\n    {body} ]\n"


def augment(left, right, rate, members):
    """Use one mass action pool factor and conserve RO2POOL - sum(RO2)."""
    delta = sum(s in members for s in right) - sum(s in members for s in left)
    lhs, rhs = " + ".join(left), " + ".join(right)
    if re.search(r"\bRO2\b", rate):
        if rate.count("*RO2") != 1 or "+" in rate or len(left) != 1:
            raise ValueError(f"Unexpected RO2 rate {rate}")
        lhs += " + RO2POOL"
        # Keep York's promotion to double precision at exactly this point
        # in the expression. Otherwise KPP can fold the following branch
        # fraction into a single-precision constant.
        rate = rate.replace("*RO2", "*1._dp")
        delta += 1
    if delta:
        rhs += (" + " if delta > 0 else " - ") + (str(abs(delta)) if abs(delta) > 1 else "") + "RO2POOL"
    # KPP inlines bare numeric rates. Make every reaction perturbable via
    # RCONST, including those with no explicit T dependence.
    if re.fullmatch(r"[0-9.Ee+\-]+", rate):
        rate = f"{rate}*1._dp"
    return lhs, rhs, rate


def prepare(dest):
    original = (ROOT / "model/mcm_latest_export.eqn").read_text()
    # Chemistry and diagnostics use numeric reaction labels. Check the
    # whole export, including rates, before applying those overrides.
    if sha256(original.encode()).hexdigest() != "355f1a03e5bf42aa11f576f9f67f7dfb636ba2a905cbdee3fa4565e7ff6ae55e":
        raise ValueError("York export changed. Review reaction mappings, rates and RO2 membership before regenerating.")
    extra = (ROOT / "model/kiste.eqn").read_text()
    species, inline = original.split("#INLINE F90_RCONST")
    members = re.findall(r"C\(ind_(\w+)\)", inline)
    if len(set(members)) != len(members) or len(members) != 117:
        raise ValueError("Check the York RO2 pool for this export")
    extension, new_rxns = extra.split("#EQUATIONS")
    # Define MCM constants and override photolysis in Fortran immediately
    # before Update_RCONST. Avoid a second clear-sky reset inside KPP.
    counters = "#DEFVAR\n" + "\n".join(f"{key} = IGNORE ;" for key in COUNTERS)
    lines = [species, extension, counters, "#INLINE F90_RCONST", "  USE constants_mcm",
             "#ENDINLINE", "#EQUATIONS"]
    groups = {"peroxy_ids": ["ind_" + s for s in members],
              "counter_ids": ["ind_" + s for s in COUNTERS],
              "isopooh_ids": ["ind_" + s for s in sorted(ISOPOOH)],
              "oh_rx": [], "oh_partner": [], "isopooh_rx": [], "secondary_rx": [],
              "iepox_rx": [], "later_oh_rx": [], "later_photo_rx": [], "hcho_oh_rx": []}
    index = {}
    for line in (inline.split("#EQUATIONS")[1] + "\n" + new_rxns).splitlines():
        if not line.strip() or line.startswith("//"):
            continue
        match = RXN.fullmatch(line)
        if not match:
            raise ValueError(f"Unsupported MCM equation {line}")
        label, lhs, rhs, k = match.groups()
        n = int(label)
        if n != len(index) + 1:
            raise ValueError(f"Non-consecutive label {n}")
        index[n] = (lhs, rhs)
        left, right = lhs.split(" + "), rhs.split(" + ")
        if "OH" in left and n != 1953:
            partner, = [s for s in left if s != "OH"]
            if partner not in ISOPOOH:
                groups["oh_rx"].append(n)
                groups["oh_partner"].append("ind_" + partner)
            for group, names in [("isopooh_rx", ISOPOOH), ("secondary_rx", SECONDARY),
                                 ("iepox_rx", IEPOX), ("later_oh_rx", LATER), ("hcho_oh_rx", {"HCHO"})]:
                if partner in names:
                    groups[group].append(n)
        if "hv" in left and LATER.intersection(left):
            groups["later_photo_rx"].append(n)
        lhs, rhs, k = augment(left, right, k, members)
        for key, channels in COUNTERS.items():
            if n in channels:
                rhs += f" + {key}"
        lines.append(f"<{n}> {lhs} = {rhs} : {k} ;")

    # Refuse to apply the mechanism selector to a reordered export.
    for n, names in [(1557, ("C5H8 + OH", "CISOPA")), (1564, ("CISOPA", "ISOPBO2")),
                     (1580, ("CISOPAO2", "C5HPALD1 + HO2")), (1581, ("CISOPCO2", "C5HPALD2 + HO2")),
                     (1904, ("CISOPAO2", "C536O2")), (1905, ("CISOPCO2", "C537O2")),
                     (1906, ("C536O2", "CO + DHPMEK + OH")), (1911, ("C537O2", "CO + DHPMPAL + OH")),
                     (1957, ("C5H8 + OH", "ISOPDO2"))]:
        if index[n] != names:
            raise ValueError(f"Unexpected reaction at label {n}")
    dest.mkdir(parents=True, exist_ok=True)
    (dest / "chamber.eqn").write_text("\n".join(lines) + "\n")
    (dest / "mcm.kpp").write_text((ROOT / "model/kiste.kpp").read_text())
    (dest / "mechanism_indices.f90").write_text(
        "module mechanism_indices\n  use mcm_Parameters\n  implicit none\n" +
        "".join(array(k, v) for k, v in groups.items()) + "end module\n")
    (dest / "rate_groups.csv").write_text("group,reaction,reactants,products\n" + "".join(
        f"{g},{n},{index[n][0]},{index[n][1]}\n" for g, ns in groups.items()
        if g.endswith("_rx") for n in ns))


if __name__ == "__main__":
    prepare(Path(sys.argv[1]))
