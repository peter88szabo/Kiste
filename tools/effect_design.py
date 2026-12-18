"""Factorial comparisons of the two LIM2 files with the earlier mechanisms.

This is the fixed design of the SAPHIR study. Each input is a complete, ordinary
Kiste namelist. The first step resolves the old direct split through allyl + O2
while preserving its net yields. No historical alpha measurement is implied.
"""
from dataclasses import dataclass
from hashlib import sha256
from itertools import combinations
from math import exp
from pathlib import Path
from struct import pack, unpack

MODELS = Path(__file__).resolve().parents[1] / "models"
TARGETS = ("lim2-ucc", "lim2-rcc")
DOSES = ("koh", "logged")
CASES = ("I", "II")
PAIR = ("shift", "equilibrium", "partition", "epoxide")


@dataclass(frozen=True)
class Reference:
    exchange: str
    shift: str
    hpald: tuple
    anchors: tuple = (None, None)
    background: str = "novelli"


def york_anchor(prefactor, barrier):
    """Reproduce the unmodified York prefactors in the generated Fortran.

    The two KPP expressions use default-real literals 8.14E9 and 2.20E10.
    Match their binary32 rounding before promoting them to double precision.
    Otherwise the capture-only control would change the shift by up to 47 ppb.
    """
    a = unpack("f", pack("f", prefactor))[0]
    return a * exp(-barrier/298.) * exp(1.e8/298.**3)


YORK = (york_anchor(8.14e9, 8591), york_anchor(2.20e10, 8174))
REFERENCES = {
    "lim1": Reference("lim1", "lim1", (.5, .5)),
    "m3": Reference("mcm", "caltech", (.75, .75)),
    "m2": Reference("mcm", "caltech", (.4, .4)),
    "m1": Reference("caltech", "caltech", (.4, .4)),
    "caltech": Reference("caltech", "caltech", (.4, .4), (.4, 3.6)),
    "novelli_mcm": Reference("mcm", "mcm", (.5, .5), YORK),
    "mcm": Reference("mcm", "mcm", (.5, .5), YORK, background="mcm"),
    "tier2_branching": Reference("mcm_div5", "mcm", (.85, .5), (.5, 5.8)),
}
# 298 K Case I inputs. The February summary gives only one temperature.
CASE_I_RATE = 1.198045
CASE_I_EQ = "equilibrium='vanthoff', keq_298=0.005, dh_over_r_k=1653"
ALPHA = (.85, .50)
GAMMA5 = (.0002, .025)
CAPTURE = (2.4e-11, 1.3e-11)


def groups(reference):
    """Active groups. Bypass switches that cannot change either case."""
    source = REFERENCES[reference]
    names = [g for g in PAIR if g != "partition" or source.hpald != ALPHA]
    if source.exchange != "mcm":
        names.append("exchange")
    if source.background != "novelli":
        names.append("background")
    return tuple(names)


def subsets(items):
    for n in range(len(items) + 1):
        for part in combinations(items, n):
            yield frozenset(part)


def switches(reference):
    """Complete group designs plus both orders of the two cases in each group."""
    for subset in subsets(groups(reference)):
        yield subset
        for group in PAIR:
            if group not in subset:
                continue
            for site in CASES:
                yield (subset - {group}) | {group + "_" + site}


def resolved(reference, target, active, *, test=None, site=None):
    """Return one hybrid. All inactive groups retain their reference values."""
    source = REFERENCES[reference]
    if target not in TARGETS or reference not in REFERENCES:
        raise ValueError("Unknown comparison")
    if test not in (None, "alpha90", "gamma10", "old_hpald", "other_shift", "other_K", "off", "slow"):
        raise ValueError("Unknown diagnostic")
    if test in ("alpha90", "gamma10", "old_hpald") and site not in CASES:
        raise ValueError("A product diagnostic requires a case")
    version = target[-3:]
    exchange = "mcm" if "exchange" in active else source.exchange
    if test == "slow":
        # Scale the forward and reverse rates equally. The imposed K fixes
        # the Z reverse rate from the already scaled beta reverse rate.
        exchange = "mcm_div5"
    background = "novelli" if "background" in active else source.background
    rows = ["&mechanism", " name='LIM2 controlled comparison', pathway='resolved', "
            f"exchange='{exchange}', hpcarp='{background}', photolysis='{background}'", "/"]
    for i, case in enumerate(CASES):
        def changed(group):
            return group in active or group + "_" + case in active
        alternate = "rcc" if version == "ucc" else "ucc"
        rate = alternate if test == "other_shift" else version
        ratio = alternate if test == "other_K" else version
        shift, anchor = source.shift, source.anchors[i]
        if changed("shift"):
            shift = ("lim1", rate)[i]
            anchor = (CASE_I_RATE, 9.37 if rate == "ucc" else 6.12)[i]
        if test == "off" and site in (None, case):
            anchor = 0.
        # When only the remaining exchange coefficients move to York, restore
        # the reference Z/beta ratio via k_minus_Z. The Tier-2 factor of five
        # cancels from the ratio. Native avoids roundoff in the endpoint.
        eq = "equilibrium='native'"
        if changed("equilibrium"):
            eq = CASE_I_EQ if i == 0 else f"equilibrium='{ratio}'"
        elif exchange != source.exchange and source.exchange != "mcm_div5":
            eq = f"equilibrium='{source.exchange}'"
        alpha = ALPHA[i] if changed("partition") else source.hpald[i]
        e = GAMMA5[i] if changed("epoxide") else 0.
        ha = .90 if test == "alpha90" and site == case else 1.
        hg = .10 if test == "gamma10" and site == case else 0.
        if test == "old_hpald" and site == case:
            # Net-yield contrast at fixed total capture and fixed *net* HPCE.
            # Only HPALD and di-HPCARP exchange probability. This is a
            # product constraint, not a second attribution to alpha capture.
            alpha = source.hpald[i]
            e = (1-ALPHA[i])*GAMMA5[i]/(1-alpha)
        strength = "" if anchor is None else f", k16_298_s={anchor}"
        rows.extend([f"&case_{case.lower()}", f" shift='{shift}'{strength}, {eq}",
                     f" capture_cm3_s={CAPTURE[i]}, alpha={alpha}, gamma={1-alpha:.12g}",
                     f" hpald_from_alpha={ha}, hpald_from_gamma={hg}, hpce_from_gamma={e}", "/"])
    return "\n".join(rows) + "\n"


def design():
    """Deduplicate identical namelists, retaining a map of every comparison."""
    models = {n: (MODELS / f"{n}.nml").read_text()
              for n in (*REFERENCES, *TARGETS, "m0", "m0_normalized")}
    # M0 suppresses the entire exchange graph and several 1,5 shifts. Restore
    # those reactions first with both 1,6 shifts held off for a separate test.
    models["no16_york"] = resolved("novelli_mcm", TARGETS[0], (), test="off")
    lookup = {}

    def add(key, body):
        name = "mix_" + sha256(body.encode()).hexdigest()[:16]
        if models.setdefault(name, body) != body:
            raise ValueError("Nonunique model key")
        lookup[key] = name

    for target in TARGETS:
        for reference in REFERENCES:
            for active in switches(reference):
                add((target, reference, active), resolved(reference, target, active))
            for site in CASES:
                add((target, reference, "old_hpald_" + site),
                    resolved(reference, target, groups(reference), test="old_hpald", site=site))
        for test in ("alpha90", "gamma10", "off"):
            for site in CASES:
                add((target, "control", test + "_" + site),
                    resolved("lim1", target, groups("lim1"), test=test, site=site))
        for test in ("other_shift", "other_K", "off", "slow"):
            add((target, "control", test), resolved("lim1", target, groups("lim1"), test=test))
    return models, lookup
