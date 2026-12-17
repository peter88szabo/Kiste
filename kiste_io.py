"""SAPHIR EDF reader and input preparation for the Fortran Kiste box."""
from dataclasses import dataclass
import glob
import hashlib
from io import StringIO
from pathlib import Path
import re

import numpy as np
import pandas as pd
import yaml

# Order agrees with experiment_data.f90. Mixing ratios in ppbv except H2O (%).
MET = ["T", "P", "H2O", "DILUTION", "M_NO", "M_NO2", "M_O3", "SZA"]
PHOTO = ["JNO2", "JO1D", "JH2O2", "JHCHOR", "JHCHOM", "JCH3CHO", "JMACR",
         "JMVK", "JGLY_H2", "JGLY_HCHO", "JGLY_HO2"]
FIELDS = MET + PHOTO
COMPARISONS = {
    "OH_cm3": "OH_LIF", "HO2star_cm3": "HO2_LIF", "RO2star_cm3": "RO2_LIF",
    "kOH_s": "M_KOH", "ISOP_ppb": "M_C5H8_GCFID", "PRODUCT_ppb": "M_MVK_MACR_GCFID",
    "CO_delta_ppb": "M_CO_PIC",
}
EVENT_FIELDS = ["species", "start_s", "duration_s", "amount_ppb"]
SETTINGS = {"background_s": 0.0, "hono_cm3": 0.0, "hcho_ppb_h": 0.0,
            "hold_no": True, "hold_no2": True, "hold_o3": True, "hold_hono": True,
            "forcing_step_s": 60.0, "rtol": 1.e-5, "atol": 0.01, "method": 5}
CONFIG_KEYS = {"models", "species", "start_s", "end_s", "output_step_s", "events", "chamber",
               "constant", "edf", "roof_open_s", "roof_close_s", "ozone_start_s", "ozone_duration_s", "doses"}


def reject_extra(record, valid, section):
    unknown = set(record) - set(valid)
    if unknown:
        raise ValueError(f"Unknown {section} setting(s) {sorted(unknown)}")


def load_config(path):
    cfg = yaml.safe_load(Path(path).read_text())
    reject_extra(cfg, CONFIG_KEYS, "experiment")
    if ("constant" in cfg) == ("edf" in cfg):
        raise ValueError("Provide either an EDF or a constant environment")
    return cfg


def read_edf(path):
    """Keep the original sampling times and all gaps in the observations."""
    header, data = Path(path).read_text(encoding="latin1").split("&&&&&&", 1)
    columns = {int(i): s.strip() for i, s in re.findall(r"^COLUMN (\d+)=(.*)$", header, re.M)}
    names = [columns[i] for i in range(1, len(columns) + 1)]
    frame = pd.DataFrame(np.loadtxt(StringIO(data), ndmin=2), columns=names)
    if len(frame) < 2 or not frame.columns.is_unique:
        raise ValueError("EDF requires unique columns and at least two rows")
    # TIME counts UTC seconds since 2000-01-01. The 20 July experiment
    # spans one UTC day. Detect an accidental wrap across midnight.
    frame.insert(0, "time_s", frame.TIME % 86400)
    if not np.all(np.diff(frame.time_s) > 0):
        raise ValueError("EDF times must be strictly increasing within one UTC day")
    if not np.isfinite(frame[["time_s", *FIELDS]]).all().all():
        raise ValueError("Missing or non-finite chamber forcing in EDF")
    if not frame["T"].between(150, 400).all() or not frame["P"].between(500, 1200).all():
        raise ValueError("Check EDF units. Expected T in K and P in hPa")
    if not set(COMPARISONS.values()).issubset(frame.columns):
        raise ValueError("SAPHIR measurement columns missing")
    return frame


def inferred_dose(frame, anchor, background):
    """Replicate the Tier-2 OH-reactivity jump estimator in ppbv."""
    t, k = frame.time_s, frame.M_KOH
    if not t.iloc[0] <= anchor <= t.iloc[-1]:
        raise ValueError("Reactivity anchor outside the measurement window")
    if anchor == t.iloc[0]:
        before, after = background, k.iloc[0]
    else:
        before = k[t.between(anchor - 720, anchor - 180)].median()
        after = k[t.between(anchor + 180, anchor + 720)].max()
    if not np.isfinite(after - before) or after <= before:
        raise ValueError(f"No positive kOH jump at {anchor} s. Supply a dose in ppbv.")
    temp = np.interp(anchor, t, frame["T"])
    air = np.interp(anchor, t, frame["P"]) * 1.e-4 / (1.380649e-23 * temp)
    return (after - before) * 1.e9 / (2.70e-11 * np.exp(390. / temp) * air)


def species_name(value):
    if not isinstance(value, str) or not re.fullmatch(r"[a-zA-Z][a-zA-Z0-9_]{0,31}", value):
        raise ValueError(f'Invalid species {value!r}. Quote "NO" in YAML.')
    return value


def schedule(cfg, observations, settings):
    mode = cfg.get("doses", "logged")
    if mode not in ("logged", "tier2", "koh"):
        raise ValueError("Choose logged, koh or tier2 doses")
    rows = []
    for event in cfg.get("events", []):
        reject_extra(event, EVENT_FIELDS + ["anchor_s"], "event")
        sp = species_name(event["species"])
        start, duration, amount = (float(event[key]) for key in EVENT_FIELDS[1:])
        anchor = float(event.get("anchor_s", np.nan))
        dose = amount
        if mode != "logged" and "anchor_s" in event:
            if sp != "C5H8" or observations.empty:
                raise ValueError("An OH-reactivity anchor requires isoprene and a SAPHIR EDF")
            dose = inferred_dose(observations, anchor, settings["background_s"])
            if mode == "tier2":
                start, duration = anchor, 0.
        if not np.isfinite([start, duration, amount, dose]).all() or min(duration, amount, dose) < 0:
            raise ValueError("Non-finite or negative dose or duration")
        if start < cfg["start_s"] or start + duration > cfg["end_s"]:
            raise ValueError(f"Injection of {sp} is outside the experiment")
        rows.append([sp, start, duration, dose, amount, anchor])
    return pd.DataFrame(rows, columns=EVENT_FIELDS + ["nominal_ppb", "anchor_s"])


def forcing_table(cfg, obs, events):
    start, end, step = (float(cfg[key]) for key in ["start_s", "end_s", "output_step_s"])
    if not np.isfinite([start, end, step]).all() or start >= end or step <= 0:
        raise ValueError("Need a positive time range and output step")
    regular = np.arange(start, end, step)
    boundaries = [start, end, *events.start_s, *(events.start_s + events.duration_s)]
    if obs.empty:
        env = cfg["constant"]
        reject_extra(env, FIELDS, "constant environment")
        if not set(MET).issubset(env):
            raise ValueError(f"Missing environment fields {set(MET) - set(env)}")
        times = np.unique([*regular, *boundaries])
        values = {key: float(env.get(key, -1)) for key in FIELDS}
        frame = pd.DataFrame({"time_s": times, **values})
        frame["illuminated"] = (frame.SZA < 90).astype(int)
        frame["observed"] = np.isin(times, np.append(regular, end)).astype(int)
        return frame

    first, last = obs.time_s.iloc[[0, -1]]
    if start > first or end < last:
        raise ValueError("Include the full EDF window within start_s and end_s")
    opening, closing = cfg.get("roof_open_s", start), cfg.get("roof_close_s", end + 1.)
    if not opening <= first < closing:
        raise ValueError("Check the SAPHIR roof times against the EDF window")
    special = [opening, closing]
    ozone = cfg.get("ozone_start_s")
    if ozone is not None:
        duration = cfg["ozone_duration_s"]
        if duration <= 0 or ozone + duration > first:
            raise ValueError("Ozone spin-up must finish before the first EDF row")
        special.extend([ozone, ozone + duration])
    times = np.unique([*regular[(regular < first) | (regular > last)], *obs.time_s, *boundaries,
                       *(time for time in special if start <= time <= end)])
    # Outside the instrument window use nearest boundary values. The roof
    # gates the light separately in Fortran. Only original EDF times count.
    frame = pd.DataFrame({"time_s": times, **{
        field: np.interp(times, obs.time_s, obs[field]) for field in FIELDS}})
    if ozone is not None:
        ramp = np.clip((times - ozone) / duration, 0., 1.)
        frame["M_O3"] *= ramp
        # NOx before the first samples is unknown. Interpolate from zero
        # at roof opening, without adding an unlogged NO dose.
        if opening < first:
            for field in ["M_NO", "M_NO2"]:
                frame[field] *= np.clip((times - opening) / (first - opening), 0., 1.)
    frame["illuminated"] = ((times >= opening) & (times < closing)).astype(int)
    frame["observed"] = np.isin(times, obs.time_s).astype(int)
    return frame


@dataclass
class Inputs:
    forcing: pd.DataFrame
    observations: pd.DataFrame
    events: pd.DataFrame
    settings: dict
    species: list
    edf_sha256: str = ""

    @property
    def day(self):
        if self.observations.empty:
            return ""
        stamp = pd.to_datetime(self.observations.TIME.iloc[0], unit="s", origin="2000-01-01")
        return stamp.strftime("%d %B %Y")

    def write(self, folder, study=False):
        """Write a standalone, rerunnable set of Fortran inputs."""
        folder.mkdir(parents=True, exist_ok=True)
        for filename, rows in (("forcing.dat", self.forcing), ("events.dat", self.events[EVENT_FIELDS])):
            with (folder / filename).open("w") as stream:
                print(len(rows), file=stream)
                rows.to_csv(stream, sep=" ", index=False, header=False, float_format="%.16g")
        lines = ["&experiment"]
        for key, value in {**self.settings, "sensitivities": study}.items():
            if isinstance(value, bool):
                value = ".true." if value else ".false."
            lines.append(f" {key}={value}")
        if self.species == ["all"]:
            lines.append(" all_species=.true.")
        elif self.species:
            lines.append(" species=" + ", ".join(f"'{s}'" for s in self.species))
        (folder / "experiment.nml").write_text("\n".join(lines + ["/", ""]))


def prepare(cfg, config_dir, edf_override=None):
    raw = cfg.get("chamber", {})
    reject_extra(raw, SETTINGS, "chamber")
    settings = {**SETTINGS, **raw}
    for key, value in settings.items():
        default = SETTINGS[key]
        if isinstance(default, bool):
            if not isinstance(value, bool):
                raise ValueError(f"{key} must be true or false")
        elif type(default) is int:
            if type(value) is not int:
                raise ValueError(f"{key} must be an integer")
        else:
            settings[key] = float(value)
    obs, digest = pd.DataFrame(), ""
    if "edf" in cfg:
        paths = [Path(edf_override)] if edf_override else list(map(Path, glob.glob(
            str(Path(config_dir) / cfg["edf"]), recursive=True)))
        if len(paths) != 1:
            raise ValueError(f"Found {len(paths)} EDF files. Specify the low-NO file with --edf.")
        obs = read_edf(paths[0])
        digest = hashlib.sha256(paths[0].read_bytes()).hexdigest()
    elif edf_override:
        raise ValueError("An EDF override requires an EDF-based configuration")
    species = cfg.get("species", [])
    if not isinstance(species, list):
        raise ValueError("Supply species as a list of MCM names or [all]")
    events = schedule(cfg, obs, settings)
    forcing = forcing_table(cfg, obs, events)
    return Inputs(forcing, obs, events, settings, [species_name(sp) for sp in species], digest)


def comparison(model, data, obs):
    """One-to-one matching of measured rows. Negative values are retained."""
    rows = []
    if not obs.empty:
        aligned = data.set_index("time_s").loc[obs.time_s]
        for metric, column in COMPARISONS.items():
            measured = obs[column].to_numpy()
            valid = np.isfinite(measured)
            if not valid.any():
                continue
            y, fitted = measured[valid], aligned[metric].to_numpy()[valid]
            residual = fitted - y
            rows.append(dict(model=model, metric=metric, n=len(y), obs_mean=y.mean(),
                             model_mean=fitted.mean(), bias=residual.mean(), mae=np.abs(residual).mean(),
                             rmse=np.sqrt(np.mean(residual**2)),
                             nmae=np.abs(residual).mean()/np.abs(y).mean() if np.any(y) else np.nan,
                             correlation=np.corrcoef(fitted, y)[0, 1] if np.ptp(fitted) and np.ptp(y) else np.nan,
                             normalized_mean_bias=residual.mean()/y.mean() if y.mean() else np.nan,
                             ratio=fitted.mean()/y.mean() if y.mean() else np.nan))
    return rows


def sensitivity_scores(model, traces, baseline, obs):
    """Compare every perturbation to identical, instrument-specific samples."""
    identifiers = ["kind", "parameter", "reference_input", "trial_input", "side"]
    measured = baseline.loc[baseline.model == model].set_index("metric")
    results = []
    for key, trial in traces.groupby(identifiers, sort=False, dropna=False):
        if not np.array_equal(trial.time_s.to_numpy(), obs.time_s.to_numpy()):
            raise ValueError(f"{model} {key} has a different observation grid")
        if not np.isfinite(trial[list(COMPARISONS)].to_numpy()).all():
            raise ValueError(f"{model} {key} has a non-finite sensitivity signal")
        for row in comparison(model, trial, obs):
            ref = measured.loc[row["metric"]]
            if row["n"] != ref.n:
                raise ValueError(f"{model} {key} has a different measurement count")
            results.append({**dict(zip(identifiers, key)), **row,
                            "base_ratio": ref.ratio, "base_nmae": ref.nmae,
                            "base_rmse": ref.rmse, "delta_rmse": row["rmse"] - ref.rmse,
                            "delta_nmae_pp": 100 * (row["nmae"] - ref.nmae)})
    return results
