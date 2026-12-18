"""Bundle the standard offline reports and the exact files from the recorded runs."""
import argparse
import json
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile

from study_report import ROOT, RUNS


def pack(root):
    root = root.resolve()
    reports = root/"reports"
    pages = [reports/name for name in ("chamber.pdf", "sensitivity.pdf", "all_scores.csv")]
    for name in ("comparisons.pdf", "delivery.pdf", "delivery.png", "python.pdf", "python.png",
                 "shift_exchange.csv", "shift_exchange.png", "shift_exchange.pdf",
                 "oh_regeneration.csv", "forcing_sensitivity.csv", "forcing_sensitivity.pdf", "forcing_sensitivity.png",
                 "lim1_sb4.csv", "bulk_rates.pdf", "bulk_rates.png", "peroxy_fates.csv", "channel_budget.csv",
                 "isomer_exposure.csv", "oh_difference.csv", "reaction_budget.csv",
                 "m3_diagnostics.pdf", "m3_case2_ucc.pdf", "m3_case2_rcc.pdf",
                 "m3_case2_ucc.png", "m3_case2_rcc.png",
                 "python_reference.csv", "python_reference.json", "python_comparison.csv"):
        if (reports/name).is_file():
            pages.append(reports/name)
    pages.extend(sorted(reports.glob("case_i_*.pdf")))
    pages.extend(sorted(reports.glob("case_i_*.png")))
    extra = [root/name for name in ("convergence.csv", "convergence_gamma5.csv", "reference_rates_all.csv", "bulk_rates.csv")
             if (root/name).is_file()]
    extra.extend(root/"effects"/name for name in ("models.csv", "models.zip", "runs.csv", "effects.csv",
                                                   "controls.csv", "interactions.csv", "chamber_grid.csv",
                                                   "m3_direct.csv", "m3_windows.csv", "case_i.csv", "case_i_m3.csv",
                                                   "case_i_windows.csv", "case_i_products.csv",
                                                   "previous_grid.csv", "previous_exposure.csv")
                 if (root/"effects"/name).is_file())
    files = [root/"README.md", *pages, *extra]
    for run in [*RUNS, "peroxy_fates", "nominal_sensitivity", "nominal_controls",
                "m3_case/study", "m3_case/logged", "m3_case/day18", "m3_case/day19"]:
        folder = root/run
        manifest = folder/"manifest.json"
        if not manifest.is_file():
            continue
        files.append(manifest)
        for rel in json.loads(manifest.read_text())["files"]:
            path = folder/rel
            if not path.resolve().is_relative_to(folder.resolve()):
                raise ValueError(f"Outside the run directory: {path}")
            files.append(path)
    for path in files:
        if not path.is_file() or not path.resolve().is_relative_to(root):
            raise ValueError(f"Missing or external file {path}. Run make campaign first.")
    # The compact book archive contains summaries and paired errors. The
    # full archive additionally contains measurements and derived forcing.
    small = [p for p in pages if p.suffix != ".png"]
    small.extend(extra)
    for name in ("scores.csv", "summary.csv", "formation.csv", "injection_scores.csv",
                 "sensitivity_scores.csv", "lim1/sensitivity.csv", "lim2/sensitivity.csv", "lim2_rcc/sensitivity.csv"):
        if (root/"study"/name).is_file():
            small.append(root/"study"/name)
    for name in ("assumptions/summary.csv", "nominal_controls/summary.csv", "nominal_controls/scores.csv",
                 "nominal_sensitivity/sensitivity_scores.csv", "nominal_sensitivity/lim1/sensitivity.csv",
                 "nominal_sensitivity/lim2/sensitivity.csv", "nominal_sensitivity/lim2_rcc/sensitivity.csv"):
        if root/name in files:
            small.append(root/name)
    # The manuscript describes the checked-in edition only. Do not mix it
    # into archives of experiments in a different output directory.
    paper = []
    if root == ROOT/"results":
        paper = [p for p in (ROOT/"report/kiste.pdf", ROOT/"report/kiste-latex.zip", ROOT/"report/lim2-explorer.html")
                 if p.is_file() and not p.is_symlink()]
    for name, members in [("kiste-reports", small), ("kiste-study", files)]:
        path = root/(name+".zip")
        with ZipFile(path, "w", compression=ZIP_DEFLATED) as z:
            for file in members:
                z.write(file, Path("results")/file.relative_to(root))
            for file in paper:
                z.write(file, file.relative_to(ROOT))
        print(f"Packaged {len(members)+len(paper)} files in {path}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT/"results")
    pack(parser.parse_args().out)
