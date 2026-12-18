"""Package the model files and a portable source tree. No EDF or binaries."""
from pathlib import Path
import subprocess
import sys
from zipfile import ZipFile, ZIP_DEFLATED

from generate import KERNEL_FILES, ROOT, input_digest


def bundle(build, out):
    out.mkdir(parents=True, exist_ok=True)
    exe = build / "kiste"
    models = sorted((ROOT / "models").glob("*.nml"))
    rows = []
    for model in models:
        lines = subprocess.check_output([exe, model], text=True).splitlines()
        if not rows:
            rows.append("model," + lines[0])
        rows.extend(model.stem + "," + line.replace(" ", "") for line in lines[1:])
    table = out / "reference_rates_all.csv"
    table.write_text("\n".join(rows) + "\n")
    species = sorted(subprocess.check_output([exe, "--list-species"], text=True).splitlines())
    with ZipFile(out / "kiste-models.zip", "w", compression=ZIP_DEFLATED) as z:
        for path in models + [ROOT / "models/README.md"]:
            z.write(path, path.relative_to(ROOT))
        z.write(table, table.name)
        z.writestr("species.txt", "\n".join(species) + "\n")
        for name in ("chemistry.md", "case_i.md"):
            z.write(ROOT / "docs" / name, "docs/" + name)
    sources = [ROOT / name for name in ("Makefile", "README.md", "LICENSE", ".gitignore",
                                         "requirements.txt", "kiste.py", "kiste_io.py", "kiste_report.py", "readm.md",
                                         "study_report.py")]
    for name in ("config", "docs", "model", "models", "plotting", "src", "tests", "tools"):
        sources += [file for file in sorted((ROOT / name).iterdir())
                    if file.is_file() and (file.suffix in (".kpp", ".eqn", ".f90", ".py", ".md", ".yaml", ".nml", ".html")
                                           or file.name == "Makefile_mcm")]
    with ZipFile(out / "kiste-source.zip", "w", compression=ZIP_DEFLATED) as z:
        for file in sources:
            z.write(file, Path("Kiste") / file.relative_to(ROOT))
        # Unmodified KPP output as Fortran source. The build rechecks the
        # input digest, so changes to the reaction graph trigger generation.
        for file in KERNEL_FILES:
            z.write(build / "gen" / file, "Kiste/model/kpp_snapshot/" + file)
        z.writestr("Kiste/model/kpp_snapshot/input.sha256", input_digest(build / "gen") + "\n")
    print(f"Packaged {len(models)} models, {len(species)} species and portable source in {out}")


if __name__ == "__main__":
    bundle(Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve())
