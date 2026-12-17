"""Package the editable paper with just its typesetting inputs."""
from pathlib import Path
import re
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

ROOT = Path(__file__).resolve().parents[1]
PAPER = ROOT / "report"
FIGURES = (PAPER / "figures", ROOT / "results/study/plots", ROOT / "results/reports")


def inputs():
    """Only allow explicit TeX sources and vector plots in the paper archive."""
    for name in ("kiste.tex", "tables.tex"):
        yield name, PAPER / name
    source = (PAPER / "kiste.tex").read_text()
    names = re.findall(r"^\\plot(?:\[[.\d]+\])?\{([a-zA-Z0-9_]+)\}", source, flags=re.MULTILINE)
    if not names or len(names) != source.count("\n\\plot"):
        raise ValueError("Check the figure names in report/kiste.tex")
    for name in sorted(set(names)):
        matches = [p for d in FIGURES if (p := d / f"{name}.pdf").is_file() and not p.is_symlink()]
        if len(matches) != 1:
            raise ValueError(f"Expected one PDF for {name}. Found {matches}")
        yield "figures/" + matches[0].name, matches[0]


def pack(path):
    sources = list(inputs())
    with ZipFile(path, "w") as archive:
        for name, file in sources:
            entry = ZipInfo(name, date_time=(2026, 12, 17, 0, 0, 0))
            entry.external_attr = 0o100644 << 16
            archive.writestr(entry, file.read_bytes(), compress_type=ZIP_DEFLATED)
    print(f"Packaged the two LaTeX files and {len(sources)-2} vector plots in {path}")


if __name__ == "__main__":
    pack(PAPER / "kiste-latex.zip")
