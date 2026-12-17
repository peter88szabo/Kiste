"""Use a matching source snapshot or run a local KPP installation."""
from hashlib import sha256
import os
from pathlib import Path
import shutil
import subprocess
import sys

from prepare_mechanism import ROOT, prepare

KERNEL_FILES = tuple(f"mcm_{part}.f90" for part in
                     "Precision Parameters Global Monitor Util Function JacobianSP Jacobian LinearAlgebra Rates".split())


def input_digest(folder):
    return sha256((folder / "chamber.eqn").read_bytes() + (folder / "mcm.kpp").read_bytes()).hexdigest()


def generate(folder):
    prepare(folder)
    snapshot = ROOT / "model/kpp_snapshot"
    marker = snapshot / "input.sha256"
    if marker.is_file() and marker.read_text().strip() == input_digest(folder):
        for file in KERNEL_FILES:
            shutil.copyfile(snapshot / file, folder / file)
        print("Using the bundled KPP 3.1.1 Fortran sources for this mechanism")
        return
    home = Path(os.environ["KPP_HOME"]).resolve()
    exe = home / "bin/kpp"
    if not exe.is_file():
        raise SystemExit("Set KPP_HOME to a KPP 3.1.1 installation, including bin/kpp, models, int and util.")
    env = dict(os.environ, KPP_HOME=str(home))
    cmd = [exe, "mcm.kpp"]
    result = subprocess.run(cmd, cwd=folder, env=env, capture_output=True, text=True)
    # Some archived KPP installs ship a flex-linked binary and the generated
    # scanner/parser C files, but no runtime libfl. A single-input scanner
    # terminates at EOF (the standard flex yywrap implementation).
    if "libfl.so" in result.stderr and (home / "src/lex.yy.c").is_file():
        print("libfl unavailable, compiling KPP from local scanner and C sources")
        src = home / "src"
        sources = "code code_c code_f77 code_f90 code_matlab debug gen kpp lex.yy scanner scanutil y.tab"
        local = folder / "kpp"
        subprocess.run(["cc", *(src / (s + ".c") for s in sources.split()),
                        "-x", "c", "-", "-o", local], check=True, input="int yywrap(void){return 1;}\n", text=True)
        result = subprocess.run([local, "mcm.kpp"], cwd=folder, env=env, capture_output=True, text=True)
    (folder / "kpp.log").write_text(result.stdout + result.stderr)
    if result.returncode or "successfully created" not in result.stdout:
        raise SystemExit(f"KPP failed. See {folder}/kpp.log\n{result.stderr[-1000:]}")
    print("Generated chamber kernel in", folder)


if __name__ == "__main__":
    generate(Path(sys.argv[1]).resolve())
