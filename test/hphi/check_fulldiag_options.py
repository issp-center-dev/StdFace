"""Check the HPhi generator's optional FullDiag keywords and their parsing."""
from pathlib import Path
import subprocess
import sys
import tempfile


root = Path(tempfile.mkdtemp(prefix="fulldiag-options-", dir=Path.cwd()))
generator = sys.argv[1:]
base = "model = Spin\nlattice = Chain\nL = 4\n2Sz = 0\nJ = 1\nmethod = FullDiag\n"


def check(label, entries, expected=None, error=None):
    case = root / label
    case.mkdir()
    (case / "stan.in").write_text(base + entries)
    run = subprocess.run([*generator, "stan.in"], cwd=case, text=True,
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=30)
    (case / "run.log").write_text(run.stdout)
    if error is not None:
        assert run.returncode != 0 and error.lower() in run.stdout.lower(), run.stdout
        return
    assert run.returncode == 0, run.stdout
    options = []
    for line in (case / "calcmod.def").read_text().splitlines():
        fields = line.split()
        if fields and fields[0] in ("Solver", "ExpecMode", "Scalapack", "NGPU"):
            key, value = fields
            options.append((key, int(value)))
    assert sorted(options) == sorted(expected), (label, options, expected)


check("defaults", "", [])
for name, maximum in (("Solver", 3), ("ExpecMode", 2)):
    for value in range(maximum + 1):
        check(f"{name}-{value}", f"{name} = {value}\n", [(name, value)])
    for i, bad in enumerate(("-1", str(maximum + 1), "1.5", "1x", "2147483647")):
        check(f"{name}-bad-{i}", f"{name} = {bad}\n", error=f"{name} must be an integer")
    check(f"{name}-duplicate", f"{name} = 0\n{name.lower()} = 1\n", error="duplicated")
check("legacy", "Scalapack = 1\nNGPU = 2\n", [("Scalapack", 1), ("NGPU", 2)])
check("explicit", "ExpecMode = 2\nNGPU = 0\nSolver = 3\nScalapack = 1\n",
      [("ExpecMode", 2), ("NGPU", 0), ("Solver", 3), ("Scalapack", 1)])
check("legacy-zero", "NGPU = 0\n", error="NGPU should be a positive integer")
