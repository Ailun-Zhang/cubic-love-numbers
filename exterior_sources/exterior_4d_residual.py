"""Rerun supplied independent 4D checks without writing into input/.

Default: evaluate the exported real witness at three points. With --all-m,
solve the full level-four system for a deterministic rational sample instead.
"""
from argparse import ArgumentParser
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--all-m", action="store_true")
    options = parser.parse_args()
    root = Path(__file__).resolve().parent
    source = root.parent / "non_axisymmetric/implementation_b"
    with tempfile.TemporaryDirectory(prefix=".rn-residual-", dir=root) as folder:
        work = Path(folder).resolve()
        assert work.parent == root and work.name.startswith(".rn-residual-")
        if options.all_m:
            arguments = [str(source / "check_formula.py")]
        else:
            shutil.copyfile(source / "solution_examplenum.json", work / "solution_examplenum.json")
            arguments = [str(source / "verify_residual.py"), "examplenum"]
        result = subprocess.run(
            [sys.executable, "-B", *arguments],
            cwd=work, capture_output=True, text=True, check=True
        )
    if options.all_m:
        (root / "exterior_all_m.txt").write_text(result.stdout, encoding="utf-8")
        assert "formula reproduced exactly for all 18 components: True" in result.stdout
        print("PASS. All 18 rational angular coefficients agree. See exterior_all_m.txt")
        return
    result_path = root / "exterior_4d_residual.txt"
    result_path.write_text(result.stdout, encoding="utf-8")
    pairs = re.findall(r"Richardson limit = ([-.\d]+).* = ([-.\d]+)$",
                       result.stdout, flags=re.MULTILINE)
    assert len(pairs) == 3
    for calculated, expected in pairs:
        assert abs(float(calculated)-float(expected)) < 2e-10
        print(f"4D invariant: extrapolated {calculated}, predicted {expected}")
    assert result.stdout.count("WITHOUT the r^4 log r") == 3
    print(f"PASS. All component residuals, with and without the log, are in {result_path.name}")


if __name__ == "__main__":
    main()
