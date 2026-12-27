"""
Run dep.py on the synthetic data, print the results and check them against the pattern built into the data.

Run from the repository root, after demo/make_demo.py:  python demo/run_demo.py
"""
import argparse
import subprocess
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent

BASE = [f"PC{i}" for i in range(1, 11)] + ["sex", "age", "age2", "sex_age", "age2_sex"]
BRAIN = BASE + ["SurfaceHoles", "eTIV", "income", "education"]

# name: (analysis, dataset, model list, data, other options)
RUNS = {
    "ukb_mediation": ("mediation", "ukb", "info_ukb.csv", "data_ukb.csv", ["--covariates", *BRAIN]),
    "abcd_mediation": ("mediation", "abcd", "info_abcd.csv", "data_abcd.csv",
                       ["--covariates", *BRAIN, "FD", "FD_max", "--cluster-col", "family_id"]),
    "ukb_total": ("total", "ukb", "info_ukb_total.csv", "data_ukb.csv",
                  ["--covariates", *BASE, "--extra-covariates", "income", "education"]),
}
SHOW = {
    "mediation": ["Mediator", "Y", "a", "b", "indirect", "indirect_ci_low", "indirect_ci_high", "indirect_p", "N_CASES"],
    "total": ["Y", "total", "total_p", "total_after_income", "attenuation_after_income", "attenuation_after_education",
              "N_CASES"],
}


def run(name, dep, data_dir):
    """Run dep.py once and return its results."""
    analysis, dataset, info, data, options = RUNS[name]
    out = data_dir / "results" / f"{name}.csv"
    out.unlink(missing_ok=True)

    command = [sys.executable, dep, "--analysis", analysis, "--dataset", dataset, "--data-dir", data_dir,
               "--info-file", info, "--data-file", data, "--output-file", out, *options,
               "--n-draws", "100000", "--min-cases", "50", "--seed", "1"]
    subprocess.run([str(c) for c in command], check=True, stdout=subprocess.DEVNULL)

    d = pd.read_csv(out)
    print(f"\n{name}")
    print(d[SHOW[analysis]].to_string(index=False, float_format="{:.2g}".format))
    return d


def main():
    parser = argparse.ArgumentParser(description="Run dep.py on the demo data")
    parser.add_argument("--dep", type=Path, default=ROOT / "dep.py", help="location of dep.py")
    parser.add_argument("--data-dir", type=Path, default=Path("demo_data"))
    args = parser.parse_args()

    if not args.dep.is_file():
        sys.exit(f"{args.dep} not found: give its location with --dep")
    if not (args.data_dir / "data_ukb.csv").is_file():
        sys.exit(f"No demo data in {args.data_dir}/: first run  python demo/make_demo.py")

    ukb, abcd, total = (run(name, args.dep, args.data_dir) for name in RUNS)

    # Compare with the pattern in the data
    f10 = ukb[ukb["Y"] == "F10"].set_index("Mediator")
    abcd = abcd.set_index("Mediator")
    total = total.set_index("Y")
    checks = {
        "All models ran without errors": all(d["error"].isna().all() for d in (ukb, abcd, total)),
        "UKB: vol_bankssts mediates deprivation -> F10": f10.loc["vol_bankssts", "indirect_ci_low"] > 0,
        "ABCD: vol_bankssts mediates deprivation -> diagnosis": abcd.loc["vol_bankssts", "indirect_ci_low"] > 0,
        "UKB: deprivation is associated with F10": total.loc["F10", "total_p"] < 0.05,
        "UKB: income weakens this association": total.loc["F10", "attenuation_after_income"] > 0,
    }
    print()
    for text, ok in checks.items():
        print(f"{'OK    ' if ok else 'FAILED'}  {text}")
    print(f"\nFull results: {args.data_dir / 'results'}/")
    sys.exit(0 if all(checks.values()) else 1)


if __name__ == "__main__":
    main()
