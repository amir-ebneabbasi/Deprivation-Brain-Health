"""
Make a small synthetic dataset to test dep.py. It contains no participant data.

Built-in pattern, so that the results can be checked:
  * vol_bankssts   mediates deprivation -> F10 (and deprivation -> the ABCD diagnosis)
  * vol_cuneus     not related to anything
  * G43            no mediation: it does not depend on deprivation or the brain
  * income         related to deprivation and F10, so it weakens their association

Run from the repository root:  python demo/make_demo.py
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

REGIONS = ["vol_bankssts", "vol_cuneus"]
ABCD_Y = "mh_p_ksads__demo__pres_dx"


def base_data(rng, n, x):
    """Covariates, deprivation and two brain regions."""
    d = pd.DataFrame({f"PC{i}": rng.normal(size=n) for i in range(1, 11)})
    d["sex"] = rng.integers(0, 2, n)
    d["age"] = rng.normal(size=n)
    d["age2"] = d["age"] ** 2
    d["sex_age"] = d["sex"] * d["age"]
    d["age2_sex"] = d["age2"] * d["sex"]

    for c in ["SurfaceHoles", "eTIV", "income", "education"]:
        d[c] = rng.normal(size=n)

    d[x] = -0.5 * d["income"] + rng.normal(size=n)
    d["vol_bankssts"] = -0.3 * d[x] + rng.normal(size=n)
    d["vol_cuneus"] = rng.normal(size=n)
    return d


def disease(rng, log_odds):
    """0/1 diagnosis from the log-odds."""
    return (rng.random(len(log_odds)) < 1 / (1 + np.exp(-log_odds))).astype(int)


def main():
    parser = argparse.ArgumentParser(description="Make synthetic data for the dep.py demo")
    parser.add_argument("--out-dir", type=Path, default=Path("demo_data"))
    parser.add_argument("--n", type=int, default=5000, help="participants per cohort")
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()
    rng = np.random.default_rng(args.seed)

    # UKB
    ukb = base_data(rng, args.n, "IMD")
    ukb["F10"] = disease(rng, -2.5 + 0.3 * ukb["IMD"] - 0.5 * ukb["vol_bankssts"] - 0.4 * ukb["income"])
    ukb["G43"] = disease(rng, np.full(args.n, -2.5))

    # ABCD: siblings share a family_id
    abcd = base_data(rng, args.n, "ADI")
    abcd["FD"], abcd["FD_max"] = rng.normal(size=args.n), rng.normal(size=args.n)
    abcd["family_id"] = rng.integers(0, int(args.n * 0.8), args.n)
    abcd[ABCD_Y] = disease(rng, -2.5 + 0.3 * abcd["ADI"] - 0.5 * abcd["vol_bankssts"])

    # Model lists
    lists = {
        "info_ukb.csv": [("IMD", m, y) for y in ["F10", "G43"] for m in REGIONS],
        "info_abcd.csv": [("ADI", m, ABCD_Y) for m in REGIONS],
        "info_ukb_total.csv": [("IMD", "F10")],
    }

    # Save
    args.out_dir.mkdir(parents=True, exist_ok=True)
    ukb.to_csv(args.out_dir / "data_ukb.csv", index=False)
    abcd.to_csv(args.out_dir / "data_abcd.csv", index=False)
    for name, rows in lists.items():
        columns = ["X", "Mediator", "Y"] if len(rows[0]) == 3 else ["X", "Y"]
        pd.DataFrame(rows, columns=columns).to_csv(args.out_dir / name, index=False)

    print(f"Saved 2 data files ({args.n} synthetic participants each) and 3 model lists to {args.out_dir}/")


if __name__ == "__main__":
    main()
