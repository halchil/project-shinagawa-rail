"""data/raw → data/processed。  使い方: uv run python scripts/preprocess.py"""
import sys

from shinagawa_rail.preprocessing import energy, wiod, worldbank

if __name__ == "__main__":  # Windows の ProcessPool に必須
    sys.stdout.reconfigure(encoding="utf-8")
    print(worldbank.run().drop(columns="label").to_string())
    print(energy.run().iloc[:, 1:].T.round(0)[["sec23", "secE", "sec27t28", "sec60", "secTOT", "FC_HH", "total"]].to_string())
    df = wiod.run()
    print(df.iso.nunique(), "countries;", df.groupby("iso").emp_k.sum().loc["JPN"], "k employed in JPN")
