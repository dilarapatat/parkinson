import csv
import random

from input_data import fields

rng = random.Random(3102)
with open("synthetic.csv", "x", newline="", encoding="utf-8") as stream:
    out = csv.DictWriter(stream, fieldnames=fields + ["SYNTHETIC_DEMO"])
    out.writeheader()
    for g in (1, 2, 3):
        for j in range(39):
            row = {k: rng.uniform(1, 20) for k in fields}
            row.update(
                SYNTHETIC_DEMO=1,
                GROUP=g,
                SEX=rng.choice([1, 2]),
                AGE=rng.randint(40, 65),
                ICV=rng.uniform(1200, 1700),
                BRAIN=1100 + rng.random() * 60,
                TOTALGM=650 + rng.random() * 100,
            )
            row["FOG DEGREE"] = (
                rng.randint(1, 36) if g == 1 else (rng.randint(0, 2) if g == 2 else "")
            )
            out.writerow(row)
