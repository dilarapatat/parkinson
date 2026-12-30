import csv
import hashlib
import io
import math
import sys
from pathlib import Path

VOLS = [
    ("Caudate nucleus", "NC_T"),
    ("Globus pallidus", "GP_T"),
    ("Putamen", "P_T"),
    ("Subthalamic nucleus", "NS_T"),
    ("Substantia nigra", "SN_T"),
    ("Brainstem", "BS"),
    ("SMA", "SMA_T"),
    ("Lateral ventricle", "LV_T"),
    ("Inferior lateral ventricle", "ILV_T"),
    ("Third ventricle", "3V_T"),
    ("Fourth ventricle", "4V_T"),
    ("Total GM", "TOTALGM"),
    ("Cortical GM", "CORTICALGM"),
    ("Subcortical GM", "SUBCORTICALGM"),
    ("Cerebellar GM", "CEREBELLARGM"),
    ("Total WM", "TOTALWM_DERIVED"),
    ("Cerebral WM", "CEREBRUMWM_T"),
    ("Cerebellar WM", "CEREBELLUMWM_T"),
    ("Whole brain", "BRAIN"),
]
ASYMS = [
    ("Caudate nucleus", "AsymetryNC"),
    ("Globus pallidus", "AsymetryGP"),
    ("Putamen", "AsymetryP"),
    ("Subthalamic nucleus", "AsymetryNS"),
    ("Substantia nigra", "AsymetrySN"),
    ("SMA", "Asymetry_SMA"),
    ("Lateral ventricle", "Asymetry_LV"),
    ("Inferior lateral ventricle", "AsymetryILV"),
    ("Cerebral GM", "AsymetryCEREBRUMGM"),
    ("Cerebellar GM", "AsymetryCEREBELLUMGM"),
    ("Cerebral WM", "AsymetyCEREBRUMWM"),
    ("Cerebellar WM", "AsymetryCEREBELLUMWM"),
    ("LI", "LI"),
]

fields = sorted(
    {
        "GROUP",
        "SEX",
        "AGE",
        "ICV",
        "FOG DEGREE",
        "CEREBRUMGM_L",
        "CEREBRUMGM_R",
        "CEREBRUMWM_L",
        "CEREBRUMWM_R",
    }
    | {k for _, k in VOLS + ASYMS if k not in ("LI", "TOTALWM_DERIVED")}
)

if not __debug__:
    raise RuntimeError("Run Python without -O so that model cross-checks are enabled.")

GROUPS_EXPECTED = (39, 39, 39)
ASYM_COLUMNS = {col for _, col in ASYMS if col != "LI"}
BASIC = {"GROUP", "AGE", "SEX", "ICV", "FOG DEGREE"}
PROFILE = [col for col in fields if col not in BASIC]


def read_number(row, field, index):
    try:
        x = float(row[field])
    except (ValueError, TypeError, KeyError) as exc:
        raise ValueError(
            f"Row {index}, {field}: missing or invalid. Check the source. No imputation."
        ) from exc
    if not math.isfinite(x):
        raise ValueError(f"Row {index}, {field}: non-finite value.")
    return x


def load(path=None):
    """Read a complete input for the published model specifications without repairing records."""
    if path is None and len(sys.argv) < 2:
        raise SystemExit("Supply one local CSV path. See README.md.")
    src = Path(path if path is not None else sys.argv[1])
    payload = src.read_bytes()
    reader = csv.DictReader(io.StringIO(payload.decode("utf-8-sig"), newline=""))
    columns = reader.fieldnames or []
    if len(set(columns)) != len(columns):
        raise ValueError("Duplicate column names.")
    missing = sorted(set(fields) - set(columns))
    if missing:
        raise ValueError("Missing required columns: " + ", ".join(missing))
    seen, participant_ids, rows = {}, set(), []
    for n, row in enumerate(reader, 2):
        if None in row or any(value is None for value in row.values()):
            raise ValueError(f"Row {n}: incorrect number of columns.")
        if "STUDY_ID" in columns:
            token = row["STUDY_ID"].strip()
            if not token or token in participant_ids:
                raise ValueError(f"Row {n}: missing or repeated study identifier.")
            participant_ids.add(token)
        r = {k: read_number(row, k, n) for k in fields if k != "FOG DEGREE"}
        if r["GROUP"] not in (1, 2, 3) or r["SEX"] not in (1, 2):
            raise ValueError(f"Row {n}: check group and sex coding.")
        if not 40 <= r["AGE"] <= 65:
            raise ValueError(f"Row {n}: age outside the documented inclusion range.")
        if r["ICV"] <= 0 or any(r[k] < 0 for k in PROFILE if k not in ASYM_COLUMNS):
            raise ValueError(f"Row {n}: check volume units or signs.")
        if any(abs(r[k]) > 200 for k in ASYM_COLUMNS):
            raise ValueError(f"Row {n}: check regional asymmetry units.")
        # Non-zero Ziegler scores need not indicate observed freezing.
        if r["GROUP"] == 1 or row["FOG DEGREE"].strip():
            score = read_number(row, "FOG DEGREE", n)
            if not score.is_integer() or not 0 <= score <= 36:
                raise ValueError(f"Row {n}: total Ziegler score must be an integer from 0 to 36.")
            r["FOG DEGREE"] = score
        profile = tuple(r[k] for k in PROFILE)
        if profile in seen:
            raise ValueError(
                f"Rows {seen[profile]} and {n}: repeated imaging profile. Review the source."
            )
        seen[profile] = n
        left = r["CEREBRUMGM_L"] + r["CEREBRUMWM_L"]
        right = r["CEREBRUMGM_R"] + r["CEREBRUMWM_R"]
        if left + right <= 0 or r["BRAIN"] < r["TOTALGM"]:
            raise ValueError(f"Row {n}: invalid denominator or whole-brain volume.")
        r["TOTALWM_DERIVED"] = r["BRAIN"] - r["TOTALGM"]
        r["LI"] = (left - right) / (left + right)
        r["synthetic_demo"] = "SYNTHETIC_DEMO" in columns
        if r["synthetic_demo"] and row["SYNTHETIC_DEMO"] != "1":
            raise ValueError("Do not mix synthetic and study records.")
        rows.append(r)
    sizes = tuple(sum(r["GROUP"] == g for r in rows) for g in (1, 2, 3))
    if sizes != GROUPS_EXPECTED:
        raise ValueError(
            f"Observed group counts {sizes}. Verify the source. Do not pad, resample or truncate."
        )
    return rows, hashlib.sha256(payload).hexdigest()
