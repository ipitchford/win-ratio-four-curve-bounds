"""Optional upstream reproduction of data/risk_sets.csv and data/patient_exits.csv.

Requires rdata 1.1.0 (with pandas). Downloads the two rmt 1.0 data files from CRAN's
GitHub mirror and verifies their git blob identifiers.
"""
import argparse
import csv
import hashlib
import tempfile
from collections import Counter
from pathlib import Path
from urllib.request import urlopen

import rdata

ROOT = Path(__file__).resolve().parents[1]
SOURCES = {
    "colon": ("colon_lev", "910c660807a9444db30b10451b3faaafedcddfcc", "id", "rx", {0: 315, 1: 304}),
    "hfaction": ("hfaction", "45fb82175523d33e7033545a03f41c343425715c", "patid", "trt_ab", {0: 221, 1: 205}),
}


def risk_rows(case, source_dir, patients=None):
    name, blob, person, group, expected = SOURCES[case]
    source = source_dir / (name + ".rda")
    if not source.exists():
        url = "https://raw.githubusercontent.com/cran/rmt/master/data/" + source.name
        source.write_bytes(urlopen(url, timeout=60).read())
    data = source.read_bytes()
    if hashlib.sha1(b"blob " + str(len(data)).encode() + b"\0" + data).hexdigest() != blob:
        raise ValueError("rmt source content changed")
    records = rdata.read_rda(source)[name]
    arm_counts = Counter()
    exits = Counter()
    for _, patient in records.groupby(person, observed=True):
        if patient[group].nunique() != 1:
            raise ValueError("Inconsistent trial arm")
        group_value = patient[group].iloc[0]
        arm = int(group_value == "Lev+5FU") if case == "colon" else int(group_value)
        arm_counts[arm] += 1
        entries = []
        for t, s in zip(patient.time, patient.status):
            day = round(365.25 * t)
            if abs(t * 365.25 - day) > 1e-8 or s not in (0, 1, 2):
                raise ValueError("Unexpected time or event code")
            entries.append((day, int(s)))
        terminal = [(t, s) for t, s in entries if s != 1]
        if len(terminal) != 1 or max(t for t, _ in entries) != terminal[0][0]:
            raise ValueError("Each subject must have one last death or censoring record")
        os_day, os_code = terminal[0]
        first_day = min(t for t, _ in entries)
        first_event = any(s != 0 and t == first_day for t, s in entries)
        if patients is not None:
            patients.append((case, arm, os_day, int(os_code == 2), first_day, int(first_event)))
        exits[arm, os_day, "os", int(os_code == 2)] += 1
        exits[arm, first_day, "efs", int(first_event)] += 1
    if dict(arm_counts) != expected:
        raise ValueError("Unexpected group sizes")
    days = sorted({d for _, d, _, _ in exits})
    for arm in sorted(arm_counts):
        risk = dict.fromkeys(("os", "efs"), arm_counts[arm])
        for d in days:
            values = [case, arm, d]
            for endpoint in ("os", "efs"):
                censor = exits[arm, d, endpoint, 0]
                events = exits[arm, d, endpoint, 1]
                values.extend((risk[endpoint], events, censor))
                risk[endpoint] -= events + censor
            yield values
        if any(risk.values()):
            raise ValueError("Risk set did not close")


def main():
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--source-dir", type=Path, help="Existing or empty directory for upstream R files")
    args = arg.parse_args()
    with tempfile.TemporaryDirectory() as td:
        src = args.source_dir or Path(td)
        src.mkdir(parents=True, exist_ok=True)
        dest = ROOT / "data" / "risk_sets.csv"
        with dest.open("w", newline="") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(["case", "arm", "day", "os_risk", "os_events", "os_censored",
                             "efs_risk", "efs_events", "efs_censored"])
            patients = []
            for case in SOURCES:
                writer.writerows(risk_rows(case, src, patients))
        # One row per participant: day of death or censoring, death indicator,
        # day of first composite event or censoring, event indicator.
        with (ROOT / "data" / "patient_exits.csv").open("w", newline="") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(["case", "arm", "os_day", "death", "efs_day", "efs_event"])
            writer.writerows(sorted(patients))


if __name__ == "__main__":
    main()
