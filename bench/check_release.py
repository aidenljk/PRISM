"""Recompute the v0.5.0 release ratios from exported timings and moment summaries."""
import csv
import json
import math
from pathlib import Path
from statistics import median

BASE = Path(__file__).parent / "results" / "v0.5.0"
VIEWS = ("coast-113400", "ramp", "lake", "sea", "oblique")
JAR = "2cc27a17b9120e7a569bd146cb1c8f22e98a45bcea0eb465682eaf268cca3966"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_csv(name):
    with (BASE / name).open(encoding="utf-8", newline="") as file:
        return list(csv.DictReader(file))


def positive(value):
    x = float(value)
    require(math.isfinite(x) and x > 0, f"invalid measurement {value}")
    return x


def close(a, b, where):
    require(math.isclose(positive(a), positive(b), rel_tol=2e-10), f"{where}  {a} != {b}")


def time_ratio(pairs):
    return median(positive(r["gpu_ms_on"]) for r in pairs) / median(positive(r["gpu_ms_off"]) for r in pairs)


def main():
    report = json.loads((BASE / "measurements.json").read_text(encoding="utf-8"))
    pairs = read_csv("pairs.csv")
    moments = read_csv("moments.csv")
    require(report["release_jar_sha256"] == JAR, "release hash mismatch")
    require(set(report["views"]) == set(VIEWS), "unexpected views")
    require(len(set(report["seeds"])) == len(report["seeds"]) == 8, "expected eight seeds")
    require(len(pairs) == 40 and len(moments) == 10, "wrong number of records")
    print("View              T       V     T*V   Water  Colour   Frame range after dropping a pair")
    for view in VIEWS:
        group = [r for r in pairs if r["view"] == view]
        require(sorted(int(r["seed"]) for r in group) == sorted(report["seeds"]), view + " seeds")
        t = time_ratio(group)
        estimates = report["views"][view]["ratio"]
        for key, region in (("frame", "all"), ("water", "wet")):
            row, = [r for r in moments if r["view"] == view and r["region"] == region]
            pixels = int(row["pixels"])
            require(pixels == 1920 * 1080 if region == "all" else 0 < pixels < 1920 * 1080, view + " mask")
            v = positive(row["weighted_mean_variance_on"]) / positive(row["weighted_mean_variance_off"])
            close(v, estimates[key]["variance"], view + " " + key)
        work = {}
        for key in ("frame", "water", "colour"):
            obj = estimates[key]
            close(t, obj["time"], view + " GPU time")
            work[key] = t * positive(obj["variance"])
            close(work[key], obj["work"], view + " " + key + " work")
            omissions = []
            for drop in group:
                remaining = [x for x in group if x is not drop]
                omissions.append(time_ratio(remaining) * positive(drop[f"omit_{key}_variance_ratio"]))
            lo, hi = obj["loo"]
            close(min(omissions), lo, view + " " + key + " lower")
            close(max(omissions), hi, view + " " + key + " upper")
        lo, hi = estimates["frame"]["loo"]
        print(f"{view:14} {t:6.3f} {estimates['frame']['variance']:7.4f} {work['frame']:7.4f}"
              f" {work['water']:7.4f} {work['colour']:7.4f}   {lo:.4f} - {hi:.4f}")


if __name__ == "__main__":
    main()
