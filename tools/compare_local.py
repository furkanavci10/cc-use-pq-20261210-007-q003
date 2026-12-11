#!/usr/bin/env python3
"""Compare local-refinement reports against the independent uniform reference.

Parses the REPORT envelopes emitted by `thermal-handoff refine`/`resume` and the
plain text output of `thermal-refref`, then prints an error-vs-effective
-resolution table and enforces:
  * delivered level peak temperature error <= --peak-tol (default 0.25 K);
  * errors strictly decrease along the requested resolution ordering;
  * cumulative exposure stays close to the independent reference.

Standard library only; runs under the frozen task Python or system Python.
"""
import argparse
import sys


def parse_scenario_probes(path):
    names = []
    stages = []
    with open(path, "r", encoding="utf-8") as handle:
        for raw in handle:
            line = raw.split("#", 1)[0]
            tokens = line.split()
            if not tokens:
                continue
            if tokens[0] == "probe" and len(tokens) >= 2:
                names.append(tokens[1])
            elif tokens[0] == "stage" and len(tokens) >= 2:
                stages.append(tokens[1])
    return stages, names


def strip_envelope(text, kind):
    lines = text.splitlines()
    if not lines or not lines[0].startswith(kind + " 1 "):
        raise ValueError("not a %s envelope" % kind)
    return "\n".join(lines[1:]) + "\n"


def parse_report(path):
    with open(path, "r", encoding="utf-8") as handle:
        body = strip_envelope(handle.read(), "REPORT")
    data = {"probe": {}, "reading": {}, "grid_factor": None, "handoff": None,
            "cells": None}
    for line in body.splitlines():
        tok = line.split()
        if not tok:
            continue
        if tok[0] == "grid" and tok[1] == "hybrid":
            for i, word in enumerate(tok):
                if word == "factor" and i + 1 < len(tok):
                    data["grid_factor"] = int(tok[i + 1])
                if word == "hybrid_cells" and i + 1 < len(tok):
                    data["cells"] = int(tok[i + 1])
        elif tok[0] == "progress":
            # progress <completed> <total> <steps> [handoff <k>]
            for i, word in enumerate(tok):
                if word == "handoff" and i + 1 < len(tok):
                    data["handoff"] = int(tok[i + 1])
        elif tok[0] == "probe" and len(tok) >= 12:
            name = tok[1]
            data["probe"][name] = {
                "threshold": float(tok[2]), "limit": float(tok[3]),
                "final": float(tok[4]), "minimum": float(tok[5]),
                "peak": float(tok[6]), "above": float(tok[7]),
                "excess": float(tok[8]), "first": float(tok[9]),
                "last": float(tok[10]), "episodes": int(tok[11]),
            }
        elif tok[0] == "reading" and len(tok) >= 11:
            name, stage = tok[1], tok[2]
            data["reading"][(name, stage)] = {
                "temp": float(tok[3]), "minimum": float(tok[4]),
                "peak": float(tok[5]), "above": float(tok[6]),
                "excess": float(tok[7]), "first": float(tok[8]),
                "last": float(tok[9]), "episodes": int(tok[10]),
            }
    return data


def parse_ref(path, probe_names):
    with open(path, "r", encoding="utf-8") as handle:
        lines = handle.read().splitlines()
    ref = {"probe": {}, "stage": {}, "grid": None}
    for line in lines:
        tok = line.split()
        if not tok:
            continue
        if tok[0] == "grid" and len(tok) >= 7:
            ref["grid"] = {"nx": int(tok[1]), "ny": int(tok[2]),
                            "dx": float(tok[3]), "dy": float(tok[4]),
                            "steps": int(tok[6])}
        elif tok[0] == "probe" and len(tok) >= 11:
            name = tok[1]
            ref["probe"][name] = {
                "peak": float(tok[4]), "final": float(tok[5]),
                "above": float(tok[6]), "excess": float(tok[7]),
                "first": float(tok[8]), "last": float(tok[9]),
                "episodes": int(tok[10]),
            }
        elif tok[0] == "stage" and len(tok) >= 7:
            ordinal = int(tok[1])
            name = tok[2]
            groups = {}
            values = tok[6:]
            per = 4
            if len(values) >= per * len(probe_names):
                for i, pname in enumerate(probe_names):
                    g = values[i * per:(i + 1) * per]
                    groups[pname] = {"peak": float(g[0]), "final": float(g[1]),
                                     "above": float(g[2]), "excess": float(g[3])}
            ref["stage"][ordinal] = {"name": name, "groups": groups}
    return ref


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--scenario", required=True)
    ap.add_argument("--probe", required=True)
    ap.add_argument("--handoff", type=int, required=True,
                    help="number of stages in the coarse checkpoint")
    ap.add_argument("--ref", required=True, help="thermal-refref output")
    ap.add_argument("--level", action="append", default=[],
                    help="label=report.path, ordered coarse->fine")
    ap.add_argument("--delivered", default=None, help="label gated by peak tolerance")
    ap.add_argument("--peak-tol", type=float, default=0.25)
    ap.add_argument("--excess-rel-tol", type=float, default=0.10)
    ap.add_argument("--above-abs-tol", type=float, default=3.0)
    ap.add_argument("--out", default=None)
    args = ap.parse_args()

    stage_names, probe_names = parse_scenario_probes(args.scenario)
    if args.probe not in probe_names:
        raise SystemExit("probe %s not in scenario" % args.probe)
    ref = parse_ref(args.ref, probe_names)
    if args.probe not in ref["probe"]:
        raise SystemExit("reference has no probe %s" % args.probe)
    ref_probe = ref["probe"][args.probe]
    post_ordinals = set(range(args.handoff, len(stage_names)))
    ref_post_peak = max(
        ref["stage"][k]["groups"][args.probe]["peak"]
        for k in post_ordinals if k in ref["stage"]
        and args.probe in ref["stage"][k]["groups"])
    ref_post_above = sum(
        ref["stage"][k]["groups"][args.probe]["above"]
        for k in post_ordinals if k in ref["stage"]
        and args.probe in ref["stage"][k]["groups"])
    ref_post_excess = sum(
        ref["stage"][k]["groups"][args.probe]["excess"]
        for k in post_ordinals if k in ref["stage"]
        and args.probe in ref["stage"][k]["groups"])

    rows = []
    for spec in args.level:
        label, path = spec.split("=", 1)
        report = parse_report(path)
        if args.probe not in report["probe"]:
            raise SystemExit("report %s lacks probe %s" % (path, args.probe))
        rp = report["probe"][args.probe]
        post_readings = [
            report["reading"][(args.probe, stage_names[k])]
            for k in post_ordinals if (args.probe, stage_names[k]) in report["reading"]
        ]
        wf_post_peak = max((r["peak"] for r in post_readings), default=rp["peak"])
        wf_post_above = sum(r["above"] for r in post_readings)
        wf_post_excess = sum(r["excess"] for r in post_readings)
        rows.append({
            "label": label, "factor": report["grid_factor"], "cells": report["cells"],
            "peak": rp["peak"], "err": abs(rp["peak"] - ref_probe["peak"]),
            "post_peak": wf_post_peak, "post_err": abs(wf_post_peak - ref_post_peak),
            "above": rp["above"], "excess": rp["excess"],
            "post_above": wf_post_above, "post_excess": wf_post_excess,
        })

    lines = []
    lines.append("local-refinement convergence check for probe '%s'" % args.probe)
    if ref["grid"]:
        g = ref["grid"]
        lines.append("independent uniform reference: %dx%d (dx=%.6g m) steps=%d"
                     % (g["nx"], g["ny"], g["dx"], g["steps"]))
    lines.append("reference full peak=%.10f K  above=%.6f s  excess=%.6f K.s"
                 % (ref_probe["peak"], ref_probe["above"], ref_probe["excess"]))
    lines.append("reference post-handoff peak=%.10f K  post above=%.6f s  post excess=%.6f"
                 % (ref_post_peak, ref_post_above, ref_post_excess))
    header = ("%-8s %-7s %-9s %-14s %-10s %-12s %-12s %-12s" %
              ("level", "factor", "cells", "wf_peak_K", "err_K", "post_err_K",
               "wf_excess", "excess_rel"))
    lines.append(header)
    for r in rows:
        rel = abs(r["excess"] - ref_probe["excess"]) / max(1e-30, abs(ref_probe["excess"]))
        lines.append("%-8s %-7s %-9s %-14.10f %-10.3e %-12.3e %-12.6f %-12.3e" % (
            r["label"],
            ("r%d" % r["factor"]) if r["factor"] else "coarse",
            r["cells"] if r["cells"] is not None else "-",
            r["peak"], r["err"], r["post_err"], r["excess"], rel))
    table = "\n".join(lines)
    print(table)
    if args.out:
        with open(args.out, "w", encoding="utf-8") as handle:
            handle.write(table + "\n")

    failures = []
    delivered = args.delivered or (rows[-1]["label"] if rows else None)
    drow = next((r for r in rows if r["label"] == delivered), None)
    if drow is None:
        failures.append("delivered level %s not found" % delivered)
    else:
        if drow["err"] > args.peak_tol:
            failures.append("delivered peak error %.4f K > %.2f K"
                             % (drow["err"], args.peak_tol))
        rel_ex = abs(drow["excess"] - ref_probe["excess"]) / max(1e-30, abs(ref_probe["excess"]))
        if rel_ex > args.excess_rel_tol:
            failures.append("delivered excess relative error %.3f > %.3f"
                             % (rel_ex, args.excess_rel_tol))
        if abs(drow["above"] - ref_probe["above"]) > args.above_abs_tol:
            failures.append("delivered above-duration error %.3f s > %.1f s"
                             % (abs(drow["above"] - ref_probe["above"]), args.above_abs_tol))
    errs = [r["err"] for r in rows]
    if len(errs) >= 2 and not all(errs[i] > errs[i + 1] for i in range(len(errs) - 1)):
        failures.append("peak errors do not decrease monotonically: %s"
                         % " ".join("%.3e" % e for e in errs))
    if failures:
        print("CONVERGENCE CHECK FAILED:", file=sys.stderr)
        for f in failures:
            print("  - " + f, file=sys.stderr)
        return 1
    print("CONVERGENCE CHECK PASSED: delivered=%s peak_err=%.4f K (<= %.2f), "
          "errors decreasing across %s"
          % (delivered, drow["err"], args.peak_tol,
             " -> ".join(r["label"] for r in rows)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
