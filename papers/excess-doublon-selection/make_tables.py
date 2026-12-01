#!/usr/bin/env python3
"""Generate supplementary LaTeX tables from the recorded continuation and CDF reductions."""

import argparse
from hashlib import sha256
import json
from pathlib import Path


# Archived inputs keep their original relative paths under evidence/finite_density/.
ROOT = Path(__file__).resolve().parents[2] / "evidence" / "finite_density"


def checked(path, manifest):
    parent = ROOT / "ambient_cooling"
    entries = dict(reversed(r.split("  ", 1)) for r in (parent/manifest).read_text().splitlines())
    if sha256(path.read_bytes()).hexdigest() != entries[str(path.relative_to(ROOT))]:
        raise ValueError(f"Changed input: {path}")
    return json.loads(path.read_text())


def num(x, sci=False):
    if x is None:
        return r"\textemdash"
    if x == 0:
        return "$0$"
    if sci or abs(x) < .001:
        m, e = f"{x:.3e}".split("e")
        return rf"${m}\times 10^{{{int(e)}}}$"
    return f"${x:.5g}$"


def row(values):
    return " & ".join(values) + " \\\\\n"


def continuum(parent):
    path = parent / "pair_doublon_group_20261128.json"
    cases = checked(path, "pair_doublon_group_20261128.sha256")["cases"]
    block, channel = [], []
    for case in cases:
        u, label = f"{case['ratio']:g}", case["filling"].capitalize()
        for k, c in case["channels"].items():
            sense = "+" if k == "plus" else "-"
            group = c["group_per_site"]
            z = group is not None and group < 1e-28
            c_row = [label, u, f"${sense}$", num(c["total_per_site"]),
                     num(group), num(c["group_fraction"]), num(c["uniform_total_q_sum"]),
                     num(c["uniform_group_q_sum"]), "undef." if group is None else
                     "num. zero" if z else "qualified"]
            channel.append(row(c_row))
            for g in c["groups"]:
                edges = g.get("energy_edges_relative_eV")
                gap = min(v["min_gap_eV"] for v in g["checks"])
                b_row = [label, u, f"${sense}$", str(g["q_final"]),
                         f"$[{g['indices'][0]},{g['indices'][1]})$",
                         num(g["kinetic_row_sum_eV"]), num(gap), str(len(g["checks"])),
                         (r"$[" + ",".join(f"{t:.4f}" for t in edges) + r"]$") if edges else r"\textemdash",
                         num(g.get("mean_HF_slope_vs_final_ground")),
                         num(g.get("overlap_with_previous_U")),
                         "pass" if g["qualified"] else "depth cap"]
                block.append(row(b_row))
    if (len(channel), len(block)) != (12, 24):
        raise ValueError("Missing a continuation channel or block")
    return {"continuation_channels": channel, "continuation_blocks": block}


def windows(parent):
    lines = []
    for label, manifest in (("quarter","pair_spectra_dilute_20261128.sha256"),
                            ("half","pair_spectra_half_20261128.sha256")):
        source = ROOT / "reports" / f"molecular_pair_cumulative_{label}" / "window_reduction.json"
        if label == "half":
            reduction = checked(source, manifest)
        else:
            reduction = json.loads(source.read_text())
        p = parent / f"pair_spectra_{label}_20261128.json"
        evidence = checked(p, manifest)
        if reduction["spectra_sha256"] != evidence["spectra_sha256"]:
            raise ValueError("Window reduction points to different spectra")
        for c in reduction["cases"]:
            a, b = c["shape"]
            sign = "+" if c["operator"] == "plus" else "-"
            flags = [label.capitalize(), rf"${a}\times{b}$", c["arm"],
                     "$0$" if c["U_eV"] == 0 else "$U_*$", f"${sign}$"]
            v = [num(c["results"][t]["fraction_of_availability"])
                 for t in ("own", "nominal", "union", "intersection")]
            lines.append(row([*flags, num(c["ground_availability_per_site"]), *v]))
    return {"window_fractions": lines}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, required=True)
    out = ap.parse_args().out
    out.mkdir(parents=True, exist_ok=False)
    parent = ROOT / "ambient_cooling"
    for name, lines in (continuum(parent) | windows(parent)).items():
        with (out/f"{name}.tex").open("x") as fh:
            fh.writelines(lines)


if __name__ == "__main__":
    main()
