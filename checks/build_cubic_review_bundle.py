#!/usr/bin/env python3
"""Build a deterministic, allowlisted local archive for Paper III review."""

import argparse
import gzip
import hashlib
import io
from pathlib import Path
import re
import tarfile


ROOT = Path(__file__).resolve().parents[2]
MATH = "hubbard-spectral-moments"
STRUCT = "structure-to-hamiltonian-validation"
EDITORIAL = "manuscript/followups/spectral_selection"
FIGURES = "docs/figures/publication"


def sha(data):
    return hashlib.sha256(data).hexdigest()


def payload():
    files = {}

    def add(repo, path):
        p = Path(repo) / path
        assert not p.is_absolute() and ".." not in p.parts
        key = p.as_posix()
        q = ROOT / p
        assert q.resolve().is_relative_to(ROOT / repo) and q.is_file() and not q.is_symlink()
        content = q.read_bytes()
        files[key] = content
        return content

    def include_manifest(repo, path, base=""):
        raw = add(repo, path)
        for line in raw.decode().splitlines():
            expected, path = line.split(maxsplit=1)
            assert sha(add(repo, Path(base) / path)) == expected, path
        return len(raw.splitlines())

    assert include_manifest(STRUCT, f"{EDITORIAL}/editorial/editorial.sha256") == 11
    assert sum(include_manifest(STRUCT, f"{FIGURES}/F{i}_story.sha256", FIGURES)
               for i in range(1, 6)) == 15
    assert include_manifest(STRUCT, f"{FIGURES}/F3_cubic.sha256", FIGURES) == 3
    include_manifest(MATH, "docs/half_filling_spectral_selection_v1.0.sha256")
    for path in (
        "docs/half_filling_cubic_review_replay.md",
        "docs/half_filling_pair_cubic_strengthening.md",
        "docs/half_filling_pair_cubic_prior_art.md",
        "docs/half_filling_cubic_control_registration.md",
        "docs/half_filling_cubic_control_results.md",
        "docs/half_filling_cubic_witness_supplement.md",
        "docs/half_filling_cubic_independent_review_20261129.md",
        "checks/pair_disjoint_cubic.py",
        "checks/review_pair_cubic_recurrence.py",
        "checks/half_filling_cubic_control.py",
        "checks/build_cubic_review_bundle.py",
        "results/pair_disjoint_cubic_20261129.json",
        "results/half_filling_cubic_control_20261129.json",
    ):
        add(MATH, path)
    for name in ("README.md", "spectral_selection_cubic.tex", "spectral_selection_cubic.pdf"):
        add(STRUCT, f"{EDITORIAL}/editorial_cubic/{name}")
    add(STRUCT, "docs/figures/plot_cubic_selection.py")
    add(STRUCT, f"{FIGURES}/README.md")
    # Recursively include only project imports. Mathlib and the toolchain
    # remain external dependencies pinned by the original manifests.
    pending = ["PairProjectedIdentityAxiomAudit", "PairCubicRemainderAxiomAudit",
               "PairDisjointPathsAxiomAudit", "PairPhysicalBridgeAxiomAudit",
               "ExcessDoublonAxiomAudit", "PairResidueVariationalAxiomAudit"]
    seen = set()
    while pending:
        module = pending.pop()
        if module not in seen:
            seen.add(module)
            content = add(MATH, "lean/" + module.replace(".", "/") + ".lean").decode()
            pending.extend(re.findall(r"^(?:public )?import (HubbardMoments\.[\w.]+)\b",
                                      content, re.MULTILINE))
    files["START_HERE.md"] = (
        "# Paper III — local review bundle\n\n"
        "Read the [review and replay guide]"
        "(hubbard-spectral-moments/docs/half_filling_cubic_review_replay.md).\n"
    ).encode()
    files["BUNDLE.sha256"] = "".join(f"{sha(data)}  {name}\n" for name, data
                                    in sorted(files.items())).encode()
    return files


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", required=True, type=Path)
    out = ap.parse_args().out
    files = payload()
    with out.open("xb") as file, gzip.GzipFile(filename="", mode="wb", fileobj=file, mtime=0) as gz:
        with tarfile.open(fileobj=gz, mode="w", format=tarfile.USTAR_FORMAT) as tar:
            for name, data in sorted(files.items()):
                info = tarfile.TarInfo(name)
                info.size, info.mode = len(data), 0o644
                tar.addfile(info, io.BytesIO(data))
    print(f"{len(files)} files; SHA-256 {sha(out.read_bytes())}  {out.name}")


if __name__ == "__main__":
    main()
