#!/usr/bin/env python3
"""Verify that the migrated Lean sources differ from the audited ones only in
their import lines.

The independently replayed review archives contain these modules under the
module root HubbardMoments.*. In this repository they live under
HubbardGraphTheorems.*, because the base library is consumed as the released
dependency hubbard-spectral-moments v1.1.0 and Lake attributes every
HubbardMoments.* module to that package. Namespaces and declaration names are
unchanged.

For every migrated file, this script:
  1. verifies each archive against its .sha256 sidecar;
  2. maps `import HubbardGraphTheorems.X` back to `import HubbardMoments.X`
     for the eleven migrated modules only;
  3. requires the result to be byte-identical to every archived copy of that
     file (both archives, where a file appears in both).

Usage, from the repository root: python3 -B checks/verify_lean_migration.py
"""
import hashlib
import re
import sys
import tarfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
NEW = ["Triangles", "TriangleTrace", "TriangleBijection", "TriangleCounts", "TriangleSector",
       "ExcessDoublon", "PairDisjointPaths", "PairPhysicalBridge", "PairProjectedIdentity",
       "PairCubicRemainder", "PairResidueVariational"]
AUDITS = ["TriangleAxiomAudit", "TriangleTraceAxiomAudit", "TriangleCountsAxiomAudit",
          "TriangleSectorAxiomAudit", "ExcessDoublonAxiomAudit", "PairDisjointPathsAxiomAudit",
          "PairPhysicalBridgeAxiomAudit", "PairProjectedIdentityAxiomAudit",
          "PairCubicRemainderAxiomAudit", "PairResidueVariationalAxiomAudit"]
ARCHIVES = {  # archive -> path prefix of the Lean tree inside it
    "results/weighted_triangle_review_v1.0_20261128.tar.gz": "lean/",
    "results/half_filling_cubic_review_v2_20261129.tar.gz": "hubbard-spectral-moments/lean/",
}
BACK = re.compile(r"^((?:public )?import )HubbardGraphTheorems\.(" + "|".join(NEW) + r")\b", re.M)


def sha(b):
    return hashlib.sha256(b).hexdigest()


def main():
    archived = {}
    for arc, prefix in ARCHIVES.items():
        path = ROOT / arc
        expected = (ROOT / (arc + ".sha256")).read_text().split()[0]
        if sha(path.read_bytes()) != expected:
            sys.exit(f"FAIL archive checksum: {arc}")
        with tarfile.open(path) as tar:
            for m in tar.getmembers():
                if m.isfile() and m.name.startswith(prefix) and m.name.endswith(".lean"):
                    rel = m.name[len(prefix):]
                    archived.setdefault(rel, []).append((arc, tar.extractfile(m).read()))
    pairs = [(f"lean/HubbardGraphTheorems/{n}.lean", f"HubbardMoments/{n}.lean") for n in NEW]
    pairs += [(f"lean/{a}.lean", f"{a}.lean") for a in AUDITS]
    failures, compared = 0, 0
    for new_rel, old_rel in pairs:
        text = (ROOT / new_rel).read_text()
        restored = BACK.sub(r"\1HubbardMoments.\2", text).encode()
        copies = archived.get(old_rel, [])
        if not copies:
            print(f"MISSING in archives: {old_rel}")
            failures += 1
            continue
        for arc, data in copies:
            compared += 1
            ok = restored == data
            failures += not ok
            print(f"{'OK  ' if ok else 'FAIL'} {new_rel}  vs  {Path(arc).name}:{old_rel}")
    print(f"{compared} comparisons over {len(pairs)} files; failures: {failures}")
    sys.exit(1 if failures else 0)


if __name__ == "__main__":
    main()
