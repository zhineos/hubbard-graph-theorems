"""Verify saved continuation records without diagonalizing the molecular model."""

from hashlib import sha256
import json
from math import isclose, isfinite
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
DIR = ROOT / "ambient_cooling"
GUARD = 1e-8


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def lock(path):
    for row in path.read_text().splitlines():
        h, target = row.split("  ", 1)
        assert digest(ROOT / target) == h, target


def qualified(group):
    nodes = group["checks"]
    table = {row["lambda"]: row["min_gap_eV"] for row in nodes}
    assert len(nodes) == len(table)
    assert all(x in {i / 16 for i in range(17)} and isfinite(g) for x, g in table.items())
    j = group["kinetic_row_sum_eV"]
    assert isfinite(j) and j > 0
    used = set()

    def visit(a, b, depth):
        used.update((a, b))
        g = min(table[a], table[b])
        if g <= GUARD:
            return "Closed or unresolved separating gap"
        if g > j * (b - a) + GUARD:
            return None
        if depth == 4:
            return "Gap remains uncertified at dyadic depth cap"
        m = (a + b) / 2
        return visit(a, m, depth + 1) or visit(m, b, depth + 1)

    failure = visit(0., 1., 0)
    assert set(table) == used and failure == group["reason"]
    assert group["qualified"] == (failure is None)
    return failure is None


def verify():
    seal = DIR / "pair_doublon_group_registration.sha256"
    for p in (seal, DIR / "pair_spectra_dilute_registration.sha256",
              DIR / "pair_doublon_group_20261128.sha256"):
        lock(p)
    record = json.loads((DIR / "pair_doublon_group_20261128.json").read_text())
    assert record["registration_sha256"] == digest(seal)
    model = json.loads((ROOT / "manuscript/latex/frozen_model.json").read_text())
    u = model["U_eV"]
    rows = record["cases"]
    expected = [(label, multiplier) for label in ("quarter", "half")
                for multiplier in (1., 1.5, 2.)]
    assert [(row["filling"], row["ratio"]) for row in rows] == expected
    nb = nc = 0
    for row in rows:
        label, m = row["filling"], row["ratio"]
        assert row["U_eV"] == m * u and row["ground_rank"] > 0
        channels = row["channels"]
        assert set(channels) == {"plus", "minus"}
        for kind, c in channels.items():
            assert [g["q_final"] for g in c["groups"]] == [0, 1]
            total = c["total_per_site"]
            assert isfinite(total) and total > 0
            if m == 1.:
                parent = json.loads((DIR / f"pair_spectra_{label}_20261128.json").read_text())
                orig = next(x for x in parent["cases"] if x["shape"] == [2, 1]
                            and x["U_eV"] == u and x["arm"] == "nominal")
                assert isclose(total, orig["aggregate"][kind]["total_per_site"],
                               abs_tol=2e-9, rel_tol=0)
            qual = {g["q_final"] for g in c["groups"] if qualified(g)}
            nb += len(qual)
            missing = c["missing_group_blocks"]
            assert all(g["q_final"] not in qual and g["missing_weight"] > 0 for g in missing)
            if missing:
                assert all(c[key] is None for key in
                           ("group_per_site", "group_fraction", "uniform_group_q_sum"))
            else:
                weight = c["group_per_site"]
                assert 0 <= weight <= total + 1e-12
                assert isclose(c["group_fraction"], weight / total, abs_tol=1e-14, rel_tol=0)
                assert 0 <= c["uniform_group_q_sum"] <= c["uniform_total_q_sum"] + 1e-12
                nc += 1
        if label == "half":
            assert isclose(channels["plus"]["total_per_site"], channels["minus"]["total_per_site"],
                           abs_tol=1e-13, rel_tol=0)
    assert (nb, nc) == (18, 9)
    print("PASS: matching seals, 24 saved block decisions (18 qualified), 12 channel records.")


if __name__ == "__main__":
    verify()
