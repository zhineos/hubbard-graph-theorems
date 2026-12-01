#!/usr/bin/env python3
"""Build a release of Weighted Triangle Identities or Excess-Doublon Spectral Selection from a clean commit.

Steps
  1. Export the committed tree with `git archive` (uncommitted changes never enter a release).
  2. Build the preprint, Supplemental Material and journal (REVTeX) editions in the export,
     with SOURCE_DATE_EPOCH fixed. Any LaTeX error, overfull box or undefined reference fails
     the build. `pdflatex -recorder` lists every file each run reads.
  3. Assemble the arXiv source bundle from exactly the files read by the preprint and
     supplement runs: wrappers, body, macros, style, figures, tables and the `.bbl` files
     (arXiv uses a `.bbl` named after the main `.tex` and then runs no BibTeX). Inputs outside
     the paper directory are copied in and their paths rewritten in the bundle copy only.
     The journal wrapper is left out, so arXiv sees exactly two top-level files, which sort
     main-before-supplement alphanumerically.
  4. Compile the bundle in isolation (pdflatex only, no BibTeX, no shell escape), require
     that it reads no file outside itself, and require the same extracted text as step 2.
  5. Write the package: the three PDFs, the arXiv tarball, a snapshot of the whole repository
     at the commit (evidence, checks, Lean, results), RELEASE.md and SHA256SUMS.

A release is "final" only when `\\releasedoi` in the paper's macros.tex holds a DOI;
otherwise RELEASE.md marks it as a candidate with a DOI placeholder.

Usage, from the repository root:
  python3 -B checks/build_paper_release.py --paper excess-doublon-selection --tag v1.0.0 \
      --out dist/excess-doublon-selection-v1.0.0
Requires git, pdflatex, bibtex, pdfinfo and pdftotext on PATH.
"""
import argparse
import hashlib
import os
import re
import shutil
import subprocess
import tarfile
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
EPOCH = "1795906800"
PAPERS = {
    "weighted-triangles": {"title": "Weighted Triangle Identities", "dir": "papers/weighted-triangles", "main": "weighted_triangles", "supp": "weighted_triangles_supplement",
          "journal": "weighted_triangles_prb", "bibtex": True, "rewrites": []},
    "excess-doublon-selection": {"title": "Excess-Doublon Spectral Selection", "dir": "papers/excess-doublon-selection", "main": "spectral_selection_cubic", "supp": "spectral_selection_supplement",
            "journal": "spectral_selection_cubic_prb", "bibtex": False,
            # The supplement's CDF figures live in evidence/; the bundle carries copies.
            "rewrites": [("spectral_selection_supplement.tex",
                          "{../../evidence/finite_density/reports/molecular_pair_cumulative_#1/cumulative_#2.png}",
                          "{figures/cdf_#1_#2.png}",
                          {f"figures/cdf_{f}_{c}.png":
                           f"../../evidence/finite_density/reports/molecular_pair_cumulative_{f}/cumulative_{c}.png"
                           for f in ("quarter", "half") for c in ("plus", "minus")})]},
}


def run(cmd, cwd, env=None, check=True):
    return subprocess.run(cmd, cwd=cwd, env=env, check=check, capture_output=True, text=True)


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def tex_env():
    env = dict(os.environ, SOURCE_DATE_EPOCH=EPOCH, FORCE_SOURCE_DATE="1", BIBINPUTS=".:..:")
    return env


def latex(paper_dir, job, bibtex, build=".build"):
    """Build one document; return (pdf path, set of input files read)."""
    env, out = tex_env(), paper_dir / build
    out.mkdir(exist_ok=True)
    cmd = ["pdflatex", "-interaction=nonstopmode", "-halt-on-error", "-no-shell-escape",
           "-recorder", f"-output-directory={build}", f"{job}.tex"]
    run(cmd, paper_dir, env, check=False)
    if bibtex:
        run(["bibtex", job], out, env, check=False)
    for _ in range(2):
        run(cmd, paper_dir, env, check=False)
    log = (out / f"{job}.log").read_text(errors="replace")
    errors = [line for line in log.splitlines() if line.startswith("!")]
    overfull = log.count("Overfull")
    undefined = len(re.findall(r"undefined", log))
    if errors or overfull or undefined or not (out / f"{job}.pdf").exists():
        raise RuntimeError(f"{job}: errors={errors[:3]} overfull={overfull} undefined={undefined}")
    inputs = set()
    for line in (out / f"{job}.fls").read_text().splitlines():
        if line.startswith("INPUT "):
            p = Path(line[6:])
            p = (paper_dir / p) if not p.is_absolute() else p
            inputs.add(p.resolve())
    return out / f"{job}.pdf", inputs


def pages(pdf):
    info = run(["pdfinfo", str(pdf)], pdf.parent).stdout
    return int(re.search(r"^Pages:\s+(\d+)", info, re.M).group(1))


def text(pdf):
    return run(["pdftotext", str(pdf), "-"], pdf.parent).stdout


def doi_status(paper_dir):
    m = re.search(r"^\\newcommand\{\\releasedoi\}\{(.*)\}\s*$", (paper_dir / "macros.tex").read_text(), re.M)
    value = m.group(1) if m else ""
    doi = re.search(r"10\.\d{4,9}/[^\s{}]+", value)
    return (f"doi:{doi.group(0)}" if doi else value), bool(doi)


def make_bundle(cfg, export, paper_dir, inputs, bundle):
    """Copy every file the preprint and supplement runs read from the export into the bundle."""
    export = export.resolve()
    rewrites = {name: (old, new, copies) for name, old, new, copies in cfg["rewrites"]}
    outside = {}
    for p in sorted(inputs):
        if export not in p.parents:
            continue                                   # TeX distribution file
        if paper_dir.resolve() in p.parents:
            rel = p.relative_to(paper_dir.resolve())
            if rel.parts[0] == ".build":
                continue                               # aux files are regenerated
            (bundle / rel).parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(p, bundle / rel)
        else:
            outside[p] = True
    for name, (old, new, copies) in rewrites.items():
        t = (bundle / name).read_text()
        if t.count(old) != 1:
            raise RuntimeError(f"rewrite target not found exactly once in {name}")
        (bundle / name).write_text(t.replace(old, new))
        for dst, src in copies.items():
            s = (paper_dir / src).resolve()
            outside.pop(s, None)
            (bundle / dst).parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(s, bundle / dst)
    if outside:
        raise RuntimeError(f"inputs outside the paper directory without a rewrite: {sorted(outside)}")
    if cfg["bibtex"]:
        for job in (cfg["main"], cfg["supp"]):
            bbl = paper_dir / ".build" / f"{job}.bbl"
            if bbl.exists():
                shutil.copy2(bbl, bundle / f"{job}.bbl")
    # Only the preprint and supplement are top-level documents in the bundle.
    tops = sorted(p.name for p in bundle.glob("*.tex") if "\\documentclass" in p.read_text())
    if tops != sorted([f"{cfg['main']}.tex", f"{cfg['supp']}.tex"]):
        raise RuntimeError(f"unexpected top-level files in bundle: {tops}")


def tar_dir(src, dst, arcname):
    def clean(info):
        info.uid = info.gid = 0
        info.uname = info.gname = ""
        info.mtime = int(EPOCH)
        return info
    with tarfile.open(dst, "w:gz") as tf:
        for p in sorted(src.rglob("*")):
            rel = p.relative_to(src)
            tf.add(p, arcname=str(Path(arcname) / rel) if arcname else str(rel), recursive=False, filter=clean)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--paper", choices=sorted(PAPERS), required=True)
    ap.add_argument("--tag", required=True, help="e.g. rc1 or v1.0.0")
    ap.add_argument("--commit", default="HEAD")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    cfg = PAPERS[args.paper]
    out = args.out.resolve()
    if out.exists():
        raise SystemExit(f"{out} exists; choose a fresh directory")
    commit = run(["git", "rev-parse", args.commit], ROOT).stdout.strip()
    dirty = bool(run(["git", "status", "--porcelain"], ROOT).stdout.strip())
    name = f"{args.paper}-{args.tag}"
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        export = tmp / "export"
        export.mkdir()
        archive = tmp / "repo.tar"
        with archive.open("wb") as fh:
            subprocess.run(["git", "archive", "--format=tar", commit], cwd=ROOT, stdout=fh, check=True)
        with tarfile.open(archive) as tf:
            tf.extractall(export, filter="data")
        paper_dir = export / cfg["dir"]
        # 2. full builds
        built, inputs = {}, set()
        for job in (cfg["main"], cfg["supp"], cfg["journal"]):
            pdf, read = latex(paper_dir, job, cfg["bibtex"])
            built[job] = pdf
            if job != cfg["journal"]:
                inputs |= read
        # 3. arXiv bundle
        bundle = tmp / "bundle" / name
        bundle.mkdir(parents=True)
        make_bundle(cfg, export, paper_dir, inputs, bundle)
        # 4. isolated compile of the bundle: pdflatex only
        iso = tmp / "iso"
        shutil.copytree(bundle, iso)
        for job in (cfg["main"], cfg["supp"]):
            pdf, read = latex(iso, job, bibtex=False, build=".")
            stray = [p for p in read if tmp.resolve() in p.parents and iso.resolve() not in p.parents]
            if stray:
                raise RuntimeError(f"bundle reads files outside itself: {stray}")
            if text(pdf) != text(built[job]):
                raise RuntimeError(f"bundle text differs from the full build: {job}")
        # 5. package
        out.mkdir(parents=True)
        for job, pdf in built.items():
            shutil.copy2(pdf, out / f"{job}.pdf")
        tar_dir(bundle, out / f"{name}-arxiv.tar.gz", "")   # arXiv: top-level files at the archive root
        snap = out / f"hubbard-graph-theorems-{commit[:12]}.tar.gz"
        with snap.open("wb") as fh:
            subprocess.run(["git", "archive", "--format=tar.gz", f"--prefix=hubbard-graph-theorems-{commit[:12]}/",
                            commit], cwd=ROOT, stdout=fh, check=True)
        doi, final = doi_status(paper_dir)
        files = sorted(p.name for p in out.iterdir())
        rows = "\n".join(f"| `{f}` | {pages(out / f) if f.endswith('.pdf') else ''} | `{sha256(out / f)}` |"
                         for f in files)
        bundle_files = "\n".join(f"- `{p.relative_to(bundle)}`" for p in sorted(bundle.rglob("*")) if p.is_file())
        (out / "RELEASE.md").write_text(f"""# {cfg['title']} — {args.tag}

- **Source commit:** `{commit}`{' (the working tree had uncommitted changes, which are not included)' if dirty else ''}
- **Status:** {'final: ' + doi if final else 'release candidate. The persistent identifier is still the placeholder `' + doi + '`; the final release differs only in that macro and the PDFs rebuilt from it'}
- **Build:** a clean `git archive` export, `SOURCE_DATE_EPOCH={EPOCH}`. No LaTeX errors, overfull boxes or undefined references in any edition.
- **arXiv bundle:** compiled in isolation with pdflatex only (no BibTeX, no shell escape). It reads no file outside itself, and its text is identical to the full build. The top-level files are `{cfg['main']}.tex` and `{cfg['supp']}.tex`, which arXiv assembles in that (alphanumeric) order; select both as top-level files if asked.

| File | Pages | SHA-256 |
|---|---|---|
{rows}

The repository snapshot holds the evidence, checks, Lean sources and recorded results; `EVIDENCE.md` inside it maps every statement to its record and reproduction command.

## Files in the arXiv bundle

{bundle_files}
""")
        sums = "".join(f"{sha256(out / f)}  {f}\n" for f in sorted(p.name for p in out.iterdir()))
        (out / "SHA256SUMS").write_text(sums)
    print(f"{name}: commit {commit[:12]}, {'final' if final else 'candidate (DOI placeholder)'} -> {out}")


if __name__ == "__main__":
    main()
