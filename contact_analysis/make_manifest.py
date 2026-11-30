"""
STEP 8 -- the run manifest.

This is the piece that was missing the first time. The original contact
analysis left no record of which inputs produced which numbers, which is why
the measurements could not be re-derived. A script on its own does not close a
provenance gap; a script plus a manifest does.

It records, for one run of the contact pipeline:
  * every input file, with its SHA-256 digest and size
  * every prediction directory, with its file count and a combined digest
  * every output file in contact_analysis/, with its digest
  * the config values that define the analysis, read from compute_contacts.py
    itself rather than retyped here
  * package versions, the Python version, the platform, the git commit and
    the UTC timestamp

Run it AFTER compute_contacts.py, contact_statistics.py and
contact_sensitivity.py, so the outputs it hashes are the final ones.

Requires: numpy, scipy, biopython (the same environment as the analysis)

Outputs
  contact_analysis/run_manifest.json
"""

import hashlib
import json
import platform
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

import compute_contacts as cc


OUT_JSON = "contact_analysis/run_manifest.json"

# Output files expected from the three scripts. A missing one is recorded as
# absent rather than skipped silently, so an incomplete run is visible.
EXPECTED_OUTPUTS = [
    "contact_set_9NH7.csv",
    "contact_set_9NFU.csv",
    "contact_set_summary.csv",
    "contact_rows.csv",
    "contact_per_design.csv",
    "contact_summary.csv",
    "contact_statistics.csv",
    "contact_sensitivity.csv",
]

# The scripts themselves are hashed too: the manifest should pin the code that
# produced the numbers, not just the data.
SCRIPTS = [
    "compute_contacts.py",
    "contact_statistics.py",
    "contact_sensitivity.py",
    "make_manifest.py",
]


def sha256_file(path, chunk=1 << 20):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            block = f.read(chunk)
            if not block:
                break
            h.update(block)
    return h.hexdigest()


def describe_file(path):
    p = Path(path)
    if not p.exists():
        return {"path": str(path), "present": False}
    return {
        "path": str(path),
        "present": True,
        "bytes": p.stat().st_size,
        "sha256": sha256_file(p),
    }


def describe_directory(path, pattern="*.pdb"):
    """
    File count plus one combined digest over the sorted per-file digests.

    Hashing 100 predicted structures individually would bloat the manifest for
    no gain. A combined digest changes if any file changes, which is what the
    manifest needs to detect.
    """
    p = Path(path)
    if not p.is_dir():
        return {"path": str(path), "present": False}
    files = sorted(p.glob(pattern))
    combined = hashlib.sha256()
    for f in files:
        combined.update(f.name.encode())
        combined.update(sha256_file(f).encode())
    return {
        "path": str(path),
        "present": True,
        "n_files": len(files),
        "pattern": pattern,
        "combined_sha256": combined.hexdigest(),
    }


def package_versions():
    versions = {"python": sys.version.split()[0]}
    for name in ("numpy", "scipy", "pandas", "Bio"):
        try:
            mod = __import__(name)
            label = "biopython" if name == "Bio" else name
            versions[label] = getattr(mod, "__version__", "unknown")
        except ImportError:
            versions[name] = "not installed"
    return versions


def git_state():
    def run(*args):
        try:
            return subprocess.run(args, capture_output=True, text=True,
                                  timeout=10).stdout.strip() or None
        except Exception:
            return None
    return {
        "commit": run("git", "rev-parse", "HEAD"),
        "branch": run("git", "rev-parse", "--abbrev-ref", "HEAD"),
        "dirty": bool(run("git", "status", "--porcelain")),
    }


def main():
    out_dir = Path("contact_analysis")
    out_dir.mkdir(parents=True, exist_ok=True)

    manifest = {
        "analysis": "antigen-contact residue analysis (Stage A + Stage B)",
        "generated_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "purpose": (
            "Closes provenance gaps 2 and 3: the contact measurement code was "
            "never archived, and the 9NFU contact rows depended on a "
            "residue-mapping table that was never archived. Both are "
            "regenerated from the deposited structures by the scripts hashed "
            "below."
        ),

        "parameters": {
            "contact_cutoff_angstrom": cc.CONTACT_CUTOFF,
            "preservation_thresholds_angstrom": list(cc.PRESERVATION_THRESHOLDS),
            "primary_preservation_threshold_angstrom": cc.PRIMARY_THRESHOLD,
            "antigen_include_hetatm": cc.ANTIGEN_INCLUDE_HETATM,
            "near_miss_margin_angstrom": cc.NEAR_MISS_MARGIN,
            "backbone_atoms_for_fit": list(cc.BACKBONE_ATOMS),
            "domains": {k: {d: list(v) for d, v in val.items()}
                        for k, val in cc.DOMAINS.items()},
            "cdr_motifs": cc.CDR_MOTIFS,
            "designed_ranges_table_m1": cc.DESIGNED_RANGES,
            "antigen_chains": {k: list(v)
                               for k, v in cc.ANTIGEN_CHAINS.items()},
            "antibody_chains": cc.REFERENCE_CHAIN,
            "expected_contact_count": cc.EXPECTED_CONTACT_COUNT,
            "framework_qc": {
                "rmsd_outlier_angstrom": cc.FRAMEWORK_RMSD_OUTLIER,
                "rmsd_warn_angstrom": cc.FRAMEWORK_RMSD_WARN,
                "min_identity": cc.MIN_FRAMEWORK_IDENTITY,
                "min_framework_residues": cc.MIN_FRAMEWORK_RESIDUES,
            },
        },

        "inputs": {
            "reference_structures": [describe_file(p)
                                     for p in cc.REFERENCE_PDB.values()],
            "predictions": [describe_directory(d)
                            for method in cc.PREDICTIONS.values()
                            for d in method.values()],
        },

        "code": [describe_file(s) for s in SCRIPTS],
        "outputs": [describe_file(out_dir / name) for name in EXPECTED_OUTPUTS],

        "environment": package_versions(),
        "platform": {
            "system": platform.system(),
            "release": platform.release(),
            "machine": platform.machine(),
        },
        "git": git_state(),
    }

    with open(OUT_JSON, "w") as f:
        json.dump(manifest, f, indent=2, sort_keys=False)
        f.write("\n")

    n_in = sum(1 for d in manifest["inputs"]["reference_structures"]
               if d.get("present"))
    n_pred = sum(d.get("n_files", 0) for d in manifest["inputs"]["predictions"])
    n_out = sum(1 for d in manifest["outputs"] if d.get("present"))
    missing = [d["path"] for d in manifest["outputs"] if not d.get("present")]

    print(f"Manifest written to {OUT_JSON}")
    print(f"  reference structures hashed: {n_in}")
    print(f"  predicted structures hashed: {n_pred}")
    print(f"  scripts hashed: {sum(1 for d in manifest['code'] if d.get('present'))}")
    print(f"  outputs hashed: {n_out} of {len(EXPECTED_OUTPUTS)}")
    if missing:
        print("  MISSING outputs (run the analysis scripts first):")
        for m in missing:
            print(f"    {m}")
    if manifest["git"]["commit"] is None:
        print("  [WARN] no git commit recorded -- run this inside the repo")
    elif manifest["git"]["dirty"]:
        print("  [WARN] working tree is dirty. Commit first, then re-run, so "
              "the manifest pins a real commit.")
    return 0 if not missing else 1


if __name__ == "__main__":
    sys.exit(main())