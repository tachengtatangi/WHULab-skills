#!/usr/bin/env python3
"""Verify one MSA JSON or final CIF per input protein, including job identities."""
import argparse
import sys
from pathlib import Path
from protein_inputs import check_msa, file_name, read_json


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input_dir", type=Path)
    parser.add_argument("output_dir", type=Path)
    parser.add_argument("kind", choices=["msa", "model"])
    args = parser.parse_args()
    expected = {}
    for path in sorted(args.input_dir.glob("*.json")):
        job = read_json(path)
        name = file_name(job["name"])
        if name in expected:
            raise ValueError("Duplicate input name: " + name)
        expected[name] = job
    if not expected:
        raise ValueError("No expected modeling jobs")
    observed = {}
    pattern = "*_data.json" if args.kind == "msa" else "*_model.cif"
    for path in sorted(args.output_dir.rglob(pattern)):
        if args.kind == "msa":
            job = read_json(path)
            check_msa(job, path)
            name = file_name(job["name"])
            if name not in expected or job["sequences"][0]["protein"]["sequence"] != expected[name]["sequences"][0]["protein"]["sequence"]:
                raise ValueError("Unexpected name or changed sequence: " + str(path))
        else:
            name = file_name(path.name[:-len("_model.cif")])
            if path.stat().st_size == 0:
                raise ValueError("Empty model: " + str(path))
        if name in observed:
            raise ValueError("Duplicate output for " + name + ": " + str(path))
        observed[name] = path
    missing = sorted(set(expected) - set(observed))
    extra = sorted(set(observed) - set(expected))
    print(f"{args.kind}: expected={len(expected)}, observed={len(observed)}", flush=True)
    if missing or extra:
        raise ValueError(f"Output mismatch. Missing: {missing}; unexpected: {extra}")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError) as error:
        sys.exit(str(error))
