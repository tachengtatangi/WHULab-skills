#!/usr/bin/env python3
"""Use SeqKit to inspect FASTA; prepare single-protein AlphaFold3 inputs."""
import argparse
import gzip
import json
import re
import shlex
import subprocess
import sys
from pathlib import Path

SEQKIT = "/data/jhh/miniconda2/envs/hgt/bin/seqkit"


def file_name(name):
    # Compare both older lowercase and newer case-preserving AF3 output names.
    name = re.sub(r"[^a-z0-9_-]", "", name.lower().replace(" ", "_"))
    if not name:
        raise ValueError("Header has no usable filename characters: " + repr(name))
    return name


def read_fasta(path):
    command = [SEQKIT, "fx2tab", "--no-qual", "--seq-type", "protein", str(path)]
    print("Command: " + shlex.join(command), flush=True)
    result = subprocess.run(command, check=True, text=True, capture_output=True)
    records = [line.split("\t") for line in result.stdout.splitlines()]
    print("FASTA records: " + str(len(records)), flush=True)
    if not records:
        raise ValueError("FASTA contains no sequences")
    headers, filenames = set(), set()
    proteins = []
    for row in records:
        if len(row) != 2:
            raise ValueError("FASTA header contains tabs or input is not FASTA")
        header, sequence = row
        if header in headers:
            raise ValueError("Duplicate FASTA header: " + header)
        filename = file_name(header)
        if filename in filenames:
            raise ValueError("Headers collide after filename normalization: " + header)
        sequence = sequence.upper()
        if not sequence or re.search(r"[^ACDEFGHIKLMNPQRSTVWYBXZJUO]", sequence):
            raise ValueError("Empty sequence or invalid amino acids (including gaps/stops): " + header)
        headers.add(header)
        filenames.add(filename)
        proteins.append((header, sequence))
    return proteins


def read_json(path):
    with Path(path).open() as handle:
        job = json.load(handle)
    if not isinstance(job, dict) or job.get("dialect") != "alphafold3":
        raise ValueError("Not an AlphaFold3 JSON: " + str(path))
    if not isinstance(job.get("name"), str) or not job["name"].strip():
        raise ValueError("Missing job name: " + str(path))
    entries = job.get("sequences", [])
    if len(entries) != 1 or "protein" not in entries[0]:
        raise ValueError("Expected one protein per modeling job: " + str(path))
    protein = entries[0]["protein"]
    chain_ids = protein.get("id")
    if not isinstance(chain_ids, str) and not (isinstance(chain_ids, list) and len(chain_ids) == 1):
        raise ValueError("Expected one protein chain: " + str(path))
    if not protein.get("sequence") or not job.get("modelSeeds") or not job.get("version"):
        raise ValueError("Missing sequence, seeds or JSON version: " + str(path))
    return job


def embed_paths(value, source_dir):
    # External MSA/template paths must remain valid after copying into Docker.
    if isinstance(value, dict):
        for key in list(value):
            if key in {"unpairedMsaPath", "pairedMsaPath", "mmcifPath", "userCCDPath"}:
                if value[key] is None:
                    continue
                if value.get(key[:-4]) is not None:
                    raise ValueError("Both inline content and external path supplied: " + key)
                path = Path(value.pop(key))
                if not path.is_absolute():
                    path = source_dir / path
                opener = gzip.open if path.suffix == ".gz" else open
                with opener(path, "rt") as handle:
                    value[key[:-4]] = handle.read()
            else:
                embed_paths(value[key], source_dir)
    elif isinstance(value, list):
        for item in value:
            embed_paths(item, source_dir)


def check_msa(job, source):
    protein = job["sequences"][0]["protein"]
    for key in ("unpairedMsa", "pairedMsa", "templates"):
        if protein.get(key) is None:
            raise ValueError("Missing precomputed " + key + ": " + str(source))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("input_dir", type=Path)
    parser.add_argument("--msa-json", action="store_true", help="Input is a ready JSON file or directory")
    args = parser.parse_args()
    if args.input_dir.exists() and any(args.input_dir.iterdir()):
        raise ValueError("Input directory is not empty: " + str(args.input_dir))
    if args.msa_json:
        sources = sorted(args.source.rglob("*_data.json")) if args.source.is_dir() else [args.source]
        if args.source.is_dir() and not sources:
            sources = sorted(args.source.glob("*.json"))
        if not sources:
            raise ValueError("No MSA JSON files found")
        jobs = []
        for source in sources:
            job = read_json(source)
            embed_paths(job, source.parent)
            check_msa(job, source)
            jobs.append(job)
    else:
        jobs = [{"name": header, "sequences": [{"protein": {"id": ["A"], "sequence": sequence}}],
                 "modelSeeds": [1], "dialect": "alphafold3", "version": 1}
                for header, sequence in read_fasta(args.source)]
    filenames = [file_name(job["name"]) for job in jobs]
    if len(set(filenames)) != len(filenames):
        raise ValueError("Duplicate or colliding job names in JSON input")
    args.input_dir.mkdir(parents=True, exist_ok=True)
    for job, filename in zip(jobs, filenames):
        suffix = "_data.json" if args.msa_json else ".json"
        with (args.input_dir / (filename + suffix)).open("x") as handle:
            json.dump(job, handle, indent=2)
    print("Prepared modeling jobs: " + str(len(jobs)), flush=True)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, subprocess.CalledProcessError) as error:
        sys.exit(str(error))
