#!/usr/bin/env python3
"""Model FASTA proteins sequentially with the installed ESMFold2-Fast model."""
import argparse
import gc
import os
import sys
from pathlib import Path
from protein_inputs import file_name, read_fasta

os.environ.setdefault("HF_HUB_OFFLINE", "1")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fasta", type=Path)
    parser.add_argument("output_dir", type=Path)
    parser.add_argument("--chunk-size", type=int, default=16)
    parser.add_argument("--seed", type=int, default=1)
    args = parser.parse_args()
    proteins = read_fasta(args.fasta)
    if args.output_dir.exists():
        raise ValueError("Output directory already exists: " + str(args.output_dir))
    if args.chunk_size < 1:
        raise ValueError("chunk-size must be positive")

    import numpy as np
    import torch
    from transformers.models.esmfold2.modeling_esmfold2 import ESMFold2Model
    from transformers.models.esmfold2.protein_utils import OUTPUT_TO_PDB_FEATURE_KEYS, prepare_protein_features

    if not torch.cuda.is_available():
        raise ValueError("CUDA is unavailable in the esmfold2 environment")
    torch.manual_seed(args.seed)
    # Reuse installed packages and cached weights; do not download implicitly.
    model = ESMFold2Model.from_pretrained(
        "biohub/ESMFold2-Fast", esmc_precision="bf16", local_files_only=True,
        load_esmc=False,
    )
    model.load_esmc("biohub/ESMC-6B", precision="bf16")
    esmc = model._esmc
    model._esmc = None
    model.cuda().eval()
    model.set_chunk_size(args.chunk_size)
    args.output_dir.mkdir(parents=True)
    with (args.output_dir / "confidence.tsv").open("w") as summary:
        summary.write("header\tlength\tplddt\tptm\n")
        with torch.inference_mode():
            for header, sequence in proteins:
                features = {name: tensor.cuda() for name, tensor in prepare_protein_features(sequence).items()}
                # Keep ESMC weights in host RAM between proteins, avoiding reloading.
                model._esmc = esmc.cuda()
                hidden = model._compute_lm_hidden_states(
                    input_ids=features["input_ids"], asym_id=features["asym_id"],
                    residue_index=features["residue_index"], mol_type=features["mol_type"],
                    tok_mask=features["token_attention_mask"], lm_mask_pct=model.config.lm_mask_pct,
                )
                esmc.cpu()
                model._esmc = None
                gc.collect()
                torch.cuda.empty_cache()
                output = model(**features, lm_hidden_states=hidden, num_loops=3,
                               num_sampling_steps=50, num_diffusion_samples=1)
                for key in OUTPUT_TO_PDB_FEATURE_KEYS:
                    output[key] = features[key]
                name = file_name(header)
                (args.output_dir / (name + ".pdb")).write_text(model.output_to_pdb(output))
                np.savez_compressed(
                    args.output_dir / (name + ".npz"), sequence=np.array(list(sequence)),
                    residue_index=np.arange(1, len(sequence) + 1),
                    plddt=output["plddt"][0].float().cpu().numpy(),
                    plddt_ca=output["plddt_ca"][0].float().cpu().numpy(),
                    pae=output["pae"][0].float().cpu().numpy(),
                    pde=output["pde"][0].float().cpu().numpy(), ptm=float(output["ptm"][0]),
                )
                summary.write(f"{header}\t{len(sequence)}\t{float(output['plddt'].mean()):.6f}\t{float(output['ptm'].mean()):.6f}\n")
                summary.flush()
                print("Saved: " + name + ".pdb " + name + ".npz", flush=True)
                del hidden, output, features
                gc.collect()
                torch.cuda.empty_cache()
    if len(list(args.output_dir.glob("*.pdb"))) != len(proteins):
        raise ValueError("Final PDB count does not match FASTA count")
    print("Completed models: " + str(len(proteins)), flush=True)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError) as error:
        sys.exit(str(error))
