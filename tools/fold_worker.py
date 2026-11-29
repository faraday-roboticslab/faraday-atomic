#!/usr/bin/env python
"""Protein structure prediction with ESMFold (Lin et al., Science 2023), run through Hugging Face transformers.

ESMFold predicts a structure from a single sequence: no multiple sequence alignment and no template database, which
is why it fits in a workspace like this one. It is faster and lighter than AlphaFold or Boltz and, on average,
slightly less accurate, mostly on proteins with few homologues.

The model reports its own confidence as pLDDT, per residue and averaged. That number is the honest part of the
output: above 90 the fold and the side-chain placement are usually right, 70 to 90 means the backbone is likely
right, 50 to 70 is a guess at the fold, below 50 usually means the region has no fixed structure at all.

Usage: fold_worker.py <input.json> <output.json> [progress.json]
"""
import json
import os
import sys
import time
from pathlib import Path

MODEL = "facebook/esmfold_v1"
MAX_LEN = int(os.environ.get("ATOMIC_FOLD_MAX_RESIDUES", 300))
WEIGHTS_DIR = os.environ.get("ATOMIC_ESMFOLD_DIR")


def progress(path, **kw):
    if path:
        Path(path).write_text(json.dumps(kw))


def run(job, prog=None):
    import torch
    from transformers import AutoTokenizer, EsmForProteinFolding
    seq = "".join(job["sequence"].split()).upper()
    bad = set(seq) - set("ACDEFGHIKLMNPQRSTVWY")
    if bad:
        raise ValueError(f"Not an amino-acid sequence: unexpected letters {sorted(bad)}")
    if not 8 <= len(seq) <= MAX_LEN:
        raise ValueError(f"Sequence must be between 8 and {MAX_LEN} residues (this one has {len(seq)}).")
    t0 = time.time()
    cache = job.get("cache_dir") or str(Path(__file__).resolve().parent.parent / ".engines" / "esmfold")
    # A folder of weights already on disk is used as is; otherwise transformers fetches them from Hugging Face,
    # which needs outbound access to huggingface.co.
    local = job.get("weights_dir") or WEIGHTS_DIR or (cache if (Path(cache) / "config.json").is_file() else None)
    src = local or MODEL
    progress(prog, stage="loading",
             msg=f"loading ESMFold weights from {'disk' if local else 'Hugging Face (about 2.6 GB the first time)'}")
    try:
        tok = AutoTokenizer.from_pretrained(src, cache_dir=None if local else cache)
        model = EsmForProteinFolding.from_pretrained(src, cache_dir=None if local else cache,
                                                     low_cpu_mem_usage=True)
    except OSError as ex:
        raise RuntimeError(
            "ESMFold weights could not be loaded. Atomic does not ship them (2.6 GB). On a machine with access to "
            "huggingface.co they download once by themselves; otherwise fetch facebook/esmfold_v1 yourself and "
            f"point ATOMIC_ESMFOLD_DIR at the folder. Original error: {str(ex)[:200]}")
    model.eval()
    device = "cuda" if torch.cuda.is_available() else "cpu"
    model.to(device)
    if device == "cpu":
        model.esm = model.esm.float()
        torch.set_num_threads(int(job.get("threads", 2)))
    model.trunk.set_chunk_size(int(job.get("chunk_size", 64)))
    progress(prog, stage="folding", msg=f"folding {len(seq)} residues on {device}",
             elapsed_s=round(time.time() - t0, 1))
    inputs = tok([seq], return_tensors="pt", add_special_tokens=False)["input_ids"].to(device)
    with torch.no_grad():
        out = model(inputs)
    pdb = model.output_to_pdb(out)[0]
    plddt = out["plddt"][0, :, 1].cpu().numpy()          # CA atom confidence, per residue
    mean = float(plddt.mean())
    band = ("very high" if mean >= 90 else "confident" if mean >= 70 else
            "low" if mean >= 50 else "very low")
    ptm = float(out["ptm"]) if "ptm" in out else None
    return {"kind": "fold", "model": "ESMFold v1 (single sequence, no MSA)", "device": device,
            "sequence": seq, "n_residues": len(seq), "pdb": pdb,
            "mean_plddt": round(mean, 1), "confidence": band,
            "plddt_per_residue": [round(float(x), 1) for x in plddt],
            "ptm": round(ptm, 3) if ptm is not None else None,
            "fraction_confident": round(float((plddt >= 70).mean()), 3),
            "wall_s": round(time.time() - t0, 1),
            "notes": ["ESMFold predicts from the sequence alone, with no alignment of related sequences. On "
                      "proteins with many known homologues an MSA-based method such as AlphaFold is usually more "
                      "accurate; on orphan sequences the gap is small.",
                      "pLDDT is the model's own confidence, 0 to 100, per residue: above 90 trust the side chains, "
                      "70 to 90 trust the backbone, 50 to 70 treat the fold as a guess, below 50 the region is "
                      "probably disordered rather than wrongly folded.",
                      "One chain only: no complexes, no ligands, no nucleic acids. The structure carries no "
                      "crystallographic water and no ions."]}


if __name__ == "__main__":
    inp, outp = sys.argv[1], sys.argv[2]
    prog = sys.argv[3] if len(sys.argv) > 3 else None
    try:
        Path(outp).write_text(json.dumps(run(json.loads(Path(inp).read_text()), prog)))
    except Exception as ex:
        Path(outp).with_suffix(".err").write_text(json.dumps({"code": "failed",
                                                              "msg": f"{type(ex).__name__}: {str(ex)[:400]}"}))
        raise
