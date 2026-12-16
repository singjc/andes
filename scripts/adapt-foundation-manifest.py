#!/usr/bin/env python3
"""Convert a Redeem Foundation manifest.json to Andes foundation.json."""
import json, pathlib, sys
src = pathlib.Path(sys.argv[1])
out = pathlib.Path(sys.argv[2]) if len(sys.argv) > 2 else src.with_name("foundation.json")
m = json.loads(src.read_text())
seq = None if m.get("dynamic_sequence_length") else m.get("sequence_length", 64)
inputs = [
 ("atom_features", [None, seq, 24, 12]), ("adjacency", [None, seq, 24, 24]),
 ("atom_mask", [None, seq, 24]), ("residue_ids", [None, seq]),
 ("residue_mask", [None, seq]),
] + [(n, [None]) for n in ("charge", "charge_present", "precursor_mz", "precursor_mz_present", "nce", "nce_present", "instrument_ids", "instrument_present")]
outputs = [("rt", [None, 1]), ("ccs", [None, 1]), ("ms2", [None, None, 8])]
extras = {k: m[k] for k in ("sequence_length", "atoms_per_residue", "atom_feature_dim", "dynamic_sequence_length") if k in m}
extras["ms2_channels"] = 8
extras["target_normalization"] = {k: {"mean": v["mean"], "std": v["standard_deviation"]} for k,v in m.get("target_normalization", {}).items()}
out.write_text(json.dumps({"id":"redeem-foundation", "onnx":"model.onnx", "inputs":[{"name":n,"shape":s} for n,s in inputs], "outputs":[{"name":n,"shape":s} for n,s in outputs], "task":"retention_time", "extras":extras}, indent=2)+"\n")
print(out)
