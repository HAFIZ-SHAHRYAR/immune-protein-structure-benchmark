"""Compare human beta-2-microglobulin predictions with PDB 1LDS chain A."""

import argparse
import csv
from hashlib import sha256
from pathlib import Path
from urllib.request import urlretrieve

import numpy as np
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.PDB import MMCIFParser, PDBParser
from Bio.SeqUtils import seq1

MATURE_START = 21

SOURCES = {
    "P61769.fasta": "https://rest.uniprot.org/uniprotkb/P61769.fasta",
    "1LDS.pdb": "https://files.rcsb.org/download/1LDS.pdb",
    "AF-P61769-F1-model_v6.pdb":
        "https://alphafold.ebi.ac.uk/files/AF-P61769-F1-model_v6.pdb",
}


def get_inputs(data_dir):
    data_dir.mkdir(parents=True, exist_ok=True)
    for name, url in SOURCES.items():
        path = data_dir / name
        if not path.exists():
            temporary = path.with_suffix(path.suffix + ".tmp")
            urlretrieve(url, temporary)
            temporary.replace(path)


def read_chain(path, chain_id=None):
    parser = MMCIFParser(QUIET=True) if path.suffix.lower() == ".cif" else PDBParser(QUIET=True)
    model = next(parser.get_structure(path.stem, path).get_models())
    chains = [model[chain_id]] if chain_id is not None else list(model.get_chains())
    protein_chains = [
        [residue for residue in chain if residue.id[0] == " " and "CA" in residue]
        for chain in chains
    ]
    protein_chains = [residues for residues in protein_chains if residues]
    if len(protein_chains) != 1:
        raise ValueError(f"{path}: expected one selected protein chain")
    return protein_chains[0]


def map_to_canonical(canonical, residues):
    observed = "".join(seq1(residue.resname) for residue in residues)
    aligner = PairwiseAligner(mode="global")
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -10
    aligner.extend_gap_score = -0.5
    alignments = aligner.align(canonical, observed)
    alignment = alignments[0]
    if len(alignments) > 1 and not np.array_equal(alignment.indices, alignments[1].indices):
        raise ValueError("Residue mapping is ambiguous")
    mapping = {}
    for canonical_index, observed_index in alignment.indices.T:
        if min(canonical_index, observed_index) >= 0:
            if canonical[canonical_index] != observed[observed_index]:
                raise ValueError(f"Sequence mismatch at canonical position {canonical_index + 1}")
            mapping[int(canonical_index + 1)] = residues[observed_index]["CA"]
    return mapping


def superpose(reference, predicted):
    """Fit a proper rotation and return distances on the fitted C-alpha pairs."""
    fixed = reference - reference.mean(axis=0)
    moving = predicted - predicted.mean(axis=0)
    u, _, vt = np.linalg.svd(moving.T @ fixed)
    if np.linalg.det(u @ vt) < 0:
        u[:, -1] *= -1
    return np.linalg.norm(moving @ (u @ vt) - fixed, axis=1)


def write_csv(path, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def run(data_dir, output, esmfold, alphafold3, esmfold_unit_scale):
    get_inputs(data_dir)
    canonical_path = data_dir / "P61769.fasta"
    canonical = "".join(canonical_path.read_text().splitlines()[1:])
    reference_path = data_dir / "1LDS.pdb"
    reference = map_to_canonical(canonical, read_chain(reference_path, "A"))
    sources = {"AlphaFold DB v6": data_dir / "AF-P61769-F1-model_v6.pdb"}
    if esmfold:
        sources["ESMFold"] = esmfold
    if alphafold3:
        sources["AlphaFold 3"] = alphafold3
    predictions = {
        label: map_to_canonical(canonical, read_chain(path))
        for label, path in sources.items()
    }
    for label, mapping in predictions.items():
        if len(mapping) != len(canonical):
            raise ValueError(f"{label}: expected the complete canonical sequence")
    positions = sorted(i for i in reference if i >= MATURE_START)
    if len(positions) < 3:
        raise ValueError("Need at least three reference C-alpha atoms")
    fixed = np.array([reference[i].coord for i in positions], dtype=float)
    summaries, per_residue = [], []
    for label, mapping in predictions.items():
        atoms = [mapping[i] for i in positions]
        predicted = np.array([atom.coord for atom in atoms], dtype=float)
        scale = 100 if label == "ESMFold" and esmfold_unit_scale else 1
        confidence = [atom.bfactor * scale for atom in atoms]
        if not all(0 <= score <= 100 for score in confidence) or not any(confidence):
            raise ValueError(f"{label}: expected pLDDT in the atomic B-factor field")
        distances = superpose(fixed, predicted)
        summaries.append({
            "model": label, "matched_ca": len(positions), "reference_mature_ca": len(positions),
            "canonical_length": len(canonical),
            "ca_rmsd_angstrom": f"{np.sqrt(np.mean(distances ** 2)):.4f}",
            "mean_ca_plddt": f"{np.mean(confidence):.2f}",
        })
        per_residue.extend({
            "model": label, "uniprot_position": i, "residue": canonical[i - 1],
            "ca_distance_angstrom": f"{distance:.4f}", "ca_plddt": f"{score:.2f}",
        } for i, distance, score in zip(positions, distances, confidence))
    output.mkdir(parents=True, exist_ok=True)
    write_csv(output / "summary.csv", summaries)
    write_csv(output / "per_residue.csv", per_residue)
    inputs = [("UniProt sequence", canonical_path), ("PDB 1LDS chain A", reference_path),
              *sources.items()]
    write_csv(output / "inputs.csv", [
        {"role": label, "filename": path.name, "sha256": sha256(path.read_bytes()).hexdigest()}
        for label, path in inputs
    ])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=Path("data"))
    parser.add_argument("--out", type=Path, default=Path("results"))
    parser.add_argument("--esmfold", type=Path, help="ESMFold PDB for the canonical sequence")
    parser.add_argument("--alphafold3", type=Path, help="AlphaFold 3 mmCIF for the canonical sequence")
    parser.add_argument("--esmfold-unit-scale", action="store_true",
                        help="Convert ESMFold B-factor confidence from 0–1 to 0–100")
    args = parser.parse_args()
    run(args.data_dir, args.out, args.esmfold, args.alphafold3, args.esmfold_unit_scale)


if __name__ == "__main__":
    main()
