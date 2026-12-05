# Human immune protein structure benchmark

How closely do two existing structure predictors reproduce the experimental structure of human beta-2-microglobulin (B2M)? B2M is a component of MHC class I, which participates in antigen presentation. This is a one-protein case study with a documented experimental reference.

## Results

| Prediction | Matched Cα atoms | Cα RMSD (Å) | Mean pLDDT |
| --- | ---: | ---: | ---: |
| AlphaFold DB v6 | 96 | 3.1019 | 97.63 |
| ESMFold v1 | 96 | 3.1021 | 90.75 |

The models returned nearly identical global RMSD on this comparison. Both showed their largest fitted Cα deviations around UniProt positions 35–38. AlphaFold had high local confidence even at those positions. Inspect the [per-residue table](results/per_residue.csv) alongside the [input checksums](results/inputs.csv). These results describe one protein and one experimental conformation. They do not establish a general ranking or test performance on unseen structures.

## Reproduce

Use Python 3.12. The script fetches the canonical UniProt sequence, the versioned AlphaFold DB prediction, and the 1LDS experimental coordinates when those files are missing. AlphaFold DB provides a precomputed prediction. ESMFold runs separately using the same full canonical sequence.

```bash
python -m pip install -r requirements.txt
python benchmark.py --out data/alphafold-only
tail -n +2 data/P61769.fasta | tr -d '\r\n' | \
  curl --fail --show-error --max-time 120 --data-binary @- \
    https://api.esmatlas.com/foldSequence/v1/pdb/ -o data/esm-p61769.pdb
python benchmark.py --esmfold data/esm-p61769.pdb --esmfold-unit-scale --out data/comparison
```

The ESMFold API output used for the checked-in run stores confidence on a 0–1 scale. Use the scale flag for that output format. For a local prediction that already uses a 0–100 scale, omit the flag.

### Optional AlphaFold 3 extension

Submit the same canonical human B2M sequence as a single protein chain in AlphaFold 3. Keep the highest-ranked model before looking at the crystal reference and record the run settings. Pass its mmCIF output using `--alphafold3 path/to/model.cif` in the comparison command. AlphaFold 3 inference was not run for the checked-in results.

## Methods

- Map observed Cα residues to UniProt positions by sequence alignment. Evaluate only experimentally observed positions in the mature chain (21–119). Both predictions use the 119-residue canonical precursor.
- Fit one rotation and translation per prediction to the reference using the same 96 Cα pairs. Report RMSD and per-residue distances after the global fit.
- Summarize pLDDT over those same positions. pLDDT describes local model confidence. RMSD measures agreement with the chosen reference after fitting.
- The mature experimental construct and full-length predicted precursor differ in context. The experiment may also predate model training cutoffs. This retrospective comparison does not address conformational ensembles or agreement in the MHC complex.

## Sources

- [UniProt P61769](https://www.uniprot.org/uniprotkb/P61769/)
- [RCSB PDB 1LDS, chain A](https://www.rcsb.org/structure/1LDS)
- [AlphaFold DB model v6](https://alphafold.ebi.ac.uk/files/AF-P61769-F1-model_v6.pdb)
- [ESMFold](https://github.com/facebookresearch/esm)
- [AlphaFold 3 output documentation](https://github.com/google-deepmind/alphafold3/blob/main/docs/output.md)
