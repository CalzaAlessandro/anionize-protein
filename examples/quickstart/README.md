# Reference peptide

Install the package, then run from the repository root:

```bash
python examples/quickstart/run_quickstart.py --output-dir work/quickstart
```

The script checks `examples/pdb_checks/reference_peptide.pdb`, succinylates its three
amine groups (two lysines and the amino terminus) and verifies five saved checkpoints
and topology exports. The structure grows from 54 to 81 atoms. The run needs a validated
residue library; none is bundled yet, so pass one with `--parameters DIR`. See the
[quickstart](../../docs/QUICKSTART.md) for installation, settings and expected outputs.
