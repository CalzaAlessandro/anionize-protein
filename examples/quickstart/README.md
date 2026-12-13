# Reference peptide

Install the package, then run from the repository root:

```bash
python examples/quickstart/run_quickstart.py --output-dir work/quickstart
```

The script checks `examples/pdb_checks/reference_peptide.pdb`, succinylates its
three amine groups (two lysines and the amino terminus) using the bundled
28-state RESP residue library, and verifies five saved checkpoints and topology
exports. The structure grows from 54 to 81 atoms (formal charge `+2 e` to
`−4 e`). Pass `--parameters DIR` only if you want to test a custom residue
library. See the [quickstart](../../docs/QUICKSTART.md) for installation,
settings and expected outputs.
