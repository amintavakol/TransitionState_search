# Reaction Kinetic Verification (rxnkin)

A high-throughput pipeline for transition state (TS) searching using xTB-NEB. This toolkit automates the process of finding saddle points and calculating reaction barriers starting from SMILES reactant/product pairs.

## Pipeline Workflow

The pipeline follows a 7-step automated process:

1.  **Atom Mapping**: Ensures consistent atom indexing between reactant and product.
2.  **Conformer Ensemble Generation**: Samples conformational space for robust starting geometries.
3.  **Intelligent Pairing** *(optional)*: Selects the $(R, P)$ pair that minimizes RMSD for NEB. Can be disabled via `--no_pairing`.
4.  **xTB-NEB Screening**: Fast path optimization using ASE/xTB with electronic temperature broadening.
5.  **TS Candidate Selection**: Extracts the peak of the NEB path.
6.  **TS Refinement (Optional)**: Tighter optimization (`--opt ts`) and frequency analysis in xTB.
7.  **IRC Validation (Optional)**: Confirms the TS connects the correct endpoints via Intrinsic Reaction Coordinate.

## Directory Layout

```text
reaction_kinetic_verification/
├── data/               # Input CSVs (reaction_id, reactant_smiles, product_smiles)
├── results/            # Run outputs (trajectories, logs, TS geometries)
├── scripts/            # Command-line entry points
│   └── run_neb_screening.py  # Main high-throughput runner
├── src/rxnkin/         # Core package logic
│   ├── mapping/        # Atom mapping utilities
│   ├── conformers/     # Conformer generation & pairing logic
│   ├── neb/            # ASE-xTB NEB executor
│   ├── ts_search/      # TS optimization & frequency analysis
│   └── irc/            # IRC validation modules
├── setup.py            # Package installation script
└── README.md
```

## Setup

1.  **Environment**: Ensure you are using the `reaction-free-energy` conda environment (contains `xtb`, `ase`, `rdkit`).
    ```bash
    conda activate reaction-free-energy
    ```
2.  **Installation**: Install the package in editable mode.
    ```bash
    pip install -e .
    ```

## Usage

### 1. Prepare Input Data
Create a CSV file (e.g., `data/my_reactions.csv`) with the following headers:
```csv
reaction_id,reactant_smiles,product_smiles
rxn_01,Cl.N,Cl[NH3]
rxn_02,CC(=O)O.OCC,CC(=O)OCC.O
```

### 2. Run the Pipeline
Execute the main screening script. By default, it performs full refinement and IRC validation:
```bash
python scripts/run_neb_screening.py --input data/my_reactions.csv --output results/test_batch
```

### 3. Available Options
- `--no_refine`: Skip the tight TS refinement step. The NEB peak is used as the final TS and saved as `final_profile.png`.
- `--no_irc`: Skip the IRC validation step.
- `--no_pairing`: Skip intelligent conformer pairing entirely. Generates only 1 conformer per molecule and uses it directly, bypassing the RMSD minimization step.

Example (Fast Screening):
```bash
python scripts/run_neb_screening.py --input data/rxns.csv --output results/fast --no-refine --no-irc
```

### 4. Check Results
- `neb.traj`: The full NEB path trajectory.
- `refinement/xtbopt.xyz`: The refined TS geometry (if enabled).
- `irc/irc_forward.xyz`: The IRC path (if enabled).
- `final_profile.png`: A publication-quality plot of the reaction energy profile.
- `summary.csv`: Overview of barrier heights and convergence status.

## Visualization

### Reaction Energy Profiles
The pipeline automatically generates a `final_profile.png` for every successful reaction. This plot uses the most accurate energies available (from the refined TS if enabled).

### Monitoring NEB Progress
If you want to visualize the reaction profile directly from the intermediate NEB images (e.g., while a calculation is still running or if TS refinement failed), you can use the progress utility:
```bash
export PYTHONPATH=$PYTHONPATH:$(pwd)/src
python src/rxnkin/analysis/plot_progress.py
```
This will generate `progress_profile.png` files within the reaction subdirectories, allowing you to visually inspect the path quality before the final refinement.
