import pandas as pd
import os
from rxnkin.mapping.mapper import AtomMapper
from rxnkin.conformers.generator import ConformerGenerator, IntelligentPairer
from rxnkin.neb.executor import NEBExecutor
from rxnkin.ts_search.refiner import TSRefiner
from rxnkin.irc.validator import IRCValidator
from rxnkin.analysis.plotting import plot_reaction_profile
from ase.io import read, write
from tblite.ase import TBLite
from ase.optimize import BFGS
import logging
import traceback

# Configure Logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')

def optimize_geometry(atoms, method='GFN2-xTB'):
    """Quick optimization of a geometry."""
    atoms.calc = TBLite(method=method)
    opt = BFGS(atoms, logfile=None)
    opt.run(fmax=0.05)
    return atoms.get_potential_energy()

def run_pipeline(csv_path: str, output_dir: str, intelligent_pairing: bool = True,
                 refine: bool = True, irc: bool = True):
    df = pd.read_csv(csv_path)
    os.makedirs(output_dir, exist_ok=True)

    n_confs = 50 if intelligent_pairing else 1
    conf_gen = ConformerGenerator(n_confs=n_confs)
    neb_exec = NEBExecutor(n_images=11)
    ts_refiner = TSRefiner()
    irc_validator = IRCValidator()

    results = []

    for idx, row in df.iterrows():
        rxn_id = row['reaction_id']
        r_smiles = row['reactant_smiles']
        p_smiles = row['product_smiles']

        logging.info(f"Processing {rxn_id}: {r_smiles} -> {p_smiles}")

        try:
            # 1. Mapping
            r_mol, p_mol, mapping = AtomMapper.get_mapped_mols(r_smiles, p_smiles)

            # 2. Conformer Generation
            r_confs = conf_gen.generate(r_mol)
            p_confs = conf_gen.generate(p_mol)

            # 3. Pairing
            if intelligent_pairing:
                best_r, best_p, rmsd = IntelligentPairer.get_best_pair(r_confs, p_confs, mapping)
                logging.info(f"Best pair found with RMSD: {rmsd:.3f}")
            else:
                best_r, best_p = r_confs[0], p_confs[0]
                logging.info("Intelligent pairing disabled. Using first conformers.")

            from ase import Atoms
            def mol_to_atoms(mol):
                coords = mol.GetConformer().GetPositions()
                symbols = [atom.GetSymbol() for atom in mol.GetAtoms()]
                return Atoms(symbols=symbols, positions=coords)

            r_atoms = mol_to_atoms(best_r)
            p_atoms = mol_to_atoms(best_p)

            work_dir = os.path.join(output_dir, rxn_id)
            os.makedirs(work_dir, exist_ok=True)

            # 4. Refine Endpoints
            logging.info("Optimizing reactant and product endpoints...")
            r_opt = r_atoms.copy()
            p_opt = p_atoms.copy()
            e_r_final = optimize_geometry(r_opt)
            e_p_final = optimize_geometry(p_opt)

            # 5. NEB
            images = neb_exec.run_neb(r_atoms, p_atoms, work_dir)

            e_ts_neb = max([img.get_potential_energy() for img in images])
            conv = 23.0605
            energies_neb = {
                "Reactants": 0.0,
                "TS (NEB)": (e_ts_neb - e_r_final) * conv,
                "Products": (e_p_final - e_r_final) * conv
            }
            plot_reaction_profile(energies_neb, f"NEB Profile: {rxn_id}", os.path.join(work_dir, "neb_profile.png"))

            # 6. TS Refinement (optional)
            if refine:
                try:
                    ts_candidate = neb_exec.get_ts_candidate(images)
                    refinement = ts_refiner.refine(ts_candidate, os.path.join(work_dir, "refinement"))
                    e_ts_final = refinement['energy']

                    energies_final = {
                        "Reactants": 0.0,
                        "Transition State": (e_ts_final - e_r_final) * conv,
                        "Products": (e_p_final - e_r_final) * conv
                    }
                    plot_reaction_profile(energies_final, f"Final Profile: {rxn_id}", os.path.join(work_dir, "final_profile.png"))

                    # 7. IRC Validation (optional)
                    if irc:
                        try:
                            irc_dir = os.path.join(work_dir, "irc")
                            irc_validator.run_irc(refinement['optimized_xyz'], irc_dir)
                            logging.info(f"IRC validation complete for {rxn_id}.")
                        except Exception as e_irc:
                            logging.warning(f"IRC failed for {rxn_id}: {str(e_irc)}")

                    results.append({
                        "reaction_id": rxn_id,
                        "barrier_kcal_mol": energies_final["Transition State"],
                        "status": "Success",
                        "output": work_dir
                    })
                except Exception as e_refine:
                    logging.error(f"Refinement failed for {rxn_id}, using NEB profile: {str(e_refine)}")
                    results.append({
                        "reaction_id": rxn_id,
                        "barrier_kcal_mol": energies_neb["TS (NEB)"],
                        "status": "Partial (NEB only)",
                        "error": str(e_refine)
                    })
            else:
                # No refinement: NEB profile is the final output
                plot_reaction_profile(energies_neb, f"Final Profile: {rxn_id}", os.path.join(work_dir, "final_profile.png"))
                results.append({
                    "reaction_id": rxn_id,
                    "barrier_kcal_mol": energies_neb["TS (NEB)"],
                    "status": "Success (NEB only)",
                    "output": work_dir
                })

        except Exception as e:
            logging.error(f"Failed {rxn_id}: {str(e)}")
            logging.error(traceback.format_exc())
            results.append({
                "reaction_id": rxn_id,
                "status": "Failed",
                "error": str(e)
            })

    results_df = pd.DataFrame(results)
    results_df.to_csv(os.path.join(output_dir, "summary.csv"), index=False)

if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description="Run High-Throughput Transition State Search Pipeline using NEB.")
    parser.add_argument("--input", default="data/sample_reactions.csv",
                        help="Path to input CSV file containing reaction data (requires 'reaction_id', 'reactant_smiles', 'product_smiles' columns).")
    parser.add_argument("--output", default="results/test_run",
                        help="Path to the directory where calculation outputs, logs, and plots will be saved.")
    parser.add_argument("--no_pairing", action="store_false", dest="intelligent_pairing",
                        help="Skip intelligent conformer pairing. Generates only 1 conformer per molecule and uses it directly.")
    parser.add_argument("--no_refine", action="store_false", dest="refine",
                        help="Skip TS refinement. The NEB peak is used as the final TS and the NEB profile is saved as final_profile.png.")
    parser.add_argument("--no_irc", action="store_false", dest="irc",
                        help="Skip IRC validation after TS refinement.")
    args = parser.parse_args()

    run_pipeline(args.input, args.output, intelligent_pairing=args.intelligent_pairing,
                 refine=args.refine, irc=args.irc)
