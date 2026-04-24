import pandas as pd
import os
from rxnkin.mapping.mapper import AtomMapper
from rxnkin.conformers.generator import ConformerGenerator, IntelligentPairer
from rxnkin.neb.executor import NEBExecutor
from rxnkin.ts_search.refiner import TSRefiner
from rxnkin.analysis.plotting import plot_reaction_profile
from ase.io import read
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

def run_pipeline(csv_path: str, output_dir: str):
    df = pd.read_csv(csv_path)
    os.makedirs(output_dir, exist_ok=True)
    
    conf_gen = ConformerGenerator(n_confs=50) 
    neb_exec = NEBExecutor(n_images=11)
    ts_refiner = TSRefiner()
    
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
            best_r, best_p, rmsd = IntelligentPairer.get_best_pair(r_confs, p_confs, mapping)
            logging.info(f"Best pair found with RMSD: {rmsd:.3f}")
            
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
            logging.info(f"Optimizing reactant and product endpoints...")
            r_opt = r_atoms.copy()
            p_opt = p_atoms.copy()
            e_r_final = optimize_geometry(r_opt)
            e_p_final = optimize_geometry(p_opt)

            # 5. NEB
            # Run NEB between the UNRELAXED but paired geometries
            # This allows the path to relax naturally.
            images = neb_exec.run_neb(r_atoms, p_atoms, work_dir)
            
            # Extract energies from NEB images for initial plot
            e_ts_neb = max([img.get_potential_energy() for img in images])
            conv = 23.0605
            energies_neb = {
                "Reactants": 0.0,
                "TS (NEB)": (e_ts_neb - e_r_final) * conv,
                "Products": (e_p_final - e_r_final) * conv
            }
            plot_reaction_profile(energies_neb, f"NEB Profile: {rxn_id}", os.path.join(work_dir, "neb_profile.png"))
            
            # 6. TS Refinement
            try:
                ts_candidate = neb_exec.get_ts_candidate(images)
                refinement = ts_refiner.refine(ts_candidate, os.path.join(work_dir, "refinement"))
                e_ts_final = refinement['energy']
                
                # 7. Final Plotting
                energies_final = {
                    "Reactants": 0.0,
                    "Transition State": (e_ts_final - e_r_final) * conv,
                    "Products": (e_p_final - e_r_final) * conv
                }
                plot_reaction_profile(energies_final, f"Final Profile: {rxn_id}", os.path.join(work_dir, "final_profile.png"))
                
                results.append({
                    "reaction_id": rxn_id,
                    "barrier_kcal_mol": energies_final["Transition State"],
                    "status": "Success",
                    "output": work_dir
                })
            except Exception as e_refine:
                logging.error(f"Refinement failed for {rxn_id}, but NEB plot was generated: {str(e_refine)}")
                results.append({
                    "reaction_id": rxn_id,
                    "barrier_kcal_mol": energies_neb["TS (NEB)"],
                    "status": "Partial (NEB only)",
                    "error": str(e_refine)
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
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", default="data/sample_reactions.csv")
    parser.add_argument("--output", default="results/test_run")
    args = parser.parse_args()
    
    run_pipeline(args.input, args.output)
