from ase.io import read
from rxnkin.analysis.plotting import plot_reaction_profile
import os
import numpy as np

def plot_from_traj(traj_path: str, output_path: str, rxn_id: str):
    if not os.path.exists(traj_path):
        print(f"Skipping {rxn_id}: Trajectory not found.")
        return
        
    try:
        # Load all frames from trajectory
        images_all = read(traj_path, ':')
        if not images_all:
            return

        # An NEB trajectory contains N images per step.
        # We need to find how many images there are.
        # This is high-level screening, so we assume the user used n_images.
        # Let's count by finding unique atom configurations or just use the last "set".
        n_atoms = images_all[0].get_global_number_of_atoms()
        
        # In ASE NEB trajectory, each "image" is a separate Atoms object.
        # If we have 9 images, and 10 steps, we have 90 Atoms objects.
        # The last 9 are the most recent optimized ones.
        
        # Let's find the number of images N by looking at how many images were saved 
        # before the reactant (first image) repeats its position or similar.
        # Or simpler: just find the number of images in the last step.
        # Typically, ASE NEB saves them as img0, img1, ..., imgN-1 in each step.
        
        # For simplicity, let's use a heuristic: N is usually 7, 9, 11, or 15.
        # Better: The user specified n_images = 9 in the executor.
        N = 9
        if len(images_all) < N:
            return
            
        last_step_images = images_all[-N:]
        
        # Get potential energy for each image in the LAST step
        # Note: We need to make sure the calculator results are present
        energies = []
        for img in last_step_images:
            try:
                energies.append(img.get_potential_energy())
            except:
                continue
        
        if not energies:
            return
            
        e_r = energies[0]
        e_ts = max(energies)
        e_p = energies[-1]
        
        conv = 23.0605
        data = {
            "Reactants": 0.0,
            "TS (Barrier)": (e_ts - e_r) * conv,
            "Products (Exo)": (e_p - e_r) * conv
        }
        
        plot_reaction_profile(data, f"Reaction Profile: {rxn_id} (kcal/mol)", output_path)
        print(f"Plotted {rxn_id} (Relative) to {output_path}")
        print(f"Barrier: {data['TS (Barrier)']} kcal/mol")
    except Exception as e:
        print(f"Failed to plot {rxn_id}: {e}")

if __name__ == "__main__":
    base_dir = "results/test_run"
    # Find all directories that might have neb.traj
    for rxn in os.listdir(base_dir):
        rxn_path = os.path.join(base_dir, rxn)
        if not os.path.isdir(rxn_path): continue
        traj = os.path.join(rxn_path, "neb.traj")
        out = os.path.join(rxn_path, "progress_profile.png")
        plot_from_traj(traj, out, rxn)
