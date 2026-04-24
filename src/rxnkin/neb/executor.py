import os
import numpy as np
from ase import Atoms
from ase.optimize import BFGS
from ase.mep import NEB
from tblite.ase import TBLite
from typing import List, Optional

class NEBExecutor:
    """Executes NEB calculations using ASE and TBLite (xTB)."""
    
    def __init__(self, n_images: int = 9, method: str = 'improvedtangent'):
        self.n_images = n_images
        self.method = method # 'asaneb', 'neb', etc.

    def run_neb(self, reactant_atoms: Atoms, product_atoms: Atoms, work_dir: str) -> List[Atoms]:
        """
        Runs an NEB calculation from reactant to product.
        Returns the list of optimized images.
        """
        os.makedirs(work_dir, exist_ok=True)
        
        # Create images
        images = [reactant_atoms.copy() for _ in range(self.n_images)]
        for img in images:
            img.calc = TBLite(method='GFN2-xTB', electronic_temperature=1000)
            
        # Interpolate
        neb = NEB(images, climb=True, method=self.method)
        neb.interpolate('idpp')
        
        # Optimize
        optimizer = BFGS(neb, trajectory=os.path.join(work_dir, 'neb.traj'), 
                         logfile=os.path.join(work_dir, 'neb.log'))
        optimizer.run(fmax=0.05) # Fast screening tolerance
        
        return images

    @staticmethod
    def get_ts_candidate(images: List[Atoms]) -> Atoms:
        """Finds the image with the highest potential energy."""
        energies = [img.get_potential_energy() for img in images]
        ts_idx = np.argmax(energies)
        return images[ts_idx]

    @staticmethod
    def calculate_barrier(images: List[Atoms]) -> float:
        """Calculates the electronic energy barrier (in eV)."""
        energies = [img.get_potential_energy() for img in images]
        return max(energies) - energies[0]
