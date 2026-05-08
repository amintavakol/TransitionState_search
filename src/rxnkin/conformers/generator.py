import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from typing import List, Tuple, Optional

class ConformerGenerator:
    """Generates conformer ensembles for reactants and products."""
    
    def __init__(self, n_confs: int = 50, random_seed: int = 42):
        self.n_confs = n_confs
        self.random_seed = random_seed

    def generate(self, mol: Chem.Mol) -> List[Chem.Mol]:
        """Generates an ensemble of conformers for a molecule."""
        # mol already has Hs from mapper
        params = AllChem.ETKDGv3()
        params.randomSeed = self.random_seed
        params.pruneRmsThresh = 0.5
        
        cids = AllChem.EmbedMultipleConfs(mol, numConfs=self.n_confs, params=params)
        
        if not cids:
             # Fallback
             AllChem.EmbedMolecule(mol, randomSeed=self.random_seed)
             cids = [0]
             
        AllChem.MMFFOptimizeMoleculeConfs(mol, numThreads=0)
        
        conformers = []
        for cid in cids:
            new_mol = Chem.Mol(mol)
            new_mol.RemoveAllConformers()
            new_mol.AddConformer(mol.GetConformer(cid), assignId=True)
            conformers.append(new_mol)
            
        return conformers

class IntelligentPairer:
    """Finds the best (R, P) pair for NEB initialization."""
    
    @staticmethod
    def get_best_pair(reactants: List[Chem.Mol], products: List[Chem.Mol], mapping: dict) -> Tuple[Chem.Mol, Chem.Mol, float]:
        """
        Finds the (R, P) pair that minimizes RMSD after alignment.
        Assumes atoms are already matched in index space.
        """

        best_rmsd = float('inf')
        best_pair = (None, None)
        
        n_atoms = reactants[0].GetNumAtoms() if reactants else 0
        atom_map = [(i, i) for i in range(n_atoms)]
        
        for r_conf in reactants:
            for p_conf in products:
                # Create a copy of p_conf to align it without modifying original in list
                p_copy = Chem.Mol(p_conf)
                
                rmsd = AllChem.AlignMol(p_copy, r_conf, atomMap=atom_map)
                
                if rmsd < best_rmsd:
                    best_rmsd = rmsd
                    best_pair = (r_conf, p_copy)
                    
        return best_pair[0], best_pair[1], best_rmsd
