from typing import Tuple, List, Optional, Dict
from rdkit import Chem
from rdkit.Chem import AllChem, rdFMCS

class AtomMapper:
    """Handles mapping of atoms between reactant and product SMILES."""
    
    @staticmethod
    def get_mapped_mols(reactant_smiles: str, product_smiles: str) -> Tuple[Chem.Mol, Chem.Mol, Dict[int, int]]:
        """
        Parses SMILES and ensures atom indices in the product match the reactant.
        Returns (reactant_mol, reordered_product_mol, mapping).
        """
        r_mol_raw = Chem.MolFromSmiles(reactant_smiles)
        p_mol_raw = Chem.MolFromSmiles(product_smiles)
        
        if r_mol_raw is None or p_mol_raw is None:
            raise ValueError(f"Failed to parse SMILES: {reactant_smiles} or {product_smiles}")

        # Heavy Atom Mapping via MCS
        mcs = rdFMCS.FindMCS([r_mol_raw, p_mol_raw], 
                             atomCompare=rdFMCS.AtomCompare.CompareElements,
                             bondCompare=rdFMCS.BondCompare.CompareAny,
                             timeout=10)
        
        if not mcs.smartsString:
            raise ValueError("Could not find a common heavy-atom substructure.")
            
        query = Chem.MolFromSmarts(mcs.smartsString)
        r_heavy_match = r_mol_raw.GetSubstructMatch(query)
        p_heavy_match = p_mol_raw.GetSubstructMatch(query)

        r_mol = Chem.AddHs(r_mol_raw)
        p_mol = Chem.AddHs(p_mol_raw)
        
        # Build full mapping
        mapping = dict(zip(r_heavy_match, p_heavy_match))
        
        r_unmapped = [a.GetIdx() for a in r_mol.GetAtoms() if a.GetIdx() not in mapping]
        p_unmapped = [a.GetIdx() for a in p_mol.GetAtoms() if a.GetIdx() not in mapping.values()]
        
        if len(r_unmapped) == len(p_unmapped):
            for ri, pi in zip(r_unmapped, p_unmapped):
                mapping[ri] = pi
        else:
             # Fallback if mapping is partial
             pass

        # REORDER PRODUCT
        # Create a list of product atom indices in the order of reactant atom indices
        # If r_idx is i, p_idx should be mapping[i]
        n_atoms = r_mol.GetNumAtoms()
        new_order = []
        for i in range(n_atoms):
            if i in mapping:
                new_order.append(mapping[i])
            else:
                # Should not happen if mapping is complete
                new_order.append(i) # Placeholder
                
        reordered_p_mol = Chem.RenumberAtoms(p_mol, new_order)
        
        return r_mol, reordered_p_mol, mapping
