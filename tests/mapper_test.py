from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem import rdFMCS


def map_atoms(reactants_smiles, products_smiles):
    """
    Perform atom mapping between reactants and products.
    
    Args:
        reactants_smiles (str): SMILES string of reactants (molecules separated by '.')
        products_smiles (str): SMILES string of products (molecules separated by '.')
    
    Returns:
        tuple: (mapped_reactants_smiles, mapped_products_smiles)
               Returns None if mapping fails
    """
    # Parse reactants and products
    reactants = Chem.MolFromSmiles(reactants_smiles)
    products = Chem.MolFromSmiles(products_smiles)
    
    if reactants is None or products is None:
        return None
    
    # Add hydrogens
    reactants = Chem.AddHs(reactants)
    products = Chem.AddHs(products)
    
    # Find the mapping
    mcs = rdFMCS.FindMCS([reactants, products])
    
    if mcs is None:
        return None
    
    # Get the matched atoms
    match_reactants = reactants.GetSubstructMatch(Chem.MolFromSmarts(mcs.smartsString))
    match_products = products.GetSubstructMatch(Chem.MolFromSmarts(mcs.smartsString))
    
    if not match_reactants or not match_products:
        return None
    
    # Create mapping dictionary
    atom_map = {}
    for r_idx, p_idx in zip(match_reactants, match_products):
        atom_map[r_idx] = p_idx
    
    # Apply atom mapping to reactants
    for atom in reactants.GetAtoms():
        if atom.GetIdx() in atom_map:
            atom.SetAtomMapNum(atom.GetIdx() + 1)
    
    # Apply atom mapping to products based on mapping
    reverse_map = {v: k for k, v in atom_map.items()}
    for atom in products.GetAtoms():
        if atom.GetIdx() in reverse_map:
            atom.SetAtomMapNum(reverse_map[atom.GetIdx()] + 1)
    
    # Remove hydrogens for output
    reactants = Chem.RemoveHs(reactants)
    products = Chem.RemoveHs(products)
    
    # Get SMILES with atom mapping
    mapped_reactants = Chem.MolToSmiles(reactants)
    mapped_products = Chem.MolToSmiles(products)
    
    return mapped_reactants, mapped_products


if __name__ == "__main__":
    # Example usage
    reactants = "[H:20][OH+:21]C1C2CCC(C2)O1.[Br-:10]"
    products = "[H:20][Br:10].C1CC2CC1C(O2)[OH:21]"
    
    result = map_atoms(reactants, products)
    if result:
        mapped_r, mapped_p = result
        print(f"Mapped reactants: {mapped_r}")
        print(f"Mapped products: {mapped_p}")
        print(f"{mapped_r}>>{mapped_p}")
    else:
        print("Atom mapping failed")