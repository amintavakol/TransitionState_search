from ase import Atoms
from ase.mep import NEB
from tblite.ase import TBLite
import traceback

try:
    r = Atoms('H2', positions=[[0,0,0], [0,0,0.7]])
    p = Atoms('H2', positions=[[0,0,0], [0,0,1.5]])
    images = [r.copy() for _ in range(5)]
    for img in images:
        img.calc = TBLite(method='GFN2-xTB')
    
    print("Attempting NEB init...")
    neb = NEB(images, climb=True)
    print("NEB init success")
except Exception:
    traceback.print_exc()
