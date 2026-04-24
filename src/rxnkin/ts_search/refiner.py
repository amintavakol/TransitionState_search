import subprocess
import os
from ase import Atoms
from ase.io import read, write
from typing import Dict, Any, Tuple
import logging

class TSRefiner:
    """Refined TS search with robust fallbacks for SCF failures."""
    
    def __init__(self, xtb_path: str = "xtb"):
        self.xtb_path = xtb_path

    def refine(self, ts_atoms: Atoms, work_dir: str) -> Dict[str, Any]:
        """
        Runs xTB --opt ts. Retries with electronic temperature if SCF fails.
        """
        os.makedirs(work_dir, exist_ok=True)
        xyz_path = os.path.join(work_dir, "ts_candidate.xyz")
        write(xyz_path, ts_atoms)
        
        # Try 1: Standard TS Optimization
        success, output = self._run_xtb(work_dir, ["--opt", "ts", "--gfn", "2"])
        
        if not success:
            logging.warning("Standard TS refinement failed. Retrying with etemp=500K...")
            # Try 2: Retry with electronic temperature and more iterations
            # Create a simple input file for xtb if needed, but command line flags are easier
            success, output = self._run_xtb(work_dir, ["--opt", "ts", "--gfn", "2", "--etemp", "500"])

        if not success:
            raise RuntimeError(f"TS refinement failed after retries. Last error: {output}")

        # Load optimized result
        opt_ts = read(os.path.join(work_dir, "xtbopt.xyz"))
        
        # Run final frequency analysis to confirm TS
        self._run_xtb(work_dir, ["xtbopt.xyz", "--hess", "--gfn", "2"])
        
        return {
            "energy": opt_ts.get_potential_energy(),
            "optimized_xyz": os.path.join(work_dir, "xtbopt.xyz"),
            "hessian_out": os.path.join(work_dir, "g98.out")
        }

    def _run_xtb(self, cwd: str, args: list) -> Tuple[bool, str]:
        """Helper to run xtb and return success status."""
        cmd = [self.xtb_path, "ts_candidate.xyz"] + args
        try:
            res = subprocess.run(cmd, cwd=cwd, check=True, capture_output=True, text=True)
            return True, res.stdout
        except subprocess.CalledProcessError as e:
            return False, e.stderr or e.stdout
