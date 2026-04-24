import subprocess
import os
from ase import Atoms
from typing import Dict, Any

class IRCValidator:
    """Validates a TS by running Intrinsic Reaction Coordinate (IRC)."""
    
    def __init__(self, xtb_path: str = "xtb"):
        self.xtb_path = xtb_path

    def run_irc(self, ts_xyz: str, work_dir: str) -> Dict[str, Any]:
        """
        Runs xTB --irc.
        """
        os.makedirs(work_dir, exist_ok=True)
        
        # Command: xtb ts.xyz --irc --gfn 2
        cmd = [self.xtb_path, ts_xyz, "--irc", "--gfn", "2", "--etemp", "1000"]
        result = subprocess.run(cmd, cwd=work_dir, check=False, capture_output=True, text=True)
        
        if result.returncode != 0:
             raise RuntimeError(f"xTB IRC failed with exit code {result.returncode}:\n{result.stderr}")
        
        # xTB produces irc_forward.xyz and irc_backward.xyz
        results = {
            "forward": os.path.join(work_dir, "irc_forward.xyz"),
            "backward": os.path.join(work_dir, "irc_backward.xyz"),
        }
        
        return results
