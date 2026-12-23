"""Write web/src/tables.json: the solver's lookup tables and the U1's start and end code,
so the web app and the package print the same thing."""
import json
from pathlib import Path

import numpy as np

from doppel.materials import FILAMENTS
from doppel.solve import HU_GRID, SingleFilamentBaseline, Solver, hu
from doppel.u1 import END, START


def main():
    sv, base = Solver(), SingleFilamentBaseline()

    def predicted(s):
        return np.round(hu(s.fractions @ s.fil_mu.T, s.mu_water), 1).tolist()

    tables = {
        "hu0": int(HU_GRID[0]),
        "filaments": [{"name": f.name, "tool": f.toolhead, "note": f.note, "density": f.density}
                      for f in FILAMENTS],
        "fractions": sv.fractions.tolist(),
        "target": np.round(hu(sv.target_mu, sv.mu_water), 1).tolist(),
        "doppel": predicted(sv),
        "single": predicted(base),
        "fil_mu": sv.fil_mu.tolist(),
        "mu_water": sv.mu_water.tolist(),
        "start": START,
        "end": END,
    }
    out = Path(__file__).resolve().parent.parent / "web" / "src" / "tables.json"
    out.write_text(json.dumps(tables, separators=(",", ":")))
    print(f"wrote {out} ({out.stat().st_size / 1e3:.0f} kB)")


if __name__ == "__main__":
    main()
