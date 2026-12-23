"""Write web/src/tables.json (the solver's lookup tables and the U1's start and end code) and
web/src/physics.json (what the browser needs to solve them again for calibrated filaments),
so the web app and the package print the same thing."""
import json
from pathlib import Path

import numpy as np

from doppel.materials import FILAMENTS, TISSUES
from doppel.physics import mu, spectrum
from doppel.solve import CHECK_KVP, HU_GRID, SPECTRA_KVP, SingleFilamentBaseline, Solver, hu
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
    physics = {
        "kvp": CHECK_KVP,
        "fit": [CHECK_KVP.index(k) for k in SPECTRA_KVP],
        "spectra": [spectrum(k).tolist() for k in CHECK_KVP],
        "water": sv.check_water.tolist(),
        "tissues": [{"density": t.density, "mu": mu(t.composition, t.density).tolist()} for t in TISSUES],
        "filaments": sv.fil_mu_e.tolist(),
        "cost": sv.cost.tolist(),
        "tolerance": sv.tolerance_hu,
    }
    src = Path(__file__).resolve().parent.parent / "web" / "src"
    for name, data in (("tables.json", tables), ("physics.json", physics)):
        (src / name).write_text(json.dumps(data, separators=(",", ":")))
        print(f"wrote {src / name} ({(src / name).stat().st_size / 1e3:.0f} kB)")


if __name__ == "__main__":
    main()
