"""Reference tissues (ICRU Report 46 compositions) and the filament library."""
from dataclasses import dataclass, field

from .physics import blend, mass_fractions

PLA = mass_fractions({"C": 3, "H": 4, "O": 2})
CACO3 = mass_fractions({"Ca": 1, "C": 1, "O": 3})
HYDROXYAPATITE = mass_fractions({"Ca": 10, "P": 6, "O": 26, "H": 2})
WATER = mass_fractions({"H": 2, "O": 1})


@dataclass(frozen=True)
class Material:
    name: str
    composition: dict
    density: float
    note: str = ""


# Ordered by CT number. Lung is inflated lung tissue at its in-vivo density.
TISSUES = [
    Material("lung", {"H": .103, "C": .105, "N": .031, "O": .749, "Na": .002, "P": .002,
                      "S": .003, "Cl": .003, "K": .002}, 0.26),
    Material("adipose", {"H": .114, "C": .598, "N": .007, "O": .278, "Na": .001, "S": .001,
                         "Cl": .001}, 0.95),
    Material("muscle", {"H": .102, "C": .143, "N": .034, "O": .710, "Na": .001, "P": .002,
                        "S": .003, "Cl": .001, "K": .004}, 1.05),
    Material("spongiosa", {"H": .085, "C": .404, "N": .028, "O": .367, "Na": .001, "Mg": .001,
                           "P": .034, "S": .002, "Cl": .002, "K": .001, "Ca": .074,
                           "Fe": .001}, 1.18),
    Material("cortical", {"H": .034, "C": .155, "N": .042, "O": .435, "Na": .001, "Mg": .002,
                          "P": .103, "S": .003, "Ca": .225}, 1.92),
]


@dataclass(frozen=True)
class Filament(Material):
    toolhead: int = 0
    measured: bool = False
    tags: tuple = field(default_factory=tuple)


# Printed (solid) densities are vendor or literature values, not yet measured on a U1.
FILAMENTS = [
    Filament("TPU 95A", {"H": .087, "C": .650, "N": .040, "O": .223}, 1.20,
             "generic polyether TPU, composition approximate", toolhead=0),
    Filament("PLA", PLA, 1.24, "", toolhead=1),
    Filament("HA-PLA 50%", blend([(HYDROXYAPATITE, .5), (PLA, .5)]), 1.85,
             "hydroxyapatite-filled PLA, 50 wt%", toolhead=2),
    Filament("Bi2O3-PLA 20%", blend([(mass_fractions({"Bi": 2, "O": 3}), .2), (PLA, .8)]), 1.50,
             "bismuth-oxide-filled PLA, 20 wt% (radiopaque)", toolhead=3),
]

STONE = Filament("Stone-PLA 50%", blend([(CACO3, .5), (PLA, .5)]), 1.70,
                 "calcium-carbonate-filled PLA as in PixelPrint (StoneFil)", toolhead=2)
