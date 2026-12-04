"""Explicit, replayable finite-chain geometry settings and provenance."""

from dataclasses import asdict, dataclass, field

from island.conformations.graph_templates import GraphTemplateSettings


@dataclass(frozen=True)
class RecipeConformation:
    method: str = "etkdg"
    auto_atom_threshold: int = 300
    settings: dict = field(default_factory=dict)

    def __post_init__(self):
        if self.method not in ("etkdg", "graph_templates", "auto"):
            raise ValueError("Unknown conformation method")
        if type(self.auto_atom_threshold) is not int or self.auto_atom_threshold < 1:
            raise ValueError("auto_atom_threshold must be a positive integer")
        if self.method == "etkdg" and self.settings:
            raise ValueError("Graph-template settings require graph_templates or auto")
        normalized = asdict(GraphTemplateSettings(**self.settings))
        object.__setattr__(
            self, "settings", normalized if self.method != "etkdg" else {}
        )


def generate(mol, config, seed, *, random_coordinates=False):
    import time

    from rdkit import Chem
    from rdkit.Chem import AllChem

    from island.conformations.graph_templates import grow_graph
    from island.forcefields._emc_graph_input import graph_input

    method = config.method
    if method == "auto":
        method = (
            "graph_templates"
            if mol.GetNumAtoms() >= config.auto_atom_threshold
            else "etkdg"
        )
    if method == "graph_templates":
        result, record = grow_graph(
            mol, seed=seed, settings=GraphTemplateSettings(**config.settings)
        )
    else:
        start = time.monotonic()
        candidate = Chem.Mol(mol)
        candidate.RemoveAllConformers()
        if random_coordinates:
            parameters = AllChem.ETKDGv3()
            parameters.randomSeed = seed
            parameters.useRandomCoords = True
            if AllChem.EmbedMolecule(candidate, parameters) != 0:
                raise ValueError("Random-coordinate ETKDG failed")
        source = graph_input(candidate, seed)
        result = source.mol
        result.RemoveAllConformers()
        conf = Chem.Conformer(result.GetNumAtoms())
        for i, point in enumerate(source.xyz):
            conf.SetAtomPosition(i, point)
        result.AddConformer(conf)
        record = {
            "method": method,
            "seed": seed,
            "seconds": time.monotonic() - start,
            "random_coordinates": random_coordinates,
        }
    record["requested"] = asdict(config)
    record["atoms"] = result.GetNumAtoms()
    record["status"] = "completed"
    return result, record
