"""Validated JSON inputs for periodic polymer recipe runs."""

from dataclasses import InitVar, asdict, dataclass, field
from math import isfinite

from island.forcefields.emc import FIELDS
from island.forcefields.radonpy import FAMILIES, QM_CHARGES

from .recipe_equilibration import RecipeEquilibration


def positive(value, name, *, integer=False):
    if (
        isinstance(value, bool)
        or not isinstance(value, (int, float))
        or not isfinite(value)
        or value <= 0
        or (integer and type(value) is not int)
    ):
        raise ValueError(
            f"{name} must be a positive {'integer' if integer else 'number'}"
        )


@dataclass(frozen=True)
class RecipeForceField:
    name: str
    charge: str | None = None
    profile: str | None = None
    field_dir: str | None = None
    backend: str | None = None
    fragment_radius: int | None = None
    model: InitVar[str | None] = None

    def __post_init__(self, model):
        from island.forcefields.models import PROFILE_FIELDS, normalize_selector

        if model is not None and self.field_dir is not None:
            raise ValueError("Select a named model or a preinstalled field_dir")
        profile, backend = normalize_selector(
            self.name,
            model=model,
            profile=self.profile,
            backend=self.backend,
        )
        if backend == "opls-fragments":
            backend = "fragments"
        object.__setattr__(self, "profile", profile)
        object.__setattr__(self, "backend", backend)
        if self.backend not in (None, "fragments", "pfpe"):
            raise ValueError("Recipe backend must be native (null), fragments or pfpe")
        if self.backend == "pfpe" and (
            self.name != "opls"
            or any(
                v is not None
                for v in (
                    self.profile,
                    self.field_dir,
                    self.charge,
                    self.fragment_radius,
                )
            )
        ):
            raise ValueError(
                "PFPE recipes require opls without profile/charge/field overrides"
            )
        if self.backend == "fragments":
            if self.name != "opls" or self.profile not in (
                "opls-polymer-v6",
                "opls-polymer-v7",
                "opls-polymer-v8",
            ):
                raise ValueError(
                    "Fragment recipes require an explicit OPLS v6-v8 profile"
                )
            if self.fragment_radius is not None and (
                type(self.fragment_radius) is not int or self.fragment_radius < 11
            ):
                raise ValueError("Fragment radius must be an integer >= 11")
        elif self.fragment_radius is not None:
            raise ValueError("fragment_radius requires the fragments backend")
        if self.name not in (*FIELDS, *FAMILIES):
            raise ValueError(f"Unknown force field {self.name}")
        if self.name in FAMILIES:
            if self.charge not in ("gasteiger", "zero", *QM_CHARGES):
                raise ValueError("GAFF recipes require an explicit charge method")
            if self.profile or self.field_dir:
                raise ValueError("EMC profiles and field_dir apply to PCFF/OPLS")
        elif self.charge is not None:
            raise ValueError(
                "PCFF/OPLS use charges from their selected parameter library"
            )
        if self.profile and (
            self.field_dir or PROFILE_FIELDS.get(self.profile) != FIELDS.get(self.name)
        ):
            raise ValueError(
                "Profile must match the field and requires its own installed directory"
            )


@dataclass(frozen=True)
class RecipeMD:
    temperature_k: float = 300.0
    pressure_atm: float = 1.0
    timestep_fs: float = 0.5
    nvt_steps: int = 1000
    npt_steps: int = 4000
    production_steps: int = 4000
    production_ensemble: str = "npt"
    sample_every: int = 100
    segment_steps: int = 2000
    kspace_accuracy: float | None = None
    lammps_threads: int = 1
    minimization: object | None = None
    preparation: object | None = None

    def __post_init__(self):
        from .recipe_preparation import RecipeMinimization, RecipePreparation

        for name, kind in (
            ("minimization", RecipeMinimization),
            ("preparation", RecipePreparation),
        ):
            value = getattr(self, name)
            if isinstance(value, dict):
                object.__setattr__(self, name, kind(**value))
            elif value is not None and not isinstance(value, kind):
                raise ValueError(name + " requires validated settings")
        positive(self.lammps_threads, "lammps_threads", integer=True)
        if self.kspace_accuracy is not None and (
            type(self.kspace_accuracy) not in (int, float)
            or not isfinite(self.kspace_accuracy)
            or not 0 < self.kspace_accuracy < 1
        ):
            raise ValueError("kspace_accuracy must be finite and between zero and one")
        for name in ("temperature_k", "timestep_fs"):
            positive(getattr(self, name), name)
        if type(self.pressure_atm) not in (int, float) or not isfinite(
            self.pressure_atm
        ):
            raise ValueError("pressure_atm must be finite")
        for name in (
            "nvt_steps",
            "npt_steps",
            "production_steps",
            "sample_every",
            "segment_steps",
        ):
            positive(getattr(self, name), name, integer=True)
        if self.production_ensemble not in ("nvt", "npt"):
            raise ValueError("production_ensemble must be nvt or npt")


@dataclass(frozen=True)
class PolymerRecipe:
    architecture: str
    forcefield: RecipeForceField
    polymer: dict | None = None
    components: list[dict] | None = field(default=None, kw_only=True)
    material: dict | None = field(default=None, kw_only=True)
    cure: dict | None = None
    chains: int = 1
    density_g_cm3: float = 0.5
    seed: int = 2026
    md: RecipeMD = field(default_factory=RecipeMD)
    equilibration: RecipeEquilibration | None = field(default=None, kw_only=True)
    conformation: object | None = field(default=None, kw_only=True)
    packing: object | None = field(default=None, kw_only=True)
    compression: object | None = field(default=None, kw_only=True)
    schema: int = 1

    def __post_init__(self):
        if self.architecture == "crosslinked" and (
            self.md.minimization or self.md.preparation
        ):
            raise ValueError("Explicit preparation currently requires finite recipes")
        if self.md.preparation is not None:
            cfg = self.md.preparation
            if self.packing is None:
                raise ValueError("Preparation holds require packing audit")
            if cfg.compression_hold_steps and self.compression is None:
                raise ValueError("Compression holds require compression settings")
            if any(
                n % self.md.sample_every
                for n in (cfg.initial_hold_steps, cfg.compression_hold_steps)
            ):
                raise ValueError("Preparation hold steps must align with sample_every")
        if self.compression is not None:
            from .recipe_compression import RecipeCompression

            if not isinstance(self.compression, RecipeCompression):
                raise ValueError("compression requires RecipeCompression settings")
            if self.packing is None or self.architecture == "crosslinked":
                raise ValueError(
                    "Compression requires a finite recipe with packing audit enabled"
                )
            if self.compression.density_targets_g_cm3[0] <= self.density_g_cm3:
                raise ValueError(
                    "First compression target must exceed the initial packing density"
                )
        if self.packing is not None:
            from .recipe_packing import RecipePacking

            if not isinstance(self.packing, RecipePacking):
                raise ValueError("packing requires RecipePacking settings")
            if self.architecture == "crosslinked":
                raise ValueError(
                    "Packing geometry acceptance currently requires finite molecules"
                )
        if self.conformation is not None:
            from .recipe_conformation import RecipeConformation

            if not isinstance(self.conformation, RecipeConformation):
                raise ValueError("conformation requires RecipeConformation settings")
            if self.architecture == "crosslinked":
                raise ValueError(
                    "Conformation selection currently applies to finite-chain recipes"
                )
        if self.forcefield.backend == "pfpe" and self.architecture == "crosslinked":
            raise ValueError("PFPE source does not cover reactive crosslinked recipes")
        if (
            self.forcefield.backend == "fragments"
            and self.architecture == "crosslinked"
        ):
            raise ValueError(
                "Fragment recipes currently support finite components; cure-library compilation remains native"
            )
        if (
            self.equilibration
            and self.equilibration.steps_per_segment % self.md.sample_every
        ):
            raise ValueError("Equilibration segment must align with sample_every")
        if self.schema != 1 or type(self.schema) is not int:
            raise ValueError("Unsupported recipe schema")
        if self.architecture not in (
            "homopolymer",
            "block",
            "branched",
            "star",
            "comb",
            "copolymer",
            "mixture",
            "crosslinked",
            "molecule",
        ):
            raise ValueError("Unknown polymer architecture")
        positive(self.chains, "chains", integer=True)
        positive(self.seed, "seed", integer=True)
        positive(self.density_g_cm3, "density_g_cm3")
        if self.seed > 900_000_000:
            raise ValueError("seed exceeds the LAMMPS velocity seed range")
        if self.architecture == "mixture":
            if (
                self.polymer is not None
                or self.cure is not None
                or self.components is None
                or self.chains != 1
            ):
                raise ValueError(
                    "Mixtures use components and per-component chain counts"
                )
            from .recipe_chains import expand

            expand(self)
            return
        if self.components is not None:
            raise ValueError("Components require mixture architecture")
        if self.architecture == "crosslinked":
            if self.polymer is not None or self.cure is None or self.chains != 1:
                raise ValueError("Crosslinked recipes specify component counts in cure")
            if self.forcefield.name not in ("gaff", "gaff2") and FIELDS.get(
                self.forcefield.name
            ) not in ("pcff", "opls/2024/opls-aa"):
                raise ValueError(
                    "Periodic reaction templates currently support PCFF and 2024 OPLS-AA"
                )
            if {"seed", "packing_density"} & self.cure.keys():
                raise ValueError("Specify seed and density_g_cm3 at recipe level")
            cfg = self.cure_config()

            if self.forcefield.name in ("gaff", "gaff2"):
                if self.forcefield.charge != "gasteiger":
                    raise ValueError("Periodic GAFF cure requires Gasteiger charges")
            elif (
                (cfg.components is not None and not cfg.silane)
                or cfg.epoxy_smiles != cfg.template.substrate
                or cfg.hardener_smiles != cfg.template.hardener
            ):
                raise ValueError("Custom reaction monomers require GAFF/GAFF2")
            if cfg.silane and (
                self.forcefield.name != "pcff"
                or self.forcefield.profile != "pcff-vinyl-siloxane-v1"
                and not self.forcefield.field_dir
            ):
                raise ValueError(
                    "Hydrosilylation requires the pcff-vinyl-siloxane-v1 field"
                )
            if (
                cfg.petmp
                and self.forcefield.name not in ("gaff", "gaff2")
                and FIELDS.get(self.forcefield.name) != "pcff"
                and not (
                    FIELDS.get(self.forcefield.name) == "opls/2024/opls-aa"
                    and (
                        self.forcefield.profile == "opls-epoxy-thiol-v1"
                        or self.forcefield.field_dir
                    )
                )
            ):
                raise ValueError(
                    "PETMP requires PCFF, GAFF/GAFF2, or the opls-epoxy-thiol-v1 field"
                )
        elif self.polymer is None or self.cure is not None:
            raise ValueError("Finite-chain recipes require polymer and omit cure")
        else:
            self.polymer_spec()

    @classmethod
    def from_dict(cls, value):
        from copy import deepcopy

        value = deepcopy(value)
        if value.get("schema") == 2:
            from .material_input import normalize_material

            value = normalize_material(value)
        value["forcefield"] = RecipeForceField(**value["forcefield"])
        value["md"] = RecipeMD(**value.get("md", {}))
        if value.get("conformation") is not None:
            from .recipe_conformation import RecipeConformation

            value["conformation"] = RecipeConformation(**value["conformation"])
        if value.get("packing") is not None:
            from .recipe_packing import RecipePacking

            value["packing"] = RecipePacking(**value["packing"])
        if value.get("compression") is not None:
            from .recipe_compression import RecipeCompression

            value["compression"] = RecipeCompression(**value["compression"])
        if value.get("equilibration") is not None:
            value["equilibration"] = RecipeEquilibration(**value["equilibration"])
        result = cls(**value)
        if result.material is not None:
            from .material_input import normalize_material

            source = result.payload()
            material = source.pop("material")
            for key in ("architecture", "polymer", "cure", "chains"):
                source.pop(key)
            source.update(
                schema=2,
                components=material["input_components"],
                reaction=material["reaction"],
            )
            expected = normalize_material(source)
            if expected.pop("material") != material:
                raise ValueError(
                    "Material realization differs from its input components"
                )
            actual = result.payload()
            actual.pop("material")
            if cls.from_dict(expected).payload() != actual:
                raise ValueError("Material input differs from the execution recipe")
        return result

    def polymer_spec(self):
        from island.forcefields.assignment_core.schema import Branch, PolymerSpec

        if self.architecture == "molecule":
            from .material_input import capped_molecule

            if set(self.polymer) != {"smiles"}:
                raise ValueError("Molecule architecture requires only smiles")
            capped_molecule(self.polymer["smiles"])
            return None
        data = dict(self.polymer)
        repeats = data.pop("repeat_units")
        dp = data.pop("dp", None)
        blocks = data.pop("blocks", None)
        sequence = data.pop("sequence", None)
        if sum(v is not None for v in (dp, blocks, sequence)) != 1:
            raise ValueError("Specify exactly one of dp, blocks or sequence")
        if blocks is not None:
            sequence = []
            for label, count in blocks:
                positive(count, "block length", integer=True)
                sequence.extend([label] * count)
        if sequence is not None:
            dp = len(sequence)
        # Source repeat indices are stable before adding explicit caps/branches.
        # Resolve them to the same pre-edit heavy-site IDs used by the graph core.
        labels = sequence or [next(iter(repeats))] * dp
        raw_branches = data.pop("branches", [])
        resolved = []
        for raw in raw_branches:
            b = dict(raw)
            if "anchor_repeat" in b or "anchor_atom" in b:
                from island.chemistry.psmiles import parse_psmiles

                if "anchor_site" in b:
                    raise ValueError("Choose anchor_site or anchor_repeat/anchor_atom")
                if not {"anchor_repeat", "anchor_atom"} <= b.keys():
                    raise ValueError("Both anchor_repeat and anchor_atom are required")
                repeat_index, atom_index = b.pop("anchor_repeat"), b.pop("anchor_atom")
                if (
                    type(repeat_index) is not int
                    or not 0 <= repeat_index < dp
                    or type(atom_index) is not int
                ):
                    raise ValueError("Invalid branch repeat/atom index")
                atoms = {
                    label: [
                        a.GetIdx()
                        for a in parse_psmiles(ps).mol.GetAtoms()
                        if a.GetAtomicNum()
                    ]
                    for label, ps in repeats.items()
                }
                if atom_index not in atoms[labels[repeat_index]]:
                    raise ValueError("Branch anchor must be a retained repeat atom")
                b["anchor_site"] = (
                    sum(len(atoms[label]) for label in labels[:repeat_index])
                    + atoms[labels[repeat_index]].index(atom_index)
                    + 1
                )
            resolved.append(Branch(**b))
        branches = tuple(resolved)
        if data.get("stereoregularity") is not None:
            from island.chemistry.stereoregularity import StereoRegularity

            data["stereoregularity"] = StereoRegularity(**data["stereoregularity"])
        spec = PolymerSpec(
            tuple(repeats.items()),
            dp,
            sequence=tuple(sequence or ()),
            branches=branches,
            stereo_seed=self.seed,
            **data,
        )
        if spec.crosslinks or spec.periodic_topology:
            raise ValueError("Use a crosslinked recipe for periodic reaction chemistry")
        if self.architecture == "homopolymer" and (len(repeats) != 1 or branches):
            raise ValueError("Homopolymer requires one repeat unit and no branches")
        if self.architecture == "block" and (len(set(spec.sequence)) < 2 or branches):
            raise ValueError(
                "Block recipe requires at least two repeat identities and no branches"
            )
        if self.architecture == "copolymer" and (len(repeats) < 2 or branches):
            raise ValueError(
                "Copolymer requires multiple repeat identities and no branches"
            )
        if self.architecture in ("branched", "star", "comb") and not branches:
            raise ValueError("Branched recipe requires attachment sites")
        anchors = {b.anchor_site for b in branches}
        if self.architecture == "star" and len(anchors) != 1:
            raise ValueError("Star recipes require one common branch anchor")
        if self.architecture == "comb" and len(anchors) < 2:
            raise ValueError("Comb recipes require at least two distinct graft anchors")
        return spec

    def cure_config(self):
        from island.epoxy.cure import CureConfig

        return CureConfig(
            **self.cure, seed=self.seed, packing_density=self.density_g_cm3
        )

    def payload(self):
        payload = asdict(self)
        for name in ("minimization", "preparation"):
            if getattr(self.md, name) is None:
                payload["md"].pop(name)
        if self.md.lammps_threads == 1:
            payload["md"].pop("lammps_threads")
        if self.md.kspace_accuracy is None:
            payload["md"].pop("kspace_accuracy")
        if self.material is None:
            payload.pop("material")
        if self.conformation is None:
            payload.pop("conformation")
        if self.packing is None:
            payload.pop("packing")
        else:
            payload["packing"] = self.packing.payload()
        if self.compression is None:
            payload.pop("compression")
        else:
            payload["compression"] = self.compression.payload()
        return payload
