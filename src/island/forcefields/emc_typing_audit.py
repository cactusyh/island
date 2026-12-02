"""Read native EMC typing traces even when strict parameter assignment fails.

Diagnostic only: no parameter fallback, packing, model export or MD. Trace site
IDs are checked against the exact explicit-H SMILES writer traversal.
"""

import gzip
import json
import os
import re
from hashlib import sha256
from pathlib import Path

from rdkit import Chem

from island.forcefields._emc_graph_input import chemical_input, emc_groups
from island.forcefields.chemical_gaps import reported_terms
from island.forcefields.emc import FIELDS, _field_sources, _run


def parse_types(log, orders):
    current = None
    result = {}
    for line in log.splitlines():
        site = re.search(
            r"core/field/apply/rules.c:\d+ \[([^]]+)\] site = (\d+),", line
        )
        if site:
            current = site[1], int(site[2])
        typed = re.search(
            r"^core/field/apply/rules.c:\d+ type\[(\d+)\] = (\S+)\s*$", line
        )
        if not typed:
            continue
        if current is None or current[1] != int(typed[1]):
            raise ValueError("Unbound native typing trace")
        group, index = current
        if group not in orders or not 0 <= index < len(orders[group]):
            raise ValueError("Native typing site outside input traversal")
        atom = orders[group][index]
        if atom in result:
            raise ValueError("Repeated native typing site")
        result[atom] = typed[2]
    return result


def trace_typing(
    graph, family, directory, *, field_dir=None, timeout=30, traversal="input"
):
    if family not in ("pcff", "opls"):
        raise ValueError("Typing audit supports all-atom PCFF and OPLS only")
    if type(timeout) not in (int, float) or not 0 < timeout < float("inf"):
        raise ValueError("Finite positive audit timeout required")
    root, binary, source, hashes = _field_sources(FIELDS[family], None, field_dir)
    mol, sites, _ = chemical_input(graph)
    mol = Chem.AddHs(mol)
    sites.extend(range(max(sites) + 1, max(sites) + 1 + mol.GetNumAtoms() - len(sites)))
    groups, orders = emc_groups(mol, False, False, traversal=traversal)
    out = Path(directory).resolve()
    out.mkdir(parents=True, exist_ok=False)
    script = (
        f"ITEM OPTIONS\nfield {FIELDS[family]}\nfield_debug true\nfield_error true\n"
        "number true\nsystem_charge false\nITEM END\nITEM GROUPS\n"
        + "".join(f"{name} {smiles}\n" for name, smiles in groups.items())
        + "ITEM END\nITEM CLUSTERS\n"
        + "".join(f"{name} {name} 1\n" for name in groups)
        + "ITEM END\n"
    )
    (out / "chain.esh").write_text(script)
    env = {**os.environ, "EMC_ROOT": str(root)}
    setup = _run(
        [
            "perl",
            root / "scripts/emc.pl",
            f"-field_location={source}",
            "-seed=173",
            "chain.esh",
        ],
        out,
        env,
        timeout=timeout,
    )
    (out / "setup.log").write_text(setup)
    build = (out / "build.emc").read_text()
    marker = '\nput\t\t= {name -> "debug"};'
    if marker not in build:
        raise ValueError("Unexpected native script: cannot isolate typing/application")
    build = build.split(marker, 1)[0] + "\n"
    if not re.search(r"mode\s*-> apply", build) or not re.search(
        r"error\s*-> true", build
    ):
        raise ValueError("Strict native parameter application required")
    (out / "audit.emc").write_text(build)
    # _run truncates failure logs. Write the full native stdout externally, while
    # preserving its timeout/process-group behavior and fail-closed exit status.
    with (out / "native.log").open("w") as handle:
        import subprocess

        process = subprocess.Popen(
            [str(binary), "audit.emc"],
            cwd=out,
            env=env,
            stdout=handle,
            stderr=subprocess.STDOUT,
            start_new_session=True,
        )
        try:
            code = process.wait(timeout=timeout)
        except subprocess.TimeoutExpired:
            import signal

            os.killpg(process.pid, signal.SIGKILL)
            process.wait()
            raise TimeoutError("Native typing audit timed out") from None
    log = (out / "native.log").read_text(errors="replace")
    parameter = source / (
        "cff/pcff/pcff.frc" if family == "pcff" else FIELDS[family] + ".prm"
    )
    if str(parameter.resolve()) not in re.findall(
        r"(?m)^Info: importing '([^']+)'", log
    ):
        raise ValueError("Native trace did not confirm source import")
    types = parse_types(log, orders)
    records = [
        {
            "index": i,
            "site": sites[i],
            "element": a.GetSymbol(),
            "formal_charge": a.GetFormalCharge(),
            "type": types.get(i),
        }
        for i, a in enumerate(mol.GetAtoms())
    ]
    result = {
        "diagnostic_only": True,
        "field_sha256": hashes,
        "input_smiles": Chem.MolToSmiles(mol, canonical=False, isomericSmiles=True),
        "groups": groups,
        "orders": orders,
        "atoms": records,
        "bonds": [
            {
                "sites": [b.GetBeginAtomIdx(), b.GetEndAtomIdx()],
                "order": b.GetBondTypeAsDouble(),
            }
            for b in mol.GetBonds()
        ],
        # EMC emits a bound record even when no rule selected a real type.
        "typed_complete": len(types) == mol.GetNumAtoms()
        and all(t != ">empty<" for t in types.values()),
        "untyped_sites": [r["site"] for r in records if r["type"] in (None, ">empty<")],
        "native_application_exit_code": code,
        "reported_missing_terms": reported_terms(log),
        "native_log_sha256": sha256(log.encode()).hexdigest(),
        "simulation_readiness": "not_assessed",
    }
    with gzip.open(out / "native.log.gz", "wt") as h:
        h.write(log)
    (out / "native.log").unlink()
    (out / "trace.json").write_text(json.dumps(result, indent=2) + "\n")
    return result
