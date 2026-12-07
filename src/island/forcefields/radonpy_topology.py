"""Source-pinned GAFF2 topology indexing; parameter selection remains upstream.

The two assignment routines are adapted from RadonPy 0.2.11 ff/gaff.py.
Only duplicate lookup is changed. The upstream BSD notice follows.
"""

# Keep upstream expressions recognizable for review against the pinned source.
# ruff: noqa: F841, UP031, SIM118

# BSD 3-Clause License
#
# Copyright (c) 2023. RadonPy developers. All rights reserved.
# Copyright (c) 2022, RadonPy developers
# All rights reserved.
#
# Redistribution and use in source and binary forms, with or without
# modification, are permitted provided that the following conditions are met:
#
# 1. Redistributions of source code must retain the above copyright notice, this
#    list of conditions and the following disclaimer.
#
# 2. Redistributions in binary form must reproduce the above copyright notice,
#    this list of conditions and the following disclaimer in the documentation
#    and/or other materials provided with the distribution.
#
# 3. Neither the name of the copyright holder nor the names of its
#    contributors may be used to endorse or promote products derived from
#    this software without specific prior written permission.
#
# THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
# AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
# IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
# DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE
# FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
# DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
# SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
# CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
# OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
# OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

import inspect
from hashlib import sha256
from pathlib import Path
from types import MethodType

SOURCE_SHA256 = {
    "gaff": "eef468a810a7857422819ade511cebbfa1e5e1aec6ae191029ad1dc7f2ab48a7",
    "gaff2": "c79fde63a9b0f53dfbb42a35fa4f5234afd051699cd83a1ac4b552655cc33fc3",
}


class _TermIndex:
    """Index only successfully appended terms, preserving failed lookup retries."""

    def __init__(self, attributes):
        self.attributes = attributes
        self.seen = set()
        self.indexed = 0

    def contains(self, rows, atoms):
        while self.indexed < len(rows):
            row = rows[self.indexed]
            ids = tuple(getattr(row, key) for key in self.attributes)
            self.seen.add(min(ids, ids[::-1]))
            self.indexed += 1
        ids = tuple(atom.GetIdx() for atom in atoms)
        return min(ids, ids[::-1]) in self.seen


def configure(engine, requested):
    """Bind optimized methods on this engine instance only, or retain native code."""
    from radonpy.ff import gaff, gaff2

    if requested not in ("auto", "native", "indexed"):
        raise ValueError("topology must be auto, native or indexed")
    sources = {
        name: sha256(Path(module.__file__).read_bytes()).hexdigest()
        for name, module in (("gaff", gaff), ("gaff2", gaff2))
    }
    supported = (
        type(engine) is gaff2.GAFF2
        and sources == SOURCE_SHA256
        and getattr(engine.assign_atypes, "__func__", None) is gaff.GAFF.assign_atypes
        and getattr(engine.assign_dtypes, "__func__", None) is gaff.GAFF.assign_dtypes
    )
    # Reject runtime replacements too: files on disk alone are insufficient.
    if supported:
        for name in ("assign_atypes", "assign_dtypes"):
            method = getattr(engine, name)
            supported = supported and method.__func__.__module__ == gaff.__name__
            supported = (
                supported
                and Path(inspect.getsourcefile(method)).resolve()
                == Path(gaff.__file__).resolve()
            )
    if requested == "indexed" and not supported:
        raise ValueError(
            "Indexed topology requires the pinned native GAFF2 implementation"
        )
    selected = supported and requested != "native"
    if selected:
        engine.assign_atypes = MethodType(_assign_atypes, engine)
        engine.assign_dtypes = MethodType(_assign_dtypes, engine)
    return {
        "algorithm": "indexed-v1" if selected else "native",
        "requested": requested,
        "source_sha256": sources,
        "adapter_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
    }


def _assign_atypes(self, mol):
    """
    GAFF.assign_atypes

    GAFF specific angle typing rules.

    Args:
        mol: rdkit mol object

    Returns:
        boolean
    """
    from radonpy.core import utils

    index = _TermIndex("abc")
    result_flag = True
    mol.SetProp("angle_style", self.angle_style)
    alt_ptype = self.alt_ptype
    mol.angles = []

    for p in mol.GetAtoms():
        for p1 in p.GetNeighbors():
            for p2 in p.GetNeighbors():
                if p1.GetIdx() == p2.GetIdx():
                    continue
                unique = True
                atoms = [p1, p, p2]
                if index.contains(mol.angles, (p1, p, p2)):
                    unique = False
                if unique:
                    pt1 = p1.GetProp("ff_type")
                    pt = p.GetProp("ff_type")
                    pt2 = p2.GetProp("ff_type")
                    at = "%s,%s,%s" % (pt1, pt, pt2)

                    result = self.set_atype(
                        mol, a=p1.GetIdx(), b=p.GetIdx(), c=p2.GetIdx(), at=at
                    )

                    if not result:
                        alt1 = alt_ptype[pt1] if pt1 in alt_ptype.keys() else None
                        alt2 = alt_ptype[pt] if pt in alt_ptype.keys() else None
                        alt3 = alt_ptype[pt2] if pt2 in alt_ptype.keys() else None
                        if alt1 is None and alt2 is None and alt3 is None:
                            emp_result = self.empirical_angle_param(mol, p1, p, p2)
                            if not emp_result:
                                utils.radon_print(
                                    (
                                        "Can not assign this angle %s,%s,%s"
                                        % (pt1, pt, pt2)
                                    ),
                                    level=2,
                                )
                                result_flag = False
                            continue

                        at_alt = []
                        if alt1:
                            at_alt.append("%s,%s,%s" % (alt1, pt, pt2))
                        if alt2:
                            at_alt.append("%s,%s,%s" % (pt1, alt2, pt2))
                        if alt3:
                            at_alt.append("%s,%s,%s" % (pt1, pt, alt3))
                        if alt1 and alt2:
                            at_alt.append("%s,%s,%s" % (alt1, alt2, pt2))
                        if alt1 and alt3:
                            at_alt.append("%s,%s,%s" % (alt1, pt, alt3))
                        if alt2 and alt3:
                            at_alt.append("%s,%s,%s" % (pt1, alt2, alt3))
                        if alt1 and alt2 and alt3:
                            at_alt.append("%s,%s,%s" % (alt1, alt2, alt3))

                        for at in at_alt:
                            result = self.set_atype(
                                mol, a=p1.GetIdx(), b=p.GetIdx(), c=p2.GetIdx(), at=at
                            )
                            if result:
                                utils.radon_print(
                                    "Using alternate angle type %s instead of %s,%s,%s"
                                    % (at, pt1, pt, pt2)
                                )
                                break

                        if not result:
                            emp_result = self.empirical_angle_param(mol, p1, p, p2)
                            if not emp_result:
                                utils.radon_print(
                                    (
                                        "Can not assign this angle %s,%s,%s"
                                        % (pt1, pt, pt2)
                                    ),
                                    level=2,
                                )
                                result_flag = False

    return result_flag


def _assign_dtypes(self, mol):
    """
    GAFF.assign_dtypes

    GAFF specific dihedral typing rules.

    Args:
        mol: rdkit mol object

    Returns:
        boolean
    """
    from radonpy.core import utils

    index = _TermIndex("abcd")
    result_flag = True
    mol.SetProp("dihedral_style", self.dihedral_style)
    alt_ptype = self.alt_ptype
    mol.dihedrals = []

    for b in mol.GetBonds():
        p1 = b.GetBeginAtom()
        p2 = b.GetEndAtom()
        for p1b in p1.GetNeighbors():
            for p2b in p2.GetNeighbors():
                if (
                    p1.GetIdx() == p2b.GetIdx()
                    or p2.GetIdx() == p1b.GetIdx()
                    or p1b.GetIdx() == p2b.GetIdx()
                ):
                    continue
                unique = True
                atoms = [p1b, p1, p2, p2b]
                if index.contains(mol.dihedrals, (p1b, p1, p2, p2b)):
                    unique = False
                if unique:
                    p1bt = p1b.GetProp("ff_type")
                    p1t = p1.GetProp("ff_type")
                    p2t = p2.GetProp("ff_type")
                    p2bt = p2b.GetProp("ff_type")
                    dt = "%s,%s,%s,%s" % (p1bt, p1t, p2t, p2bt)

                    result = self.set_dtype(
                        mol,
                        a=p1b.GetIdx(),
                        b=p1.GetIdx(),
                        c=p2.GetIdx(),
                        d=p2b.GetIdx(),
                        dt=dt,
                    )

                    if not result:
                        alt1 = alt_ptype[p1t] if p1t in alt_ptype.keys() else None
                        alt2 = alt_ptype[p2t] if p2t in alt_ptype.keys() else None
                        if alt1 is None and alt2 is None:
                            utils.radon_print(
                                "Can not assign this dihedral %s,%s,%s,%s"
                                % (p1bt, p1t, p2t, p2bt),
                                level=2,
                            )
                            result_flag = False
                            continue

                        dt_alt = []
                        if alt1:
                            dt_alt.append("%s,%s,%s,%s" % (p1bt, alt1, p2t, p2bt))
                        if alt2:
                            dt_alt.append("%s,%s,%s,%s" % (p1bt, p1t, alt2, p2bt))
                        if alt1 and alt2:
                            dt_alt.append("%s,%s,%s,%s" % (p1bt, alt1, alt2, p2bt))

                        for dt in dt_alt:
                            result = self.set_dtype(
                                mol,
                                a=p1b.GetIdx(),
                                b=p1.GetIdx(),
                                c=p2.GetIdx(),
                                d=p2b.GetIdx(),
                                dt=dt,
                            )
                            if result:
                                utils.radon_print(
                                    "Using alternate dihedral type %s instead of %s,%s,%s,%s"
                                    % (dt, p1bt, p1t, p2t, p2bt)
                                )
                                break

                        if not result:
                            utils.radon_print(
                                (
                                    "Can not assign this dihedral %s,%s,%s,%s"
                                    % (p1bt, p1t, p2t, p2bt)
                                ),
                                level=2,
                            )
                            result_flag = False

    return result_flag
