"""Coverage accounting must reject incomplete/duplicated benchmark panels."""

import gzip
import json

import pytest

from scripts.summarize_j143_coverage import summarize


def panel(path, fields, key, passed):
    rows = [
        {"panel": p, "id": str(i), "smiles": "C", key: f, passed: i != 0}
        for p, n in (("fixed982", 982), ("challenge", 34))
        for f in fields
        for i in range(n)
    ]
    write(path, rows)
    return rows


def write(path, rows):
    with gzip.open(path, "wt") as handle:
        for row in rows:
            handle.write(json.dumps(row) + "\n")


def test_complete_denominators_and_no_md_inference(tmp_path):
    emc, gaff = tmp_path / "emc.gz", tmp_path / "gaff.gz"
    panel(emc, ("pcff", "opls"), "field", "strict")
    rows = panel(gaff, ("gaff", "gaff2"), "family", "island_assigned")
    report = summarize(emc, gaff)
    assert report["groups"]["fixed982:opls"]["assigned"] == 981
    assert report["groups"]["challenge:gaff"]["assigned"] == 33
    assert report["md"] == "unmeasured"
    assert report["groups"]["fixed982:opls"]["native_matches"] is None
    rows[0]["smiles"] = "CC"
    write(gaff, rows)
    with pytest.raises(ValueError, match="Chemical inputs differ"):
        summarize(emc, gaff)
    rows[0]["smiles"] = "C"
    write(gaff, rows[:-1])
    with pytest.raises(ValueError, match="complete"):
        summarize(emc, gaff)
    write(gaff, rows + rows[:1])
    with pytest.raises(ValueError, match="Duplicate"):
        summarize(emc, gaff)
