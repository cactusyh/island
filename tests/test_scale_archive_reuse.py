"""Cached compression must not silently substitute stale or corrupted evidence."""

import pytest

from scripts.archive_j157 import digest
from scripts.archive_j159_scale import bundle, cached_bundle


def test_cache_requires_exact_live_members(tmp_path):
    root, cache, output = (tmp_path / n for n in ("run", "cache", "output"))
    for directory in (root, cache, output):
        directory.mkdir()
    source = root / "raw.txt"
    source.write_text("accepted coordinates")
    name = "stage.tar.gz"
    record = bundle(root, [source], cache / name)
    reused = []
    assert (
        cached_bundle(root, [source], output / name, [(cache, {name: record})], reused)
        == record
    )
    assert digest(output / name) == digest(cache / name)
    assert len(reused) == 1
    source.write_text("changed coordinates")
    reused = []
    updated = cached_bundle(
        root, [source], output / name, [(cache, {name: record})], reused
    )
    assert not reused
    assert updated["members"]["raw.txt"] == digest(source)
    extra = root / "extra.txt"
    extra.write_text("additional accepted artifact")
    updated = cached_bundle(
        root, [source, extra], output / name, [(cache, {name: record})], reused
    )
    assert set(updated["members"]) == {"raw.txt", "extra.txt"}
    assert not reused


def test_cache_corruption_and_source_symlink_rejected(tmp_path):
    root, cache, output = (tmp_path / n for n in ("run", "cache", "output"))
    for directory in (root, cache, output):
        directory.mkdir()
    source = root / "raw.txt"
    source.write_text("accepted coordinates")
    name = "stage.tar.gz"
    record = bundle(root, [source], cache / name)
    (cache / name).write_bytes(b"damaged compressed bytes")
    with pytest.raises(ValueError, match="changed"):
        cached_bundle(root, [source], output / name, [(cache, {name: record})], [])
    link = root / "link.txt"
    link.symlink_to(source)
    with pytest.raises(ValueError, match="symlink"):
        cached_bundle(root, [link], output / name, [(cache, {name: record})], [])
