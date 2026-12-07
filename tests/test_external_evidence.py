"""External evidence must remain restorable and reject incomplete or changed data."""

import io
import json
import subprocess
import sys
import tarfile
from hashlib import sha256

import pytest

from scripts.check_evidence_policy import LIMIT, violation
from scripts.external_evidence import (
    create_index,
    fetch,
    filename,
    fingerprint,
    location,
    read_index,
    verify_directory,
)


def write(path, value):
    path.write_text(json.dumps(value))


@pytest.fixture
def external(tmp_path):
    archive = tmp_path / "external"
    archive.mkdir()
    raw = b"original coordinates and velocities\n"
    checkpoint = json.dumps({"final.dump": sha256(raw).hexdigest()}).encode()
    members = {"run/nvt/final.dump": raw, "run/nvt/checkpoint.json": checkpoint}
    with tarfile.open(archive / "nvt.tar.gz", "w:gz") as tar:
        for name, data in members.items():
            info = tarfile.TarInfo(name)
            info.size = len(data)
            tar.addfile(info, io.BytesIO(data))
    write(
        archive / "archive-manifest.json",
        {
            "nvt.tar.gz": {
                "sha256": fingerprint(archive / "nvt.tar.gz")["sha256"],
                "members": {n: sha256(v).hexdigest() for n, v in members.items()},
            }
        },
    )
    for name in (
        "manifest.json",
        "results.json",
        "campaign-receipt.json",
        "summary.json",
    ):
        write(archive / name, {"status": "fixture"})
    write(
        archive / "receipt.json",
        {"files": {p.name: fingerprint(p)["sha256"] for p in archive.iterdir()}},
    )
    catalog = tmp_path / "catalog"
    create_index(archive, catalog)
    return archive, catalog / "external-evidence.json"


def test_roundtrip_and_restore(external, tmp_path):
    source, index = external
    destination = tmp_path / "retrieved"
    assert fetch(index, destination)["verified_archive_members"] == 2
    assert {p.name for p in index.parent.iterdir()} == {
        "external-evidence.json",
        "summary.json",
        "results.json",
        "campaign-receipt.json",
    }
    for path in source.iterdir():
        assert fingerprint(destination / path.name) == fingerprint(path)
    out = tmp_path / "restored"
    subprocess.run(
        [
            sys.executable,
            "-m",
            "scripts.restore_j159_scale",
            str(destination),
            str(out),
        ],
        check=True,
    )
    assert (
        out / "run/nvt/final.dump"
    ).read_bytes() == b"original coordinates and velocities\n"


@pytest.mark.parametrize("damage", ["missing", "truncated", "same_size", "oversized"])
def test_corruption_does_not_accept_destination(external, tmp_path, damage):
    source, index = external
    path = source / "nvt.tar.gz"
    data = path.read_bytes()
    if damage == "missing":
        path.unlink()
    elif damage == "truncated":
        path.write_bytes(data[:-1])
    elif damage == "same_size":
        path.write_bytes(bytes([data[0] ^ 1]) + data[1:])
    else:
        path.write_bytes(data + b"extra")
    destination = tmp_path / "retrieved"
    with pytest.raises(ValueError):
        fetch(index, destination)
    assert not destination.exists()
    assert not list(tmp_path.glob(".evidence-fetch-*"))


def test_moved_storage_uses_same_hashes(external, tmp_path):
    source, index = external
    moved = tmp_path / "moved space"
    source.rename(moved)
    assert fetch(index, tmp_path / "retrieved", moved.as_uri())["files"] == 7


def test_refuse_overwrite(external, tmp_path):
    source, index = external
    out = tmp_path / "existing"
    out.mkdir()
    (out / "keep").write_text("keep")
    with pytest.raises(ValueError):
        fetch(index, out)
    with pytest.raises(ValueError):
        create_index(source, index.parent)
    assert (out / "keep").read_text() == "keep"


def test_unindexed_files_rejected(external):
    source, index = external
    (source / "extra").write_text("extra")
    with pytest.raises(ValueError, match="inventory"):
        verify_directory(source, read_index(index)["files"])


def test_symlink_rejected(external, tmp_path):
    source, index = external
    payload = source / "nvt.tar.gz"
    target = tmp_path / "payload"
    payload.rename(target)
    payload.symlink_to(target)
    with pytest.raises(ValueError, match="nonregular"):
        fetch(index, tmp_path / "out")


@pytest.mark.parametrize(
    "name", ["../escape", "/tmp/file", "a/b", "a\\b", "..", "", "bad\x00"]
)
def test_unsafe_names(name):
    with pytest.raises(ValueError):
        filename(name)


@pytest.mark.parametrize(
    "uri",
    [
        "http://example.com",
        "https://u:p@example.com",
        "https://example.com?a=b",
        "file://host/data",
        "s3://bucket/path",
    ],
)
def test_unsupported_locations(uri):
    with pytest.raises(ValueError):
        location(uri)


def test_index_rejects_bad_record(external):
    _, path = external
    value = json.loads(path.read_text())
    value["files"]["nvt.tar.gz"]["bytes"] = -1
    write(path, value)
    with pytest.raises(ValueError, match="size or SHA256"):
        read_index(path)


def test_repository_destination_rejected(external, monkeypatch, tmp_path):
    source, index = external
    monkeypatch.setattr("scripts.external_evidence.REPOSITORY", tmp_path)
    with pytest.raises(ValueError, match="outside"):
        fetch(index, tmp_path / "out")
    with pytest.raises(ValueError, match="outside"):
        create_index(source, tmp_path / "newcatalog")


def test_policy(tmp_path):
    summary = tmp_path / "summary.json"
    summary.write_text("{}")
    assert violation(summary) is None
    raw = tmp_path / "trajectory.tar.xz"
    raw.write_bytes(b"compressed")
    assert "external" in violation(raw)
    summary.write_bytes(b"x" * (LIMIT + 1))
    assert "1 MiB" in violation(summary)
    summary.write_bytes(b"x\x00y")
    assert "binary" in violation(summary)


def test_https_mirror(external, tmp_path, monkeypatch):
    source, index = external
    urls = []

    class Response(io.BytesIO):
        def geturl(self):
            return "https://mirror.example/archive"

    def open_url(url, timeout):
        assert timeout == 60
        urls.append(url)
        return Response((source / url.rsplit("/", 1)[1]).read_bytes())

    monkeypatch.setattr("scripts.external_evidence.urlopen", open_url)
    assert (
        fetch(index, tmp_path / "out", "https://mirror.example/archive")["files"] == 7
    )
    assert all(url.startswith("https://mirror.example/archive/") for url in urls)


def test_interrupted_transfer_leaves_no_accepted_archive(
    external, tmp_path, monkeypatch
):
    _, index = external

    class Interrupted(io.BytesIO):
        def geturl(self):
            return "https://mirror.example/archive"

        def read(self, size):
            raise OSError("connection interrupted")

    monkeypatch.setattr(
        "scripts.external_evidence.urlopen", lambda *a, **kw: Interrupted()
    )
    with pytest.raises(OSError, match="interrupted"):
        fetch(index, tmp_path / "out", "https://mirror.example/archive")
    assert not (tmp_path / "out").exists()
    assert not list(tmp_path.glob(".evidence-fetch-*"))


def test_receipt_cannot_reference_outside_archive(external):
    source, index = external
    value = read_index(index)
    receipt = source / "receipt.json"
    write(receipt, {"files": {"../outside": "0" * 64}})
    value["files"]["receipt.json"] = fingerprint(receipt)
    with pytest.raises(ValueError, match="plain archive filename"):
        verify_directory(source, value["files"])
