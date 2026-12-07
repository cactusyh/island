"""Archive a finished scale trial, including failures and per-stage trajectories."""

import argparse
import shutil
import subprocess
import tarfile
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

from scripts.archive_j157 import (
    bundle as gzip_bundle,
)
from scripts.archive_j157 import (
    digest,
    load,
    verify_archive,
    verify_files,
    write,
)


def bundle(root, paths, target):
    if target.suffix != ".xz":
        return gzip_bundle(root, paths, target)
    members = {}
    with tarfile.open(target, "w:xz") as tar:
        for path in sorted(paths):
            if path.is_symlink():
                raise ValueError("Unexpected evidence symlink: " + str(path))
            relative = str(path.relative_to(root))
            members[relative] = digest(path)
            info = tarfile.TarInfo(relative)
            info.size = path.stat().st_size
            info.mode = 0o644
            with path.open("rb") as stream:
                tar.addfile(info, stream)
    return {"sha256": digest(target), "members": members}


def cached_bundle(root, paths, target, caches, reused):
    """Reuse compressed bytes only when every member still matches the live source."""
    if not caches:
        return bundle(root, paths, target)
    paths = list(paths)
    if any(p.is_symlink() for p in paths):
        raise ValueError("Unexpected evidence symlink")
    members = {str(p.relative_to(root)): digest(p) for p in paths}
    for cache, inventory in caches:
        record = inventory.get(target.name)
        if record is None or record["members"] != members:
            continue
        source = cache / target.name
        if source.is_symlink():
            raise ValueError("Unexpected cached evidence symlink")
        shutil.copyfile(source, target)
        if digest(target) != record["sha256"]:
            raise ValueError("Cached archive changed during reuse")
        reused.append(
            {"archive": target.name, "source": str(cache), "sha256": record["sha256"]}
        )
        return record
    return bundle(root, paths, target)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("trial", type=Path)
    parser.add_argument("destination", type=Path)
    parser.add_argument("--commit", required=True)
    parser.add_argument("--profile", type=Path)
    parser.add_argument("--log", type=Path, action="append", default=[])
    parser.add_argument("--compression", choices=("gz", "xz"), default="gz")
    parser.add_argument("--max-member-mib", type=int)
    parser.add_argument(
        "--reuse-archive",
        type=Path,
        action="append",
        default=[],
        help="Reuse verified packages with exactly matching live members",
    )
    args = parser.parse_args()
    if args.max_member_mib is not None and args.max_member_mib < 1:
        parser.error("max-member-mib must be positive")
    root, dest = args.trial.resolve(), args.destination.resolve()
    manifest, result, receipt = (
        load(root / f"{n}.json") for n in ("manifest", "results", "receipt")
    )
    if (
        not receipt["source_verified_after_run"]
        or receipt["manifest_sha256"] != digest(root / "manifest.json")
        or receipt["results_sha256"] != digest(root / "results.json")
        or result["status"] not in ("passed", "failed")
    ):
        raise ValueError("Incomplete or mismatched trial receipt")
    source = Path(manifest["provenance"]["source_root"])
    verify_files(source, manifest["provenance"]["source_files"])
    driver = manifest.get("driver_path", "scripts/validate_j159_scale.py")
    frozen = subprocess.run(
        ["git", "show", f"{args.commit}:{driver}"],
        cwd=source,
        check=True,
        capture_output=True,
    ).stdout
    if sha256(frozen).hexdigest() != manifest["driver_sha256"]:
        raise ValueError("Scale driver does not match frozen commit")
    run = root / "run"
    checkpoints = sorted(run.glob("*/checkpoint.json"))
    for path in checkpoints:
        verify_files(path.parent, load(path))
    if result["status"] == "passed":
        through = result.get("through", "npt")
        count = (
            len(manifest["recipe"]["compression"]["density_targets_g_cm3"])
            if through == "npt"
            else 0
            if through == "nvt"
            else int(through.rsplit("-", 1)[1])
        )
        expected = {"packing", "field", "assignment", "nvt"} | {
            f"compression-{i:04d}" for i in range(1, count + 1)
        }
        if through == "npt":
            expected.add("npt")
        if {p.parent.name for p in checkpoints} != expected:
            raise ValueError("Successful trial lacks the complete stage set")
        if {str(p.relative_to(run)): digest(p) for p in checkpoints} != result[
            "checkpoints"
        ]:
            raise ValueError("Final checkpoint inventory changed")
    caches = []
    for cache in args.reuse_archive:
        cache = cache.resolve()
        verify_archive(cache)
        caches.append((cache, load(cache / "archive-manifest.json")))
    reused = []

    def pack_bundle(root, paths, target):
        return cached_bundle(root, paths, target, caches, reused)

    dest.mkdir(parents=True, exist_ok=False)
    inventory = {}
    reconstruction = {}
    for directory in sorted(run.iterdir()):
        if directory.is_dir():
            name = directory.name + "-raw.tar." + args.compression
            files = [p for p in directory.rglob("*") if p.is_file()]
            limit = args.max_member_mib * 1024**2 if args.max_member_mib else None
            large = [p for p in sorted(files) if limit and p.stat().st_size > limit]
            for index, path in enumerate(large, 1):
                if path.is_symlink():
                    raise ValueError("Unexpected evidence symlink")
                parts = []
                original_sha = digest(path)
                combined = sha256()
                with (
                    TemporaryDirectory(prefix="island-archive-") as temporary,
                    path.open("rb") as stream,
                ):
                    scratch = Path(temporary)
                    part_index = 0
                    while data := stream.read(limit):
                        part_index += 1
                        relative = (
                            f"file-parts/{directory.name}/{index}/{part_index:04d}"
                        )
                        piece = scratch / relative
                        piece.parent.mkdir(parents=True, exist_ok=True)
                        piece.write_bytes(data)
                        combined.update(data)
                        part_name = f"{directory.name}-file-{index:04d}-part-{part_index:04d}.tar.{args.compression}"
                        inventory[part_name] = pack_bundle(
                            scratch, [piece], dest / part_name
                        )
                        parts.append(relative)
                        piece.unlink()
                if combined.hexdigest() != original_sha:
                    raise ValueError("File changed while archiving: " + str(path))
                reconstruction[str(path.relative_to(root))] = {
                    "sha256": original_sha,
                    "bytes": path.stat().st_size,
                    "parts": parts,
                }
            inventory[name] = pack_bundle(
                root, [p for p in files if p not in large], dest / name
            )
    if reconstruction:
        write(dest / "reconstruction.json", reconstruction)
    metadata = "run-metadata.tar." + args.compression
    inventory[metadata] = pack_bundle(
        root, [p for p in run.iterdir() if p.is_file()], dest / metadata
    )
    invocation_results = []
    if (root / "invocations").exists():
        for invocation in sorted((root / "invocations").iterdir()):
            history = load(invocation / "receipt.json")
            if not history["source_verified_after_run"] or any(
                history[name + "_sha256"] != digest(invocation / filename)
                for name, filename in (
                    ("results", "results.json"),
                    ("request", "request.json"),
                    ("resources", "resources.jsonl"),
                )
            ):
                raise ValueError("Invocation receipt changed")
            item = load(invocation / "results.json")
            invocation_results.append(
                {
                    "invocation": invocation.name,
                    **{
                        k: item[k]
                        for k in (
                            "status",
                            "through",
                            "seconds",
                            "stages",
                            "peak_process_tree_rss_mib",
                        )
                    },
                }
            )
        history_name = "invocations-raw.tar." + args.compression
        inventory[history_name] = pack_bundle(
            root,
            [p for p in (root / "invocations").rglob("*") if p.is_file()],
            dest / history_name,
        )
    if args.profile:
        profile_name = "assignment-profile.tar." + args.compression
        inventory[profile_name] = pack_bundle(
            args.profile,
            [
                p
                for p in args.profile.rglob("*")
                if p.is_file() and "__pycache__" not in p.parts
            ],
            dest / profile_name,
        )
    for name in ("manifest", "results", "receipt"):
        shutil.copyfile(
            root / f"{name}.json",
            dest / ("campaign-receipt.json" if name == "receipt" else f"{name}.json"),
        )
    for path in args.log:
        if (dest / path.name).exists():
            raise ValueError("Archive log name collision")
        shutil.copyfile(path, dest / path.name)
    summary = {
        "source_commit": args.commit,
        "reused_archives": reused,
        "status": result["status"],
        "through": result.get("through", "npt"),
        "seconds": result["seconds"],
        "seconds_scope": "latest_invocation"
        if invocation_results
        else "complete_trial",
        "invocations": invocation_results,
        "invocation_seconds_total": sum(r["seconds"] for r in invocation_results)
        if invocation_results
        else result["seconds"],
        "stages": result["stages"],
        "peak_process_tree_rss_mib": result["peak_process_tree_rss_mib"],
        "verified_checkpoint_files": sum(len(load(p)) for p in checkpoints),
        "endpoints": {
            p.parent.name: load(p.parent / "result.json")
            for p in checkpoints
            if (p.parent / "result.json").exists()
        },
    }
    write(dest / "summary.json", summary)
    write(dest / "archive-manifest.json", inventory)
    write(
        dest / "receipt.json",
        {
            "files": {p.name: digest(p) for p in dest.iterdir() if p.is_file()},
            "source_snapshot": args.commit,
        },
    )
    print(verify_archive(dest))


if __name__ == "__main__":
    main()
