"""Copy a data folder to an external drive and prove the copy is exact. Never deletes anything.

Usage: python tools/copy_to_drive.py SRC DST [SRC DST ...]

- Resumable: a file already copied and verified (listed in DST/copy_verified.csv with the same size) is skipped.
- Each file is written to a temporary name, flushed, renamed, then read back from the drive (not from the memory cache) and compared by SHA-256.
- Waits while any other process has a file open on the destination's drive, so it does not slow other jobs (checked before every file).
- Ends with "ALL VERIFIED" (exit 0) only if every source file has a verified copy; otherwise it lists the problems (exit 1).
"""
import csv
import fcntl
import hashlib
import os
import subprocess
import sys
import time
from pathlib import Path

SKIP = {".DS_Store"}
BLOCK = 8 << 20


def drive_of(path: Path) -> Path:
    """Mount point that holds `path` (which may not exist yet)."""
    p = path.absolute()
    while not p.exists():
        p = p.parent
    while not os.path.ismount(p):
        p = p.parent
    return p


def other_users(mount: Path) -> list:
    """Python processes other than this one with a file open on `mount` (Spotlight, Finder and backups are ignored)."""
    out = subprocess.run(["lsof", "-F", "pc", str(mount)], capture_output=True, text=True).stdout.splitlines()
    pids = [(int(a[1:]), b[1:]) for a, b in zip(out, out[1:]) if a.startswith("p") and b.startswith("c")]
    return [(p, c) for p, c in pids if p != os.getpid() and "python" in c.lower()]


def wait_for_drive(mount: Path) -> None:
    """Block until no other Python process has used `mount` for three checks in a row. The laptop's own disk is never waited for."""
    if str(mount) in ("/", "/System/Volumes/Data") or not other_users(mount):
        return
    print(f"{time.strftime('%H:%M:%S')} waiting: {other_users(mount)} on {mount}", flush=True)
    quiet = 0
    while quiet < 3:
        time.sleep(20)
        quiet = 0 if other_users(mount) else quiet + 1
    print(f"{time.strftime('%H:%M:%S')} drive is free", flush=True)


def copy_one(src: Path, dst: Path) -> str:
    """Copy src to dst and return its SHA-256. Raises if the copy read back from the disk differs."""
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_name(dst.name + ".part")
    h = hashlib.sha256()
    with open(src, "rb") as f, open(tmp, "wb") as g:
        while block := f.read(BLOCK):
            h.update(block)
            g.write(block)
        g.flush()
        fcntl.fcntl(g.fileno(), getattr(fcntl, "F_FULLFSYNC", 51))
    os.utime(tmp, ns=(src.stat().st_atime_ns, src.stat().st_mtime_ns))
    back = hashlib.sha256()
    with open(tmp, "rb", buffering=0) as f:
        fcntl.fcntl(f.fileno(), getattr(fcntl, "F_NOCACHE", 48), 1)
        while block := f.read(BLOCK):
            back.update(block)
    if back.hexdigest() != h.hexdigest():
        raise OSError("copy differs from the original")
    os.replace(tmp, dst)
    return h.hexdigest()


def run(src: Path, dst: Path) -> list:
    """Copy one folder; return a list of problems."""
    mount = drive_of(dst)
    if not src.is_dir():
        return [f"{src} is not a folder"]
    if str(dst).startswith("/Volumes/") and str(mount) in ("/", "/Volumes"):
        return [f"the drive for {dst} is not connected"]
    files = sorted(p for p in src.rglob("*") if p.is_file() and p.name not in SKIP)
    total = sum(p.stat().st_size for p in files)
    dst.mkdir(parents=True, exist_ok=True)
    log = dst / "copy_verified.csv"
    done = {}
    if log.exists():
        with open(log) as f:
            done = {r["file"]: r for r in csv.DictReader(f)}
    else:
        log.write_text("file,bytes,sha256\n")
    problems, copied, t0 = [], 0, time.time()
    print(f"{src} -> {dst}: {len(files)} files, {total / 1e9:.1f} GB, {len(done)} already verified", flush=True)
    for i, p in enumerate(files, 1):
        rel, size = str(p.relative_to(src)), p.stat().st_size
        out = dst / rel
        if rel in done and int(done[rel]["bytes"]) == size and out.exists() and out.stat().st_size == size:
            continue
        try:
            wait_for_drive(mount)
            digest = copy_one(p, out)
            with open(log, "a", newline="") as f:
                csv.writer(f).writerow([rel, size, digest])
            done[rel] = dict(bytes=size)
            copied += size
        except OSError as e:
            problems.append(f"{rel}: {e}")
            if not mount.exists() or len(problems) >= 5:
                problems.append("stopped early")
                break
        if i % 20 == 0:
            print(f"{time.strftime('%H:%M:%S')} {i}/{len(files)}, {copied / 1e6 / max(time.time() - t0, 1):.0f} MB/s", flush=True)
    missing = [str(p.relative_to(src)) for p in files if str(p.relative_to(src)) not in done]
    if missing:
        problems.append(f"{len(missing)} files without a verified copy")
    print(f"{len(files) - len(missing)}/{len(files)} verified in {(time.time() - t0) / 60:.1f} min", flush=True)
    return problems


if __name__ == "__main__":
    args = [Path(a) for a in sys.argv[1:]]
    if not args or len(args) % 2:
        sys.exit(__doc__)
    bad = []
    for s, d in zip(args[::2], args[1::2]):
        bad += run(s, d)
    print("\n".join(["PROBLEMS:"] + bad) if bad else "ALL VERIFIED")
    sys.exit(bool(bad))
