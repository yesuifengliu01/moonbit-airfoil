"""Verify the generated Mooncakes archive and reject adversarial mutants."""

import hashlib
import os
import pathlib
import re
import stat
import tempfile
import zipfile


ROOT = pathlib.Path(__file__).resolve().parents[1]
BUILD = ROOT / "_build"
APACHE_2_SHA256 = "cfc7749b96f63bd31c3c42b5c471bf756814053e847c10f3eb003417bc523d30"
REQUIRED = (
    "moon.mod",
    "moon.pkg",
    "types.mbt",
    "panel.mbt",
    "boundary_layer.mbt",
    "multi_element.mbt",
    "cst_optimizer.mbt",
    "lifting_line.mbt",
    "tolerance.mbt",
    "polar.mbt",
    "audit.mbt",
    "pkg.generated.mbti",
    "README.md",
    "README.mbt.md",
    "PROPOSAL.md",
    "SOURCES.md",
    "VALIDATION.md",
    "LICENSE",
    "NOTICE",
    "examples/naca2412.dat",
    "examples/naca0012_lednicer.dat",
    "tools/airfoil.cjs",
)
FORBIDDEN_DIRS = {"_build", "target", ".git", ".mooncakes", ".repos", "node_modules", "__pycache__", "verification"}
FORBIDDEN_FILES = {"credentials.json", ".env", "id_rsa", "id_ed25519"}


def is_moonbit_source(name: str) -> bool:
    return (
        name.endswith((".mbt", ".mbti", ".mbt.md"))
        or name == "moon.pkg"
        or name.endswith("/moon.pkg")
    )


def local_sources() -> set[str]:
    out = set()
    for directory, children, files in os.walk(ROOT):
        children[:] = [c for c in children if c.lower() not in FORBIDDEN_DIRS]
        for f in files:
            rel = (pathlib.Path(directory) / f).relative_to(ROOT).as_posix()
            if is_moonbit_source(rel):
                out.add(rel)
    return out


def verify_archive(archive: pathlib.Path) -> int:
    with zipfile.ZipFile(archive) as zf:
        infos = zf.infolist()
        names = [info.filename for info in infos]
        if len(names) != len(set(names)):
            raise ValueError("duplicate entry names")
        for info in infos:
            name = info.filename
            parts = name.rstrip("/").split("/")
            if name.startswith("/") or "\\" in name or ":" in name or any(p in ("", ".", "..") for p in parts):
                raise ValueError(f"unsafe entry name {name!r}")
            if any(p.lower() in FORBIDDEN_DIRS for p in parts):
                raise ValueError(f"forbidden directory entry {name!r}")
            if name.lower().endswith(".py"):
                raise ValueError(f"offline python verification/tooling entry {name!r}")
            if parts[-1].lower() in FORBIDDEN_FILES:
                raise ValueError(f"credential entry {name!r}")
            if stat.S_ISLNK(info.external_attr >> 16):
                raise ValueError(f"symlink entry {name!r}")
        for req in REQUIRED:
            if req not in names:
                raise ValueError(f"missing required file {req}")
            actual = zf.read(req)
            if not actual or actual != (ROOT / req).read_bytes():
                raise ValueError(f"stale or altered required file {req}")
        lic_hash = hashlib.sha256(zf.read("LICENSE")).hexdigest()
        if lic_hash != APACHE_2_SHA256:
            raise ValueError(f"LICENSE sha256 mismatch: {lic_hash}")
        expected = local_sources()
        archived = {n for n in names if is_moonbit_source(n)}
        missing = sorted(expected - archived)
        if missing:
            raise ValueError(f"missing MoonBit source {missing[0]}")
        extra = sorted(archived - expected)
        if extra:
            raise ValueError(f"unexpected MoonBit source {extra[0]}")
        for src in sorted(expected):
            if zf.read(src) != (ROOT / src).read_bytes():
                raise ValueError(f"stale MoonBit source {src}")
        corrupt = zf.testzip()
        if corrupt is not None:
            raise ValueError(f"corrupt entry {corrupt}")
        return len(infos)


def main() -> None:
    module_text = (ROOT / "moon.mod").read_text(encoding="utf-8")
    name = re.search(r'(?m)^name\s*=\s*"([^"]+)"', module_text).group(1).replace("/", "-")
    ver = re.search(r'(?m)^version\s*=\s*"([^"]+)"', module_text).group(1)
    archive = BUILD / "publish" / f"{name}-{ver}.zip"
    assert archive.is_file(), f"missing archive {archive}; run `moon package --list`"
    count = verify_archive(archive)

    with zipfile.ZipFile(archive) as src:
        entries = [(i.filename, src.read(i.filename)) for i in src.infolist()]

    mutants = {
        "missing-readme": ("missing required file README.md", lambda n, d: None if n == "README.md" else d, None),
        "altered-license": ("stale or altered required file LICENSE", lambda n, d: b"MIT" if n == "LICENSE" else d, None),
        "missing-notice": ("missing required file NOTICE", lambda n, d: None if n == "NOTICE" else d, None),
        "credential": ("credential entry", lambda n, d: d, ("credentials.json", b"{}")),
        "build-artifact": ("forbidden directory entry", lambda n, d: d, ("_build/x.js", b"x")),
        "leaked-verification": ("forbidden directory entry", lambda n, d: d, ("verification/verify_oracle.py", b"# oracle")),
        "leaked-python": ("offline python verification/tooling entry", lambda n, d: d, ("tools/ci-package.py", b"# ci")),
        "unsafe-path": ("unsafe entry name", lambda n, d: d, ("../escape", b"x")),
        "missing-svg": ("missing MoonBit source svg.mbt", lambda n, d: None if n == "svg.mbt" else d, None),
        "stale-panel": ("stale or altered required file panel.mbt", lambda n, d: b"stale" if n == "panel.mbt" else d, None),
        "extra-source": ("unexpected MoonBit source ghost.mbt", lambda n, d: d, ("ghost.mbt", b"")),
    }
    tmp = pathlib.Path(tempfile.mkdtemp(prefix="pkg-gate-", dir=BUILD))
    try:
        for mname, (expected_err, fn, add) in mutants.items():
            mpath = tmp / f"{mname}.zip"
            with zipfile.ZipFile(mpath, "w", compression=zipfile.ZIP_DEFLATED) as out:
                for en, ed in entries:
                    ch = fn(en, ed)
                    if ch is not None:
                        out.writestr(en, ch)
                if add is not None:
                    out.writestr(*add)
            try:
                verify_archive(mpath)
                raise AssertionError(f"mutant {mname} unexpectedly passed!")
            except ValueError as err:
                assert expected_err in str(err), (mname, str(err), expected_err)
    finally:
        for f in tmp.iterdir():
            f.unlink()
        tmp.rmdir()

    print(f"Package gate passed: {archive.name} ({count} entries) + {len(mutants)} rejected mutants")


if __name__ == "__main__":
    main()
