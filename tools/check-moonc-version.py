"""Fail CI when the installed MoonBit compiler is below the contest minimum (1.0.0-rc1)."""

import re
import subprocess


MINIMUM_TEXT = "1.0.0-rc1"


def parse_version(text: str) -> tuple[tuple[int, int, int], int, tuple[tuple[int, int | str], ...]]:
    match = re.fullmatch(r"v?(\d+)\.(\d+)\.(\d+)(?:-([0-9A-Za-z.-]+))?", text.strip())
    if match is None:
        raise ValueError(f"Invalid version string: {text!r}")
    core = tuple(int(part) for part in match.groups()[:3])
    prerelease = match.group(4)
    if prerelease is None:
        return (core, 1, ())
    tokens: list[tuple[int, int | str]] = []
    for part in prerelease.split("."):
        for chunk in re.findall(r"\d+|[A-Za-z-]+", part):
            if chunk.isdigit():
                tokens.append((0, int(chunk)))
            else:
                tokens.append((1, chunk.lower()))
    return (core, 0, tuple(tokens))


MINIMUM = parse_version(MINIMUM_TEXT)


def main() -> None:
    result = subprocess.run(
        ["moon", "version", "--all"],
        check=True,
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
    )
    match = re.search(
        r"(?m)^moonc\s+v?(\d+\.\d+\.\d+(?:-[0-9A-Za-z.-]+)?)(?=[+\s]|$)",
        result.stdout,
    )
    if match is None:
        raise SystemExit("Cannot find the moonc version in `moon version --all` output")
    actual_text = match.group(1)
    if parse_version(actual_text) < MINIMUM:
        raise SystemExit(f"moonc {actual_text} is below required {MINIMUM_TEXT}")
    print(f"moonc {actual_text} meets the minimum version ({MINIMUM_TEXT})")


if __name__ == "__main__":
    main()
