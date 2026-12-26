#!/usr/bin/env python3
"""Compare the converged solutions of two CI run trees.

Every ``.info`` file found under the new tree is paired with the file of the
same relative path under the reference tree. The numerical parameters of each
object section (``ns``, ``bh``, ``binary``, ``ns1``, ...) are compared and the
relative differences are written as a markdown table (stdout or ``--out``).

A file of either tree without a partner, a pair without any common
numerical parameter, a reference parameter the new file lacks, and a NaN on
one side only count as failures, like a difference above tolerance.

``--map-v2`` pairs a reference tree written by FUKA v2.x with a v3 tree: the
reference names are translated to the v3 converged names first (see
``v2_to_v3_name``). It is meant for the one-off check of the first v3
reference tree against the v2.4.5 one (see README.md).

usage: compare_ci_runs.py <new_tree> <reference_tree> [--tol 1e-6]
                          [--atol 0] [--map-v2] [--out FILE]
"""

from __future__ import annotations

import argparse
import logging
import math
import re
import sys
from dataclasses import dataclass
from pathlib import Path

# Sections that only hold controls, settings or provenance, not results.
SKIPPED_SECTIONS = {
    "fields",
    "stages",
    "sequence_controls",
    "sequence_settings",
    "metadata",
    "differential_rotation",
}

log = logging.getLogger("compare_ci_runs")


def parse_info(path: Path) -> dict[str, dict[str, str]]:
    """Return ``{section path: {key: value}}`` of a Boost ``.info`` file.

    Nested sections are joined with ``/``; only key/value leaves are kept.
    """
    sections: dict[str, dict[str, str]] = {}
    stack: list[str] = []
    pending: str | None = None
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line or line.startswith(";"):
                continue
            if line == "{":
                if pending is None:
                    raise ValueError(f"{path}: '{{' without a section name")
                stack.append(pending)
                pending = None
                continue
            if line == "}":
                stack.pop()
                continue
            key, _, value = line.partition(" ")
            if not value:
                pending = key
                continue
            sections.setdefault("/".join(stack), {})[key] = value.strip()
    return sections


def as_float(value: str) -> float | None:
    """Return ``value`` as a float, or None for non-numerical entries."""
    try:
        return float(value)
    except ValueError:
        return None


def relative_difference(new: float, ref: float) -> float:
    """Relative difference, absolute when the reference vanishes or is infinite.

    Equal values (also equal infinities) give 0; a NaN on exactly one side, or
    infinities of opposite sign, give infinity, so they always fail.
    """
    if new == ref:
        return 0.0
    diff, scale = abs(new - ref), abs(ref)
    rel = diff / scale if 0.0 < scale < math.inf else diff
    return math.inf if math.isnan(rel) else rel


@dataclass
class Difference:
    """One compared parameter."""

    section: str
    key: str
    new: float
    ref: float

    @property
    def rel(self) -> float:
        return relative_difference(self.new, self.ref)


def numerical_results(path: Path) -> dict[tuple[str, str], float]:
    """Return ``{(section, key): value}`` of the numerical result parameters of an ``.info`` file."""
    return {
        (section, key): number
        for section, entries in parse_info(path).items()
        if section.split("/")[0] not in SKIPPED_SECTIONS
        for key, value in entries.items()
        if (number := as_float(value)) is not None
    }


def compare_files(new: Path, ref: Path) -> tuple[list[Difference], list[str]]:
    """Compare the numerical result parameters of two ``.info`` files.

    Returns the compared parameters (a pair that is NaN on both sides is left
    out) and the ``section/key`` names of the reference's parameters that the
    new file lacks.
    """
    new_values, ref_values = numerical_results(new), numerical_results(ref)
    diffs = [
        Difference(section, key, new_val, ref_values[section, key])
        for (section, key), new_val in new_values.items()
        if (section, key) in ref_values
        and not (math.isnan(new_val) and math.isnan(ref_values[section, key]))
    ]
    missing = [f"{section}/{key}" for section, key in ref_values if (section, key) not in new_values]
    return diffs, missing


def version_of(path: Path) -> str:
    """FUKA version recorded in the metadata of an ``.info`` file."""
    return parse_info(path).get("metadata", {}).get("fuka_version", "unknown")


# v2.x converged names end in `.<nshells>.<res>` (isolated solvers) or
# `.q<q>.<nshells1>.<nshells2>.<res>` (binaries); v3 names end in
# `.s<nshells>.r<res>` and `.q<q>.r<res>`.
_V2_ISOLATED = re.compile(r"^(?P<head>(BH|NS)[._].*)\.(?P<shells>\d+)\.(?P<res>\d{2})$")
_V2_BINARY = re.compile(r"^(?P<head>(BBH|BNS|BHNS)[._].*\.q[^.]+(\.\d+)?)\.\d+\.\d+\.(?P<res>\d{2})$")


def v2_to_v3_name(name: str) -> str:
    """Return the v3 name of a file written by FUKA v2.x (unchanged if it is no converged solution).

    v3 drops the ``converged_`` prefix, writes the resolution as ``r<res>``,
    keeps the shell count of isolated solutions as ``s<nshells>`` and drops
    the shell counts of binaries:

    - ``BH_TOTAL_BC.0.5.0.0.09.info`` -> ``BH_TOTAL_BC.0.5.0.s0.r09.info``
    - ``NS_UNIFORM_ROT.togashi.madm.1.4.chi.0.0.09.info`` ->
      ``NS_UNIFORM_ROT.togashi.madm.1.4.chi.0.s0.r09.info``
    - ``BBH_ECC_RED.10.0.0.1.q1.0.0.09.info`` -> ``BBH_ECC_RED.10.0.0.1.q1.r09.info``

    Stage names in file names are unchanged (``UNIFORM_ROT``, ``TOTAL_BC``,
    ...); the renamed NS stage key ``uniform_rotation`` only appears in the
    ``stages`` section, which is not compared.
    """
    stem, suffix = (name[: -len(".info")], ".info") if name.endswith(".info") else (name, "")
    stem = stem.removeprefix("converged_")
    if match := _V2_BINARY.match(stem):
        return f"{match['head']}.r{match['res']}{suffix}"
    if match := _V2_ISOLATED.match(stem):
        return f"{match['head']}.s{match['shells']}.r{match['res']}{suffix}"
    return stem + suffix


_ORBIT = re.compile(r"(?<=_ECC_RED)(?P<head>.*\.q[\d.]+)\.o[^o]+\.a-?\d[-.\de]*(?=\.r\d{2}(\.|$))")
_BOOST_FREQUENCY = re.compile(r"(?<=_BIN_BOOST_)(?P<distance>[^_]+)_\d+(\.\d+)?(e-\d+)?(?=\.)")


def without_orbit(name: str) -> str:
    """Return the file name without the orbit of the binary.

    This is ``.o<ecc_omega>.a<adot>`` of an ``ECC_RED`` solution and ``_<global_omega>`` of a boosted companion
    (``BIN_BOOST_<distance>_<global_omega>``). Files are paired without it: older ``ECC_RED`` names do not have it,
    PN estimates differ between versions, and the parameters themselves are compared.
    """
    return _BOOST_FREQUENCY.sub(r"\g<distance>", _ORBIT.sub(r"\g<head>", name))


def reference_files(ref_root: Path, map_v2: bool) -> dict[Path, Path]:
    """Return ``{path relative to the tree, as the new tree names it, without_orbit: reference file}``."""
    files = {}
    for ref in sorted(ref_root.rglob("*.info")):
        rel_path = ref.relative_to(ref_root)
        if map_v2:
            rel_path = rel_path.with_name(v2_to_v3_name(rel_path.name))
        rel_path = rel_path.with_name(without_orbit(rel_path.name))
        if rel_path in files:
            raise ValueError(f"{files[rel_path]} and {ref} both map to {rel_path}")
        files[rel_path] = ref
    return files


def write_report(
    new_root: Path, ref_root: Path, tol: float, atol: float = 0.0, map_v2: bool = False
) -> tuple[str, int]:
    """Return the markdown report and the number of failed files.

    Differences with ``|new - ref| <= atol`` always pass, so parameters that vanish analytically (e.g. omega of a
    non-spinning hole, ~1e-17) are not compared relative to roundoff; a NaN on one side never passes. A file without
    a partner in the other tree, without any common numerical parameter, or without a numerical parameter of its
    reference fails, and so do two empty trees.
    """
    lines = [
        f"New tree: `{new_root}`  ",
        f"Reference tree: `{ref_root}`{' (v2 names mapped to v3)' if map_v2 else ''}  ",
        f"Tolerance (relative): {tol:g}, absolute floor: {atol:g}",
        "",
        "| solution | versions (new / ref) | max rel. diff | parameter | new | ref | status |",
        "|---|---|---|---|---|---|---|",
    ]
    header_lines = len(lines)
    refs = reference_files(ref_root, map_v2)
    n_fail = 0
    for new in sorted(new_root.rglob("*.info")):
        rel_path = new.relative_to(new_root)
        ref = refs.pop(rel_path.with_name(without_orbit(rel_path.name)), None)
        if ref is None:
            lines.append(f"| `{rel_path}` | | | | | | FAIL: no reference |")
            n_fail += 1
            continue
        diffs, missing = compare_files(new, ref)
        versions = f"{version_of(new)} / {version_of(ref)}"
        # one row per file: the worst difference and every failure reason (a missing parameter does not hide a
        # difference of the others)
        failures = []
        if missing:
            shown = ", ".join(missing[:3]) + (f" and {len(missing) - 3} more" if len(missing) > 3 else "")
            failures.append(f"missing in the new file: {shown}")
        if not diffs and not missing:
            failures.append("nothing to compare")
        # written so that a NaN on one side counts as significant
        significant = [d for d in diffs if not abs(d.new - d.ref) <= atol]
        if significant:
            worst = max(significant, key=lambda d: d.rel)
            if worst.rel > tol:
                failures.insert(0, "DIFF")
            values = (
                f"{worst.rel:.2e} | {worst.section}/{worst.key} | {worst.new:.12g} | {worst.ref:.12g}"
            )
        else:
            values = f" | {'all within atol' if diffs else ''} | | "
        if not failures:
            status = "ok"
        elif failures == ["DIFF"]:
            status = "DIFF"
        else:
            status = "FAIL: " + "; ".join(failures)
        n_fail += bool(failures)
        lines.append(f"| `{rel_path}` | {versions} | {values} | {status} |")
    for rel_path, ref in sorted(refs.items()):
        lines.append(f"| `{rel_path}` | / {version_of(ref)} | | | | | FAIL: missing in the new tree |")
        n_fail += 1
    if len(lines) == header_lines:
        lines.append("| | | | | | | FAIL: no `.info` file in either tree |")
        n_fail += 1
    return "\n".join(lines) + "\n", n_fail


def main() -> int:
    """Command-line entry point; returns the number of failed files."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("new_tree", type=Path, help="tree with the new solutions")
    parser.add_argument("reference_tree", type=Path, help="tree with the reference solutions")
    parser.add_argument("--tol", type=float, default=1e-6, help="relative tolerance")
    parser.add_argument("--atol", type=float, default=0.0, help="absolute differences below this always pass")
    parser.add_argument(
        "--map-v2", action="store_true", help="translate v2.x reference file names to v3 converged names"
    )
    parser.add_argument("--out", type=Path, help="write the markdown report to this file")
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(message)s")

    for root in (args.new_tree, args.reference_tree):
        if not root.is_dir():
            parser.error(f"{root} is not a directory")

    report, n_fail = write_report(args.new_tree, args.reference_tree, args.tol, args.atol, args.map_v2)
    if args.out:
        args.out.write_text(report)
        log.info("report written to %s", args.out)
    else:
        sys.stdout.write(report)
    return n_fail


if __name__ == "__main__":
    sys.exit(min(main(), 255))
