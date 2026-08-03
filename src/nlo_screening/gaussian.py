# SPDX-License-Identifier: GPL-3.0-only
"""Parsers for Gaussian 16 text output.

A missing section raises rather than returning a default, so a truncated or failed
job cannot propagate a silent value into the descriptor tables.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import math
import re
from typing import Iterable

DNUM = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[DEde][+-]?\d+)?"
AU_TO_1E30_ESU = 8.6393e-3  # 1 a.u. = 8.6393e-33 esu


def _f(value: str) -> float:
    return float(value.replace("D", "E").replace("d", "e"))


def read_text(path: str | Path) -> str:
    return Path(path).read_text(encoding="utf-8", errors="replace")


def normal_termination(text_or_path: str | Path) -> bool:
    text = read_text(text_or_path) if Path(str(text_or_path)).exists() else str(text_or_path)
    return "Normal termination of Gaussian" in text and "Error termination" not in text


@dataclass(frozen=True)
class DynamicSHGResult:
    wavelength_nm: float
    beta_x_au: float
    beta_y_au: float
    beta_z_au: float
    beta_total_au: float
    beta_total_1e30_esu: float
    occurrence: int


def _beta_blocks(text: str) -> list[tuple[float, str]]:
    header = re.compile(r"Beta\(-2w;w,w\)\s+w=\s*(%s)\s*nm:" % DNUM, re.I)
    matches = list(header.finditer(text))
    blocks: list[tuple[float, str]] = []
    for i, m in enumerate(matches):
        end = matches[i + 1].start() if i + 1 < len(matches) else min(len(text), m.end() + 6000)
        blocks.append((_f(m.group(1)), text[m.end():end]))
    return blocks


def parse_dynamic_shg(
    text_or_path: str | Path,
    wavelength_nm: float | None = None,
    occurrence: str | int = "last",
    tolerance_nm: float = 0.2,
) -> DynamicSHGResult:
    """Parse Gaussian's beta(-2w;w,w) vector and return its Euclidean norm.

    Gaussian commonly prints the block in both input and dipole orientations.
    The Cartesian components differ after rotation but the norm is invariant.
    By default the last matching block is used, matching the deposited tables.
    """
    text = read_text(text_or_path) if Path(str(text_or_path)).exists() else str(text_or_path)
    blocks = _beta_blocks(text)
    if wavelength_nm is not None:
        blocks = [b for b in blocks if abs(b[0] - wavelength_nm) <= tolerance_nm]
    if not blocks:
        target = "requested wavelength" if wavelength_nm is not None else "any wavelength"
        raise ValueError(f"No Beta(-2w;w,w) block found for {target}.")
    if occurrence == "last":
        idx = len(blocks) - 1
    elif occurrence == "first":
        idx = 0
    elif isinstance(occurrence, int):
        idx = occurrence
    else:
        raise ValueError("occurrence must be 'first', 'last', or an integer index")
    wl, block = blocks[idx]
    vals: dict[str, float] = {}
    for axis in ("x", "y", "z"):
        m = re.search(rf"(?m)^\s*{axis}\s+({DNUM})\s+", block)
        if not m:
            raise ValueError(f"Missing {axis} component in the SHG block at {wl:g} nm")
        vals[axis] = _f(m.group(1))
    total = math.sqrt(sum(v * v for v in vals.values()))
    return DynamicSHGResult(
        wavelength_nm=wl,
        beta_x_au=vals["x"],
        beta_y_au=vals["y"],
        beta_z_au=vals["z"],
        beta_total_au=total,
        beta_total_1e30_esu=total * AU_TO_1E30_ESU,
        occurrence=idx,
    )


@dataclass(frozen=True)
class TDState:
    state: int
    multiplicity: str
    energy_eV: float
    wavelength_nm: float
    oscillator_strength: float


def parse_td_states(text_or_path: str | Path) -> list[TDState]:
    text = read_text(text_or_path) if Path(str(text_or_path)).exists() else str(text_or_path)
    pat = re.compile(
        rf"Excited State\s+(\d+):\s+([^\s]+).*?({DNUM})\s+eV\s+({DNUM})\s+nm\s+f=({DNUM})",
        re.I,
    )
    states = [
        TDState(int(m.group(1)), m.group(2), _f(m.group(3)), _f(m.group(4)), _f(m.group(5)))
        for m in pat.finditer(text)
    ]
    if not states:
        raise ValueError("No Gaussian TD-DFT excited-state lines were found.")
    return states


def most_intense_state(states: Iterable[TDState]) -> TDState:
    states = list(states)
    if not states:
        raise ValueError("The state list is empty.")
    return max(states, key=lambda s: s.oscillator_strength)


def parse_last_standard_orientation(text_or_path: str | Path) -> list[tuple[int, int, float, float, float]]:
    """Return the last Gaussian Standard orientation table.

    Each record is (center_number, atomic_number, x, y, z), with coordinates in Å.
    """
    text = read_text(text_or_path) if Path(str(text_or_path)).exists() else str(text_or_path)
    starts = [m.start() for m in re.finditer(r"Standard orientation:", text)]
    if not starts:
        starts = [m.start() for m in re.finditer(r"Input orientation:", text)]
    if not starts:
        raise ValueError("No Gaussian orientation table was found.")
    chunk = text[starts[-1]:]
    lines = chunk.splitlines()
    dash = [i for i, line in enumerate(lines) if re.match(r"\s*-{20,}\s*$", line)]
    if len(dash) < 3:
        raise ValueError("The final orientation table is incomplete.")
    records = []
    for line in lines[dash[1] + 1:dash[2]]:
        parts = line.split()
        if len(parts) < 6:
            continue
        try:
            records.append((int(parts[0]), int(parts[1]), float(parts[3]), float(parts[4]), float(parts[5])))
        except ValueError:
            continue
    if not records:
        raise ValueError("No coordinates could be parsed from the final orientation table.")
    return records


def parse_frontier_orbitals(text_or_path: str | Path) -> tuple[float, float]:
    """Return the last alpha HOMO and first following alpha LUMO in hartree."""
    text = read_text(text_or_path) if Path(str(text_or_path)).exists() else str(text_or_path)
    occ = list(re.finditer(r"Alpha\s+occ\. eigenvalues --\s+(.+)", text))
    virt = list(re.finditer(r"Alpha\s+virt\. eigenvalues --\s+(.+)", text))
    if not occ or not virt:
        raise ValueError("Alpha occupied/virtual eigenvalue lines were not found.")
    # Use the final occupied line and the first virtual line after it.
    om = occ[-1]
    vm = next((m for m in virt if m.start() > om.start()), virt[-1])
    homo = _f(re.findall(DNUM, om.group(1))[-1])
    lumo = _f(re.findall(DNUM, vm.group(1))[0])
    return homo, lumo


def parse_dipole_debye(text_or_path: str | Path) -> tuple[float, float, float, float]:
    text = read_text(text_or_path) if Path(str(text_or_path)).exists() else str(text_or_path)
    pat = re.compile(
        rf"Dipole moment \(field-independent basis, Debye\):\s*\n\s*X=\s*({DNUM})\s+Y=\s*({DNUM})\s+Z=\s*({DNUM})\s+Tot=\s*({DNUM})",
        re.I,
    )
    ms = list(pat.finditer(text))
    if not ms:
        raise ValueError("Dipole moment block was not found.")
    return tuple(_f(x) for x in ms[-1].groups())  # type: ignore[return-value]
