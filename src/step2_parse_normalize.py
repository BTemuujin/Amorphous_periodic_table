"""Step 2: Data Parsing and Normalization.

Parses experimental amorphous records into a normalized schema:
- Splits chemical formulas (including hyphenated multi-component oxide/chalcogenide/halide
  compositions) into individual elemental constituents and normalized stoichiometric
  atomic fractions (sum x_i = 1.0).
- Strictly filters out purely organic compounds while retaining inorganic carbides,
  oxycarbides, carbonitrides, and metal-metalloid glasses.
- Normalizes formulas to standard IUPAC electropositive-to-electronegative notation.
- Flags systems and central network-forming elements reported with tetrahedral local
  coordination (e.g., SiO4, GeO4, AlO4, PO4, BO4, GaO4, BeF4, ZnCl4, SiS4, GeSe4, PS4,
  SiN4, sp3 Si4/Ge4/C4).
- Exports the clean dataset to `amorphous_systems.json`.
"""

from __future__ import annotations

import os

for _blas_var in (
    "OPENBLAS_NUM_THREADS",
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
    "BLIS_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
    os.environ.setdefault(_blas_var, "1")

from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
import json
import math
import re
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

from src.step1_retrieve_literature import VALID_ELEMENTS

# Approximate IUPAC Table VI electronegativity/electropositivity sequence
# (lower rank = more electropositive, placed earlier in IUPAC formula).
IUPAC_ORDER_RANK: Dict[str, int] = {
    # Alkali metals
    "Cs": 1, "Rb": 2, "K": 3, "Na": 4, "Li": 5,
    # Alkaline earth metals
    "Ba": 6, "Sr": 7, "Ca": 8, "Mg": 9, "Be": 10,
    # Rare earths / Lanthanides, Actinides & Group 3
    "La": 11, "Ce": 12, "Pr": 13, "Nd": 14, "Sm": 15, "Eu": 16,
    "Gd": 17, "Tb": 18, "Dy": 19, "Ho": 20, "Er": 21, "Tm": 22,
    "Yb": 23, "Lu": 24, "Th": 25, "U": 26, "Y": 27, "Sc": 28,
    # Group 4-12 Transition Metals
    "Hf": 29, "Zr": 30, "Ti": 31,
    "Ta": 32, "Nb": 33, "V": 34,
    "W": 35, "Mo": 36, "Cr": 37,
    "Re": 38, "Mn": 39,
    "Os": 40, "Ru": 41, "Fe": 42,
    "Ir": 43, "Rh": 44, "Co": 45,
    "Pt": 46, "Pd": 47, "Ni": 48,
    "Au": 49, "Ag": 50, "Cu": 51,
    "Hg": 52, "Cd": 53, "Zn": 54,
    # Post-transition metals & Metalloids (Group 13-15)
    "Tl": 55, "In": 56, "Ga": 57, "Al": 58, "B": 59,
    "Pb": 60, "Sn": 61, "Ge": 62, "Si": 63, "C": 64,
    "Bi": 65, "Sb": 66, "As": 67, "P": 68, "N": 69,
    # Hydrogen & Chalcogens & Halogens
    "H": 70,
    "Te": 71, "Se": 72, "S": 73, "O": 74,
    "I": 75, "Br": 76, "Cl": 77, "F": 78,
}

COMPONENT_REGEX = re.compile(r"^([0-9]*\.?[0-9]+)?(.*)$")
ELEMENT_TOKEN_REGEX = re.compile(r"([A-Z][a-z]?)([0-9]*\.?[0-9]+)?")
INNER_GROUP_REGEX = re.compile(r"[\(\[]([^\(\)\[\]]+)[\)\]]([0-9]*\.?[0-9]+)?")
WORD_BOUNDARY_TETRAHEDR_REGEX = re.compile(r"\btetrahedr", re.IGNORECASE)

# Central cations/metalloids eligible for tetrahedral_coordination_flag = 1 when their
# reported coordination environment explicitly describes tetrahedral (CN=4) geometry.
CENTRAL_TETRAHEDRAL_CANDIDATES = {
    "Si", "Ge", "Al", "P", "B", "Ga", "As", "V", "Ti", "Mo", "W",
    "Zn", "Be", "C", "Sn", "In", "Cd",
}

ANION_LIGANDS = {"O", "S", "Se", "Te", "N", "F", "Cl", "Br"}

PRIMARY_NETWORK_FORMERS = {"Si", "Ge", "B", "P", "As"}
INTERMEDIATE_ELEMENTS = {
    "Al", "Ga", "Ti", "V", "Mo", "W", "Te", "Se", "S", "Sb", "Bi",
    "Zn", "Pb", "Be", "Fe", "Nb", "Ta", "Zr", "Hf", "Sn", "In", "Cd", "C", "N", "Sc",
    "Tl", "Os", "Th", "Hg",
}
ELECTROPOSITIVE_MODIFIER_CATIONS = {
    "Li", "Na", "K", "Rb", "Cs", "Ag",
    "Mg", "Ca", "Sr", "Ba",
    "Y", "La", "Ce", "Pr", "Nd", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "U",
}




def _format_coeff(val: float) -> str:
    """Format stoichiometric coefficient as plain decimal (never scientific notation)."""
    text = f"{val:.10f}".rstrip("0").rstrip(".")
    return text or "0"


def parse_single_formula_unit(sub_formula: str) -> Dict[str, float]:
    """Parse a single chemical formula unit, recursively expanding parenthesized/bracketed groups.

    Validates balanced parentheses/brackets, full-string element-token coverage, valid IUPAC
    element symbols, and strictly positive stoichiometric counts.

    Examples:
        'Ca(PO3)2' -> {'Ca': 1.0, 'P': 2.0, 'O': 6.0}
        '(Zr0.5Cu0.5)90Al10' -> {'Zr': 45.0, 'Cu': 45.0, 'Al': 10.0}
    """
    expr = sub_formula.strip()
    if not expr:
        raise ValueError("Empty chemical formula unit")

    # Iteratively expand innermost (...)m or [...]m groups until flat
    while True:
        match = INNER_GROUP_REGEX.search(expr)
        if not match:
            break
        open_delim = expr[match.start()]
        close_pos = match.end() - len(match.group(2) or "") - 1
        close_delim = expr[close_pos]
        if (open_delim == "(" and close_delim != ")") or (open_delim == "[" and close_delim != "]"):
            raise ValueError(f"Mismatched delimiters in formula unit: {sub_formula}")
        inner_content, mult_str = match.groups()
        group_mult = float(mult_str) if mult_str else 1.0
        if group_mult <= 0:
            raise ValueError(f"Non-positive group multiplier {group_mult} in formula: {sub_formula}")
        inner_counts = parse_single_formula_unit(inner_content)
        expanded_str = "".join(
            f"{el}{_format_coeff(cnt * group_mult)}" for el, cnt in inner_counts.items()
        )
        expr = expr[: match.start()] + expanded_str + expr[match.end() :]

    if any(ch in expr for ch in "()[]"):
        raise ValueError(f"Unbalanced parentheses or brackets in formula unit: {sub_formula}")

    unit_counts: Dict[str, float] = {}
    pos = 0
    for el_match in ELEMENT_TOKEN_REGEX.finditer(expr):
        if el_match.start() != pos:
            raise ValueError(
                f"Invalid syntax '{expr[pos:el_match.start()]}' in formula unit: {sub_formula}"
            )
        el, count_str = el_match.groups()
        if el not in VALID_ELEMENTS:
            raise ValueError(f"Unknown chemical element '{el}' in formula unit: {sub_formula}")
        count = float(count_str) if count_str else 1.0
        if count <= 0:
            raise ValueError(
                f"Non-positive stoichiometry {count} for '{el}' in formula unit: {sub_formula}"
            )
        unit_counts[el] = unit_counts.get(el, 0.0) + count
        pos = el_match.end()

    if pos != len(expr) or not unit_counts:
        raise ValueError(
            f"Unparsed trailing token '{expr[pos:]}' in formula unit: {sub_formula}"
        )
    return unit_counts


def parse_molar_counts(formula: str) -> Tuple[Dict[str, float], int]:
    """Parse single or separator-delimited multi-component formula into molar counts and part count.

    Note:
        Multi-component formulas (separated by ``-``, ``–``, ``—``, ``·``, ``•``, ``⋅``, ``*``,
        or ``+``, e.g., ``xA-yB`` such as ``2Fe2O3-3P2O5`` or ``14Li2S-5P2S5-GeS2``) interpret
        leading numerical coefficients as molar ratios of the respective oxide/chalcogenide/halide
        components (defaulting to 1.0 when omitted, e.g., equimolar ``ZnO-B2O3``). Weight-percent
        (wt.%) or unprefixed phase-system notations must be converted to explicit molar
        stoichiometry before catalog ingestion.
    """
    cleaned = formula.strip()
    if not cleaned:
        raise ValueError("Empty chemical formula")

    parts = [p.strip() for p in re.split(r"[-–—·•⋅*+]", cleaned)]
    if not parts or any(not p for p in parts):
        raise ValueError(f"Malformed multi-component separator in formula: {formula}")

    raw_counts: Dict[str, float] = {}
    for part in parts:
        comp_match = COMPONENT_REGEX.match(part)
        if not comp_match:
            raise ValueError(f"Invalid component '{part}' in formula: {formula}")
        mult_str, sub_formula = comp_match.groups()
        multiplier = float(mult_str) if mult_str else 1.0
        if multiplier <= 0:
            raise ValueError(f"Non-positive component multiplier {multiplier} in formula: {formula}")
        unit_counts = parse_single_formula_unit(sub_formula)
        for el, count in unit_counts.items():
            raw_counts[el] = raw_counts.get(el, 0.0) + multiplier * count

    return raw_counts, len(parts)


def parse_chemical_formula(formula: str) -> Dict[str, float]:
    """Parse single or hyphenated multi-component chemical formula into normalized atomic fractions.

    Hyphenated formulas ``xA-yB`` are treated as molar combinations of components ``A`` and ``B``.

    Examples:
        'SiO2' -> {'Si': 1/3, 'O': 2/3}
        'Na2O-CaO-5SiO2' -> Na:2, Ca:1, Si:5, O:12 -> normalized to sum = 1.0
        'Ca(PO3)2' -> Ca:1/9, P:2/9, O:6/9
        '(Zr0.5Cu0.5)90Al10' -> Zr:0.45, Cu:0.45, Al:0.10
    """
    raw_counts, _ = parse_molar_counts(formula)
    total = sum(raw_counts.values())
    if total <= 0:
        raise ValueError(f"Could not parse any valid elements from formula: {formula}")

    normalized: Dict[str, float] = {}
    running_sum = 0.0
    items = list(raw_counts.items())
    for idx, (el, val) in enumerate(items):
        if idx < len(items) - 1:
            frac = round(val / total, 6)
            normalized[el] = frac
            running_sum += frac
        else:
            normalized[el] = round(max(0.0, 1.0 - running_sum), 6)

    return normalized


def is_purely_organic(elements: List[str], material_class: str) -> bool:
    """Return True if the entry is a purely organic compound (e.g., glucose, PMMA, o-terphenyl).

    Preserves elemental tetrahedral amorphous carbon ('C') and inorganic carbides/oxycarbides/
    carbonitrides/metallic glasses (which contain Si, B, Fe, Mn, Mo, Cr, Ca, etc.).
    """
    if material_class.lower().startswith("organic"):
        return True
    el_set = set(elements)
    if el_set == {"C"}:
        # Elemental tetrahedral amorphous carbon (ta-C) is an inorganic covalent network
        return False
    organic_only_alphabet = {"C", "H", "O", "N"}
    if "C" in el_set and "H" in el_set and el_set.issubset(organic_only_alphabet):
        return True
    return False


def format_iupac_formula(
    raw_formula: str, atomic_fractions: Dict[str, float] | None = None
) -> str:
    """Format chemical formula in standard IUPAC electropositive-to-electronegative order.

    - Preserves standard metallurgical atomic-percentage convention (sum = 100) for single-unit
      alloy formulas such as `Fe80B20` -> `Fe80B20` or `(Zr0.5Cu0.5)90Al10` -> `Zr45Cu45Al10`.
    - For stoichiometric oxide, chalcogenide, halide, and covalent compounds (whether written as
      single units like `Ca(PO3)2` / `Li2B2S4` or hyphenated like `CaO-P2O5` / `Li2S-B2S3` /
      `2MgO-2Al2O3-5SiO2`), uses `fractions.Fraction` + LCM/GCD reduction to produce a canonical
      empirical IUPAC formula (`CaP2O6`, `LiBS2`, `Mg2Al4Si5O18`).
    """
    molar_counts, num_parts = parse_molar_counts(raw_formula)
    if not molar_counts and atomic_fractions:
        molar_counts = dict(atomic_fractions)
        num_parts = 1

    sorted_elements = sorted(
        molar_counts.keys(), key=lambda el: (IUPAC_ORDER_RANK.get(el, 99), el)
    )

    total_moles = sum(molar_counts.values())
    # Preserve metallurgical atomic-percentage convention (sum == 100) for single-part alloy formulas
    is_atomic_percent = abs(total_moles - 100.0) < 1e-2 and num_parts == 1

    if not is_atomic_percent:
        fracs = [
            Fraction(molar_counts[el]).limit_denominator(1000)
            for el in sorted_elements
        ]
        # Compute LCM of denominators so all ratios become exact integers
        denom_lcm = 1
        for f in fracs:
            denom_lcm = math.lcm(denom_lcm, f.denominator)
        scaled_ints = [int(f * denom_lcm) for f in fracs]
        if all(val > 0 for val in scaled_ints):
            common_div = scaled_ints[0]
            for val in scaled_ints[1:]:
                common_div = math.gcd(common_div, val)
            common_div = max(1, common_div)
            reduced_ints = [val // common_div for val in scaled_ints]
            # Use canonical reduced empirical integers when denominators are clean
            if max(reduced_ints) <= 60 and denom_lcm <= 20:
                tokens = [
                    f"{el}{c if c > 1 else ''}"
                    for el, c in zip(sorted_elements, reduced_ints)
                ]
                return "".join(tokens)

    tokens = []
    for el in sorted_elements:
        val = molar_counts[el]
        if abs(val - 1.0) < 1e-4 and not is_atomic_percent:
            tokens.append(el)
        elif abs(val - round(val)) < 1e-4:
            tokens.append(f"{el}{int(round(val))}")
        else:
            formatted = f"{val:.2f}".rstrip("0").rstrip(".")
            tokens.append(f"{el}{formatted}")
    return "".join(tokens)


def is_element_tetrahedral_former(
    el: str, coord_desc: str, material_class: str = ""
) -> bool:
    """Determine if a specific element is a central tetrahedrally coordinated atom (Resolution A3).

    Sets flag = 1 strictly for central tetrahedral network formers/intermediates (CN=4)
    (e.g., Si in SiO4/SiS4/SiN4/Si4, Ge in GeO4/GeS4/GeSe4/Ge4, Al in AlO4/AlN4,
    P in PO4/PS4/PSe4, B when BO4/BS4/BN4 is present, Ga in GaO4/GaS4/GaSe4/GaN4/GaAs4,
    Be in BeF4, Zn in ZnO4/ZnCl4/ZnAs4, V in VO4, Ti in TiO4, Mo in MoO4, W in WO4,
    C in sp3 C4/SiC/SiOC).
    Metallic glasses (CN=8-15 polytetrahedral/icosahedral/trigonal-prism packing),
    anions (O, S, Se, Te, F, Cl, I), and modifiers (Na, K, Li, Ca, Mg, Ba, etc.) return False.
    """
    if material_class == "Metallic Glass":
        return False
    if el not in CENTRAL_TETRAHEDRAL_CANDIDATES:
        return False
    desc_lower = coord_desc.lower()
    # Explicitly strip Frank-Kasper/metallic 'polytetrahedral', 'quasi-tetrahedral',
    # and 'tetrahedral interstices' phrases before testing for true 4-coordinate motifs
    desc_cleaned = (
        desc_lower.replace("polytetrahedral", " ")
        .replace("polytetrahedra", " ")
        .replace("quasi-tetrahedral", " ")
        .replace("quasi-tetrahedra", " ")
        .replace("tetrahedral interstices", " ")
        .replace("tetrahedral interstice", " ")
        .replace("icosahedral/tetrahedral", " ")
    )
    if any(
        high_cn in desc_cleaned
        for high_cn in (
            "cn=7", "cn=8", "cn=9", "cn=10", "cn=11",
            "cn=12", "cn=13", "cn=14", "cn=15", "cn=16",
        )
    ):
        return False
    if WORD_BOUNDARY_TETRAHEDR_REGEX.search(desc_cleaned):
        return True
    # Match explicit MX4 motifs like SiO4, GeO4, AlO4, PO4, BO4, BS4, GaO4, BeF4, ZnCl4, ZnBr4, sp3
    tet_patterns = [
        f"{el.lower()}o4", f"{el.lower()}s4", f"{el.lower()}se4", f"{el.lower()}te4",
        f"{el.lower()}n4", f"{el.lower()}f4", f"{el.lower()}cl4", f"{el.lower()}br4",
        f"{el.lower()}4",
        "sp3", "cn=4", "cn=3,4", "cn=4,6", "cn=4-5", "cn=4-6",
    ]
    return any(pat in desc_cleaned for pat in tet_patterns)


def classify_element_role_in_material(
    el: str,
    material_class: str,
    is_tet_center: bool,
    coord_desc: str,
    num_elements: int = 2,
) -> str:
    """Assign functional structural role for the element in this specific material."""
    if is_tet_center:
        if el in PRIMARY_NETWORK_FORMERS:
            return "Primary Tetrahedral Network Former"
        return "Tetrahedral Intermediate / Network Former"

    if el in PRIMARY_NETWORK_FORMERS:
        if material_class == "Metallic Glass":
            return "Glass-Forming Metalloid Solute"
        return "Trigonal/Pyramidal Network Former"

    if material_class == "Metallic Glass":
        if num_elements == 1:
            return "Metallic Glass Matrix / Cluster Former"
        if el in {"C", "Si", "B", "P", "Ge", "Sn", "Al", "Ga", "Be"}:
            return "Topological/Electronic Stabilizer (Metalloid/Simple Metal)"
        if el in ELECTROPOSITIVE_MODIFIER_CATIONS:
            return "BMG Large-Atom Host / Topological Cage"
        return "Metallic Glass Matrix / Cluster Former"


    if el == "Te" and material_class == "Oxide":
        return "Network Intermediate"

    if el in ANION_LIGANDS:
        return "Bridging/Terminal Anion Ligand"

    if el in INTERMEDIATE_ELEMENTS:
        return "Network Intermediate"

    return "Network Modifier / Charge Compensator"



SYNTHESIS_REGIME_LABELS: Dict[str, str] = {
    "bulk_melt_quenched": "Bulk Melt-Quenched Glass",
    "rapid_quenched_ribbon": "Rapid Ribbon / Splat / Levitation",
    "vapor_thin_film": "Vapor / Thin-Film Deposition",
    "chemical_solid_state": "Solid-State / Chemical Amorphization",
}

VAPOR_THIN_FILM_FORMULAS: set[str] = {
    "Si", "Ge", "C", "SiH0.12", "SiC", "Si3N4", "BN", "BC2N", "As", "Sb", "B",
    "Si0.5Ge0.5", "GaAs", "InP", "GaN", "AlN", "ZnSnAs2", "GeTe4",
    "FeGe", "FeGe3", "FeSi", "Fe3Si7", "CoSi", "CoGe", "MnSi", "Cr3Si7",
    "Gd7Si43", "Tb3Si17", "Gd3Ge17", "MoGe", "NbSi",
    "W0.5Re0.5", "Rh75Si25", "Ru75B25", "Ta55Ni45", "V45Zr55", "Bi", "Ga",
    "Al2O3", "HfO2-4SiO2", "ZrO2-4SiO2", "InGaZnO4", "TiO2", "Ta2O5", "HfO2", "ZrO2",
    "ZnSnO3", "OsO2", "BaO-P2O5",
    "Bi2Se3", "Bi2Te3", "Sb2Te3", "Sb2S3", "Ge2Sb2Te5", "Sb2Se3", "GeTe",
    "Ge20Sb5Se75", "Ag5In5Sb60Te30",
}

CHEMICAL_SOLID_STATE_FORMULAS: set[str] = {
    "SiBN3C", "SiOC0.4", "Ca0.02SiC0.25O1.52",
    "14Li2S-5P2S5-GeS2", "Li28GeP10S41", "Na3PS4", "Li3PS4", "Li7P3S11",
    "Mn26Al74", "H2O", "MnSiO3", "CoSiO3",
    "P", "MoS3", "MoS2", "In2O3",
}

RAPID_QUENCHED_OXIDE_FORMULAS: set[str] = {
    "CaAl2O4", "BaB4O7", "Bi2B4O9", "Y3Al5O12", "BaTi2O5", "MgSiO3", "S",
}


def classify_synthesis_regime(
    raw_formula: str,
    iupac_formula: str,
    material_class: str,
    verification_method: str,
    note: str,
    explicit_regime: str = "",
    source_reference: str = "",
) -> Tuple[str, str]:
    """Classify each amorphous system into its canonical 4-regime synthesis taxonomy."""
    if explicit_regime in SYNTHESIS_REGIME_LABELS:
        return explicit_regime, SYNTHESIS_REGIME_LABELS[explicit_regime]

    if raw_formula in CHEMICAL_SOLID_STATE_FORMULAS or iupac_formula in CHEMICAL_SOLID_STATE_FORMULAS:
        return "chemical_solid_state", SYNTHESIS_REGIME_LABELS["chemical_solid_state"]

    if raw_formula in VAPOR_THIN_FILM_FORMULAS or iupac_formula in VAPOR_THIN_FILM_FORMULAS:
        return "vapor_thin_film", SYNTHESIS_REGIME_LABELS["vapor_thin_film"]

    if raw_formula in RAPID_QUENCHED_OXIDE_FORMULAS or iupac_formula in RAPID_QUENCHED_OXIDE_FORMULAS:
        return "rapid_quenched_ribbon", SYNTHESIS_REGIME_LABELS["rapid_quenched_ribbon"]

    combined = f"{verification_method} {note}".lower()
    if any(
        kw in combined
        for kw in (
            "ball milling",
            "ball-mill",
            "ball mill",
            "mechanochem",
            "hydrotherm",
            "solvotherm",
            "chemical decompos",
            "polymer-derived",
            "pyrolysis",
            "sol-gel",
            "wet-chemical",
            "wet-chemically",
            "thermally decomposed",
            "chemically precipitated",
            "solid-state thermal",
            "precipitat",
            "thermally converted",
            "thermal conversion",
            "electroplat",
            "electrodepos",
            "pressure-induced amorphization",
        )
    ):
        return "chemical_solid_state", SYNTHESIS_REGIME_LABELS["chemical_solid_state"]

    if any(
        kw in combined
        for kw in (
            "sputter",
            "co-evaporat",
            "e-beam",
            "uhv-deposited",
            "uhv – deposited",
            "thermally evaporated",
            "chemical-vapor-deposited",
            "cathodic vacuum arc",
            "flash-evaporated",
            "flash evaporation",
            "ion-beam sputtered",
            "pulsed-laser",
            "quench-condensed",
        )
    ) or bool(re.search(r"\b(?:pe|lp|mo|aa|ap|hw)?cvd\b", combined)):
        return "vapor_thin_film", SYNTHESIS_REGIME_LABELS["vapor_thin_film"]

    if any(
        kw in combined
        for kw in (
            "aerodynamic levitation",
            "aerodynamically levitated",
            "containerless",
            "splat-quench",
            "twin-roller",
            "roller-quench",
        )
    ):
        return "rapid_quenched_ribbon", SYNTHESIS_REGIME_LABELS["rapid_quenched_ribbon"]

    if material_class == "Metallic Glass":
        src_ref_lower = source_reference.lower()
        has_explicit_bmg = (
            any(
                bmg_kw in combined
                for bmg_kw in (
                    "bulk",
                    "vitreloy",
                    "sam1651",
                    "casting diameter",
                    "critical cooling rate",
                    "cu-mold",
                    "copper-mold",
                    "fluxed",
                    "cylinder",
                )
            )
            or bool(re.search(r"\b(?:bmgs?|rods?|ingots?)\b", combined))
            or bool(re.search(r"\b\d+(?:\.\d+)?\s*mm\b(?!\s*2)", combined))
            or any(
                ref_kw in src_ref_lower
                for ref_kw in ("bulk metallic glass", "bulk glass", "bulk glassy")
            )
        )
        has_explicit_ribbon = any(
            rib_kw in combined
            for rib_kw in (
                "ribbon",
                "melt-spun",
                "melt spun",
                "melt spinning",
                "melt-spinning",
                "liquid-quenched",
                "liquid quenching",
                "splat",
                "rapidly solidified",
                "metglas",
            )
        )
        if has_explicit_bmg and not has_explicit_ribbon:
            return "bulk_melt_quenched", SYNTHESIS_REGIME_LABELS["bulk_melt_quenched"]
        return "rapid_quenched_ribbon", SYNTHESIS_REGIME_LABELS["rapid_quenched_ribbon"]

    return "bulk_melt_quenched", SYNTHESIS_REGIME_LABELS["bulk_melt_quenched"]


def _parse_temp_kelvin(text: str, symbol_pattern: str) -> Optional[float]:
    """Parse a characteristic temperature (in K or °C converted to K) from text."""
    k_match = re.search(rf"\b{symbol_pattern}\s*[=~≈]\s*(\d+(?:\.\d+)?)\s*K\b", text)
    if k_match:
        return float(k_match.group(1))
    c_match = re.search(rf"\b{symbol_pattern}\s*[=~≈]\s*(\d+(?:\.\d+)?)\s*°\s*C\b", text)
    if c_match:
        return round(float(c_match.group(1)) + 273.15, 2)
    return None


_RC_TOKEN_PATTERN = (
    r"(?:\d+(?:\.\d+)?\s*[x×*]\s*)?10\^\s*[+-]?\d+(?:\.\d+)?"
    r"|\d+(?:\.\d+)?(?:[eE][+-]?\d+)?"
)
_RC_SINGLE_POW_RE = re.compile(
    r"^(?:(?P<coeff>\d+(?:\.\d+)?)\s*[x×*]\s*)?10\^\s*(?P<exp>[+-]?\d+(?:\.\d+)?)$",
    re.IGNORECASE,
)
_RC_SINGLE_FLOAT_RE = re.compile(r"^\d+(?:\.\d+)?(?:[eE][+-]?\d+)?$")
_RC_RANGE_RE = re.compile(
    rf"^\s*({_RC_TOKEN_PATTERN})\s*[-–—]\s*({_RC_TOKEN_PATTERN})\s*$",
    re.IGNORECASE,
)


def _parse_single_cooling_rate(token: str) -> Optional[float]:
    """Parse a single cooling rate literal (decimal, e-notation, 10^N, or A x 10^N)."""
    t = token.strip()
    if not t:
        return None
    m_pow = _RC_SINGLE_POW_RE.match(t)
    if m_pow:
        coeff = float(m_pow.group("coeff")) if m_pow.group("coeff") else 1.0
        exp = float(m_pow.group("exp"))
        val = coeff * (10.0 ** exp)
        return val if val > 0 else None
    if _RC_SINGLE_FLOAT_RE.match(t):
        val = float(t)
        return val if val > 0 else None
    return None


def _parse_cooling_rate_value(token: str) -> Optional[float]:
    """Parse a cooling rate value or range ('low-high', geometric mean) in K/s."""
    t = token.strip()
    if not t:
        return None
    m_range = _RC_RANGE_RE.match(t)
    if m_range:
        v1 = _parse_single_cooling_rate(m_range.group(1))
        v2 = _parse_single_cooling_rate(m_range.group(2))
        if v1 and v2 and v1 > 0 and v2 > 0:
            return math.sqrt(v1 * v2)
        return None
    return _parse_single_cooling_rate(t)


def extract_gfa_metrics(
    verification_method: str,
    note: str,
    synthesis_regime: str,
    material_class: str,
    raw_formula: str = "",
) -> Dict[str, Any]:
    """Extract glass transition (Tg), crystallization (Tx), Delta Tx, D_max, and log10(Rc) estimates."""
    combined = f"{verification_method} {note}"
    tg_K = _parse_temp_kelvin(combined, r"T_?g")
    tx_K = _parse_temp_kelvin(combined, r"T_?x")

    delta_tx_K: Optional[float] = None
    dtx_match = re.search(
        r"(?:Delta\s*T_?x|ΔT_?x)\s*[=~≈]\s*(\d+(?:\.\d+)?)\s*K\b", combined
    )
    if dtx_match:
        delta_tx_K = float(dtx_match.group(1))
    elif tg_K is not None and tx_K is not None and tx_K > tg_K:
        delta_tx_K = round(tx_K - tg_K, 1)

    d_mm: Optional[float] = None
    if material_class == "Metallic Glass" and synthesis_regime == "bulk_melt_quenched":
        diams = [
            float(m.group(1))
            for m in re.finditer(
                r"(?:>\s*|≥\s*|~\s*)?(\d+(?:\.\d+)?)\s*mm\b(?!\s*2)", combined
            )
        ]
        diams = [d for d in diams if 0.5 <= d <= 100.0]
        if diams:
            d_mm = max(diams)

    rc_match = re.search(
        rf"\b(?:critical cooling rate|R_?c)\b\s*(?:(?:of|to)\s*)?(?:<=|≥|>=|≤|[=~≈<>])?\s*((?:{_RC_TOKEN_PATTERN})(?:\s*[-–—]\s*(?:{_RC_TOKEN_PATTERN}))?)\s*K\s*/\s*s",
        combined,
        re.IGNORECASE,
    )
    rc_val = _parse_cooling_rate_value(rc_match.group(1)) if rc_match else None
    log10_rc: Optional[float]
    rc_is_direct_measurement: bool
    rc_provenance: Optional[str]

    if rc_val is not None and rc_val > 0:
        log10_rc = round(math.log10(rc_val), 2)
        rc_is_direct_measurement = True
        rc_provenance = "measured"
    else:
        rc_is_direct_measurement = False
        combined_lower = combined.lower()
        if synthesis_regime == "bulk_melt_quenched":
            if material_class in {"Oxide", "Chalcogenide", "Halide"}:
                canonical_slow_formers = {
                    "SiO2", "B2O3", "GeO2", "P2O5", "As2S3", "As2Se3", "GeSe2", "BeF2"
                }
                if raw_formula in canonical_slow_formers:
                    log10_rc = -1.0
                else:
                    log10_rc = 0.5
            elif material_class == "Metallic Glass":
                if d_mm is not None:
                    if d_mm >= 10.0:
                        log10_rc = 0.3
                    elif d_mm >= 5.0:
                        log10_rc = 1.2
                    else:
                        log10_rc = 2.0
                else:
                    log10_rc = 2.0
            else:
                log10_rc = 1.0
        elif synthesis_regime == "chemical_solid_state":
            # Solid-state / chemical amorphization has no physical liquid-melt cooling rate Rc
            log10_rc = None
        elif synthesis_regime == "rapid_quenched_ribbon":
            is_aerodynamic_levitation = (
                material_class == "Oxide"
                and (
                    "levitat" in combined_lower
                    or raw_formula in {"CaAl2O4", "Y3Al5O12", "MgSiO3", "BaB4O7", "BaTi2O5"}
                )
            )
            if is_aerodynamic_levitation:
                log10_rc = 2.5
            else:
                log10_rc = 5.5
        elif synthesis_regime == "vapor_thin_film":
            log10_rc = 9.5
        else:
            log10_rc = 1.0

        rc_provenance = "regime_estimate" if log10_rc is not None else None

    return {
        "tg_K": tg_K,
        "tx_K": tx_K,
        "delta_tx_K": delta_tx_K,
        "estimated_log10_rc_K_per_s": log10_rc,
        "rc_is_direct_measurement": rc_is_direct_measurement,
        "rc_provenance": rc_provenance,
        "critical_casting_diameter_mm": d_mm,
    }


def canonical_stoichiometry_key(
    atomic_fractions: Dict[str, float]
) -> Tuple[Tuple[str, float], ...]:
    """Build a canonical stoichiometry key sorted by IUPAC order rounded to 4 decimal places."""
    sorted_els = sorted(
        atomic_fractions.keys(), key=lambda e: (IUPAC_ORDER_RANK.get(e, 99), e)
    )
    return tuple((el, round(atomic_fractions[el], 4)) for el in sorted_els)


def _step2_worker_init() -> None:
    """Pin single-thread BLAS/OMP and lower worker scheduling priority."""
    for _blas_var in (
        "OPENBLAS_NUM_THREADS",
        "OMP_NUM_THREADS",
        "MKL_NUM_THREADS",
        "BLIS_NUM_THREADS",
        "NUMEXPR_NUM_THREADS",
    ):
        os.environ[_blas_var] = "1"
    try:
        os.nice(15)
    except OSError:
        pass


def _compute_struct_char_worker(kwargs: Dict[str, Any]) -> Dict[str, Any]:
    """Picklable ProcessPoolExecutor worker for system structural characterization."""
    from src.structural_characterization_data import compute_system_structural_characterization

    return compute_system_structural_characterization(**kwargs)


def run_step2_normalization(
    input_path: Path, output_path: Path
) -> Dict[str, Any]:
    """Execute Step 2 parsing, organic filtering, IUPAC normalization, and tetrahedral flagging."""
    from src.structural_characterization_data import compute_system_structural_characterization

    raw_payload = json.loads(input_path.read_text(encoding="utf-8"))
    raw_records = raw_payload.get("records", [])

    registry_path = Path(__file__).resolve().parent.parent / "data" / "verified_doi_registry.json"
    verified_dois_map: Dict[str, Dict[str, Any]] = {}
    if registry_path.exists():
        try:
            reg_data = json.loads(registry_path.read_text(encoding="utf-8"))
            verified_dois_map = reg_data.get("verified_dois", {})
        except Exception:
            verified_dois_map = {}

    normalized_systems: List[Dict[str, Any]] = []
    struct_char_jobs: List[Dict[str, Any]] = []
    filtered_organics: List[Dict[str, str]] = []
    seen_iupac_formulas: set[str] = set()
    seen_stoich_keys: set[Tuple[Tuple[str, float], ...]] = set()

    for rec in raw_records:
        raw_formula = rec["chemical_formula"]
        mat_class = rec["material_class"]
        constituents = rec["constituents"]

        if is_purely_organic(constituents, mat_class):
            filtered_organics.append(
                {
                    "raw_formula": raw_formula,
                    "material_class": mat_class,
                    "reason": "Purely organic glass filtered out per Step 2 requirement",
                }
            )
            continue

        atomic_fractions = parse_chemical_formula(raw_formula)
        iupac_formula = format_iupac_formula(raw_formula, atomic_fractions)
        stoich_key = canonical_stoichiometry_key(atomic_fractions)
        if iupac_formula in seen_iupac_formulas or stoich_key in seen_stoich_keys:
            continue
        seen_iupac_formulas.add(iupac_formula)
        seen_stoich_keys.add(stoich_key)

        coord_map: Dict[str, str] = rec.get("reported_coordination", {})

        element_entries: List[Dict[str, Any]] = []
        tet_elements_in_system: List[str] = []

        # Sort constituent entries in IUPAC order
        sorted_els = sorted(
            atomic_fractions.keys(), key=lambda e: (IUPAC_ORDER_RANK.get(e, 99), e)
        )

        for el in sorted_els:
            coord_desc = coord_map.get(el, "Not explicitly specified")
            tet_flag = (
                1 if is_element_tetrahedral_former(el, coord_desc, mat_class) else 0
            )
            if tet_flag == 1:
                tet_elements_in_system.append(el)
            role = classify_element_role_in_material(
                el, mat_class, tet_flag == 1, coord_desc, num_elements=len(sorted_els)
            )

            element_entries.append(
                {
                    "element_symbol": el,
                    "atomic_fraction": atomic_fractions[el],
                    "tetrahedral_coordination_flag": tet_flag,
                    "coordination_environment": coord_desc,
                    "element_role": role,
                }
            )

        system_tet_flag = 1 if len(tet_elements_in_system) > 0 else 0

        doi_str = rec["doi"].strip()
        doi_meta = verified_dois_map.get(doi_str.lower(), {})
        oa_meta = doi_meta.get("openalex") or {}
        paper_title = doi_meta.get("title", "")
        journal_name = doi_meta.get("journal", "")
        pub_year = doi_meta.get("year")
        authors_list = doi_meta.get("authors", [])
        abstract_snippet = oa_meta.get("abstract") or doi_meta.get("crossref_abstract") or ""

        verif_method = rec["amorphous_verification_technique"]
        conv_note = rec.get("crystalline_conversion_note", "")

        synth_regime, synth_label = classify_synthesis_regime(
            raw_formula=raw_formula,
            iupac_formula=iupac_formula,
            material_class=mat_class,
            verification_method=verif_method,
            note=conv_note,
            explicit_regime=rec.get("synthesis_regime", ""),
            source_reference=rec.get("source_reference", ""),
        )

        gfa_metrics = extract_gfa_metrics(
            verification_method=verif_method,
            note=conv_note,
            synthesis_regime=synth_regime,
            material_class=mat_class,
            raw_formula=raw_formula,
        )

        struct_char_jobs.append(
            {
                "formula": iupac_formula,
                "raw_formula": raw_formula,
                "material_class": mat_class,
                "atomic_fractions": atomic_fractions,
                "coord_map": coord_map,
                "verification_method": verif_method,
            }
        )

        normalized_systems.append(
            {
                "formula": iupac_formula,
                "raw_formula": raw_formula,
                "material_class": mat_class,
                "synthesis_regime": synth_regime,
                "synthesis_regime_label": synth_label,
                "verification_method": verif_method,
                "reference_doi": doi_str,
                "source_reference": rec.get("source_reference", ""),
                "paper_title": paper_title,
                "journal": journal_name,
                "publication_year": pub_year,
                "authors": authors_list,
                "openalex_id": oa_meta.get("openalex_id", ""),
                "abstract_snippet": abstract_snippet[:500] if abstract_snippet else "",
                "system_tetrahedral_flag": system_tet_flag,
                "tetrahedral_former_elements": tet_elements_in_system,
                "crystalline_conversion_note": conv_note,
                "tg_K": gfa_metrics["tg_K"],
                "tx_K": gfa_metrics["tx_K"],
                "delta_tx_K": gfa_metrics["delta_tx_K"],
                "estimated_log10_rc_K_per_s": gfa_metrics["estimated_log10_rc_K_per_s"],
                "rc_is_direct_measurement": gfa_metrics["rc_is_direct_measurement"],
                "rc_provenance": gfa_metrics["rc_provenance"],
                "critical_casting_diameter_mm": gfa_metrics["critical_casting_diameter_mm"],
                "foundational_theory_doi": rec.get("foundational_theory_doi", ""),
                "foundational_theory_reference": rec.get("foundational_theory_reference", ""),
                "structural_characterization": None,
                "elements": element_entries,
            }
        )

    if len(struct_char_jobs) > 4:
        n_workers = max(1, (os.cpu_count() or 2) // 2)
        indexed_jobs = list(enumerate(struct_char_jobs))
        indexed_jobs.sort(
            key=lambda item: (
                -len(item[1]["atomic_fractions"]),
                0 if item[1]["material_class"] == "Metallic Glass" else 1,
                item[1]["formula"],
            )
        )
        struct_char_results = [None] * len(struct_char_jobs)
        with ProcessPoolExecutor(max_workers=n_workers, initializer=_step2_worker_init) as pool:
            ordered_results = pool.map(
                _compute_struct_char_worker,
                [job for _, job in indexed_jobs],
                chunksize=1,
            )
            for (orig_idx, _), res in zip(indexed_jobs, ordered_results):
                struct_char_results[orig_idx] = res
    else:
        struct_char_results = [
            compute_system_structural_characterization(**job) for job in struct_char_jobs
        ]

    for entry, struct_char in zip(normalized_systems, struct_char_results):
        entry["structural_characterization"] = struct_char

    regime_counts: Dict[str, int] = {
        "bulk_melt_quenched": sum(1 for s in normalized_systems if s["synthesis_regime"] == "bulk_melt_quenched"),
        "rapid_quenched_ribbon": sum(1 for s in normalized_systems if s["synthesis_regime"] == "rapid_quenched_ribbon"),
        "vapor_thin_film": sum(1 for s in normalized_systems if s["synthesis_regime"] == "vapor_thin_film"),
        "chemical_solid_state": sum(1 for s in normalized_systems if s["synthesis_regime"] == "chemical_solid_state"),
    }

    material_class_counts: Dict[str, int] = {
        cls_name: sum(1 for s in normalized_systems if s["material_class"] == cls_name)
        for cls_name in ("Oxide", "Chalcogenide", "Metallic Glass", "Covalent Network", "Halide")
    }

    output_payload = {
        "metadata": {
            "step": "Step 2: Data Parsing and Normalization",
            "total_input_records": len(raw_records),
            "filtered_organic_records_count": len(filtered_organics),
            "filtered_organic_records": filtered_organics,
            "total_normalized_inorganic_systems": len(normalized_systems),
            "systems_with_tetrahedral_coordination": sum(
                1 for s in normalized_systems if s["system_tetrahedral_flag"] == 1
            ),
            "synthesis_regime_counts": regime_counts,
            "material_class_counts": material_class_counts,
            "unique_elements_count": len(
                {
                    el["element_symbol"]
                    for s in normalized_systems
                    for el in s["elements"]
                }
            ),
        },
        "systems": normalized_systems,
    }

    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(json.dumps(output_payload, indent=2), encoding="utf-8")
    return output_payload


if __name__ == "__main__":
    root = Path(__file__).resolve().parent.parent
    in_file = root / "data" / "raw_amorphous_records.json"
    out_file = root / "amorphous_systems.json"
    res = run_step2_normalization(in_file, out_file)
    print(
        f"[Step 2] Normalized {res['metadata']['total_normalized_inorganic_systems']} "
        f"inorganic amorphous systems (filtered {res['metadata']['filtered_organic_records_count']} "
        f"purely organic glasses) -> {out_file}"
    )
