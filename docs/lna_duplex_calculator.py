"""Python thermodynamic models used by the LNA duplex calculator.

The calculator keeps two models separate:

* The SBT model predicts a perfectly paired DNA/LNA or LNA/LNA duplex.
* The mismatch model reproduces deltaTmFinder's perfect-versus-mismatch
  calculation and reports its own results independently.

Workflow:
1. Normalize and tokenize the input strands.
2. Calculate the perfect duplex with the standard SBT model and, for LNA:LNA,
   add the extended hyperstabilization term.
3. Independently calculate perfect and mismatched duplexes with the modified
   Santa Lucia nearest-neighbor model.
4. Return separate result groups so values from the two models are not mixed.
"""

from __future__ import annotations

import json
import math
import re
from typing import Any


# Shared constants used in concentration, salt, and temperature calculations.
GAS_CONSTANT = 1.98720425864083
REFERENCE_TEMPERATURE_K = 326.15
HEAT_CAPACITY_PER_BASE = 42.0
MG_DNTP_BINDING_CONSTANT = 3.0e4
COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}

# Empirical IDT estimate from three reported three-LNA LNA:DNA probes at these conditions.
# The observed IDT-minus-SBT offsets were 1.76, 1.99, and 2.04 °C.
IDT_ESTIMATE_OFFSET_C = 2.0
IDT_ESTIMATE_CONDITIONS = (0.20, 50.0, 3.0, 0.8)


# Standard SantaLucia DNA stacks: ΔH is kcal/mol and ΔS is cal/(mol·K).
# The mismatch model uses these entries after checking its specialized LNA tables.
DNA_NN = {
    "AA/TT": (-7.9, -22.2),
    "AT/TA": (-7.2, -20.4),
    "TA/AT": (-7.2, -21.3),
    "TT/AA": (-7.9, -22.2),
    "CA/GT": (-8.5, -22.7),
    "GT/CA": (-8.4, -22.4),
    "CT/GA": (-7.8, -21.0),
    "GA/CT": (-8.2, -22.2),
    "CG/GC": (-10.6, -27.2),
    "GC/CG": (-9.8, -24.4),
    "GG/CC": (-8.0, -19.9),
    "CC/GG": (-8.0, -19.9),
    "AC/TG": (-8.4, -22.4),
    "TG/AC": (-8.4, -22.4),
    "AG/TC": (-7.8, -21.0),
    "TC/AG": (-7.8, -21.0),
}


# Complete standard-SBT stack values when adjacent bases are both LNA.
# Values replace the corresponding DNA stack before extended LNA:LNA effects.
LNA_CONSECUTIVE = {
    "+A+A/TT": (-9.991, -27.175),
    "+A+C/TG": (-11.389, -28.963),
    "+A+G/TC": (-12.793, -31.607),
    "+A+T/TA": (-14.703, -40.750),
    "+C+A/GT": (-14.177, -35.498),
    "+C+C/GG": (-15.399, -36.375),
    "+C+G/GC": (-14.558, -35.239),
    "+C+T/GA": (-15.737, -41.218),
    "+G+A/CT": (-13.959, -35.097),
    "+G+C/CG": (-16.109, -40.738),
    "+G+G/CC": (-13.022, -29.673),
    "+G+T/CA": (-17.361, -45.858),
    "+T+A/AT": (-10.318, -26.108),
    "+T+C/AG": (-9.166, -21.535),
    "+T+G/AC": (-10.046, -22.591),
    "+T+T/AA": (-10.419, -27.683),
}


# Complete standard-SBT stack values when only one base in the stack is LNA.
LNA_ISOLATED = {
    "+AA/TT": (-7.193, -19.723),
    "+AC/TG": (-7.269, -18.336),
    "+AG/TC": (-7.536, -18.387),
    "+AT/TA": (-4.918, -12.943),
    "+CA/GT": (-7.451, -18.380),
    "+CC/GG": (-5.904, -11.904),
    "+CG/GC": (-9.815, -23.491),
    "+CT/GA": (-7.092, -16.825),
    "+GA/CT": (-5.038, -11.656),
    "+GC/CG": (-10.160, -24.651),
    "+GG/CC": (-10.844, -26.580),
    "+GT/CA": (-8.612, -22.327),
    "+TA/AT": (-7.246, -19.738),
    "+TC/AG": (-6.307, -15.515),
    "+TG/AC": (-10.040, -25.744),
    "+TT/AA": (-6.372, -16.902),
    "A+A/TT": (-6.908, -18.135),
    "A+C/TG": (-5.510, -11.824),
    "A+G/TC": (-9.000, -22.826),
    "A+T/TA": (-5.384, -13.537),
    "C+A/GT": (-7.142, -18.333),
    "C+C/GG": (-5.937, -12.335),
    "C+G/GC": (-10.876, -27.918),
    "C+T/GA": (-9.471, -25.070),
    "G+A/CT": (-7.756, -19.302),
    "G+C/CG": (-10.725, -25.511),
    "G+G/CC": (-8.943, -20.833),
    "G+T/CA": (-9.035, -22.742),
    "T+A/AT": (-5.609, -16.019),
    "T+C/AG": (-7.591, -19.031),
    "T+G/AC": (-6.335, -15.537),
    "T+T/AA": (-5.574, -14.149),
}


# Specialized LNA mismatch stack values from the existing deltaTmFinder model.
LNA_MISMATCH = {
    "+A+A/AT": (-3.826, -13.109),
    "+A+C/AG": (-2.367, -7.322),
    "+G+A/TT": (-5.551, -15.398),
    "+G+C/TG": (-14.943, -40.148),
    "+T+A/AA": (2.074, 3.446),
    "+A+T/AA": (-5.049, -17.514),
}


# Extended SBT terms indexed by the relative positions of two LNA bases.
# These terms are applied only when both strands contain LNA modifications.
HYPERSTABILIZATION = {
    -4: 0.10,
    -3: 0.35,
    -2: 0.64,
    -1: 0.54,
    0: 0.22,
    1: -0.06,
    2: -0.23,
    3: -0.12,
}


# Terminal initiation values used only by the modified Santa Lucia model.
INITIATION = {
    "A": (2.3, 4.1),
    "T": (2.3, 4.1),
    "C": (0.1, -2.8),
    "G": (0.1, -2.8),
}


# Convert pasted sequence text into single-base tokens before either model runs.
# Keeping +LNA as one token is essential for stack lookups and strand lengths.
def parse_sequence(raw: str, minimum_bases: int = 2) -> list[str]:
    """Split a sequence into DNA bases and +LNA tokens after normalizing it."""
    # Accept spaces and common strand labels so users can paste formatted DNA.
    text = re.sub(r"[\s5'3′-]", "", raw).upper()
    tokens: list[str] = []
    index = 0

    while index < len(text):
        symbol = text[index]
        if symbol == "+":
            if index + 1 >= len(text) or text[index + 1] not in COMPLEMENT:
                raise ValueError("Every + must be immediately followed by A, C, G, or T.")
            tokens.append("+" + text[index + 1])
            index += 2
        else:
            if symbol not in COMPLEMENT:
                raise ValueError(f"Invalid sequence character: {symbol}")
            tokens.append(symbol)
            index += 1

    if len(tokens) < minimum_bases:
        raise ValueError(f"Enter at least {minimum_bases} bases.")
    return tokens


# Remove the LNA marker when a thermodynamic table needs only the base identity.
def _plain_base(token: str) -> str:
    """Return the DNA letter without its optional LNA marker."""
    return token.removeprefix("+")


# Use one shared check everywhere to decide if a token represents an LNA base.
def _is_lna(token: str) -> bool:
    """Tell whether a token is an LNA-modified nucleotide."""
    return token.startswith("+")


# Complement one token and optionally copy its LNA mark to the new strand.
def _complement_token(token: str, preserve_lna: bool) -> str:
    """Complement one base, optionally retaining its LNA modification."""
    base = _plain_base(token)
    prefix = "+" if preserve_lna and _is_lna(token) else ""
    return prefix + COMPLEMENT[base]


# Build a 5'-to-3' partner strand by reversing and complementing each token.
def reverse_complement(tokens: list[str], preserve_lna: bool = True) -> list[str]:
    """Return the 5' to 3' complement of tokens in reverse order."""
    return [
        _complement_token(token, preserve_lna)
        for token in reversed(tokens)
    ]


# Format adjacent bases in the orientation used by the thermodynamic tables.
def _pair_key(top_pair: list[str], bottom_pair: list[str]) -> str:
    """Format a two-base stack as the table key used by the model."""
    return f"{''.join(top_pair)}/{''.join(bottom_pair)}"


# Look up the unmodified DNA baseline; unknown DNA stacks should not be hidden.
def _dna_stack(top_pair: list[str], bottom_pair: list[str]) -> tuple[float, float]:
    """Look up one unmodified DNA stack and fail on an unknown DNA stack."""
    key = _pair_key(
        [_plain_base(token) for token in top_pair],
        [_plain_base(token) for token in bottom_pair],
    )
    try:
        return DNA_NN[key]
    except KeyError as error:
        raise ValueError(f"Unsupported DNA nearest-neighbor stack: {key}") from error


# The published LNA stack tables are oriented with the modified strand on top.
def _modified_top_stack(
    top_pair: list[str], bottom_pair: list[str]
) -> tuple[float, float]:
    """Find an LNA table entry with the modified strand on top."""
    key = _pair_key(
        top_pair,
        [_plain_base(token) for token in bottom_pair],
    )
    if key in LNA_CONSECUTIVE:
        return LNA_CONSECUTIVE[key]
    if key in LNA_ISOLATED:
        return LNA_ISOLATED[key]
    raise ValueError(f"The SBT LNA table does not contain stack {key}.")


# Convert one strand's complete LNA stack into a DNA-relative increment.
# This lets the SBT calculation start with DNA thermodynamics and add only changes.
def _single_strand_lna_delta(
    top_pair: list[str], bottom_pair: list[str], strand: str
) -> tuple[float, float]:
    """Convert one strand's LNA substitution into a DNA-relative increment."""
    if strand == "top":
        modified = _modified_top_stack(top_pair, bottom_pair)
    else:
        # Reverse-complement the stack so a bottom-strand LNA uses the same
        # orientation as entries in the published top-strand tables.
        oriented_top = [
            _complement_token(token, preserve_lna=True)
            for token in reversed(bottom_pair)
        ]
        oriented_bottom = [
            _complement_token(token, preserve_lna=True)
            for token in reversed(top_pair)
        ]
        modified = _modified_top_stack(oriented_top, oriented_bottom)

    dna = _dna_stack(top_pair, bottom_pair)
    return modified[0] - dna[0], modified[1] - dna[1]


# Add substitutions from whichever strands have LNA bases in this two-base stack.
def _stack_lna_delta(
    top_pair: list[str], bottom_pair: list[str]
) -> tuple[float, float]:
    """Add the LNA substitution increments for both strands of a stack."""
    total_dh = 0.0
    total_ds = 0.0

    if any(_is_lna(token) for token in top_pair):
        delta_h, delta_s = _single_strand_lna_delta(top_pair, bottom_pair, "top")
        total_dh += delta_h
        total_ds += delta_s

    if any(_is_lna(token) for token in bottom_pair):
        delta_h, delta_s = _single_strand_lna_delta(top_pair, bottom_pair, "bottom")
        total_dh += delta_h
        total_ds += delta_s

    return total_dh, total_ds


# Sum stack, terminal, symmetry, and heat-capacity terms at one trial temperature.
def _thermodynamics_at_temperature(
    top: list[str], bottom: list[str], temperature_k: float
) -> dict[str, float | bool]:
    """Sum DNA and LNA stack contributions at a trial temperature."""
    dna_dh = 0.2
    dna_ds = -5.7
    lna_dh = 0.0
    lna_ds = 0.0

    # First sum the ordinary DNA baseline and each strand's LNA-specific delta.
    for index in range(len(top) - 1):
        top_pair = top[index:index + 2]
        bottom_pair = bottom[index:index + 2]

        stack_dh, stack_ds = _dna_stack(top_pair, bottom_pair)
        dna_dh += stack_dh
        dna_ds += stack_ds

        lna_stack_dh, lna_stack_ds = _stack_lna_delta(top_pair, bottom_pair)
        lna_dh += lna_stack_dh
        lna_ds += lna_stack_ds

    # Published terminal initiation adjustments remain DNA-like for this model.
    for terminal in (top[0], top[-1]):
        if _plain_base(terminal) in {"A", "T"}:
            dna_dh += 2.2
            dna_ds += 6.9

    # Self-complementarity changes entropy; compare base identities, not LNA marks.
    if [_plain_base(token) for token in top] == [
        _plain_base(token) for token in reverse_complement(top)
    ]:
        dna_ds -= 1.4

    # Adjust enthalpy and entropy from the model's reference temperature to T.
    heat_capacity = HEAT_CAPACITY_PER_BASE * len(top)
    return {
        "dh": (
            dna_dh
            + lna_dh
            + heat_capacity * (temperature_k - REFERENCE_TEMPERATURE_K) / 1000
        ),
        "ds": (
            dna_ds
            + lna_ds
            + heat_capacity * math.log(temperature_k / REFERENCE_TEMPERATURE_K)
        ),
        "lna_dh": lna_dh,
        "lna_ds": lna_ds,
    }


# The extended model adds pairwise effects between LNA bases on opposite strands.
def _hyperstabilization(top: list[str], bottom: list[str]) -> float:
    """Sum LNA:LNA hyperstabilization based on relative base positions."""
    top_positions = [i for i, token in enumerate(top) if _is_lna(token)]
    bottom_positions = [i for i, token in enumerate(bottom) if _is_lna(token)]
    return sum(
        HYPERSTABILIZATION.get(bottom_index - top_index, 0.0)
        for top_index in top_positions
        for bottom_index in bottom_positions
    )


# Iterate the SBT temperature-dependent thermodynamics to solve the melting point.
def _solve_sbt_tm_at_one_m(
    top: list[str], bottom: list[str], oligo_concentration_um: float
) -> tuple[float, float, dict[str, float | bool]]:
    """Iterate the heat-capacity-adjusted SBT equation to find its Tm."""
    # Convert µM to M before applying the duplex concentration term.
    concentration_molar = oligo_concentration_um * 1e-6
    concentration_term = GAS_CONSTANT * math.log(concentration_molar / 4.0)
    hyper = _hyperstabilization(top, bottom)
    temperature_k = 330.0

    # Recalculate heat-capacity-adjusted ΔH and ΔS until Tm converges.
    for _ in range(100):
        thermo = _thermodynamics_at_temperature(top, bottom, temperature_k)
        denominator = float(thermo["ds"]) + concentration_term
        if denominator == 0:
            raise ValueError("Could not solve the SBT thermodynamic equation.")

        next_temperature_k = (float(thermo["dh"]) - hyper) * 1000 / denominator
        if not math.isfinite(next_temperature_k) or next_temperature_k <= 0:
            raise ValueError("Could not solve the SBT thermodynamic equation.")
        if abs(next_temperature_k - temperature_k) < 1e-8:
            temperature_k = next_temperature_k
            break
        temperature_k = next_temperature_k

    return temperature_k, hyper, _thermodynamics_at_temperature(top, bottom, temperature_k)


# Estimate the magnesium left free after binding to the supplied dNTP pool.
def _free_magnesium(magnesium_m: float, dntp_m: float) -> float:
    """Estimate free magnesium after magnesium binds to dNTPs."""
    if magnesium_m <= 0:
        return 0.0

    a = MG_DNTP_BINDING_CONSTANT * (dntp_m - magnesium_m) + 1
    discriminant = a * a + 4 * MG_DNTP_BINDING_CONSTANT * magnesium_m
    return max(0.0, (-a + math.sqrt(discriminant)) / (2 * MG_DNTP_BINDING_CONSTANT))


# Apply the SBT/Owczarzy salt correction using free magnesium and sodium.
def _sbt_salt_correction(
    top: list[str], sodium_mm: float, magnesium_mm: float, dntp_mm: float
) -> float:
    """Apply the SBT model's mixed monovalent/divalent salt correction."""
    monovalent_m = sodium_mm * 1e-3
    free_magnesium_m = _free_magnesium(magnesium_mm * 1e-3, dntp_mm * 1e-3)
    gc_fraction = sum(_plain_base(token) in {"G", "C"} for token in top) / len(top)

    # No divalent correction is possible without at least one positive ion input.
    if monovalent_m <= 0 and free_magnesium_m <= 0:
        raise ValueError("Na+ or Mg2+ concentration must be greater than zero.")
    # Use the monovalent-only expression when magnesium is absent or negligible.
    if free_magnesium_m <= 0 or monovalent_m <= 0:
        if monovalent_m <= 0:
            raise ValueError("A positive Na+ concentration is required when Mg2+ is zero.")
        log_monovalent = math.log(monovalent_m)
        return (
            (4.29 * gc_fraction - 3.95) * 1e-5 * log_monovalent
            + 9.40e-6 * log_monovalent * log_monovalent
        )

    ratio = math.sqrt(free_magnesium_m) / monovalent_m
    if ratio < 0.22:
        log_monovalent = math.log(monovalent_m)
        return (
            (4.29 * gc_fraction - 3.95) * 1e-5 * log_monovalent
            + 9.40e-6 * log_monovalent * log_monovalent
        )

    # Owczarzy coefficients apply once the magnesium-to-sodium ratio is high enough.
    a = 3.92e-5
    b = -9.11e-6
    c = 6.26e-5
    d = 1.42e-5
    e = -4.82e-4
    f = 5.25e-4
    g = 8.31e-5
    log_magnesium = math.log(free_magnesium_m)

    if ratio < 6:
        log_monovalent = math.log(monovalent_m)
        a = 3.92e-5 * (0.843 - 0.352 * math.sqrt(monovalent_m) * log_monovalent)
        d = 1.42e-5 * (
            1.279 - 4.03e-3 * log_monovalent - 8.03e-3 * log_monovalent**2
        )
        g = 8.31e-5 * (
            0.486 - 0.258 * log_monovalent + 5.25e-3 * log_monovalent**3
        )

    return (
        a
        + b * log_magnesium
        + gc_fraction * (c + d * log_magnesium)
        + (e + f * log_magnesium + g * log_magnesium**2)
        / (2 * (len(top) - 1))
    )


# Validate every model's numeric inputs before logs or unit conversions occur.
def _validate_concentrations(
    oligo_concentration: float,
    sodium_mm: float,
    magnesium_mm: float,
    dntp_mm: float,
) -> None:
    """Reject missing, non-finite, or physically invalid input concentrations."""
    values = (oligo_concentration, sodium_mm, magnesium_mm, dntp_mm)
    if not all(math.isfinite(value) for value in values):
        raise ValueError("Enter finite values for all concentrations.")
    if oligo_concentration <= 0:
        raise ValueError("Oligo concentration must be greater than zero.")
    if min(sodium_mm, magnesium_mm, dntp_mm) < 0:
        raise ValueError("Na+, Mg2+, and dNTP concentrations cannot be negative.")


# Run the perfect-match SBT workflow: validate, construct the chosen partner,
# solve the uncorrected Tm, apply the salt correction, then package the result.
def calculate_sbt_tm(
    sequence: str,
    oligo_concentration_um: float,
    sodium_mm: float,
    magnesium_mm: float,
    dntp_mm: float,
    duplex_type: str = "lna-dna",
) -> dict[str, Any]:
    """Calculate the current SBT model's perfect-duplex melting temperature."""
    # Validate units in the same units expected by this public function.
    _validate_concentrations(
        oligo_concentration_um, sodium_mm, magnesium_mm, dntp_mm
    )
    if duplex_type not in {"lna-dna", "lna-lna"}:
        raise ValueError("Choose either an LNA-DNA or LNA-LNA complement.")

    # Tokenize once; all following stack calculations operate on these tokens.
    top = parse_sequence(sequence)

    # The LNA-LNA option modifies the complementary strand too; the LNA-DNA
    # option leaves that strand as ordinary DNA.
    bottom_5_to_3 = reverse_complement(
        top,
        preserve_lna=(duplex_type == "lna-lna"),
    )
    bottom_aligned = list(reversed(bottom_5_to_3))

    # Solve SBT first, then apply this model's independent ionic-strength term.
    one_m_tm_k, hyper, thermo = _solve_sbt_tm_at_one_m(
        top, bottom_aligned, oligo_concentration_um
    )
    salt_correction = _sbt_salt_correction(
        top, sodium_mm, magnesium_mm, dntp_mm
    )
    corrected_tm_k = 1 / (1 / one_m_tm_k + salt_correction)
    tm_c = corrected_tm_k - 273.15
    lna_count = sum(_is_lna(token) for token in top)

    # Do not extrapolate this offset to other LNA counts, duplexes, or buffers.
    concentration_matches, sodium_matches, magnesium_matches, dntp_matches = (
        math.isclose(value, target, rel_tol=0.0, abs_tol=1e-9)
        for value, target in zip(
            (
                oligo_concentration_um,
                sodium_mm,
                magnesium_mm,
                dntp_mm,
            ),
            IDT_ESTIMATE_CONDITIONS,
        )
    )
    idt_estimate_is_calibrated = (
        duplex_type == "lna-dna"
        and lna_count == 3
        and concentration_matches
        and sodium_matches
        and magnesium_matches
        and dntp_matches
    )

    # Return model identity and inputs alongside the result for clear UI labels.
    gc_percent = (
        100
        * sum(_plain_base(token) in {"G", "C"} for token in top)
        / len(top)
    )
    return {
        "sequence": "".join(top),
        "complement": "".join(bottom_5_to_3),
        "tm_c": tm_c,
        "estimated_idt_tm_c": (
            tm_c + IDT_ESTIMATE_OFFSET_C
            if idt_estimate_is_calibrated
            else None
        ),
        "one_m_tm_c": one_m_tm_k - 273.15,
        "length": len(top),
        "gc_percent": gc_percent,
        "lna_count": lna_count,
        "duplex_type": duplex_type,
        "oligo_concentration_um": oligo_concentration_um,
        "sodium_mm": sodium_mm,
        "magnesium_mm": magnesium_mm,
        "dntp_mm": dntp_mm,
        "free_magnesium_mm": _free_magnesium(
            magnesium_mm * 1e-3, dntp_mm * 1e-3
        ) * 1e3,
        "hyperstabilization_kcal": hyper,
        "thermo": thermo,
    }


# Calculate one perfect or mismatched strand pair; this function never calls SBT.
def _mismatch_model_tm(
    sequence: str,
    complement: str,
    concentration_nm: float,
    sodium_mm: float,
    magnesium_mm: float,
    dntp_mm: float,
) -> dict[str, Any]:
    """Calculate one strand pair using deltaTmFinder's mismatch model."""
    _validate_concentrations(concentration_nm, sodium_mm, magnesium_mm, dntp_mm)
    top = parse_sequence(sequence)
    complementary = parse_sequence(complement, minimum_bases=1)
    bottom = list(reversed(complementary))

    # Add terminal initiation terms before summing the paired nearest-neighbor stacks.
    enthalpy = 0.0
    entropy = 0.0
    for terminal in (top[0], top[-1]):
        terminal_h, terminal_s = INITIATION[_plain_base(terminal)]
        enthalpy += terminal_h
        entropy += terminal_s

    # Pair only overlapping positions; report unsupported stacks instead of hiding them.
    fallback_stacks: list[str] = []
    paired_length = min(len(top), len(bottom))
    for index in range(paired_length - 1):
        top_pair = top[index:index + 2]
        bottom_pair = bottom[index:index + 2]
        key = _pair_key(top_pair, bottom_pair)

        # Keep the original table precedence: mismatch, consecutive LNA,
        # isolated LNA, then ordinary DNA.
        stack = (
            LNA_MISMATCH.get(key)
            or LNA_CONSECUTIVE.get(key)
            or LNA_ISOLATED.get(key)
            or DNA_NN.get(key)
        )
        if stack is None:
            # The legacy model used a neutral contribution for absent stacks.
            # Record it so the UI can disclose every such approximation.
            stack = (0.0, 0.0)
            fallback_stacks.append(key)

        enthalpy += stack[0]
        entropy += stack[1]

    # Apply the model's self-complementary entropy correction when appropriate.
    if "".join(top) == "".join(complementary):
        entropy -= 1.4

    # Convert nM to M for the equilibrium concentration term in the Tm equation.
    concentration_molar = concentration_nm * 1e-9
    denominator = entropy + GAS_CONSTANT * math.log(concentration_molar / 4.0)
    if denominator == 0:
        raise ValueError("Could not solve the mismatch thermodynamic equation.")
    tm_c = enthalpy * 1000 / denominator - 273.15

    # Preserve deltaTmFinder's empirical sodium, GC-content, Mg, and dNTP terms.
    sodium_ratio = max(1e-6, sodium_mm / 50.0)
    tm_c += 16.6 * math.log10(sodium_ratio)
    gc_percent = (
        100 * sum(_plain_base(token) in {"G", "C"} for token in top) / len(top)
    )
    tm_c -= 0.1 * gc_percent
    if magnesium_mm > 0:
        tm_c += 0.25 * math.log10(magnesium_mm)
    if dntp_mm > 0:
        tm_c -= 0.75 * math.log10(dntp_mm)

    if not math.isfinite(tm_c):
        raise ValueError("Could not calculate a finite mismatch-model Tm.")

    return {
        "tm_c": tm_c,
        "enthalpy": enthalpy,
        "entropy": entropy,
        "fallback_stacks": fallback_stacks,
    }


# Produce a perfect-vs-mismatch comparison using only the Santa Lucia-based model.
def analyze_mismatch(
    sequence: str,
    perfect_complement: str,
    mismatch_complement: str,
    concentration_nm: float,
    sodium_mm: float,
    magnesium_mm: float,
    dntp_mm: float,
) -> dict[str, Any]:
    """Compare perfect and mismatched duplexes with the deltaTmFinder model."""
    # Normalize all strand inputs once so display text and thermodynamic inputs agree.
    top = parse_sequence(sequence)
    normalized_sequence = "".join(top)

    # Like deltaTmFinder, an empty perfect-complement field means "generate it".
    if not perfect_complement.strip():
        perfect_tokens = reverse_complement(top, preserve_lna=False)
        normalized_perfect = "".join(perfect_tokens)
    else:
        normalized_perfect = "".join(
            parse_sequence(perfect_complement, minimum_bases=1)
        )

    if not mismatch_complement.strip():
        raise ValueError("Enter a mismatch complement sequence.")
    normalized_mismatch = "".join(
        parse_sequence(mismatch_complement, minimum_bases=1)
    )

    # Evaluate both duplexes under identical mismatch-model buffer conditions.
    perfect = _mismatch_model_tm(
        normalized_sequence,
        normalized_perfect,
        concentration_nm,
        sodium_mm,
        magnesium_mm,
        dntp_mm,
    )
    mismatch = _mismatch_model_tm(
        normalized_sequence,
        normalized_mismatch,
        concentration_nm,
        sodium_mm,
        magnesium_mm,
        dntp_mm,
    )

    # Length differences are allowed for compatibility but must be visible to users.
    warnings: list[str] = []
    if len(parse_sequence(normalized_perfect, minimum_bases=1)) != len(top):
        warnings.append(
            "Perfect complement length differs from the oligonucleotide length."
        )
    if len(parse_sequence(normalized_mismatch, minimum_bases=1)) != len(top):
        warnings.append(
            "Mismatch complement length differs from the oligonucleotide length."
        )

    # Deduplicate fallback warnings while preserving the original stack order.
    fallback_stacks = list(dict.fromkeys(
        perfect["fallback_stacks"] + mismatch["fallback_stacks"]
    ))
    # Keep mismatch inputs attached to this result; its concentration is nM,
    # unlike the independent SBT result's µM concentration.
    return {
        "sequence": normalized_sequence,
        "perfect_complement": normalized_perfect,
        "mismatch_complement": normalized_mismatch,
        "tm_perfect_c": perfect["tm_c"],
        "tm_mismatch_c": mismatch["tm_c"],
        "delta_tm_c": perfect["tm_c"] - mismatch["tm_c"],
        "dh_perfect": perfect["enthalpy"],
        "ds_perfect": perfect["entropy"],
        "dh_mismatch": mismatch["enthalpy"],
        "ds_mismatch": mismatch["entropy"],
        "concentration_nm": concentration_nm,
        "sodium_mm": sodium_mm,
        "magnesium_mm": magnesium_mm,
        "dntp_mm": dntp_mm,
        "warnings": warnings,
        "fallback_stacks": fallback_stacks,
    }


# Dispatch one browser request to Python and return either model results or
# explicit validation errors. The duplex page intentionally runs both models
# independently so their result groups can never overwrite one another.
def calculate_browser_request(request_json: str) -> str:
    """Run one browser-requested model and return a JSON-serializable response."""
    request = json.loads(request_json)
    model = request.get("model")

    # Keep request parsing and calculation errors in a JSON shape the bridge handles.
    try:
        if model == "mismatch":
            result = analyze_mismatch(
                request["sequence"],
                request.get("perfect_complement", ""),
                request["mismatch_complement"],
                float(request["concentration_nm"]),
                float(request["sodium_mm"]),
                float(request["magnesium_mm"]),
                float(request["dntp_mm"]),
            )
            response = {"mismatch": result}
        elif model == "duplex":
            response = {}
            # SBT and mismatch are separate estimators; an error in one must not
            # discard a successful result from the other.
            try:
                response["sbt"] = calculate_sbt_tm(
                    request["sequence"],
                    float(request["sbt_concentration_um"]),
                    float(request["sodium_mm"]),
                    float(request["magnesium_mm"]),
                    float(request["dntp_mm"]),
                    request["duplex_type"],
                )
            except ValueError as error:
                response["sbt_error"] = str(error)

            try:
                response["mismatch"] = analyze_mismatch(
                    request["sequence"],
                    request.get("perfect_complement", ""),
                    request["mismatch_complement"],
                    float(request["concentration_nm"]),
                    float(request["sodium_mm"]),
                    float(request["magnesium_mm"]),
                    float(request["dntp_mm"]),
                )
            except ValueError as error:
                response["mismatch_error"] = str(error)
        else:
            raise ValueError("Unknown calculator model.")
    except ValueError as error:
        return json.dumps({"error": str(error)})

    return json.dumps(response)
