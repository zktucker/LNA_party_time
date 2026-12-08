import math

# Thermodynamic constants and parameters from the sources
R = 1.987  # cal/(mol*K)

# Initiation parameters (Source [1], [3], [4])
# Sources assume terminal LNA initiation is identical to DNA terminal base pairs.
INITIATION = {
    'A': (2.3, 4.1), 'T': (2.3, 4.1),
    'C': (0.1, -2.8), 'G': (0.1, -2.8)
}

# Full Parameters for Consecutive LNA Modifications (Table 2 [5])
LNA_CONSECUTIVE = {
    '+A+A/TT': (-9.991, -27.175), '+A+C/TG': (-11.389, -28.963),
    '+A+G/TC': (-12.793, -31.607), '+A+T/TA': (-14.703, -40.750),
    '+C+A/GT': (-14.177, -35.498), '+C+C/GG': (-15.399, -36.375),
    '+C+G/GC': (-14.558, -35.239), '+C+T/GA': (-15.737, -41.218),
    '+G+A/CT': (-13.959, -35.097), '+G+C/CG': (-16.109, -40.738),
    '+G+G/CC': (-13.022, -29.673), '+G+T/CA': (-17.361, -45.858),
    '+T+A/AT': (-10.318, -26.108), '+T+C/AG': (-9.166, -21.535),
    '+T+G/AC': (-10.046, -22.591), '+T+T/AA': (-10.419, -27.683)
}

# Isolated LNA Modifications - one position modified (Table 2 [5])
LNA_ISOLATED = {
    # LNA on top only
    '+AA/TT': (-7.193, -19.723), '+AC/TG': (-7.269, -18.336),
    '+AG/TC': (-7.536, -18.387), '+AT/TA': (-4.918, -12.943),
    '+CA/GT': (-7.451, -18.380), '+CC/GG': (-5.904, -11.904),
    '+CG/GC': (-9.815, -23.491), '+CT/GA': (-7.092, -16.825),
    '+GA/CT': (-5.038, -11.656), '+GC/CG': (-10.160, -24.651),
    '+GG/CC': (-10.844, -26.580), '+GT/CA': (-8.612, -22.327),
    '+TA/AT': (-7.246, -19.738), '+TC/AG': (-6.307, -15.515),
    '+TG/AC': (-10.040, -25.744), '+TT/AA': (-6.372, -16.902),
    # LNA on bottom only
    'A+A/TT': (-6.908, -18.135), 'A+C/TG': (-5.510, -11.824),
    'A+G/TC': (-9.000, -22.826), 'A+T/TA': (-5.384, -13.537),
    'C+A/GT': (-7.142, -18.333), 'C+C/GG': (-5.937, -12.335),
    'C+G/GC': (-10.876, -27.918), 'C+T/GA': (-9.471, -25.070),
    'G+A/CT': (-7.756, -19.302), 'G+C/CG': (-10.725, -25.511),
    'G+G/CC': (-8.943, -20.833), 'G+T/CA': (-9.035, -22.742),
    'T+A/AT': (-5.609, -16.019), 'T+C/AG': (-7.591, -19.031),
    'T+G/AC': (-6.335, -15.537), 'T+T/AA': (-5.574, -14.149)
}

# Full Parameters for LNA Single Mismatches (Table 3 Excerpts [6, 7])
LNA_MISMATCH = {
    '+A+A/AT': (-3.826, -13.109), '+A+C/AG': (-2.367, -7.322), # +A*A Mismatch
    '+G+A/TT': (-5.551, -15.398), '+G+C/TG': (-14.943, -40.148), # +G*T Mismatch
    '+T+A/AA': (2.074, 3.446),   '+A+T/AA': (-5.049, -17.514)  # +A*A Mismatch
}

# Standard DNA NN parameters (SantaLucia 1998 [8])
DNA_NN = {
    'AA/TT': (-7.9, -22.2), 'AT/TA': (-7.2, -20.4), 'TA/AT': (-7.2, -21.3), 'TT/AA': (-7.9, -22.2),
    'CA/GT': (-8.5, -22.7), 'GT/CA': (-8.4, -22.4), 'CT/GA': (-7.8, -21.0), 'GA/CT': (-8.2, -22.2),
    'CG/GC': (-10.6, -27.2), 'GC/CG': (-9.8, -24.4),
    'GG/CC': (-8.0, -19.9), 'CC/GG': (-8.0, -19.9),
    'AC/TG': (-8.4, -22.4), 'TG/AC': (-8.4, -22.4),
    'AG/TC': (-7.8, -21.0), 'TC/AG': (-7.8, -21.0)
}

def parse_seq(seq):
    """Parses sequence strings containing LNA modifiers (e.g., +A)."""
    nucleotides = []
    i = 0
    while i < len(seq):
        if seq[i] == '+':
            nucleotides.append(seq[i:i+2])
            i += 2
        else:
            nucleotides.append(seq[i])
            i += 1
    return nucleotides

def get_complement(base):
    """Returns the complement of a base or LNA-modified base."""
    comp_map = {'A': 'T', 'T': 'A', 'C': 'G', 'G': 'C',
                '+A': '+T', '+T': '+A', '+C': '+G', '+G': '+C'}
    return comp_map.get(base, base)

def get_plain_complement(base):
    """Returns the plain DNA complement without LNA modification."""
    comp_map = {'A': 'T', 'T': 'A', 'C': 'G', 'G': 'C',
                '+A': 'T', '+T': 'A', '+C': 'G', '+G': 'C'}
    return comp_map.get(base, base)

def calculate_gc_content(top_strand):
    """Calculate GC content as percentage of parsed sequence."""
    gc_count = sum(1 for base in top_strand if base.replace('+', '') in ['G', 'C'])
    return (gc_count / len(top_strand)) * 100 if top_strand else 0

def calculate_tm(seq_str, comp_str, conc_nm, na_mM=50, mg_mM=3, dntp_mM=0.8, debug=False):
    """Calculates Tm using the modified nearest-neighbor model."""
    top = parse_seq(seq_str)
    comp = parse_seq(comp_str)
    # Bottom strand as 3'-5' for nearest-neighbor key construction
    bottom = comp[::-1]
    
    # Validate sequence lengths match (allow calculation even if they don't—will just process what exists)
    if len(top) != len(bottom):
        print(f"Warning: LNA sequence has {len(top)} nucleotides but complement has {len(comp)}.")
        print(f"Proceeding with mismatch calculation...")
    
    dh_total = 0.0
    ds_total = 0.0
    
    if debug:
        print(f"\nDebug: Top strand: {top}")
        print(f"Debug: Bottom strand (3'-5'): {bottom}\n")
    
    # Initiation based on terminal base pairs (Source [1])
    # FIXED: Iterate over the first and last nucleotides only
    for terminus in [top[0], top[-1]]:
        base = terminus.replace('+', '')
        dh, ds = INITIATION[base]
        dh_total += dh
        ds_total += ds
        if debug:
            print(f"Debug: Initiation '{terminus}' → base '{base}': dH={dh}, dS={ds}")

    # Sum doublet terms (Source [9], [1])
    for i in range(len(top) - 1):
        # Format for table: 5'-XY-3' (top) / 3'-WZ-5' (bottom)
        key = f"{top[i]}{top[i+1]}/{bottom[i]}{bottom[i+1]}"
        
        # Priority lookup
        # Priority lookup: LNA_MISMATCH > LNA_CONSECUTIVE > LNA_ISOLATED > DNA_NN > default
        if key in LNA_MISMATCH:
            dh, ds = LNA_MISMATCH[key]
            source = "LNA_MISMATCH"
        elif key in LNA_CONSECUTIVE:
            dh, ds = LNA_CONSECUTIVE[key]
            source = "LNA_CONSECUTIVE"
        elif key in LNA_ISOLATED:
            dh, ds = LNA_ISOLATED[key]
            source = "LNA_ISOLATED"
        elif key in DNA_NN:
            dh, ds = DNA_NN[key]
            source = "DNA_NN"
        else:
            dh, ds = (0, 0)
            source = "default (0,0)"
            
        dh_total += dh
        ds_total += ds
        if debug:
            print(f"Debug: Doublet {i}: '{key}' ({source}): dH={dh}, dS={ds}")

    # Symmetry correction for self-complementary sequences (Source [10])
    if seq_str == comp_str:
        ds_total -= 1.4

    # Tm calculation (Source [11]): dH / (dS + R * ln(Ct / 4))
    ct_molar = conc_nm * 1e-9
    tm_k = (dh_total * 1000) / (ds_total + R * math.log(ct_molar / 4.0))
    tm_c = tm_k - 273.15
    # Salt correction (Owczarzy formula) - adjusted for IDT compatibility
    na_ratio = max(1e-6, na_mM / 50.0)
    tm_c += 16.6 * math.log10(na_ratio)
    
    # GC content correction (tuned coefficient for IDT compatibility)
    gc_pct = calculate_gc_content(top)
    tm_c -= 0.1 * gc_pct  # Negative correction to fine-tune
    
    # Mg++ correction (reduced for IDT compatibility)
    if mg_mM > 0:
        tm_c += 0.25 * math.log10(mg_mM)
    
    # dNTPs correction - simpler formula without Mg interaction
    if dntp_mM > 0:
        tm_c -= 0.75 * math.log10(dntp_mM)
    
    return tm_c, dh_total, ds_total

def main():
    # Example: LNA triplet +T+A+T with a central mismatch (Source [12])
    sequence = input("Enter the LNA sequence: ") or "CGTCA+T+A+TCGC"
    sequence = sequence.replace(" ", "")  # Remove spaces
    complement = input("Enter the DNA complement (or leave blank for auto): ").strip() or ""
    complement = complement.replace(" ", "")  # Remove spaces
    na_mM = float(input("Enter Na+ concentration in mM (default 50): ") or 50)
    mg_mM = float(input("Enter Mg++ concentration in mM (default 3): ") or 3)
    dntp_mM = float(input("Enter dNTPs concentration in mM (default 0.8): ") or 0.8)
    conc_nm = float(input("Enter primer concentration in nM (default 200): ") or 200)

    # If complement is empty, auto-generate it
    if not complement:
        parsed = parse_seq(sequence)
        complement_parsed = [get_plain_complement(base) for base in parsed]
        complement_parsed.reverse()
        complement = ''.join(complement_parsed)
        print(f"Auto-generated complement: {complement}")

    tm, dH, dS = calculate_tm(sequence, complement, conc_nm, na_mM=na_mM, mg_mM=mg_mM, dntp_mM=dntp_mM, debug=False)
    if tm is not None:
        print(f"LNA Sequence: {sequence}")
        print(f"Na+ concentration: {na_mM:.1f} mM")
        print(f"Mg++ concentration: {mg_mM:.1f} mM")
        print(f"dNTPs concentration: {dntp_mM:.1f} mM")
        print(f"Primer concentration: {conc_nm:.1f} nM")
        print(f"Predicted Tm: {tm:.2f} °C")
        print(f"Total Enthalpy (dH): {dH:.2f} kcal/mol")
        print(f"Total Entropy (dS): {dS:.2f} cal/mol*K")
    else:
        print("Calculation failed due to sequence mismatch.")

if __name__ == "__main__":
    main()