import primer3

sequence = ""

try:
    with open("sequence.fasta", 'r') as file:

        file_content = file.read()
    print("File content successfully read and stored as a single string:")
    sequenceSplit = file_content.splitlines()
    sequenceSplit.pop(0)
    sequence = "".join(sequenceSplit)
    print(sequence)

except FileNotFoundError:
    print(f"Error: The file was not found.")
except Exception as e:
    print(f"An error occurred: {e}")

CONSTANTS = {
    'PRIMER_PICK_LEFT_PRIMER': 1,
    'PRIMER_PICK_RIGHT_PRIMER': 1,
    'PRIMER_PICK_INTERNAL_OLIGO': 1,
    'PRIMER_NUM_RETURN': 1,
    'PRIMER_INTERNAL_NUM_RETURN': 1,

    'PRIMER_GC_CLAMP': 3,
    'PRIMER_MAX_POLY_X': 5,
    'PRIMER_MAX_NS_ACCEPTED': 1,

    'PRIMER_PRODUCT_SIZE_RANGE': [[75, 150]],

    'PRIMER_SALT_MONOVALENT': 50.0,
    'PRIMER_DNA_CONC': 400,

    'PRIMER_INTERNAL_SALT_MONOVALENT': 50,
    'PRIMER_INTERNAL_DNA_CONC': 400,
    'PRIMER_INTERNAL_MAX_NS_ACCEPTED': 0,
}


TUNABLES = {
    # ---- Primer Tm (keep tight; relax last) ----
    'PRIMER_TM_BLOCK': {
        'importance': 7,
        'type': 'tm_block',
        'levels': [
            {'MIN': 58.0, 'OPT': 58.5, 'MAX': 59.5, 'DIFF': 1.0},
            {'MIN': 57.5, 'OPT': 58.5, 'MAX': 60.0, 'DIFF': 1.5},
            {'MIN': 57.0, 'OPT': 58.5, 'MAX': 60.5, 'DIFF': 2.0},
        ],
    },

    # ---- Primer length (moderate importance) ----
    'PRIMER_SIZE_BLOCK': {
        'importance': 3,
        'type': 'size_block',
        'levels': [
            {'MIN': 18, 'OPT': 22, 'MAX': 25},
            {'MIN': 17, 'OPT': 22, 'MAX': 26},
            {'MIN': 16, 'OPT': 22, 'MAX': 28},
        ],
    },

    # ---- Primer GC (mid) ----
    'PRIMER_GC_BLOCK': {
        'importance': 4,
        'type': 'gc_block',
        'levels': [
            {'MIN': 40, 'OPT': 50, 'MAX': 60},
            {'MIN': 35, 'OPT': 50, 'MAX': 65},
            {'MIN': 30, 'OPT': 50, 'MAX': 70},
        ],
    },

    # ---- Primer 3' dimer risks (high importance) ----
    'PRIMER_MAX_SELF_END_TH': {
        'importance': 6,
        'type': 'leq',
        'levels': [15, 25, 35],
        'primer3_key': 'PRIMER_MAX_SELF_END_TH',
    },
    'PRIMER_PAIR_MAX_COMPL_END_TH': {
        'importance': 6,
        'type': 'leq',
        'levels': [10, 20, 30],
        'primer3_key': 'PRIMER_PAIR_MAX_COMPL_END_TH',
    },

    # ---- Primer anywhere complementarity + hairpin (mid-high) ----
    'PRIMER_MAX_SELF_ANY_TH': {
        'importance': 5,
        'type': 'leq',
        'levels': [20, 30, 40],
        'primer3_key': 'PRIMER_MAX_SELF_ANY_TH',
    },
    'PRIMER_PAIR_MAX_COMPL_ANY_TH': {
        'importance': 5,
        'type': 'leq',
        'levels': [20, 30, 40],
        'primer3_key': 'PRIMER_PAIR_MAX_COMPL_ANY_TH',
    },
    'PRIMER_MAX_HAIRPIN_TH': {
        'importance': 5,
        'type': 'leq',
        'levels': [10, 20, 30],
        'primer3_key': 'PRIMER_MAX_HAIRPIN_TH',
    },

    # ---- Probe Tm (keep tight; relax last) ----
    'PRIMER_INTERNAL_TM_BLOCK': {
        'importance': 7,
        'type': 'internal_tm_block',
        'levels': [
            {'MIN': 67.0, 'OPT': 69.0, 'MAX': 72.0},
            {'MIN': 66.0, 'OPT': 69.0, 'MAX': 73.0},
            {'MIN': 65.0, 'OPT': 69.0, 'MAX': 74.0},
        ],
    },

    # ---- Probe 3' structure (very important) ----
    'PRIMER_INTERNAL_MAX_SELF_END_TH': {
        'importance': 6,
        'type': 'leq',
        'levels': [15, 25, 35],
        'primer3_key': 'PRIMER_INTERNAL_MAX_SELF_END_TH',
    },

    # ---- Probe folding anywhere (mid-high) ----
    'PRIMER_INTERNAL_MAX_SELF_ANY_TH': {
        'importance': 5,
        'type': 'leq',
        'levels': [20, 30, 40],
        'primer3_key': 'PRIMER_INTERNAL_MAX_SELF_ANY_TH',
    },
    'PRIMER_INTERNAL_MAX_HAIRPIN_TH': {
        'importance': 5,
        'type': 'leq',
        'levels': [20, 25, 30],
        'primer3_key': 'PRIMER_INTERNAL_MAX_HAIRPIN_TH',
    },

    # ---- Probe size + GC (lower) ----
    'PRIMER_INTERNAL_SIZE_BLOCK': {
        'importance': 2,
        'type': 'internal_size_block',
        'levels': [
            {'MIN': 18, 'OPT': 22, 'MAX': 30},
            {'MIN': 17, 'OPT': 22, 'MAX': 32},
            {'MIN': 16, 'OPT': 22, 'MAX': 35},
        ],
    },
    'PRIMER_INTERNAL_GC_BLOCK': {
        'importance': 4,
        'type': 'internal_gc_block',
        'levels': [
            {'MIN': 45, 'OPT': 50, 'MAX': 55},
            {'MIN': 40, 'OPT': 50, 'MAX': 60},
            {'MIN': 35, 'OPT': 50, 'MAX': 65},
        ],
    },

    # ---- “Nice-to-have” (relax early) ----
    'PRIMER_INTERNAL_MAX_POLY_X': {
        'importance': 1,
        'type': 'leq',
        'levels': [3, 4, 5],
        'primer3_key': 'PRIMER_INTERNAL_MAX_POLY_X',
    },
}


data = primer3.bindings.design_primers(
    seq_args={
        'SEQUENCE_ID': 'MH1000',
        'SEQUENCE_TEMPLATE': sequence,
    
        'SEQUENCE_INCLUDED_REGION': [36,342]
    },
    global_args={
    'PRIMER_OPT_SIZE': 22,
    'PRIMER_PICK_INTERNAL_OLIGO': 1,
    'PRIMER_INTERNAL_MAX_SELF_END': 12,
    'PRIMER_INTERNAL_MAX_POLY_X': 5,
    'PRIMER_INTERNAL_MIN_TM': 67.0,
    'PRIMER_INTERNAL_OPT_TM': 68.0,
    'PRIMER_INTERNAL_MAX_TM': 72.0,
    'PRIMER_INTERNAL_MAX_HAIRPIN_TH': 47.0,
    'PRIMER_MIN_SIZE': 18,
    'PRIMER_MAX_SIZE': 25,
    'PRIMER_OPT_TM': 58.5,
    'PRIMER_MIN_TM': 58,
    'PRIMER_MAX_TM': 59.5,
    'PRIMER_MIN_GC': 40.0,
    'PRIMER_MAX_GC': 60.0,
    'PRIMER_MAX_POLY_X': 5,
    'PRIMER_MAX_NS_ACCEPTED': 1,
    'PRIMER_MAX_SELF_ANY': 8,
    'PRIMER_MAX_SELF_END': 3,
    'PRIMER_PAIR_MAX_COMPL_ANY': 8,
    'PRIMER_PAIR_MAX_COMPL_END': 3,
    'PRIMER_SALT_MONOVALENT': 50.0,
    'PRIMER_DNA_CONC': 50.0,
    'PRIMER_PRODUCT_SIZE_RANGE': [[75, 150]],
    'PRIMER_ANNEAL_TM': 61,
        
    })

bestPrimer = {
    'pair': data['PRIMER_PAIR'][0],
    'left': data['PRIMER_LEFT'][0],
    'right': data['PRIMER_RIGHT'][0],
    'internal': data['PRIMER_INTERNAL'][0],
}

print(f"LEFT:\n{bestPrimer['left']}\n")
print(f"RIGHT:\n{bestPrimer['right']}\n")
print(f"INTERNAL:\n{bestPrimer['internal']}\n")
print(f"PAIR:\n{bestPrimer['pair']}\n")
