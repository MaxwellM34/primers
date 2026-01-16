import math
import random
import primer3
## random.seed(0) ## Remove comment to make deterministic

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
            {'MIN': 57.5, 'OPT': 58.5, 'MAX': 59.75, 'DIFF': 1.5},
            {'MIN': 57.0, 'OPT': 58.5, 'MAX': 60, 'DIFF': 2.0},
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
        'levels': [15, 25, 35, 47],
        'primer3_key': 'PRIMER_MAX_SELF_END_TH',
    },
    'PRIMER_PAIR_MAX_COMPL_END_TH': {
        'importance': 6,
        'type': 'leq',
        'levels': [10, 20, 30, 47],
        'primer3_key': 'PRIMER_PAIR_MAX_COMPL_END_TH',
    },

    # ---- Primer anywhere complementarity + hairpin (mid-high) ----
    'PRIMER_MAX_SELF_ANY_TH': {
        'importance': 5,
        'type': 'leq',
        'levels': [20, 30, 40, 47],
        'primer3_key': 'PRIMER_MAX_SELF_ANY_TH',
    },
    'PRIMER_PAIR_MAX_COMPL_ANY_TH': {
        'importance': 5,
        'type': 'leq',
        'levels': [20, 30, 40, 47],
        'primer3_key': 'PRIMER_PAIR_MAX_COMPL_ANY_TH',
    },
    'PRIMER_MAX_HAIRPIN_TH': {
        'importance': 5,
        'type': 'leq',
        'levels': [10, 20, 30, 47],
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
            {'MIN': 52.0, 'OPT': 54.0, 'MAX': 59.0}
        ],
    },

    # ---- Probe 3' structure (very important) ----
    'PRIMER_INTERNAL_MAX_SELF_END_TH': {
        'importance': 6,
        'type': 'leq',
        'levels': [15, 25, 35, 47],
        'primer3_key': 'PRIMER_INTERNAL_MAX_SELF_END_TH',
    },

    # ---- Probe folding anywhere (mid-high) ----
    'PRIMER_INTERNAL_MAX_SELF_ANY_TH': {
        'importance': 5,
        'type': 'leq',
        'levels': [20, 30, 40, 47],
        'primer3_key': 'PRIMER_INTERNAL_MAX_SELF_ANY_TH',
    },
    'PRIMER_INTERNAL_MAX_HAIRPIN_TH': {
        'importance': 5,
        'type': 'leq',
        'levels': [20, 25, 30, 47],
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

    # ---- Nice-to-have (relax early) ----
    'PRIMER_INTERNAL_MAX_POLY_X': {
        'importance': 1,
        'type': 'leq',
        'levels': [3, 4, 5],
        'primer3_key': 'PRIMER_INTERNAL_MAX_POLY_X',
    },
}


MAX_IMPORTANCE = 7

# Edit this equation to change how importance levels scale.
def multiplier_fn(x):
    return 1 * x

# Extra rules for probe/primer sSpacing and probe prefix.
KRAKEN_SPECIFIC = {
    'enabled': True,
    'min_left_probe_gap': 5,
    'min_right_probe_gap': 10,
    'probe_no_g_prefix_len': 3,
}

# Read FASTA sequence (skip header lines).
def read_fasta(path):
    with open(path, 'r') as file:
        lines = [line.strip() for line in file]

    sequence_parts = []
    for line in lines:
        if not line or line.startswith('>'):
            continue
        sequence_parts.append(line)

    sequence = ''.join(sequence_parts)
    if not sequence:
        raise ValueError(f'No sequence data found in {path}')
    return sequence

# Convert multiplier function into weights by importance.
def build_weights_from_multiplier(fn, max_importance):
    weights = {1: 1.0}
    for x in range(1, max_importance):
        weights[x + 1] = weights[x] / float(fn(x))
    return weights


# Build primer3 global_args from constants and tunable levels.
def build_global_args(constants, tunables, level_map):
    global_args = dict(constants)

    for tunable_key, spec in tunables.items():
        level_index = level_map.get(tunable_key, 0)
        levels = spec['levels']
        if level_index < 0 or level_index >= len(levels):
            raise ValueError(f'Invalid level index for {tunable_key}: {level_index}')

        level = levels[level_index]
        block_type = spec['type']
        updates = {}

        if block_type == 'tm_block':
            updates = {
                'PRIMER_MIN_TM': level['MIN'],
                'PRIMER_OPT_TM': level['OPT'],
                'PRIMER_MAX_TM': level['MAX'],
                'PRIMER_MAX_TM_DIFF': level['DIFF'],
            }
        elif block_type == 'size_block':
            updates = {
                'PRIMER_MIN_SIZE': level['MIN'],
                'PRIMER_OPT_SIZE': level['OPT'],
                'PRIMER_MAX_SIZE': level['MAX'],
            }
        elif block_type == 'gc_block':
            updates = {
                'PRIMER_MIN_GC': level['MIN'],
                'PRIMER_OPT_GC_PERCENT': level['OPT'],
                'PRIMER_MAX_GC': level['MAX'],
            }
        elif block_type == 'internal_tm_block':
            updates = {
                'PRIMER_INTERNAL_MIN_TM': level['MIN'],
                'PRIMER_INTERNAL_OPT_TM': level['OPT'],
                'PRIMER_INTERNAL_MAX_TM': level['MAX'],
            }
        elif block_type == 'internal_size_block':
            updates = {
                'PRIMER_INTERNAL_MIN_SIZE': level['MIN'],
                'PRIMER_INTERNAL_OPT_SIZE': level['OPT'],
                'PRIMER_INTERNAL_MAX_SIZE': level['MAX'],
            }
        elif block_type == 'internal_gc_block':
            updates = {
                'PRIMER_INTERNAL_MIN_GC': level['MIN'],
                'PRIMER_INTERNAL_OPT_GC_PERCENT': level['OPT'],
                'PRIMER_INTERNAL_MAX_GC': level['MAX'],
            }
        elif block_type == 'leq':
            updates = {spec['primer3_key']: level}
        else:
            raise ValueError(f'Unknown tunable type for {tunable_key}: {block_type}')

        for key, value in updates.items():
            if key in constants:
                continue
            if key in global_args:
                raise ValueError(f'Duplicate global arg key from tunables: {key}')
            global_args[key] = value

    return global_args


# Run primer3 with the current args.
def run_primer3(seq_args, global_args):
    return primer3.bindings.design_primers(seq_args=seq_args, global_args=global_args)


# Check if primer3 returned a pair + left/right/internal.
def is_success(data):
    if not isinstance(data, dict):
        return False
    required = ('PRIMER_PAIR', 'PRIMER_LEFT', 'PRIMER_RIGHT', 'PRIMER_INTERNAL')
    for key in required:
        value = data.get(key)
        if not isinstance(value, list) or not value:
            return False
    return True


# Generate relaxation steps using weighted odds.
def relaxation_scheduler(tunables, level_map, multiplier_fn=multiplier_fn):
    weights = build_weights_from_multiplier(multiplier_fn, MAX_IMPORTANCE)

    groups = {}
    for key, spec in tunables.items():
        groups.setdefault(spec['importance'], []).append(key)

    for importance in groups:
        groups[importance].sort()

    cursors = {imp: 0 for imp in groups}

    def has_relaxable(importance):
        return any(
            level_map[key] < len(tunables[key]['levels']) - 1
            for key in groups[importance]
        )

    # Pick next relaxable key within an importance (round-robin).
    def next_key(importance):
        keys = groups[importance]
        if not keys:
            return None
        start = cursors[importance]
        count = len(keys)
        for offset in range(count):
            idx = (start + offset) % count
            key = keys[idx]
            if level_map[key] < len(tunables[key]['levels']) - 1:
                cursors[importance] = (idx + 1) % count
                return key
        return None

    while True:
        active = [(imp, weights[imp]) for imp in sorted(groups) if has_relaxable(imp)]
        if not active:
            break
        total = sum(weight for _, weight in active)
        roll = random.random() * total
        chosen = active[-1][0]
        for imp, weight in active:
            roll -= weight
            if roll <= 0:
                chosen = imp
                break
        key = next_key(chosen)
        if key is None:
            continue
        yield key, level_map[key] + 1


# Format the final level map for printing.
def format_level_summary(tunables, level_map):
    lines = []
    for key in sorted(tunables):
        level_index = level_map[key]
        level_value = tunables[key]['levels'][level_index]
        lines.append(f'- {key}: level {level_index} -> {level_value}')
    return lines


# Extract left/right/internal primer coords.
def get_primer_positions(data):
    def extract_coords(entry):
        if isinstance(entry, dict):
            coords = entry.get('COORDS')
            if isinstance(coords, (list, tuple)) and len(coords) >= 2:
                return int(coords[0]), int(coords[1])
        if isinstance(entry, (list, tuple)) and len(entry) >= 2:
            return int(entry[0]), int(entry[1])
        return None

    try:
        left_entry = data['PRIMER_LEFT'][0]
        right_entry = data['PRIMER_RIGHT'][0]
        internal_entry = data['PRIMER_INTERNAL'][0]
    except (KeyError, IndexError, TypeError):
        return None

    left_coords = extract_coords(left_entry)
    right_coords = extract_coords(right_entry)
    internal_coords = extract_coords(internal_entry)
    if not left_coords or not right_coords or not internal_coords:
        return None

    left_start, left_len = left_coords
    right_start, right_len = right_coords
    internal_start, internal_len = internal_coords

    return {
        'left_start': left_start,
        'left_len': left_len,
        'right_start': right_start,
        'right_len': right_len,
        'internal_start': internal_start,
        'internal_len': internal_len,
    }


# Fetch internal oligo sequence if needed.
def get_internal_sequence(data, sequence, *, internal_start=None, internal_len=None):
    seq = data.get('PRIMER_INTERNAL_0_SEQUENCE')
    if seq:
        return seq

    if internal_start is None or internal_len is None:
        positions = get_primer_positions(data)
        if not positions:
            return None
        internal_start = positions['internal_start']
        internal_len = positions['internal_len']

    if internal_start < 0 or internal_len <= 0:
        return None
    end = internal_start + internal_len
    if end > len(sequence):
        return None
    return sequence[internal_start:end]


# Apply Kraken-specific spacing and probe prefix rules.
def passes_kraken_specific(data, sequence, rule):
    if not rule.get('enabled', False):
        return True

    positions = get_primer_positions(data)
    if not positions:
        return False

    left_end = positions['left_start'] + positions['left_len'] - 1
    internal_start = positions['internal_start']
    internal_end = internal_start + positions['internal_len'] - 1
    right_end = positions['right_start']

    left_gap = internal_start - left_end - 1
    right_gap = right_end - internal_end - 1
    if left_gap < rule['min_left_probe_gap']:
        return False
    if right_gap < rule['min_right_probe_gap']:
        return False

    probe_prefix_len = rule['probe_no_g_prefix_len']
    internal_seq = get_internal_sequence(
        data,
        sequence,
        internal_start=internal_start,
        internal_len=positions['internal_len'],
    )
    if not internal_seq or len(internal_seq) < probe_prefix_len:
        return False
    if 'G' in internal_seq[:probe_prefix_len].upper():
        return False

    return True


# Main entrypoint: relax until a valid pair is found.
def main():
    try:
        sequence = read_fasta('sequence.fasta')
    except Exception as exc:
        print(f'Error reading sequence.fasta: {exc}')
        return

    level_map = {key: 0 for key in TUNABLES}
    scheduler = relaxation_scheduler(
        TUNABLES,
        level_map,
        multiplier_fn=multiplier_fn,
    )

    seq_args = {
        'SEQUENCE_ID': 'MH1000',
        'SEQUENCE_TEMPLATE': sequence,
    }

    attempt = 0
    relaxed_key = 'none'
    relaxed_level = None

    while True:
        global_args = build_global_args(CONSTANTS, TUNABLES, level_map)
        data = run_primer3(seq_args, global_args)

        pairs = data.get('PRIMER_PAIR', []) if isinstance(data, dict) else []
        pair_count = len(pairs) if isinstance(pairs, list) else 0
        level_display = '-' if relaxed_level is None else str(relaxed_level)
        print(f'Attempt {attempt} | relaxed: {relaxed_key} | level: {level_display} | pairs: {pair_count}')

        if is_success(data) and passes_kraken_specific(data, sequence, KRAKEN_SPECIFIC):
            best = {
                'pair': data['PRIMER_PAIR'][0],
                'left': data['PRIMER_LEFT'][0],
                'right': data['PRIMER_RIGHT'][0],
                'internal': data['PRIMER_INTERNAL'][0],
            }
            print('LEFT:')
            print(best['left'])
            print('RIGHT:')
            print(best['right'])
            print('INTERNAL:')
            print(best['internal'])
            print('PAIR:')
            print(best['pair'])
            print('Final level map:')
            for line in format_level_summary(TUNABLES, level_map):
                print(line)
            print(f'Total attempts: {attempt + 1}')
            break

        try:
            next_key, next_index = next(scheduler)
        except StopIteration:
            print('No valid primer pair with internal oligo found after relaxing all tunables.')
            print(f'Total attempts: {attempt + 1}')
            break

        level_map[next_key] = next_index
        attempt += 1
        relaxed_key = next_key
        relaxed_level = next_index


if __name__ == '__main__':
    main()
