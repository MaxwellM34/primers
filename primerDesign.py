import logging
from logging.handlers import RotatingFileHandler
import math
import pprint
import primer3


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
RELAX_BASE = 10.0
RELAX_MODE = 'exp'
KRAKEN_SPECIFIC = {
    'enabled': True,
    'min_left_probe_gap': 5,
    'min_right_probe_gap': 10,
    'probe_no_g_prefix_len': 3,
}
LOG_PATH = 'primerDesign_attempts.log'
LOG_MAX_BYTES = 1_000_000
LOG_BACKUP_COUNT = 3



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

print(sequence)

def relax_factor(importance, *, base=RELAX_BASE, mode=RELAX_MODE):
    if importance < 1 or importance > MAX_IMPORTANCE:
        raise ValueError(f'importance must be 1..{MAX_IMPORTANCE}: {importance}')

    if mode == 'exp':
        return base ** (MAX_IMPORTANCE - importance)
    if mode == 'log':
        return math.log(base ** (MAX_IMPORTANCE - importance) + 1.0, base)
    if mode == 'linear':
        return float(MAX_IMPORTANCE - importance + 1)
    raise ValueError(f'Unknown relax mode: {mode}')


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


def run_primer3(seq_args, global_args):
    return primer3.bindings.design_primers(seq_args=seq_args, global_args=global_args)


def is_success(data):
    if not isinstance(data, dict):
        return False
    required = ('PRIMER_PAIR', 'PRIMER_LEFT', 'PRIMER_RIGHT', 'PRIMER_INTERNAL')
    for key in required:
        value = data.get(key)
        if not isinstance(value, list) or not value:
            return False
    return True


def relaxation_scheduler(tunables, level_map, *, base=RELAX_BASE, mode=RELAX_MODE):
    groups = {}
    for key, spec in tunables.items():
        groups.setdefault(spec['importance'], []).append(key)

    for keys in groups.values():
        keys.sort()

    quotas = {}
    for importance in groups:
        quota = relax_factor(importance, base=base, mode=mode)
        quotas[importance] = max(1, int(round(quota)))

    cursors = {importance: 0 for importance in groups}

    def next_relaxable_key(importance):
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
        any_progress = False
        for importance in sorted(groups):
            quota = quotas[importance]
            steps = 0
            while steps < quota:
                key = next_relaxable_key(importance)
                if key is None:
                    break
                new_index = level_map[key] + 1
                yield key, new_index
                steps += 1
                any_progress = True
        if not any_progress:
            break


def format_level_summary(tunables, level_map):
    lines = []
    for key in sorted(tunables):
        level_index = level_map[key]
        level_value = tunables[key]['levels'][level_index]
        lines.append(f'- {key}: level {level_index} -> {level_value}')
    return lines


def setup_logger(log_path, max_bytes, backup_count):
    logger = logging.getLogger('primer_design')
    logger.setLevel(logging.INFO)
    logger.propagate = False

    if not logger.handlers:
        handler = RotatingFileHandler(
            log_path,
            maxBytes=max_bytes,
            backupCount=backup_count,
            encoding='utf-8',
        )
        formatter = logging.Formatter('%(asctime)s %(levelname)s %(message)s')
        handler.setFormatter(formatter)
        logger.addHandler(handler)

    return logger


def log_attempt_settings(logger, attempt, relaxed_key, relaxed_level, seq_args, global_args, level_map):
    payload = {
        'attempt': attempt,
        'relaxed_key': relaxed_key,
        'relaxed_level': relaxed_level,
        'seq_args': seq_args,
        'global_args': global_args,
        'level_map': level_map,
    }
    formatted = pprint.pformat(payload, width=100, sort_dicts=True)
    logger.info('Attempt settings:\n%s\n%s', formatted, '-' * 60)


def get_primer_positions(data):
    try:
        left = data['PRIMER_LEFT'][0]
        right = data['PRIMER_RIGHT'][0]
        internal = data['PRIMER_INTERNAL'][0]
        left_start, left_len = int(left[0]), int(left[1])
        right_start, right_len = int(right[0]), int(right[1])
        internal_start, internal_len = int(internal[0]), int(internal[1])
    except (KeyError, IndexError, TypeError, ValueError):
        return None

    return {
        'left_start': left_start,
        'left_len': left_len,
        'right_start': right_start,
        'right_len': right_len,
        'internal_start': internal_start,
        'internal_len': internal_len,
    }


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


def main():
    try:
        sequence = read_fasta('sequence.fasta')
    except Exception as exc:
        print(f'Error reading sequence.fasta: {exc}')
        return

    level_map = {key: 0 for key in TUNABLES}
    scheduler = relaxation_scheduler(TUNABLES, level_map, base=RELAX_BASE, mode=RELAX_MODE)
    logger = setup_logger(LOG_PATH, LOG_MAX_BYTES, LOG_BACKUP_COUNT)

    seq_args = {
        'SEQUENCE_ID': 'MH1000',
        'SEQUENCE_TEMPLATE': sequence,

    }

    attempt = 0
    relaxed_key = 'none'
    relaxed_level = None

    while True:
        global_args = build_global_args(CONSTANTS, TUNABLES, level_map)
        log_attempt_settings(
            logger,
            attempt,
            relaxed_key,
            relaxed_level,
            seq_args,
            global_args,
            level_map,
        )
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
