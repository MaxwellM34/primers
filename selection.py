# Choose the lowest-penalty pair that passes Kraken rules.
def pick_best_pair_index(data, sequence, rule):
    if not isinstance(data, dict):
        return None
    pairs = data.get('PRIMER_PAIR', [])
    lefts = data.get('PRIMER_LEFT', [])
    rights = data.get('PRIMER_RIGHT', [])
    internals = data.get('PRIMER_INTERNAL', [])
    if not all(isinstance(item, list) for item in (pairs, lefts, rights, internals)):
        return None
    count = min(len(pairs), len(lefts), len(rights), len(internals))
    best_idx = None
    best_penalty = None
    for idx in range(count):
        if not passes_kraken_specific(data, sequence, rule, index=idx):
            continue
        pair = pairs[idx]
        penalty = None
        if isinstance(pair, dict):
            penalty = pair.get('PENALTY')
        if penalty is None:
            penalty = data.get(f'PRIMER_PAIR_{idx}_PENALTY')
        if penalty is None:
            penalty = float('inf')
        if best_penalty is None or penalty < best_penalty:
            best_penalty = penalty
            best_idx = idx
    return best_idx


# Extract left/right/internal primer coords.
def get_primer_positions(data, index=0):
    def extract_coords(entry):
        if isinstance(entry, dict):
            coords = entry.get('COORDS')
            if isinstance(coords, (list, tuple)) and len(coords) >= 2:
                return int(coords[0]), int(coords[1])
        if isinstance(entry, (list, tuple)) and len(entry) >= 2:
            return int(entry[0]), int(entry[1])
        return None

    try:
        left_entry = data['PRIMER_LEFT'][index]
        right_entry = data['PRIMER_RIGHT'][index]
        internal_entry = data['PRIMER_INTERNAL'][index]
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
def get_internal_sequence(data, sequence, *, internal_start=None, internal_len=None, index=0):
    seq = data.get(f'PRIMER_INTERNAL_{index}_SEQUENCE')
    if seq:
        return seq

    if internal_start is None or internal_len is None:
        positions = get_primer_positions(data, index=index)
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
def passes_kraken_specific(data, sequence, rule, index=0):
    if not rule.get('enabled', False):
        return True

    positions = get_primer_positions(data, index=index)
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
    internal_entry = None
    internals = data.get('PRIMER_INTERNAL', [])
    if isinstance(internals, list) and index < len(internals):
        internal_entry = internals[index]
    internal_seq = None
    if isinstance(internal_entry, dict):
        internal_seq = internal_entry.get('SEQUENCE')
    if not internal_seq:
        internal_seq = get_internal_sequence(
            data,
            sequence,
            internal_start=internal_start,
            internal_len=positions['internal_len'],
            index=index,
        )
    if not internal_seq or len(internal_seq) < probe_prefix_len:
        return False
    if 'G' in internal_seq[:probe_prefix_len].upper():
        return False

    max_penalty = rule.get('max_penalty')
    if max_penalty is not None:
        def get_penalty(list_key):
            entries = data.get(list_key, [])
            if isinstance(entries, list) and index < len(entries):
                entry = entries[index]
                if isinstance(entry, dict) and 'PENALTY' in entry:
                    return entry['PENALTY']
            return data.get(f'{list_key}_{index}_PENALTY')

        penalties = [
            get_penalty('PRIMER_PAIR'),
            get_penalty('PRIMER_LEFT'),
            get_penalty('PRIMER_RIGHT'),
            get_penalty('PRIMER_INTERNAL'),
        ]
        for penalty in penalties:
            if penalty is not None and penalty >= max_penalty:
                return False

    return True
