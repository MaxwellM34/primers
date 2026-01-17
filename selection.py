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


# Rank primer pairs by penalty after Kraken rules.
def rank_pairs_by_penalty(data, sequence, rule, *, limit=None):
    if not isinstance(data, dict):
        return []
    pairs = data.get('PRIMER_PAIR', [])
    lefts = data.get('PRIMER_LEFT', [])
    rights = data.get('PRIMER_RIGHT', [])
    internals = data.get('PRIMER_INTERNAL', [])
    if not all(isinstance(item, list) for item in (pairs, lefts, rights, internals)):
        return []
    count = min(len(pairs), len(lefts), len(rights), len(internals))
    ranked = []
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
        ranked.append((penalty, idx))
    ranked.sort(key=lambda item: (item[0], item[1]))
    if limit is not None:
        ranked = ranked[:limit]
    return ranked


# Format a sequence view with primer highlights.
def format_sequence_with_highlights(
    sequence,
    positions,
    *,
    line_width=50,
    group_size=10,
    first_base_index=1,
    use_ansi=True,
    output_format=None,
):
    if not positions:
        return []

    seq_len = len(sequence)
    style_map = [None] * seq_len

    def clamp_span(start, length, *, reverse=False):
        if start is None or length is None or length <= 0:
            return None
        zero_based = start - first_base_index
        if reverse:
            end = zero_based + 1
            start = end - length
        else:
            start = zero_based
            end = start + length
        if start >= seq_len:
            return None
        if end <= 0:
            return None
        return max(start, 0), min(end, seq_len)

    spans = {
        'left': clamp_span(positions['left_start'], positions['left_len']),
        'internal': clamp_span(positions['internal_start'], positions['internal_len']),
        'right': clamp_span(
            positions['right_start'],
            positions['right_len'],
            reverse=True,
        ),
    }
    for style, span in spans.items():
        if not span:
            continue
        start, end = span
        for idx in range(start, end):
            style_map[idx] = style #type: ignore [ASSIGNMENT]

    if output_format is None:
        output_format = 'ansi' if use_ansi else 'plain'

    if output_format == 'ansi':
        styles = {
            'left': '\033[30;42m',
            'internal': '\033[97;45m',
            'right': '\033[97;44m',
        }
        reset = '\033[0m'
    elif output_format == 'html':
        styles = {
            'left': '<span style="background-color:#22c55e;color:#000;">',
            'internal': '<span style="background-color:#a855f7;color:#fff;">',
            'right': '<span style="background-color:#2563eb;color:#fff;">',
        }
        reset = '</span>'
    else:
        styles = {}
        reset = ''

    def apply_styles(text, style_slice):
        if output_format == 'plain':
            return text
        out = []
        current = None
        for ch, style in zip(text, style_slice):
            if style != current:
                if current is not None:
                    out.append(reset)
                if style is not None:
                    out.append(styles.get(style, ''))
                current = style
            out.append(ch)
        if current is not None:
            out.append(reset)
        return ''.join(out)

    label_width = max(4, len(str(seq_len + first_base_index)))
    lines = []
    for line_start in range(0, seq_len, line_width):
        line_end = min(line_start + line_width, seq_len)
        line_seq = sequence[line_start:line_end]
        line_styles = style_map[line_start:line_end]
        groups = []
        for group_start in range(0, len(line_seq), group_size):
            group_end = min(group_start + group_size, len(line_seq))
            group_seq = line_seq[group_start:group_end]
            group_styles = line_styles[group_start:group_end]
            groups.append(apply_styles(group_seq, group_styles))
        label = str(line_start + first_base_index).rjust(label_width)
        lines.append(f'{label}  ' + ' '.join(groups))
    return lines


# Print the sequence view to the console.
def print_sequence_with_highlights(
    sequence,
    data,
    *,
    index=0,
    line_width=50,
    group_size=10,
    first_base_index=1,
    use_ansi=True,
    output_format=None,
):
    positions = get_primer_positions(data, index=index)
    if not positions:
        print('No primer positions available for sequence view.')
        return False
    lines = format_sequence_with_highlights(
        sequence,
        positions,
        line_width=line_width,
        group_size=group_size,
        first_base_index=first_base_index,
        use_ansi=use_ansi,
        output_format=output_format,
    )
    for line in lines:
        print(line)
    return True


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
    right_three_prime = positions['right_start']
    right_five_prime = right_three_prime - positions['right_len'] + 1

    left_gap = internal_start - left_end - 1
    right_gap = right_five_prime - internal_end - 1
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
