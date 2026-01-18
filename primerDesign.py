from config import CONSTANTS, KRAKEN_SPECIFIC, MAX_IMPORTANCE, TUNABLES, multiplier_fn
from io_utils import read_fasta
from primer3_engine import build_global_args, is_success, run_primer3
from relaxation import format_level_summary, relaxation_scheduler
from selection import (
    format_sequence_with_highlights,
    get_primer_positions,
    passes_kraken_specific,
    pick_best_pair_index,
    print_sequence_with_highlights,
)
import itertools
import json


# Format a primer entry with a few key/value pairs.
def format_entry_lines(label, entry, *, max_items=50):
    lines = [f'{label}:']
    if isinstance(entry, dict):
        items = list(itertools.islice(entry.items(), max_items))
    elif isinstance(entry, (list, tuple)):
        items = list(enumerate(entry[:max_items]))
    else:
        items = [(label, entry)]

    key_width = max((len(str(k)) for k, _ in items), default=0)
    for key, value in items:
        value_text = '' if value is None else str(value)
        value_lines = value_text.splitlines() or ['']
        prefix = f'  {str(key).ljust(key_width)}: '
        lines.append(prefix + value_lines[0])
        if len(value_lines) > 1:
            indent = '  ' + ' ' * key_width + '  '
            for line in value_lines[1:]:
                lines.append(indent + line)
    lines.append('')
    return lines


# Print a primer entry with a few key/value pairs.
def print_entry(label, entry, *, max_items=10):
    for line in format_entry_lines(label, entry, max_items=max_items):
        print(line)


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
        max_importance=MAX_IMPORTANCE,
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

        best_index = pick_best_pair_index(data, sequence, KRAKEN_SPECIFIC)
        if is_success(data) and best_index is not None:
            best = {
                'pair': data['PRIMER_PAIR'][best_index],
                'left': data['PRIMER_LEFT'][best_index],
                'right': data['PRIMER_RIGHT'][best_index],
                'internal': data['PRIMER_INTERNAL'][best_index],
            }


            '''for key, value in itertools.islice(my_object.items(), 5):
    print(f"{key}: {value}")'''
            
            print_entry('LEFT', best['left'])
            print_entry('RIGHT', best['right'])
            print_entry('INTERNAL', best['internal'])
            print_entry('PAIR', best['pair'])
            print('SEQUENCE VIEW:')
            print_sequence_with_highlights(
                sequence,
                data,
                index=best_index,
                first_base_index=CONSTANTS.get('PRIMER_FIRST_BASE_INDEX', 1),
            )
            json_path = 'all_trios.json'
            lefts = data.get('PRIMER_LEFT', [])
            rights = data.get('PRIMER_RIGHT', [])
            internals = data.get('PRIMER_INTERNAL', [])
            count = min(len(pairs), len(lefts), len(rights), len(internals))
            first_base_index = CONSTANTS.get('PRIMER_FIRST_BASE_INDEX', 1)
            trios = []
            for idx in range(count):
                if not passes_kraken_specific(data, sequence, KRAKEN_SPECIFIC, index=idx):
                    continue
                trio = {
                    'index': idx,
                    'pair': pairs[idx],
                    'left': lefts[idx],
                    'right': rights[idx],
                    'internal': internals[idx],
                }
                positions = get_primer_positions(data, index=idx)
                if positions:
                    trio['positions'] = positions
                    trio['sequence_view'] = {
                        'format': 'html',
                        'line_width': 50,
                        'group_size': 10,
                        'first_base_index': first_base_index,
                        'lines': format_sequence_with_highlights(
                            sequence,
                            positions,
                            first_base_index=first_base_index,
                            output_format='html',
                        ),
                    }
                trios.append(trio)
            output = {
                'attempt': attempt,
                'relaxed_key': relaxed_key,
                'relaxed_level': relaxed_level,
                'pair_count': pair_count,
                'sequence_id': seq_args.get('SEQUENCE_ID'),
                'sequence': sequence,
                'best_index': best_index,
                'level_map': level_map,
                'level_summary': format_level_summary(TUNABLES, level_map),
                'total_attempts': attempt + 1,
                'trios': trios,
            }
            with open(json_path, 'w') as handle:
                json.dump(output, handle, indent=2)
            print(f'Wrote {json_path}')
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
