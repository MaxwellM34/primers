from config import CONSTANTS, KRAKEN_SPECIFIC, MAX_IMPORTANCE, TUNABLES, multiplier_fn
from io_utils import read_fasta
from primer3_engine import build_global_args, is_success, run_primer3
from relaxation import format_level_summary, relaxation_scheduler
from selection import pick_best_pair_index, print_sequence_with_highlights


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
            print('LEFT:')
            print(best['left'])
            print('RIGHT:')
            print(best['right'])
            print('INTERNAL:')
            print(best['internal'])
            print('PAIR:')
            print(best['pair'])
            print('SEQUENCE VIEW:')
            print_sequence_with_highlights(
                sequence,
                data,
                index=best_index,
                first_base_index=CONSTANTS.get('PRIMER_FIRST_BASE_INDEX', 1),
            )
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
