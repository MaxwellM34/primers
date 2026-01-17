import primer3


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
        elif block_type == 'product_size_block':
            updates = {
                'PRIMER_PRODUCT_SIZE_RANGE': level,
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
