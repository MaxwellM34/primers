import random
random.seed(0) ## Remove comment to make deterministic


# Convert multiplier function into weights by importance.
def build_weights_from_multiplier(fn, max_importance):
    weights = {1: 1.0}
    for x in range(1, max_importance):
        weights[x + 1] = weights[x] / float(fn(x))
    return weights


# Generate relaxation steps using weighted odds.
def relaxation_scheduler(tunables, level_map, *, multiplier_fn, max_importance):
    weights = build_weights_from_multiplier(multiplier_fn, max_importance)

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
