import numpy as np
from typing import Any, Dict, Optional

from io_utils import read_json

# -----------------------------------------------------------------------------
# Quantile-Based Suitability Scoring Overview
#
# This module converts per-trio primer metrics into a 0-100 suitability score
# using a two-phase approach:
#
# 1) Delta calculation:
#    For each trio (left/right/internal/pair), we compute an absolute delta
#    between the observed value and a configured "optimal" value in Optimals.
#    Example: abs(trio["pair"]["PRODUCT_SIZE"] - Optimals["pair"]["PRODUCT_SIZE"]).
#    These deltas are stored per trio in trio["deltas"] so they can be reused.
#    A special case is TM_DIFF, which compares internal TM vs average primer TM.
#
# 2) Quantile scoring:
#    For each metric, we collect all deltas across all trios and compute
#    quantile bins (sextiles). A delta falling in the best bin gets 5 points,
#    while the worst bin gets 0. This yields a per-metric score for each trio.
#
# 3) Group-weighted scoring:
#    Metrics are grouped into pair, primers (left/right averaged), and internal.
#    Each group is averaged to a 0-5 score, then combined using configurable
#    group weights. The weighted score is scaled to 0-100 for readability.
#
# Notes:
# - Quantiles adapt to the dataset distribution rather than using hard cutoffs.
# - Missing values default to a score of 0 for that metric.
# - Group weights are normalized so you can adjust emphasis easily.
# -----------------------------------------------------------------------------


Optimals = {
    "pair": {
        "COMPL_ANY_TH": 0.0,
        "COMPL_END_TH": 0.0,
        "PRODUCT_SIZE": 100,
        "PRODUCT_TM": 83,
    },
    "primer": {
        "length": 21,
        "BOUND": 30,
        "GC_PERCENT": 50.0,
        "SELF_ANY_TH": 0.0,
        "SELF_END_TH": 0.0,
        "HAIRPIN_TH": 0.0,
        "END_STABILITY": 3.5,
    },
    "internal": {
        "length": 23,
        "TM_DIFF": 10.5,
        "BOUND": 70,
        "GC_PERCENT": 50.0,
        "SELF_ANY_TH": 0.0,
        "SELF_END_TH": 0.0,
        "HAIRPIN_TH": 0.0,
        "END_STABILITY": 3.5,
    },
}

# Adjust these weights to emphasize or de-emphasize each group.
GROUP_WEIGHTS = {
    "pair": 1.0 / 3.0,
    "primers": 1.0 / 3.0,
    "internal": 1.0 / 3.0,
}


def as_float(value: object) -> Optional[float]:
    """
    Convert a value into a float if possible.

    This accepts numeric types and numeric strings. It returns None for
    missing values or values that cannot be converted. Returning None is
    intentional so downstream scoring can treat the metric as "unscorable."
    """
    if value is None:
        return None
    if isinstance(value, (int, float)):
        return float(value)
    try:
        return float(value)  # type: ignore[arg-type]
    except (TypeError, ValueError):
        return None


def get_length(entry: Dict[str, Any]) -> Optional[int]:
    """
    Resolve primer length using the best available source.

    Priority:
    1) SEQUENCE length
    2) COORDS second element (length)
    3) Direct "length" field
    """
    seq = entry.get("SEQUENCE")
    if isinstance(seq, str) and seq:
        return len(seq)
    coords = entry.get("COORDS")
    if isinstance(coords, (list, tuple)) and len(coords) >= 2:
        value = as_float(coords[1])
        return int(value) if value is not None else None
    value = entry.get("length")
    if isinstance(value, (int, float)):
        return int(value)
    return None


def get_metric(entry: Dict[str, Any], key: str) -> Optional[float]:
    """
    Fetch a numeric metric from a primer entry.

    The "length" key is special because it may be derived from SEQUENCE or
    COORDS rather than stored directly. Other keys are returned as floats.
    """
    if key == "length":
        length = get_length(entry)
        return float(length) if length is not None else None
    return as_float(entry.get(key))


def numeric_delta(value: object, target: object) -> Optional[float]:
    """
    Compute absolute difference between a measured value and its target.

    If either side is missing or non-numeric, returns None so the metric can
    be excluded from quantile scoring.
    """
    left = as_float(value)
    right = as_float(target)
    if left is None or right is None:
        return None
    return abs(left - right)


def tm_diff_delta(
    left: Dict[str, Any],
    right: Dict[str, Any],
    internal: Dict[str, Any],
    target: object,
) -> Optional[float]:
    """
    Compute abs((internal_tm - avg_primer_tm) - target).

    This measures how close the probe TM is to the desired offset above the
    primer TM average, which is typical for TaqMan qPCR designs.
    """
    left_tm = get_metric(left, "TM")
    right_tm = get_metric(right, "TM")
    internal_tm = get_metric(internal, "TM")
    target_tm_diff = as_float(target)
    if left_tm is None or right_tm is None or internal_tm is None or target_tm_diff is None:
        return None
    primer_avg = (left_tm + right_tm) / 2.0
    return abs((internal_tm - primer_avg) - target_tm_diff)


def compute_deltas(
    trio: Dict[str, Any],
    optimals: Dict[str, Dict[str, object]],
) -> Dict[str, Dict[str, Optional[float]]]:
    """
    Build a nested delta map for one trio using the Optimals dictionary.

    Returns a structure like:
    {
      "pair": {"COMPL_ANY_TH": 0.0, ...},
      "left": {"GC_PERCENT": 2.1, ...},
      "right": {...},
      "internal": {"TM_DIFF": 0.5, ...}
    }
    """
    left = trio.get("left", {})
    right = trio.get("right", {})
    internal = trio.get("internal", {})
    pair = trio.get("pair", {})

    deltas: Dict[str, Dict[str, Optional[float]]] = {
        "pair": {},
        "left": {},
        "right": {},
        "internal": {},
    }

    for key, target in optimals["pair"].items():
        value = get_metric(pair, key)
        deltas["pair"][key] = numeric_delta(value, target)

    for key, target in optimals["primer"].items():
        deltas["left"][key] = numeric_delta(get_metric(left, key), target)
        deltas["right"][key] = numeric_delta(get_metric(right, key), target)

    for key, target in optimals["internal"].items():
        if key == "TM_DIFF":
            deltas["internal"][key] = tm_diff_delta(left, right, internal, target)
        else:
            deltas["internal"][key] = numeric_delta(get_metric(internal, key), target)

    return deltas


QUANTILE_STEPS = [1 / 6, 2 / 6, 3 / 6, 4 / 6, 5 / 6]  # sextile boundaries


def build_metric_list() -> list[tuple[str, str]]:
    """
    Enumerate all metric keys to score, grouped by trio section.

    Pair metrics are listed once; primer metrics are expanded for left/right
    so they can be averaged later; internal metrics are listed once.
    """
    metrics: list[tuple[str, str]] = []
    for key in Optimals["pair"]:
        metrics.append(("pair", key))
    for key in Optimals["primer"]:
        metrics.append(("left", key))
        metrics.append(("right", key))
    for key in Optimals["internal"]:
        metrics.append(("internal", key))
    return metrics


def compute_bins(values: list[float]) -> Optional[np.ndarray]:
    """
    Compute quantile bins for a list of deltas.

    Returns a numpy array of cutoffs or None if there is no data to score.
    """
    if not values:
        return None
    return np.quantile(np.array(values), QUANTILE_STEPS)


def score_from_bins(value: Optional[float], bins: Optional[np.ndarray]) -> int:
    """
    Convert a delta into a 0-5 score using quantile bin cutoffs.

    Lower deltas are better:
    - <= first bin: 5 (best)
    - <= second:   4
    - <= third:    3
    - <= fourth:   2
    - <= fifth:    1
    - > fifth:     0 (worst)
    """
    if value is None or bins is None or len(bins) == 0:
        return 0
    if value <= bins[0]:
        return 5
    if len(bins) > 1 and value <= bins[1]:
        return 4
    if len(bins) > 2 and value <= bins[2]:
        return 3
    if len(bins) > 3 and value <= bins[3]:
        return 2
    if len(bins) > 4 and value <= bins[4]:
        return 1
    return 0


def build_metric_bins(
    trios: list[dict],
    metrics: list[tuple[str, str]],
) -> dict[str, np.ndarray]:
    """
    Build quantile bins for each metric by scanning all trios.

    Metrics that have no numeric values are skipped and won't contribute to
    the final suitability score.
    """
    bins_by_metric: dict[str, np.ndarray] = {}
    for group, key in metrics:
        values: list[float] = []
        for trio in trios:
            deltas = trio.get("deltas", {})
            group_deltas = deltas.get(group, {})
            value = group_deltas.get(key)
            if isinstance(value, (int, float)):
                values.append(float(value))
        bins = compute_bins(values)
        if bins is not None:
            bins_by_metric[f"{group}.{key}"] = bins
    return bins_by_metric


def normalize_weights(weights: Dict[str, float]) -> Dict[str, float]:
    """
    Normalize group weights so they sum to 1.0.

    If all weights are zero, this falls back to equal weighting.
    """
    total = sum(weights.values())
    if total <= 0:
        count = len(weights) if weights else 1
        return {key: 1.0 / count for key in weights}
    return {key: value / total for key, value in weights.items()}


def average_scores(values: list[float]) -> float:
    """Return the mean of a list of scores, or 0.0 when empty."""
    if not values:
        return 0.0
    return sum(values) / len(values)


def compute_group_scores(
    trio: Dict[str, Any],
    bins_by_metric: Dict[str, np.ndarray],
) -> Dict[str, float]:
    """
    Compute group-level scores for pair, primers, and internal.

    - pair: average of pair metric scores
    - primers: average of left/right metric averages
    - internal: average of internal metric scores
    """
    deltas = trio.get("deltas", {})

    pair_scores: list[float] = []
    for key in Optimals["pair"]:
        metric_id = f"pair.{key}"
        score = score_from_bins(deltas.get("pair", {}).get(key), bins_by_metric.get(metric_id))
        pair_scores.append(float(score))

    primer_scores: list[float] = []
    for key in Optimals["primer"]:
        left_id = f"left.{key}"
        right_id = f"right.{key}"
        left_score = score_from_bins(deltas.get("left", {}).get(key), bins_by_metric.get(left_id))
        right_score = score_from_bins(deltas.get("right", {}).get(key), bins_by_metric.get(right_id))
        primer_scores.append((left_score + right_score) / 2.0)

    internal_scores: list[float] = []
    for key in Optimals["internal"]:
        metric_id = f"internal.{key}"
        score = score_from_bins(deltas.get("internal", {}).get(key), bins_by_metric.get(metric_id))
        internal_scores.append(float(score))

    return {
        "pair": average_scores(pair_scores),
        "primers": average_scores(primer_scores),
        "internal": average_scores(internal_scores),
    }


def compute_weighted_percent(group_scores: Dict[str, float], weights: Dict[str, float]) -> float:
    """
    Combine group scores into a 0-100 suitability percent.

    Group scores are 0-5; weights are normalized to sum to 1.
    """
    normalized = normalize_weights(weights)
    weighted = (
        group_scores.get("pair", 0.0) * normalized.get("pair", 0.0)
        + group_scores.get("primers", 0.0) * normalized.get("primers", 0.0)
        + group_scores.get("internal", 0.0) * normalized.get("internal", 0.0)
    )
    return (weighted / 5.0) * 100.0


def main() -> None:
    """
    Main driver:
    1) Load all trios from JSON.
    2) Compute per-metric deltas against Optimals.
    3) Build quantile bins for each metric.
    4) Score each trio by group and combine into a 0-100 percent.
    5) Print top 5 trios by suitability percent.
    """
    treeos = read_json("all_trios.json")
    if not isinstance(treeos, dict):
        print("No JSON object loaded.")
        return
    trios = treeos.get("trios")
    if not isinstance(trios, list):
        print("No trios found in JSON.")
        return

    for trio in trios:
        if not isinstance(trio, dict):
            continue
        trio["deltas"] = compute_deltas(trio, Optimals)

    metrics = build_metric_list()
    bins_by_metric = build_metric_bins(trios, metrics)

    for trio in trios:
        group_scores = compute_group_scores(trio, bins_by_metric)
        trio["group_scores"] = group_scores
        trio["group_weights"] = normalize_weights(GROUP_WEIGHTS)
        trio["quantile_percent"] = compute_weighted_percent(group_scores, GROUP_WEIGHTS)

    ranked = sorted(
        (trio for trio in trios if isinstance(trio, dict)),
        key=lambda item: item.get("quantile_percent", 0.0),
        reverse=True,
    )
    print(f"Computed quantile scores for {len(trios)} trios using group weights.")
    for trio in ranked[:5]:
        index = trio.get("index", "n/a")
        percent = trio.get("quantile_percent", 0.0)
        print(f"{index}: suitability={percent:.2f}/100")


if __name__ == "__main__":
    main()
