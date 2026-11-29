#!/usr/bin/env python3
"""Reproduce a finite audit of binary first-multiplier-crossing words.

A word (a_1, ..., a_r), with a_i in {1, 2}, is written in forward order:
    x_i = (3*x_{i-1} + 1) / 2**a_i.
Set A_i = a_1 + ... + a_i. A first crossing satisfies
    3**i >= 2**A_i for i < r, and 3**r < 2**A_r.
All comparisons and divisibility checks below use exact integers.

The inverse affine parameters satisfy
    3**r*x = 2**A*y + C,
    A_new = A + a, C_new = 3*C - 2**A, (A, C) initially (0, 0).
At a first crossing, B = number_of_2s - number_of_1s is positive.
The finite overshoot lemma in the accompanying audit implies that a
non-decreasing positive odd trajectory has y = x + 2*j with 4*j < 3*B.
For each such j, the only possible start is
    x = (-C - 2**(A+1)*j) / (2**A - 3**r).
We count these formal candidates, retain positive x, test integrality,
and then explicitly check the exact odd-trajectory exponents.

This is a bounded enumeration using that overshoot lemma, not a proof
of the first-crossing conjecture or of the Collatz conjecture. The
trajectory check concerns the odd accelerated map S. Interpreting a
word as a quotient-map Q word additionally requires its domain conditions.

Usage:
    python scripts/verify_first_crossing.py
    python scripts/verify_first_crossing.py --max-length 24 \
        --output-json results/first-crossing-r24.json

Only the Python standard library is required. Runtime grows exponentially
with --max-length. Output contains no timestamps or machine-specific paths.
"""

import argparse
import json
from pathlib import Path


def exact_odd_trajectory(start, word):
    """Return states if the prescribed exponents are exact, else None."""
    if start <= 0 or start % 2 == 0:
        return None
    states = [start]
    current = start
    for cost in word:
        following, remainder = divmod(3 * current + 1, 1 << cost)
        if remainder or following % 2 == 0:
            return None
        states.append(following)
        current = following
    return states


def enumerate_first_crossings(max_length):
    """Enumerate words and arithmetic candidates through max_length."""
    count_names = (
        "first_crossing_words",
        "formal_overshoot_candidates",
        "positive_start_candidates",
        "positive_integer_candidates",
        "exact_odd_trajectory_candidates",
        "nontrivial_exact_non_descent_candidates",
    )
    totals = dict.fromkeys(count_names, 0)
    by_length = {}
    integer_candidates = []

    def visit(word, total_cost, affine_c, balance, power_of_three):
        length = len(word)
        power_of_two = 1 << total_cost
        if power_of_three < power_of_two:
            # Returning here ensures all earlier prefixes were non-crossing.
            if balance <= 0:
                raise AssertionError("A first crossing must have B > 0")
            counts = by_length.setdefault(length, dict.fromkeys(count_names, 0))
            counts["first_crossing_words"] += 1
            denominator = power_of_two - power_of_three
            for j in range((3 * balance + 3) // 4):
                counts["formal_overshoot_candidates"] += 1
                numerator = -affine_c - 2 * power_of_two * j
                if numerator <= 0:
                    continue
                counts["positive_start_candidates"] += 1
                start, remainder = divmod(numerator, denominator)
                if remainder:
                    continue
                counts["positive_integer_candidates"] += 1
                end = start + 2 * j
                states = exact_odd_trajectory(start, word)
                exact = states is not None and states[-1] == end
                if exact:
                    counts["exact_odd_trajectory_candidates"] += 1
                    if start > 1:
                        counts["nontrivial_exact_non_descent_candidates"] += 1
                integer_candidates.append({
                    "word": list(word),
                    "length": length,
                    "total_cost_A": total_cost,
                    "affine_C": affine_c,
                    "balance_B": balance,
                    "overshoot_j": j,
                    "start": start,
                    "end": end,
                    "exact_odd_trajectory": exact,
                    "states": states,
                })
            return
        if length == max_length:
            return
        next_c = 3 * affine_c - power_of_two
        next_three = 3 * power_of_three
        visit(word + (1,), total_cost + 1, next_c, balance - 1, next_three)
        visit(word + (2,), total_cost + 2, next_c, balance + 1, next_three)

    visit((), 0, 0, 0, 1)
    for counts in by_length.values():
        for name in count_names:
            totals[name] += counts[name]
    integer_candidates.sort(key=lambda item: (item["length"], item["word"], item["overshoot_j"]))
    return {
        "schema_version": 1,
        "max_length": max_length,
        "arithmetic": "exact integers",
        "word_order": "forward: a_1 is applied first",
        "map": "S: x -> (3*x+1)/2^a, with a the exact 2-adic valuation",
        "affine_convention": "3^r*x = 2^A*y + C; C_new = 3*C - 2^A",
        "candidate_filter": "j >= 0, 4*j < 3*B; then x > 0, integer x, exact odd trajectory",
        "scope": "Finite verification using the overshoot lemma; not a general proof. Q-domain conditions are not imposed.",
        "totals": totals,
        "by_first_crossing_length": [
            {"length": length, **by_length[length]}
            for length in sorted(by_length)
        ],
        "positive_integer_candidates": integer_candidates,
    }


def positive_integer(value):
    number = int(value)
    if number < 1:
        raise argparse.ArgumentTypeError("must be a positive integer")
    return number


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--max-length", type=positive_integer, default=24)
    parser.add_argument("--output-json", type=Path, help="optional destination for the same JSON printed to stdout")
    args = parser.parse_args()
    result = enumerate_first_crossings(args.max_length)
    rendered = json.dumps(result, ensure_ascii=False, indent=2) + "\n"
    if args.output_json is not None:
        args.output_json.parent.mkdir(parents=True, exist_ok=True)
        args.output_json.write_text(rendered, encoding="utf-8")
    print(rendered, end="")


if __name__ == "__main__":
    main()
