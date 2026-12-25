"""Benchmark tables for twiddledict-lab. Run: python3 -m benchmarks.bench"""

import time
from fractions import Fraction

from twiddledict.core import (
    all_stage_union_size,
    centered_shift,
    column_dictionary_sizes,
    covers_short_roots,
    dictionary_size,
    geometric_dictionary_size,
    geometric_is_index_lift,
    inverse_union_size,
    min_over_shifts,
    multiplicity_stats,
    row_lower_bound,
    split_table,
)


def table(title, rows):
    print(f"\n== {title} ==")
    for r in rows:
        print("  " + "  ".join(str(x) for x in r))


def main():
    t0 = time.time()

    rows = []
    for N in (64, 256, 1024, 4096, 16384, 65536):
        N1 = int(N ** 0.5)
        u, v = centered_shift(N, N1)
        rows.append((f"N={N} square {N1}x{N1}",
                     "cyc base", dictionary_size(N, N1),
                     "cyc cent", dictionary_size(N, N1, u, v),
                     "nega base", dictionary_size(N, N1, nega=True),
                     "nega cent", dictionary_size(N, N1, u, v, nega=True),
                     "geom", geometric_dictionary_size(N, N1)))
    table("1. Square split: base vs centred vs geometric (up to sign)", rows)

    rows = []
    for nega in (False, True):
        for N, N1 in [(64, 8), (64, 4), (256, 16), (256, 8)]:
            if nega and N > 64:
                continue
            best, argmin = min_over_shifts(N, N1, nega)
            u, v = centered_shift(N, N1)
            rows.append(("nega" if nega else "cyc", f"N={N} N1={N1}",
                         "min", best, "centred", dictionary_size(N, N1, u, v, nega),
                         "minimisers", len(argmin), "first", argmin[0]))
    table("2. Exact minimum over ALL additive shifts (census)", rows)

    rows = []
    for N in (256, 1024, 4096, 16384, 65536):
        for nega in (False, True):
            sp = split_table(N, nega)
            best = min(sp, key=lambda r: r[2])
            sq = [r for r in sp if r[0] * r[0] == N][0]
            rows.append((f"N={N}", "nega" if nega else "cyc",
                         "best split", f"{best[0]}x{best[1]}", best[2],
                         "square", sq[2],
                         "ratio sq/best", Fraction(sq[2], best[2])))
    table("3. Split optimisation, centred shifts", rows)

    rows = []
    for N in (256, 65536):
        sp = split_table(N)
        rows.append((f"N={N} cyc centred", [(r[0], r[2]) for r in sp]))
        sp = split_table(N, nega=True)
        rows.append((f"N={N} nega centred", [(r[0], r[2]) for r in sp]))
    table("4. Full split tables (N1, size)", rows)

    rows = []
    for N, N1 in [(64, 8), (64, 4), (256, 16), (256, 8)]:
        bad = sum(1 for u in range(N) for v in range(N)
                  if not covers_short_roots(N, N1, u, v))
        rows.append((f"cyc N={N} N1={N1}", "shifts not covering", bad, "/", N * N))
    for N, N1 in [(64, 8), (64, 4)]:
        good = sum(1 for u in range(N) for v in range(2 * N)
                   if covers_short_roots(N, N1, u, v, nega=True))
        rows.append((f"nega N={N} N1={N1}", "shifts covering", good, "/", 2 * N * N))
    table("5. Short-stage root coverage over all shifts", rows)

    rows = []
    for N in (256, 1024, 4096, 16384, 65536):
        N1 = int(N ** 0.5)
        u, v = centered_shift(N, N1)
        rows.append((f"N={N} square",
                     "cyc cent/N", Fraction(dictionary_size(N, N1, u, v), N),
                     "nega cent/N", Fraction(dictionary_size(N, N1, u, v, nega=True), N),
                     "geom/sqrtN", Fraction(geometric_dictionary_size(N, N1), N1)))
    table("6. Scaling ratios (exact fractions)", rows)

    rows = []
    for nega in (False, True):
        for label, (u, v) in [("base", (0, 0)), ("centred", centered_shift(256, 16))]:
            st = multiplicity_stats(256, 16, u, v, nega)
            rows.append(("nega" if nega else "cyc", label, st))
    table("7. Multiplicity at N=256 square", rows)

    rows = []
    for nega in (False, True):
        for label, (u, v) in [("base", (0, 0)), ("centred", centered_shift(256, 16))]:
            rows.append(("nega" if nega else "cyc", label,
                         "central", dictionary_size(256, 16, u, v, nega),
                         "union inverse", inverse_union_size(256, 16, u, v, nega),
                         "union short roots", all_stage_union_size(256, 16, u, v, nega),
                         "row lower bound", row_lower_bound(256, 16, u, v, nega)))
    table("8. Shared dictionaries: both directions / all stages", rows)

    rows = []
    for nega in (False, True):
        u, v = centered_shift(256, 16)
        cols = column_dictionary_sizes(256, 16, u, v, nega)
        rows.append(("nega" if nega else "cyc", "centred column sizes", cols,
                     "max", max(cols), "mean", Fraction(sum(cols), len(cols))))
    table("9. Streaming view: per-column dictionary sizes N=256", rows)

    rows = []
    for N, N1 in [(256, 16), (4096, 64), (65536, 256), (65536, 128)]:
        rows.append((f"N={N} N1={N1}", "geom size", geometric_dictionary_size(N, N1),
                     "N1+N2-1", N1 + N // N1 - 1,
                     "index lift?", geometric_is_index_lift(N, N1),
                     "centred additive", dictionary_size(N, N1, *centered_shift(N, N1))))
    table("10. Geometric (powers of five) ablation", rows)

    print(f"\ntotal {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
