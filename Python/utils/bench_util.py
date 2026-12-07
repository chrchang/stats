import math
import time
import timeit


def sec_per_call(f, min_number: int, target_secs: float = 0.2) -> float:
    """Average time per f() call, in seconds.

    f is first called once as a warmup, so one-time costs (cold caches, lazy
    initialization) aren't charged to a handful of timed calls.  Fast calls are
    then repeated until each measurement takes at least target_secs, and the
    best of 3 measurements is returned.  Slow calls (at least 0.1 s) are run
    min_number times in all, with the warmup counted as one of them.
    """
    t0 = time.perf_counter()
    f()
    first = time.perf_counter() - t0
    if first >= 0.1:
        if min_number <= 1:
            return first
        return (first + timeit.timeit(f, number=min_number - 1)) / min_number
    number = max(min_number, math.ceil(target_secs / max(first, 1e-7)))
    # The warmup call may have been slow (cold), so recalibrate once.
    t = timeit.timeit(f, number=number)
    if t < target_secs / 2:
        number = math.ceil(number * target_secs / max(t, 1e-7))
    return min(timeit.repeat(f, number=number, repeat=3)) / number
