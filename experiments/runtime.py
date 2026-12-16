# Execution time and scalability profiling for tree reconstruction methods
# Warm up interpreter/caches before recording timed benchmark iterations
# Use high-resolution perf_counter to capture accurate execution durations
# Export taxon counts and elapsed times for complexity curve plotting

import time

import numpy as np

from nj_tree.neighbor_joining import neighbor_joining

def runtime(sizes=(20, 50, 100, 200, 500, 1000)):
    rng = np.random.default_rng(0)
    print("n,seconds")
    times = []
    for n in sizes:
        x = rng.random((n, 5))
        D = np.linalg.norm(x[:, None] - x[None], axis=2)
        start = time.perf_counter()
        neighbor_joining(D, [f"t{i}" for i in range(n)])
        times.append(time.perf_counter() - start)
        print(f"{n},{times[-1]:.4f}")
    slope = np.polyfit(np.log(sizes[-3:]), np.log(times[-3:]), 1)[0]
    print(f"log-log slope (largest 3 sizes): {slope:.2f}")

if __name__ == "__main__":
    runtime()
