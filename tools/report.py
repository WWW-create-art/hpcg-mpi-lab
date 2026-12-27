#!/usr/bin/env python3
"""Read a native HPCG 3.1 text report. Does not run or modify the benchmark."""
import argparse
import math
from pathlib import Path

TESTS = (
    'Spectral Convergence Tests',
    "Departure from Symmetry |x'Ay-y'Ax|/(2*||x||*||A||*||y||)/epsilon",
    'Iteration Count Information',
    'Reproducibility Information',
)

def parse(path):
    fields = {}
    for line in path.read_text().splitlines():
        if '=' not in line:
            continue
        name, val = line.rsplit('=', 1)
        # Per-level records legitimately repeat and are not consumed here.
        if '::Coarse Grids::' in name:
            continue
        if name in fields:
            raise ValueError('duplicate field: ' + name)
        fields[name] = val.strip()
    if fields['version'] != '3.1':
        raise ValueError('expected a native HPCG 3.1 text report')
    for test in TESTS:
        if fields[test + '::Result'] != 'PASSED':
            raise ValueError('failed test: ' + test)
    def number(key):
        x = float(fields[key])
        if not math.isfinite(x) or x < 0:
            raise ValueError('invalid numeric field: ' + key)
        return x
    def positive(key):
        x = int(fields[key])
        if x <= 0:
            raise ValueError('non-positive field: ' + key)
        return x
    ranks = positive('Machine Summary::Distributed Processes')
    threads = positive('Machine Summary::Threads per processes')
    grid = [positive('Processor Dimensions::np' + c) for c in 'xyz']
    local = [positive('Local Domain Dimensions::n' + c) for c in 'xyz']
    if grid[0]*grid[1]*grid[2] != ranks:
        raise ValueError('process grid mismatch')
    steps = positive('Iteration Count Information::Total number of optimized iterations')
    score = number('Final Summary::HPCG result is VALID with a GFLOP/s rating of')
    def seconds(key):
        return number('Benchmark Time Summary::' + key)
    wall = seconds('Total')
    if wall <= 0 or score <= 0:
        raise ValueError('empty run')
    costs = {k: seconds(k)*1000/steps for k in ('MG','SpMV','DDOT','WAXPBY')}
    costs['Total'] = wall*1000/steps
    return ranks, threads, grid, local, steps, wall, score, costs

def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('path', type=Path, nargs='+')
    cli.add_argument('--long', action='store_true', help='also require 160x1, 4x4x10, 96^3 and >=1800 timed seconds')
    cli.add_argument('--smoke', action='store_true', help='require the included two-rank smoke-test dimensions')
    args = cli.parse_args()
    for path in args.path:
        try:
            n,t,g,d,it,wall,score,cost = parse(path)
            if args.long and ((n,t,g,d)!=(160,1,[4,4,10],[96,96,96]) or wall < 1800):
                raise ValueError('does not match the long practice configuration')
            if args.smoke and (n,t,g,d)!=(2,1,[2,1,1],[32,32,32]):
                raise ValueError('does not match the two-rank example')
        except (KeyError, ValueError, OSError) as problem:
            cli.error(f'{path}: {problem}')
        print(f'{path}: 4/4 PASSED | {n} MPI x {t} threads | grid {g} | local {d}')
        print(f'{it} iterations | {wall:g} s | {score:g} GFLOP/s | '+('short test only' if wall<1800 else '>=1800 s'))
        print('ms/iteration: ' + '  '.join(f'{k}={v:.3f}' for k,v in cost.items()))
if __name__ == '__main__':
    main()
