#!/usr/bin/env python3
"""Sweep GPU distance parameters for a sketch database.

Examples:
  python3 scripts/benchmark_gpu.py 1m
  python3 scripts/benchmark_gpu.py 1m --gpu-ids 0:3 --gpu-counts 1:4 --repeats 4
  python3 scripts/benchmark_gpu.py /data/large_db \
      --batch-sizes 2500,5000,10000 --gpu-counts 1:3 --gpu-ids 0:3 \
      --max-in-flight-tiles 2,4,8 --threads 16 --repeats 3 \
      --output results.csv

Integer lists accept comma-separated values and inclusive ranges, for example
``1,3:5`` expands to ``1,3,4,5``. The sweep runs one phase per GPU count.
Each phase partitions ``--gpu-ids`` into disjoint groups in the given order.
With four IDs, a two-GPU phase runs two jobs at once. A three-GPU phase runs
one job and leaves the fourth GPU idle. List exactly as many IDs as a phase
uses per run for serial timing. ``--threads`` applies to each subprocess,
and concurrent jobs share host resources such as CPU and PCIe bandwidth.
Measured repeats of a combination can run concurrently on different GPU
groups, including groups with different GPU models. Each group warms up a
combination before measuring it for the first time. The CSV's ``phase`` and
``gpu_ids`` columns identify warm-ups, measurements, and their assigned GPUs.
GNU /usr/bin/time records peak host resident memory in KiB in ``max_rss_kib``
for each run. Use a fresh output file when switching from the old CSV format.
"""

import argparse
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
import csv
from datetime import datetime, timezone
import itertools
from pathlib import Path
import shlex
import subprocess
from tempfile import NamedTemporaryFile
import time


def integer_values(value):
    """Parse comma-separated integers and inclusive ranges"""
    values = []
    try:
        for item in value.split(","):
            parts = [int(part) for part in item.split(":")]
            if len(parts) == 1:
                values.append(parts[0])
                continue
            if len(parts) not in (2, 3):
                raise ValueError
            start, stop = parts[:2]
            step = parts[2] if len(parts) == 3 else (1 if stop >= start else -1)
            if step == 0 or (stop - start) * step < 0:
                raise ValueError
            values.extend(range(start, stop + (1 if step > 0 else -1), step))
    except ValueError as error:
        raise argparse.ArgumentTypeError(
            "expected comma-separated integers or inclusive ranges (start:stop[:step])"
        ) from error
    return values


def positive_integer_values(value):
    """Parse a list of strictly positive integers"""
    values = integer_values(value)
    if any(number < 1 for number in values):
        raise argparse.ArgumentTypeError("values must be positive")
    return values


def run_repeat(args, repo, binary, database, gpu_group, combination, repeat, warmups):
    """Record warm-ups and one measured repeat, timing the whole CLI process"""
    batch, in_flight, threads, kmer, knn = combination
    gpu_ids = ",".join(map(str, gpu_group))
    command = [
        str(binary), "dist", "-k", str(kmer), "-v",
        "--max-sketch-batch", str(batch),
        "--max-in-flight-tiles", str(in_flight),
        "--threads", str(threads), "--knn", str(knn), "--gpu", gpu_ids,
    ]
    if args.distance == "ani":
        command.append("--ani")
    command.append(str(database))
    command_text = shlex.join(command)

    rows = []
    phases = (("warmup", range(1, warmups + 1), warmups), ("measure", (repeat,), args.repeats))
    for phase, iterations, count in phases:
        for iteration in iterations:
            print(f"{phase} {iteration}/{count}: {command_text}", flush=True)
            timestamp = datetime.now(timezone.utc).isoformat(timespec="seconds")
            with NamedTemporaryFile() as rss_file:
                timed_command = ["/usr/bin/time", "-q", "-f", "%M", "-o", rss_file.name, "--", *command]
                started = time.perf_counter()
                result = subprocess.run(timed_command, cwd=repo, stdout=subprocess.DEVNULL)
                elapsed = time.perf_counter() - started
                max_rss_kib = int(rss_file.read())
            rows.append({
                "timestamp_utc": timestamp,
                "database": database,
                "phase": phase,
                "iteration": iteration,
                "gpu_count": len(gpu_group),
                "gpu_ids": gpu_ids,
                "max_sketch_batch": batch,
                "max_in_flight_tiles": in_flight,
                "threads": threads,
                "kmer": kmer,
                "knn": knn,
                "distance": args.distance,
                "elapsed_seconds": f"{elapsed:.6f}",
                "exit_code": result.returncode,
                "command": command_text,
                "max_rss_kib": max_rss_kib,
            })
            print(f"GPUs {gpu_ids}: exit={result.returncode}, elapsed={elapsed:.3f}s", flush=True)
    return rows


def run_gpu_count(args, repo, binary, database, gpu_count):
    """Yield timing rows as disjoint GPU groups finish their jobs"""
    gpu_groups = [
        tuple(args.gpu_ids[start:start + gpu_count])
        for start in range(0, len(args.gpu_ids) - gpu_count + 1, gpu_count)
    ]
    combinations = itertools.product(
        args.batch_sizes, args.max_in_flight_tiles, args.threads, args.kmers, args.knn,
    )
    jobs = (
        (index, combination, repeat)
        for index, combination in enumerate(combinations)
        for repeat in range(1, args.repeats + 1)
    )
    print(f"{gpu_count} GPUs per run, {len(gpu_groups)} GPU groups", flush=True)
    with ThreadPoolExecutor(max_workers=len(gpu_groups)) as executor:
        pending = {}
        last_combination = {}

        def submit_next(group):
            job = next(jobs, None)
            if job is None:
                return
            index, combination, repeat = job
            # Jobs for a combination are contiguous, so a group only needs
            # to remember the last combination it ran in this phase.
            warmups = args.warmups if last_combination.get(group) != index else 0
            last_combination[group] = index
            future = executor.submit(
                run_repeat, args, repo, binary, database, group, combination, repeat, warmups,
            )
            pending[future] = group

        for group in gpu_groups:
            submit_next(group)
        while pending:
            completed, _ = wait(pending, return_when=FIRST_COMPLETED)
            for future in completed:
                group = pending.pop(future)
                yield future.result()
                submit_next(group)


def main():
    """Run the parameter sweep and write its timing rows to CSV"""
    repo = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("database", help="sketch database prefix or path")
    parser.add_argument(
        "--binary", type=Path, default=repo / "target/release/sketchlib",
        help="path to the sketchlib executable",
    )
    parser.add_argument(
        "--batch-sizes", type=positive_integer_values, default="5000",
        help="sketch batch sizes to sweep; accept comma-separated values and inclusive ranges",
    )
    parser.add_argument(
        "--gpu-counts", type=positive_integer_values, default="1",
        help="GPUs per run to sweep in separate phases; each phase uses disjoint groups from --gpu-ids",
    )
    parser.add_argument(
        "--gpu-ids", type=integer_values, default="0",
        help="CUDA device pool for concurrent runs, in order; accepts comma-separated values and inclusive ranges",
    )
    parser.add_argument(
        "--max-in-flight-tiles", type=positive_integer_values, default="4",
        help="maximum in-flight tiles per GPU to sweep; accepts comma-separated values and inclusive ranges",
    )
    parser.add_argument(
        "--threads", type=positive_integer_values, default="16",
        help="CPU threads per subprocess to sweep; accepts comma-separated values and inclusive ranges",
    )
    parser.add_argument(
        "--kmers", type=positive_integer_values, default="31",
        help="k-mer sizes to sweep; accepts comma-separated values and inclusive ranges",
    )
    parser.add_argument(
        "--knn", type=positive_integer_values, default="50",
        help="nearest-neighbour counts to sweep; accepts comma-separated values and inclusive ranges",
    )
    parser.add_argument(
        "--distance", choices=("ani", "jaccard"), default="ani",
        help="distance measure to use",
    )
    parser.add_argument(
        "--warmups", type=int, default=1,
        help="unscored warm-up runs per participating GPU group and parameter combination",
    )
    parser.add_argument(
        "--repeats", type=int, default=3,
        help="total measured runs per parameter combination and GPU count, across all GPU groups",
    )
    parser.add_argument(
        "--output", type=Path, default=Path("gpu_benchmark.csv"),
        help="CSV results file; new runs are appended",
    )
    args = parser.parse_args()

    if args.warmups < 0 or args.repeats < 1:
        parser.error("--warmups must be non-negative and --repeats must be at least 1")
    if any(device < 0 for device in args.gpu_ids):
        parser.error("GPU IDs must be non-negative")
    if len(set(args.gpu_ids)) != len(args.gpu_ids):
        parser.error("--gpu-ids must not contain duplicates")
    if max(args.gpu_counts) > len(args.gpu_ids):
        parser.error("--gpu-ids must list at least as many devices as the largest --gpu-counts value")

    database = Path(args.database).expanduser().resolve()
    binary = args.binary.expanduser().resolve()
    output = args.output.expanduser()
    output.parent.mkdir(parents=True, exist_ok=True)

    fields = [
        "timestamp_utc", "database", "phase", "iteration", "gpu_count",
        "gpu_ids", "max_sketch_batch", "max_in_flight_tiles", "threads",
        "kmer", "knn", "distance", "elapsed_seconds", "exit_code", "command",
        "max_rss_kib",
    ]
    write_header = not output.exists() or output.stat().st_size == 0

    with output.open("a", newline="") as result_file:
        writer = csv.DictWriter(result_file, fieldnames=fields)
        if write_header:
            writer.writeheader()

        for gpu_count in args.gpu_counts:
            for rows in run_gpu_count(args, repo, binary, database, gpu_count):
                writer.writerows(rows)
                result_file.flush()

    print(f"Results appended to {output}")


if __name__ == "__main__":
    main()
