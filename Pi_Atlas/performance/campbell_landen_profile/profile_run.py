"""Run the solver to natural exit and time phases by its live console markers."""
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import time

ROOT = Path(__file__).resolve().parent
OLD = ROOT.parent / "campbell_twenty"
sys.path.insert(0, str(OLD))
import bench20 as bench

N = 1_880_000


def profile(label, generator=None, tasks=32, smt=True):
    out = ROOT / label
    out.mkdir(exist_ok=True)
    plan = bench.read(OLD / "settings.json")["plan"]
    digits = math.ceil(N * bench.RATE) + 48
    places = math.ceil((digits + 120) / math.log10(16))
    start = time.perf_counter()
    is_chud = label == "chudnovsky"
    if is_chud:
        args = ["pi", "-algorithm:2"]
        flags = ["-noSMT", "-TD:24"]
    else:
        body, updates = generator(N, plan["method"], plan["block"])
        cfg = out / "formula.cfg"
        cfg.write_text(body, encoding="ascii")
        if label == "baseline":
            assert bench.sha(cfg) == bench.sha(OLD / "results/campbell-1880000.cfg")
        args = ["custom:" + str(cfg)]
        flags = [f"-TD:{tasks}"] + ([] if smt else ["-noSMT"])
    launch = time.perf_counter() - start
    with tempfile.TemporaryDirectory(dir=out) as scratch:
        cmd = [str(bench.engine.EXE), "pause:0", "skip-warnings", "custom", *args,
               f"-hex:{places}", "-o", scratch, "-od:1", "-compress:-1", "-verify:0",
               "-mode:ram", *flags, "-PF:taskqueue", "-MA:malloc"]
        events = []
        with subprocess.Popen(cmd, cwd=scratch, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                              stdin=subprocess.DEVNULL, creationflags=subprocess.CREATE_NO_WINDOW) as proc:
            with (out / "solver.log").open("wb") as log:
                for line in proc.stdout:
                    stamp = time.perf_counter() - start
                    log.write(line)
                    title = line.decode("ascii", "replace").strip()
                    if title:
                        events.append((stamp, title))
            if proc.wait() != 0:
                raise RuntimeError((out / "solver.log").read_text(errors="replace")[-2200:])
        joined = time.perf_counter() - start
        path, = Path(scratch).glob("* - Hex - * - 0.ycd")
        packet = bench.engine.packed(path, N, digits, 0, places)
        _, _, _, e = bench.HEADER.unpack_from(packet)
        import struct
        header = struct.pack("<q", e)
        data = memoryview(packet)[bench.HEADER.size:]
        h = hashlib.sha256(header)
        h.update(data)
        known = bench.read(OLD/"results/trial-01.json")["certificate_sha256"]
        if label == "baseline":
            assert h.hexdigest() == known
        elif label == "optimized" and h.hexdigest() != known:
            with (out/"checkpoint.bin").open("wb") as f:
                f.write(header)
                f.write(data)
    def exact(line):
        return next(t for t, s in events if s == line)
    begin = exact("Begin Computation:")
    hexd = exact("Writing Hexadecimal Digits:")
    base = exact("Base Converting:")
    dec = exact("Writing Decimal Digits:")
    boundaries = [("formula_generation", launch), ("launch_and_allocation", begin)]
    if label == "baseline":
        rad = [i for i, (_, s) in enumerate(events) if s == "Radical x^(-1/4)..."]
        assert len(rad) == updates == 9
        # Each iteration ends with three squares, then the weighted multiply.
        end = next(i for i in range(rad[-1], len(events)) if events[i][1] == "Large Multiply...")
        boundaries.extend([("algebraic_seed", events[rad[0]][0]),
                           ("quartic_recurrence", events[end+2][0]), ("terminal_and_final", hexd)])
    elif label == "optimized":
        radicals = [i for i, (_, s) in enumerate(events) if s == "Radical x^(-1/4)..."]
        assert len(radicals) == updates
        squares = [i for i in range(radicals[-1],len(events)) if events[i][1]=="Large Square..."]
        # Each denormalized step forms fourth powers of the sum and the difference.
        boundaries.extend([("algebraic_seed",events[radicals[0]][0]),
                           ("quartic_recurrence",events[squares[3]+2][0]), ("terminal_and_final",hexd)])
    elif is_chud:
        boundaries.extend([("binary_splitting", exact("Large Division...")), ("final_arithmetic", hexd)])
    else:
        boundaries.append(("formula_arithmetic", hexd))
    boundaries.extend([("write_hex", base), ("convert_decimal", dec), ("decimal_write_and_exit", joined)])
    stages = {}
    prev = 0
    for name, timestamp in boundaries:
        stages[name] = timestamp - prev
        prev = timestamp
    operations = {}
    for i, (t, s) in enumerate(events):
        if begin <= t < hexd and i+1 < len(events):
            match = re.match(r"Time:\s+([\d.]+) seconds", events[i+1][1])
            if match:
                row = operations.setdefault(s, dict(count=0, seconds=0))
                row["count"] += 1
                row["seconds"] += float(match[1])
    data = dict(profile=label, hex_places=places, working_dps=digits, stages_seconds=stages,
                time_to_hex_seconds=base, time_to_exit_seconds=joined, operations=operations,
                checkpoint_sha256=h.hexdigest(), engine_sha256=bench.sha(bench.engine.EXE))
    if not is_chud:
        data.update(terms=N, elliptic_updates=updates, tasks=tasks, smt=smt)
    bench.save(out / "profile.json", data)
    bench.save(out / "timestamps.json", events)
    print(label, stages, flush=True)
    return data


if __name__ == "__main__":
    profile("baseline", bench.generate)
    profile("chudnovsky")
