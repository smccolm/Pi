"""Run y-cruncher's Zen 4 binary and read the completed hexadecimal dyadic."""
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile
import time

from expression import HERE, generate

sys.path[:0] = [str(HERE.parent / "chudnovsky"), str(HERE.parent)]
from external import contain_children
from flint import arb, ctx

BASE = HERE.parent / "chudnovsky/y-results/configuration.json"
EXE = Path(json.loads(BASE.read_bytes())["plan"]["exe"])
RATES = {"Campbell": 153.874, "Chudnovsky": 14.18165}


def calculate(name, terms, width, places, stage, log):
    stage.mkdir()
    cfg = stage / "finite.cfg"
    cfg.write_text(generate(name, terms, width), encoding="ascii")
    cmd = [str(EXE), "pause:0", "skip-warnings", "custom", "custom:" + str(cfg),
           f"-hex:{places}", "-o", str(stage), "-od:1", "-compress:0", "-verify:0", "-mode:ram"]
    with log.open("wb") as stream:
        result = subprocess.run(cmd, cwd=stage, stdin=subprocess.DEVNULL, stdout=stream,
                                stderr=subprocess.STDOUT, creationflags=subprocess.CREATE_NO_WINDOW)
    digit_file = stage / f"Pi - Hex - {name}Finite.txt"
    if result.returncode or not digit_file.is_file():
        raise RuntimeError(log.read_bytes()[-1800:].decode("ascii", "replace"))
    with log.open("rb") as stream:
        if b"Algorithm:  " + name.encode() + b" finite expression" not in stream.read(6500):
            raise ValueError("Unrecognized algorithm in " + str(log))
    digits = digit_file.read_bytes()
    if not digits.startswith(b"3.") or len(digits) != places + 2:
        raise ValueError("Incomplete hexadecimal checkpoint")
    mantissa = (3 << (4*places)) + int(digits[2:], 16)
    with ctx.workprec(4*places + 12):
        return arb((mantissa, -4*places))


def checkpoints(name, plan, mode):
    job = contain_children()
    index = 0
    schedule = plan["schedule"]
    while job:
        n = schedule[index] if index < len(schedule) else n + plan["stride"]
        places = math.ceil((n * RATES[name] + 20) / math.log10(16))
        value = calculate(name, n, plan["width"], places, Path(plan["scratch"]) / str(index),
                          Path(plan["logs"]) / f"{index}.txt")
        yield value, n, math.ceil(places * math.log10(16)), places
        index += 1


def probe(name, terms, width, check):
    from formula import direct
    places = math.ceil((terms * RATES[name] + (260 if check else 20)) / math.log10(16))
    with tempfile.TemporaryDirectory(dir=HERE) as tmp:
        start = time.perf_counter()
        result = calculate(name, terms, width, places, Path(tmp) / "stage", Path(tmp) / "log.txt")
        elapsed = time.perf_counter() - start
        if check:
            with ctx.workprec(places*4 + 1000):
                if name == "Campbell":
                    expected = direct(terms)
                else:
                    coefficient = arb(1)
                    total = arb(13591409)
                    for k in range(1, terms):
                        coefficient *= -arb((6*k-5)*(2*k-1)*(6*k-1))/(72*k**3*53360**3)
                        total += coefficient * (13591409 + 545140134*k)
                    expected = 426880*arb(10005).sqrt()/total
                # y-cruncher writes a chopped hex expansion. Full finite
                # agreement well beyond the first digit that differs from pi.
                assert abs(expected-result) < arb(2)**(1-4*places), (name, terms, expected-result)
                assert abs(result-arb.pi()) > arb(2)**(20-4*places)
    print(name, terms, width, places, round(elapsed, 4), flush=True)
    return elapsed


if __name__ == "__main__":
    import argparse
    p = argparse.ArgumentParser()
    p.add_argument("name", choices=RATES)
    p.add_argument("width", type=int)
    p.add_argument("terms", type=int, nargs="+")
    p.add_argument("--check", action="store_true")
    args = p.parse_args()
    for n in args.terms:
        probe(args.name, n, args.width, args.check)
