"""Compile both integer searches and check every certificate from scratch."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from itertools import product
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory

from endpoints import receipt, require
import input_tables

ROOT = Path(__file__).resolve().parent
PROGRAMS = ("column_search", "projector_search")
MAXIMA = {"haar": 2268, "strange": 396, "joint": 3564}


def parse(text):
    roots = {}
    for line in text.splitlines():
        label, score = line.split()
        require(label not in roots, "Duplicate direction")
        roots[label] = int(score)
    return roots


def table(scores):
    return "direction\thaar\tstrange\tjoint\n" + "".join(
        f"{r}\t{scores['haar'][r]}\t{scores['strange'][r]}\t{scores['joint'][r]}\n"
        for r in sorted(scores["haar"])
    )


def histogram(scores):
    lines = ["objective\tscore\tdiagonal_roots\tnondiagonal_roots"]
    for objective, values in scores.items():
        counts = Counter((score, label[:4]=="0000") for label,score in values.items())
        for score in sorted(set(values.values())):
            lines.append(f"{objective}\t{score}\t{counts[score,True]}\t{counts[score,False]}")
    return "\n".join(lines)+"\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=3, help="parallel C++ search processes")
    args = parser.parse_args()
    require(args.jobs > 0, "The job count must be positive.")
    compiler = shutil.which("c++")
    require(compiler is not None,"A C++17 compiler is required.")
    input_tables.check()
    require(receipt()==(ROOT/"endpoints.tsv").read_text(),"Endpoint records changed.")
    print("36 Clifford rays, 81 monomial rows, both endpoint circuits at both frequencies verified.",flush=True)
    with TemporaryDirectory() as raw:
        build = Path(raw)
        for program in PROGRAMS:
            subprocess.run([compiler,"-O3","-std=c++17",str(ROOT/(program+".cpp")),
                            "-o",str(build/program)], check=True)
        def solve(task):
            program, objective = task
            command = [str(build/program),objective]
            if program=="projector_search":
                command += [str(ROOT/"rays.txt"), str(ROOT/"columns.txt")]
            result = parse(subprocess.check_output(command,text=True))
            print(f"{program}, {objective}: {len(result)} roots", flush=True)
            return task,result
        with ThreadPoolExecutor(max_workers=args.jobs) as workers:
            outputs = dict(workers.map(solve,product(PROGRAMS,MAXIMA)))
    directions = {"".join(map(str,r)) for r in product(range(3),repeat=8)
                  if next((t for t in r if t),0)==1}
    scores = {}
    for objective, expected in MAXIMA.items():
        first,second = (outputs[p,objective] for p in PROGRAMS)
        require(set(first)==directions and len(directions)==3280, "Incomplete directions.")
        require(first==second,f"Codebases disagree on at least one {objective} direction.")
        require(max(first.values())==expected,f"Incorrect {objective} bound.")
        scores[objective] = first
        print(f"{objective}: max {expected}, {len(set(first.values()))} classes, "
              f"{sum(v==expected for v in first.values())} maximizing roots")
    require(table(scores)==(ROOT/"root-scores.tsv").read_text(), "Root certificate differs.")
    require(histogram(scores)==(ROOT/"histograms.tsv").read_text(), "Histogram differs.")
    print("All 9,840 direction/objective pairs agree between the codebases and the certificate.")


if __name__ == "__main__":
    main()
