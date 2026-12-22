"""Time and memory of runs of algnov: measure.py PROGRAM OUT [STEM,STEM,... [MAX_S [R [THREADS]]]]

Runs one after the other, by default the stems 50, 60, ..., 150 with s <= 40, R = 14 and 16 threads. OUT must not exist. Runs that take less
than REPEAT_BELOW seconds are done REPEATS times. OUT/runs.csv has one row per run, written when it ends:

  stem, max_s, r, threads, repeat   what was run
  wall_s, user_s, system_s          time; the last two are summed over the threads
  peak_kib                          largest resident memory
  other_cpu_s                       processor time of all other programs during the run
  other_cores                       the same divided by wall_s: how many cores they kept busy on average
  load_before                       the load average over one minute before the run
  table_sha256                      of the table of the run

OUT/about.txt describes the program and the machine, OUT/STEM-REPEAT.log is what the program printed (one line per step), and OUT/STEM.csv its table.
All tables of one stem must be equal, and those with s <= 40 and R = 14 must be what data/algnov-150.csv has in these stems."""

import csv
import hashlib
import os
import platform
import subprocess
import sys
import time
from pathlib import Path

REPEAT_BELOW, REPEATS = 60, 5
DATA = Path(__file__).resolve().parent.parent / "data/algnov-150.csv"


def busy():
    """Seconds of processor time used by the whole machine since it was started."""
    user, nice, system, _, _, irq, softirq, *_ = map(int, Path("/proc/stat").read_text().split("\n")[0].split()[1:])
    return (user + nice + system + irq + softirq) / os.sysconf("SC_CLK_TCK")


def rows(path, stem):
    with open(path) as f:
        return sorted(tuple(r.values()) for r in csv.DictReader(f) if int(r["stem"]) <= stem)


def about(program, threads):
    here = DATA.parent.parent
    git = subprocess.run(["git", "-C", here, "describe", "--always", "--dirty"], capture_output=True, text=True)
    info = Path("/proc/cpuinfo").read_text().split("\n")
    memory = Path("/proc/meminfo").read_text().split("\n")[0].split()[1]
    return "\n".join([
        f"commit {git.stdout.strip() or 'unknown'}",
        f"program sha256 {hashlib.sha256(Path(program).read_bytes()).hexdigest()}",
        f"processor {next(x.split(': ')[1] for x in info if x.startswith('model name'))}, {os.cpu_count()} threads, {threads} used",
        f"memory {int(memory) / 2**20:.1f} GiB",
        f"system {platform.system()} {platform.release()}",
        f"started {time.strftime('%Y-%m-%d %H:%M:%S %z')}",
        "",
    ])


def main():
    program, out, *rest = sys.argv[1:]
    stems, max_s, r, threads = (rest + [",".join(map(str, range(50, 151, 10))), "40", "14", "16"][len(rest) :])
    out = Path(out)
    out.mkdir()
    (out / "about.txt").write_text(about(program, threads))
    with open(out / "runs.csv", "w") as f:
        f.write("stem,max_s,r,threads,repeat,wall_s,user_s,system_s,peak_kib,other_cpu_s,other_cores,load_before,table_sha256\n")
        for stem in map(int, stems.split(",")):
            first, repeat, repeats = None, 1, 1
            while repeat <= repeats:
                table, load = out / f"{stem}.csv", os.getloadavg()[0]
                with open(out / f"{stem}-{repeat}.log", "w") as log:
                    before, start = busy(), time.monotonic()
                    run = subprocess.Popen(
                        [program, str(stem), max_s, r, table],
                        stdout=log, stderr=log, env={**os.environ, "RAYON_NUM_THREADS": threads},
                    )  # fmt: skip
                    _, status, usage = os.wait4(run.pid, 0)
                    wall, all_programs = time.monotonic() - start, busy() - before
                run.returncode = os.waitstatus_to_exitcode(status)
                if run.returncode:
                    sys.exit(f"stem {stem} ended with {run.returncode}, see {log.name}")
                other = max(0, all_programs - usage.ru_utime - usage.ru_stime)
                digest = hashlib.sha256(table.read_bytes()).hexdigest()
                f.write(
                    f"{stem},{max_s},{r},{threads},{repeat},{wall:.2f},{usage.ru_utime:.2f},{usage.ru_stime:.2f},{usage.ru_maxrss},"
                    f"{other:.1f},{other / wall:.2f},{load:.2f},{digest}\n"
                )
                f.flush()
                print(f"stem {stem}, run {repeat}: {wall:.1f} s, {usage.ru_maxrss / 2**20:.2f} GiB, others {other / wall:.2f} cores", flush=True)
                if first is None:
                    first = digest
                    if wall < REPEAT_BELOW:
                        repeats = REPEATS
                    if (max_s, r) == ("40", "14") and stem <= 150:
                        assert rows(table, stem) == rows(DATA, stem), f"the table for stem {stem} is wrong"
                assert digest == first, f"two different tables for stem {stem}"
                repeat += 1


if __name__ == "__main__":
    main()
