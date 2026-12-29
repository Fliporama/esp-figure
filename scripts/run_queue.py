#!/usr/bin/env python3
"""Run a list of esp_figure commands one after another.

  python scripts/run_queue.py jobs.txt

jobs.txt: one command per line, as you would type it (quote the SMILES); blank lines and lines starting with # are ignored:
  calc O --name water
  render water
Results go to runs/ in the current folder, one log per command to jobs.txt.logs/. Finished commands are listed in
jobs.txt.done and skipped next time (delete a line there to run it again). A failure doesn't stop the queue; failed and
interrupted commands run again when the queue is restarted. Exit 0 if nothing failed."""
import fcntl, re, shlex, subprocess, sys, time
from pathlib import Path

ESP = Path(__file__).resolve().parent.parent / "esp_figure.py"
if len(sys.argv) != 2 or sys.argv[1].startswith("-"):
    sys.exit(__doc__)
jobs = Path(sys.argv[1])
if not jobs.is_file():
    sys.exit(f"no such file: {jobs}")
logs = Path(f"{jobs}.logs")
logs.mkdir(exist_ok=True)
done = open(f"{jobs}.done", "a+", encoding="utf-8")
try:
    fcntl.flock(done, fcntl.LOCK_EX | fcntl.LOCK_NB)   # two queues on one list would run every job twice
except OSError:
    sys.exit(f"{jobs} is already being run")
done.seek(0)
finished = set(done.read().splitlines())
failed = []
for n, line in enumerate(jobs.read_text(encoding="utf-8").splitlines(), 1):
    line = line.strip()
    if not line or line.startswith("#"):
        continue
    if line in finished:
        print(f"skip {n}: {line}", flush=True)
        continue
    log, t0 = logs / f"{n:03d}.log", time.time()
    print(f"{time.strftime('%Y-%m-%d %H:%M')} start {n}: {line}", flush=True)
    with log.open("a", encoding="utf-8") as f:
        f.write(f"### {time.strftime('%Y-%m-%d %H:%M')} {line}\n")
        f.flush()
        try:   # shlex, not a shell: brackets and # in a SMILES are safe even unquoted, backslashes only in quotes
            args = shlex.split(re.sub(r"^(python3? )?(\S*/)?(esp_figure\.py|esp-figure) ", "", line))
            rc = subprocess.run([sys.executable, str(ESP), *args], stdin=subprocess.DEVNULL, stdout=f, stderr=f).returncode
        except ValueError as e:
            f.write(f"can't read this line: {e}\n")
            rc = 1
    print(f"  {'ok' if rc == 0 else f'FAILED (exit {rc}), see {log}'} ({time.time() - t0:.0f} s)", flush=True)
    if rc:
        failed.append(n)
    else:
        done.write(line + "\n")
        done.flush()
        finished.add(line)
print("queue finished" + (f"; failed lines: {', '.join(map(str, failed))}" if failed else ", no failures"))
sys.exit(1 if failed else 0)
