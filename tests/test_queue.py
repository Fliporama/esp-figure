"""scripts/run_queue.py: a failing command doesn't stop the queue, finished ones are skipped on the next run, failed ones
are repeated, and a SMILES with brackets, # and quotes reaches esp_figure unchanged. No QM, seconds."""
import subprocess, sys, tempfile
from pathlib import Path
from _root import ROOT

with tempfile.TemporaryDirectory() as tmp:
    jobs = Path(tmp) / "jobs.txt"
    jobs.write_text("# comment\n\nrender -h\nrender nosuchrun\n"
                    "calc C(#N)C --name 'a b' --charge x\nesp-figure panel -h\ncalc \"C --name x\n")
    go = lambda: subprocess.run([sys.executable, str(ROOT / "scripts/run_queue.py"), str(jobs)], cwd=tmp,
                                capture_output=True, text=True)
    r = go()
    assert r.returncode == 1 and "failed lines: 4, 5, 7" in r.stdout, r.stdout + r.stderr
    done = Path(f"{jobs}.done").read_text().splitlines()
    assert done == ["render -h", "esp-figure panel -h"], done
    log = Path(f"{jobs}.logs") / "005.log"
    assert "--charge: invalid int value" in log.read_text(), log.read_text()   # so 'C(#N)C' was parsed as one argument
    r = go()
    assert "skip 3" in r.stdout and "skip 6" in r.stdout and "start 4" in r.stdout and "start 3" not in r.stdout, r.stdout
print("ok")
