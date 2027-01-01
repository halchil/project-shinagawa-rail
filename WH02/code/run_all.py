"""全計算を並列に実行し、記録を results/run_log.txt に残す。使い方: python code/run_all.py [--refs]"""
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

H = Path(__file__).parent
PY = [sys.executable, "-X", "utf8"]


def run(cmd):
    t = time.time()
    r = subprocess.run(PY + cmd, cwd=H.parent, capture_output=True, text=True, encoding="utf-8")
    return f"$ python {' '.join(cmd)}  (終了コード {r.returncode}, {time.time() - t:.0f} 秒)\n{(r.stdout + r.stderr).strip()[-1500:]}\n", r.returncode


first = [["code/model_a.py"], ["code/model_b.py"], ["code/model_c.py"], ["code/model_c2.py"], ["code/sim_a.py"]]
if "--refs" in sys.argv:
    first.append(["code/verify_refs.py"])
with ThreadPoolExecutor(6) as ex:
    log = list(ex.map(run, first))
log.append(run(["code/compare.py"]))
with ThreadPoolExecutor(2) as ex:
    log += ex.map(run, [["code/figures.py"], ["-m", "pytest", "-q", "-n", "8", "-p", "no:cacheprovider"]])
(H.parent / "results/run_log.txt").write_text("\n".join(x[0] for x in log), encoding="utf-8")
print("\n".join(x[0].splitlines()[0] for x in log))
print(log[-1][0][-200:])
sys.exit(max(abs(x[1]) for x in log))
