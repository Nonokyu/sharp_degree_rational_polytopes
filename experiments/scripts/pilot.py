"""pilot.py -- decisions of the pilot of experiments/PROTOCOL_TIMED_RUN.md (tolerance and baselines), by the rules fixed there.
Inputs: experiments/results/pilot/phaseB3.txt (calibrate.py) and experiments/results/pilot/c<core>/windows.jsonl,
control.log (phase A).
  baseline of core c at n: median of the 9 sentinels of the first accepted group of n cores containing c;
  per-n baselines if |b(n = 1) - b(n = 4)| / b(n = 4) > 2 % on any core, else b(n = 4) for every n;
  tolerance: 5 % if >= 95 % of the phase-A sentinels lie within +-5 % of the baseline of their core (at the number of
  cores of the run in a window when the window opened, from control.log, if per-n baselines are used), else the
  smallest of 7.5 % and 10 % with >= 95 %, else 10 %.
Writes experiments/results/pilot/decision.json. Usage (project root): python3 -I experiments/scripts/pilot.py [47 44 41 38]"""
import json, os, re, statistics, sys

R = "experiments/results/pilot"
cores = [int(c) for c in sys.argv[1:]] or [47, 44, 41, 38]
runs = {}
for l in open(os.path.join(R, "phaseB3.txt")):
    m = re.match(r"n=(\d) core (\d+): sentinel median ([\d.]+), all (.*)$", l.strip())
    if m:
        runs.setdefault((int(m.group(2)), int(m.group(1))), [float(v) for v in m.group(4).split()])
bn = {c: {n: statistics.median(runs[(c, n)]) for n in (1, 2, 3, 4)} for c in cores}
base = {c: bn[c][4] for c in cores}
base1 = {c: bn[c][1] for c in cores}
diff = {c: (base1[c] - base[c]) / base[c] for c in cores}
per_n = any(abs(d) > 0.02 for d in diff.values())
allr = []
nsent = {}
for c in cores:
    nwin = {}
    for l in open(os.path.join(R, "c%d" % c, "control.log")):
        m = re.search(r"window (\d+) opened; .* cores of this run in a window (\d+)", l)
        if m:
            nwin[int(m.group(1))] = int(m.group(2))
    k = 0
    for l in open(os.path.join(R, "c%d" % c, "windows.jsonl")):
        x = json.loads(l)
        if x.get("sentinel"):
            b = bn[c][min(4, max(1, nwin[x["window"]]))] if per_n else base[c]
            allr.append(x["sentinel"] / b)
            k += 1
    nsent[c] = k
share = {t: sum(abs(r - 1) <= t for r in allr) / len(allr) for t in (0.05, 0.075, 0.10)}
tol = next((t for t in (0.05, 0.075, 0.10) if share[t] >= 0.95), 0.10)
out = {"baselines_by_n": bn, "runs_by_n": {c: {n: runs[(c, n)] for n in (1, 2, 3, 4)} for c in cores},
       "rel_diff_n1_n4": diff, "per_n_baselines": per_n, "phaseA_sentinels": nsent,
       "phaseA_ratio_range": [min(allr), max(allr)], "share_within": share, "tolerance": tol}
json.dump(out, open(os.path.join(R, "decision.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
