"""Autonomous search for [n,n-5,5]_7 codes, n = 20, 21, ..., 28.

For such a code the minimum distance j of the dual code is n-8, n-7 or n-6 (the other values are excluded by
ub_7(m,m-4) = 4 for 9 <= m <= 27 and ub_7(n,5) <= n-6), and the words vanishing on the support of a dual word of
weight j form the unique MDS code [8,4,5]_7, [7,3,5]_7 or [6,2,5]_7. For each n all cases and orbits are searched
with amdsc (MAXSOL=1, 5 processes). A solution is verified with amds.py (VERIFY) and with mw.py (MacWilliams);
then the remaining processes for this n are stopped and n+1 is treated. If no case has a solution, there is no
[n,n-5,5]_7 code (and hence none for larger n), and the driver stops. Progress in STATUS.txt."""
import json, os, subprocess, time, re

os.chdir(os.path.dirname(os.path.abspath(__file__)))
D = {8: [[0,0,0,1],[0,0,1,0],[0,1,0,0],[1,0,0,0],[1,1,1,1],[1,2,3,4],[1,5,6,2],[1,6,5,3]],
     7: [[1, i, i * i % 7] for i in range(7)],
     6: [[1, i] for i in range(6)]}
os.makedirs('runs', exist_ok=True)

def status(msg):
    with open('STATUS.txt', 'a') as f: f.write(time.strftime('%Y-%m-%d %H:%M:%S ') + msg + '\n')

def verify(case, syn):
    out = subprocess.run(['python3', 'amds.py', case, '0', '0'], env=dict(os.environ, VERIFY=syn),
                         capture_output=True, text=True).stdout.strip().split('\n')[-1]
    rows = re.findall(r"'([0-6]+)'", out)
    mw = subprocess.run(['python3', 'mw.py', '7'] + rows, capture_output=True, text=True).stdout.strip()
    return out, mw

for n in range(20, 29):
    tasks = []
    for m_ in (8, 7, 6):
        j = n - m_
        case = f'runs/n{n}_j{j}.json'
        json.dump(dict(p=7, t=j, DT=5, PTS=D[m_]), open(case, 'w'))
        dat = case.replace('.json', '.dat')
        subprocess.run(['python3', 'amds.py', case, '0', '0'], env=dict(os.environ, EXPORT=dat), check=True,
                       capture_output=True)
        nreps = int(open(dat).read().split('\n')[1].split()[0])
        tasks += [(case, dat, r) for r in range(nreps)]
    status(f'n={n}: {len(tasks)} tasks (cases j = {n - 8}, {n - 7}, {n - 6})')
    running = []; found = None; done = 0
    while (tasks or running) and not found:
        while tasks and len(running) < 5:
            case, dat, r = tasks.pop(0)
            log = dat.replace('.dat', f'_{r}.log')
            pr = subprocess.Popen(['./amdsc', dat, str(r), str(r + 1)], stdout=open(log, 'w'), stderr=subprocess.STDOUT,
                                  env=dict(os.environ, MAXSOL='1'))
            running.append((pr, case, log))
        time.sleep(10)
        for pr, case, log in list(running):
            txt = open(log).read()
            m = re.search(r'^SOLUTION (.*)$', txt, re.M)
            if m:
                found = (case, m.group(1), log)
            if pr.poll() is not None:
                running.remove((pr, case, log)); done += 1
                if not found and 'total solutions' not in open(log).read():
                    status(f'n={n}: {log} ended without its final line (exit code {pr.returncode}), stop')
                    raise SystemExit(1)
    if found:
        for pr, _, _ in running:
            pr.terminate()
        for pr, _, _ in running:
            pr.wait()
        case, syn, log = found
        out, mw = verify(case, syn)
        status(f'n={n}: FOUND in {log}: syndromes {syn}')
        status(f'n={n}: amds.py: {out}')
        status(f'n={n}: mw.py: {mw}')
        if f'[{n},{n - 5},5]_7' not in out or 'd = 5' not in mw:
            status(f'n={n}: VERIFICATION FAILED, stop'); break
    else:
        status(f'n={n}: no solution in any case and orbit ({done} tasks): there is no [{n},{n - 5},5]_7 code')
        break
status('driver finished')
