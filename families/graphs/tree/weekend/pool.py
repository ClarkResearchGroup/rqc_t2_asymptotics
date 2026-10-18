#!/usr/bin/env python3
"""Memory- and deadline-aware task pool for the group computer.
   python pool.py gc_tasks.jsonl      (run from ~/rqc_t2; resumable: tasks whose result JSON exists are skipped)
Control file weekend/pool_ctl.json {"maxp":24,"memcap_gb":190} is re-read every loop (edit to throttle).
Tasks are tried in file order; a task is skipped for now if it does not fit memory/proc limits, and dropped
(logged SKIPPED) if its estimated wall would pass the deadline. At DEADLINE-10min running children get SIGTERM."""
import json, os, subprocess, sys, time, signal, datetime
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..', '..'))
RES = os.path.join(ROOT, 'families', 'graphs', 'tree', 'results', 'weekend')
DEADLINE = datetime.datetime(2026, 10, 19, 13, 0, 0, tzinfo=datetime.timezone.utc).timestamp()   # Mon 08:00 CDT
PY = os.path.expanduser('~/miniconda3/envs/qaravan-env/bin/python')
env = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1', NUMBA_NUM_THREADS='1',
           NUMBA_CACHE_DIR=os.path.expanduser('~/rqc_t2/numba_cache'))
tasks = [json.loads(l) for l in open(sys.argv[1]) if l.strip()]
running = {}      # name -> (Popen, task, t_start)
dropped = set()
fails = {}
def already_running(t):
    # a restarted pool must not duplicate jobs started by a previous pool
    sig = ' '.join(t['args'])
    try:
        out = subprocess.run(['pgrep', '-af', 'weekend_run.py ' + sig + '$'], capture_output=True, text=True).stdout
    except Exception:
        return False
    return any('pgrep' not in l and l.strip() for l in out.splitlines())
def log(*a): print(time.strftime('%m-%d %H:%M:%S', time.gmtime()), 'UTC', *a, flush=True)
def hwm_gb(pid):
    try:
        for l in open(f'/proc/{pid}/status'):
            if l.startswith('VmRSS'): return int(l.split()[1])/1e6
    except OSError: pass
    return 0.0
while True:
    ctl = json.load(open(os.path.join(HERE, 'pool_ctl.json')))
    now = time.time()
    for name, (p, t, t0) in list(running.items()):
        if p.poll() is not None:
            log('FINISHED' if p.returncode == 0 else f'FAILED rc={p.returncode}', name, f'{now-t0:.0f}s (est {t["wall"]:.0f}s)')
            if p.returncode != 0:
                fails[name] = fails.get(name, 0) + 1
                if fails[name] >= 2:
                    log('GIVING UP on', name); dropped.add(name)
                else:
                    t['_retry_after'] = now + 600
            del running[name]
    if now > DEADLINE - 600:
        for name, (p, t, t0) in running.items():
            log('DEADLINE: SIGTERM', name); p.terminate()
        log('deadline reached, exiting'); break
    mem_used = sum(max(t['mem'], hwm_gb(p.pid)) for p, t, _ in running.values())
    # memguard (loop_expansion) caps the TOTAL RSS of every qaravan-env / rcc_sync python at 75 GB, so count
    # processes this pool did not launch too (orphans of an earlier pool, the brickwork pool).
    ours = {p.pid for p, _, _ in running.values()} | {os.getpid()}
    for d in os.listdir('/proc'):
        if not d.isdigit() or int(d) in ours: continue
        try: cmd = open(f'/proc/{d}/cmdline', 'rb').read().decode(errors='ignore')
        except OSError: continue
        if 'qaravan-env/bin/python' in cmd or 'rcc_sync' in cmd: mem_used += hwm_gb(int(d))
    pending = [t for t in tasks if t['name'] not in running and t['name'] not in dropped
               and not os.path.exists(os.path.join(RES, t['out']))
               and not os.path.exists(os.path.join(RES, 'failed_' + t['name']))]
    ran_names = {t['name'] for t in tasks if os.path.exists(os.path.join(RES, t['out']))}
    if not pending and not running:
        log('all tasks finished'); break
    for t in pending:
        if len(running) >= ctl['maxp']: break
        if now + t['wall'] > DEADLINE - 900:
            log('SKIPPED (would pass deadline)', t['name'], f'est {t["wall"]/3600:.1f}h'); dropped.add(t['name']); continue
        if mem_used + t['mem'] > ctl['memcap_gb']: continue
        if t.get('_retry_after', 0) > now: continue
        if already_running(t): continue
        avail = [int(l.split()[1]) for l in open('/proc/meminfo') if l.startswith('MemAvailable')][0]/1e6
        if avail < t['mem']*2 + 40: continue
        cmd = ['nice', '-n', '10', PY, os.path.join(ROOT, 'families/graphs/tree/weekend_run.py')] + t['args']
        lf = open(os.path.join(ROOT, 'logs', t['name'] + '.log'), 'a')
        p = subprocess.Popen(cmd, stdout=lf, stderr=subprocess.STDOUT, env=env, cwd=ROOT, stdin=subprocess.DEVNULL)
        running[t['name']] = (p, t, time.time()); mem_used += t['mem']
        time.sleep(15)   # stagger: startup transients
        log('LAUNCH', t['name'], f'pid={p.pid} est {t["wall"]/3600:.1f}h {t["mem"]:.1f}GB; running={len(running)} mem_est={mem_used:.0f}GB')
    time.sleep(20)
