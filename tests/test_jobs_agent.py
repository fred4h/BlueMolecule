#!/usr/bin/env python3
"""extensions/jobs-server/bluemolecule-jobs.py, the job service of BlueMolecule's Jobs window, run here with stand-ins for ORCA,
Gaussian, pmemd.cuda and gmx (small shell scripts that write output the way the programs do, a little at a time).

Covers: the token and CORS, programs found after their setup lines, ORCA and Gaussian jobs from an input, Amber and
GROMACS jobs from command lines with uploaded files (in pieces), a program added in config.json (xtb), progress, the
GPU taking one job at a time, cancel, run again, delete, downloads in pieces, refused commands and names, a job that
keeps running while the service restarts (it is found again), one that ends while the service is stopped, and HTTPS
of the service's own (when openssl is here to make a certificate). Usage: python3 tests/test_jobs_agent.py
"""
import json
import os
import shutil
import signal
import socket
import subprocess
import sys
import tempfile
import time
import urllib.error
import urllib.request

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
AGENT = os.path.join(ROOT, 'extensions', 'jobs-server', 'bluemolecule-jobs.py')
FIX = os.path.join(ROOT, 'tests', 'fixtures')
passed = failed = 0


def check(cond, msg):
    global passed, failed
    if cond:
        passed += 1
    else:
        failed += 1
        print('  FAIL:', msg)


FAKES = {
    # ORCA: the input's name in, an output a few lines at a time (or a real output, FAKE_ORCA_OUTPUT, in pieces)
    'orca': r'''#!/bin/bash
inp="$1"; [ -f "$inp" ] || { echo "no input $inp" >&2; exit 2; }
if [ -n "${FAKE_ORCA_OUTPUT:-}" ]; then
  n=$(wc -l < "$FAKE_ORCA_OUTPUT"); step=$(( n / 5 + 1 ))
  for i in 0 1 2 3 4; do sed -n "$(( i * step + 1 )),$(( (i + 1) * step ))p" "$FAKE_ORCA_OUTPUT"; sleep "${FAKE_DELAY:-0.1}"; done
  exit 0
fi
echo "                                 * O   R   C   A *"
echo "OMP_NUM_THREADS=$OMP_NUM_THREADS"
for c in 1 2 3; do
  echo "                       *        GEOMETRY OPTIMIZATION CYCLE   $c            *"
  echo "FINAL SINGLE POINT ENERGY       -76.3${c}0000000"
  sleep "${FAKE_DELAY:-0.1}"
done
echo "                             ****ORCA TERMINATED NORMALLY****"
''',
    'g16': r'''#!/bin/bash
cat > /dev/null
echo " Entering Gaussian System, scratch $GAUSS_SCRDIR"
for s in 1 2; do echo " SCF Done:  E(RB3LYP) =  -76.40${s}000000     A.U. after   10 cycles"; echo " Step number   $s out of a maximum of  100"; sleep "${FAKE_DELAY:-0.1}"; done
echo " Normal termination of Gaussian 16 at Sat Dec 26 12:00:00 2026."
''',
    'pmemd.cuda': r'''#!/bin/bash
out=mdout; while [ $# -gt 0 ]; do case "$1" in -o) out="$2"; shift;; -p|-c|-i) [ -f "$2" ] || { echo "missing $2" >&2; exit 3; }; shift;; esac; shift; done
echo "   nstlim  =    1000, dt = 0.002" > "$out"
echo "CUDA_VISIBLE_DEVICES=$CUDA_VISIBLE_DEVICES" >> "$out"
steps=${FAKE_STEPS:-4}
for i in $(seq 1 "$steps"); do
  n=$(( i * 1000 / steps ))
  echo " NSTEP = $n   TIME(PS) = $(( n * 2 / 1000 )).000  TEMP(K) =   300.10  PRESS =     0.0" >> "$out"
  sleep "${FAKE_DELAY:-0.1}"
done
echo "|         ns/day =      85.12   seconds/ns =    1015.04" >> "$out"
''',
    'pmemd': r'''#!/bin/bash
for i in $(seq 1 "${FAKE_STEPS:-4}"); do sleep "${FAKE_DELAY:-0.1}"; done
echo "   nstlim  =    1000" > md.out
''',
    'gmx': r'''#!/bin/bash
case "$1" in
  grompp) shift; while [ $# -gt 0 ]; do [ "$1" = -o ] && echo tpr > "$2"; shift; done; echo "grompp done";;
  mdrun) shift; name=md; while [ $# -gt 0 ]; do [ "$1" = -deffnm ] && name="$2"; shift; done
         [ -f "$name.tpr" ] || { echo "no $name.tpr" >&2; exit 4; }
         printf '   nsteps                         = 500\n' > "$name.log"
         for s in 250 500; do printf '           Step           Time\n            %d        %d.00000\n\n' $s $s >> "$name.log"; sleep "${FAKE_DELAY:-0.1}"; done
         printf 'Performance:       12.345        1.944\n' >> "$name.log";;
  *) echo "gmx: unknown $1" >&2; exit 1;;
esac
''',
    # a program added in config.json: command lines of its own executables
    'xtb': r'''#!/bin/bash
[ -f "$1" ] || { echo "xtb: no file $1" >&2; exit 2; }
echo "      * xtb version 6.7.0 (fake)"
echo "  :: total energy              -5.070544440612 Eh"
echo "   * finished run"
''',
}


def free_port():
    s = socket.socket()
    s.bind(('127.0.0.1', 0))
    p = s.getsockname()[1]
    s.close()
    return p


class Agent:
    def __init__(self, tmp, env, extra=None):
        self.tmp, self.env = tmp, env
        self.port = free_port()
        self.conf = os.path.join(tmp, 'config.json')
        self.scheme, self.ctx = 'http', None
        bindir = os.path.join(tmp, 'bin')
        with open(self.conf, 'w') as f:
            setup = ['export PATH=%s:$PATH' % bindir]
            conf = {'name': 'test server', 'listen': '127.0.0.1:%d' % self.port, 'jobs_dir': os.path.join(tmp, 'jobs'),
                    'token_file': os.path.join(tmp, 'token'), 'cpu_slots': 4, 'gpus': 1,
                    'programs': {'orca': {'setup': setup, 'exe': 'orca'}, 'gaussian': {'setup': setup, 'exe': 'g16'},
                                 'amber': {'setup': setup}, 'gromacs': {'setup': setup},
                                 'xtb': {'label': 'xtb (semiempirical)', 'exes': ['xtb', 'crest'], 'setup': setup},
                                 'Bad Name': {'exes': ['x']}, 'noexes': {'label': 'nothing to run'}}}
            conf.update(extra or {})
            json.dump(conf, f)
        self.proc = None

    def start(self):
        self.proc = subprocess.Popen([sys.executable, AGENT, '--config', self.conf], env=self.env,
                                     stdout=subprocess.DEVNULL, stderr=open(os.path.join(self.tmp, 'agent.log'), 'a'))
        for _ in range(100):
            try:
                socket.create_connection(('127.0.0.1', self.port), 0.2).close()
                break
            except OSError:
                time.sleep(0.05)
        self.token = open(os.path.join(self.tmp, 'token')).read().strip()

    def stop(self):
        if self.proc and self.proc.poll() is None:
            self.proc.send_signal(signal.SIGTERM)
            self.proc.wait(10)

    def call(self, method, path, body=None, token=True, raw=None, headers=None):
        url = '%s://127.0.0.1:%d/api%s' % (self.scheme, self.port, path)
        data = raw if raw is not None else (json.dumps(body).encode() if body is not None else None)
        h = dict(headers or {})
        if token:
            h['Authorization'] = 'Bearer ' + (token if isinstance(token, str) else self.token)
        if body is not None:
            h['Content-Type'] = 'application/json'
        req = urllib.request.Request(url, data=data, method=method, headers=h)
        try:
            with urllib.request.urlopen(req, timeout=20, context=self.ctx) as r:
                b = r.read()
                return r.status, (json.loads(b) if b and r.headers.get('Content-Type') == 'application/json' else b), r.headers
        except urllib.error.HTTPError as e:
            b = e.read()
            try:
                return e.code, json.loads(b), e.headers
            except ValueError:
                return e.code, b, e.headers

    def wait_state(self, jid, states, timeout=20):
        t0 = time.time()
        while time.time() - t0 < timeout:
            st, j, _ = self.call('GET', '/jobs/' + jid)
            if st == 200 and j['state'] in states:
                return j
            time.sleep(0.1)
        return self.call('GET', '/jobs/' + jid)[1]


def main():
    tmp = tempfile.mkdtemp(prefix='bmjobs-')
    bindir = os.path.join(tmp, 'bin')
    os.makedirs(bindir)
    for name, text in FAKES.items():
        p = os.path.join(bindir, name)
        with open(p, 'w') as f:
            f.write(text)
        os.chmod(p, 0o755)
    env = dict(os.environ, FAKE_DELAY='0.1')
    a = Agent(tmp, env)
    a.start()
    try:
        run(a, tmp, env)
        a.stop()
        run_tls(tmp, env)
    finally:
        a.stop()
        subprocess.run(['pkill', '-f', os.path.join(tmp, 'jobs')], capture_output=True)
        shutil.rmtree(tmp, ignore_errors=True)
    print('Job service tests: %d passed, %d failed' % (passed, failed))
    return 1 if failed else 0


def run(a, tmp, env):
    # ------------------------------------------------------------------ access
    st, b, _ = a.call('GET', '/info', token=False)
    check(st == 401 and 'token' in b['error'], 'no token: 401 (%s %s)' % (st, b))
    st, b, _ = a.call('GET', '/info', token='x' * 40)
    check(st == 401, 'a wrong token: 401')
    st, b, h = a.call('OPTIONS', '/jobs', token=False)
    check(st == 204 and h.get('Access-Control-Allow-Origin') == '*' and 'Authorization' in h.get('Access-Control-Allow-Headers', ''), 'CORS preflight without the token: %s' % st)
    check(h.get('Access-Control-Allow-Private-Network') == 'true', 'the preflight allows pages to reach a private-network address')
    check(oct(os.stat(os.path.join(tmp, 'token')).st_mode & 0o777) == '0o600', 'the token file is readable by its owner only')
    st, info, _ = a.call('GET', '/info')
    check(st == 200 and all(info['programs'][p]['ready'] for p in ('orca', 'gaussian', 'amber', 'gromacs')),
          'the four programs are found after their setup lines: %s' % {k: v['ready'] for k, v in info['programs'].items()})
    check(info['cpu_slots'] == 4 and info['gpus'] == 1 and 'pmemd.cuda' in info['programs']['amber']['executables'], 'slots, GPUs and Amber executables')
    check(info['api'] == 1 and info['name'] == 'test server' and info['version'], 'interface version and the server name: %s %s' % (info.get('api'), info.get('name')))
    P = info['programs']
    check(P['orca']['kind'] == 'input' and P['orca']['input'] == ['.inp'] and P['gaussian']['input'] == ['.gjf', '.com'] and P['amber']['kind'] == 'commands',
          'each program says how it takes its work: %s' % {k: (v['kind'], v.get('input')) for k, v in P.items()})
    check(P.get('xtb', {}).get('ready') and P['xtb']['label'] == 'xtb (semiempirical)' and P['xtb']['executables'] == ['xtb'],
          'a program added in config.json is ready, with the executables found: %s' % P.get('xtb'))
    check('Bad Name' not in P and 'noexes' not in P, 'programs with a bad name or no executables are skipped: %s' % sorted(P))

    # ------------------------------------------------------------------ ORCA and Gaussian from an input
    st, j, _ = a.call('POST', '/jobs', {'program': 'orca', 'name': 'water opt', 'threads': 2,
                                         'input': {'name': 'water.inp', 'text': '! B3LYP def2-SVP Opt\n%pal nprocs 2 end\n* xyz 0 1\nO 0 0 0\n*\n'}})
    check(st == 200 and j['state'] == 'queued' and j['output'] == 'water.out', 'an ORCA job is queued at once: %s' % (j if st != 200 else j['state']))
    orca = a.wait_state(j['id'], ('done', 'failed'))
    check(orca['state'] == 'done' and orca['exit'] == 0, 'the ORCA job finishes: %s %s' % (orca['state'], orca.get('message')))
    check(orca['progress'].get('energy') == -76.33 and orca['progress'].get('cycle') == 3 and orca['progress'].get('normal'), 'ORCA progress: %s' % orca['progress'])
    names = [f['name'] for f in orca['files']]
    check({'water.inp', 'water.out', 'job.log', 'run.sh'} <= set(names), 'the files of the job: %s' % names)
    st, body, h = a.call('GET', '/jobs/%s/files/water.out' % j['id'])
    check(st == 200 and b'ORCA TERMINATED NORMALLY' in body and b'OMP_NUM_THREADS=2' in body and int(h['X-File-Size']) == len(body), 'the whole output, with OMP_NUM_THREADS from the threads')
    st, part, h = a.call('GET', '/jobs/%s/files/water.out?offset=10&max=5' % j['id'])
    check(st == 200 and part == body[10:15] and int(h['X-File-Size']) == len(body), 'a piece of the output (live reading from an offset)')
    st, tail, h = a.call('GET', '/jobs/%s/files/water.out?tail=40' % j['id'])
    check(st == 200 and tail == body[-40:] and int(h['X-File-Size']) == len(body), 'the end of the output (tail=40)')
    st, tail, _ = a.call('GET', '/jobs/%s/files/water.out?tail=%d' % (j['id'], len(body) + 100))
    check(st == 200 and tail == body, 'a tail longer than the file is the whole file')
    st, j2, _ = a.call('POST', '/jobs', {'program': 'gaussian', 'name': 'g', 'input': {'name': 'w.com', 'text': '#p sp\n\nt\n\n0 1\nO 0 0 0\n\n'}})
    g = a.wait_state(j2['id'], ('done', 'failed'))
    st, gl, _ = a.call('GET', '/jobs/%s/files/w.log' % j2['id'])
    check(g['state'] == 'done' and g['progress'].get('normal') and g['progress'].get('energy') == -76.402, 'a Gaussian job: %s %s' % (g['state'], g.get('progress')))
    check(('scratch ' + os.path.join(tmp, 'jobs', j2['id'])).encode() in gl, 'Gaussian scratch is the job folder')

    # ------------------------------------------------------------------ Amber with uploaded files, in pieces
    st, am, _ = a.call('POST', '/jobs', {'program': 'amber', 'name': 'md', 'gpu': True, 'files': ['md.in', 'sys.prmtop', 'sys.rst7'],
                                          'commands': 'pmemd.cuda -O -i md.in -o md.out -p sys.prmtop -c sys.rst7 -r md.rst7'})
    check(st == 200 and am['state'] == 'uploading' and am['output'] == 'md.out', 'an Amber job waits for its files: %s' % am.get('state', am))
    st, b, _ = a.call('POST', '/jobs/%s/start' % am['id'], {})
    check(st == 409 and 'have not arrived' in b['error'], 'it cannot start before its files arrive: %s' % b)
    a.call('PUT', '/jobs/%s/files/md.in?offset=0' % am['id'], raw=b' &cntrl nstlim=1000 /\n')
    a.call('PUT', '/jobs/%s/files/sys.prmtop?offset=0' % am['id'], raw=b'%VERSION first half ')
    st, b, _ = a.call('PUT', '/jobs/%s/files/sys.prmtop?offset=5' % am['id'], raw=b'x')
    check(st == 409, 'a piece at the wrong offset is refused')
    st, b, _ = a.call('PUT', '/jobs/%s/files/sys.prmtop?offset=20' % am['id'], raw=b'second half\n')
    check(st == 200 and b['size'] == 32, 'the second piece is appended: %s' % b)
    st, b, _ = a.call('PUT', '/jobs/%s/files/other.txt?offset=0' % am['id'], raw=b'x')
    check(st == 400, 'a file that was not announced is refused')
    a.call('PUT', '/jobs/%s/files/sys.rst7?offset=0' % am['id'], raw=b'rst7\n')
    st, b, _ = a.call('POST', '/jobs/%s/start' % am['id'], {})
    check(st == 200 and b['state'] in ('queued', 'running'), 'it starts once the files are there')
    am = a.wait_state(am['id'], ('done', 'failed'))
    st, mdout, _ = a.call('GET', '/jobs/%s/files/md.out' % am['id'])
    check(am['state'] == 'done' and am['progress'].get('percent') == 100.0 and am['progress'].get('ns_day') == 85.12, 'Amber progress: %s %s' % (am['state'], am.get('progress')))
    check(b'CUDA_VISIBLE_DEVICES=0' in mdout, 'a GPU job gets GPU 0')
    st, prm, _ = a.call('GET', '/jobs/%s/files/sys.prmtop' % am['id'])
    check(prm == b'%VERSION first half second half\n', 'the uploaded pieces make the whole file')

    # ------------------------------------------------------------------ GROMACS, two steps
    st, gx, _ = a.call('POST', '/jobs', {'program': 'gromacs', 'name': 'gmx', 'files': ['md.mdp', 'conf.gro', 'topol.top'],
                                          'commands': ['gmx grompp -f md.mdp -c conf.gro -p topol.top -o md.tpr', '# a comment', 'gmx mdrun -deffnm md']})
    for f in ('md.mdp', 'conf.gro', 'topol.top'):
        a.call('PUT', '/jobs/%s/files/%s?offset=0' % (gx['id'], f), raw=b'x\n')
    a.call('POST', '/jobs/%s/start' % gx['id'], {})
    gx = a.wait_state(gx['id'], ('done', 'failed'))
    st, log, _ = a.call('GET', '/jobs/%s/files/job.log' % gx['id'])
    check(gx['state'] == 'done' and gx['output'] == 'md.log' and gx['progress'].get('percent') == 100.0 and gx['progress'].get('ns_day') == 12.345, 'GROMACS: %s %s' % (gx['state'], gx.get('progress')))
    check(b'step 1/2: gmx grompp' in log and b'step 2/2: gmx mdrun' in log, 'job.log marks each step')

    # ------------------------------------------------------------------ a program added in config.json
    st, xt, _ = a.call('POST', '/jobs', {'program': 'xtb', 'name': 'xtb opt', 'files': ['mol.xyz'], 'commands': 'xtb mol.xyz --opt'})
    check(st == 200 and xt['output'] == 'job.log' and xt['state'] == 'uploading', 'an xtb job follows job.log: %s' % xt)
    a.call('PUT', '/jobs/%s/files/mol.xyz?offset=0' % xt['id'], raw=b'1\n\nH 0 0 0\n')
    a.call('POST', '/jobs/%s/start' % xt['id'], {})
    xt = a.wait_state(xt['id'], ('done', 'failed'))
    st, xlog, _ = a.call('GET', '/jobs/%s/files/job.log' % xt['id'])
    check(xt['state'] == 'done' and b'total energy' in xlog and b'step 1/1: xtb mol.xyz --opt' in xlog, 'the xtb job runs: %s' % xt['state'])
    st, b, _ = a.call('POST', '/jobs', {'program': 'xtb', 'commands': 'crest mol.xyz'})
    check(st == 400 and 'runs xtb here' in b.get('error', ''), 'an allowed executable that is not installed is refused: %s' % b)
    st, b, _ = a.call('POST', '/jobs', {'program': 'xtb', 'commands': 'bash -c ls'})
    check(st == 400, 'executables outside the list are refused')

    # ------------------------------------------------------------------ refused
    bad = [({'program': 'amber', 'commands': 'rm -rf /'}, 'runs'), ({'program': 'amber', 'commands': 'pmemd.cuda -i ../x'}, '".."'),
           ({'program': 'amber', 'commands': 'pmemd.cuda -O; ls'}, 'shell syntax'), ({'program': 'amber', 'commands': 'pmemd.cuda > out'}, 'shell syntax'),
           ({'program': 'amber', 'commands': 'mpirun pmemd.MPI'}, 'mpirun -np'), ({'program': 'nwchem', 'input': {'text': 'x'}}, 'Unknown program'),
           ({'program': 'orca', 'input': {'name': '../evil.inp', 'text': 'x'}}, 'not allowed'), ({'program': 'orca'}, 'needs an input'),
           ({'program': 'amber', 'commands': 'pmemd.cuda -O', 'files': ['a/b']}, 'not allowed'), ({'program': 'gromacs', 'commands': ''}, 'at least one')]
    for req, why in bad:
        st, b, _ = a.call('POST', '/jobs', req)
        check(st == 400 and why in b.get('error', ''), 'refused (%s): %s %s' % (why, st, b))
    st, b, _ = a.call('GET', '/jobs/%s/files/..%%2Fjobs' % gx['id'])
    check(st == 400, 'a download outside the job folder is refused')

    # ------------------------------------------------------------------ the GPU takes one job at a time; cancel; run again
    slow = dict(env, FAKE_DELAY='0.5', FAKE_STEPS='40')
    a.stop()
    a.env = slow
    a.start()
    # a CPU job that takes every CPU slot does not keep the GPU idle
    st, cpu, _ = a.call('POST', '/jobs', {'program': 'amber', 'name': 'all cores', 'threads': 4, 'files': ['md.in'], 'commands': 'pmemd -O -i md.in -o md.out'})
    a.call('PUT', '/jobs/%s/files/md.in?offset=0' % cpu['id'], raw=b'x\n')
    a.call('POST', '/jobs/%s/start' % cpu['id'], {})
    a.wait_state(cpu['id'], ('running',))
    ids = []
    for k in range(2):
        st, j, _ = a.call('POST', '/jobs', {'program': 'amber', 'name': 'gpu%d' % k, 'gpu': True, 'files': ['md.in'], 'commands': 'pmemd.cuda -O -i md.in -o md.out'})
        a.call('PUT', '/jobs/%s/files/md.in?offset=0' % j['id'], raw=b'x\n')
        a.call('POST', '/jobs/%s/start' % j['id'], {})
        ids.append(j['id'])
    first = a.wait_state(ids[0], ('running',))
    time.sleep(1)
    second = a.call('GET', '/jobs/' + ids[1])[1]
    check(first['state'] == 'running' and second['state'] == 'queued', 'the second GPU job waits for the GPU: %s %s' % (first['state'], second['state']))
    cpu = a.call('GET', '/jobs/' + cpu['id'])[1]
    check(cpu['state'] == 'running', 'the GPU job runs beside a CPU job that uses every CPU slot: %s' % cpu['state'])
    a.call('POST', '/jobs/%s/cancel' % cpu['id'], {})
    st, c, _ = a.call('POST', '/jobs/%s/cancel' % ids[1], {})
    check(c['state'] == 'cancelled', 'a queued job is cancelled at once')
    st, b, _ = a.call('DELETE', '/jobs/' + ids[0])
    check(st == 409, 'a running job cannot be deleted')
    # the service restarts while the job runs: the job goes on and is found again
    a.stop()
    time.sleep(0.6)
    jobs_json = json.load(open(os.path.join(tmp, 'jobs', ids[0], 'job.json')))
    alive = subprocess.run(['kill', '-0', str(jobs_json['pid'])]).returncode == 0
    check(alive, 'the job keeps running while the service is stopped')
    a.start()
    st, j, _ = a.call('GET', '/jobs/' + ids[0])
    check(j['state'] == 'running', 'the restarted service finds the running job: %s' % j['state'])
    st, c, _ = a.call('POST', '/jobs/%s/cancel' % ids[0], {})
    j = a.wait_state(ids[0], ('cancelled', 'done', 'failed', 'interrupted'), 15)
    check(j['state'] == 'cancelled', 'a running job found again can be cancelled: %s %s' % (j['state'], j.get('message')))
    time.sleep(0.3)
    check(subprocess.run(['kill', '-0', str(jobs_json['pid'])], capture_output=True).returncode != 0, 'and its processes are gone')
    a.stop()
    a.env = env
    a.start()
    st, r, _ = a.call('POST', '/jobs/%s/rerun' % ids[1], {})
    check(st == 200 and r['state'] in ('queued', 'running'), 'a cancelled job can run again')
    r = a.wait_state(ids[1], ('done', 'failed'))
    check(r['state'] == 'done', 'and it finishes: %s' % r['state'])
    st, b, _ = a.call('DELETE', '/jobs/' + ids[1])
    check(st == 200 and not os.path.exists(os.path.join(tmp, 'jobs', ids[1])), 'a finished job is deleted with its folder')
    st, lst, _ = a.call('GET', '/jobs')
    check(st == 200 and ids[1] not in [x['id'] for x in lst['jobs']] and len(lst['jobs']) >= 4, 'the job list')
    # a job that ends with an error
    st, f, _ = a.call('POST', '/jobs', {'program': 'gromacs', 'commands': 'gmx mdrun -deffnm missing'})
    f = a.wait_state(f['id'], ('done', 'failed'))
    check(f['state'] == 'failed' and f['exit'] == 4 and 'Exit status 4' in f['message'], 'a failing job: %s %s' % (f['state'], f.get('message')))

    # ------------------------------------------------------------------ a job that ends while the service is stopped
    a.stop()
    a.env = dict(env, FAKE_DELAY='0.4', FAKE_STEPS='4')
    a.start()
    st, e, _ = a.call('POST', '/jobs', {'program': 'amber', 'name': 'ends while stopped', 'files': ['md.in'], 'commands': 'pmemd.cuda -O -i md.in -o md.out'})
    a.call('PUT', '/jobs/%s/files/md.in?offset=0' % e['id'], raw=b'x\n')
    a.call('POST', '/jobs/%s/start' % e['id'], {})
    a.wait_state(e['id'], ('running',))
    a.stop()
    time.sleep(2.5)
    a.env = env
    a.start()
    e = a.wait_state(e['id'], ('done', 'failed', 'interrupted'))
    check(e['state'] == 'done' and e.get('exit') == 0, 'a job that ended while the service was stopped is done, from its exit status: %s %s' % (e['state'], e.get('message')))


def run_tls(tmp, env):
    """HTTPS of the service's own (tls_cert, tls_key), with a certificate made here for 127.0.0.1."""
    import ssl
    if not shutil.which('openssl'):
        print('  (openssl is not here: HTTPS not tested)')
        return
    cert, key = os.path.join(tmp, 'cert.pem'), os.path.join(tmp, 'key.pem')
    r = subprocess.run(['openssl', 'req', '-x509', '-newkey', 'rsa:2048', '-nodes', '-days', '1', '-subj', '/CN=127.0.0.1',
                        '-addext', 'subjectAltName=IP:127.0.0.1', '-keyout', key, '-out', cert], capture_output=True)
    if r.returncode:
        print('  (openssl could not make a certificate: HTTPS not tested)')
        return
    os.makedirs(os.path.join(tmp, 'tls'), exist_ok=True)
    t = Agent(os.path.join(tmp, 'tls'), env, {'tls_cert': cert, 'tls_key': key})
    t.start()
    try:
        t.scheme, t.ctx = 'https', ssl.create_default_context(cafile=cert)
        st, info, _ = t.call('GET', '/info')
        check(st == 200 and info.get('api') == 1, 'HTTPS of its own: %s' % st)
        t.scheme, t.ctx = 'http', None
        try:
            st = t.call('GET', '/info')[0]
        except (OSError, urllib.error.URLError, http_errors()) as ex:   # plain http to an HTTPS port: no answer
            st = type(ex).__name__
        check(st != 200, 'plain http is not answered on the HTTPS port: %s' % st)
    finally:
        t.stop()


def http_errors():
    import http.client
    return http.client.HTTPException


def fixture(dirpath):
    """For tests/browser_jobs_test.js: stand-in programs and settings in dirpath (its port in dirpath/port), then the
    service itself, in the foreground. FAKE_ORCA_OUTPUT, FAKE_DELAY and FAKE_STEPS come from the environment."""
    bindir = os.path.join(dirpath, 'bin')
    os.makedirs(bindir, exist_ok=True)
    for name, text in FAKES.items():
        p = os.path.join(bindir, name)
        with open(p, 'w') as f:
            f.write(text)
        os.chmod(p, 0o755)
    pf = os.path.join(dirpath, 'port')
    port = int(open(pf).read()) if os.path.exists(pf) else free_port()   # the same port when started again
    a = Agent(dirpath, os.environ, {'listen': '127.0.0.1:%d' % port})
    with open(pf, 'w') as f:
        f.write(str(port))
    os.execv(sys.executable, [sys.executable, AGENT, '--config', a.conf])


if __name__ == '__main__':
    if len(sys.argv) == 3 and sys.argv[1] == '--fixture':
        fixture(sys.argv[2])
    sys.exit(main())
