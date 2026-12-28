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
import threading
import time
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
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
# g16 < input > output, or g16 input.com (writes input.log, and the checkpoint the input names)
if [ -n "$1" ]; then
  inp="$1"; [ -f "$inp" ] || { echo "no input $inp" >&2; exit 2; }; exec > "${1%.*}.log"
  grep -i '^%\(nprocshared\|mem\)=' "$inp"; echo "FAKE_G16_ENV=${FAKE_G16_ENV:-}"
  chk=$(sed -n 's/^%[Cc][Hh][Kk]=//p' "$inp"); [ -n "$chk" ] && echo "checkpoint" > "$chk"
else cat > /dev/null; fi
echo " Entering Gaussian System, scratch $GAUSS_SCRDIR"
for s in 1 2; do echo " SCF Done:  E(RB3LYP) =  -76.40${s}000000     A.U. after   10 cycles"; echo " Step number   $s out of a maximum of  100"; sleep "${FAKE_DELAY:-0.1}"; done
echo " Normal termination of Gaussian 16 at Sat Dec 26 12:00:00 2026."
''',
    'pmemd.cuda': r'''#!/bin/bash
out=mdout; inp=; while [ $# -gt 0 ]; do case "$1" in -o) out="$2"; shift;; -i) inp="$2"; [ -f "$2" ] || { echo "missing $2" >&2; exit 3; }; shift;; -p|-c) [ -f "$2" ] || { echo "missing $2" >&2; exit 3; }; shift;; esac; shift; done
echo "   nstlim  =    1000, dt = 0.002" > "$out"
echo "CUDA_VISIBLE_DEVICES=$CUDA_VISIBLE_DEVICES" >> "$out"
steps=${FAKE_STEPS:-4}
if [ -n "$inp" ] && grep -q '^fake_steps=' "$inp"; then steps=$(sed -n 's/^fake_steps=//p' "$inp"); fi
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
    # helpers (1.2): ORCA's force-field converter, Gaussian's formchk, AmberTools' MCPB.py chain, sander calling ORCA
    'orca_mm': r'''#!/bin/bash
[ "$1" = -convff ] && [ "$2" = -AMBER ] && [ -f "$3" ] || { echo "orca_mm: bad arguments $*" >&2; exit 2; }
b="${3%.prmtop}"; echo "fake ORCAFF from $3" > "$b.ORCAFF.prms"; echo "orca_mm: wrote $b.ORCAFF.prms"
''',
    'formchk': r'''#!/bin/bash
[ -f "$1" ] || { echo "formchk: no $1" >&2; exit 2; }; echo "fchk" > "${2:-${1%.chk}.fchk}"
''',
    'metalpdb2mol2.py': r'''#!/bin/bash
while [ $# -gt 0 ]; do case "$1" in -i) i="$2"; shift;; -o) o="$2"; shift;; -c) c="$2"; shift;; esac; shift; done
[ -f "$i" ] || exit 2; echo "@<TRIPOS>MOLECULE charge $c" > "$o"
''',
    'antechamber': r'''#!/bin/bash
while [ $# -gt 0 ]; do case "$1" in -i) i="$2"; shift;; -o) o="$2"; shift;; esac; shift; done
[ -f "$i" ] || exit 2; echo "@<TRIPOS>MOLECULE" > "$o"
''',
    'parmchk2': r'''#!/bin/bash
while [ $# -gt 0 ]; do case "$1" in -i) i="$2"; shift;; -o) o="$2"; shift;; esac; shift; done
[ -f "$i" ] || exit 2; echo "remark frcmod" > "$o"
''',
    'MCPB.py': r'''#!/bin/bash
while [ $# -gt 0 ]; do case "$1" in -i) in="$2"; shift;; -s) step="$2"; shift;; esac; shift; done
g=$(sed -n 's/^group_name //p' "$in")
case "$step" in
  1) for f in small_opt small_fc large_mk; do c=$g"_small_opt"; [ $f = large_mk ] && c=$g"_large_mk"
       printf '%%Chk=%s.chk\n%%Mem=3000MB\n%%NProcShared=2\n#P B3LYP/6-31G* Opt\n\nmodel\n\n1 1\nZn 0 0 0\n\n' "$c" > "${g}_$f.com"; done; echo "MCPB.py step 1 done";;
  2) [ -f "${g}_small_opt.fchk" ] && [ -f "${g}_small_fc.log" ] || { echo "step 2: missing fchk or log" >&2; exit 3; }; echo frcmod > "${g}_mcpbpy.frcmod";;
  3) [ -f "${g}_large_mk.log" ] || { echo "step 3: no large_mk log" >&2; exit 3; }; echo mol2 > ZN1.mol2;;
  4) printf 'source leaprc.protein.ff14SB\nmol = loadpdb %s_mcpbpy.pdb\nbond mol.4.ZN mol.2.SG\nsaveamberparm mol %s_dry.prmtop %s_dry.inpcrd\nquit\n' "$g" "$g" "$g" > "${g}_tleap.in"; echo pdb > "${g}_mcpbpy.pdb";;
  *) exit 4;;
esac
''',
    'tleap': r'''#!/bin/bash
[ "$1" = -s ] && [ "$2" = -f ] && [ -f "$3" ] || { echo "tleap: usage" >&2; exit 2; }
grep '^bond ' "$3"
for f in $(sed -n 's/^saveamberparm [^ ]* //p' "$3"); do echo "%FLAG POINTERS" > "$f"; done
''',
    'sander': r'''#!/bin/bash
out=mdout; while [ $# -gt 0 ]; do case "$1" in -o) out="$2"; shift;; -i|-p|-c) [ -f "$2" ] || { echo "missing $2" >&2; exit 3; }; shift;; esac; shift; done
[ -f orc_job.tpl ] || { echo "no orc_job.tpl" >&2; exit 4; }
command -v orca > /dev/null || { echo "sander: orca is not on the PATH" >&2; exit 5; }
echo "  QMMM: EXTERN ORCA" > "$out"; echo " NSTEP =      10   TIME(PS) =       0.005  TEMP(K) =   300.00" >> "$out"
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
                    'programs': {'orca': {'setup': setup, 'exe': 'orca'}, 'gaussian': {'setup': setup + ['export FAKE_G16_ENV=yes'], 'exe': 'g16'},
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
        run_helpers(a, tmp)
        a.stop()
        run_tls(tmp, env)
        run_telegram(tmp, env)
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


def upload_and_start(a, jid, files):
    for name, data in files.items():
        st, b, _ = a.call('PUT', '/jobs/%s/files/%s?offset=0' % (jid, name), raw=data.encode() if isinstance(data, str) else data)
        check(st == 200, 'upload %s: %s %s' % (name, st, b))
    st, b, _ = a.call('POST', '/jobs/%s/start' % jid, {})
    check(st == 200, 'start after the uploads: %s %s' % (st, b))


def run_helpers(a, tmp):
    """1.2: helpers before an input (orca_mm), programs used by a job (sander + ORCA, MCPB.py + Gaussian), and the
    service's own helpers bm-link0 and bm-leap-bonds."""
    st, info, _ = a.call('GET', '/info')
    check({'prep', 'uses', 'bm-link0', 'bm-leap-bonds'} <= set(info.get('features', [])) and info['version'] == '1.2', 'features of 1.2: %s %s' % (info.get('version'), info.get('features')))
    P = info['programs']
    check(P['orca'].get('helpers') == ['orca_mm'] and P['gaussian'].get('helpers') == ['formchk'], 'helpers found next to ORCA and Gaussian: %s %s' % (P['orca'].get('helpers'), P['gaussian'].get('helpers')))
    check({'MCPB.py', 'metalpdb2mol2.py', 'antechamber', 'parmchk2', 'tleap', 'sander'} <= set(P['amber']['executables']), 'AmberTools for MCPB.py: %s' % P['amber']['executables'])
    # ORCA QM/MM: orca_mm makes the force-field file before ORCA runs
    inp = '! QMMM B3LYP def2-SVP Opt\n%qmmm\n  ORCAFFFilename "site.ORCAFF.prms"\n  QMAtoms {0:3} end\nend\n*pdbfile 0 1 site.pdb\n'
    st, j, _ = a.call('POST', '/jobs', {'program': 'orca', 'name': 'qmmm', 'input': {'name': 'site.inp', 'text': inp}, 'files': ['site.pdb', 'site.prmtop'],
                                         'prep': ['orca_mm -convff -AMBER site.prmtop']})
    check(st == 200 and j.get('prep') == [['orca_mm', '-convff', '-AMBER', 'site.prmtop']], 'an ORCA job with a prep line: %s' % (j if st != 200 else j.get('prep')))
    upload_and_start(a, j['id'], {'site.pdb': 'ATOM\n', 'site.prmtop': '%VERSION\n'})
    q = a.wait_state(j['id'], ('done', 'failed'))
    names = [f['name'] for f in q.get('files', [])]
    check(q['state'] == 'done' and 'site.ORCAFF.prms' in names, 'orca_mm ran first, then ORCA: %s %s %s' % (q['state'], q.get('message'), names))
    st, log, _ = a.call('GET', '/jobs/%s/files/job.log' % j['id'])
    check(b'orca_mm: wrote site.ORCAFF.prms' in log, 'orca_mm wrote to job.log')
    for bad, why in ((['g16 x.com'], 'runs orca_mm here'), (['orca_mm -convff -AMBER ../x.prmtop'], '".." is not allowed'), (['orca_mm a; rm x'], 'shell syntax')):
        st, b, _ = a.call('POST', '/jobs', {'program': 'orca', 'input': {'name': 'x.inp', 'text': '!\n'}, 'prep': bad})
        check(st == 400 and why in b['error'], 'prep %s refused: %s' % (bad, b))
    st, b, _ = a.call('POST', '/jobs', {'program': 'amber', 'commands': 'tleap -f x', 'prep': ['orca_mm x']})
    check(st == 400 and 'come before an input' in b['error'], 'prep lines are for input jobs: %s' % b)
    # programs used by a job
    st, b, _ = a.call('POST', '/jobs', {'program': 'amber', 'commands': 'g16 x.com'})
    check(st == 400 and 'not "g16"' in b['error'], 'Gaussian is not run from an Amber job by itself: %s' % b)
    for uses, why in ((['nothing'], 'Unknown program'), (['amber'], 'Unknown program'), ('gaussian', 'list of up to 4')):
        st, b, _ = a.call('POST', '/jobs', {'program': 'amber', 'commands': 'tleap -f x', 'uses': uses})
        check(st == 400 and why in b['error'], 'uses %s refused: %s' % (uses, b))
    st, b, _ = a.call('POST', '/jobs', {'program': 'amber', 'commands': 'bm-link0 x.com eight 16GB'})
    check(st == 400 and 'bm-link0 INPUT NPROC MEM' in b['error'], 'bm-link0 arguments checked: %s' % b)
    st, b, _ = a.call('POST', '/jobs', {'program': 'amber', 'commands': 'mpirun -np 2 bm-leap-bonds a b'})
    check(st == 400 and 'mpirun' in b['error'], 'helpers do not run under mpirun: %s' % b)
    # sander with ORCA as the external QM program
    st, j, _ = a.call('POST', '/jobs', {'program': 'amber', 'name': 'sander qmmm', 'uses': ['orca'], 'files': ['q.mdin', 'q.prmtop', 'q.rst7', 'orc_job.tpl'],
                                         'commands': 'sander -O -i q.mdin -p q.prmtop -c q.rst7 -o q.mdout -r q_out.rst7 -x q.nc'})
    check(st == 200 and j.get('uses') == ['orca'] and j['output'] == 'q.mdout', 'sander + ORCA: %s' % (j if st != 200 else j.get('uses')))
    upload_and_start(a, j['id'], {'q.mdin': '&cntrl\n/\n', 'q.prmtop': 'x', 'q.rst7': 'x', 'orc_job.tpl': '! B3LYP\n'})
    q = a.wait_state(j['id'], ('done', 'failed'))
    check(q['state'] == 'done', 'sander found ORCA: %s %s' % (q['state'], q.get('message')))
    # MCPB.py from start to tleap, with Gaussian
    mcpb = ['metalpdb2mol2.py -i ZN.pdb -o ZN.mol2 -c 2', 'antechamber -fi pdb -fo mol2 -i LIG.pdb -o LIG.mol2 -c bcc -nc -1 -at gaff -rn LIG -pf y',
            'parmchk2 -i LIG.mol2 -o LIG.frcmod -f mol2', 'MCPB.py -i site.in -s 1', 'bm-link0 site_small_opt.com 6 12GB', 'bm-link0 site_small_fc.com 6 12GB',
            'bm-link0 site_large_mk.com 6 12GB', 'g16 site_small_opt.com', 'g16 site_small_fc.com', 'formchk site_small_opt.chk site_small_opt.fchk',
            'g16 site_large_mk.com', 'MCPB.py -i site.in -s 2', 'MCPB.py -i site.in -s 3', 'MCPB.py -i site.in -s 4',
            'bm-leap-bonds site_tleap.in site_ss_bonds.txt', 'tleap -s -f site_tleap.in']
    st, j, _ = a.call('POST', '/jobs', {'program': 'amber', 'name': 'mcpb', 'uses': ['gaussian'], 'threads': 6,
                                         'files': ['site.pdb', 'ZN.pdb', 'LIG.pdb', 'site.in', 'site_ss_bonds.txt'], 'commands': '\n'.join(mcpb)})
    check(st == 200 and j['output'] == 'job.log', 'an MCPB.py job: %s' % (j if st != 200 else j['output']))
    upload_and_start(a, j['id'], {'site.pdb': 'ATOM\n', 'ZN.pdb': 'HETATM\n', 'LIG.pdb': 'HETATM\n', 'site.in': 'original_pdb site.pdb\ngroup_name site\n',
                                  'site_ss_bonds.txt': 'bond mol.10.SG mol.20.SG\n'})
    q = a.wait_state(j['id'], ('done', 'failed'), timeout=40)
    check(q['state'] == 'done', 'the MCPB.py job ran to the end: %s %s' % (q['state'], q.get('message')))
    st, glog, _ = a.call('GET', '/jobs/%s/files/site_small_opt.log' % j['id'])
    check(b'%NProcShared=6' in glog and b'%Mem=12GB' in glog and b'NProcShared=2' not in glog, 'bm-link0 set the threads and memory: %s' % glog[:120])
    check(b'FAKE_G16_ENV=yes' in glog, 'Gaussian ran with its own setup lines')
    st, tl, _ = a.call('GET', '/jobs/%s/files/site_tleap.in' % j['id'])
    check(b'mol = loadpdb site_mcpbpy.pdb\nbond mol.10.SG mol.20.SG\n' in tl, 'bm-leap-bonds put the disulfide after loadpdb: %s' % tl)
    names = [f['name'] for f in q.get('files', [])]
    check('site_dry.prmtop' in names and 'site_small_opt.fchk' in names, 'tleap wrote the topology: %s' % names)
    st, rs, _ = a.call('GET', '/jobs/%s/files/run.sh' % j['id'])
    check(b'export GAUSS_SCRDIR="$PWD"' in rs and b'--link0 site_small_opt.com 6 12GB' in rs and b'export FAKE_G16_ENV=yes' in rs, 'run.sh: Gaussian setup, scratch and the helpers')
    # ORCA given by its full path, without its folder on the PATH: orca_mm is found beside it
    d2 = os.path.join(tmp, 'abs')
    os.makedirs(d2)
    os.symlink(os.path.join(tmp, 'bin'), os.path.join(d2, 'bin'))
    b = Agent(d2, a.env, {'programs': {'orca': {'setup': [], 'exe': os.path.join(tmp, 'bin', 'orca')}}})
    b.start()
    try:
        st, info2, _ = b.call('GET', '/info')
        check(info2['programs']['orca'].get('helpers') == ['orca_mm'], 'orca_mm found beside an ORCA given by its path: %s' % info2['programs']['orca'])
        st, j, _ = b.call('POST', '/jobs', {'program': 'orca', 'name': 'abs', 'input': {'name': 's.inp', 'text': '! QMMM\n'}, 'files': ['s.prmtop'],
                                             'prep': ['orca_mm -convff -AMBER s.prmtop']})
        upload_and_start(b, j['id'], {'s.prmtop': '%VERSION\n'})
        q = b.wait_state(j['id'], ('done', 'failed'))
        check(q['state'] == 'done' and 's.ORCAFF.prms' in [f['name'] for f in q.get('files', [])], 'and run by that path: %s %s' % (q['state'], q.get('message')))
    finally:
        b.stop()
    # a helper that fails stops the job
    st, j, _ = a.call('POST', '/jobs', {'program': 'amber', 'name': 'bad bonds', 'files': ['t.in', 'b.txt'], 'commands': 'bm-leap-bonds t.in b.txt'})
    upload_and_start(a, j['id'], {'t.in': 'source leaprc.protein.ff14SB\nquit\n', 'b.txt': 'bond mol.1.SG mol.2.SG\n'})
    q = a.wait_state(j['id'], ('done', 'failed'))
    st, log, _ = a.call('GET', '/jobs/%s/files/job.log' % j['id'])
    check(q['state'] == 'failed' and b'no "x = loadpdb file" line' in log, 'bm-leap-bonds without loadpdb fails the job: %s' % q['state'])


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


# ----------------------------------------------------------------------------------------------- Telegram
TG_TOKEN = '123456789:AAFakeTokenForTheTestsOnly_abcdefghij'
TG_CHAT = 4242


class FakeTelegram:
    """A stand-in for the Telegram Bot API: records sendMessage, hands out queued updates to getUpdates."""
    def __init__(self):
        self.sent, self.updates, self.cv, self.next_id, self.bad_token = [], [], threading.Condition(), 1, 0
        fake = self

        class H(BaseHTTPRequestHandler):
            def log_message(self, *a):
                pass

            def do_POST(self):
                body = json.loads(self.rfile.read(int(self.headers.get('Content-Length') or 0)) or b'{}')
                parts = self.path.strip('/').split('/')
                if len(parts) != 2 or parts[0] != 'bot' + TG_TOKEN:
                    fake.bad_token += 1
                    return self.answer(401, {'ok': False, 'description': 'Unauthorized'})
                method = parts[1]
                if method == 'getMe':
                    return self.answer(200, {'ok': True, 'result': {'id': 1, 'is_bot': True, 'username': 'TestJobsBot'}})
                if method in ('setMyCommands',):
                    return self.answer(200, {'ok': True, 'result': True})
                if method == 'sendMessage':
                    with fake.cv:
                        fake.sent.append((str(body.get('chat_id')), body.get('text', '')))
                        fake.cv.notify_all()
                    return self.answer(200, {'ok': True, 'result': {'message_id': len(fake.sent)}})
                if method == 'getUpdates':
                    off = body.get('offset') or 0
                    until = time.time() + min(float(body.get('timeout') or 0), 0.5)
                    with fake.cv:
                        while True:
                            ups = [u for u in fake.updates if u['update_id'] >= off]
                            if ups or time.time() >= until:
                                break
                            fake.cv.wait(0.1)
                        fake.updates = [u for u in fake.updates if u['update_id'] >= off]
                    return self.answer(200, {'ok': True, 'result': ups})
                return self.answer(404, {'ok': False, 'description': 'no such method'})

            def answer(self, status, obj):
                b = json.dumps(obj).encode()
                try:
                    self.send_response(status)
                    self.send_header('Content-Type', 'application/json')
                    self.send_header('Content-Length', str(len(b)))
                    self.end_headers()
                    self.wfile.write(b)
                except OSError:   # the service stopped while it waited for updates
                    pass

        self.httpd = ThreadingHTTPServer(('127.0.0.1', 0), H)
        self.httpd.daemon_threads = True
        self.url = 'http://127.0.0.1:%d' % self.httpd.server_address[1]
        threading.Thread(target=self.httpd.serve_forever, daemon=True).start()

    def say(self, text, chat=TG_CHAT, age=0):
        with self.cv:
            self.updates.append({'update_id': self.next_id, 'message': {'message_id': self.next_id, 'date': int(time.time() - age),
                                 'chat': {'id': chat, 'type': 'private', 'first_name': 'Tester'}, 'text': text}})
            self.next_id += 1
            self.cv.notify_all()

    def texts(self):
        with self.cv:
            return [t for c, t in self.sent]

    def wait_for(self, pred, timeout=20, count=1):
        t0 = time.time()
        while time.time() - t0 < timeout:
            hits = [t for t in self.texts() if pred(t)]
            if len(hits) >= count:
                return hits
            time.sleep(0.1)
        return []

    def close(self):
        self.httpd.shutdown()


def run_telegram(tmp, env):
    """Messages at each level, a job's own level, progress, commands from the chat (and from nobody else), the setup
    helper and the test message. The bot token never leaves its file but for requests to the Bot API."""
    tg = FakeTelegram()
    d = os.path.join(tmp, 'tg')
    os.makedirs(d)
    os.symlink(os.path.join(tmp, 'bin'), os.path.join(d, 'bin'))
    tok = os.path.join(d, 'telegram-token')
    with open(tok, 'w') as f:
        f.write(TG_TOKEN + '\n')
    a = Agent(d, dict(env, FAKE_DELAY='0.3', FAKE_STEPS='8'), {'telegram': {
        'token_file': tok, 'chat_id': str(TG_CHAT), 'level': 'normal', 'commands': True, 'api_base': tg.url,
        'check_every': 0.2, 'progress_every': 25, 'heartbeat_minutes': 60}})
    a.start()
    try:
        st, info, _ = a.call('GET', '/info')
        check(info.get('telegram') == {'enabled': True, 'level': 'normal', 'commands': True, 'cancel': True},
              'the server says Telegram is on, at level normal, with commands: %s' % info.get('telegram'))
        check(TG_TOKEN not in json.dumps(info) and TG_TOKEN.split(':')[1] not in json.dumps(info), 'the bot token is not in /api/info')

        # ---- level normal: start and end
        st, j, _ = a.call('POST', '/jobs', {'program': 'orca', 'name': 'tg <opt> & co', 'input': {'name': 'w.inp', 'text': '! Opt\n'}})
        a.wait_state(j['id'], ('done', 'failed'))
        got = tg.wait_for(lambda t: '✅' in t and 'tg &lt;opt&gt; &amp; co' in t)
        check(got and 'finished on test server' in got[0] and 'E = -76.330000 Eh' in got[0] and 'normal termination' in got[0],
              'normal: the end, with the energy (names escaped for Telegram): %s' % got)
        check(tg.wait_for(lambda t: '▶️' in t and 'tg &lt;opt&gt;' in t and 'started on test server' in t and '/status_' in t),
              'normal: the start, with a /status command')
        check(not [t for t in tg.texts() if '🕒' in t and 'tg &lt;opt' in t], 'normal: no "queued" message')

        # ---- a job's own level: quiet sends failures only (with the end of the log); off sends nothing
        n0 = len(tg.texts())
        st, q1, _ = a.call('POST', '/jobs', {'program': 'gromacs', 'name': 'quiet ok', 'notify': 'quiet', 'commands': ['gmx grompp -o md.tpr']})
        st, q2, _ = a.call('POST', '/jobs', {'program': 'gromacs', 'name': 'quiet fail', 'notify': 'quiet', 'commands': ['gmx mdrun -deffnm nothere']})
        st, q3, _ = a.call('POST', '/jobs', {'program': 'gromacs', 'name': 'silent fail', 'notify': 'off', 'commands': ['gmx mdrun -deffnm nothere']})
        for x in (q1, q2, q3):
            a.wait_state(x['id'], ('done', 'failed'))
        got = tg.wait_for(lambda t: '❌' in t and 'quiet fail' in t)
        check(got and 'failed on test server' in got[0] and 'Exit status 4' in got[0] and '<pre>' in got[0] and 'no nothere.tpr' in got[0],
              'quiet: a failure, with the end of job.log: %s' % got)
        time.sleep(1)
        new = tg.texts()[n0:]
        check(not [t for t in new if 'quiet ok' in t] and not [t for t in new if 'silent fail' in t],
              'quiet sends nothing for a success; off sends nothing at all: %s' % [t[:40] for t in new])
        st, b, _ = a.call('POST', '/jobs', {'program': 'gromacs', 'notify': 'loud', 'commands': ['gmx grompp -o md.tpr']})
        check(st == 400 and 'notify' in b.get('error', ''), 'an unknown level is refused: %s' % b)

        # ---- verbose: queued and progress milestones
        st, v, _ = a.call('POST', '/jobs', {'program': 'amber', 'name': 'verbose md', 'notify': 'verbose', 'gpu': True, 'files': ['md.in'],
                                           'commands': 'pmemd.cuda -O -i md.in -o md.out'})
        a.call('PUT', '/jobs/%s/files/md.in?offset=0' % v['id'], raw=b'fake_steps=8\n')
        a.call('POST', '/jobs/%s/start' % v['id'], {})
        a.wait_state(v['id'], ('done', 'failed'))
        time.sleep(0.6)
        vt = [t for t in tg.texts() if 'verbose md' in t]
        prog = [t for t in vt if '⏳' in t]
        check(any('🕒' in t for t in vt) and any('▶️' in t for t in vt) and any('✅' in t and '85.12 ns/day' in t for t in vt),
              'verbose: queued, started and finished (with ns/day): %s' % [t[:30] for t in vt])
        check(2 <= len(prog) <= 3 and all('%' in t for t in prog) and any('left' in t for t in prog),
              'verbose: progress at the 25 %% milestones, with the time left: %s' % prog)

        # ---- commands from the chat
        sid = j['id'].rsplit('-', 1)[1]
        n0 = len(tg.texts())
        tg.say('/jobs')
        got = tg.wait_for(lambda t: t.startswith('Jobs on <b>test server</b>'))
        check(got and '/status_' + sid in got[0] and 'verbose md' in got[0], '/jobs lists the jobs with their /status commands: %s' % (got[:1],))
        tg.say('/status_' + sid)
        got = tg.wait_for(lambda t: 'state: done' in t and 'tg &lt;opt&gt;' in t)
        check(got and 'ran for' in got[0] and j['id'] in got[0], '/status_<id> describes the job: %s' % got)
        tg.say('/status ' + sid)
        check(tg.wait_for(lambda t: 'state: done' in t and 'tg &lt;opt&gt;' in t, count=2), '/status <id> works too')
        n1 = len(tg.texts())
        tg.say('/jobs', chat=999)
        tg.say('/jobs', age=3600)
        time.sleep(1.5)
        check(len(tg.texts()) == n1, 'commands from another chat, or older than the service, are ignored')
        st, slow, _ = a.call('POST', '/jobs', {'program': 'amber', 'name': 'to cancel', 'files': ['md.in'], 'commands': 'pmemd.cuda -O -i md.in -o md.out'})
        a.call('PUT', '/jobs/%s/files/md.in?offset=0' % slow['id'], raw=b'fake_steps=200\n')
        a.call('POST', '/jobs/%s/start' % slow['id'], {})
        a.wait_state(slow['id'], ('running',))
        ss = slow['id'].rsplit('-', 1)[1]
        tg.say('/cancel_%s_yes' % ss)
        check(tg.wait_for(lambda t: t.startswith('Ask first with /cancel_' + ss)), 'a confirmation without the question is refused')
        tg.say('/cancel_' + ss)
        check(tg.wait_for(lambda t: t.startswith('Cancel “to cancel”') and '/cancel_%s_yes' % ss in t), '/cancel_<id> asks first')
        check(a.call('GET', '/jobs/' + slow['id'])[1]['state'] == 'running', 'asking does not cancel')
        tg.say('/cancel_%s_yes' % ss)
        check(tg.wait_for(lambda t: t.startswith('Cancelling “to cancel”')), 'the confirmation cancels')
        x = a.wait_state(slow['id'], ('cancelled', 'done', 'failed'))
        check(x['state'] == 'cancelled' and tg.wait_for(lambda t: '⏹' in t and 'to cancel' in t), 'the job is cancelled, and the chat is told')
        tg.say('/nonsense')
        check(tg.wait_for(lambda t: t.startswith('Unknown command')), 'an unknown command gets a hint')
        tg.say('/help')
        check(tg.wait_for(lambda t: '/cancel_<i>id</i>' in t and 'level' in t), '/help lists the commands')
        check(tg.bad_token == 0, 'every Bot API request used the token')
    finally:
        a.stop()
    with open(os.path.join(d, 'agent.log')) as f:
        logtext = f.read()
    check(TG_TOKEN.split(':')[1] not in logtext, 'the bot token is not in the service log')

    # ---- the command-line helpers: a test message, and the setup (token asked, chat found, saved)
    r = subprocess.run([sys.executable, AGENT, '--config', a.conf, '--telegram-test'], capture_output=True, text=True, timeout=60)
    check(r.returncode == 0 and tg.wait_for(lambda t: 'Test message from BlueMolecule Jobs on test server' in t), '--telegram-test: %s %s' % (r.returncode, r.stderr[-200:]))
    conf2 = os.path.join(d, 'setup.json')
    tok2 = os.path.join(d, 'tok2')
    with open(conf2, 'w') as f:
        json.dump({'name': 'setup box', 'token_file': os.path.join(d, 'token'), 'jobs_dir': os.path.join(d, 'jobs2'),
                   'telegram': {'token_file': tok2, 'api_base': tg.url, 'level': 'verbose'}}, f)
    tg.say('hello bot', chat=777)
    r = subprocess.run([sys.executable, AGENT, '--config', conf2, '--telegram-setup'], input=TG_TOKEN + '\n', capture_output=True, text=True, timeout=60)
    with open(conf2) as f:
        saved = json.load(f)
    mode = oct(os.stat(tok2).st_mode & 0o777) if os.path.exists(tok2) else None
    check(r.returncode == 0 and saved['telegram'].get('chat_id') == '777' and saved['telegram'].get('level') == 'verbose' and mode == '0o600'
          and open(tok2).read().strip() == TG_TOKEN and saved['name'] == 'setup box',
          '--telegram-setup saves the chat and the token (0600), keeping the other settings: %s %s %s' % (r.returncode, saved.get('telegram'), mode))
    check(TG_TOKEN not in r.stdout and tg.wait_for(lambda t: 'setup box will send its messages here' in t), 'it sends a first message, and never prints the token')
    r = subprocess.run([sys.executable, AGENT, '--config', conf2, '--telegram-setup'], input='not-a-token\n', capture_output=True, text=True, timeout=30)
    check(r.returncode != 0 and 'does not look like a bot token' in (r.stderr + r.stdout), 'a mistyped token is refused')
    tg.close()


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
    extra = {'listen': '127.0.0.1:%d' % port}
    if os.environ.get('FAKE_TELEGRAM'):   # Telegram "on" (towards a closed port): the Jobs window offers a level per job
        tok = os.path.join(dirpath, 'telegram-token')
        with open(tok, 'w') as f:
            f.write(TG_TOKEN + '\n')
        extra['telegram'] = {'token_file': tok, 'chat_id': str(TG_CHAT), 'level': 'normal', 'api_base': 'http://127.0.0.1:9'}
    a = Agent(dirpath, os.environ, extra)
    with open(pf, 'w') as f:
        f.write(str(port))
    os.execv(sys.executable, [sys.executable, AGENT, '--config', a.conf])


if __name__ == '__main__':
    if len(sys.argv) == 3 and sys.argv[1] == '--fixture':
        fixture(sys.argv[2])
    sys.exit(main())
