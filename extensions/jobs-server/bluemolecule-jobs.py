#!/usr/bin/env python3
"""BlueMolecule Jobs server: runs calculations on this computer for BlueMolecule's Jobs window.

BlueMolecule (https://github.com/fred4h/BlueMolecule) sends calculations here: ORCA and Gaussian inputs, Amber and
GROMACS command lines, and any other programs set up in config.json. This service keeps them in a queue, runs them on
this machine (GPU jobs take turns on the GPUs) and answers the Jobs window's questions: which jobs there are, how far
they got, the files they wrote. Jobs belong to this machine, not to the laptop that sent them: they go on when the
laptop sleeps, goes offline or is switched off, and the window catches up when it is back. Restarting this service
does not stop running jobs either.

    python3 bluemolecule-jobs.py                   run the service (normally as a systemd user service: install.sh)
    python3 bluemolecule-jobs.py --check           show the settings and which programs are ready, then stop
    python3 bluemolecule-jobs.py --telegram-setup  connect a Telegram bot of yours for messages about the jobs
    python3 bluemolecule-jobs.py --telegram-test   send a test message to that chat

Jobs can also run a program's helpers first (orca_mm before an ORCA QM/MM input) and use the setup of other programs
(sander calling ORCA or Gaussian; MCPB.py with Gaussian), with two small helpers of this service in command lines:
bm-link0 (threads and memory of a Gaussian input) and bm-leap-bonds (bond lines into a tleap input).

Settings: ~/.config/bluemolecule-jobs/config.json (written by install.sh; README.md explains every key). Only the
Python 3 standard library is used (3.8 or newer); Linux.

Access: every request needs the token of ~/.config/bluemolecule-jobs/token. By default the service listens on this
machine only (127.0.0.1); it is reached through Tailscale (`tailscale serve`, which adds HTTPS), an SSH tunnel, or
HTTPS of its own or of a reverse proxy (README.md). Whoever holds the token can run the configured programs as you
on this machine, like an SSH login: keep it private.

Telegram (optional): messages about the jobs to one chat of yours, at the level of detail you choose (failures only,
start and end, with progress, everything), and, from that chat only, the commands /jobs, /status and /cancel. The
bot's token stays in its own file, readable by you only; it is never logged or shown to clients.
"""
import argparse
import getpass
import glob
import hmac
import html
import json
import os
import queue
import re
import secrets
import shlex
import shutil
import signal
import ssl
import subprocess
import sys
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

VERSION = '1.2'
API = 1                      # the version of the HTTP interface (GET /api/info tells clients)
CONFIG = os.path.expanduser('~/.config/bluemolecule-jobs/config.json')
NAME_RE = re.compile(r'^[A-Za-z0-9][A-Za-z0-9._+-]{0,119}$')
ID_RE = re.compile(r'^\d{8}-\d{6}-[0-9a-f]{4}$')
FINISHED = ('done', 'failed', 'cancelled', 'interrupted')
JSON_MAX = 16 << 20          # a request with an input file in it
CHUNK_MAX = 64 << 20         # one piece of an upload or a download
PROG_RE = re.compile(r'^[a-z][a-z0-9_-]{0,31}$')
EXE_RE = re.compile(r'^[A-Za-z0-9][A-Za-z0-9._+-]{0,63}$')
# the built-in programs: one input file (ORCA, Gaussian), or command lines (Amber, GROMACS); config.json can add
# programs of the second kind (an allowed list of executables: xtb, CP2K, NAMD, Psi4, your own scripts…)
PROGRAMS = {
    'orca': {'label': 'ORCA', 'kind': 'input', 'input': ('.inp',), 'exe': 'orca', 'helpers': ['orca_mm']},
    'gaussian': {'label': 'Gaussian', 'kind': 'input', 'input': ('.gjf', '.com'), 'exe': 'g16', 'helpers': ['formchk']},
    'amber': {'label': 'Amber', 'kind': 'commands', 'exes': ['pmemd.cuda', 'pmemd.cuda_SPFP', 'pmemd.cuda_DPFP', 'pmemd', 'pmemd.MPI', 'sander',
                                         'sander.MPI', 'sander.quick.cuda', 'cpptraj', 'cpptraj.OMP', 'cpptraj.MPI',
                                         'cpptraj.cuda', 'tleap', 'parmed', 'pdb4amber', 'ambpdb', 'antechamber', 'parmchk2',
                                         'MCPB.py', 'metalpdb2mol2.py']},
    'gromacs': {'label': 'GROMACS', 'kind': 'commands', 'exes': ['gmx', 'gmx_mpi']},
}
# helpers of this service that command lines can use (run by this script itself, in the job's folder):
#   bm-link0 INPUT NPROC MEM       set %NProcShared and %Mem of a Gaussian input (MCPB.py writes inputs of its own)
#   bm-leap-bonds TLEAP_IN BONDS   add "bond mol.N.ATOM mol.M.ATOM" lines after a tleap input's loadpdb line
INTERNAL = ('bm-link0', 'bm-leap-bonds')
FEATURES = ['prep', 'uses'] + list(INTERNAL)
DEFAULTS = {
    'name': '',              # shown in the Jobs window; '' is the host name
    'listen': '127.0.0.1:8790',
    'jobs_dir': '~/bluemolecule-jobs',
    'token_file': '~/.config/bluemolecule-jobs/token',
    'allowed_logins': [],    # Tailscale logins allowed (only behind `tailscale serve`, which tells who calls)
    'cpu_slots': 0,          # 0: the number of CPUs of this machine
    'gpus': 'auto',          # 'auto': the NVIDIA GPUs found (/dev/nvidia0, 1, …); or a number
    'tls_cert': '',          # HTTPS of its own: certificate and key files (PEM); not needed behind tailscale serve
    'tls_key': '',
    'programs': {},
    'telegram': {},          # messages about the jobs to a Telegram chat: --telegram-setup writes this
}
TG_DEFAULTS = {
    'token_file': '~/.config/bluemolecule-jobs/telegram-token',
    'chat_id': '',
    'level': 'normal',       # off | quiet (failures) | normal (+ start, end) | verbose (+ progress) | debug (everything)
    'commands': True,        # answer /jobs, /status, /cancel from chat_id (and nobody else)
    'allow_cancel': True,
    'progress_every': 25,    # verbose: a message at every 25 % of a job that knows its length
    'heartbeat_minutes': 60,  # verbose: how far a job without a known length got, every hour (debug: every 10 min)
    'check_every': 60,       # seconds between looks at the running jobs (progress, disk space)
    'api_base': 'https://api.telegram.org',   # or your own Bot API server
}
LEVELS = ('off', 'quiet', 'normal', 'verbose', 'debug')


def log(*a):
    print(time.strftime('%Y-%m-%d %H:%M:%S'), *a, file=sys.stderr, flush=True)


def load_config(path):
    conf = dict(DEFAULTS)
    if os.path.exists(path):
        with open(path) as f:
            conf.update(json.load(f))
    conf['jobs_dir'] = os.path.abspath(os.path.expanduser(conf['jobs_dir']))
    conf['token_file'] = os.path.expanduser(conf['token_file'])
    conf['cpu_slots'] = int(conf.get('cpu_slots') or os.cpu_count() or 1)
    g = conf.get('gpus', 'auto')
    conf['gpus'] = len(glob.glob('/dev/nvidia[0-9]*')) if g in ('auto', None, '') else max(0, int(g))
    for k in ('tls_cert', 'tls_key'):
        conf[k] = os.path.expanduser(conf[k]) if conf.get(k) else ''
    conf['name'] = one_line(conf.get('name'))[:60] or os.uname().nodename
    tg = dict(TG_DEFAULTS, **(conf.get('telegram') or {}))
    tg['token_file'] = os.path.expanduser(tg['token_file'])
    tg['chat_id'] = str(tg.get('chat_id') or '').strip()
    tg['level'] = tg['level'] if tg.get('level') in LEVELS else 'normal'
    conf['telegram'] = tg
    return conf


def program_specs(conf):
    """The programs this service knows: the built-in ones (their executables can be changed in config.json) and
    the ones config.json adds, which run command lines of their own executables."""
    specs = {}
    for pid_, spec in PROGRAMS.items():
        pc = conf['programs'].get(pid_) or {}
        sp = dict(spec)
        if spec['kind'] == 'input':
            sp['exe'] = pc.get('exe') or spec['exe']
            sp['helpers'] = [h for h in (pc.get('helpers') or spec.get('helpers') or []) if isinstance(h, str) and EXE_RE.match(h)]
        else:
            sp['exes'] = [e for e in (pc.get('exes') or spec['exes']) if EXE_RE.match(e)]
        specs[pid_] = sp
    for pid_, pc in conf['programs'].items():
        if pid_ in PROGRAMS:
            continue
        exes = [e for e in (pc.get('exes') or []) if isinstance(e, str) and EXE_RE.match(e)]
        if not PROG_RE.match(pid_) or not exes:
            log('config: program "%s" skipped (names: a-z, 0-9, _ and -; it needs "exes", the executables it may run)' % pid_)
            continue
        out = pc.get('output') or ''
        specs[pid_] = {'label': one_line(pc.get('label'))[:40] or pid_, 'kind': 'commands', 'exes': exes,
                       'output': out if NAME_RE.match(out) else '', 'custom': True}
    return specs


def read_token(path):
    """The access token; made (and kept, readable by you only) the first time."""
    if not os.path.exists(path):
        os.makedirs(os.path.dirname(path), exist_ok=True)
        fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
        with os.fdopen(fd, 'w') as f:
            f.write(secrets.token_urlsafe(32) + '\n')
    with open(path) as f:
        token = f.read().strip()
    if len(token) < 24:
        raise SystemExit('The token in %s is too short (24 characters or more).' % path)
    return token


def one_line(s):
    return ' '.join(str(s or '').split())


def safe_name(name, what='file name'):
    if not isinstance(name, str) or not NAME_RE.match(name):
        raise ApiError(400, 'The %s "%s" is not allowed: use letters, digits and . _ + - (no folders), up to 120 characters.' % (what, name))
    return name


class ApiError(Exception):
    def __init__(self, status, message):
        super().__init__(message)
        self.status = status


def pid_alive(pid, cwd=None):
    """True while the process runs (and, when cwd is given, still works in that folder: not a reused PID)."""
    try:
        os.kill(pid, 0)
    except (ProcessLookupError, PermissionError, TypeError, ValueError):
        return False
    if cwd:
        try:
            return os.path.realpath(os.readlink('/proc/%d/cwd' % pid)) == os.path.realpath(cwd)
        except OSError:
            return True   # no /proc (macOS): the PID check alone
    return True


# ----------------------------------------------------------------------------------------------- progress
def tail_bytes(path, n=65536, head=False):
    try:
        with open(path, 'rb') as f:
            if not head:
                f.seek(0, 2)
                size = f.tell()
                f.seek(max(0, size - n))
            return f.read(n).decode('utf-8', 'replace')
    except OSError:
        return ''


def last(pattern, text, cast=None):
    m = None
    for m in re.finditer(pattern, text):
        pass
    if not m:
        return None
    v = m.group(1)
    try:
        return cast(v) if cast else v
    except ValueError:
        return None


_progress_cache = {}


def progress_of(program, path):
    """A short account of how far a job got, from the start and the end of its main output (read again only when
    the file changed)."""
    try:
        st = os.stat(path) if path else None
    except OSError:
        st = None
    if not st:
        return {}
    key = (program, path)
    hit = _progress_cache.get(key)
    if hit and hit[0] == (st.st_size, st.st_mtime):
        return hit[1]
    p = _progress(program, path)
    _progress_cache[key] = ((st.st_size, st.st_mtime), p)
    return p


def _progress(program, path):
    t, h = tail_bytes(path), tail_bytes(path, head=True)
    p = {}
    if program == 'orca':
        p['energy'] = last(r'FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)', t, float)
        p['cycle'] = last(r'GEOMETRY OPTIMIZATION CYCLE\s+(\d+)', t, int)
        p['normal'] = 'ORCA TERMINATED NORMALLY' in t
    elif program == 'gaussian':
        p['energy'] = last(r'SCF Done:\s+E\([^)]*\)\s+=\s+(-?\d+\.\d+)', t, float)
        p['cycle'] = last(r'Step number\s+(\d+)\s+out of a maximum', t, int)
        p['normal'] = 'Normal termination' in t[-4000:]
    elif program == 'amber':
        total = last(r'nstlim\s*=\s*(\d+)', h, int)
        step = last(r'NSTEP\s*=\s*(\d+)', t, int)
        p.update(step=step, steps=total, time_ps=last(r'TIME\(PS\)\s*=\s*(-?[\d.]+)', t, float),
                 temp=last(r'TEMP\(K\)\s*=\s*(-?[\d.]+)', t, float), ns_day=last(r'ns/day\s*=\s*([\d.]+)', t, float))
    elif program == 'gromacs':
        total = last(r'\bnsteps\s*=\s*(\d+)', h, int)
        step = last(r'\n\s+Step\s+Time\s*\n\s+(\d+)\s', t, int)
        p.update(step=step, steps=total, ns_day=last(r'Performance:\s+([\d.]+)', t, float))
    if p.get('steps') and p.get('step') is not None:
        p['percent'] = round(100.0 * min(p['step'], p['steps']) / p['steps'], 1)
    return {k: v for k, v in p.items() if v is not None}


# ----------------------------------------------------------------------------------------------- jobs
class Service:
    def __init__(self, conf, background=True):
        self.conf = conf
        self.specs = program_specs(conf)
        self.token = read_token(conf['token_file'])
        self.lock = threading.RLock()
        self.jobs = {}
        self.ready = {}
        self.ready_at = 0
        os.makedirs(conf['jobs_dir'], exist_ok=True)
        self.tg = Telegram(conf, self)
        self.load()
        if background:
            self.tg.start_threads()

    # -- storage
    def jdir(self, job):
        return os.path.join(self.conf['jobs_dir'], job['id'])

    def save(self, job):
        p = os.path.join(self.jdir(job), 'job.json')
        tmp = p + '.tmp'
        with open(tmp, 'w') as f:
            json.dump({k: v for k, v in job.items() if not k.startswith('_')}, f, indent=1)
        os.replace(tmp, p)

    def load(self):
        for name in sorted(os.listdir(self.conf['jobs_dir'])):
            p = os.path.join(self.conf['jobs_dir'], name, 'job.json')
            if not ID_RE.match(name) or not os.path.exists(p):
                continue
            try:
                with open(p) as f:
                    job = json.load(f)
            except (OSError, ValueError) as e:
                log('skipped', p, e)
                continue
            self.jobs[job['id']] = job
            if job['state'] == 'running':   # started before this service (re)started: watch it from outside
                if pid_alive(job.get('pid'), self.jdir(job)):
                    log('job', job['id'], 'still running (pid %s)' % job['pid'])
                    threading.Thread(target=self.watch_pid, args=(job,), daemon=True).start()
                else:   # it ended while the service was stopped: .exit has its status (none after a reboot)
                    self.finish(job, self.exit_code(job))

    # -- programs
    def programs(self, force=False):
        """Which programs can run, checked in a shell with each program's setup lines (cached for 10 minutes)."""
        with self.lock:
            if not force and time.time() - self.ready_at < 600:
                return self.ready
        out = {}
        for pid_, spec in self.specs.items():
            pc = self.conf['programs'].get(pid_)
            base = {'label': spec['label'], 'kind': spec['kind']}
            if spec['kind'] == 'input':
                base['input'] = list(spec['input'])
            if not pc:
                out[pid_] = dict(base, ready=False, problem='not set up in config.json')
                continue
            exes = [spec['exe']] + spec.get('helpers', []) if spec['kind'] == 'input' else spec['exes']
            # helpers are also looked for beside a program given by its full path (ORCA's orca_mm beside orca)
            beside = [os.path.join(os.path.dirname(spec['exe']), h) for h in spec.get('helpers', [])] \
                if spec['kind'] == 'input' and '/' in spec['exe'] else []
            probe = '\n'.join(pc.get('setup', [])) + '\nfor e in ' + ' '.join(shlex.quote(e) for e in exes + beside) + \
                    '; do p=$(command -v "$e") && echo "$e=$p"; done'
            try:
                r = subprocess.run(['/bin/bash', '-c', probe], capture_output=True, text=True, timeout=60)
                found = dict(ln.split('=', 1) for ln in r.stdout.splitlines() if '=' in ln)
            except (OSError, subprocess.TimeoutExpired) as e:
                found, r = {}, None
                log('program check', pid_, e)
            for h, b in zip(spec.get('helpers', []), beside):
                if b in found:
                    found.setdefault(h, found[b])
                    del found[b]
            ok = spec['exe'] in found if spec['kind'] == 'input' else bool(found)
            out[pid_] = dict(base, ready=ok, found=found,
                             problem='' if ok else 'not found after its setup lines (%s)' % ', '.join(exes[:3]))
            if spec['kind'] == 'commands':
                out[pid_]['executables'] = [e for e in exes if e in found]
            else:
                out[pid_]['helpers'] = [h for h in spec.get('helpers', []) if h in found]
        with self.lock:
            self.ready, self.ready_at = out, time.time()
        return out

    # -- requests
    def summary(self, job, full=False):
        s = {k: v for k, v in job.items() if not k.startswith('_') and k not in ('pid', 'commands_argv')}
        out = self.output_path(job)
        try:
            s['output_size'] = os.path.getsize(out) if out else 0
        except OSError:
            s['output_size'] = 0
        if job['state'] in ('running',) or full or job['state'] in FINISHED:
            s['progress'] = progress_of(job['program'], out)
        if full:
            s['files'] = self.files(job)
        return s

    def files(self, job):
        d, out = self.jdir(job), []
        for name in sorted(os.listdir(d)):
            p = os.path.join(d, name)
            if os.path.isfile(p) and not name.startswith('.') and name != 'job.json':
                st = os.stat(p)
                out.append({'name': name, 'size': st.st_size, 'mtime': st.st_mtime})
        return out

    def output_path(self, job):
        return os.path.join(self.jdir(job), job['output']) if job.get('output') else None

    def create(self, req):
        prog = req.get('program')
        if prog not in self.specs:
            raise ApiError(400, 'Unknown program "%s": this service runs %s.' % (prog, ', '.join(self.specs)))
        if not self.programs().get(prog, {}).get('ready'):
            raise ApiError(400, '%s is not ready on this machine: %s.' % (self.specs[prog]['label'], self.programs()[prog]['problem']))
        name = one_line(req.get('name'))[:120] or 'job'
        files = [safe_name(f) for f in (req.get('files') or [])]
        threads = int(req.get('threads') or 1)
        gpu = 1 if req.get('gpu') else 0
        notify = req.get('notify') or ''
        if notify and notify not in LEVELS:
            raise ApiError(400, 'notify must be one of %s.' % ', '.join(LEVELS))
        if not 1 <= threads <= 4096:
            raise ApiError(400, 'Threads must be between 1 and 4096.')
        if gpu and not self.conf['gpus']:
            raise ApiError(400, 'This machine has no GPU set up (gpus = 0 in config.json).')
        job = {'id': time.strftime('%Y%m%d-%H%M%S') + '-' + secrets.token_hex(2), 'name': name, 'program': prog,
               'state': 'uploading', 'created': time.time(), 'threads': threads, 'gpu': gpu, 'expect': files,
               'message': ''}
        if notify:
            job['notify'] = notify
        spec, inp = self.specs[prog], req.get('input')
        uses = req.get('uses') or []
        if not isinstance(uses, list) or not all(isinstance(u, str) for u in uses) or len(uses) > 4:
            raise ApiError(400, 'uses must be a list of up to 4 program names.')
        for u in dict.fromkeys(uses):
            if u == prog or u not in self.specs:
                raise ApiError(400, 'Unknown program "%s" in uses: this service runs %s.' % (u, ', '.join(self.specs)))
            if not self.programs().get(u, {}).get('ready'):
                raise ApiError(400, '%s is not ready on this machine: %s.' % (self.specs[u]['label'], self.programs()[u]['problem']))
        if uses:
            job['uses'] = list(dict.fromkeys(uses))
        prep = req.get('prep') or []
        if prep:
            if spec['kind'] != 'input':
                raise ApiError(400, 'prep lines come before an input file; a job of command lines lists them all as commands.')
            helpers = self.programs().get(prog, {}).get('helpers') or []
            if not helpers:
                raise ApiError(400, '%s has no helper programs here (%s): see "helpers" in config.json.' % (spec['label'], ', '.join(spec.get('helpers', [])) or 'none'))
            job['prep'] = self.parse_commands(prog, prep, allowed=helpers, limit=5, internal=False)
        if spec['kind'] == 'input':
            if not isinstance(inp, dict) or not isinstance(inp.get('text'), str):
                raise ApiError(400, '%s needs an input file.' % spec['label'])
            iname = safe_name(inp.get('name') or ('job' + spec['input'][0]))
            if not iname.lower().endswith(spec['input']):
                iname = os.path.splitext(iname)[0] + spec['input'][0]
            job['input'] = iname
            job['output'] = os.path.splitext(iname)[0] + ('.out' if prog == 'orca' else '.log')
            if job['output'] in files or iname in files:
                raise ApiError(400, 'An extra file has the name of the input or the output.')
        else:
            job['commands'] = self.parse_commands(prog, req.get('commands'), uses=job.get('uses', []))
            job['output'] = self.output_of(prog, job['commands'])
        d = self.jdir(job)
        os.makedirs(d)
        if spec['kind'] == 'input':
            with open(os.path.join(d, job['input']), 'w', newline='') as f:
                f.write(inp['text'])
        with self.lock:
            self.jobs[job['id']] = job
            if not files:
                job['state'], job['queued'] = 'queued', time.time()
            self.save(job)
            self.tg.event('queued' if not files else 'uploading', job)
        log('job', job['id'], 'created', prog, repr(name))
        self.kick()
        return job

    def allowed_exes(self, prog, uses=()):
        """Executables a job of `prog` may run: its own, and those (with helpers) of the programs it uses."""
        progs = self.programs()

        def of(p):
            r, sp = progs.get(p, {}), self.specs[p]
            if sp['kind'] == 'input':
                return [e for e in [sp['exe']] + sp.get('helpers', []) if e in r.get('found', {})]
            return r.get('executables') or sp['exes']
        out = list(of(prog))
        for u in uses:
            out += [e for e in of(u) if e not in out]
        return out

    def parse_commands(self, prog, lines, uses=(), allowed=None, limit=50, internal=True):
        """Command lines of Amber or GROMACS: each starts with one of the program's executables (optionally after
        `mpirun -np N`), run in the job's folder without a shell. Shell syntax, '..' and paths in the executable
        are refused: one job cannot run other programs or reach into other jobs by mistake. Programs in `uses`
        add their executables; this service's helpers (bm-link0, bm-leap-bonds) are allowed too."""
        if isinstance(lines, str):
            lines = lines.splitlines()
        if not isinstance(lines, list) or not all(isinstance(x, str) for x in lines):
            raise ApiError(400, 'Command lines must be text.')
        cmds = []
        label = self.specs[prog]['label'] + ''.join(' + ' + self.specs[u]['label'] for u in uses)
        allowed = list(allowed if allowed is not None else self.allowed_exes(prog, uses)) + (list(INTERNAL) if internal else [])
        for raw in lines or []:
            raw = raw.strip()
            if not raw or raw.startswith('#'):
                continue
            if re.search(r'[;&|`$<>\\]', raw):
                raise ApiError(400, 'Command "%s": shell syntax (; & | ` $ < > \\) is not used here; write one command per line, without redirections.' % raw)
            try:
                argv = shlex.split(raw)
            except ValueError as e:
                raise ApiError(400, 'Command "%s": %s.' % (raw, e))
            exe_at = 3 if len(argv) > 3 and argv[0] == 'mpirun' and argv[1] in ('-np', '-n') and argv[2].isdigit() else 0
            if argv[0] == 'mpirun' and not exe_at:
                raise ApiError(400, 'Command "%s": write mpirun as "mpirun -np N program …".' % raw)
            exe = argv[exe_at] if exe_at < len(argv) else ''
            if exe not in allowed:
                raise ApiError(400, 'Command "%s": %s runs %s here, not "%s".' % (raw, label, ', '.join(e for e in allowed if e not in INTERNAL), exe))
            if any('..' in a for a in argv):
                raise ApiError(400, 'Command "%s": ".." is not allowed.' % raw)
            if exe == 'bm-link0' and not (len(argv) == 4 and NAME_RE.match(argv[1]) and re.match(r'^\d{1,4}$', argv[2]) and re.match(r'^\d+(MB|GB|MW|GW)$', argv[3], re.I)):
                raise ApiError(400, 'Command "%s": write bm-link0 INPUT NPROC MEM (e.g. bm-link0 site.com 8 16GB).' % raw)
            if exe == 'bm-leap-bonds' and not (len(argv) == 3 and NAME_RE.match(argv[1]) and NAME_RE.match(argv[2])):
                raise ApiError(400, 'Command "%s": write bm-leap-bonds TLEAP_INPUT BONDS_FILE.' % raw)
            if exe in INTERNAL and exe_at:
                raise ApiError(400, 'Command "%s": %s does not run under mpirun.' % (raw, exe))
            cmds.append(argv)
        if not cmds:
            raise ApiError(400, '%s needs at least one command line.' % label)
        if len(cmds) > limit:
            raise ApiError(400, 'At most %d command lines.' % limit)
        return cmds

    def output_of(self, prog, cmds):
        """The file the Jobs window follows: Amber's -o (mdout), GROMACS's log (-g, or -deffnm's .log), the output
        named in config.json for programs added there, else job.log (where the commands write)."""
        if self.specs[prog].get('custom'):
            return self.specs[prog]['output'] or 'job.log'
        for argv in reversed(cmds):
            exe = next((a for a in argv if a in self.specs[prog]['exes']), '')
            if prog == 'amber' and exe.startswith(('pmemd', 'sander')) and '-o' in argv:
                i = argv.index('-o')
                if i + 1 < len(argv):
                    return argv[i + 1]
            if prog == 'gromacs' and 'mdrun' in argv:
                for flag, suffix in (('-g', ''), ('-deffnm', '.log')):
                    if flag in argv and argv.index(flag) + 1 < len(argv):
                        return argv[argv.index(flag) + 1] + suffix
                return 'md.log'
        return 'job.log'

    def upload(self, job, name, offset, stream, length):
        if job['state'] != 'uploading':
            raise ApiError(409, 'The files of this job were already sent.')
        if name not in job['expect']:
            raise ApiError(400, '"%s" is not one of the files announced for this job.' % name)
        if length > CHUNK_MAX:
            raise ApiError(413, 'Send files in pieces of at most %d MB.' % (CHUNK_MAX >> 20))
        p = os.path.join(self.jdir(job), name)
        size = os.path.getsize(p) if os.path.exists(p) else 0
        if offset != (0 if offset == 0 else size):
            raise ApiError(409, 'Piece at %d, but %d bytes of "%s" are here.' % (offset, size, name))
        with open(p, 'wb' if offset == 0 else 'ab') as f:
            left = length
            while left > 0:
                b = stream.read(min(left, 1 << 20))
                if not b:
                    raise ApiError(400, 'The upload stopped early.')
                f.write(b)
                left -= len(b)
        return os.path.getsize(p)

    def start(self, job):
        with self.lock:
            if job['state'] != 'uploading':
                return job
            missing = [f for f in job['expect'] if not os.path.exists(os.path.join(self.jdir(job), f))]
            if missing:
                raise ApiError(409, 'These files have not arrived: ' + ', '.join(missing) + '.')
            job['state'], job['queued'] = 'queued', time.time()
            self.save(job)
            self.tg.event('queued', job)
        self.kick()
        return job

    def cancel(self, job):
        with self.lock:
            if job['state'] in ('uploading', 'queued'):
                job['state'], job['finished'], job['message'] = 'cancelled', time.time(), 'Cancelled before it started.'
                self.save(job)
                self.tg.event('cancelled', job)
                return job
            if job['state'] != 'running':
                return job
            job['_cancel'] = True
            pid = job.get('pid')
        try:
            os.killpg(pid, signal.SIGTERM)
        except OSError:
            pass

        def hard():
            if pid_alive(pid):
                try:
                    os.killpg(pid, signal.SIGKILL)
                except OSError:
                    pass
        t = threading.Timer(30, hard)
        t.daemon = True
        t.start()
        return job

    def rerun(self, job):
        with self.lock:
            if job['state'] not in FINISHED:
                raise ApiError(409, 'Only a finished job can run again.')
            for k in ('started', 'finished', 'exit', 'pid', 'gpu_index'):
                job.pop(k, None)
            job['state'], job['queued'], job['message'] = 'queued', time.time(), ''
            self.save(job)
            self.tg.marks.pop(job['id'], None)
            self.tg.event('queued', job)
        self.kick()
        return job

    def delete(self, job):
        with self.lock:
            if job['state'] in ('queued', 'running'):
                raise ApiError(409, 'Cancel the job before deleting it.')
            self.jobs.pop(job['id'], None)
        shutil.rmtree(self.jdir(job), ignore_errors=True)

    # -- running
    def script(self, job):
        pc = self.conf['programs'].get(job['program'], {})
        q = shlex.quote
        L = ['#!/bin/bash', '# BlueMolecule job %s: %s' % (job['id'], one_line(job['name'])), 'cd "$(dirname "$0")" || exit 90']
        setup = list(pc.get('setup', []))
        for u in job.get('uses', []):   # the setup lines of the programs this job also runs
            setup += [x for x in self.conf['programs'].get(u, {}).get('setup', []) if x not in setup]
        for s in setup:
            L.append('%s >> job.log 2>&1' % s)
        L.append('export OMP_NUM_THREADS=%d' % job['threads'])
        if 'gaussian' in job.get('uses', []):
            L.append('export GAUSS_SCRDIR="$PWD"')
        gpu = str(job.get('gpu_index', '')) if job['gpu'] else "''"
        L.append('export CUDA_VISIBLE_DEVICES=%s HIP_VISIBLE_DEVICES=%s' % (gpu, gpu))
        stamp = 'echo "== $(date "+%Y-%m-%d %H:%M:%S") {}" >> job.log'
        if job['program'] in ('orca', 'gaussian'):
            exe = self.specs[job['program']]['exe']
            if job['program'] == 'gaussian':
                L.append('export GAUSS_SCRDIR="$PWD"')
                for argv in job.get('prep', []):
                    line = ' '.join(q(a) for a in argv)
                    L.append(stamp.format(line.replace('"', "'")))
                    L.append('%s >> job.log 2>&1 || exit $?' % line)
                L.append(stamp.format(q(exe) + ' < ' + job['input']))
                L.append('%s < %s > %s 2>> job.log || exit $?' % (q(exe), q(job['input']), q(job['output'])))
            else:  # ORCA is started with its full path (its parallel runs need it)
                found = self.programs().get(job['program'], {}).get('found', {})
                for argv in job.get('prep', []):   # its helpers first (orca_mm -convff …), by the path found
                    line = ' '.join(q(a) for a in argv)
                    L.append(stamp.format(line.replace('"', "'")))
                    L.append('%s >> job.log 2>&1 || exit $?' % ' '.join([q(found.get(argv[0], argv[0]))] + [q(a) for a in argv[1:]]))
                L.append('exe=$(command -v %s) || { echo "%s not found" >> job.log; exit 127; }' % (q(exe), exe))
                L.append(stamp.format(exe + ' ' + job['input']))
                L.append('"$exe" %s > %s 2>> job.log || exit $?' % (q(job['input']), q(job['output'])))
        else:
            n = len(job['commands'])
            me = '%s %s' % (q(sys.executable), q(os.path.abspath(__file__)))
            for k, argv in enumerate(job['commands']):
                line = ' '.join(q(a) for a in argv)
                L.append(stamp.format('step %d/%d: %s' % (k + 1, n, line.replace('"', "'"))))
                if argv[0] in INTERNAL:   # this service's own helpers
                    line = '%s --%s %s' % (me, argv[0][3:], ' '.join(q(a) for a in argv[1:]))
                L.append('%s >> job.log 2>&1 || exit $?' % line)
        L.append('exit 0')
        return '\n'.join(L) + '\n'

    def launch(self, job):
        d = self.jdir(job)
        with open(os.path.join(d, 'run.sh'), 'w') as f:
            f.write(self.script(job))
        for stale in ('.exit',):
            try:
                os.remove(os.path.join(d, stale))
            except OSError:
                pass
        # the exit status goes to a file as well, so that a restarted service still learns how a job ended
        proc = subprocess.Popen(['/bin/bash', '-c', 'bash run.sh; echo $? > .exit'], cwd=d, start_new_session=True,
                                stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        job.update(state='running', started=time.time(), pid=proc.pid)
        job.pop('_cancel', None)
        self.save(job)
        log('job', job['id'], 'started, pid', proc.pid)
        self.tg.event('started', job)
        threading.Thread(target=self.wait_child, args=(job, proc), daemon=True).start()

    def wait_child(self, job, proc):
        proc.wait()
        self.finish(job, self.exit_code(job))

    def watch_pid(self, job):
        while pid_alive(job.get('pid'), self.jdir(job)):
            time.sleep(5)
        self.finish(job, self.exit_code(job))

    def exit_code(self, job):
        try:
            with open(os.path.join(self.jdir(job), '.exit')) as f:
                return int(f.read().strip())
        except (OSError, ValueError):
            return None

    def finish(self, job, code):
        with self.lock:
            if job['state'] != 'running':
                return
            job['finished'], job['exit'] = time.time(), code
            if job.get('_cancel'):
                job['state'], job['message'] = 'cancelled', 'Cancelled while running.'
            elif code is None:
                job['state'], job['message'] = 'interrupted', 'It stopped without an exit status (the machine restarted?). Run it again.'
            elif code == 0:
                job['state'] = 'done'
            else:
                job['state'], job['message'] = 'failed', 'Exit status %d: see job.log and the output.' % code
            job.pop('_cancel', None)
            self.save(job)
            log('job', job['id'], job['state'], code)
            self.tg.marks.pop(job['id'], None)
            self.tg.event(job['state'], job)
        self.kick()

    def kick(self):
        threading.Thread(target=self.schedule, daemon=True).start()

    def schedule(self):
        """First in, first out, in two lanes: GPU jobs take turns on the GPUs (whatever the CPU jobs use: a GPU is
        not left idle behind them); the other jobs start while the threads of all running jobs fit in cpu_slots (a
        job that needs more than all of them still runs, alone)."""
        with self.lock:
            running = [j for j in self.jobs.values() if j['state'] == 'running']
            threads = sum(j['threads'] for j in running)
            gpus_used = {j.get('gpu_index') for j in running if j['gpu']}
            queued = sorted((j for j in self.jobs.values() if j['state'] == 'queued'), key=lambda j: j.get('queued', 0))
            for lane in (1, 0):
                for job in (j for j in queued if j['gpu'] == lane):
                    if lane:
                        free = [i for i in range(self.conf['gpus']) if i not in gpus_used]
                        if not free:
                            break
                    elif threads and threads + job['threads'] > self.conf['cpu_slots']:
                        break
                    if lane:
                        job['gpu_index'] = free[0]
                        gpus_used.add(free[0])
                    threads += job['threads']
                    try:
                        self.launch(job)
                    except OSError as e:
                        job.update(state='failed', finished=time.time(), message='Could not start: %s' % e)
                        self.save(job)

    def info(self):
        gpu = None
        try:
            r = subprocess.run(['nvidia-smi', '--query-gpu=name,utilization.gpu,memory.used,memory.total',
                                '--format=csv,noheader,nounits'], capture_output=True, text=True, timeout=5)
            gpu = [dict(zip(('name', 'util', 'mem_used', 'mem_total'), [x.strip() for x in ln.split(',')]))
                   for ln in r.stdout.splitlines() if ln.strip()]
        except (OSError, subprocess.TimeoutExpired):
            pass
        du = shutil.disk_usage(self.conf['jobs_dir'])
        return {'service': 'bluemolecule-jobs', 'version': VERSION, 'api': API, 'features': FEATURES, 'name': self.conf['name'], 'host': os.uname().nodename,
                'programs': self.programs(), 'cpu_slots': self.conf['cpu_slots'], 'gpus': self.conf['gpus'],
                'gpu': gpu, 'jobs_dir': self.conf['jobs_dir'], 'disk_free': du.free, 'time': time.time(),
                'telegram': self.tg.status()}

# ----------------------------------------------------------------------------------------------- Telegram
# the level from which each event is sent (a job's own level, set when it is sent, wins over the server's)
EVENT_LEVEL = {'failed': 'quiet', 'interrupted': 'quiet', 'disk': 'quiet',
               'started': 'normal', 'done': 'normal', 'cancelled': 'normal',
               'queued': 'verbose', 'progress': 'verbose',
               'uploading': 'debug', 'service': 'debug'}
ICON = {'started': '▶️', 'done': '✅', 'failed': '❌', 'cancelled': '⏹', 'interrupted': '⚠️', 'queued': '🕒',
        'progress': '⏳', 'uploading': '📤', 'service': 'ℹ️', 'disk': '💾'}
LABEL = {'orca': 'ORCA', 'gaussian': 'Gaussian', 'amber': 'Amber', 'gromacs': 'GROMACS'}


def read_secret(path):
    try:
        with open(path) as f:
            return f.read().strip()
    except OSError:
        return ''


def duration(s):
    s = max(0, int(s or 0))
    if s < 60:
        return '%d s' % s
    if s < 3600:
        return '%d min' % (s // 60)
    if s < 86400:
        return '%d h %d min' % (s // 3600, s % 3600 // 60)
    return '%d d %d h' % (s // 86400, s % 86400 // 3600)


def short_id(job):
    return job['id'].rsplit('-', 1)[-1]


class Telegram:
    """Messages about the jobs to one Telegram chat, and that chat's commands. The bot token is read from its own file
    and used only in requests to the Bot API: it is never logged, stored elsewhere or sent to clients. Messages go
    out from a thread of their own, so a slow or unreachable Telegram never holds up the jobs."""

    def __init__(self, conf, svc):
        tc = conf['telegram']
        self.svc, self.name = svc, conf['name']
        self.level, self.chat = tc['level'], tc['chat_id']
        self.token = read_secret(tc['token_file'])
        self.api = str(tc['api_base']).rstrip('/')
        self.commands, self.allow_cancel = bool(tc['commands']), bool(tc['allow_cancel'])
        self.every = max(1, int(tc['progress_every']))
        self.heartbeat = max(1, float(tc['heartbeat_minutes'])) * 60
        self.check_every = max(0.2, float(tc['check_every']))
        self.enabled = bool(self.token and self.chat and self.level != 'off')
        self.q = queue.Queue()
        self.started = time.time()
        self.asked = {}       # job id -> when /cancel was asked (the confirmation must follow within 2 minutes)
        self.marks = {}       # job id -> (last progress milestone sent, time of the last progress message)
        self.disk_warned = 0
        self.sent = 0

    def status(self):
        return {'enabled': self.enabled, 'level': self.level if self.enabled else 'off',
                'commands': self.enabled and self.commands, 'cancel': self.enabled and self.commands and self.allow_cancel}

    def start_threads(self):
        if not self.enabled:
            return
        for target in (self.sender, self.monitor) + ((self.poller,) if self.commands else ()):
            threading.Thread(target=target, daemon=True).start()

    # -- the Bot API
    def call(self, method, params, timeout=30):
        req = urllib.request.Request('%s/bot%s/%s' % (self.api, self.token, method), data=json.dumps(params).encode(),
                                     headers={'Content-Type': 'application/json'})
        try:
            with urllib.request.urlopen(req, timeout=timeout) as r:
                out = json.loads(r.read().decode('utf-8'))
        except urllib.error.HTTPError as e:   # Telegram explains in the body (never log the URL: it has the token)
            try:
                out = json.loads(e.read().decode('utf-8'))
            except ValueError:
                out = {'ok': False, 'description': 'HTTP %d' % e.code}
        if not out.get('ok'):
            err = RuntimeError(out.get('description') or 'Telegram refused the request')
            err.retry_after = (out.get('parameters') or {}).get('retry_after')
            raise err
        return out.get('result')

    def send(self, text, chat=None):
        """Queued; the sender thread delivers it."""
        if self.enabled:
            self.q.put((chat or self.chat, text[:4000]))

    def sender(self):
        while True:
            chat, text = self.q.get()
            for attempt in range(4):
                try:
                    self.call('sendMessage', {'chat_id': chat, 'text': text, 'parse_mode': 'HTML', 'disable_web_page_preview': True})
                    self.sent += 1
                    break
                except Exception as e:   # noqa: BLE001  (network, Telegram): wait and try again, then give up on this one
                    wait = getattr(e, 'retry_after', None) or 5 * (attempt + 1)
                    log('telegram: could not send (%s); %s' % (type(e).__name__, 'retrying in %ss' % wait if attempt < 3 else 'dropped'))
                    if attempt < 3:
                        time.sleep(min(float(wait), 60))

    # -- events
    def wants(self, job, event):
        lvl = (job or {}).get('notify') or self.level
        return LEVELS.index(lvl) >= LEVELS.index(EVENT_LEVEL[event]) if lvl in LEVELS else False

    def event(self, event, job=None, extra=''):
        if not self.enabled or not self.wants(job, event):
            return
        e = html.escape
        if job is None:
            self.send('%s <b>%s</b>: %s' % (ICON[event], e(self.name), e(extra)))
            return
        label = self.svc.specs.get(job['program'], {}).get('label') or LABEL.get(job['program'], job['program'])
        head = '%s <b>%s</b> (%s) ' % (ICON[event], e(job['name']), e(label))
        sid = short_id(job)
        if event == 'started':
            where = ['%d thread%s' % (job['threads'], 's' if job['threads'] > 1 else '')]
            if job['gpu']:
                where.append('GPU %s' % job.get('gpu_index', ''))
            msg = head + 'started on %s · %s\n/status_%s' % (e(self.name), ', '.join(where), sid)
        elif event == 'done':
            msg = head + 'finished on %s after %s' % (e(self.name), duration(job.get('finished', 0) - job.get('started', 0)))
            res = self.result(job)
            if res:
                msg += '\n' + e(res)
        elif event in ('failed', 'interrupted'):
            msg = head + ('failed' if event == 'failed' else 'was interrupted') + ' on %s' % e(self.name)
            if job.get('started'):
                msg += ' after %s' % duration(job.get('finished', 0) - job['started'])
            if job.get('message'):
                msg += '\n' + e(job['message'])
            tail = self.tail(job)
            if tail:
                msg += '\n<pre>%s</pre>' % e(tail)
        elif event == 'cancelled':
            msg = head + 'was cancelled on %s' % e(self.name)
        elif event == 'queued':
            ahead = sum(1 for j in self.svc.jobs.values() if j['state'] == 'queued' and j.get('queued', 0) < job.get('queued', 0))
            msg = head + 'is queued on %s%s\n/status_%s' % (e(self.name), ' (%d ahead)' % ahead if ahead else '', sid)
        elif event == 'uploading':
            msg = head + 'is waiting for %d file%s' % (len(job.get('expect', [])), 's' if len(job.get('expect', [])) != 1 else '')
        else:   # progress
            msg = head + e(extra)
        self.send(msg)

    def result(self, job):
        p = progress_of(job['program'], self.svc.output_path(job))
        bits = []
        if p.get('energy') is not None:
            bits.append('E = %.6f Eh' % p['energy'])
        if p.get('cycle') is not None:
            bits.append('%d optimisation step%s' % (p['cycle'], 's' if p['cycle'] != 1 else ''))
        if p.get('ns_day') is not None:
            bits.append('%s ns/day' % p['ns_day'])
        if p.get('normal'):
            bits.append('normal termination')
        return ', '.join(bits)

    def tail(self, job, lines=8):
        """The last lines of job.log and of the output: what went wrong, usually."""
        out = []
        for path in (os.path.join(self.svc.jdir(job), 'job.log'), self.svc.output_path(job)):
            if path and os.path.isfile(path):
                t = [ln.rstrip() for ln in tail_bytes(path, 3000).splitlines() if ln.strip()][-lines:]
                if t:
                    out.append('== %s\n%s' % (os.path.basename(path), '\n'.join(t)))
        return '\n'.join(out)[-2500:]

    def progress_text(self, job, p):
        bits = []
        if p.get('percent') is not None:
            bits.append('%s %%' % (int(p['percent']) if p['percent'] >= 10 else p['percent']))
        if p.get('ns_day') is not None:
            bits.append('%s ns/day' % p['ns_day'])
        if p.get('cycle') is not None:
            bits.append(('step %d' if job['program'] == 'gaussian' else 'cycle %d') % p['cycle'])
        if p.get('energy') is not None:
            bits.append('E = %.6f' % p['energy'])
        if job.get('started') and p.get('percent'):
            spent = time.time() - job['started']
            if 0 < p['percent'] < 100:
                bits.append('about %s left' % duration(spent * (100 - p['percent']) / p['percent']))
        return ' · '.join(bits) or 'running for %s' % duration(time.time() - job.get('started', time.time()))

    def monitor(self):
        """Progress messages (verbose: at each milestone of a job that knows its length, else every hour; debug:
        every 10 minutes) and a warning when the jobs' disk gets full."""
        while True:
            time.sleep(self.check_every)
            try:
                with self.svc.lock:
                    running = [j for j in self.svc.jobs.values() if j['state'] == 'running']
                for job in running:
                    if not self.wants(job, 'progress'):
                        continue
                    p = progress_of(job['program'], self.svc.output_path(job))
                    mark, at = self.marks.get(job['id'], (0, job.get('started', time.time())))
                    debug = ((job.get('notify') or self.level) == 'debug')
                    if p.get('percent') is not None:
                        m = int(p['percent'] // self.every) * self.every
                        if self.every <= m < 100 and m > mark:
                            self.event('progress', job, self.progress_text(job, p))
                            self.marks[job['id']] = (m, time.time())
                            continue
                    if time.time() - at >= (600 if debug else self.heartbeat) and (debug or p.get('percent') is None):
                        self.event('progress', job, self.progress_text(job, p))
                        self.marks[job['id']] = (mark, time.time())
                du = shutil.disk_usage(self.svc.conf['jobs_dir'])
                if (du.free < 10e9 or du.free < 0.05 * du.total) and time.time() - self.disk_warned > 86400:
                    self.disk_warned = time.time()
                    self.event('disk', None, 'only %.1f GB free where the jobs write (%s)' % (du.free / 1e9, self.svc.conf['jobs_dir']))
            except Exception as e:   # noqa: BLE001  (never let the monitor die)
                log('telegram monitor:', type(e).__name__, e)

    # -- commands from the chat
    def poller(self):
        offset = None
        try:
            self.call('setMyCommands', {'commands': [
                {'command': 'jobs', 'description': 'The latest jobs and how far they got'},
                {'command': 'help', 'description': 'What this bot can do'}]})
        except Exception as e:   # noqa: BLE001
            log('telegram: could not set the command menu (%s)' % type(e).__name__)
        while True:
            try:
                ups = self.call('getUpdates', {'timeout': 50, 'offset': offset, 'allowed_updates': ['message']}, timeout=65)
            except Exception as e:   # noqa: BLE001
                log('telegram: no updates (%s); trying again in 15 s' % type(e).__name__)
                time.sleep(15)
                continue
            for u in ups or []:
                offset = u['update_id'] + 1
                m = u.get('message') or {}
                if str((m.get('chat') or {}).get('id')) != self.chat:
                    continue   # only your chat; anyone else is ignored
                if m.get('date', 0) < self.started - 5:
                    continue   # sent before this service started: never act on old commands
                text = (m.get('text') or '').strip()
                if text.startswith('/'):
                    try:
                        self.send(self.command(text))
                    except Exception as e:   # noqa: BLE001
                        self.send('Something went wrong: %s' % html.escape(str(e)))

    def find(self, key):
        key = key.strip().lower()
        with self.svc.lock:
            hits = [j for j in self.svc.jobs.values() if j['id'] == key or short_id(j) == key]
        return hits

    def command(self, text):
        e = html.escape
        words = text.split()
        head = words[0].split('@')[0].lower()   # /jobs@MyBot in groups
        parts = head[1:].split('_')
        cmd, args = parts[0], parts[1:] + [w.lower() for w in words[1:]]
        if cmd in ('start', 'help'):
            return ('BlueMolecule Jobs on <b>%s</b>\n/jobs: the latest jobs\n/status_<i>id</i>: one job (the id is the 4 '
                    'characters after its name in /jobs)%s\nMessages arrive at the level set on the server (%s), or the one '
                    'chosen for each job.') % (e(self.name), '\n/cancel_<i>id</i>: cancel a job (asks first)' if self.allow_cancel else '', self.level)
        if cmd == 'jobs':
            with self.svc.lock:
                jobs = sorted(self.svc.jobs.values(), key=lambda j: j.get('created', 0), reverse=True)[:12]
            if not jobs:
                return 'No jobs on <b>%s</b>.' % e(self.name)
            rows = []
            for j in jobs:
                p = progress_of(j['program'], self.svc.output_path(j)) if j['state'] == 'running' else {}
                rows.append('%s <b>%s</b> · %s%s\n   /status_%s' % (ICON.get({'running': 'started'}.get(j['state'], j['state']), '•'),
                            e(j['name']), j['state'], (' · ' + e(self.progress_text(j, p))) if p else '', short_id(j)))
            return 'Jobs on <b>%s</b>:\n%s' % (e(self.name), '\n'.join(rows))
        if cmd in ('status', 'cancel'):
            if not args:
                return 'Which job? Send /%s_<i>id</i>; /jobs lists them.' % cmd
            hits = self.find(args[0])
            if not hits:
                return 'No job %s on %s: /jobs lists them.' % (e(args[0]), e(self.name))
            if len(hits) > 1:
                return 'Several jobs match %s: use the whole id.\n%s' % (e(args[0]), '\n'.join(e(j['id']) for j in hits))
            job = hits[0]
            if cmd == 'status':
                return self.describe(job)
            if not self.allow_cancel:
                return 'Cancelling from Telegram is switched off on this server.'
            if job['state'] not in ('uploading', 'queued', 'running'):
                return '“%s” is %s: nothing to cancel.' % (e(job['name']), job['state'])
            if len(args) > 1 and args[1] == 'yes':
                if time.time() - self.asked.get(job['id'], 0) > 120:
                    return 'Ask first with /cancel_%s, then confirm within 2 minutes.' % short_id(job)
                self.asked.pop(job['id'], None)
                self.svc.cancel(job)
                return 'Cancelling “%s”…' % e(job['name'])
            self.asked[job['id']] = time.time()
            return 'Cancel “%s” (%s%s)? Send /cancel_%s_yes within 2 minutes.' % (
                e(job['name']), job['state'], ' for %s' % duration(time.time() - job['started']) if job.get('started') and job['state'] == 'running' else '', short_id(job))
        return 'Unknown command. /help lists what this bot does.'

    def describe(self, job):
        e = html.escape
        p = progress_of(job['program'], self.svc.output_path(job))
        label = self.svc.specs.get(job['program'], {}).get('label') or job['program']
        rows = ['<b>%s</b> (%s) on %s' % (e(job['name']), e(label), e(self.name)), 'state: %s' % job['state']]
        if job['state'] == 'running':
            rows.append('running for %s · %s' % (duration(time.time() - job['started']), e(self.progress_text(job, p))))
        elif job['state'] in FINISHED and job.get('started') and job.get('finished'):
            rows.append('ran for %s' % duration(job['finished'] - job['started']))
            r = self.result(job)
            if r:
                rows.append(e(r))
        if job.get('message'):
            rows.append(e(job['message']))
        rows.append('%d thread%s%s · id %s' % (job['threads'], 's' if job['threads'] > 1 else '', ' · GPU' if job['gpu'] else '', e(job['id'])))
        if job['state'] in ('running', 'failed', 'interrupted'):
            t = self.tail(job, 6)
            if t:
                rows.append('<pre>%s</pre>' % e(t))
        if job['state'] in ('uploading', 'queued', 'running') and self.allow_cancel:
            rows.append('/cancel_%s' % short_id(job))
        return '\n'.join(rows)


def telegram_setup(conf_path):
    """Connects a bot of yours: asks for its token, finds your chat when you message the bot, saves both, sends a test."""
    conf = load_config(conf_path)
    tc = conf['telegram']
    ask = getpass.getpass if sys.stdin.isatty() else (lambda prompt: (print(prompt, end='', flush=True), sys.stdin.readline())[1])
    print('1. In Telegram, open @BotFather, send /newbot and follow its questions. It gives you a token like\n'
          '   123456789:AAH...   (it lets anyone who has it act as your bot: keep it private).')
    token = ask('2. Paste the token here (it is not shown): ').strip()
    if not re.match(r'^\d+:[A-Za-z0-9_-]{20,}$', token):
        raise SystemExit('That does not look like a bot token (digits, a colon, then letters).')
    probe = Telegram.__new__(Telegram)
    probe.token, probe.api = token, str(tc['api_base']).rstrip('/')
    try:
        me = probe.call('getMe', {})
    except Exception as e:   # noqa: BLE001
        raise SystemExit('Telegram did not accept the token: %s' % e)
    print('   Bot found: @%s' % me.get('username'))
    print('3. Now send any message (for example "hello") to @%s from your own Telegram account. Waiting up to 3 minutes...' % me.get('username'))
    chat, offset, until = None, None, time.time() + 180
    while not chat and time.time() < until:
        try:
            ups = probe.call('getUpdates', {'timeout': 20, 'offset': offset, 'allowed_updates': ['message']}, timeout=30)
        except Exception as e:   # noqa: BLE001
            print('   (no answer from Telegram: %s; trying again)' % e)
            time.sleep(5)
            continue
        for u in ups or []:
            offset = u['update_id'] + 1
            m = u.get('message') or {}
            if (m.get('chat') or {}).get('type') == 'private':
                chat, who = str(m['chat']['id']), m['chat'].get('first_name') or m['chat'].get('username') or ''
    if not chat:
        raise SystemExit('No message arrived. Run --telegram-setup again and message the bot while it waits.')
    probe.call('getUpdates', {'offset': offset, 'timeout': 0})   # mark it read: the service will not see it as a command
    os.makedirs(os.path.dirname(tc['token_file']), exist_ok=True)
    fd = os.open(tc['token_file'], os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o600)
    with os.fdopen(fd, 'w') as f:
        f.write(token + '\n')
    os.chmod(tc['token_file'], 0o600)
    raw = {}
    if os.path.exists(conf_path):
        with open(conf_path) as f:
            raw = json.load(f)
    t = raw.get('telegram') or {}
    t.update(chat_id=chat, level=t.get('level', 'normal'), commands=t.get('commands', True))
    raw['telegram'] = t
    os.makedirs(os.path.dirname(conf_path), exist_ok=True)
    tmp = conf_path + '.tmp'
    with open(tmp, 'w') as f:
        json.dump(raw, f, indent=2)
    os.replace(tmp, conf_path)
    probe.call('sendMessage', {'chat_id': chat, 'text': '✅ BlueMolecule Jobs on %s will send its messages here.' % conf['name']})
    print('4. Chat %s%s saved; a test message is on its way. Messages: level "%s" (change "level" under "telegram" in %s).'
          % (chat, ' (%s)' % who if who else '', t['level'], conf_path))
    print('   Restart the service to start them:  systemctl --user restart bluemolecule-jobs')
    return 0


# ----------------------------------------------------------------------------------------------- HTTP
class Handler(BaseHTTPRequestHandler):
    server_version = 'BlueMoleculeJobs/' + VERSION
    protocol_version = 'HTTP/1.1'
    svc = None

    def log_message(self, fmt, *args):
        pass

    def send(self, status, body=b'', ctype='application/json', extra=None):
        if isinstance(body, (dict, list)):
            body = json.dumps(body).encode()
        self.send_response(status)
        self.send_header('Content-Type', ctype)
        self.send_header('Content-Length', str(len(body)))
        self.send_header('Cache-Control', 'no-store')
        if self.close_connection:
            self.send_header('Connection', 'close')
        self.cors()
        for k, v in (extra or {}).items():
            self.send_header(k, v)
        self.end_headers()
        if self.command != 'HEAD':
            self.wfile.write(body)

    def cors(self):
        # the token travels in a header, never in a cookie: any page may ask, only the token holder gets answers
        self.send_header('Access-Control-Allow-Origin', '*')
        self.send_header('Access-Control-Allow-Headers', 'Authorization, Content-Type')
        self.send_header('Access-Control-Allow-Methods', 'GET, POST, PUT, DELETE, OPTIONS')
        self.send_header('Access-Control-Expose-Headers', 'X-File-Size')
        self.send_header('Access-Control-Max-Age', '600')
        # browsers ask before a page reaches a private-network address (Chromium's Private Network Access)
        self.send_header('Access-Control-Allow-Private-Network', 'true')

    def do_OPTIONS(self):
        self.send(204)

    def authorized(self):
        got = self.headers.get('Authorization', '')
        ok = got.startswith('Bearer ') and hmac.compare_digest(got[7:].strip().encode(), self.svc.token.encode())
        logins = self.svc.conf.get('allowed_logins') or []
        if ok and logins and self.headers.get('Tailscale-User-Login', '') not in logins:
            ok = False
        return ok

    def body_json(self):
        n = int(self.headers.get('Content-Length') or 0)
        if n > JSON_MAX:
            raise ApiError(413, 'The request is too large (%d MB at most).' % (JSON_MAX >> 20))
        try:
            return json.loads(self.rfile.read(n) or b'{}')
        except ValueError:
            raise ApiError(400, 'The request is not JSON.')

    def route(self):
        u = urllib.parse.urlsplit(self.path)
        q = urllib.parse.parse_qs(u.query)
        parts = [urllib.parse.unquote(p) for p in u.path.strip('/').split('/')]
        if parts[0] != 'api':
            raise ApiError(404, 'Not found.')
        if not self.authorized():
            # the body of a refused upload is not read: the connection closes after this answer
            raise ApiError(401, 'Wrong or missing token.')
        svc, m, p = self.svc, self.command, parts[1:]
        if p == ['info'] and m == 'GET':
            return svc.info()
        if p == ['jobs'] and m == 'GET':
            with svc.lock:
                jobs = sorted(svc.jobs.values(), key=lambda j: j['created'], reverse=True)
                return {'jobs': [svc.summary(j) for j in jobs], 'time': time.time()}
        if p == ['jobs'] and m == 'POST':
            return svc.summary(svc.create(self.body_json()), True)
        if len(p) >= 2 and p[0] == 'jobs':
            job = svc.jobs.get(p[1])
            if not job:
                raise ApiError(404, 'There is no job %s (deleted?).' % p[1])
            if len(p) == 2 and m == 'GET':
                return svc.summary(job, True)
            if len(p) == 2 and m == 'DELETE':
                svc.delete(job)
                return {'deleted': job['id']}
            if len(p) == 3 and m == 'POST' and p[2] in ('start', 'cancel', 'rerun'):
                self.body_json()
                return svc.summary(getattr(svc, p[2])(job), True)
            if len(p) == 4 and p[2] == 'files':
                name = safe_name(p[3])
                if m == 'PUT':
                    size = svc.upload(job, name, int(q.get('offset', ['0'])[0]), self.rfile, int(self.headers.get('Content-Length') or 0))
                    return {'name': name, 'size': size}
                if m == 'GET':
                    tail = int(q['tail'][0]) if 'tail' in q else None
                    return self.file(job, name, int(q.get('offset', ['0'])[0]), int(q.get('max', [str(16 << 20)])[0]), tail)
        raise ApiError(404, 'Not found.')

    def file(self, job, name, offset, size, tail=None):
        """A piece of a file of the job: from offset, at most size bytes; tail=N: its last N bytes. X-File-Size is the
        whole size (so a client can follow a growing output from where it stopped)."""
        path = os.path.join(self.svc.jdir(job), name)
        if not os.path.isfile(path) or name == 'job.json':
            raise ApiError(404, 'No file "%s" in this job (yet).' % name)
        total = os.path.getsize(path)
        if tail is not None:
            offset, size = max(0, total - max(0, tail)), tail
        offset, size = max(0, min(offset, total)), max(0, min(size, CHUNK_MAX))
        with open(path, 'rb') as f:
            f.seek(offset)
            data = f.read(size)
        self.send(200, data, 'application/octet-stream', {'X-File-Size': str(total)})
        return None

    def handle_any(self):
        try:
            out = self.route()
            if out is not None:
                self.send(200, out)
        except ApiError as e:
            self.failed(e.status, str(e))
        except (ValueError, KeyError) as e:
            self.failed(400, 'Bad request: %s' % e)
        except Exception as e:   # noqa: BLE001 - an answer instead of a dropped connection
            log('error', self.command, self.path, repr(e))
            self.failed(500, 'The job service failed: %s' % e)

    def failed(self, status, message):
        # a request that failed may have left part of its body unread: this connection cannot serve another one
        if self.command in ('PUT', 'POST'):
            self.close_connection = True
        self.send(status, {'error': message})

    do_GET = do_POST = do_PUT = do_DELETE = handle_any


def serve(conf):
    svc = Service(conf)
    host, port = conf['listen'].rsplit(':', 1)
    Handler.svc = svc
    httpd = ThreadingHTTPServer((host.strip('[]'), int(port)), Handler)
    httpd.daemon_threads = True
    if conf['tls_cert']:
        # HTTPS of its own; each connection's handshake happens in its own thread (not in the accepting one)
        ctx = ssl.SSLContext(ssl.PROTOCOL_TLS_SERVER)
        ctx.minimum_version = ssl.TLSVersion.TLSv1_2
        ctx.load_cert_chain(conf['tls_cert'], conf['tls_key'] or None)
        httpd.socket = ctx.wrap_socket(httpd.socket, server_side=True, do_handshake_on_connect=False)
    log('BlueMolecule Jobs %s on %s%s, jobs in %s, %d CPU slots, %d GPU(s)' % (VERSION, 'https://' if conf['tls_cert'] else 'http://', conf['listen'],
                                                                             conf['jobs_dir'], conf['cpu_slots'], conf['gpus']))
    threading.Thread(target=svc.programs, kwargs={'force': True}, daemon=True).start()
    svc.kick()
    running = sum(1 for j in svc.jobs.values() if j['state'] == 'running')
    svc.tg.event('service', None, 'the jobs server %s started; %d job%s running' % (VERSION, running, '' if running == 1 else 's'))
    # shutdown() waits for serve_forever(), which runs in this (the signal's) thread: ask from another one
    signal.signal(signal.SIGTERM, lambda *a: threading.Thread(target=httpd.shutdown, daemon=True).start())
    try:
        httpd.serve_forever()
    finally:
        httpd.server_close()
        log('stopped (running jobs go on)')


def link0(name, nproc, mem):
    """bm-link0: set %NProcShared and %Mem of a Gaussian input in the job's folder (the current directory)."""
    if not NAME_RE.match(name) or not os.path.isfile(name):
        print('bm-link0: there is no input "%s" in the job folder' % name, file=sys.stderr)
        return 2
    if not re.match(r'^\d{1,4}$', nproc) or not re.match(r'^\d+(MB|GB|MW|GW)$', mem, re.I):
        print('bm-link0: write bm-link0 INPUT NPROC MEM (e.g. 8 16GB)', file=sys.stderr)
        return 2
    with open(name) as f:
        lines = f.read().splitlines()
    keep = [ln for ln in lines if not re.match(r'^\s*%(nproc\w*|cpu|mem)\s*=', ln, re.I)]
    with open(name, 'w') as f:
        f.write('\n'.join(['%%NProcShared=%d' % int(nproc), '%%Mem=%s' % mem] + keep) + '\n')
    print('bm-link0: %s runs with %d threads and %s' % (name, int(nproc), mem))
    return 0


def leap_bonds(tleap_in, bonds):
    """bm-leap-bonds: add bond lines (disulfides…) to a tleap input, after its "x = loadpdb" line; "mol." in them
    becomes the input's own variable name."""
    for n in (tleap_in, bonds):
        if not NAME_RE.match(n) or not os.path.isfile(n):
            print('bm-leap-bonds: there is no file "%s" in the job folder' % n, file=sys.stderr)
            return 2
    with open(bonds) as f:
        add = [ln.strip() for ln in f if ln.strip()]
    if not add or not all(re.match(r'^bond\s+mol\.\d+\.[A-Za-z0-9\'*]+\s+mol\.\d+\.[A-Za-z0-9\'*]+$', ln) for ln in add):
        print('bm-leap-bonds: %s should hold lines like "bond mol.12.SG mol.45.SG"' % bonds, file=sys.stderr)
        return 2
    with open(tleap_in) as f:
        lines = f.read().splitlines()
    k = next((i for i, ln in enumerate(lines) if re.match(r'^\s*\w+\s*=\s*loadpdb\b', ln, re.I)), None)
    if k is None:
        print('bm-leap-bonds: %s has no "x = loadpdb file" line' % tleap_in, file=sys.stderr)
        return 2
    var = re.match(r'^\s*(\w+)', lines[k]).group(1)
    add = [ln.replace('mol.', var + '.') for ln in add]
    lines[k + 1:k + 1] = add
    with open(tleap_in, 'w') as f:
        f.write('\n'.join(lines) + '\n')
    print('bm-leap-bonds: %d line%s added to %s: %s' % (len(add), '' if len(add) == 1 else 's', tleap_in, '; '.join(add)))
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description='BlueMolecule Jobs server: runs calculations on this machine for BlueMolecule.')
    ap.add_argument('--config', default=CONFIG, help='settings file (default %(default)s)')
    ap.add_argument('--check', action='store_true', help='show the settings and the programs found, then stop')
    ap.add_argument('--telegram-setup', action='store_true', help='connect a Telegram bot of yours (asks for its token)')
    ap.add_argument('--telegram-test', action='store_true', help='send a test message to the Telegram chat')
    ap.add_argument('--link0', nargs=3, metavar=('INPUT', 'NPROC', 'MEM'), help=argparse.SUPPRESS)          # bm-link0, in jobs
    ap.add_argument('--leap-bonds', nargs=2, metavar=('TLEAP_IN', 'BONDS'), help=argparse.SUPPRESS)        # bm-leap-bonds, in jobs
    a = ap.parse_args(argv)
    if a.link0:
        return link0(*a.link0)
    if a.leap_bonds:
        return leap_bonds(*a.leap_bonds)
    if a.telegram_setup:
        return telegram_setup(a.config)
    conf = load_config(a.config)
    if a.telegram_test:
        tg = Telegram(conf, None)
        if not tg.enabled:
            raise SystemExit('Telegram is not set up (or its level is "off"): run --telegram-setup first.')
        tg.call('sendMessage', {'chat_id': tg.chat, 'text': '🔔 Test message from BlueMolecule Jobs on %s (level: %s).' % (conf['name'], tg.level)})
        print('Sent: check the chat.')
        return 0
    if a.check:
        svc = Service(conf, background=False)
        print('settings  ', a.config if os.path.exists(a.config) else a.config + ' (missing: defaults)')
        print('name      ', conf['name'], '| version', VERSION, '(interface %d)' % API)
        print('listens on', ('https://' if conf['tls_cert'] else 'http://') + conf['listen'], '| jobs in', conf['jobs_dir'],
              '| CPU slots', conf['cpu_slots'], '| GPUs', conf['gpus'])
        for k in ('tls_cert', 'tls_key'):
            if conf[k] and not os.path.isfile(conf[k]):
                print('  %s: %s is missing' % (k, conf[k]))
        for pid_, r in svc.programs(force=True).items():
            what = 'ready: ' + ', '.join('%s' % v for v in r['found'].values()) if r['ready'] else 'NOT READY: ' + r['problem']
            print('  %-9s %s' % (r['label'], what))
        t = conf['telegram']
        print('telegram  ', ('on: chat %s, level %s%s' % (t['chat_id'], t['level'], ', commands' if t['commands'] else '')) if svc.tg.enabled
              else 'off' + (' (no token in %s)' % t['token_file'] if t['chat_id'] and not svc.tg.token else ' (--telegram-setup)'))
        return 0
    serve(conf)
    return 0


if __name__ == '__main__':
    sys.exit(main())
