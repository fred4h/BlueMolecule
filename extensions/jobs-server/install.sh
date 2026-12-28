#!/usr/bin/env bash
# Installs the BlueMolecule Jobs server on THIS machine, for you only (no root needed). Run it on the computer that
# should run the calculations, from a copy of this folder:
#
#     bash install.sh                  install or update, and start the service
#     bash install.sh --port 8791      the port for a first install (default 8790)
#     bash install.sh --no-systemd     install without a systemd user service (it prints how to start it)
#     bash install.sh --uninstall      stop the service and remove it (your jobs, settings and token stay)
#
# The first time, it writes ~/.config/bluemolecule-jobs/config.json with the programs it finds in your login shell
# (ORCA, Gaussian, Amber, GROMACS); README.md explains how to change it and add other programs. It never runs sudo:
# commands that need it are printed for you to run.
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
APP_DIR="$HOME/.local/share/bluemolecule-jobs"
CONF_DIR="$HOME/.config/bluemolecule-jobs"
CONF="$CONF_DIR/config.json"
UNIT_DIR="$HOME/.config/systemd/user"
UNIT="$UNIT_DIR/bluemolecule-jobs.service"
PORT=8790
SYSTEMD=1
UNINSTALL=0

while [ $# -gt 0 ]; do
  case "$1" in
    --port) PORT="${2:-}"; shift ;;
    --port=*) PORT="${1#--port=}" ;;
    --no-systemd) SYSTEMD=0 ;;
    --uninstall) UNINSTALL=1 ;;
    -h|--help) sed -n '2,12p' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
    *) echo "Unknown option: $1 (see --help)" >&2; exit 2 ;;
  esac
  shift
done
case "$PORT" in ''|*[!0-9]*) echo "--port needs a number." >&2; exit 2 ;; esac

has_user_systemd() { command -v systemctl >/dev/null 2>&1 && systemctl --user show-environment >/dev/null 2>&1; }

if [ "$UNINSTALL" = 1 ]; then
  if has_user_systemd; then
    systemctl --user disable --now bluemolecule-jobs 2>/dev/null || true
    rm -f "$UNIT"
    systemctl --user daemon-reload 2>/dev/null || true
  fi
  pkill -f "$APP_DIR/bluemolecule-jobs.py" 2>/dev/null || true
  rm -f "$APP_DIR/bluemolecule-jobs.py"
  echo "The BlueMolecule Jobs server is removed. Kept: $CONF_DIR (settings, token) and the jobs folder named in"
  echo "config.json. Jobs that were running go on."
  if command -v tailscale >/dev/null 2>&1; then
    echo "If Tailscale served it, stop that with:  sudo tailscale serve --https=443 off"
  fi
  exit 0
fi

PY="$(command -v python3 || true)"
[ -n "$PY" ] || { echo "python3 is needed (3.8 or newer)." >&2; exit 1; }
"$PY" -c 'import sys; sys.exit(0 if sys.version_info >= (3, 8) else 1)' || { echo "Python 3.8 or newer is needed ($("$PY" -V))." >&2; exit 1; }
[ "$(uname -s)" = Linux ] || echo "Note: this server is made for Linux; on $(uname -s) it is untested." >&2
if [ "$SYSTEMD" = 1 ] && ! has_user_systemd; then
  echo "systemd user services are not available here: installing without one (see the end for how to start it)."
  SYSTEMD=0
fi

mkdir -p "$APP_DIR" "$CONF_DIR"
install -m 0755 "$HERE/bluemolecule-jobs.py" "$APP_DIR/bluemolecule-jobs.py"

if [ ! -f "$CONF" ]; then
  echo "Looking for ORCA, Gaussian, Amber and GROMACS in your login shell…"
  # a login, interactive shell reads ~/.bash_profile, ~/.bashrc and /etc/profile.d, where programs are usually set
  # up; only the lines between the markers count (the shell may print other things)
  found="$(bash -lic 'echo "@@BM"; for e in orca g16 g09 gmx gmx_mpi pmemd.cuda pmemd sander cpptraj mpirun; do p=$(command -v "$e" 2>/dev/null) && echo "$e=$p"; done; echo "AMBERHOME=${AMBERHOME:-}"; echo "@@END"' 2>/dev/null </dev/null | sed -n '/^@@BM$/,/^@@END$/p' || true)"
  FOUND="$found" "$PY" - "$CONF" "$PORT" <<'PYEOF'
import glob, json, os, re, sys
conf_path, port = sys.argv[1], sys.argv[2]
found = dict(l.split('=', 1) for l in os.environ.get('FOUND', '').splitlines() if '=' in l and l.split('=', 1)[1])
progs, notes = {}, []
real = lambda p: os.path.realpath(p)
if found.get('orca'):
    d = os.path.dirname(real(found['orca']))
    # /usr/bin/orca is often the GNOME screen reader: the ORCA of quantum chemistry has its orca_* programs beside it
    if glob.glob(os.path.join(d, 'orca_*')):
        setup = ['export PATH=%s:$PATH' % d, 'export LD_LIBRARY_PATH=%s:${LD_LIBRARY_PATH:-}' % d]
        if found.get('mpirun'):   # parallel ORCA runs need OpenMPI
            m = os.path.dirname(os.path.dirname(real(found['mpirun'])))
            setup += ['export PATH=%s/bin:$PATH' % m, 'export LD_LIBRARY_PATH=%s/lib:$LD_LIBRARY_PATH' % m]
        progs['orca'] = {'setup': setup, 'exe': os.path.join(d, 'orca')}
    else:
        notes.append('%s is not the ORCA of quantum chemistry (no orca_* programs beside it): ORCA left out' % found['orca'])
for g in ('g16', 'g09'):
    if found.get(g):
        root = os.path.dirname(os.path.dirname(real(found[g])))
        progs['gaussian'] = {'setup': ['export %sroot=%s' % (g, root), 'source $%sroot/%s/bsd/%s.profile' % (g, g, g)], 'exe': g}
        break
# Amber: the amber.sh of $AMBERHOME, else of the pmemd/sander/cpptraj in the shell, else one in a usual place
amber = None
if found.get('AMBERHOME') and os.path.isfile(os.path.join(found['AMBERHOME'], 'amber.sh')):
    amber = os.path.join(found['AMBERHOME'], 'amber.sh')
for e in ('pmemd.cuda', 'pmemd', 'sander', 'cpptraj'):
    if not amber and found.get(e):
        f = os.path.join(os.path.dirname(os.path.dirname(real(found[e]))), 'amber.sh')
        amber = f if os.path.isfile(f) else None
if not amber:
    def natural(p):
        return [int(t) if t.isdigit() else t for t in re.split(r'(\d+)', p)]
    seen = []
    for pat in ('/opt/*/amber.sh', '/opt/*/*/amber.sh', '/usr/local/*/amber.sh', '~/*/amber.sh', '~/*/*/amber.sh'):
        for f in glob.glob(os.path.expanduser(pat)):
            b = os.path.join(os.path.dirname(f), 'bin')
            if f not in seen and (glob.glob(os.path.join(b, 'pmemd*')) or glob.glob(os.path.join(b, 'sander*'))):
                seen.append(f)
    if seen:
        seen.sort(key=natural)
        amber = seen[-1]
        if len(seen) > 1:
            notes.append('several Amber installations; using %s (others: %s)' % (amber, ', '.join(seen[:-1])))
if amber:
    progs['amber'] = {'setup': ['source %s' % amber]}
gmx = found.get('gmx') or found.get('gmx_mpi')
if gmx:
    rc = os.path.join(os.path.dirname(real(gmx)), 'GMXRC')
    progs['gromacs'] = {'setup': ['source %s' % rc] if os.path.exists(rc) else ['export PATH=%s:$PATH' % os.path.dirname(gmx)]}
conf = {
    'name': '',
    'listen': '127.0.0.1:%s' % port,
    'jobs_dir': '~/bluemolecule-jobs',
    'token_file': '~/.config/bluemolecule-jobs/token',
    'allowed_logins': [],
    'cpu_slots': 0,
    'gpus': 'auto',
    'tls_cert': '',
    'tls_key': '',
    'programs': progs,
}
with open(conf_path, 'w') as f:
    json.dump(conf, f, indent=2)
print('Wrote %s (programs found: %s).' % (conf_path, ', '.join(progs) or 'none'))
for n in notes:
    print('  note: ' + n)
if len(progs) < 4:
    print('  Programs it did not find can be added by hand: see README.md ("Programs").')
PYEOF
else
  echo "Keeping your settings: $CONF"
fi
LISTEN="$("$PY" -c 'import json,sys; print(json.load(open(sys.argv[1])).get("listen", "127.0.0.1:8790"))' "$CONF" 2>/dev/null || echo "127.0.0.1:$PORT")"
PORT="${LISTEN##*:}"

# the first check also makes the token (readable by you only)
"$PY" "$APP_DIR/bluemolecule-jobs.py" --check

echo
if [ "$SYSTEMD" = 1 ]; then
  mkdir -p "$UNIT_DIR"
  cat > "$UNIT" <<EOF
[Unit]
Description=BlueMolecule Jobs server (runs calculations sent from BlueMolecule)
After=network-online.target

[Service]
ExecStart=$PY $APP_DIR/bluemolecule-jobs.py
Restart=always
RestartSec=5
# stopping, restarting or updating the service leaves running jobs alone
KillMode=process

[Install]
WantedBy=default.target
EOF
  systemctl --user daemon-reload
  systemctl --user enable bluemolecule-jobs >/dev/null 2>&1
  systemctl --user restart bluemolecule-jobs
  sleep 1
  if systemctl --user is-active --quiet bluemolecule-jobs; then
    echo "The service runs (systemctl --user status bluemolecule-jobs; its log: journalctl --user -u bluemolecule-jobs)."
  else
    echo "The service did not start: journalctl --user -u bluemolecule-jobs" >&2; exit 1
  fi
  if [ "$(loginctl show-user "$USER" -p Linger --value 2>/dev/null || echo no)" != "yes" ]; then
    echo "So that it (and your jobs) keep running while you are logged out, run once:"
    echo "    sudo loginctl enable-linger $USER"
  fi
else
  pkill -f "$APP_DIR/bluemolecule-jobs.py" 2>/dev/null && sleep 1 || true
  echo "Start the service (again after each update) with:"
  echo "    nohup $PY $APP_DIR/bluemolecule-jobs.py >> $APP_DIR/service.log 2>&1 &"
  echo "and to start it when the machine starts, add this line with 'crontab -e':"
  echo "    @reboot $PY $APP_DIR/bluemolecule-jobs.py >> $APP_DIR/service.log 2>&1"
fi

echo
echo "Connect BlueMolecule to it (Jobs → Servers → Add) in one of these ways (README.md explains each):"
if command -v tailscale >/dev/null 2>&1; then
  DNS="$(tailscale status --json 2>/dev/null | "$PY" -c 'import json,sys; print(json.load(sys.stdin)["Self"]["DNSName"].rstrip("."))' 2>/dev/null || true)"
  echo " • Tailscale, with HTTPS (once; HTTPS certificates must be on in the Tailscale admin console, DNS page):"
  echo "       sudo tailscale serve --bg $PORT"
  echo "   address:  https://${DNS:-<this machine>.<your tailnet>.ts.net}"
fi
echo " • An SSH tunnel from your computer (nothing else to set up; keep it open while you use the Jobs window):"
echo "       ssh -N -L $PORT:127.0.0.1:$PORT $USER@$(hostname -f 2>/dev/null || hostname)"
echo "   address:  http://127.0.0.1:$PORT"
echo " • HTTPS of its own (tls_cert, tls_key in config.json) or behind your reverse proxy."
echo
echo "The token for the app is in $CONF_DIR/token (show it with: cat $CONF_DIR/token)."
echo "Keep it private: whoever has it can run the configured programs as you on this machine."
echo
echo "Messages about your jobs in Telegram (optional):  $PY $APP_DIR/bluemolecule-jobs.py --telegram-setup"
