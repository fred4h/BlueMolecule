# BlueMolecule Jobs server

> **Vibe-coded, like the rest of BlueMolecule.** An AI assistant (Claude, by Anthropic) wrote this service, its
> installer and its tests from the author's requests. It was tested with stand-in programs that write output the way
> ORCA, Gaussian, Amber and GROMACS do, not yet on many real machines. Try it on a test job first.
> [How BlueMolecule was made](../../docs/vibe-coding.md).

A small service for a Linux computer that runs your calculations: a workstation, a group server or a GPU machine.
BlueMolecule's **Jobs** window sends it the work and shows what happens:
- ORCA and Gaussian inputs;
- Amber and GROMACS command lines;
- command lines of any other program you add.

The window can follow a running output live and open the results. Jobs belong to the server: they keep running when
your laptop sleeps, goes offline or is switched off, and the window catches up when you are back.

It runs jobs **on the machine where it is installed**, in a queue of its own. It is not a front end to a batch system:
on a cluster with Slurm, PBS or LSF, submit through the scheduler as usual.

- [Requirements](#requirements)
- [Install](#install)
- [Connecting BlueMolecule](#connecting-bluemolecule)
- [Settings](#settings)
- [Programs](#programs)
- [How jobs run](#how-jobs-run)
- [Telegram messages](#telegram-messages)
- [Security](#security)
- [The HTTP interface](#the-http-interface)
- [Updating and uninstalling](#updating-and-uninstalling)
- [Troubleshooting](#troubleshooting)

## Requirements

- **Linux** with Python 3.8 or newer. Only the standard library is used, so there is nothing to `pip install`.
- **The programs**, already installed and working on that machine from a shell.
- **A way for your computer to reach it:**
  - [Tailscale](https://tailscale.com) (easiest);
  - an SSH tunnel (works with any machine you can `ssh` into);
  - HTTPS on a network you trust.
- **systemd user services** (most distributions) to keep the service running. Without them, it can be started by hand
  or by cron.

BlueMolecule 2.7.0 or later. In the app, **Jobs** is on the toolbar.

## Install

On the machine that should run the jobs, as your normal user (not root):

```bash
mkdir -p ~/bluemolecule-jobs-setup && cd ~/bluemolecule-jobs-setup
curl -fLO https://raw.githubusercontent.com/fred4h/BlueMolecule/main/extensions/jobs-server/bluemolecule-jobs.py
curl -fLO https://raw.githubusercontent.com/fred4h/BlueMolecule/main/extensions/jobs-server/install.sh
bash install.sh
```

(or run `bash install.sh` from `extensions/jobs-server/` in a clone of the repository).

The installer:
1. copies the service to `~/.local/share/bluemolecule-jobs/`;
2. writes `~/.config/bluemolecule-jobs/config.json` the first time, with the programs it finds in your login shell
   (ORCA, Gaussian 16 or 09, Amber, GROMACS). Check it, and add what it missed ([Programs](#programs));
3. creates the access token, `~/.config/bluemolecule-jobs/token`, readable by you only;
4. installs and starts a systemd user service, `bluemolecule-jobs`;
5. prints which programs are ready and how to connect.

It never runs `sudo`. When something needs it, it prints the command for you to run once:
- `sudo loginctl enable-linger $USER` keeps the service, and your jobs, running while you are logged out;
- `sudo tailscale serve --bg 8790` makes the service reachable over Tailscale.

Options: `--port N` (first install; default 8790), `--no-systemd` (prints how to start it by hand or from cron),
`--uninstall`.

## Connecting BlueMolecule

In BlueMolecule, click **Jobs** on the toolbar. The first time, it asks for a server: give it a name (optional), the
**address** and the **token**. To see the token, run `cat ~/.config/bluemolecule-jobs/token` on the server. **Test**
checks the connection and lists the programs that are ready. Later, **Jobs → Servers…** adds more servers or changes
one.

The service listens on `127.0.0.1:8790`, so other computers cannot reach it directly. Choose one way in.

### Tailscale (recommended)

1. Install Tailscale on both computers, in the same tailnet.
2. In the Tailscale admin console, under **DNS**, turn on MagicDNS and **HTTPS certificates**.
3. On the server, run once:

   ```bash
   sudo tailscale serve --bg 8790
   ```

   (`sudo tailscale set --operator=$USER` lets you run `tailscale serve` without sudo from then on.)
4. In BlueMolecule, use the address `https://<machine>.<your-tailnet>.ts.net`. `tailscale status` shows the name, and
   so does the installer.

Only devices in your tailnet can reach it, and `tailscale serve` adds HTTPS with a certificate it keeps renewed. To
accept requests only from your own Tailscale account, put your login in `allowed_logins` (for example
`["you@example.com"]`). `tailscale serve` tells the service who is calling. This check works only behind
`tailscale serve`.

### An SSH tunnel

Nothing more to set up on the server. On your computer, run:

```bash
ssh -N -L 8790:127.0.0.1:8790 you@server
```

In BlueMolecule, use the address `http://127.0.0.1:8790`.

The tunnel has to be open while you use the Jobs window. Jobs keep running when it closes. `autossh` keeps a tunnel
up, and an entry like this in `~/.ssh/config` opens it with every `ssh server`:

```
Host server
    LocalForward 8790 127.0.0.1:8790
```

### HTTPS on another network (WireGuard, ZeroTier, a lab network)

Make the service listen where other computers can reach it, with a certificate for the server's name. Set these in
`config.json`, then restart the service:

```json
"listen": "10.8.0.5:8790",
"tls_cert": "~/certs/server.crt",
"tls_key": "~/certs/server.key"
```

Use your VPN address, or `0.0.0.0:8790` for all addresses. The certificate can come from your institution, from
Let's Encrypt or from `tailscale cert`. Restart the service when the certificate is renewed. You can also keep
`listen` on 127.0.0.1 and put a reverse proxy with HTTPS (Caddy, nginx) in front.

Use plain `http://` only through an SSH tunnel or inside an encrypted network. The desktop app may also refuse it for
any address other than 127.0.0.1. Never make the service reachable from the internet without HTTPS: the token is its
only lock.

## Settings

`~/.config/bluemolecule-jobs/config.json`. After a change, restart the service with
`systemctl --user restart bluemolecule-jobs`; running jobs are not affected. Check the result with
`python3 ~/.local/share/bluemolecule-jobs/bluemolecule-jobs.py --check`.

| Key | Default | What it is |
|---|---|---|
| `name` | `""` | The name BlueMolecule shows for this server. If empty, the host name is used. |
| `listen` | `"127.0.0.1:8790"` | Address and port to listen on. |
| `jobs_dir` | `"~/bluemolecule-jobs"` | Where job folders go. Pick a disk with room for your outputs. |
| `token_file` | `"~/.config/bluemolecule-jobs/token"` | The access token. It is created if missing. |
| `allowed_logins` | `[]` | Tailscale logins allowed. Works only behind `tailscale serve`; empty: anyone with the token. |
| `cpu_slots` | `0` | CPU threads the queue hands out (0: all CPUs of the machine). |
| `gpus` | `"auto"` | GPUs that jobs take turns on. `"auto"` counts the NVIDIA GPUs (`/dev/nvidia0`, `1`, …). For other GPUs, give a number. |
| `tls_cert`, `tls_key` | `""` | Certificate and key (PEM) for HTTPS of its own. Not needed behind `tailscale serve`, an SSH tunnel or a proxy. |
| `programs` | found at install | What can run, and how ([Programs](#programs)). |
| `telegram` | off | Messages about the jobs in a Telegram chat; `--telegram-setup` fills it in ([Telegram messages](#telegram-messages)). |

## Programs

Each program has `setup` lines. These are bash lines run before the program in every job: `module load …`,
`source …/amber.sh`, `export PATH=…`. The installer writes them from what it finds. You can change them, for example
to pin a version or use environment modules.

```json
"programs": {
  "orca":     { "setup": ["export PATH=/opt/orca_6_0_1:$PATH", "export LD_LIBRARY_PATH=/opt/orca_6_0_1:${LD_LIBRARY_PATH:-}",
                          "export PATH=/opt/openmpi-4.1.6/bin:$PATH", "export LD_LIBRARY_PATH=/opt/openmpi-4.1.6/lib:$LD_LIBRARY_PATH"],
                "exe": "/opt/orca_6_0_1/orca" },
  "gaussian": { "setup": ["export g16root=/opt", "source $g16root/g16/bsd/g16.profile"], "exe": "g16" },
  "amber":    { "setup": ["source /opt/amber24/amber.sh"] },
  "gromacs":  { "setup": ["module load gromacs/2024.4"] },
  "xtb":      { "label": "xtb / CREST", "exes": ["xtb", "crest"], "setup": ["export PATH=$HOME/xtb-6.7.1/bin:$PATH"] }
}
```

**ORCA** and **Gaussian** take one input file:
- ORCA runs as `orca job.inp > job.out`, with its full path, as its parallel runs need.
- Gaussian runs as `g16 < job.gjf > job.log`, with its scratch files in the job folder. For Gaussian 09, set
  `"exe": "g09"` and its own setup lines (`g09root`, `g09.profile`); the installer does this when it finds `g09`.

**Amber**, **GROMACS** and the programs you add run **command lines**, one per line, in the job folder, one after
another:

```
pmemd.cuda -O -i md.in -p system.prmtop -c eq.rst7 -o md.out -r md.rst7 -x md.nc
```

```
gmx grompp -f md.mdp -c eq.gro -t eq.cpt -p topol.top -o md.tpr
gmx mdrun -deffnm md
```

- Each line must start with one of the program's executables, or with `mpirun -np N` and then one.
  - Amber: `pmemd`, `pmemd.cuda` (also `_SPFP` and `_DPFP`), `pmemd.MPI`, `sander`, `sander.MPI`, `cpptraj` (also
    `.OMP`, `.MPI` and `.cuda`), `tleap`, `parmed`, `pdb4amber`, `ambpdb`, `antechamber`, `parmchk2`, `MCPB.py`,
    `metalpdb2mol2.py`.
  - GROMACS: `gmx` and `gmx_mpi`.
  - To change either list, set `"exes"`.
- Shell syntax (`; | & > < $` and backquotes) and `..` are refused. A line is a command, not a script, so a job cannot
  run other programs or reach other jobs' folders by mistake.
- The commands' output goes to `job.log`.
- The Jobs window follows Amber's `-o` file, GROMACS's log (`-g`, or `-deffnm` name + `.log`), or the file named by
  `"output"` for a program you added.

**Helpers before an input (1.2).** An ORCA or Gaussian job can run that program's helpers first, in the job
folder.

- ORCA's helper is `orca_mm`: a QM/MM job converts the Amber topology to ORCA's force-field file before ORCA starts,
  with `orca_mm -convff -AMBER name.prmtop`.
- Gaussian's helper is `formchk`.
- The helpers are looked for after the program's setup lines. To change the list, set `"helpers"` beside `"exe"`.

**Programs used by a job (1.2).** A job can also use other programs set up here.

- Examples:
  - sander running ORCA or Gaussian as its QM program;
  - MCPB.py running Gaussian on its models.
- Such a job runs the setup lines of each of those programs after its own. It may then run their executables and
  helpers too, such as `g16` and `formchk` in an Amber job that uses Gaussian.
- When Gaussian is used, its scratch files go to the job folder.
- BlueMolecule sends this for its QM/MM and metal-site jobs. In the HTTP interface it is `"uses": ["gaussian"]`.

**This service's own helpers (1.2)** can start a command line in any job of command lines:

- `bm-link0 INPUT NPROC MEM` sets `%NProcShared` and `%Mem` of a Gaussian input in the job folder, for inputs that
  another program wrote (MCPB.py writes its own).
- `bm-leap-bonds TLEAP_INPUT BONDS_FILE` adds lines like `bond mol.12.SG mol.45.SG` (disulfides) after the
  `x = loadpdb …` line of a tleap input, using that input's own variable name.

Both edit only the named files in the job folder. A job fails if they fail.

**Adding a program**: give it a short id (lower case), a `label`, the `exes` it may run and its `setup` lines.
BlueMolecule then offers it in **New job…**. CP2K, NAMD, Psi4, xtb, CREST or your own scripts all work this way. Put
the input in the command line and send the input file with the job, for example `cp2k.psmp -i job.inp -o job.out`
with `"output": "job.out"`.

## How jobs run

- **One folder per job.** Each job gets `~/bluemolecule-jobs/<id>/`, holding:
  - its input and the files you sent;
  - `run.sh`, the script that runs it;
  - `job.log`, with the setup lines' messages, the time each step started and the commands' output;
  - `job.json`, its state;
  - whatever the programs write.
- **The queue** is first in, first out, in two lanes:
  - **GPU jobs** take turns on the GPUs. Each gets one, through `CUDA_VISIBLE_DEVICES`, and starts as soon as one is
    free.
  - **Other jobs** start while the threads of all running jobs fit in `cpu_slots`, and see no GPU. A job that asks
    for more threads than that still runs, alone.
- **Threads** set `OMP_NUM_THREADS`. For ORCA, `%pal nprocs` in the input decides the number of processes; give the
  job the same number of threads (BlueMolecule reads it from the input) so the queue counts them.
- **States:**
  - sending: files still arriving;
  - queued;
  - running;
  - done;
  - failed: a non-zero exit status (see `job.log`);
  - cancelled;
  - interrupted: the machine restarted while the job ran. **Again** runs it again.
- **What survives what:**
  - Closing BlueMolecule, a sleeping or offline laptop, and restarting or updating the service do not stop running
    jobs. The service finds them again when it starts.
  - A reboot of the server does stop them.
- **Cancel** stops the job's processes (SIGTERM, then SIGKILL after 30 s).
- **Progress** is read from the main output:
  - ORCA: energy and optimisation cycle;
  - Gaussian: SCF energy and optimisation step;
  - Amber: step of `nstlim`, ns/day and temperature;
  - GROMACS: step of `nsteps` and ns/day.
- **Old jobs** stay until you delete them in the Jobs window, or delete their folders.

## Telegram messages

The server can tell you about your jobs in Telegram, with a bot of your own, and answer a few commands from your chat.

**Set up** (once, on the server):

```bash
python3 ~/.local/share/bluemolecule-jobs/bluemolecule-jobs.py --telegram-setup
systemctl --user restart bluemolecule-jobs
```

1. In Telegram, open **@BotFather**, send `/newbot` and answer its two questions. It gives you a **token**.
2. Paste the token when the setup asks; it is not shown while you type.
3. Send any message to your new bot. The setup finds your chat, saves both, and sends a first message.

The token is saved in `~/.config/bluemolecule-jobs/telegram-token`, readable by you only. The chat goes in
`config.json`. Check it any time with `--telegram-test`, which sends a test message.

**Levels**: what is sent, from `"level"` under `"telegram"` in `config.json`.

| Level | Messages |
|---|---|
| `off` | None |
| `quiet` | A job failed or was interrupted, with the last lines of `job.log` and of the output; the jobs' disk is almost full |
| `normal` (default) | Also: a job started, finished (with its final energy or ns/day) or was cancelled |
| `verbose` | Also: a job was queued, and its progress: at every 25 % of a job that knows its length (Amber, GROMACS), with the time left, or every hour for the others |
| `debug` | Also: files still to arrive, progress every 10 minutes, the server starting |

Each job can have its own level: **Telegram** in BlueMolecule's **New job…** form, or `"notify"` in the HTTP request.
A long MD run can be `verbose`, for example, while everything else stays `normal`.

**Commands**, answered only in your chat. Messages from anyone else, and commands sent before the service started,
are ignored.

| Command | Answer |
|---|---|
| `/jobs` | The latest jobs, their state and progress, each with its `/status_…` command |
| `/status_ab12` or `/status ab12` | One job: state, progress, times, result, the last lines of its log while it runs or after it failed |
| `/cancel_ab12` | Asks first; `/cancel_ab12_yes` within 2 minutes cancels the job |
| `/help` | The commands |

`ab12` is the end of the job's id, shown in `/jobs`. The commands in messages are links: tap them.

Settings under `"telegram"`, besides `level`:
- `"commands": false` stops the bot from reading the chat; it then only sends.
- `"allow_cancel": false` keeps `/jobs` and `/status` but drops `/cancel`.
- `progress_every` (25) sets the percentage between progress messages.
- `heartbeat_minutes` (60) sets the interval for jobs without a known length.
- `api_base` points to your own Bot API server, if you run one.

The server needs to reach `api.telegram.org`. If Telegram can't be reached, messages are retried a few times, then
dropped; jobs never wait for Telegram.

## Security

- **The token works like an SSH key for this service.** Whoever has it can run the configured programs as you, with
  any arguments, and read and write files in the jobs folder. The list of executables prevents mistakes, not a
  determined attacker: a program can read any file you can read if it is given its path. Keep the token private.
  BlueMolecule stores it in its settings on your computer and sends it only to this server.
- **New token:** delete the token file and restart the service. It creates a new one; paste it into BlueMolecule.
- **The Telegram bot's token** lets anyone act as your bot: it is kept in its own file, readable by you only, and is
  never logged or sent to BlueMolecule. Telegram commands are taken only from the chat saved at setup, and `/cancel`
  asks for a confirmation. Revoke a token with @BotFather (`/revoke`) and run `--telegram-setup` again.
- **Reach:** the service listens on 127.0.0.1 unless you change `listen`. Other computers reach it only through what
  you set up (Tailscale, a tunnel, a proxy).
- **Run it as your normal user, never as root.** Jobs run with your permissions.
- **File names** are restricted to letters, digits and `. _ + -` (no folders). Files are read and written only inside
  the job's own folder.
- Report security problems privately, as in [SECURITY.md](../../SECURITY.md).

## The HTTP interface

For scripts or other clients. Every request needs `Authorization: Bearer <token>`. Answers are JSON, except file
contents.

| Request | What it does |
|---|---|
| `GET /api/info` | Server name, version, `api` (the interface version, 1), `features` (from 1.2: `prep`, `uses`, `bm-link0`, `bm-leap-bonds`), programs and whether each is ready (with the helpers found), CPU slots, GPUs and their use, free disk space |
| `GET /api/jobs` | All jobs, newest first, with state and progress |
| `POST /api/jobs` | A new job: `{"program", "name", "threads", "gpu", "input": {"name", "text"}}` (ORCA, Gaussian) or `"commands": [lines]`, plus `"files": [names]` to send, `"notify"` (its Telegram level), `"prep": [lines]` (the program's helpers before an input) and `"uses": [program ids]` (other programs' setup and executables). With files, it waits until `start` |
| `PUT /api/jobs/<id>/files/<name>?offset=N` | A piece of a file (raw body, at most 64 MB), appended at `offset`. Answers the size so far |
| `POST /api/jobs/<id>/start` | Queues a job whose files have all arrived |
| `GET /api/jobs/<id>` | One job, with its list of files |
| `GET /api/jobs/<id>/files/<name>?offset=N&max=M` | Part of a file (raw); `?tail=N` gives the last N bytes. The `X-File-Size` header gives the whole size |
| `POST /api/jobs/<id>/cancel`, `/rerun` | Cancel; run a finished job again |
| `DELETE /api/jobs/<id>` | Delete a job that is not queued or running, with its folder |

```bash
T=$(cat ~/.config/bluemolecule-jobs/token)
curl -s -H "Authorization: Bearer $T" http://127.0.0.1:8790/api/jobs | python3 -m json.tool
```

## Updating and uninstalling

- **Update:** get the two files again and run `bash install.sh`. Your settings, token and jobs are kept, and running
  jobs go on.
- **Uninstall:** `bash install.sh --uninstall` removes the service but keeps settings, token and jobs. To remove
  everything, also delete `~/.config/bluemolecule-jobs` and the jobs folder. If you used Tailscale, also run
  `sudo tailscale serve --https=443 off`.

## Troubleshooting

- **A program is "not ready".** Run the `--check` line above to see what is wrong. Then test its setup lines by hand,
  for example `bash -lc 'source /opt/amber24/amber.sh; command -v pmemd.cuda'`. A desktop `/usr/bin/orca` is GNOME's
  screen reader, not ORCA: the installer skips it.
- **BlueMolecule says the server "cannot be reached".**
  - Check that the service runs: `systemctl --user status bluemolecule-jobs`.
  - Check that Tailscale or the tunnel is up.
  - From your computer, `curl https://<address>/api/info` should answer 401 (that means it reached the server).
- **"does not accept the token"**: copy the token again from the server.
- **Jobs stop when you log out**: run `sudo loginctl enable-linger $USER` once.
- **The service log:** `journalctl --user -u bluemolecule-jobs`. Each job's own log is its `job.log` (**Log** in the
  Jobs window).

The tests are in the BlueMolecule repository:
- `tests/test_jobs_agent.py` runs this service with stand-in programs;
- `tests/browser_jobs_test.js` drives the Jobs window against it.

MIT License, like the rest of [BlueMolecule](../../README.md). Version 1.2 (interface 1), with BlueMolecule 2.8.0:
- Telegram messages;
- helpers before an input (`orca_mm`);
- programs used by a job (sander with ORCA or Gaussian, MCPB.py with Gaussian);
- `bm-link0` and `bm-leap-bonds`.

Version 1.0 came with BlueMolecule 2.7.0.
