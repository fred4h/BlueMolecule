# Jobs: calculations on your own servers

> **Vibe-coded.** The Jobs window and its server were written by an AI assistant from the author's requests and
> tested with stand-in programs that write output the way ORCA, Gaussian, Amber and GROMACS do. Try a short test job
> on a new server first. [How it was made](vibe-coding.md).

**Jobs** (toolbar) sends calculations to a computer of yours and lets you follow them from BlueMolecule. That
computer can be a workstation, a group server or a GPU machine. It runs the
[BlueMolecule Jobs server](../extensions/jobs-server/README.md), a small service you install there once.

Jobs belong to that computer. They keep running when you close BlueMolecule, when your laptop sleeps or goes offline,
and when it is switched off. When BlueMolecule can reach the server again, the window catches up and tells you which
jobs ended in the meantime.

- [Setting up a server](#setting-up-a-server)
- [Sending a job](#sending-a-job)
- [The jobs list](#the-jobs-list)
- [Following an output live](#following-an-output-live)
- [Files](#files)
- [When the server cannot be reached](#when-the-server-cannot-be-reached)
- [Privacy](#privacy)

## Setting up a server

1. On the computer that will run the jobs, install the server. Its
   [README](../extensions/jobs-server/README.md#install) has the three commands. It finds ORCA, Gaussian, Amber and
   GROMACS, and creates an access token.
2. Choose how your computer reaches it ([details](../extensions/jobs-server/README.md#connecting-bluemolecule)):
   - **Tailscale:** `sudo tailscale serve --bg 8790` on the server; the address is
     `https://<machine>.<your-tailnet>.ts.net`.
   - **An SSH tunnel:** `ssh -N -L 8790:127.0.0.1:8790 you@server` on your computer; the address is
     `http://127.0.0.1:8790`.
   - **HTTPS** on another network: the server's own certificate, or a reverse proxy.
3. In BlueMolecule, click **Jobs**. The first time, it asks for the server:
   - **Address**: the address from step 2.
   - **Token**: the output of `cat ~/.config/bluemolecule-jobs/token` on the server.
   - **Name**: optional; the server's own name is used if you leave it empty.

   **Test** checks the connection and shows which programs are ready, the CPU slots, the GPUs and the free disk space.
   **Save** keeps the server.

**Jobs → Servers…** adds more servers, edits them or removes one. Removing a server from BlueMolecule does not touch
its jobs. With several servers, a menu at the top of the Jobs window switches between them.

## Sending a job

**From the calculation dialog (ORCA and Gaussian).**
1. Open **Export → Calculation input…** and set up the input as usual.
2. Click **Run on <server>…**. The new-job form opens with:
   - the input as shown in the preview (your edits included);
   - the job name;
   - the cores as the job's threads.
3. Add files the input reads, such as a `.gbw` for `%moinp` or a `.chk`, under **Other files**.
4. Click **Send**.

**From the QM/MM and metal-site dialogs.** **Export → QM/MM input…** and **Export → Metal site parameters
(MCPB.py)…** have a **Run on <server>…** button too. The new-job form opens with everything filled in, and a line
above **Other files** says what else the job does:

- an ORCA QM/MM job runs `orca_mm` first;
- a sander job uses ORCA's or Gaussian's setup on the server;
- an MCPB.py job runs Gaussian.

These jobs need version 1.2 of the jobs server; the form says so when the server is older. See
[QM/MM inputs](qmmm-inputs.md) and [Metal sites](metal-sites.md).

**With New job… (any program).** In the Jobs window, click **New job…** and pick the program.
- **ORCA and Gaussian** take an input. Paste it, or click **Open file…**. The threads are read from `%pal nprocs`,
  `! PALn`, `%nprocshared` or `%cpu`.
- **Amber and GROMACS** take command lines, one per line, run one after another in the job's folder:

  ```
  pmemd.cuda -O -i md.in -p system.prmtop -c eq.rst7 -o md.out -r md.rst7 -x md.nc
  ```

  ```
  gmx grompp -f md.mdp -c eq.gro -t eq.cpt -p topol.top -o md.tpr
  gmx mdrun -deffnm md
  ```

  Add the files they read (topology, coordinates, `.in`/`.mdp` files) with **Add files…**. Large files are sent in
  pieces; a piece that does not arrive is sent again from where it stopped.

  These are command lines, not a script: no `;`, `|`, `>` or `$`. The server refuses executables that are not on its
  list. It shows you its list (Amber: `pmemd.cuda`, `cpptraj`, `tleap`…), and `mpirun -np N program …` works too.
- **Programs added on the server** (xtb, CP2K, NAMD, your scripts…) appear in the list too, and take command lines.
- **GPU** gives the job one of the server's GPUs; GPU jobs take turns. It is ticked for you when a command runs
  `pmemd.cuda` or `gmx mdrun`.

When it has been sent, the job is in the list. The server runs jobs in the order they arrive, as CPU threads and GPUs
free up.

## The jobs list

Each job shows its name, program, state, progress and time.

| State | Meaning |
|---|---|
| sending | Its files are still being sent |
| queued | Waiting for CPU threads or a GPU |
| running | Running. The time is how long so far |
| done | Ended normally. The time is how long it ran |
| failed | Ended with an error. **Log** shows `job.log` and the output |
| cancelled | Cancelled by you |
| interrupted | The server restarted while it ran. **Again** runs it again |

**Progress** is read from the output on the server, so it does not need the output to be downloaded:
- ORCA: the optimisation cycle and the last energy;
- Gaussian: the step and the SCF energy;
- Amber: the percentage of `nstlim` and ns/day;
- GROMACS: the percentage of `nsteps` and ns/day.

The list updates every few seconds while it is open.

The buttons of a job:
- **Log**: the end of the main output, `job.log` (setup messages, errors, the time each step started) or the input,
  updated as it grows.
- **Open** (ORCA, Gaussian): opens the output in BlueMolecule and follows it while the job runs; see below.
- **Files**: every file of the job, to open or save.
- **Cancel** stops a queued or running job.
- **Again** runs a finished job again, with the same files.
- **Delete** removes a finished job and its folder from the server. It asks for a second click.

With [Telegram set up on the server](../extensions/jobs-server/README.md#telegram-messages), your phone gets
messages about the jobs as well, even with BlueMolecule closed. **Telegram** in the new-job form chooses how many for
that job: failures only, start and end, with progress (every 25 % of an MD run, with the time left), or everything.
From your chat, `/jobs`, `/status_…` and `/cancel_…` work too.

The **Jobs** button counts the jobs that are queued or running. BlueMolecule checks your servers every minute, and when
it starts, wakes up or comes back online. When jobs you sent (or saw running) have ended, a notice says so, for example
“Job ‘water opt’ finished on gpu-box while you were away.”

## Following an output live

**Open** on an ORCA or Gaussian job opens its output as a document. While the job runs, BlueMolecule reads what the
job adds every 10 seconds, so each new optimisation step appears as it is written. If you were looking at the last
step, the newest one is shown. Your selection stays. When the job ends, the document gets the final results, such as
frequencies and thermochemistry, and a notice says how it ended.

- An output with no geometry yet opens as soon as it has one.
- Editing the document (moving atoms, for example) stops the following, so your edits are not overwritten. So does
  closing it.
- Outputs larger than 48 MB are opened once, not followed: open them again for the newest steps.

## Files

**Files** lists every file of a job with its size and time.
- **Save** downloads a file, up to 1 GB. Copy larger files with `scp` or `rsync`. The dialog shows the folder on the
  server, and **Copy folder path** copies it.
- **Open** reads a file straight from the server, like a file on your disk: outputs, structures, topologies,
  trajectories. Large trajectories are read in slices, and BlueMolecule asks which frames to load, as for local
  files. Open the topology (`prmtop`, `psf`, `gro`…) first, then its trajectory.

## When the server cannot be reached

If the laptop is offline, Tailscale or the tunnel is down, or the server is off, the Jobs window says that the server
cannot be reached. The jobs list stays dimmed as it was last seen, and **jobs there go on**. Nothing needs to be
done when the connection is back: the list is live again, outputs you were following catch up, and a notice lists the
jobs that ended in the meantime.

If the address uses plain `http://` (anything other than an SSH tunnel to 127.0.0.1), the desktop app may block it.
Use an `https://` address: `tailscale serve`, the server's own certificate, or a proxy.

## Privacy

BlueMolecule sends nothing anywhere until you add a server. After that, it talks only to the servers you added, and
sends them:
- the token;
- the inputs, command lines and files of the jobs you send;
- requests for the job list, logs and files.

The servers' addresses and tokens are kept in BlueMolecule's settings on your computer. Anyone who has a token can
run programs on that server as you, so keep tokens private. To change a token, see the server's
[security notes](../extensions/jobs-server/README.md#security).
