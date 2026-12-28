# BlueMolecule extensions

Companion programs for BlueMolecule that run **outside the app**, for example on another computer. Each folder is
self-contained, with its own README, version and installer, under the same MIT License as the rest of the
repository. Like BlueMolecule, they are [vibe-coded](../docs/vibe-coding.md).

| Extension | What it does | Version | Needs |
|---|---|---|---|
| [jobs-server](jobs-server/README.md) | Runs ORCA, Gaussian, Amber, GROMACS (and any program you add) on a computer of yours, for BlueMolecule's **Jobs** window: send jobs, follow them live, open the results. Jobs keep running while your laptop is off. Optional Telegram messages and commands. QM/MM and MCPB.py jobs from BlueMolecule 2.8. | 1.2 | Linux, Python 3.8+; BlueMolecule 2.7.0+ (2.8.0+ for QM/MM and metal-site jobs) |

How an extension fits in:
- **It lives here**, next to the app it works with, and is tested by the same test suite (`tests/run_all.py`).
- **It installs on its own.** Its README says how to get just its files.
- **It talks to BlueMolecule through a documented, versioned interface.** For the jobs server, that is HTTP, with
  `api` in `GET /api/info`. The app checks the version and says when one side needs an update.
- **It has its own version number.** Its README and its program say which BlueMolecule release it first came with.
