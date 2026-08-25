# Cosmic Web Simulation Project

## User objective

The user is investigating research that simulates the formation of the cosmic web from an initially homogeneous distribution of matter under physical laws. The immediate goals are:

1. Identify the relevant papers, especially the 2021 and 2023 works discussed previously.
2. Determine whether their detailed simulation methods and source code are public.
3. Collect papers, code, configuration, and reproducibility notes.
4. Assess what scale of simulation g53 can run, then reproduce a small validated case before attempting larger runs.

Do not assume that the target paper is unique or that the paper currently present is the exact paper the user originally described. Verify titles, authors, years, methods, and code links from primary sources.

## Primary 2023 reproduction target

The concrete reproduction target is the FLAMINGO project, not an invented toy cosmic-web model.

- Paper: Joop Schaye, Roi Kugel, Matthieu Schaller, John C. Helly, Joey Braspenning, et al., **“The FLAMINGO project: cosmological hydrodynamical simulations for large-scale structure and galaxy cluster surveys.”**
- Publication: *Monthly Notices of the Royal Astronomical Society* 526 (2023), 4978.
- DOI: `10.1093/mnras/stad2419`.
- arXiv: `2306.04024` (`https://arxiv.org/abs/2306.04024`).
- Main simulation code: SWIFT, `https://github.com/SWIFTSIM/SWIFT`, LGPL-3.0.
- Pinned g53 checkout: `/data1/gushengda/cosweb/repositories/SWIFT`.
- SWIFT FLAMINGO examples: `examples/FLAMINGO/README` and the `L1_m8`, `L1_m9`, and `L1_m10` subdirectories, each containing real parameter files and run/download scripts.
- Initial-condition generator named by the paper: monofonic, `https://github.com/wullm/monofonic`.
- Pin the first reproduction checkout to the official **“Flamingo release”** commit `c4a7bcc08833601ff9d249ee3a7fb1a017fe7eb3`, published in the SWIFT repository on 2026-04-24. Do not silently track the moving `master` branch. Record the actual checked-out commit in every experiment report.

The full published FLAMINGO volumes are far beyond a single g53 server: the flagship run follows roughly `3 × 10^11` particles. “Reproduction on g53” therefore means reproducing the official software path, configuration semantics, and a scientifically interpretable reduced run. It does not mean claiming to reproduce the flagship volume.

Before writing any new simulation code, inspect the official SWIFT FLAMINGO example files and the paper. Reuse or minimally scale an official configuration. Do not substitute a custom 2-D particle toy model unless the user explicitly asks for one.

## Workspace and storage

- The canonical g53 project directory is `/data1/gushengda/cosweb`.
- Keep project files, downloaded papers, repositories, simulation outputs, checkpoints, and large datasets under `/data1/gushengda/cosweb`, not under `/home`.
- Codex configuration, authentication, installed skills/plugins, and standalone packages live under `/data1/gushengda/.codex` via `CODEX_HOME`.
- Reference artifacts include `Springel_et_al_2005_Millennium_Simulation.pdf` and the primary reproduction paper `Schaye_et_al_2023_FLAMINGO.pdf`.
- Preserve user files and unrelated changes. Do not delete or overwrite data unless explicitly requested.

## g53 environment

- Host: g53, Ubuntu 22.04 x86_64, user `gushengda`.
- Codex CLI 0.147.0 is installed and authenticated with ChatGPT.
- g53 has no usable direct Internet/DNS path for this work.
- A persistent workstation SSH service establishes a reverse forward from g53 `127.0.0.1:17898` to the workstation Clash mixed proxy at `127.0.0.1:7897`.
- Interactive Bash loads `CODEX_HOME`, `PATH`, and proxy variables from `/data1/gushengda/.config/g53-proxy-env.sh`.
- The canonical proxy endpoint on g53 is `http://127.0.0.1:17898`. Never use g53 `127.0.0.1:7897`; that address is local to g53. Port 17897 is intentionally avoided because a stale interactive SSH session may still own it.
- A standalone Mihomo core is present on g53, but its user service is disabled because the server network could not reach any configured proxy entry.
- Never print, copy into the project, or commit proxy credentials, subscription URLs, Codex tokens, or `auth.json`.

## Working rules

- Communicate with the user in Chinese unless they request another language.
- Use the `stop-that-shit` skill to keep review work read-only and implementation work bounded to explicit user requests and necessary consequences.
- Prefer primary papers, official repositories, release documentation, and reproducible commands. Record exact versions and citations.
- Before running a simulation, inventory CPU, RAM, GPU, storage, scheduler limits, and available compilers/libraries. Estimate memory, storage, and wall-clock cost for the proposed particle/grid count.
- Start with a small smoke simulation and validate its physical and numerical outputs before scaling up.
- For the first FLAMINGO experiment, build SWIFT from the pinned checkout, inspect `examples/FLAMINGO/README`, identify which official inputs are large downloads, and write a resource-scaled run proposal before downloading data or launching a simulation.
- Do not install system packages or require sudo without explicit user approval. Prefer user-local environments and `/data1/gushengda/cosweb` for project dependencies.
