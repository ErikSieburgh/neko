# CLAUDE.md

Neko develop plus `examples/psi_cdi/`: CDI with the compression normal taken from a transported signed distance
$\psi$. Upstream's guide for agents is [`AGENTS.md`](AGENTS.md).

Read `examples/psi_cdi/README.md` and `METHOD.md` before touching any `.f90`.

## Attribution

- The $\psi$ machinery takes its equation forms and parameters from Saini & Tomboulides (JCP 2026): cite them for
  those. It is not "Saini's method": the transported-distance normal predates them (Al-Salami et al., JCP 2021),
  and their Eq. (44) is classical level-set re-distancing (Sussman et al., JCP 1994).
- The $\phi$ equation is Neko's CDI, the one intended difference.
- Why CDI needs a $\psi$ normal on a spectral element method is `../neko-multiphase/`. Link it; don't re-derive it.

## Where things are

| file | holds |
|---|---|
| `examples/psi_cdi/README.md` | the cases, the layout, building, running |
| `examples/psi_cdi/METHOD.md` | the method, its keys, Saini against ours, § Verification |
| `examples/psi_cdi/NEXT_SESSION.md` | what is open |
| `examples/psi_cdi/ANALYSIS_PLAN.md` | the planned method investigations: facts, configurations, predictions |
| `examples/psi_cdi/TODOs.md` | their ordered checklist |
| `examples/psi_cdi/<case>/README.md` | each case's configuration and results; the only place results live |
| `examples/psi_cdi/logs/gate/` | gitignored, local: the gate records; `STATUS.md` is the index |
| `references/` | the JCP PDF and Saini's email (gitignored); read through `paper-lookup` |

## Method rules: settled

- **SVV is a $\psi$-only knob, always on.** $\phi$ carries the CDI equation, with its physical diffusion
  $\varepsilon\Gamma$; SVV never replaces or merges with it. No `svv_phi`, not as an ablation.
- **$\mathbf w=\operatorname{sgn}(\psi)\nabla\psi/|\nabla\psi|$ is a function of $\psi$, not a velocity.** Re-form it
  from each level's own $\psi$; lags hold the products, never $\mathbf w$. So Eq. (44) never goes through Neko's
  scalar solver.
- **No analytic distance for $\psi$.** $\psi$ at $t=0$ comes from $\phi$; events reseed from $\phi$. Real geometries
  have no analytic distance. The exact solution is for scoring only.
- **The gradient floor ($10^{-6}$<!-- src: common/psi_cdi.f90#line:GRAD_FLOOR = -->) is load-bearing.** It must stay above a flat field's round-off gradient. Don't lower
  it, and don't assume $|\nabla\psi|\approx1$ in the band.
- **The $\psi(0)$ offset $\delta=e^{-k}$, $k=25$<!-- src: common/psi_cdi.f90#line:PHI_DELTA = real(exp( !neg -->, is load-bearing.** It must stay well above $\phi$'s round-off near 0
  and 1; a vanishing $\delta$ puts a cliff in $\psi_0$ (`METHOD.md` §3).
- **Re-distancing is Eq. (44); re-initialization is the reseed then Eq. (44)** (Saini's words). Say whose sense.
- **Transport-only $\psi$ is not an option:** it works on Rider–Kothe only because the flow is reversible on a
  periodic box. Never a baseline or a comparison row.
- **Boundedness targets.** About machine precision is the aim; $10^{-6}$ is acceptable; $10^{-6}$ to $10^{-3}$ is open
  until the user has discussed it with collaborators; above $10^{-3}$ is not acceptable. Always report the worst
  violation next to the error norms.
- **The $\psi$ target is Saini's configuration** (`METHOD.md` §7). A deviation is a work item, not an alternative.
- **A validated fix becomes the code, not an option.** Validate, remove the switch, clean the docs and dead files.
- **The code cites no paper:** no equation numbers or "Saini" in `.f90` or `.case` files. Docs may cite.

## Writing docs

- **Results live in the case READMEs.** `README.md` summarises; `METHOD.md` points.
- **Every number carries a source tag:** an HTML `src` comment right after it; `tests/check_docs.py` gives the forms
  and checks them. Results tables are marked with a `results` comment.
- Short sentences, bullets, tables, LaTeX. No history and no dates except as a number's provenance. Delete
  superseded text.
- **Width is $\varepsilon/H$.** Saini's names are transposed: his $\psi$ is our $\phi$.
- **$E_r$ denominators:** Eqs. (79)–(81) as printed; `redistance_circles` uses Eq. (84) with $\int\psi_e$. Saini's
  code divides by the area outside the disk: rescore his dumps with `post/` before comparing.
- **No diagnostics in the repo:** no diagnostic output, CSVs or session logs. One short `visualize.ipynb` per case.
- **Figures:** the kthviz style (Figtree, the KTH palette, `cmap('phase')` for $\phi$); every animation also as a GIF.
- **Generated `.case` files** go in the scratchpad or a gitignored `logs/`, never beside the shipped cases.

## Neko gotchas that still hold

- **The CUDA CFL kernel (`opr_cfl.cu`) takes lx ≤ 10**, so `polynomial_order` ≤ 9<!-- src: env/setup-env-cuda.sh#line:polynomial_order -->: the slab ($N=10$<!-- src: advecting_slab_1d/slab_e0p10_g1.case#case.numerics.polynomial_order -->) is CPU-only.
- **`makeneko` fails with "Text file busy"** while a running `neko` holds the binary.
- **`LOG_SIZE` is 79**<!-- src: ../../src/common/log.f90#line:LOG_SIZE = -->: a longer `write(mess, ...)` dies at runtime. `neko_log%message` indents by three spaces, so grep
  `'^ *tag'`.
- **A time-varying conductivity must also fill `<name>_lambda_tot`.**
- **v1.1.0 can end one step past `end_time`** (summed round-off), writing the last frame at $T+\Delta t$; develop stops
  at $T$. Score the frame nearest $T$ against the exact shape at that frame's own time.
- **A prescribed velocity goes in `preprocess`, at `time%tlag(1)`** ($t_n$): `time%t` there is already $t_{n+1}$.
- **A hook that replaces a scalar field restarts the history** (`ext_bdf%nadv = ndiff = 0`); without it BDF3 settles at
  old + 11/6 (new − old)<!-- src: e5275e4898d:CLAUDE.md#line:old + 11/6 -->.
- **`use neko` brings many names into scope:** avoid module-level names such as `file`, `field`, `vector`.

## Running

- **The `configure`/`make install` build is the user's.** `source examples/psi_cdi/env/setup-env[-cuda].sh` picks
  which `neko` runs.
- **One GPU.** Check it is free (`nvidia-smi --query-compute-apps=pid`).
- **Long runs detached** (`setsid nohup ... < /dev/null &`); stop by PID.
- **Run logs reach hundreds of MB.** Never `cat` or `Read` one: grep anchored tags, or use `log-probe`.
- **Python:** `/lscratch/sieburgh/local/venv-neko`. `post/` scores only outputs with a `MANIFEST`.
- **On any module change:** the unit, line and guard tests, coverage, and stage A rerun (`logs/gate/verify_commit.sh`,
  from a git export).

## Research practice

- Vary one thing at a time. A one-shot test does not reveal repeated-event instability.
- Differences inside the repeat noise are not results (Rider–Kothe $H=1/64$: about ±4% in $E_r$, ±3% in $E_s$).
- Judge `redistance_circles` by the curve shapes and the Fig. 13 split, not only $E_r(6)$.
- The band minimum of $|\nabla\psi|$ diagnoses nothing; watch the mean.
- Compare two implementations from the same $\psi_0$ before calling a late difference a bug: zero-set round-off alone
  moves results.
- Neko is not a suspect when a Nek5000 result doesn't reproduce: look at our scheme choices.
- Treat any status claim in the docs as provisional: check the source, or run `claim-auditor`.
- **Ask the user before:** changing Neko's `src/`; changing a committed `.case` or a log line format; reading Nek5000
  source other than Saini's fork (`nandu90/Nek5000@nekLS`, `nandu90/nekLS_Examples@jcp`); contacting the authors.

## Agents

Local, in `.claude/agents/`: `paper-lookup` (the paper; ask for rendered pages when an equation's form matters),
`log-probe` (run logs), `claim-auditor` (doc claims). Delegate reading, not thinking.
