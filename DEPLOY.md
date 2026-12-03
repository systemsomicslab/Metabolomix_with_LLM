# Local MCP Deployment

Each member runs the MCP server on their own machine:

- Source code: each member keeps a local clone.
- MCP server: each member runs `server.py` from a deployed copy of the clone through stdio
  (see "Run the server from a deployed copy").
- Objectives and reports: written to `reports/` inside the analysis folder,
  next to the raw data and MS-DIAL output (never under the clone).
- The `LIPIDMIX_*_DIR` environment variables only override these locations;
  they do not imply any shared storage.

```text
[member PC] local python server.py --stdio
      |
      | reads/writes local notes
      v
<analysis folder>\reports
      └─ *.md
```

## Member Setup

Run the setup script once from the clone (see [README.md](README.md) "Quick start"):

```powershell
powershell -ExecutionPolicy Bypass -File setup.ps1
```

(mac / Linux: `sh setup.sh`.) It builds `.venv/` (uv if installed, otherwise Python 3.13+
`venv` + pip with `requirements.lock.txt`), writes `.mcp.json`, and prints the Claude Desktop snippet.

Pathway projection (`pathway_project` / `pathway_plot`) uses the lab's MSLipidMapper
server when `[mslipidmapper] mslipidmapper_api_url` is set, and falls back to local R otherwise. Local R
needs a one-time `Rscript r/setup.R`; see [USAGE.md](USAGE.md) section 11.

No environment variable is required. The data location is never configured: pass the MS-DIAL
output folder to `list_data_files` / `load_dataset`, and the tools that take no path use the
current dataset's files. Environment variables are optional overrides, set in the MCP client
configuration or in a shell when testing manually:

```powershell
# Optional: read the settings file from somewhere other than the clone root.
# $env:LIPIDMIX_CONFIG="C:\path\to\lipidmix.local.toml"
.venv\Scripts\python.exe server.py
```

External assets (MS-DIAL Console, reference libraries, MSLipidMapper), where reports and the
library cache go (`[paths] reports_dir` / `library_cache`), the open dataset-handle limit
(`[server] max_dataset_handles`), the semantics digest (`[server] caveat_mode`) and the optional
output limits for small-context clients (`[output] max_table_rows` / `max_read_chars`) are set in
`lipidmix.local.toml` (copy `lipidmix.example.toml`), not in environment variables. So is the
free-commit floor checked before each MS-DIAL Console run (`[msdial] min_free_commit_gb`,
default 8 GB, `0` turns the check off; below it the pipeline only records a
`LOW_COMMIT_MEMORY` warning). The library cache defaults to `data/.library-cache` next to that
settings file.

The pipeline also keeps a Console lock file, `data/.msdial-console.lock`, next to the settings
file, so that only one MS-DIAL Console runs at a time across runs. The lock is shared only by
servers and workers that read the same settings file: the main checkout and worktrees that
point `LIPIDMIX_CONFIG` at the main checkout's `lipidmix.local.toml`. A second clone that reads
its own settings file takes its own lock and can start a second Console at the same time; point
its `LIPIDMIX_CONFIG` at the same settings file to share the lock.

Do not set `LIPIDMIX_TRANSPORT=streamable-http` for this mode. The default
transport is `stdio`.

## Run the server from a deployed copy

Do not point the MCP client at the development checkout. A server started from the
checkout you edit picks up commits and half-written files through its lazy imports, so
one process can run two versions of the code, and a `git checkout` during a reanalysis
changes the tools under a running analysis (this happened on 2026-11-25). Run the server
from a **deployed copy**: a separate `git worktree` with a detached HEAD at a commit you
chose, with its own `.venv`, reading the development checkout's settings file.

```powershell
# From the development checkout (any folder inside it):
powershell -ExecutionPolicy Bypass -File scripts\deploy.ps1                  # create or move it to local main
powershell -ExecutionPolicy Bypass -File scripts\deploy.ps1 -Commit aa1956f  # a chosen commit
powershell -ExecutionPolicy Bypass -File scripts\deploy.ps1 -Status          # show its commit; change nothing
```

The script:

- creates the copy at `..\ms-data-parser-deploy` (next to the checkout; `-Path` to choose)
  with `git worktree add --detach`, or moves an existing copy with `git checkout --detach`.
  It refuses when the copy has uncommitted changes (never edit the copy) or when a process
  started from the copy is still running (the server or a pipeline worker; `-Force` overrides,
  but then the running analysis mixes versions);
- runs `setup.ps1 -ConfigPath <settings file>` inside the copy when the copy is new or the
  dependency locks (`uv.lock`, `requirements.lock.txt`, `pyproject.toml`) changed, so the copy
  has its own `.venv` that matches its own lock. When `r/renv.lock` changed it tells you to run
  `Rscript r/setup.R` in the copy (only needed for local-R pathway projection);
- points the copy at the development checkout's `lipidmix.local.toml` through `LIPIDMIX_CONFIG`
  (`-Config` to choose). The MS-DIAL Console lock (`data/.msdial-console.lock`) and the reference
  library cache live next to the settings file, so the checkout, its worktrees, the deployed
  server and its pipeline workers share one Console lock and one cache;
- appends `{at, path, from, to}` to `data/deploy-history.jsonl` next to the settings file, and
  prints the block for Claude Desktop.

### Switch Claude Desktop to the copy (once)

Replace the `ms-data-parser` entry in `claude_desktop_config.json` with the block the script
prints, then restart Claude Desktop. Replacing the entry replaces its `env` too: the printed block
sets only `PYTHONIOENCODING` and `LIPIDMIX_CONFIG`, so copy over any other variable the old entry
had (for example `LIPIDMIX_PLOT_OUTPUT`) before you save:

```json
{
  "mcpServers": {
    "ms-data-parser": {
      "command": "C:/Users/<name>/ms-data-parser-deploy/.venv/Scripts/python.exe",
      "args": ["-u", "C:/Users/<name>/ms-data-parser-deploy/server.py"],
      "env": {
        "PYTHONIOENCODING": "utf-8",
        "LIPIDMIX_CONFIG": "C:/Users/<name>/Metabolomix_with_LLM/lipidmix.local.toml"
      }
    }
  }
}
```

Claude Code sessions inside the development checkout keep using the checkout's `.mcp.json`
(and worktrees their own, from `scripts/new-worktree.sh`) — that is the server you develop
against, not the one you analyse with.

On mac / Linux, the same steps by hand: `git worktree add --detach ../ms-data-parser-deploy main`,
then `sh setup.sh` inside the copy, and set `LIPIDMIX_CONFIG` in the client entry to the
checkout's `lipidmix.local.toml`.

## Which version ran

The server measures its version **once, at start**: the commit, whether the tree had
uncommitted changes, and the folder name of the checkout (`metabolomix/core/version.py`).
Every record carries that value, so a result can be traced to the code that computed it even
when the copy is moved later:

| Where | Field |
|---|---|
| `dataset_status` | `server_version` (`0.1.0+<sha>`, `.dirty` when the tree had changes), `server_build` |
| statistics records (`reports/stats/*.json`) | `server` |
| reports (`write_report`, frontmatter) | `server` |
| pipeline run (`pipeline-run.json`) | `identity.created_by` (the server that created the run), `worker.code_version` (the worker that ran the stages) |
| pipeline receipt (`results/receipt.json`) | `code_version` |
| differential export (`dataset_export_differential`) | meta line `# code_version = ...` |
| evidence bundle (`manifest.json`) | `exporter.code_version` |

## Receiving Updates

Updates are applied **between runs**, never from a chat: there is no MCP tool that moves the
server's code. The server checks once per start whether it is behind and, if so, adds an
`update_available` key to `load_dataset` and `dataset_status`:

- a deployed copy (detached HEAD) is compared with the local `main`, without the network;
- a checkout on `main` is compared with `origin/main` after one background `git fetch`.

To update, when no analysis is running:

```powershell
git pull                                                     # in the development checkout, if you track origin
powershell -ExecutionPolicy Bypass -File scripts\deploy.ps1   # moves the copy, re-runs setup if the locks changed
```

then restart Claude Desktop. Pipeline runs that are still working keep the worker they
started with; the script refuses while such a worker (started from the copy) is alive.

The check stays silent whenever it cannot be sure: no network, no `git` on PATH, or a
checkout on a feature branch. Silence means "no news", not "up to date".

## Operational Notes

- Each analysis folder's `reports/` is each member's own local state.
  Nothing is shared between members by the server.
- Note writes serialize through a per-directory
  lock file (`.metabolomix.lock`), so concurrent tool calls (for example, two MCP
  client sessions on the same machine) do not interleave writes to the same
  directory. If a crashed process leaves a stale `.metabolomix.lock` behind, note
  writes time out; delete the file once no server is running.
- Figures are returned through MCP (`dataset_plot`); `save_figure` writes files only under the
  dataset's `reports/figures/`, never into the data directory.
