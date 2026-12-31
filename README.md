# MethyScope

[Open the interactive demo](https://xiaoguo-zheng.github.io/methyscope/) · [Windows launcher](launch_windows.bat) · [Example configuration](examples/demo_project/project.example.yaml) · [MIT](LICENSE)

Explore DNA methylation across samples in one genomic window. Compare CpG signal, MethyLasso and MethylSeekR domains, and DMR calls from DSS, dmrseq, MethyLasso, metilene and consensus tracks. MethyScope visualizes existing results. The built-in mm39 demonstration is synthetic.

## Quick start

1. Open the [demo](https://xiaoguo-zheng.github.io/methyscope/) and enter `chr7:142060000-142210000`. Zoom in to inspect CpGs, then export an SVG or PNG.
2. For local files, open `docs/index.html` offline. The first valid file clears the synthetic tracks. Reload to return to the demo.
3. On Windows, double-click `launch_windows.bat` for the demo on port 8050. Drop a project JSON onto the launcher for project mode on port 8052. YAML requires PyYAML.
4. For an HPC project, follow [the SSH instructions](#linux-hpc-and-windows-browser). Check the assembly, sample IDs, units, comparison direction and index counts before interpreting the display. Replace the mm39 bookmarks when switching assemblies.

## Choose a mode

| Mode | Data source | What runs where |
| --- | --- | --- |
| [Demo](https://xiaoguo-zheng.github.io/methyscope/) | Synthetic mm39 examples | Browser only |
| Offline | Files dropped into `docs/index.html` | Browser reads selected files locally |
| Project | BigWig and indexed annotations | Python serves regions to a browser on the same PC or through SSH |

The static page needs no Node build, Python or remote API. Use a recent Edge, Chrome or Firefox with `DecompressionStream` for compressed tracks. The browser reads text tracks into memory. Prefer project mode for large collections. In project mode, local drops overlay server tracks and can override matching sample IDs.

### Install the CLI

Python 3.9+ with SQLite is required. The JSON workflow has no mandatory third-party runtime packages.

```bash
git clone https://github.com/Xiaoguo-Zheng/methyscope.git
cd methyscope
python -m venv .venv
# Linux / macOS
source .venv/bin/activate
# Windows PowerShell, instead of source
# .\.venv\Scripts\Activate.ps1
python -m pip install -e .
methyscope demo --port 8050
```

Open <http://127.0.0.1:8050/>. Stop the foreground service with Ctrl+C. Optional extras include `python -m pip install -e ".[yaml]"` for YAML or `".[fast]"` for pyBigWig and PyYAML on supported platforms. The built-in reader is the fallback.

### Prepare real tracks

```text
l.igv_tracks/
  1.methylation/  SampleA.merged.percent.Cov5.bw
  2.DMR/          A_vs_B/A_vs_B_DSS.bed.gz
  3.domains/      MethyLasso/SampleA.domains.bed.gz
                  MethylSeekR/SampleA.domains.bed.gz
  4.annotations/  mm39_genes.gtf.gz
                  mm39_CGI.bed.gz
```

```bash
methyscope init --igv-dir /path/to/l.igv_tracks -g mm39 -o project.json
# Review the generated paths, IDs, bookmarks, groups and comparisons.
methyscope prep -c project.json
methyscope serve -c project.json --port 8050 --no-browser
```

- The scanner prefers `*.merged*.bw` over other `*.bw` files. If `1.methylation` is absent it looks in the input directory. Filename matching and grouping are heuristics. Check for missing files, ambiguous sample names and duplicate IDs. Specify custom tracks directly in JSON or YAML. Relative paths resolve against the configuration file.
- Genomic intervals use zero-based, half-open BED coordinates. Domains use tab-separated chromosome, start, end, state (e.g. UMR, LMR, DMV, PMD) and optional score. DMR tables can use a header such as `chrom  start  end  direction  diff  qval` with tabs. Check the sign convention of your comparison. Use GTF with gene names or gene BED for gene search.
- For browser drops, include `dmr`, `dss`, `dmrseq`, `metilene` or `consensus` in DMR filenames. Other text tracks are read as interval annotations, including bedGraph. Use BigWig for a quantitative signal. Use uncompressed file containers for BigWig and optional gzip for text.
- The viewer estimates whether BigWig values are fractions or percentages from observed values. Very low percentage tracks can be ambiguous. DMR differences with absolute value up to 1.05 are treated as fractions. Verify units before interpreting plots.
- `prep` builds `.methyscope_cache/index.sqlite` beside the configuration. BigWig stays on disk. Use a separate working directory per project or pass the same unique `--cache` path to both commands. Stop the server and rerun `prep` after changing annotations. Missing annotation paths can yield zero rows.

### Input formats and assay limits

Use the same reference assembly and chromosome names throughout a project. The `-g` option sets an assembly label. It does not convert coordinates.

| Data | Prepare | How v0.1.0 handles it |
| --- | --- | --- |
| WGBS or GM-seq | One CpG methylation BigWig per track, preferably fractions from 0 to 1 | `samples[].methylation_bw` renders the signal as a percentage |
| Methylation domains | BED with a state in column 4 and an optional score in column 5 | `samples[].domains` groups intervals by source |
| Differential methylation | Tab-separated intervals with a direction, signed difference and optional adjusted P value | `contrasts[].dmrs` groups results by contrast and caller |
| CUT&Tag | Normalized signal BigWig and peak BED for each mark | Requires independent signal and peak tracks in a separate viewer |
| RNA-seq | Coverage BigWig, plus expression or differential results keyed by gene ID | Requires dedicated coverage and gene-level views |

**Do not assign CUT&Tag or RNA-seq BigWigs to `methylation_bw`.** Both the browser and the server infer methylation units and the plot uses a fixed 0–100% axis. A shared file format does not imply shared units. For joint inspection in a genome browser, load the three assays as separate tracks at the same locus. Compare samples on a common scale within each assay.

Example input before converting sorted CpG bedGraph to BigWig. Each row represents one measured cytosine. Omit missing sites instead of filling them with zero.

```text
chr7	142134000	142134001	0.72
chr7	142134050	142134051	0.31
```

Example DMR table for project mode. Here `diff` is the case fraction minus the control fraction. A value of 0.24 represents an increase of 24 percentage points.

```text
chrom	start	end	direction	diff	qval
chr7	142133800	142136400	Hyper	0.24	0.003
```

For matched assays, keep a separate manifest with a shared biological sample ID, condition, replicate, assay, target, assembly, signal unit and file path. Use distinct library IDs. A sample-level manifest is for bookkeeping and is not a MethyScope configuration.

### Linux HPC and Windows browser

Use the cluster's permitted compute environment. Run the following from a checkout on the host where the service will run. The helper uses the source tree directly and needs no internet access.

```bash
bash scripts/methyscope_sylogin3.sh /path/to/l.igv_tracks 8050 "$HOME/.methyscope/project1"
```

Select a Python interpreter with `PYTHON=/path/to/python3` and assembly with `GENOME=mm39`. The helper caches the configuration and index. Set `REBUILD=1` to reindex, or choose a fresh work directory to rescan. On Slurm sites that allow lightweight viewing on a login host, set `METHYSCOPE_SLURM_PREP=1 PARTITION=your_queue` to schedule indexing with srun. Within an existing allocation, indexing runs there directly.

From Windows PowerShell, connect to the **same host** shown by the helper. Replace the example hostname and username.

```powershell
ssh -N -o ExitOnForwardFailure=yes -L 127.0.0.1:8051:127.0.0.1:8050 user@service-host
# If the service runs on an allocated node reachable via a login host
# ssh -J user@login-host -N -L 127.0.0.1:8051:127.0.0.1:8050 user@compute-host
```

Open <http://127.0.0.1:8051/> and confirm the **Server** badge. If a login alias balances connections across nodes, use the actual hostname or launch and forward within a single SSH connection. Keep the service and tunnel open. The HTTP API has no authentication. Use trusted systems only. Loopback is accessible to other users on a shared host. Never publish project configs, SQLite caches or research tracks to Pages.

### Build a Windows executable

Run `scripts\build_windows_exe.bat` from a Windows checkout with Python. The script installs PyInstaller and PyYAML into the active environment, preferring a project `.venv`. The executable contains the viewer and CLI, with no project data.

```powershell
.\dist\MethyScope.exe demo
.\dist\MethyScope.exe serve -c project.json
```

### Development

```bash
python -m pip install -e ".[dev]"
python -m pytest -q
```

The tests generate small fixtures locally. Keep `docs/index.html` and `src/methyscope/static/index.html` identical. GitHub Actions exercises Python 3.10 and 3.12 on Windows, macOS and Linux. For GitHub Pages, publish `main` → `/docs`.

## License

[MIT License](LICENSE) © 2026 Xiaoguo Zheng.
