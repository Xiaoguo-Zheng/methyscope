# MethyScope

[Open the interactive demo](https://xiaoguo-zheng.github.io/methyscope/) · [Track Studio](https://xiaoguo-zheng.github.io/methyscope/studio.html) · [Windows launcher](launch_windows.bat) · [Example configuration](examples/demo_project/project.example.yaml) · [MIT](LICENSE)

Explore DNA methylation across samples in one genomic window. Compare CpG signal, MethyLasso and MethylSeekR domains, and DMR calls from DSS, dmrseq, MethyLasso, metilene and consensus tracks. MethyScope visualizes existing results. The built-in mm39 demonstration is synthetic.

## Quick start

1. Open the [demo](https://xiaoguo-zheng.github.io/methyscope/) and enter `chr7:142060000-142210000`. Zoom in to inspect CpGs, then export an SVG or PNG.
2. For local files, open `docs/index.html` offline. The first valid file clears the synthetic tracks. Reload to return to the demo.
3. On Windows, double-click `launch_windows.bat` for the demo on port 8050. Drop a project JSON onto the launcher for project mode on port 8052. YAML requires PyYAML.
4. For an HPC project, follow [the SSH instructions](#linux-hpc-and-windows-browser). Check the assembly, sample IDs, units, comparison direction and index counts before interpreting the display. Replace the mm39 bookmarks when switching assemblies.

### Track Studio

[Open Track Studio](https://xiaoguo-zheng.github.io/methyscope/studio.html) or open `docs/studio.html` offline. The initial figure is synthetic. Choose a track type before selecting a file. The first local import replaces the synthetic example. On a live project, local tracks overlay the selected server tracks. Files imported in the tab are cleared on reload, reset or switching to the example.

- Enter a zero-based, half-open range up to 2 Mb, or an exact gene symbol from the project or a local BED12 track. Drag across a genomic track to zoom. The molecule grid uses evenly spaced CpGs with connectors to genomic positions.
- Toggle tracks and drag their labels to reorder them within sections. Contact maps stay above the signals and gene models below. Add promoter or DMR intervals with **Highlight**. Choose area or line for coverage and dots or stems for methylation.
- Keep units and normalization consistent. Quantitative files use BigWig or four-column bedGraph. **Signed difference** displays precomputed differences. Match axes only within a comparable assay and unit. Server CpG tracks use the project API, which may bin or subsample at wide zoom. Local tracks have a limit of 20,000 values per window.
- Export the current figure as SVG or PNG, or print to PDF. **Tables** saves a TSV with site, pair and pattern rows for all covered haplotype tracks, including patterns omitted from the display. Blank statistics are unavailable. Coordinates in the exported site columns are zero-based.

#### Locus figures and gene direction

[Open the compact locus example](https://xiaoguo-zheng.github.io/methyscope/studio.html?view=locus). Choose **Locus figure** to hide contact maps and haplotype panels temporarily. Return to **All tracks** to show them again. Click the color swatch next to a track to change its color. Names containing P6KO, P6OE, D1KO or 3abKO get consistent colors across assays. **Figure title & guides** accepts a title, a subtitle and zero-based vertical guides such as `chr7:129000`. To highlight custom regions, load a BED file as **Highlight**.

Red gene models show transcription direction with chevrons and signed labels. The plus strand points right and the minus strand points left. Grey models marked (.) have no known strand. **Promoters** shades 2 kb upstream of each visible, oriented gene model, using the gene boundary rather than individual transcript start sites. For older project indexes, rerun `methyscope prep` on the original annotations to preserve unknown strand values. Earlier versions stored missing strands as plus.

#### Methylation haplotypes and ASM

Try the [synthetic phased file](examples/synthetic-phased.hapInfo.txt) using **Haplotype** and **1-based**. For a real sample, provide one tab-separated hapInfo file per sample, optionally gzip-compressed. Subset large text files to the locus first. The first four columns follow the [MONOD2](https://github.com/dinhdiep/MONOD2) hapInfo convention. The last two are MethyScope extensions.

```text
#block	calls	count	positions	haplotype	phase_set
chr7:100-200	CCTN	12	101,121,155,172	HP1	PS1
chr7:100-200	TTTC	10	101,121,155,172	HP2	PS1
```

The block label starts with the chromosome. Each C (methylated), T (unmethylated) or N (missing) corresponds to one ordered CpG position. Select the position base before import. Use counts of independent molecules. Summarized CpG percentages cannot reconstruct molecule patterns or parental origin. Supply independently phased calls for HP1 and HP2 within the same phase set. The viewer does not phase reads or run MONOD2.

Each row represents a distinct pattern with its multiplicity in the selected window. **Rows shown** affects display only. Pooled methylation and signed r² include unphased molecules. Signed r² is the squared binary correlation with its original sign, computed on jointly called molecules. Constant or undercovered pairs are grey (minimum 20 by default). Select one block and phase set per track, with up to 100 CpGs in view.

For each CpG with at least five calls per HP by default, ASM displays the difference in methylated fractions (HP1 minus HP2). The two-sided Fisher exact test uses methylated and unmethylated counts for the two haplotypes. Benjamini–Hochberg correction covers only tested CpGs in that sample, block, phase set and visible window. Changing the window can change q values. Stars mark q < 0.05. This is an exploratory within-sample view. Check mapping bias, duplicate molecules, phase quality and replicate consistency before drawing biological conclusions.

#### Hi-C

For native binary files install the optional [hictkpy](https://hictkpy.readthedocs.io/) reader with a supported Python version. Run the command where the matrix is stored.

```bash
python -m pip install -e ".[hic]"
methyscope studio --hic sample.hic --port 8053
# Alternatively, combine a local matrix with the existing project tunnel
methyscope studio --project-port 8051 --hic sample.mcool --port 8053
```

Open <http://127.0.0.1:8053/studio.html>. Repeat `--hic` for multiple fixed-bin .hic, .cool or .mcool files. Omit it to attach only the project. If Studio runs on a cluster, forward its loopback port over SSH. Avoid exposing project ports to the network.

Choose triangle or square, linear or log1p, depth in bp (0 for the whole window), and a resolution. The viewer fetches one cis window at a time, up to 240 bins. Use only normalizations stored in the file. NONE displays stored values. Each contact map has its own color scale.

For the static web page, export a **binned contact TSV** for the locus. Use one triangle, one row per bin pair, one fixed bin width, zero-based grid-aligned starts and no header. Omitted pairs are treated as zero. This format differs from raw read-pair files.

```text
chr7	100000	100000	1000	125
chr7	100000	101000	1000	75
chr7	101000	101000	1000	110
```

The visualization draws inspiration from [myigv](https://github.com/junjunlab/myigv) and [pyGenomeTracks](https://pygenometracks.readthedocs.io/en/latest/content/tracks/hic_matrix.html). The SVG renderer and haplotype statistics run directly in the browser.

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

| Data | Prepare | Where to view it |
| --- | --- | --- |
| WGBS or GM-seq | One CpG methylation BigWig per track, preferably fractions from 0 to 1 | `samples[].methylation_bw` renders the signal as a percentage |
| Methylation domains | BED with a state in column 4 and an optional score in column 5 | `samples[].domains` groups intervals by source |
| Differential methylation | Tab-separated intervals with a direction, signed difference and optional adjusted P value | `contrasts[].dmrs` groups results by contrast and caller |
| CUT&Tag | Normalized signal BigWig and peak BED for each mark | Track Studio → CUT&Tag / ChIP and BED / peaks |
| RNA-seq | Coverage BigWig, plus expression or differential results keyed by gene ID | Track Studio → RNA coverage. Gene-level expression tables require separate analysis. |

**Do not assign CUT&Tag or RNA-seq BigWigs to `methylation_bw`.** The classic browser and the server infer methylation units and the plot uses a fixed 0–100% axis. A shared file format does not imply shared units. For joint inspection in a genome browser, load the three assays as separate tracks at the same locus. Compare samples on a common scale within each assay.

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
node --test tests/haplotypes.test.js tests/genes.test.js
```

The tests generate small fixtures locally. Install the hic extra and pyarrow for the optional binary round trips. Keep the HTML and JavaScript in `docs/` and `src/methyscope/static/` identical. GitHub Actions exercises Python 3.10 and 3.12 on Windows, macOS and Linux. For GitHub Pages, publish `main` → `/docs`.

## License

[MIT License](LICENSE) © 2026 Xiaoguo Zheng.
