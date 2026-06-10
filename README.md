# covSPECTRUM Mutation Frequency CLI

Query **global** SARS-CoV-2 amino acid mutation frequencies from [LAPIS](https://lapis.cov-spectrum.org/open/v2/docs/) — the same API that powers [covSPECTRUM](https://cov-spectrum.org).

Given a table of mutation sites and dates, this tool:

1. Fetches weekly frequencies from LAPIS  
2. Prints the frequency at each input date  
3. Writes timeline plots (labeled + two embeddable chart-only versions)  
4. Saves a full weekly time series as CSV  

No API key is required. Internet access is required for the first run (responses can be cached locally).

---

## Requirements

| Requirement | Version |
|-------------|---------|
| Python | 3.10+ (3.12 recommended) |
| pip | any recent version |
| Internet | needed to reach `lapis.cov-spectrum.org` |

**Python packages** (installed via `requirements.txt`):

- `requests` — LAPIS HTTP client  
- `pandas` — read input tables  
- `matplotlib` — plots  

---

## Quick start

```bash
# 1. Clone or download this folder, then:
cd cov-mutation-frequency

# 2. (Recommended) create a virtual environment
python -m venv .venv
# Windows:
.venv\Scripts\activate
# macOS/Linux:
# source .venv/bin/activate

# 3. Install dependencies
pip install -r requirements.txt

# 4. Run on the example file
python -m cov_mut_freq.cli --input examples/input.csv --output output/

# 5. Or run the full testing table
python -m cov_mut_freq.cli --input examples/testing_cases.csv --output output_test/ --cache-dir .cache
```

First run may take 1–3 minutes depending on how many mutations you query. Re-runs with `--cache-dir .cache` are much faster.

---

## Input

### File format

CSV or TSV with **two required columns** (names are flexible):

| Column | Accepted names | Example |
|--------|----------------|---------|
| Mutation | `mutation`, `site`, `mutation_site`, `mut`, `Mutation Site` | `S:371` |
| Date | `date`, `collection_date`, `sample_date`, `input_date`, `Earliest Emergence Date (Lineage)` | `2023-06-15` or `2023-06-15 (BA.1)` |

Extra columns (region, citations, patient counts, etc.) are **ignored**.

**Minimal example** (`examples/input.csv`):

```csv
mutation,date
S:371,2023-06-15
S:484,2023-06-15
S:S371F,2024-01-10
```

**Rich example** (`examples/testing_cases.csv`) — same tool, wider table with metadata columns.

### Mutation notation

| You type | Meaning |
|----------|---------|
| `S:371` | Any mutation at Spike position 371 |
| `S:S371F` | Specific change S→F at position 371 |
| `S:371F` | Shorthand for a specific mutation |
| `ORF1a:114` | Any mutation at ORF1a position 114 |
| `nsp9:35` | Mapped automatically to ORF1a coordinates |

Supported genes: `S`, `E`, `M`, `N`, `ORF1a`, `ORF1b`, `ORF3a`, `ORF6`, `ORF7a`, `ORF7b`, `ORF8`, `ORF9b`.

Invalid rows (empty mutation, missing date, malformed notation) are **skipped** with a message; other rows still run.

### Date parsing

- ISO dates work: `2020-07-07`  
- Text after the date is stripped: `2022-01-20 (BA.1)` → `2022-01-20`  

---

## Output

For each input row, the tool writes plots and appends rows to one combined `summary.csv`.

### Directory layout

```
output/
├── summary.csv                          # all weekly data for all rows
├── S_371_2023-06-15_timeline.png        # labeled chart (±6 months around date)
├── minimal/
│   └── S_371_2023-06-15_timeline.png    # embeddable, 2020-02 → 2022-08
└── extended/
    └── S_371_2023-06-15_timeline.png    # embeddable, 2020-02 → 2025-05
```

### Plot types

| Folder / file | X-axis | Y-axis | Axes & title |
|---------------|--------|--------|--------------|
| `output/*.png` | ±6 months around input date (from 2020-02) | 0–50% | Yes |
| `output/minimal/*.png` | **2020-02-01 → 2022-08-31** (fixed) | 0–50% | No — chart only |
| `output/extended/*.png` | **2020-02-01 → 2025-05-31** (fixed) | 0–50% | No — chart only |

All charts include:

- Blue frequency curve with shaded area  
- Solid red vertical line at the **input date**  

Minimal and extended plots are thin strip charts (~4.8 × 1.15 in) designed for Excel cells.

### `summary.csv` columns

| Column | Description |
|--------|-------------|
| `mutation` | Your input mutation string |
| `lapis_mutation` | Normalized name from LAPIS (e.g. `S:484` → `S:E484`) |
| `input_date` | Date from your table |
| `week_start`, `week_end` | Weekly bucket |
| `count`, `coverage` | Raw LAPIS counts |
| `frequency` | `count / coverage` (0–1) |
| `total_sequences_in_week` | Total sequences in that week globally |
| `is_input_week` | `True` for the week containing your input date |

### Console output

Example:

```
S:371 @ 2022-01-20 (week 2022-01-17 to 2022-01-23): frequency 98.08% (161554/164717)
Wrote plot to output_test\S_371_2022-01-20_timeline.png
Wrote minimal plot to output_test\minimal\S_371_2022-01-20_timeline.png
Wrote extended plot to output_test\extended\S_371_2022-01-20_timeline.png
```

---

## Command-line options

```bash
python -m cov_mut_freq.cli --input <file> [options]
```

| Flag | Default | Description |
|------|---------|-------------|
| `-i`, `--input` | *(required)* | Input CSV/TSV path |
| `-o`, `--output` | `./output` | Output directory |
| `--window-months` | `6` | Months before/after each input date (labeled plots) |
| `--resolution` | `weekly` | `weekly` or `biweekly` buckets |
| `--cache-dir` | *(none)* | Cache LAPIS JSON responses (e.g. `.cache`) |
| `--breakdown` | off | Print top substitutions at each position for the input week |

---

## How frequency is calculated

Matches [covSPECTRUM / LAPIS](https://lapis.cov-spectrum.org/open/v2/docs/concepts/mutation-filters/):

```
frequency = count / coverage
```

- **coverage** — sequences with an unambiguous amino acid call at that site  
- **Position-only** (`S:371`) — `count` = sequences with **any** mutation at that site  
- **Specific** (`S:S371F`) — `count` = sequences with that exact change  

Data scope: **global** open Nextstrain dataset (`sars_cov-2_nextstrain_open`). No country filter is applied in v1.

---

## Troubleshooting

| Problem | Fix |
|---------|-----|
| `Python was not found` | Install Python 3.10+ from [python.org](https://www.python.org/downloads/) and check “Add to PATH” |
| `No module named 'pandas'` | Run `pip install -r requirements.txt` inside your venv |
| `Could not find required column` | Rename columns to `mutation` and `date`, or use aliases listed above |
| `Skipping '...': Invalid mutation` | Use `Gene:Position` format (e.g. `ORF1a:114`, not bare `114`) |
| LAPIS timeout / error | Retry; use `--cache-dir .cache` so partial results are saved |
| Plot looks flat near 0% | Rare mutations are genuinely low globally; check `summary.csv` |
| High mutation clipped at 50% | Y-axis is capped at 50% for comparability across sites |

---

## Project structure

```
cov-mutation-frequency/
├── README.md
├── requirements.txt
├── examples/
│   ├── input.csv              # minimal 3-row example
│   └── testing_cases.csv      # full SPI mutation table
├── cov_mut_freq/
│   ├── cli.py                 # entry point
│   ├── io.py                  # read input tables
│   ├── mutations.py           # parse mutation strings
│   ├── timeline.py            # build date windows
│   ├── lapis_client.py        # LAPIS API + cache
│   └── plot.py                # matplotlib charts
└── output/                    # created when you run (gitignored)
```

---

## Data source & credits

- [covSPECTRUM](https://cov-spectrum.org) — variant analysis platform  
- [LAPIS API](https://lapis.cov-spectrum.org/open/v2/docs/) — sequence query backend  
- [LAPIS mutation filter docs](https://lapis.cov-spectrum.org/open/v2/docs/concepts/mutation-filters/)  

Please cite covSPECTRUM / LAPIS in publications that use this tool.

---

## Publish to GitHub

**Git** is already on this machine (`git version 2.54+`). **GitHub CLI (`gh`)** can be installed with:

```powershell
winget install GitHub.cli
```

Cursor’s GitHub sign-in is **separate** from `gh` and from `git push`. You still need a one-time login in the terminal:

```powershell
gh auth login
```

Choose: GitHub.com → HTTPS → Login with a web browser (use the same GitHub account as Cursor).

Then from this folder:

```powershell
cd cov-mutation-frequency

# Set your commit identity once (use your GitHub name/email)
git config user.name "Your Name"
git config user.email "your-email@example.com"

git commit -m "Add covSPECTRUM mutation frequency CLI"
git branch -M main

# Create repo and push (pick public or private)
gh repo create cov-mutation-frequency --public --source=. --remote=origin --push
```

If the repo already exists on GitHub:

```powershell
git remote add origin https://github.com/YOUR_USERNAME/cov-mutation-frequency.git
git push -u origin main
```

---

## License

This tool is provided as-is for research use. LAPIS data are subject to the terms of the underlying sequence repositories (GISAID / GenBank / Nextstrain open data).
