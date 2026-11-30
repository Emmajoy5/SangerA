# Sanger Automator

Sanger Automator checks Sanger sequencing traces in your browser. It also builds consensus sequences, aligns sequences and draws phylogenetic trees. Your files are never uploaded. The only thing that can leave the page is an accession number you ask NCBI to fetch, after you confirm.

It is one HTML file. There is no account, no server and nothing to install.

![The Sanger Automator logo](logo.png)

## Try it

- Open `app.html` in a browser (double-click it), or
- use the hosted page: publish this repository with GitHub Pages and open it at `https://Emmajoy5.github.io/SangerA/`.

`index.html` is a short introduction page with a video of the workflow. `app.html` is the tool itself.

## What it does

The page has four tabs. Each result lists the steps that were taken, with the numbers behind them.

| Tab | What you do there |
| --- | --- |
| Traces | Drop AB1 files. Forward and reverse reads are paired by file name, trimmed on quality, merged and graded. You can read the chromatogram. |
| Sequences | Collect sequences from FASTA files, pasted text, NCBI accession numbers or your trace results. Trim primers, keep a region, reverse-complement. |
| Consensus | Make one sequence from many, with no chromatograms needed. Choose how much agreement a base needs and whether disagreements become ambiguity codes (R, Y and so on) or N. |
| Align and tree | Align the sequences, then draw a Neighbor-Joining or UPGMA tree with bootstrap support. Download the alignment, Newick file, tree image and distance table. |

Other details:

- Files that have no quality scores are read and flagged. A reverse read that is already reverse-complemented is detected and used.
- Sequences that run the wrong way round are turned over before alignment.
- Distances can be K2P, JC69 or p-distance. The tree can be rooted at the midpoint or on an outgroup. The bootstrap seed is fixed, so the numbers repeat.
- Exports: FASTA, PHYLIP, Newick, SVG, PNG, CSV, JSON, an HTML report and a zip of everything.

## What leaves your computer

| Stays on your computer | Sent only if you ask |
| --- | --- |
| AB1 and FASTA files, your sequences, all results | The accession numbers you typed (and a base range, if you set one), to NCBI's data server, after you confirm. NCBI can see your network address. |

- Nothing is saved. Closing or reloading the tab clears everything. If the tab stays open, each result is cleared 24 hours after it was made.
- The page sets a content security policy that only allows connections to `eutils.ncbi.nlm.nih.gov`.
- The tool cannot run BLAST. The BLAST link opens NCBI with your sequence filled in. Clicking it sends that sequence to NCBI.

## Limits

This is a quick tool. It does not replace specialist programs.

- The trace merge is a simple method. It does not resolve overlapping peaks. It was tested on synthetic files and has not been compared with the validated desktop engine on real data. Check results you will rely on.
- Alignment uses a centre-star method. For distant or messy sequences, use MAFFT or similar. Sequences over 6,000 bases cannot be aligned here, so keep the region you need.
- Trees are built from distances. For a figure you will publish, export the alignment and rerun the tree in IQ-TREE or similar. Bootstrap percentages show how stable a grouping is. They are not the probability that it is true.
- Fetching accession numbers has been tested against a mock of NCBI, not the live service.
- Limits: 200 sequences, 100,000 bases per sequence, 100 accession numbers per fetch, 500 bootstrap replicates.

## Host it for your group

1. Put `index.html`, `app.html` and the image and video files in the repository.
2. In the repository settings, open Pages and publish from the main branch.
3. Share the address. Nobody has to sign up.

## Build and test

The source is in `src/`. `app.html` is built from it.

```
cd src
python3 build.py
```

This writes `src/sanger_automator_standalone.html` and refreshes `app.html`.

Tests need Node, and Python with Playwright and its Chromium for the page tests. `crosscheck.py` also needs NumPy and SciPy.

```
cd src
node test_core.js          # AB1 reading, trimming, merging
node test_seqtools.js      # alignment, consensus, trees, primers, NCBI fetch (mocked)
python3 crosscheck.py      # Neighbor-Joining and UPGMA against independent references
python3 test_page.py       # traces tab in Chromium
python3 test_tools_page.py # sequences, consensus, align and tree tabs in Chromium
```

What is in `src/`:

- `core.js`: AB1 parsing, quality trimming, forward and reverse merge
- `pairing.js`: groups file names into samples
- `seqtools.js`: FASTA and accession parsing, alignment, consensus, distances, trees, primers, NCBI fetch
- `ui.js` and `tools_ui.js`: the page
- `template.html` and `app.css`: markup and styles

## Licence

MIT. Copyright 2026 Emmanuel Fajoyegbe, Osun State University. See `LICENSE`.
