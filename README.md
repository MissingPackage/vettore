# Vettore

A desktop plasmid editor and cloning simulator for the bench: open a construct, read its map,
plan the cloning, order the primers, check the clone against its Sanger reads. It runs
entirely on your own computer — Windows 10/11 or Linux — with no account, no cloud service and
nothing to install.

### ⬇ Download

**[Vettore for Windows](https://github.com/MissingPackage/vettore/releases/latest/download/Vettore-windows-x64.zip)**
 · [Vettore for Linux](https://github.com/MissingPackage/vettore/releases/latest/download/Vettore-linux-x64.zip)

Unzip anywhere, then run `Vettore.exe` (Windows) or `Vettore` (Linux). On Windows, SmartScreen
warns about an unsigned app the first time: choose **More info → Run anyway**.
Start here: **[user guide](docs/USER-GUIDE.md)** · what changed: [changelog](CHANGELOG.md).

## What it does

**Files from colleagues**
- Opens `.dna`, GenBank (`.gb`, `.gbk`, `.ape`), EMBL, FASTA, `.xdna`, `.gck`, `.ab1` and plain
  sequence text, recognising the format from the content — a GenBank file saved as `.txt` opens
  too — and keeping features, colours, primers (with their 5′ tails) and topology.
- Keeps vendor conventions: feature colours written in notes and non-standard feature types
  open as their authors drew them, and annotations whose label does not match their sequence
  are flagged.
- Saves GenBank, FASTA or `.dna`; never overwrites a file it cannot write back without losing
  something, and says so in plain words. Paste a sequence from an email as a new file, copy a
  selection as FASTA, export maps as SVG or PNG for figures.
- Map, Sequence, Enzymes, Features, Primers, History and Lineage views, with editing, undo and
  find (DNA or protein, with mismatches). History keeps every input of a cloning step, ready to
  reopen, and travels inside the saved file; the Lineage tab draws the documents a construct was
  made from, each with the step it came out of.
- Opens a public GenBank record by its accession (File → Open from NCBI…). It is the only thing
  in Vettore that uses the internet, only when you press Open, and it sends nothing but the
  accession.

**Enzymes**
- REBASE commercial enzymes, one per specificity; sets for unique, unique-and-dual, 6+, type IIS
  and Golden Gate cutters.
- Cut positions and ends per site, and a warning when Dam or Dcm methylation falls inside a
  site that REBASE records as blocked.

**Cloning simulation** — each with a live preview, warnings and the primers to order
- Restriction cloning: insert one fragment or several in one ligation, delete a fragment, ligate
  fragments into a linear or circular molecule; directionality and self-ligation checks.
- Gibson, NEBuilder HiFi and In-Fusion assembly of one or more inserts, with the homology arms
  designed for you.
- Golden Gate with junction-overhang checks; Gateway BP and LR reactions, including MultiSite
  LR with up to four entry clones; TA, GC and TOPO cloning (with the CACC check for directional
  TOPO); annealed-oligo cloning for gRNAs, shRNAs and linkers.
- PCR (tailed primers, amplicons across the origin), site-directed mutagenesis with back-to-back
  primers, primers placed on a region at a target Tm, and primer3 design of the best pairs
  around a region with hairpin and dimer checks.
- The primers your lab already has, kept in one shared `.csv` that colleagues can edit at the
  same time: searched, drawn on any open plasmid wherever they bind (either strand, tails and up
  to two mismatches, with the alignment shown base by base), offered when a pair you own already
  amplifies the region you were about to design for.

**Verification**
- Sanger reads aligned to the expected construct on either strand, with chromatograms, a
  one-line verdict and every difference in plasmid coordinates with the read quality behind it.
- Two or more reads of one clone assembled into a consensus over the expected plasmid: which
  stretches are read on both strands, which differences are confirmed by the read quality and
  which to check in the trace, and the whole verdict saved as a new annotated document.
- Several sequences aligned against a reference, or all to each other with none privileged
  (progressive alignment, up to 50 sequences), with a consensus, a conservation bar and the
  differences between any two, ready for a spreadsheet.
- Simulated agarose gels against NEB, Thermo and Invitrogen ladders, and the single or double
  digest that tells the expected clone from the wrong ones on one gel — chosen from the enzymes
  in your own freezer, with the buffer you digest each in.
- Automatic annotation of 60 elements: AAV ITRs, promoters (the name says the species where a promoter is used in more than one),
  WPRE, polyA signals, selection markers, origins, fluorescent proteins, recombinases and their
  sites, 2A peptides, an IRES, Cas9 and epitope tags. Every entry is a real stretch of a public
  GenBank record at the coordinates that record annotates, shown in the dialog; 31 of the 60 were
  each found again in a second, independent record and 29 still rest on one. A coding sequence whose reading frame
  the construct broke is said to be broken rather than passed as a 99 % match. Plus an AAV
  packaging check of the cargo between the ITRs.

It behaves like a desktop application: double-clicking a sequence file opens it in the running
window (and, if you choose, in Vettore at all), and closing with unsaved work asks first.

Primer Tm is always shown with the model and conditions behind it, with presets matching NEB's
calculator for Q5 and Taq. Three public sample constructs (pUC19 and two AAV transfer plasmids)
come with the app to try everything on.

## How it is built

The biology runs on open, tested libraries — [pydna](https://github.com/pydna-group/pydna) and
[Biopython](https://biopython.org) for cloning and sequence handling,
[primer3-py](https://github.com/libnano/primer3-py) for thermodynamics — and every simulation is
tested against sequences worked out by hand. The editor is built on
[Open Vector Editor](https://github.com/TeselaGen/tg-oss). Status and roadmap:
[`specs/vettore.md`](specs/vettore.md).

| Layer | Technology |
|---|---|
| UI | React + Open Vector Editor (`frontend/`) |
| Bridge | FastAPI on `127.0.0.1`, random port, per-session token (`src/vettore/server.py`) |
| Biology engine | pydna, Biopython, primer3-py (`src/vettore/`) |
| Window | pywebview: Edge WebView2 on Windows, Qt WebEngine on Linux (`src/vettore/app.py`) |
| Packaging | PyInstaller (`packaging/`), built and smoke-tested in GitHub Actions |

Logs are written to `~/.vettore/vettore.log` (`%USERPROFILE%\.vettore\vettore.log` on Windows).

## Develop

Requirements: Python 3.12 with [uv](https://docs.astral.sh/uv/), Node.js 24.

```sh
uv sync --extra dev
(cd frontend && npm ci && npm run build)
uv run vettore path/to/file.dna     # native window
uv run vettore --browser            # system browser instead of a native window
```

Tests:

```sh
uv run pytest                                   # Python engine and API
(cd frontend && npm test)                       # unit tests
(cd frontend && npx playwright test)            # end-to-end, browser mode
```

Packaging (one-folder build in `dist/Vettore`):

```sh
rm -rf src/vettore/static && cp -r frontend/dist src/vettore/static
uv run pyinstaller packaging/vettore.spec --noconfirm
uv run python packaging/smoke_test.py dist/Vettore/Vettore
```

On Linux the native window uses Qt WebEngine and needs the usual X11/xcb libraries
(on Debian/Ubuntu: `libxcb-cursor0 libxcb-icccm4 libxkbcommon-x11-0 libegl1 libnss3`).

## Licence

GPL-3.0-or-later — see [`LICENSE`](LICENSE). The packaged build links primer3-py
(GPL-2.0-or-later) in-process, so the whole distributed work is under the GNU GPL.
Third-party components and data sources are listed in
[`THIRD-PARTY-NOTICES.md`](THIRD-PARTY-NOTICES.md).
