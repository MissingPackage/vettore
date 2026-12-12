# HANDOFF — Vettore

**Objective:** an offline plasmid editor that a molecular biologist can use daily without a
licence fee, keeping the workflow and layout bench scientists already know, with the
biology computed by tested engines (pydna / Biopython / primer3).

**Repo:** github.com/MissingPackage/vettore · **Guide:** `docs/USER-GUIDE.md` ·
**Spec:** `specs/vettore.md` · **Research notes:** private repo `MissingPackage/vettore-notes`

## State (2026-12-12) — v0.4.0

| Slice | State |
|---|---|
| S0 spike | done |
| S1 daily driver | done — plus EMBL/.xdna/.gck/plain text, content-based format detection, `.dna` writing, clipboard exchange, vendor conventions (colour notes, non-standard and `regulatory` feature types) |
| S2 cloning | done — restriction (one or several inserts), linear ligation, Gibson/HiFi/In-Fusion, PCR, mutagenesis, Golden Gate, Gateway BP/LR with MultiSite LR (up to four entry clones), TA/GC/TOPO, annealed oligos; Create All; History reopens inputs |
| S3 verification | done — gel, Sanger (verdict, read quality, wrong-plasmid detection), star alignment, common features with label checks, primer3 design |
| S4 polish | mostly — samples, help, preferences, AAV check, design tokens, in-app quit dialog, single window for double-clicked files, per-user file associations |
| S5 screening and lab memory | S5.1 diagnostic digest planner (lab enzymes with their buffers), S5.2 Sanger contig over several reads, S5.3 lab primer library (a shared .csv), S5.4 catalogue at 60 entries — every entry at a public record's own coordinates, and 31 of the 60 (0.3.1's 7 and this release's 24) found again in a second, independent record; the other 29 are still on one record each |
| S6 lineage and comparison | done — S6.1 construct lineage kept inside the saved file (inputs recorded by file name, never by path), S6.2 progressive multiple alignment (All to each other), S6.3 File → Open from NCBI… |

Evidence for 0.4.0: 1,120 pytest passed with 5 skipped (the 4 opt-in Qt window tests and one that needs non-root POSIX permissions), 205 vitest, 156 Playwright e2e, all green; CI builds Windows and Linux, runs the
packaging smoke test against the real binary (file round trips, cloning, primer design,
alignment, Sanger, samples, feature detection, file associations in dry run, second-start
hand-over) and screenshots the Windows window.

A field test on five vendor vector files (kept locally, never committed: no redistribution
licence) found an annotation error in one of them — a CMV enhancer/promoter labelled "PGK
promoter" — which Detect Common Features now flags. Vendor names and vector IDs stay out of the
public repository (details in the private notes repo).

## Public-surface rule

The repository is public. Nothing in it names or compares Vettore with any commercial tool:
features are described in domain terms. Before every release, sweep the public files for such
names (the checklist lives in the private notes repo; `tests/test_product_names.py` guards the
sources). The only allowed hits are Biopython's SeqIO format identifier in
`src/vettore/fileio.py` and the magic header the `.dna` format itself requires inside binary
`.dna` files (the Biopython test fixtures, and every `.dna` Vettore writes). Every release lists its new features in the
annotated tag and the GitHub release notes.

## Next steps, in order of value to a bench user

1. Check by hand on Windows (no Windows machine here): the in-app quit dialog under WebView2,
   per-user file associations in Explorer (icon, double-click), single-window hand-over,
   File → Print… / Save as PDF in the WebView2 window, that preferences set in one run are
   still there in the next (the per-user port of #18; the CI tests cover the logic, not a real
   second launch on Windows), and File → Open from NCBI… behind the lab's network (proxy,
   certificate store) on a real record such as MT612431.1.
2. Open a Vettore-written `.dna` in the program that defines the format: the round trip is
   verified only with Biopython and sgffp.
3. Roadmap S5/S6 (diagnostic digests, Sanger contig, lab primer library, human/mouse
   catalogue growth, construct lineage, progressive alignment, optional NCBI import): the user
   answered its questions on 2026-10-21 (private notes repo, `roadmap/S5-S6-roadmap-DRAFT.md`).
   Order: S5.1 → S5.3 → S5.2 → S5.4 → S6.1 → S6.2 → S6.3. S5.1, the diagnostic digest planner
   (`src/vettore/digest_planner.py`, `frontend/src/tools/digestPlanner.tsx`), and S5.3, the lab
   primer library — a shared .csv, with the one binding rule in `src/vettore/primer_library.py`,
   the dialog in `frontend/src/tools/primerLibrary.tsx` and the map overlay in
   `frontend/src/tools/libraryOverlay.ts` (overlay primers tagged with
   `fileio.OVERLAY_NOTE` and stripped on save) — are built, as are S5.2 (Sanger contig) and
   S5.4 (catalogue growth).
   Everything in the S5-S6 roadmap is on main and goes out in 0.4.0.
   Catalogue 0.3.1 added PGK (human, mouse), UbC, H1, 7SK, SFFV and full-length CAG; S5.4 added
   24 more (60 entries in all): the promoters of the cell-line pretests (SV40 early, human
   β-actin, EFS, HSV TK, RSV LTR, CBh), TRE (tight), Cre/FLPe/FLPo, loxN and F3, the EMCV IRES, P2A and
   T2A, WPRE3, hGH and rabbit β-globin polyA, PuroR/BlastR/HygR/ZeoR and the Myc and V5 tags.
   Still out, for want of evidence rather than want of work: mouse U6, H1, 7SK, UbC, Eef1a1 and
   Gfap and human CAMK2A (no public vector record annotates them); the MeCP2 promoter (none
   found at all); mDlx, Dre, rox and lox511 (one record or one patent family only — and one
   patent record labelled "lox511" carries loxP's spacer, so those annotations cannot be
   trusted); E2A and F2A (no two independent records); iCre (the codon-optimised Cre: public records
   hold two unrelated codon versions, and the only two records that agree on one are
   MK773642.1 and MK773643.1, from a single submission, so neither version has a second
   independent record — the catalogue carries the P1 gene instead); 6×His
   (18–21 bp of CAC/CAT repeats, too short to annotate without false hits). Each needs a second independent record before it can
   be added — see the PR for S5.4 for the searches already run.
4. Progressive multiple alignment (S6.2) is built in Python (`src/vettore/msa.py`,
   `frontend/src/tools/alignmentMultiple.tsx`), not a bundled aligner: nothing to package.
   On simulated families it recovers 92 % of the true residue pairs against FAMSA's 94 %
   (measured locally, not a dependency). Still to do: check against a published alignment
   of AAV serotype capsid genes once their records can be fetched; today the AAV check uses
   the AAV2 and AAV9 VP1 fixtures. NCBI is reachable from a cloud session again since
   2026-10-21, so that check is no longer blocked on the network.
5. Printing in the Linux (Qt WebEngine) window; history graph.
6. S6.3 File → Open from NCBI… (`src/vettore/ncbi.py`, `frontend/src/files/NcbiDialog.tsx`) is
   built: the only network call, NCBI E-utilities `efetch` with the accession alone; preference
   "Allow Open from NCBI", on by default. Check by hand on Windows behind the lab's network
   (proxy, certificate store) once: the tests replace NCBI with a stand-in.
7. Run the opt-in Qt window tests (`VETTORE_QT_TESTS=1`, xvfb) in CI; trim the Linux bundle.

## Decisions (see spec "Architecture")

- UI in English. GenBank is the default and recommended save format; `.dna` is written on
  Save As/Export only (sgffp), and Save never overwrites a file it cannot write back losslessly.
- Enzymes: nonredundant commercial REBASE set generated by `src/vettore/enzymes.py`,
  cross-checked OVE vs Biopython in `frontend/src/__tests__/enzymeDatabase.test.ts`.
- Tm presets: Standard (SantaLucia & Hicks 2004, default), NEB Q5, NEB Taq — always shown
  with the method.
- Cloning products are built by Vettore (so features and numbering are controlled) and
  cross-checked against pydna's own assembly.

## Open questions (also in the spec)

Which cloning methods are used most; whether Vettore-written `.dna` files open in colleagues' tools.

## Gotchas

- pywebview exposes public `js_api` attributes recursively: keep native objects private
  (`_window`), otherwise the Windows UI thread hangs.
- Blueprint 3 typings lack `children` under React 18: cast container components.
- Vite 8's CSS minifier rejects Blueprint 3 CSS: `cssMinify: false`.
- pydna reads distribution metadata at import: PyInstaller needs `copy_metadata` (see
  `packaging/vettore.spec`), caught only by the packaging smoke test.
- pydna reports a fragment's 3' end on the opposite strand: compare overhangs with the
  reverse complement (`golden_gate.py`).
- Parallel background agents hit an account session limit during the first build; the work was
  finished sequentially instead.
- Workflow worktrees start from the repository's default branch, not the current branch: the
  agent setup must check out the working branch explicitly.
- Data files read through `importlib.resources` or by libraries (Biopython's substitution
  matrices, `vettore/data`) must be listed in `packaging/vettore.spec`; only the smoke test on
  the packaged binary catches a missing one.
- Two workstreams styling the same element collide silently (the welcome button became blue
  on blue): `design-screens.spec.ts` now asserts contrast.
- pywebview runs `closing` handlers on the UI thread: calling `evaluate_js` there deadlocks.
  Answer from a thread and close with `window.destroy()` (see `src/vettore/desktop/close_guard.py`).
- Qt WebEngine silently drops `window.print()` unless `printRequested` is connected.
- The page polls `/api/startup-files` every 500 ms (single-window hand-over): e2e mocks of
  `**/api/**` also catch that poll.
- Catalogue provenance: the human 7SK entry comes from a patent sequence (no deposited vector
  annotates it), and the truncated CAG entry's record gives its span only in a note; the build
  script depends on both records staying available.
