# Changelog

The download links in the README always point to the latest release.

## 0.4.0 — the primers you have, the clone you got, and 60 elements it knows

**The lab's primer library**
- Primers → Primer Library… keeps the primers your lab already has: name, sequence, notes, where they are kept ("box 3 A4") and the date added. Search by name or sequence, add a primer, or import a spreadsheet — paste the columns copied from Excel, or open a .csv/.tsv; rows that are not DNA are listed and left out. Export the library as .csv.
- The library is one .csv file. Keep it in a shared folder (OneDrive, Dropbox, a lab drive) and your colleagues share it: Vettore reads it from there and writes back only what you changed: the header, your own columns and rows it cannot read stay as they are, and primers a colleague added while you had it open are kept. An Excel workbook or a file that is not a primer list is refused, never overwritten.
- Primers → Show Library Primers draws the library primers that bind the open document on its map, on either strand, tails and up to two mismatches allowed. These are a view, not part of the file: they are never written to a saved document.
- A base that does not match is called a mismatch only when matching bases flank it — three on its 5′ side, or on the 5′ side of the run of changed bases it belongs to; otherwise the 5′ tail starts there. A tail of unrelated bases matches the template here and there by chance, and taking those chance matches for annealing reported a mismatch on four plain tailed primers out of ten; with this rule it is three in a hundred (one metric throughout: the share of plain tailed primers reported with at least one mismatch, 20,000 draws for each tail length of 5, 8 and 12 nt). The rule looks at a run of changed bases, not at each base on its own, so the two bases a site-directed mutagenesis primer changes next to each other are reported as two mismatches and the primer is drawn over its whole length.
- What that gives up: two mismatches less than three matching bases apart, and a base that does not match among a primer's first three, are reported as tail instead of mismatches — in both cases there is not enough primer on the 5′ side to tell one from the other.
- A run of more than two changed bases at once (a codon swapped for another) is counted in the tail too, but the binding is flagged in amber and says the changes are inside the primer rather than a tail: it anneals on both sides of them. A primer designed to insert or delete bases is shown as annealing on one side of the change only, because the alignment never opens a gap.
- Of two overlapping places one primer fits inside a repeat, the one shown is the one that anneals more strongly — the most bases that pair, rather than the fewest that do not. A 22-base stretch with one mismatch is no longer passed over for 15 bases that happen to be exact.
- Nothing is hidden behind the word "tail": wherever a primer does not match the template fully, the Primer Library dialog draws the primer against the template base by base — mismatches in amber, the tail greyed, a dot under each tail base that pairs anyway, the primer's 3′ base named by its position — and counts in words what does not match inside the annealing part, in the tail, and past the end of a linear sequence. The map's primer note carries that count too.
- Design PCR Primers says when a library primer pair already amplifies the region ("You may already have KanR_F and KanR_R: product 1,086 bp"), and a designed pair can be Saved to Library (a sequence already there is refused with the name it has).

**Several Sanger reads, one verdict**
- In Tools → Align to Reference DNA Sequence…, two or more reads of a clone give one consensus over the expected plasmid: the reads vote with their summed quality, an insertion or deletion is voted as one event, N and mixed calls are no call, and every position where the reads disagree is listed with each read's call and quality. The same trace chosen twice is counted once.
- A coverage strip and one sentence say which stretches are read on both strands, on one strand only, or not at all, in plasmid numbering.
- The verdict is given on the consensus: a difference is confirmed when two reads show it at Q20 or better, or one read at Q30 or better, and no good read shows something else; otherwise it says to check the trace.
- Save Consensus opens the consensus as a new document, with the plasmid's features, every difference annotated (those to check say so), the clearly called stretches annotated "Sanger verified (n reads)" and the bases no read called clearly marked.

**Detect Common Features: 60 elements, the new ones cross-checked**
- Detect Common Features knows 60 elements instead of 36. New: the promoters a construct is first checked with in a cell line (SV40 early, human β-actin, EFS, HSV TK, RSV LTR, and the compact CBh), the doxycycline-inducible TRE promoter (the "tight" version), the recombinases Cre, FLPe and FLPo, the recombination sites loxN and F3, the EMCV IRES, the P2A and T2A self-cleaving peptides, WPRE3, the human growth hormone and rabbit β-globin polyA signals, the selection markers PuroR, BlastR, HygR and ZeoR, and the Myc and V5 tags.
- Every new entry is a real subsequence of a public record at the coordinates that record annotates, and each was found again in an independent record — another laboratory or another applicant — at 98 % identity or better. The table Detect Common Features shows gives the record the entry was taken from, with its coordinates; the cross-check record is in that row's tooltip and in the notes of the feature the entry adds to your map.
- An element a record annotates on its minus strand is stored the way a vector reads it, and its provenance says so: `LT727488.1:complement(3997..4178)` for the RSV LTR promoter.
- The label check knows the new names: "pac", "hph", "bsd", "Sh ble" and "ACTB promoter" all name their element, and a human β-actin promoter labelled "mActb" is flagged like any other wrong species.
- The label check no longer questions a correct label on a hybrid promoter. A CAG or CBh promoter its author labelled "chicken β-actin promoter" or "rabbit β-globin intron" named the pieces the hybrid is made of; the check used to read those as the human β-actin promoter and the rabbit β-globin polyA signal and ask the user to check a label that was right. It now reads the species in a label beyond human and mouse ("chicken", "rabbit", "rat") and takes a label that says what kind of element it is at its word, so an "…intron" is not read as a polyA signal. A WPRE3 labelled "WPRE" is likewise left alone: it is two pieces of the WPRE — its first 158 bases and its bases 302–382 — rather than a contiguous stretch, so the loose name is not a wrong one.
- Two of the new entries now cite a vector rather than a bare patent sequence as their second record: the Myc tag against MF966512.1, which carries it twice, and the EMCV IRES against OQ427855.1, which carries it on its minus strand.
- The P2A entry is the codon version detection finds in the most public records: 6 of the 15 records that annotate a P2A, where those 15 hold 13 distinct sequences between them. The T2A entry is found in 8 of the 16 that annotate a T2A. Both censuses are listed by accession in `tests/data/README.md`. The user guide says what to do when a construct's 2A is written another way, and that for an element of 50 bases or fewer — the Myc and V5 tags, the lox and FRT sites — lowering the identity threshold cannot help, because those are matched exactly.
- A 15 kb plasmid built out of the new entries is annotated in about 0.2 s on the machine it was measured on, and in about 0.6 s when every element the engine aligns is missing a base — the case a real vector gives, three times the work, and every element is still reported. The 24 new entries add about 3 % to the alignment work of the heaviest sequence measured before them.

**Detect Common Features: what is really there, and what changed**
- Fixed: with the minimum identity at 98 %, Detect Common Features could still list an element at 95 % (an SV40 polyA in pTAL7B and in pT-PGK-mCherry). The bases that differed were the cloning sites around the element, which were annotated as part of it. Only the part of the element that is really there is annotated now, the identity shown is over exactly those bases, and no row is below the threshold.
- A coding sequence is annotated in whole codons of its own frame, from the vector's own start and stop codons when they sit in frame next to the match: a NeoR whose ATG is followed by an inserted NcoI codon runs ATG GGG ATT… to its stop, as the record annotates it, and an mCherry that stops with TAG keeps its stop.
- A coding sequence whose insertions or deletions break the reading frame is marked "Frameshift" and not ticked, instead of passing as a 99 % match. Indels that leave the reading frame right again (one base rotated a few places, as in the pac gene of the pIRESpuro vectors, or indels that add up to whole codons) only change the residues between them: the amber warning says how many ("5 residues changed"), and any changed residue makes the row amber and unticked, down to one. A stop codon inside a coding sequence, from a substitution or from indels, is marked "Premature stop" with the residue where the protein ends, and not ticked.
- When a match covers only part of the catalogue entry, the Size column and the feature's notes say which part ("708 bp · bases 4–711 of 711"), and how many bases the copy here has more or fewer than that part ("3 bp inserted").
- An identity just below 100 % (one mismatch in SaCas9 is 99.97 %) is shown as 99.9 %, not 100.0 %.

**Detect Common Features: quick enough to run on every file**
- Detect Common Features is quicker. The places where one copy of an element might start, when they are close enough together to be that same copy, are now aligned once over one window instead of once each, and the engine then asks the alignment which of those starts it actually answered instead of assuming it answered all of them.
- What that costs on real plasmids, measured on the machine it was measured on: of the records that come with Vettore, the dearest — an 8.6 kb circular entry clone — is annotated in 0.7 s, and every other one well under 0.1 s. The plasmid of an AAV nuclease vector takes 0.06 s when its elements are written exactly as the catalogue has them, and 0.5 s when every one of them has lost bases.
- Where it is still slow. A dense all-in-one plasmid — an sgRNA promoter, two whole cassettes with a nuclease in one of them, and a backbone, 10.4 kb of catalogue elements — is an ordinary layout, and when every one of its elements has lost bases it takes 1.4 to 2.7 s. The dearest point of all is the one where the bases it lost fall exactly where the search looks for somewhere to start: four deleted sites per element put it at 2.5 to 2.7 s, over the two seconds this work set out to meet, on every run. What is artificial there is that *every* element has diverged at evenly spaced sites, not the layout. A stress plasmid holding 14 kb of elements, several of them close relatives of one another (both Cas9s, two red fluorescent proteins, both ITRs, an element that contains another), takes 1.3 s as written and 3 to 4 s diverged; that one is a stress case and not a layout. Every element is still found at every point, and annotated the same as before.

**Aligning several sequences to each other**
- Tools → Align Multiple Sequences… has a second mode, **All to each other**: a progressive alignment (guide tree from shared words, most similar sequences first) of up to 50 sequences, with no reference privileged. Strand and origin follow the first circular sequence; each sequence is turned by its closest relative, and a fragment across a plasmid's origin lines up in one piece. One that shares nothing with the others is left out with a note.
- The result shows a consensus row on top of the stacked sequences, a conservation bar with the most variable stretches listed under it, each sequence's identity to the consensus, and the differences between any two sequences you pick, in the first one's numbering, ready to copy into a spreadsheet. Unrelated stretches (two inserts in one backbone) are named as not compared rather than listed as mutations, and N is never counted as a difference. The two are realigned to each other where needed, so gaps the other sequences required never show up as an insertion and a deletion between them.
- The alignment runs in the background with a progress bar and can be stopped; 10 plasmids of 15 kb take a few seconds.

**Choosing a diagnostic digest**
- Tools → Find Diagnostic Digest… finds the single or double digest that tells the expected clone apart from the wrong ones on one gel, and lists the best ten with one sentence each ("Expected clone: 4.2 kb + 1.1 kb; parent vector: 4.4 kb"). Choosing one draws its gel next to your ladder; Send to Gel Simulation opens it with one lane per outcome, and Copy as Protocol copies enzymes, gel and expected sizes.
- A product of restriction cloning remembers its wrong clones (insert in the other orientation, vector closed without insert, parent vector, and the simulation's other products), and the digest planner starts from them.
- Enzymes that Dam or Dcm methylation blocks on the plasmids are left out and named, unless the DNA comes from a dam−/dcm− strain.
- File → Preferences → My enzymes keeps the enzymes in your freezer, each with the buffer you digest it in (empty until you fill it in; a list, or two columns enzyme and buffer, can be pasted from a spreadsheet); the digest planner tries them first.
- Find Diagnostic Digest shows each enzyme's buffer next to it, ranks double digests in one buffer before those that need two, and says what to do when a pair needs two different buffers; the copied protocol carries the buffers too.

**Where a construct came from**
- A saved file carries the document's History: the steps, their parameters and a copy of everything each step was run on. GenBank files keep it in a comment that other programs ignore (and that survives a round trip through them); `.dna` files keep it in their notes. Reopening the file months later shows the History and reopens those copies.
- The new **Lineage** tab (Ctrl+7) draws the document and, under it, the documents it was made from, each with its size and the step it came out of, up to 20 steps back. **Open the snapshot** opens an input as it was when the step ran, and each line names the file that input came from. **Copy the lineage** copies the tree for a notebook.
- **File → Preferences → History in saved files** leaves the History out of saved files for anyone who would rather share plain ones — worth doing before a construct leaves the lab, because the comment also carries each input's sequence, as the guide now says. What it does not carry is where your files are: an input is recorded by the name of its file, never by its path. A History too large for a file keeps the nearest copies and leaves the furthest out, saying so where a copy would be.
- A comment Vettore does not understand is no longer lost when you save: the note the file came with, and the `##Assembly-Data##` tables of a record from NCBI, are written back as they were.

**Opening a record from NCBI**
- File → Open from NCBI… opens a public GenBank record by its accession number (for example MT612431.1) as a new, unsaved document; the welcome screen has the same link. It is the only thing in Vettore that uses the internet, only when you press Open, and what it sends is the accession and the name of the program (as NCBI's usage policy asks); nothing about you is sent, and no account is needed.
- Offline, the dialog says so plainly and stays open; nothing else in Vettore changes. A mistyped, unknown or protein accession, a genome too large to open (over 2 Mb, refused before downloading) and a network that blocks secure connections each get one sentence saying what to do. An accession typed without its version opens under the version NCBI sends.
- File → Preferences → Allow Open from NCBI (on by default) hides the menu item when unticked.

**Preferences survive closing Vettore**
- Fixed: the Vettore window forgot every preference when it was closed — the enzyme set, My enzymes and their buffers, the gel ladder, the identity threshold, hidden amino acids. The window keeps them with the address it opens, and that address changed at every start. Vettore now opens the same address at every start, worked out from the user's Vettore folder (and kept clear of local services that are often always on, such as Zotero's connector). Only if another program holds it does a start use another one (preference changes made in that window are not kept), and the next start goes back to the usual one with the preferences.

**Hidden amino acids stay hidden**
- Hiding the amino acids in the Sequence view (**View → Translations**, or only **CDS Feature Translations** in its submenu) now holds in every open document, in the files you open next and after Vettore is closed and opened again, until they are turned back on (the fix above is what makes the last of those hold). It used to apply to one document only, so every newly opened file showed them again. Only the display changes: features, the sequence and saved files are untouched. **Restore defaults** in Preferences shows them again.

**A lighter, clearer frame**
- The frame is lighter: toolbar tools that are on are white keys with a thin blue outline instead of solid squares, document tabs lose their folder borders, and the view tabs (Map, Sequence, Enzymes…) are one segmented control whose white marker slides to the open view. Nothing moved: menus, tabs, panes and shortcuts are where they were.
- The welcome screen shows each sample construct as a card with a small map of its features, its length and its GenBank accession; Open, New and Paste have icons.
- A document that has just opened — a cloning product, a pasted sequence — slides into the tab strip and its outline glows once, and creating a product says so in a notice. Copy buttons turn green with a check when the copy worked.
- Ctrl+/ (or "Search commands" in the view bar) finds any menu command by name: typing "gel" lists Simulate Agarose Gel… first, with the menu it lives in.
- In Simulate Agarose Gel the bands slide to their new size when you change a lane's enzymes, so you see which fragment split.
- File → Preferences → Appearance can make the menus, tabs and status bar dark, or follow the system; the map, sequence and dialogs stay light.
- Movement is short (under a quarter of a second), never touches the map, sequence or tables, and is switched off when the system asks for reduced motion.

**What this release does not do**
- Not all 60 entries carry a second, independent record. 31 do: the 7 added in 0.3.1 and the 24 added here. The other 29 cite the one public record each was taken from, and are being brought up to the same standard as second records are found. They are, in full: AAV2 ITR and AAV2 ITR (truncated), the CMV enhancer and CMV promoter, the truncated CAG promoter, the EF-1α (human), hSyn, GFAP (gfaABC1D), CaMKIIα (mouse) and **U6 (human)** promoters, EGFP, mCherry, tdTomato, SpCas9, SaCas9, AmpR with its promoter, KanR, NeoR/KanR, pUC ori and f1 ori, WPRE, bGH polyA, SV40 polyA, loxP, lox2272, FRT, 3×FLAG and 3×HA. The human U6 promoter is on that list and is the one an sgRNA cassette turns on, so it is worth knowing that its entry rests on one record (`PZ629150.1:3986..4226`). The record behind any row is in the table; where there is a second one, it is in the row's tooltip and in the notes of the feature added.
- Detect Common Features knows 60 elements, not every element. The ones left out are left out for want of evidence and not for want of work: the catalogue's rule is that every entry sits at the coordinates a public record annotates and is found again in a second, independent record, and the evidence is not there. No public vector record annotates the MeCP2 promoter at all, nor the mouse U6, H1, 7SK, UbC, Eef1a1 and Gfap promoters or the human CAMK2A one. mDlx, Dre and its rox and lox511 sites, the E2A and F2A peptides and iCre have one record, or one family of patent filings, behind them — and one filing labelled "lox511" carries loxP's spacer, so those annotations cannot be trusted either. The 6×His tag is 18–21 bp of CAC/CAT repeats, too short to search for without false hits. All of those are annotated by hand; `HANDOFF.md` names them and says what is missing for each.
- The quality of the second records is uneven, and in two ways worth knowing. Some pairs are two patent filings agreeing with each other rather than two curated feature tables (EFS, CBh and the hGH polyA signal, and 7SK from 0.3.1). And for six of the 24 new entries the second record carries only part of the entry — EFS 233 of 252 bases, FLPe and FLPo 1,272 of 1,299, HygR 998 of 1,020, the SV40 early promoter 344 of 348, the HSV TK promoter 169 of 170 — so "found again at 98 % or better" holds over the bases the two share. The EFS entry's own note says its first 5 bases are a cloning site that neither cross-check carries.
- An element the construct has changed can be missing from the list rather than flagged. At 50 bases or shorter the search is exact, so a loxP site with one base mutated is not reported at all, at any threshold — an absent row can mean a mutated site, not only an absent element. The same silence falls on any element diverged past the point where the search can no longer find an exact 18-base stretch to start from: a 54 bp T2A is gone after three small deletions, the 105 bp AmpR promoter after six.
- An element must be at least 90 % present to be listed at all (70 % for a repeat): one that the construct holds only two thirds of is not offered as a partial match, it is simply not there.
- The check for a wrong label only fires on a near-exact match: 98 % identity or better, over at least half of the existing feature. A mislabelled element that has diverged a little is not questioned.
- **All to each other** takes up to 50 sequences, each at most 15,000 bp and 150,000 bp in all, so a 20 kb packaging plasmid cannot go into one. Each to the reference takes 10 sequences of up to 15,000 bp.
- A library primer is matched without ever opening a gap, so a primer designed to insert or delete bases is drawn as annealing on one side of the change only, with the rest of itself counted as tail.
- The 2A peptides are written in many codon versions — 13 distinct sequences among the 15 public records that annotate a P2A — so the catalogue carries the one version detection finds in the most of them (P2A in 6 of 15, T2A in 8 of 16) and a construct whose 2A is written another way is not recognised. Lowering the identity threshold does not help there, and at 50 bases or shorter (the Myc and V5 tags, the lox and FRT sites) the search asks for an exact match and ignores the threshold altogether.
- The amber warning on a coding sequence counts the residues that insertions or deletions changed. A residue changed by a plain substitution keeps the row green and ticked, because the aligner reads it as one mismatch rather than as a pair of indels; what shows it is the identity, which is then under 100 %.
- In **All to each other**, differences packed into the last bases of a fragment, where no matching sequence beyond them holds the alignment, can be read either as substitutions or as an insertion and a deletion: they are listed marked *uncertain*, to check against the trace. The differences of a pair are listed where the two share a homologous stretch (about 30 identical bases); where they share none, the pair is named rather than listed — "too short" when one of the two is under 40 bp, "do not overlap" otherwise.
- Nothing in Vettore reaches the network except **File → Open from NCBI…**, and only when you press Open. NCBI sees that request, as any web server sees a request.

## 0.3.1 — more promoters, with their species

- Detect Common Features knows the PGK (human and mouse), UbC, H1, 7SK and SFFV promoters and the full-length CAG promoter (CMV enhancer, chicken β-actin promoter and chimeric intron), each taken from a public GenBank record and cross-checked against a second, independent one.
- Promoters carry their species in the name — "U6 promoter (human)", "CaMKIIα promoter (mouse)", "PGK promoter (human)" and "(mouse)" — and the label check uses the same sequences, so a mouse PGK labelled as human, or a CMV labelled as PGK, is flagged.
- A CMV enhancer inside a detected full-length CAG is reported as part of the CAG, not as a separate element.

## 0.3.0 — files from vendors, MultiSite Gateway, a real desktop app

**Files from vendors and labs**
- Feature colours written in a note (`color: #63b349`, or a colour name) colour the map, so vendor files look as their authors drew them; saving writes each colour once.
- Feature types spelled the vendors' way (Promoter, PolyA_signal, Rep_origin, ITR, Transcription_t, Miscellaneous, any letter case) and the `regulatory` features of current NCBI records open as standard types, so they are coloured and grouped like any other file; the original type is kept and `regulatory` features are saved back in their own form.
- Detect Common Features flags labels that may be wrong: when most of a feature is a nearly exact match for a different element than its name says — a CMV promoter labelled "PGK promoter", found in a real vendor file — the row is marked in amber and a notice counts the labels to check.
- Detect Common Features counts an element inside a larger feature named after it as already annotated (a "CMV promoter" block over the CMV enhancer and promoter is not offered again).

**Gateway**
- MultiSite Gateway: an LR reaction with up to four entry clones chained through att1–att5, filled in from the open files when they fit together; the att sites of each file are shown under its picker. Checked against published MultiSite vectors and a published three-fragment clone.
- BP shows and checks which att pair of the donor vector the reaction uses.
- When inputs cannot recombine, the message lists the att sites of each file and names the missing junction.
- phiC31 attB/attP sites (fly landing-site vectors) are recognised as not Gateway sites, and said so.
- Create All (N): every product of a simulation opens in its own tab, each with its History entry.

**Desktop**
- Closing the window with unsaved work asks in Vettore's own dialog — Save All, Don't Save or Cancel — listing the documents; a frozen window can still be closed.
- Double-clicking a sequence file while Vettore is open opens it in the window you already have, not in a second copy.
- File → Preferences can make double-clicking `.dna`, `.gb`, `.fasta`, `.ab1` and the other sequence files open them in Vettore, for your user account only and without administrator rights; untick to undo.
- On Linux, File → Print… explains how to print the exported map instead of silently doing nothing.

## 0.2.0 — Files from colleagues, more cloning, primer design and alignment

**Files from colleagues**
- Opens EMBL (`.embl`), `.xdna` and `.gck` files and plain sequence text (`.txt`, `.seq`), as
  well as `.dna`, GenBank, FASTA and `.ab1`.
- Files are recognised by what is inside them: a GenBank file saved as `.txt`, a FASTA file
  named `.seq` or a file without an extension opens correctly.
- A file with several sequences opens one tab per sequence, and a message says how many.
- GenBank files from other programs open even with very long names, no topology, Windows line
  endings, accented characters or features drawn across the origin; features that cannot be
  placed on the sequence are listed by name.
- Error messages name the file, say in plain words what is wrong and what to try; for plain
  sequences they point to the line and column of the first character that is not a DNA letter.
- Save As and Export write GenBank, FASTA or `.dna` files; the format follows the extension you
  type, and `.gb` is added when you type none.
- Save only writes over a file when nothing in it would be lost. Otherwise (a `.dna`, EMBL,
  `.xdna`, `.gck` or `.ab1` file, one sequence out of several, features that could not be
  shown) it explains this once and saves a GenBank copy next to the original, which is left
  untouched.
- Files dropped on the window open from where they are on disk, so Save writes back to them.
- File → New File from Clipboard (Ctrl+Shift+V) opens a copied sequence, FASTA or GenBank/EMBL
  record; Edit → Copy as FASTA copies the selection with its positions for emails and order
  forms.
- The Open and Save dialogs start in the folder you used last.
- Sequences written in RNA letters open as DNA (U read as T), with a note.
- Saved GenBank files carry the date of the save and the record's division, and a long name is
  shortened at a word boundary with the full name kept in the definition line.
- New cloning products, pasted sequences and new files are marked unsaved (•) until you save
  them; closing a tab with unsaved work asks once: Save, Don't save or Cancel.

**Cloning simulation**
- Insert Multiple Fragments: a cut vector and two or more inserts in one ligation; every
  product the ends allow is listed with its order and orientation.
- Ligate Fragments: join fragments end to end into a linear molecule, or close them into a
  circle.
- Ligation warnings before you order anything: a vector that can close without an insert,
  blunt ends, PCR products without 5′ phosphate, fragments that only fit in another order.
- TA and GC cloning, and TOPO cloning (TA, blunt and directional, with the CACC check and an
  Add CACC button).
- Gateway BP and LR reactions, listing the clone and the by-product, with a warning when the
  product still carries ccdB; validated against published entry, destination and expression
  clones.
- Every cloning dialog starts from the files you have open, prefills regions from the editor
  selection or a feature you pick by name, says which input is still missing, and names the
  product after the method ("pUC19 + GFP (Gibson)").
- Gateway dialogs pick the entry clone, destination, attB insert and donor by their att sites.
- PCR: a reverse primer copied from the top strand is answered with the reverse complement to
  order.
- History keeps a copy of every input of a cloning step: open it again as it was when the step
  ran, or copy the step's parameters and primers for your notebook.

**Primers and verification**
- Primers → Design PCR Primers: primer3 proposes the five best pairs around a region or feature,
  with Tm, GC, product size and hairpin/dimer ΔG warnings; add a pair to the plasmid or copy it
  for ordering.
- Tools → Align Multiple Sequences: up to 10 sequences against a reference, on either strand,
  with coverage, identity and every difference in the reference's numbering; sequences that
  share only a chance match are left out, with the reason.
- Sanger verification: a one-line verdict that counts a difference once however many reads
  show it, the read quality behind every difference, low-quality calls flagged, and a clear
  message when a read comes from another plasmid.
- Tools → AAV Packaging Check: the cargo between the ITRs and including them, against the
  single-stranded and self-complementary limits, with the sources of the numbers.

**Getting started and everyday comfort**
- Welcome screen with three sample constructs (pUC19 and two AAV transfer plasmids, public
  GenBank records), recent files, paste and drop; the samples are also under File → Open
  Sample Construct.
- Help menu: Keyboard Shortcuts, Getting Started, About Vettore — also reachable before any
  file is open.
- File → Preferences: default enzyme set, gel ladder and agarose percentage, minimum identity
  for feature detection.
- Ctrl+Shift+G opens the gel simulation; menus show their shortcuts as Ctrl+….
- Detect Common Features does not offer again an element already annotated under another name.
- The gel draws a lane whose enzyme does not cut as uncut, with a note, instead of failing.
- Every error is one plain sentence that says what to do next.
- A calmer, consistent look: one font, one accent colour, readable secondary text, visible
  keyboard focus; every dialog fits a 1366×768 screen with its buttons in view.
- New app icon.

**Fixes**
- Align to Reference DNA Sequence (Sanger) and Detect Common Features work in the packaged app:
  in the 0.1.0 download both stopped with an error because a data file was missing from the
  build. The build check now exercises both on Windows and Linux.

## 0.1.0

First public release.

**Sequences and maps**
- Opens `.dna`, GenBank (`.gb`, `.gbk`, `.ape`), FASTA and Sanger `.ab1` files, keeping features, feature colours, primers with their 5′ tails, and topology.
- Map, Sequence, Enzymes, Features, Primers and History views (Ctrl+1 … Ctrl+6); several files open as tabs, with an unsaved-changes marker and a confirmation on quit.
- Sequence and annotation editing with undo/redo, reverse complement, topology change, find (DNA or protein, with mismatches) and new files from pasted sequence or FASTA.
- Saves GenBank; exports FASTA, and maps as SVG or PNG for figures.

**Enzymes**
- REBASE commercial enzymes, one per specificity, with sets for unique 6+, unique, unique & dual, 6+, type IIS and Golden Gate cutters.
- Enzymes view with cut positions and ends per site, and a Methylation column that flags sites where Dam or Dcm methylation falls inside a recognition sequence REBASE records as blocked or impaired.

**Cloning simulation** — each with a live preview, warnings and the primers to order
- Restriction cloning: insert a fragment in either orientation or delete one; checks for directionality, vector self-ligation, blunt ends and multiple cutters. Products keep the vector's numbering and the features of both parents.
- Gibson, NEBuilder HiFi and In-Fusion assembly of one or more inserts into a vector opened by digestion or inverse PCR, with homology arms designed and each design checked by assembling it.
- Golden Gate assembly with junction-overhang checks (duplicates, palindromes, domestication).
- Annealed-oligo cloning for gRNAs, shRNAs, linkers and tags, with the oligo pair written from the cut vector's own overhangs.
- PCR with tailed primers (including amplicons across the origin), primer design to a target Tm, and site-directed mutagenesis with back-to-back primers.
- Every product opens as a new file with a History entry recording its parents, parameters and primers.

**Verification**
- Sanger reads aligned to the expected construct on either strand, quality-trimmed, stacked under it with their chromatograms, with a per-read list of every difference in plasmid coordinates.
- Simulated agarose gels with seven NEB, Thermo Fisher and Invitrogen ladders.
- Automatic annotation of AAV2 ITRs, common promoters, WPRE, polyA signals, markers, origins, fluorescent proteins, lox/FRT sites, Cas9 and epitope tags, each traceable to a public GenBank record.

**Primers**
- Tm on any selection, always shown with its model and conditions: Standard (SantaLucia & Hicks 2004), and presets matching NEB's calculator for Q5 and Taq.
