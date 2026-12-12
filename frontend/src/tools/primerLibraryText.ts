// Pure helpers for the lab primer library (Primers → Primer Library…). The engine
// (src/vettore/primer_library.py) owns the binding rule, the shared .csv and the products;
// this module holds the view-side types, text and the small client-side checks the dialog needs
// so it can show what an import will keep before anything is sent.

export interface LibraryPrimer {
  name: string;
  sequence: string;
  notes: string;
  location: string;
  added: string;
  length: number;
  /** Tm (°C) of a plain-DNA primer; null for one with ambiguity codes. */
  tm: number | null;
  /** The sequence has IUPAC codes (a degenerate primer). */
  degenerate?: boolean;
  /** Long enough to be looked for on sequences (at least 15 nt). */
  searched?: boolean;
  /** Added in this window (typed or imported), not read from the file. */
  fresh?: boolean;
  /** Its row in the file may hold other rows: shown, but not changed or removed here. */
  held?: boolean;
}

export interface RejectedRow {
  name: string;
  sequence: string;
  reason: string;
}

export interface Binding {
  start: number;
  end: number;
  strand: number;
  footprint: number;
  tail: number;
  mismatches: number;
  /** More than 1: a repeat where the primer's 3′ end fits that many overlapping positions. */
  positions?: number;
  /** The template bases the whole primer lies over, 5′→3′ along the primer ("-" past the end of
   * a linear sequence): the same sense as the primer, so the two read base against base. */
  template?: string;
  /** One mark per primer base, from the engine: "|" pairs inside the annealing footprint, "x" a
   * mismatch inside it, ":" a tail base that pairs by chance, "." a tail base that does not, and
   * "~" a tail base past the end of a linear sequence, with nothing to pair with. */
  marks?: string;
  /** The annealing part stopped at a run of bases that do not match although the primer pairs on
   * both sides of it — more changes at once than the rule takes in (a swapped codon). Those
   * bases are counted in the tail, so without this the primer would read as a clean site. */
  over_budget?: boolean;
}

/** One column of the alignment the dialog draws under a binding. */
export interface AlignColumn {
  primer: string;
  template: string;
  /** "|", "x", ":" or "." — see `Binding.marks`. */
  mark: string;
}

/** The primer lined up against the template base by base, 5′→3′ along the primer, exactly as
 * the engine marked it (the binding rule lives there, not here). Empty when a binding came
 * without an alignment, so the dialog simply leaves it out. */
export function alignmentColumns(sequence: string, b: Binding): AlignColumn[] {
  const primer = sequence.toUpperCase();
  const template = b.template ?? "";
  const marks = b.marks ?? "";
  if (template.length !== primer.length || marks.length !== primer.length) return [];
  return [...primer].map((base, i) => ({ primer: base, template: template[i], mark: marks[i] }));
}

/** The line under the alignment: every base that does not match, counted, so a 5′ end the user
 * meant to match is never hidden behind the word "tail". Empty when the engine sent no
 * alignment to count — then the dialog says nothing rather than something untrue. */
export function alignmentNote(b: Binding): string {
  const marks = b.marks ?? "";
  if (marks.length !== b.footprint + b.tail) return "";
  const off = [...marks].filter((m) => m === ".").length;
  const past = [...marks].filter((m) => m === "~").length;
  const parts: string[] = [];
  if (b.mismatches) {
    parts.push(`${b.mismatches} base${b.mismatches > 1 ? "s" : ""} inside the annealing part `
      + `${b.mismatches > 1 ? "do" : "does"} not match the template`);
  }
  if (off) {
    const tail = `${b.tail} nt 5′ tail`;
    parts.push(off === b.tail
      ? (b.tail === 1 ? "the 1 nt 5′ tail does not match the template"
                      : `none of the ${tail} matches the template`)
      : `${off} of the ${tail} ${off > 1 ? "do" : "does"} not match the template`);
  }
  if (past) {
    parts.push(`${past} nt of the tail ${past > 1 ? "run" : "runs"} off the end of the sequence,`
      + " with nothing to pair with");
  }
  if (parts.length === 0) return "Every base of the primer matches the template.";
  const why = b.over_budget
    ? " The primer pairs on both sides of what does not match, so those are changes inside it,"
      + " not a tail: more changes at once than Vettore takes into one annealing part, which is"
      + " why the part drawn stops short of them."
    : off && b.tail
      ? " A tail is meant not to match (a restriction site, an assembly overlap) — check it is"
        + " the tail you intended, and not a 5′ end that was supposed to anneal."
      : "";
  return `${parts.join("; ")}.${why}`;
}

/** A library primer together with where it binds the open document. */
export interface BoundPrimer extends LibraryPrimer {
  /** Where it binds; empty when it binds too many places to draw (see `sites`). */
  bindings: Binding[];
  /** How many places it binds (every 3′ position inside a repeat counts). */
  sites: number;
  /** Some of those places are a repeat (overlapping positions). */
  repeat?: boolean;
}

/** Today as YYYY-MM-DD in the user's own time zone, for "date added". */
export function today(now = new Date()): string {
  const pad = (n: number) => String(n).padStart(2, "0");
  return `${now.getFullYear()}-${pad(now.getMonth() + 1)}-${pad(now.getDate())}`;
}

/** One sentence for the rows of a file or a paste that were left out, with why. */
export function rejectedText(rejected: RejectedRow[], where: "file" | "paste"): string {
  const shown = rejected.slice(0, 3).map((r) => `“${r.name || r.sequence || "a row"}”: ${r.reason}`);
  const more = rejected.length > 3 ? ` (and ${rejected.length - 3} more)` : "";
  const n = rejected.length;
  const rows = `${n} row${n === 1 ? "" : "s"}`;
  return where === "file"
    ? `${rows} of the library file could not be read and stay in the file as they are, so a colleague can correct them. ${shown.join(" ")}${more}`
    : `${rows} left out: ${shown.join(" ")}${more}`;
}

export interface LibraryFile {
  path: string;
  exists: boolean;
  mtime: number | null;
  /** The file's separator (";" when Excel is set to Italian), kept for Export. */
  delimiter: string;
  primers: LibraryPrimer[];
  rejected: RejectedRow[];
  /** Rows that run over several lines and may hold other rows: read, never changed by a save. */
  held?: HeldRow[];
}

export interface HeldRow {
  name: string;
  sequence: string;
  line: number;
}

/** One sentence for rows Vettore reads but will not change, because a cell of theirs runs over
 * several lines and may have taken in other rows (a quote typed by hand). */
export function heldText(held: HeldRow[]): string {
  const shown = held.slice(0, 3).map((h) => `“${h.name || "a row"}” (line ${h.line})`).join(", ");
  const more = held.length > 3 ? ` and ${held.length - 3} more` : "";
  const n = held.length;
  return `${n} row${n === 1 ? "" : "s"} of the file run${n === 1 ? "s" : ""} over several lines: ${shown}${more}. `
    + "That is a note with line breaks, or a quote typed by hand that takes in the rows after it, and "
    + `Vettore cannot tell which; it shows ${n === 1 ? "it" : "them"} but does not change or remove `
    + `${n === 1 ? "it" : "them"}, so nothing is lost. Change ${n === 1 ? "it" : "them"} in Excel.`;
}

/** Note key the engine marks map-only overlay primers with (src/vettore/fileio.py). */
export const OVERLAY_NOTE = "vettore_overlay";

const DNA = /^[ACGTRYSWKMBDHVN]+$/;

/** A primer sequence cleaned for comparison, as the engine does (primer_library.clean_sequence):
 * upper case, U→T, no spaces or dashes, a 5′-…-3′ frame dropped. "" when not DNA. */
export function cleanSequence(raw: string): string {
  let seq = (raw || "").toUpperCase().replace(/U/g, "T").replace(/\s+/g, "")
    .replace(/[\u2019\u2032]/g, "'").replace(/-/g, "");
  if (seq.startsWith("5'") && seq.endsWith("3'")) seq = seq.slice(2, -2);
  return DNA.test(seq) ? seq : "";
}

/** The file's base name, for showing which file the library lives in. */
export function baseName(path: string): string {
  return path.split(/[\\/]/).pop() || path;
}

/** Library primers whose name, sequence, notes or location contain the query (case-insensitive).
 * An empty query keeps every primer. */
export function filterPrimers<T extends LibraryPrimer>(primers: T[], query: string): T[] {
  const q = query.trim().toLowerCase();
  if (!q) return primers;
  const seq = cleanSequence(q);
  return primers.filter((p) =>
    p.name.toLowerCase().includes(q) ||
    p.notes.toLowerCase().includes(q) ||
    p.location.toLowerCase().includes(q) ||
    (!!seq && p.sequence.includes(seq)));
}

/** Whether a sequence is already in the library (same oligo, 5'→3'); returns its primer. */
export function sequenceAlreadyIn(primers: LibraryPrimer[], sequence: string): LibraryPrimer | null {
  const seq = cleanSequence(sequence);
  return seq ? primers.find((p) => p.sequence === seq) ?? null : null;
}

/** Range text, 1-based inclusive like the editor, with a wrap note across the origin. */
export function range(start: number, end: number): string {
  const a = start + 1;
  const b = end + 1;
  return a <= b ? `${a.toLocaleString("en-US")}–${b.toLocaleString("en-US")}`
                : `${a.toLocaleString("en-US")}→${b.toLocaleString("en-US")} (across the origin)`;
}

/** One line describing a binding for the dialog: strand, position and any mismatches/tail. */
export function bindingText(b: Binding): string {
  const dir = b.strand === 1 ? "→ forward" : "← reverse";
  const extras: string[] = [];
  if (b.mismatches) extras.push(`${b.mismatches} mismatch${b.mismatches > 1 ? "es" : ""}`);
  if (b.tail) extras.push(`${b.tail} nt 5′ tail`);
  if ((b.positions ?? 1) > 1) extras.push(`in a repeat: primes at ${b.positions} overlapping positions`);
  const note = extras.length ? ` (${extras.join(", ")})` : " (exact)";
  return `${dir}, ${range(b.start, b.end)}${note}`;
}

/** The .csv rows copied from the Copy for Ordering format: name⇥sequence per line. */
export function orderingText(primers: { name: string; sequence: string }[]): string {
  return primers.map((p) => `${p.name}\t${p.sequence}`).join("\n");
}

const CSV_COLUMNS = ["name", "sequence", "notes", "location", "added"] as const;

function csvCell(value: string, delimiter: string): string {
  return value.includes(delimiter) || /["\r\n]/.test(value) ? `"${value.replace(/"/g, '""')}"` : value;
}

/** The library as .csv text (header + one row per primer), for Export as .csv, separated by
 * `delimiter` (the library file's own). */
export function toCsv(primers: LibraryPrimer[], delimiter = ","): string {
  const rows = primers.map((p) => CSV_COLUMNS.map((c) => csvCell(String(p[c] ?? ""), delimiter)).join(delimiter));
  return [CSV_COLUMNS.join(delimiter), ...rows].join("\r\n") + "\r\n";
}

/** Add imported primers to the library, skipping any whose sequence is already there. Returns
 * the merged list and how many were added versus skipped as duplicates. */
export function mergeImport(existing: LibraryPrimer[], incoming: LibraryPrimer[]): {
  merged: LibraryPrimer[];
  added: number;
  duplicates: number;
} {
  const have = new Set(existing.map((p) => p.sequence));
  const merged = [...existing];
  let added = 0;
  let duplicates = 0;
  for (const p of incoming) {
    if (have.has(p.sequence)) {
      duplicates += 1;
      continue;
    }
    have.add(p.sequence);
    merged.push(p);
    added += 1;
  }
  return { merged, added, duplicates };
}

const EDITABLE = ["name", "notes", "location", "added"] as const;

type Fields = Partial<Record<(typeof EDITABLE)[number], string>>;
const fieldsOf = (p: LibraryPrimer): Fields => Object.fromEntries(EDITABLE.map((k) => [k, p[k]]));

/** What the dialog changed since it read the file, as the engine's save takes it: primers
 * added, the changed fields of primers it had, and the primers removed. Each change carries the
 * primer as loaded (`was`), so the engine finds that very row (not another tube of the same
 * oligo) in the file as it is then; a colleague's own edits and deletions stay. A primer
 * removed and added again is an edit marked `readd`, so it comes back even if deleted meanwhile. */
export function saveChanges(loaded: LibraryPrimer[], current: LibraryPrimer[],
                            rejected: RejectedRow[] = []): {
  added: LibraryPrimer[];
  edited: ({ sequence: string; was: Fields; readd?: boolean; twins: number } & Fields)[];
  removed: { sequence: string; was: Fields; twins: number }[];
} {
  // Rows of the file with the same oligo (a second tube): with one, the engine changes a row
  // only when its fields are exactly those loaded.
  const twins = (seq: string) => 1 + rejected.filter((r) => cleanSequence(r.sequence) === seq).length;
  const before = new Map(loaded.map((p) => [p.sequence, p]));
  const now = new Set(current.map((p) => p.sequence));
  const added = current.filter((p) => !before.has(p.sequence));
  const edited = current.flatMap((p) => {
    const was = before.get(p.sequence);
    if (!was) return [];
    const changed = Object.fromEntries(EDITABLE.filter((k) => p[k] !== was[k]).map((k) => [k, p[k]]));
    const twinsNow = twins(p.sequence);
    if (p.fresh) return [{ sequence: p.sequence, was: fieldsOf(was), readd: true, twins: twinsNow, ...fieldsOf(p) }];
    return Object.keys(changed).length ? [{ sequence: p.sequence, was: fieldsOf(was), twins: twinsNow, ...changed }] : [];
  });
  const removed = loaded.filter((p) => !now.has(p.sequence))
    .map((p) => ({ sequence: p.sequence, was: fieldsOf(p), twins: twins(p.sequence) }));
  return { added, edited, removed };
}

/** A primer added to the library now, with today's date (from the engine) and a location. */
export function newEntry(name: string, sequence: string, today: string,
                         notes = "", location = ""): LibraryPrimer {
  const seq = cleanSequence(sequence);
  return { name: name.trim() || "(unnamed)", sequence: seq, notes, location, added: today,
           length: seq.length, tm: null, fresh: true };
}
