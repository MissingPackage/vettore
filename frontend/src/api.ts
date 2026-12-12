// Bridge to the local Python engine (HTTP on 127.0.0.1, guarded by a session token).
import { engineErrorText } from "./files/engineErrors";
import type { HistoryEntry } from "./documents";
import type { PlannerResponse } from "./tools/digestPlannerText";
import type { BoundPrimer, LibraryFile, LibraryPrimer, RejectedRow } from "./tools/primerLibraryText";

export interface OveAnnotation {
  id?: string;
  name: string;
  type?: string;
  start: number;
  end: number;
  strand?: number;
  forward?: boolean;
  color?: string;
  locations?: { start: number; end: number }[];
  notes?: Record<string, string[]>;
  /** Full primer sequence 5'->3' (primers only), including 5' tails. */
  bases?: string;
}

export interface SequenceData {
  name: string;
  description?: string;
  sequence: string;
  circular: boolean;
  features: OveAnnotation[] | Record<string, OveAnnotation>;
  primers: OveAnnotation[] | Record<string, OveAnnotation>;
  /**
   * The document's History as the file carries it (S6.1): read from a saved file, and sent
   * back when the document is saved. It lives on the Doc, not in the editor, so it is taken
   * off the data when a file is opened and put back on when one is written.
   */
  history?: HistoryEntry[];
  /** The COMMENT the file was opened with, written back on save (without the History block). */
  comment?: string;
}

export interface OpenResult {
  path: string | null;
  documents: SequenceData[];
  /** Engine format id ("genbank", "embl", "fasta", "raw", ...) and its label for people. */
  format?: string;
  format_label?: string;
  /** Things the user should know, e.g. features that could not be placed. */
  warnings?: string[];
  /** Save may overwrite the file: it holds exactly this one document. */
  writable?: boolean;
}

export interface SaveResult {
  /** Where the file was written (an extension is appended when none was typed). */
  path: string;
  format: string;
  format_label: string;
  /** Features or primers left out because their position is not on the sequence. */
  warnings?: string[];
}

/** A sample construct shipped with Vettore (offered on the welcome screen). */
export interface Sample {
  id: string;
  label: string;
  description: string;
  /** GenBank accession.version of the record the sample comes from. */
  accession?: string;
  length?: number;
  circular?: boolean;
  /** The longest features, for the thumbnail map on the welcome screen. */
  features?: SampleFeature[];
}

export interface SampleFeature {
  start: number;
  end: number;
  type: string;
}

/** Opening sequence files with Vettore on double-click (offered by the packaged application). */
export interface FileAssociations {
  available: boolean;
  /** Sequence files open with this copy of Vettore. */
  enabled: boolean;
  /** The registration points at this copy (not at one in a folder that was moved). */
  current: boolean;
  /** The Vettore program sequence files are registered to, if any. */
  registered_executable: string | null;
  extensions: string[];
  /** Extensions Windows keeps for another program ("Always use this app"). */
  overridden: string[];
  platform: string;
  /** Why it is not offered, when `available` is false. */
  reason?: string;
}

interface DesktopApi {
  open_dialog(): Promise<string[]>;
  /** `kind` (genbank, fasta, dna, svg, png) orders the file types; `directory` is where it starts. */
  save_dialog(suggestedName: string, directory?: string, kind?: string): Promise<string | null>;
  /** Close the window: every unsaved document was saved or deliberately discarded. */
  confirm_quit?(): Promise<void>;
}

declare global {
  interface Window {
    pywebview?: { api: DesktopApi };
  }
}

const params = new URLSearchParams(window.location.search);
const token = params.get("token") ?? sessionStorage.getItem("vettore-token") ?? "";
if (token) sessionStorage.setItem("vettore-token", token);

/**
 * A failed engine call. The message is always a sentence for people; the app shows any that
 * no dialog handled in its message stack (App listens for unhandled rejections of this type).
 */
export class EngineError extends Error {
  /** HTTP status, or 0 when the engine did not answer. */
  readonly status: number;
  constructor(message: string, status: number) {
    super(message);
    this.name = "EngineError";
    this.status = status;
  }
}

/** Call an engine endpoint under /api/; throws an EngineError with a readable message. */
export async function call<T>(path: string, body?: unknown): Promise<T> {
  let res: Response;
  try {
    res = await fetch(`/api/${path}`, {
      method: body === undefined ? "GET" : "POST",
      headers: { "Content-Type": "application/json", "X-Vettore-Token": token },
      body: body === undefined ? undefined : JSON.stringify(body),
    });
  } catch {
    throw new EngineError("Vettore's engine is not responding. Close Vettore and start it again; "
      + "your files on disk are not affected.", 0);
  }
  const payload = await res.json().catch(() => ({}));
  // The engine's messages are written for people; anything else becomes a plain sentence.
  if (!res.ok) throw new EngineError(engineErrorText(res.status, payload), res.status);
  return payload as T;
}

export function desktop(): DesktopApi | null {
  return window.pywebview?.api ?? null;
}

/** Wait briefly for pywebview to inject its bridge (it arrives after page load). */
export function whenDesktopReady(timeoutMs = 1500): Promise<DesktopApi | null> {
  if (desktop()) return Promise.resolve(desktop());
  return new Promise((resolve) => {
    const done = () => resolve(desktop());
    window.addEventListener("pywebviewready", done, { once: true });
    setTimeout(done, timeoutMs);
  });
}

export async function toBase64(blob: Blob): Promise<string> {
  const bytes = new Uint8Array(await blob.arrayBuffer());
  let binary = "";
  for (let i = 0; i < bytes.length; i += 0x8000) {
    binary += String.fromCharCode(...bytes.subarray(i, i + 0x8000));
  }
  return btoa(binary);
}

export const api = {
  cloning: <T>(endpoint: string, body: object) => call<T>(`cloning/${endpoint}`, body),
  gel: <T>(body: object) => call<T>("gel", body),
  diagnosticDigest: (body: object) => call<PlannerResponse>("diagnostic-digest", body),
  sangerAlign: <T>(body: object) => call<T>("sanger/align", body),
  detectFeatures: <T>(body: object) => call<T>("features/detect", body),
  gelLadders: () => call<{ ladders: { id: string; label: string }[]; percentages: number[];
    default_ladder: string; default_percent: number }>("gel/ladders"),
  recent: () => call<{ paths: string[] }>("recent"),
  samples: () => call<{ samples: Sample[] }>("app/samples"),
  openSample: (id: string) => call<OpenResult>(`app/samples/${encodeURIComponent(id)}`),
  /** A public GenBank record downloaded from NCBI (the only request that leaves the computer). */
  openFromNcbi: (accession: string) =>
    call<OpenResult & { accession: string }>("ncbi/fetch", { accession }),
  unsaved: (count: number) => call<{ count: number }>("unsaved", { count }),
  fileAssociations: () => call<FileAssociations>("desktop/file-associations"),
  /** Make sequence files open with Vettore on double-click (`true`), or undo it. */
  setFileAssociations: (enabled: boolean) => call<FileAssociations>("desktop/file-associations", { enabled }),
  tm: (sequence: string) =>
    call<{ tm: number; method: string; presets: { key: string; label: string; description: string; tm: number }[] }>(
      "tm",
      { sequence },
    ),
  saveBinary: async (path: string, blob: Blob) =>
    call<{ path: string }>("save-binary", { path, content_b64: await toBase64(blob) }),
  /** Files waiting to be opened: from the command line, then handed over by later starts. */
  startupFiles: () => call<{ results: OpenResult[]; errors: string[] }>("startup-files"),
  openPath: (path: string) => call<OpenResult>("open-path", { path }),
  openContent: async (file: File) =>
    call<OpenResult>("open-content", { filename: file.name, content_b64: await toBase64(file) }),
  /** Pasted text (sequence, FASTA, GenBank or EMBL record), recognised like file content. */
  openText: (text: string, name = "") => call<OpenResult>("open-text", { text, name }),
  /** The engine writes the format of the path's extension; `format` applies when there is none. */
  savePath: (path: string, sequenceData: SequenceData, format?: "genbank" | "fasta" | "dna") =>
    call<SaveResult>("save-path", { path, sequenceData, format }),
  exportText: (sequenceData: SequenceData, format: "genbank" | "fasta") =>
    call<{ content: string }>("export", { sequenceData, format }),
  /** File content for a browser download: text for GenBank/FASTA, base64 for .dna. */
  exportFile: (sequenceData: SequenceData, format: "genbank" | "fasta" | "dna") =>
    call<{ content?: string; content_b64?: string }>("export", { sequenceData, format }),
  primerLibrary: {
    /** The library at the chosen path: its primers, the path, its modification time and any
     * rows that could not be read. */
    get: () => call<LibraryFile>("primer-library"),
    /** Point the library at a .csv (kept in a shared folder) and read it. */
    setPath: (path: string) => call<LibraryFile>("primer-library/path", { path }),
    /** Apply the dialog's changes (see primerLibraryText.saveChanges) to the shared .csv as it is
     * now. Returns the library as read back, with how many rows were added, changed and removed,
     * additions skipped (the file had that oligo already) and changes whose row had gone. */
    save: (changes: { added?: object[]; edited?: object[]; removed?: object[] }) =>
      call<LibraryFile & { added: number; changed: number; removed: number; skipped: number; gone: number; held: number; kept: number }>(
        "primer-library/save", changes),
    /** Parse pasted or file text (name, sequence, notes…) without saving, so the dialog can show
     * what will be kept and what will be left out. */
    parse: (text: string) => call<{ primers: LibraryPrimer[]; rejected: RejectedRow[]; today: string }>("primer-library/parse", { text }),
    /** Library primers that bind the given document, with their binding sites: those of
     * `primers` when given (the dialog's unsaved list), otherwise those of the saved file. */
    bindings: (sequenceData: SequenceData, primers?: object[]) =>
      call<{ primers: BoundPrimer[] }>("primer-library/bindings", { sequenceData, primers }),
    /** Library primers that read across a region (sequencing primers), in reading order. */
    sequencing: (sequenceData: SequenceData, start: number, end: number) =>
      call<{ primers: { name: string; sequence: string; strand: number; start: number; end: number; reads_from: number }[] }>(
        "primer-library/sequencing", { sequenceData, start, end }),
    /** The library primer pair that already amplifies a product over a region, or null. */
    product: (sequenceData: SequenceData, start: number, end: number,
              productMin: number | null = null, productMax: number | null = null) =>
      call<{ product: { forward: string; reverse: string; size: number } | null }>(
        "primer-library/product", { sequenceData, start, end, product_min: productMin, product_max: productMax }),
  },
};
