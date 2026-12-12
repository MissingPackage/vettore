import { useCallback, useEffect, useMemo, useRef, useState } from "react";
import { useSelector } from "react-redux";
import { actions, Editor } from "@teselagen/ove";
import { store } from "./store";
import { removeOverlay, withOverlay } from "./tools/libraryOverlay";
import {
  api,
  EngineError,
  whenDesktopReady,
  type OpenResult,
  type Sample,
  type SaveResult,
  type SequenceData,
} from "./api";
import {
  baseName,
  canSaveInPlace,
  createDocument,
  dataToSave,
  editorState,
  isDirty,
  markSaved,
  needsSave,
  now,
  removeDocument,
  snapshotOf,
  stem,
  takeHistory,
  uniqueName,
  type Doc,
} from "./documents";
import { buildMenu, type MenuHandlers } from "./menu";
import NewSequenceDialog, { type NewSequence } from "./NewSequenceDialog";
import CloningDialog from "./cloning/CloningDialog";
import { wrongClonesOf } from "./cloning/wrongClones";
import GelDialog from "./GelDialog";
import SangerDialog from "./SangerDialog";
import DetectFeaturesDialog from "./DetectFeaturesDialog";
import { actionById, type CloningAction } from "./cloning/registry";
import type { CloningResult, OpenDoc, Product } from "./cloning/types";
import HistoryView from "./HistoryView";
import LineageView from "./LineageView";
import EditorSlot from "./EditorSlot";
import EnzymesView from "./EnzymesView";
import StatusLine from "./StatusLine";
import Welcome from "./Welcome";
import { toolById } from "./tools";
import { exportMap } from "./mapExport";
import { applyEnzymeSet, ENZYME_SETS, type EnzymeSetId } from "./enzymeSets";
import { ENZYMES } from "./enzymeLogic";
import { OVERLAY_VIEWS, showView, VIEWS, type ViewId } from "./views";
import ViewTabs from "./ViewTabs";
import { applyChrome, loadPreferences, savePreferences, usePreferences } from "./preferences";
import { ACCEPT, dirName, SAVE_EXTENSION, safeFileName, type SaveKind } from "./files/formats";
import { addNotice, dismissNotice, messageOf, type Notice, type NoticeKind } from "./files/notices";
import NoticeStack from "./files/NoticeStack";
import { readClipboard, writeClipboard } from "./files/clipboard";
import { fastaRecord, rangeLength, selectionRange } from "./files/fasta";
import { resolveDrop } from "./files/drop";
import { EDITOR_TOOLS, rightClickOverrides } from "./files/editorFiles";
import PasteDialog from "./files/PasteDialog";
import NcbiDialog from "./files/NcbiDialog";
import CopyTextDialog from "./files/CopyTextDialog";
import SaveCopyDialog from "./files/SaveCopyDialog";
import UnsavedDialog, { type UnsavedChoice } from "./files/UnsavedDialog";
import QuitDialog from "./files/QuitDialog";
import {
  FILES_EVENT,
  notSavedMessage,
  PRINT_EVENT,
  PRINT_UNAVAILABLE,
  QUIT_EVENT,
  STARTUP_POLL_MS,
} from "./files/desktop";
import "./files/busy.css";

const DOCTABS_HEIGHT = 30;
const VIEWBAR_HEIGHT = 32;
const STATUS_HEIGHT = 26;

function useWindowHeight() {
  const [height, setHeight] = useState(window.innerHeight);
  useEffect(() => {
    const onResize = () => setHeight(window.innerHeight);
    window.addEventListener("resize", onResize);
    return () => window.removeEventListener("resize", onResize);
  }, []);
  return height;
}

/** A document as tools and cloning see it: its own content, without the library primers
 * that Show Library Primers only draws on the map. */
function ownData(editorName: string): SequenceData {
  const data = editorState(editorName)?.sequenceData as SequenceData;
  if (!data) return data;
  const own = removeOverlay(data.primers);
  // The same object when nothing is overlaid, so dialogs that compare it do not re-run.
  return own.length === count(data.primers) ? data : { ...data, primers: own };
}

function download(filename: string, content: string | Blob, type = "text/plain") {
  const blob = content instanceof Blob ? content : new Blob([content], { type });
  const url = URL.createObjectURL(blob);
  const a = document.createElement("a");
  a.href = url;
  a.download = filename;
  a.click();
  setTimeout(() => URL.revokeObjectURL(url), 1000);
}

function fromBase64(b64: string): Blob {
  return new Blob([Uint8Array.from(atob(b64), (c) => c.charCodeAt(0))], { type: "application/octet-stream" });
}

const count = (x: unknown) => (Array.isArray(x) ? x.length : x && typeof x === "object" ? Object.keys(x).length : 0);

/** Text fields keep their own copy and paste. */
function isEditable(target: EventTarget | null): boolean {
  const el = target as HTMLElement | null;
  return !!el && (el.isContentEditable || ["INPUT", "TEXTAREA", "SELECT"].includes(el.tagName));
}

function listNames(names: string[]): string {
  return names.length <= 6 ? names.join(", ") : `${names.slice(0, 5).join(", ")} and ${names.length - 5} more`;
}

export default function App() {
  const [docs, setDocs] = useState<Doc[]>([]);
  const [active, setActive] = useState<string | null>(null);
  const [notices, setNotices] = useState<Notice[]>([]);
  const [newOpen, setNewOpen] = useState(false);
  const [paste, setPaste] = useState<{ text: string; reason?: string } | null>(null);
  const [ncbiOpen, setNcbiOpen] = useState(false);
  const [copyText, setCopyText] = useState<{ title: string; text: string } | null>(null);
  const [saveCopy, setSaveCopy] = useState<{ doc: Doc; resolve: (ok: boolean) => void } | null>(null);
  const [unsaved, setUnsaved] = useState<{ doc: Doc; resolve: (choice: UnsavedChoice) => void } | null>(null);
  const [cloning, setCloning] = useState<CloningAction | null>(null);
  const [gelOpen, setGelOpen] = useState(false);
  const [sangerOpen, setSangerOpen] = useState(false);
  const [detectOpen, setDetectOpen] = useState(false);
  const [toolId, setToolId] = useState<string | null>(null);
  const [recent, setRecent] = useState<string[]>([]);
  const [samples, setSamples] = useState<Sample[]>([]);
  const fileInput = useRef<HTMLInputElement>(null);
  const height = useWindowHeight();
  const docsRef = useRef(docs);
  docsRef.current = docs;

  // Light or dark frame, as chosen in Preferences (theme/dark-chrome.css).
  const prefs = usePreferences();
  const { chrome, allowNcbi } = prefs;
  // Bumped when a tool dialog closes: the Primer Library may have changed the library, so the
  // library primers shown on the map are looked up again.
  const [libraryVersion, setLibraryVersion] = useState(0);
  useEffect(() => applyChrome(chrome), [chrome]);

  // Documents opened in the last two seconds: their tab glows once so the eye finds it (a new
  // cloning product among several tabs).
  const [fresh, setFresh] = useState<string[]>([]);
  const seen = useRef(new Set<string>());
  useEffect(() => {
    const names = docs.map((d) => d.editorName);
    const added = names.filter((n) => !seen.current.has(n));
    seen.current = new Set(names);
    if (!added.length) return;
    setFresh((f) => [...f, ...added]);
    // Not cleared when docs change again: every edit updates docs, and the glow must still end.
    setTimeout(() => setFresh((f) => f.filter((n) => !added.includes(n))), 2000);
  }, [docs]);

  const activeDoc = docs.find((d) => d.editorName === active) ?? null;
  // Edited since opened or saved, or never saved at all: the tab shows a dot, closing asks.
  const unsavedByEditor = useSelector((state: any) => {
    const out: Record<string, boolean> = {};
    for (const d of docs) out[d.editorName] = needsSave(d, state.VectorEditor[d.editorName]);
    return out;
  }, (a, b) => JSON.stringify(a) === JSON.stringify(b));
  const circular = useSelector((state: any) =>
    active ? !!state.VectorEditor[active]?.sequenceData?.circular : false,
  );
  const activeSequence = useSelector((state: any) =>
    active ? (state.VectorEditor[active]?.sequenceData?.sequence as string | undefined) : undefined,
  );

  // ---- messages --------------------------------------------------------------------------
  const notify = useCallback((kind: NoticeKind, text: string) => {
    setNotices((prev) => addNotice(prev, kind, text));
  }, []);
  const dismiss = useCallback((id: number) => setNotices((prev) => dismissNotice(prev, id)), []);
  const report = useCallback((e: unknown) => notify("error", messageOf(e)), [notify]);

  // The Linux window drops print requests (src/vettore/desktop/printing.py): say what to do.
  useEffect(() => {
    const onPrintUnavailable = () => notify("warning", PRINT_UNAVAILABLE);
    window.addEventListener(PRINT_EVENT, onPrintUnavailable);
    return () => window.removeEventListener(PRINT_EVENT, onPrintUnavailable);
  }, [notify]);

  // An engine error no dialog caught still reaches the message stack instead of the console.
  useEffect(() => {
    const onRejection = (e: PromiseRejectionEvent) => {
      if (!(e.reason instanceof EngineError)) return;
      e.preventDefault();
      report(e.reason);
    };
    window.addEventListener("unhandledrejection", onRejection);
    return () => window.removeEventListener("unhandledrejection", onRejection);
  }, [report]);

  const unsavedCount = Object.values(unsavedByEditor).filter(Boolean).length;
  useEffect(() => {
    // The desktop window asks before quitting while this is above zero.
    api.unsaved(unsavedCount).catch(report);
  }, [unsavedCount, report]);

  // Opening and saving large files takes a moment: show a busy pointer meanwhile.
  const [busy, setBusy] = useState(0);
  const whileBusy = useCallback(async <T,>(work: Promise<T>): Promise<T> => {
    setBusy((n) => n + 1);
    try {
      return await work;
    } finally {
      setBusy((n) => n - 1);
    }
  }, []);

  const updateDoc = useCallback((editorName: string, patch: Partial<Doc>) => {
    setDocs((prev) => prev.map((d) => (d.editorName === editorName ? { ...d, ...patch } : d)));
  }, []);

  const logHistory = useCallback((editorName: string, action: string, detail?: string) => {
    setDocs((prev) =>
      prev.map((d) =>
        d.editorName === editorName
          ? { ...d, history: [...d.history, { time: now(), action, detail }] }
          : d,
      ),
    );
  }, []);

  const refreshRecent = useCallback(() => {
    api.recent().then((r) => setRecent(r.paths)).catch(report);
  }, [report]);

  /** Add new tabs after the open ones and show the last. */
  const addDocs = useCallback((created: Doc[]) => {
    if (!created.length) return;
    // Updated at once, so a second document added before the next render sees these names.
    docsRef.current = [...docsRef.current, ...created];
    setDocs((prev) => [...prev, ...created]);
    setActive(created[created.length - 1].editorName);
  }, []);

  /**
   * A document that is not a file on disk gets a name no open document has ("Pasted sequence 2"),
   * so tabs and the documents lists in dialogs can tell them apart.
   */
  const distinctName = useCallback((data: SequenceData, taken: string[]): SequenceData => {
    const name = data.name ? uniqueName(data.name, taken) : data.name;
    taken.push(name);
    return name === data.name ? data : { ...data, name };
  }, []);

  /**
   * Open the documents of a file (or of pasted text, when `origin` is null) in new tabs.
   * `accession` marks a record downloaded from NCBI: it exists nowhere on this computer.
   */
  const addResult = useCallback((result: OpenResult, origin: string | null, accession?: string) => {
    const label = result.format_label;
    const fileName = result.path ? baseName(result.path) : origin ? baseName(origin) : "";
    const records = result.documents.length;
    const source = label && fileName
      ? { label, records, fileName, incomplete: !!result.warnings?.length }
      : null;
    const taken = docsRef.current.map((d) => d.name);
    const created = result.documents.map((fromFile) => {
      // The History the file carries belongs to the document, not to the editor's data.
      const { data, history } = takeHistory(fromFile);
      const sequenceData = result.path ? data : distinctName(data, taken);
      return createDocument(
        sequenceData,
        result.path,
        origin === null
          ? { time: now(), action: "Created from clipboard", detail: `${label ?? "Text"}, ${sequenceData.sequence.length} bp` }
          : accession
            ? { time: now(), action: "Opened from NCBI", detail: `${accession}, ${sequenceData.sequence.length} bp` }
            : { time: now(), action: "Opened", detail: `${result.path ?? origin}${label ? ` (${label})` : ""}` },
        {
          ...(source ? { saveInPlace: !!result.path && !!result.writable, source } : {}),
          // Pasted text and a download exist nowhere else; a file or an untouched sample does.
          neverSaved: origin === null || !!accession,
          history,
        },
      );
    });
    addDocs(created);
    if (records > 1) {
      const from = origin === null ? "the clipboard" : `“${fileName}”`;
      notify("info", `${records} sequences opened from ${from}, one tab each: ${listNames(created.map((d) => d.name))}.`);
    }
    for (const warning of result.warnings ?? []) notify("warning", warning);
  }, [addDocs, distinctName, notify]);

  // ---- open ------------------------------------------------------------------------------
  const openPath = useCallback(
    async (path: string) => {
      const existing = docsRef.current.find((d) => d.path === path);
      if (existing) {
        setActive(existing.editorName);
        return;
      }
      try {
        addResult(await whileBusy(api.openPath(path)), path);
        refreshRecent();
      } catch (e) {
        report(e);
      }
    },
    [addResult, refreshRecent, report, whileBusy],
  );

  const openFiles = useCallback(async () => {
    const desktop = await whenDesktopReady(0);
    if (!desktop) {
      fileInput.current?.click();
      return;
    }
    for (const path of await desktop.open_dialog()) await openPath(path);
  }, [openPath]);

  const openBrowserFiles = useCallback(
    async (files: FileList | File[] | null) => {
      for (const file of Array.from(files ?? [])) {
        try {
          addResult(await whileBusy(api.openContent(file)), file.name);
        } catch (e) {
          report(e);
        }
      }
      if (fileInput.current) fileInput.current.value = "";
    },
    [addResult, report, whileBusy],
  );

  useEffect(() => {
    refreshRecent();
    api.samples().then((r) => setSamples(r.samples)).catch(report);
  }, [refreshRecent, report]);

  // Files from the command line (a double-click on a file starts Vettore with it), then files
  // that later double-clicks hand over to this window instead of starting a second copy
  // (src/vettore/desktop/instance.py). A file already open is shown, not opened twice.
  const taking = useRef(false);
  const takeStartupFiles = useCallback(async (reportFailure: boolean) => {
    if (taking.current) return;
    taking.current = true;
    try {
      const { results, errors } = await api.startupFiles();
      for (const result of results) {
        const open = result.path ? docsRef.current.find((d) => d.path === result.path) : undefined;
        if (open) setActive(open.editorName);
        else addResult(result, result.path ?? "");
      }
      errors.forEach((message) => notify("error", message));
      if (results.length || errors.length) refreshRecent();
    } catch (e) {
      // Only the first look reports a failure: an engine that stopped answering would
      // otherwise repeat the message twice a second.
      if (reportFailure) report(e);
    } finally {
      taking.current = false;
    }
  }, [addResult, notify, refreshRecent, report]);
  const takeRef = useRef(takeStartupFiles);
  takeRef.current = takeStartupFiles;

  useEffect(() => {
    takeRef.current(true);
    const timer = setInterval(() => takeRef.current(false), STARTUP_POLL_MS);
    // The desktop window also says when files arrive, so they open without waiting.
    const onFiles = () => takeRef.current(false);
    window.addEventListener(FILES_EVENT, onFiles);
    return () => {
      clearInterval(timer);
      window.removeEventListener(FILES_EVENT, onFiles);
    };
  }, []);

  const openSample = useCallback(
    async (id: string) => {
      try {
        addResult(await api.openSample(id), "Sample construct");
      } catch (e) {
        report(e);
      }
    },
    [addResult, report],
  );

  /** Open sequence data in a new tab (cloning products, tool results, History snapshots). */
  const openDocument = useCallback((data: SequenceData, action: string, detail?: string) => {
    const sequenceData = distinctName(data, docsRef.current.map((d) => d.name));
    addDocs([createDocument(sequenceData, null, { time: now(), action, detail }, { neverSaved: true })]);
  }, [addDocs, distinctName]);

  // ---- new -------------------------------------------------------------------------------
  const createNew = useCallback((seq: NewSequence) => {
    setNewOpen(false);
    const sequenceData = distinctName({ ...seq, features: [], primers: [] }, docsRef.current.map((d) => d.name));
    // An empty new file has nothing to lose yet; once a base is typed it counts as edited.
    const doc = createDocument(sequenceData, null, { time: now(), action: "Created", detail: `${seq.sequence.length} bp` },
      { neverSaved: seq.sequence.length > 0 });
    addDocs([doc]);
  }, [addDocs, distinctName]);

  // ---- clipboard -------------------------------------------------------------------------
  const newFromClipboard = useCallback(async () => {
    const text = await readClipboard();
    if (text === null) {
      setPaste({ text: "", reason: "Vettore could not read the clipboard directly: paste the text into the box below." });
      return;
    }
    if (!text.trim()) {
      setPaste({ text: "", reason: "The clipboard is empty. Copy a sequence first, or paste it into the box below." });
      return;
    }
    try {
      addResult(await api.openText(text), null);
    } catch {
      // Show what the clipboard held; the box explains, next to the text, what is wrong with it.
      setPaste({ text });
    }
  }, [addResult]);

  const copyAsFasta = useCallback(async () => {
    if (!activeDoc) return;
    const state = editorState(activeDoc.editorName);
    const sequence = (state?.sequenceData?.sequence as string | undefined) ?? "";
    if (!sequence) {
      notify("warning", `“${activeDoc.name}” has no sequence to copy.`);
      return;
    }
    const range = selectionRange(sequence.length, state?.selectionLayer);
    const text = fastaRecord(activeDoc.name, sequence, range);
    const bp = (range ? rangeLength(range, sequence.length) : sequence.length).toLocaleString("en-US");
    const what = range ? `bases ${range.start + 1}–${range.end + 1} (${bp} bp)` : `the whole sequence (${bp} bp)`;
    if (await writeClipboard(text)) notify("info", `Copied ${what} of “${activeDoc.name}” as FASTA.`);
    else setCopyText({ title: "Copy as FASTA", text });
  }, [activeDoc, notify]);

  // ---- cloning -------------------------------------------------------------------------
  // Memoised: the cloning forms key their effects on these objects' identity.
  const openDocs: OpenDoc[] = useMemo(() => docs.map((d) => ({
    editorName: d.editorName,
    name: d.name,
    data: () => ownData(d.editorName),
    selection: () => {
      const layer = editorState(d.editorName)?.selectionLayer;
      return layer && layer.start >= 0 && layer.end >= 0
        ? { start: layer.start, end: layer.end }
        : null;
    },
    wrongClones: () => d.history.find((h) => h.wrongClones)?.wrongClones ?? [],
  })), [docs]);

  const createProduct = useCallback((product: Product, result: CloningResult) => {
    setCloning(null);
    const oligos = (result.oligos.length ? result.oligos : product.oligos)
      .map((o) => `${o.name} ${o.sequence}`)
      .join(" · ");
    // Snapshot the inputs as they are now, so History can reopen them after they change.
    const parents = docsRef.current
      .filter((d) => product.parents.includes(d.name))
      .map((d) => snapshotOf(d, editorState(d.editorName)?.sequenceData as SequenceData))
      .filter((p) => p.data);
    const sequenceData = distinctName(product.doc as SequenceData, docsRef.current.map((d) => d.name));
    const doc = createDocument(sequenceData, null, {
      time: now(),
      action: product.operation,
      detail: `${product.details}. From: ${product.parents.join(", ")}.`
        + (oligos ? ` Primers: ${oligos}` : ""),
      parents,
      wrongClones: wrongClonesOf(product, result),
    }, { neverSaved: true });
    addDocs([doc]);
    const bp = sequenceData.sequence.length.toLocaleString("en-US");
    notify("info", `Created “${sequenceData.name}” (${bp} bp, ${sequenceData.circular ? "circular" : "linear"}) `
      + "in a new tab. It is not saved to a file yet.");
  }, [addDocs, distinctName, notify]);

  // ---- save ------------------------------------------------------------------------------
  /** Ask once whether to save a GenBank copy of a file that cannot be overwritten safely. */
  const askSaveCopy = useCallback(
    (doc: Doc) => new Promise<boolean>((resolve) => setSaveCopy({ doc, resolve })),
    [],
  );

  /** FASTA keeps only the sequence: say what the saved file does not contain. */
  const warnIfAnnotationsLost = useCallback((saved: SaveResult, data: SequenceData) => {
    const features = count(data.features);
    const primers = removeOverlay(data.primers as any).length;   // library primers are a view
    if (saved.format !== "fasta" || !(features || primers)) return;
    const parts = [features && `${features} feature${features > 1 ? "s" : ""}`,
      primers && `${primers} primer${primers > 1 ? "s" : ""}`].filter(Boolean).join(" and ");
    notify("warning", `“${baseName(saved.path)}” was saved as FASTA, which keeps only the sequence: `
      + `its ${parts} are not in that file. To keep them, use File → Save As… and choose GenBank (.gb).`);
  }, [notify]);

  const saveDoc = useCallback(
    async (doc: Doc, saveAs: boolean): Promise<boolean> => {
      const editorData = editorState(doc.editorName)?.sequenceData as SequenceData;
      if (!editorData) return false;
      const current = docsRef.current.find((d) => d.editorName === doc.editorName) ?? doc;
      const sequenceData = dataToSave(editorData, current, loadPreferences().saveHistory);
      try {
        const desktop = await whenDesktopReady(0);
        if (!desktop) {
          // Browser: a download of a GenBank file; the original is never touched.
          const filename = `${safeFileName(current.name)}.gb`;
          const { content } = await api.exportText(sequenceData, "genbank");
          download(filename, content);
          logHistory(current.editorName, "Downloaded", filename);
          markSaved(current.editorName);
          updateDoc(current.editorName, { neverSaved: false });
          return true;
        }
        let path = !saveAs && canSaveInPlace(current) ? current.path : null;
        if (!path) {
          if (!saveAs && current.path && current.source && !current.copyNoticeShown) {
            updateDoc(current.editorName, { copyNoticeShown: true });
            if (!(await askSaveCopy(current))) return false;
          }
          path = await desktop.save_dialog(
            `${safeFileName(current.name)}${SAVE_EXTENSION.genbank}`,
            current.path ? dirName(current.path) : "",
            "genbank",
          );
          if (!path) return false;
        }
        const saved = await whileBusy(api.savePath(path, sequenceData, "genbank"));
        updateDoc(current.editorName, {
          path: saved.path,
          name: stem(saved.path),
          saveInPlace: true,
          source: { label: saved.format_label, records: 1, fileName: baseName(saved.path), incomplete: false },
          neverSaved: false,
        });
        logHistory(current.editorName, "Saved", `${saved.path} (${saved.format_label})`);
        markSaved(current.editorName);
        refreshRecent();
        notify("info", `Saved “${baseName(saved.path)}”.`);
        for (const warning of saved.warnings ?? []) notify("warning", warning);
        warnIfAnnotationsLost(saved, sequenceData);
        return true;
      } catch (e) {
        report(e);
        return false;
      }
    },
    [askSaveCopy, logHistory, notify, refreshRecent, report, updateDoc, warnIfAnnotationsLost, whileBusy],
  );

  /** Write a copy in another format; the document keeps its own file. */
  const exportAs = useCallback(
    async (doc: Doc, kind: SaveKind) => {
      const sequenceData = dataToSave(editorState(doc.editorName)?.sequenceData as SequenceData,
                                      doc, loadPreferences().saveHistory);
      const filename = `${safeFileName(doc.name)}${SAVE_EXTENSION[kind]}`;
      try {
        const desktop = await whenDesktopReady(0);
        if (desktop) {
          const path = await desktop.save_dialog(filename, doc.path ? dirName(doc.path) : "", kind);
          if (!path) return;
          const saved = await whileBusy(api.savePath(path, sequenceData, kind));
          logHistory(doc.editorName, "Exported", `${saved.path} (${saved.format_label})`);
          notify("info", `Exported “${baseName(saved.path)}” (${saved.format_label}).`);
          for (const warning of saved.warnings ?? []) notify("warning", warning);
        } else {
          const file = await api.exportFile(sequenceData, kind);
          download(filename, file.content_b64 ? fromBase64(file.content_b64) : file.content ?? "");
          logHistory(doc.editorName, "Downloaded", filename);
        }
      } catch (e) {
        report(e);
      }
    },
    [logHistory, notify, report, whileBusy],
  );

  const exportImage = useCallback(
    async (doc: Doc, format: "svg" | "png") => {
      try {
        const blob = await exportMap(format);
        const desktop = await whenDesktopReady(0);
        const filename = `${safeFileName(doc.name)}-map.${format}`;
        if (desktop) {
          const path = await desktop.save_dialog(filename, doc.path ? dirName(doc.path) : "", format);
          if (path) {
            const saved = await api.saveBinary(path, blob);
            notify("info", `Exported “${baseName(saved.path)}”.`);
          }
        } else {
          download(filename, blob);
        }
      } catch (e) {
        report(e);
      }
    },
    [notify, report],
  );

  // ---- close -----------------------------------------------------------------------------
  /** Save, close without saving, or keep the tab: asked when closing a tab with unsaved work. */
  const askUnsaved = useCallback(
    (doc: Doc) => new Promise<UnsavedChoice>((resolve) => setUnsaved({ doc, resolve })),
    [],
  );
  const asking = useRef(false);

  const closeDoc = useCallback(
    async (doc: Doc) => {
      if (asking.current) return;   // Ctrl+W again while the question is on screen
      const current = docsRef.current.find((d) => d.editorName === doc.editorName) ?? doc;
      if (needsSave(current, editorState(current.editorName))) {
        asking.current = true;
        let choice: UnsavedChoice;
        try {
          choice = await askUnsaved(current);
        } finally {
          asking.current = false;
        }
        if (choice === "cancel") return;
        if (choice === "save" && !(await saveDoc(current, false))) return;
      }
      removeDocument(doc.editorName);
      setDocs((prev) => {
        const idx = prev.findIndex((d) => d.editorName === doc.editorName);
        const next = prev.filter((d) => d.editorName !== doc.editorName);
        setActive((cur) =>
          cur === doc.editorName ? (next[Math.min(idx, next.length - 1)]?.editorName ?? null) : cur,
        );
        return next;
      });
    },
    [askUnsaved, saveDoc],
  );

  // ---- quit ------------------------------------------------------------------------------
  // The desktop window asks before closing while documents have unsaved changes
  // (src/vettore/desktop/close_guard.py): Save All, Don't Save or Cancel, then it is told to
  // close. Without an answer within a few seconds it asks with the system's own dialog.
  const [quit, setQuit] = useState<{ docs: Doc[]; saving: { name: string; index: number } | null } | null>(null);
  const quitting = useRef(false);

  const closeWindow = useCallback(async () => {
    const desktop = await whenDesktopReady(0);
    await desktop?.confirm_quit?.();
  }, []);

  const requestQuit = useCallback(() => {
    if (quitting.current) return;   // the question is already on screen, or saving
    // A tab's own question gives way to the window's.
    setUnsaved((open) => {
      open?.resolve("cancel");
      return null;
    });
    const pending = docsRef.current.filter((d) => needsSave(d, editorState(d.editorName)));
    if (!pending.length) {
      closeWindow();
      return;
    }
    quitting.current = true;
    setQuit({ docs: pending, saving: null });
  }, [closeWindow]);

  useEffect(() => {
    const onQuit = (e: Event) => {
      e.preventDefault();   // tells the desktop window that Vettore asks the user
      requestQuit();
    };
    window.addEventListener(QUIT_EVENT, onQuit);
    return () => window.removeEventListener(QUIT_EVENT, onQuit);
  }, [requestQuit]);

  const endQuit = useCallback(() => {
    quitting.current = false;
    setQuit(null);
  }, []);

  /** Save every listed document the way Save does, then close; stop at the first not saved. */
  const savingAll = useRef(false);
  const saveAllAndQuit = useCallback(async () => {
    if (!quit || savingAll.current) return;   // a second click while saving
    savingAll.current = true;
    try {
      const { docs: listed } = quit;
      for (const [i, doc] of listed.entries()) {
        const current = docsRef.current.find((d) => d.editorName === doc.editorName);
        if (!current || !needsSave(current, editorState(current.editorName))) continue;
        setActive(current.editorName);   // the save dialog is about the document on screen
        setQuit({ docs: listed, saving: { name: current.name, index: i + 1 } });
        if (!(await saveDoc(current, false))) {
          endQuit();
          notify("warning", notSavedMessage(current.name));
          return;
        }
      }
      endQuit();
      await closeWindow();
    } finally {
      savingAll.current = false;
    }
  }, [closeWindow, endQuit, notify, quit, saveDoc]);

  // ---- views -----------------------------------------------------------------------------
  const selectView = useCallback(
    (view: ViewId) => {
      if (!activeDoc) return;
      updateDoc(activeDoc.editorName, { view });
      showView(activeDoc.editorName, view, circular);
    },
    [activeDoc, circular, updateDoc],
  );

  const useEnzymeSet = useCallback(
    (set: EnzymeSetId) => {
      if (!activeDoc) return;
      updateDoc(activeDoc.editorName, { enzymeSet: set });
    },
    [activeDoc, updateDoc],
  );

  useEffect(() => {
    // Recompute the enzyme set when the sequence, topology or chosen set changes.
    if (!activeDoc || activeSequence === undefined) return;
    const t = setTimeout(() => applyEnzymeSet(activeDoc.editorName, activeDoc.enzymeSet), 200);
    return () => clearTimeout(t);
  }, [activeDoc?.editorName, activeDoc?.enzymeSet, activeSequence, circular]); // eslint-disable-line react-hooks/exhaustive-deps

  useEffect(() => {
    // Keep the map tab in sync with the topology (circular map vs linear map).
    if (activeDoc && !OVERLAY_VIEWS.includes(activeDoc.view)) showView(activeDoc.editorName, activeDoc.view, circular);
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [active, circular]);

  // Draw (or take off) the lab-library primers that bind the active document. The overlay is a
  // view, not an edit: it stays out of Undo, a document that had no unsaved changes still has
  // none, and the engine never writes the tagged overlay primers to a saved file.
  useEffect(() => {
    if (!active) return;
    const put = (data: SequenceData, primers: unknown[]) => {
      const wasClean = !isDirty(editorState(active));
      store.dispatch(actions.updateSequenceData({ ...data, primers },
        { editorName: active, disregardUndo: true }));
      if (wasClean) markSaved(active);
    };
    const data = editorState(active)?.sequenceData as SequenceData | undefined;
    if (!data) return;
    if (!prefs.showLibraryPrimers) {
      const own = removeOverlay(data.primers);
      const list = Array.isArray(data.primers) ? data.primers : Object.values(data.primers ?? {});
      if (own.length !== list.length) put(data, own);
      return;
    }
    let live = true;
    api.primerLibrary.bindings(data)
      .then((r) => {
        const now = editorState(active)?.sequenceData as SequenceData | undefined;
        if (live && now) put(now, withOverlay(now.primers, r.primers));
      })
      .catch(() => undefined);
    return () => { live = false; };
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [active, prefs.showLibraryPrimers, activeSequence, circular, libraryVersion]);

  // ---- command search ----------------------------------------------------------------------
  // The search box lives at the top of the Help menu; the editor's own shortcut for it is Cmd+/
  // only, and works only once Help has been opened. Ctrl+/ and the view bar's button open Help
  // with the box focused.
  const openCommandSearch = useCallback(() => {
    if (!activeDoc) return;
    const help = [...document.querySelectorAll<HTMLElement>(`.veEditor.${activeDoc.editorName} .tg-menu-bar-item`)]
      .find((b) => b.textContent === "Help");
    if (!help) return;
    const input = () => document.querySelector<HTMLInputElement>(".tg-menu-bar-help-search input");
    if (!input()) help.click();
    requestAnimationFrame(() => input()?.focus());
  }, [activeDoc]);
  useEffect(() => {
    // Capture phase, before the editor's own hotkey handler can toggle the box shut again.
    const onKey = (e: KeyboardEvent) => {
      if ((e.ctrlKey || e.metaKey) && !e.shiftKey && !e.altKey && e.key === "/") {
        e.preventDefault();
        e.stopImmediatePropagation();
        openCommandSearch();
      }
    };
    window.addEventListener("keydown", onKey, true);
    return () => window.removeEventListener("keydown", onKey, true);
  }, [openCommandSearch]);

  // ---- keyboard shortcuts not handled by OVE --------------------------------------------
  useEffect(() => {
    const onKey = (e: KeyboardEvent) => {
      const mod = e.ctrlKey || e.metaKey;
      if (!mod) return;
      const key = e.key.toLowerCase();
      if (key === "o" && !e.shiftKey) {
        e.preventDefault();
        openFiles();
      } else if (key === "v" && e.shiftKey && !isEditable(e.target)) {
        // Cancels the browser's paste too, so the open sequence is left as it is.
        e.preventDefault();
        newFromClipboard();
      } else if (key === "n" && !e.shiftKey) {
        e.preventDefault();
        setNewOpen(true);
      } else if (key === "g" && e.shiftKey && activeDoc) {
        e.preventDefault();
        setGelOpen(true);
      } else if (key === "w" && activeDoc) {
        e.preventDefault();
        closeDoc(activeDoc);
      } else if (!e.altKey && !e.shiftKey && activeDoc) {
        const view = VIEWS.find((v) => v.hotkey === key);
        if (view) {
          e.preventDefault();
          selectView(view.id);
        }
      }
    };
    window.addEventListener("keydown", onKey);
    return () => window.removeEventListener("keydown", onKey);
  }, [activeDoc, closeDoc, newFromClipboard, openFiles, selectView]);

  // ---- one PCR tool -----------------------------------------------------------------------
  // The Primers view's "Simulate PCR" button opened the editor's own PCR panel, a second PCR
  // tool beside Actions → PCR… that replaced the primer list while the Primers tab stayed
  // selected. It opens Vettore's PCR dialog instead (captured before the editor sees the click).
  useEffect(() => {
    const onClick = (e: MouseEvent) => {
      const button = (e.target as Element | null)?.closest?.(".ve-propertiesPanel button");
      if (!button || button.textContent?.trim() !== "Simulate PCR") return;
      e.preventDefault();
      e.stopPropagation();
      const pcr = actionById("pcr");
      if (pcr) setCloning(pcr);
    };
    document.addEventListener("click", onClick, true);
    return () => document.removeEventListener("click", onClick, true);
  }, []);

  // ---- paste on the start screen: Ctrl+V with no document open opens what was copied -----
  useEffect(() => {
    if (docs.length) return;
    const onPaste = (e: ClipboardEvent) => {
      if (isEditable(e.target)) return;
      const text = e.clipboardData?.getData("text/plain") ?? "";
      if (!text.trim()) return;
      e.preventDefault();
      api.openText(text).then((result) => addResult(result, null)).catch(() => setPaste({ text }));
    };
    document.addEventListener("paste", onPaste);
    return () => document.removeEventListener("paste", onPaste);
  }, [addResult, docs.length]);

  // ---- drag and drop ---------------------------------------------------------------------
  const onDrop = useCallback(
    (e: React.DragEvent) => {
      if (!e.dataTransfer.files.length) return;
      // No stopPropagation: the desktop app listens on the document for the files' full paths.
      e.preventDefault();
      resolveDrop(Array.from(e.dataTransfer.files)).then(async ({ paths, files }) => {
        for (const path of paths) await openPath(path);
        await openBrowserFiles(files);
      });
    },
    [openBrowserFiles, openPath],
  );

  // ---- menu ------------------------------------------------------------------------------
  // Read by the menu through the ref, so the menu always calls the current callbacks.
  const handlers = useRef<MenuHandlers>(null as unknown as MenuHandlers);
  handlers.current = {
    newFile: () => setNewOpen(true),
    newFromClipboard,
    open: openFiles,
    openRecent: openPath,
    close: () => activeDoc && closeDoc(activeDoc),
    save: () => activeDoc && saveDoc(activeDoc, false),
    saveAs: () => activeDoc && saveDoc(activeDoc, true),
    exportGenbank: () => activeDoc && exportAs(activeDoc, "genbank"),
    exportFasta: () => activeDoc && exportAs(activeDoc, "fasta"),
    exportDna: () => activeDoc && exportAs(activeDoc, "dna"),
    copyAsFasta,
    exportSvg: () => activeDoc && exportImage(activeDoc, "svg"),
    exportPng: () => activeDoc && exportImage(activeDoc, "png"),
    view: selectView,
    useEnzymeSet,
    cloning: (id: string) => setCloning(actionById(id)),
    gel: () => setGelOpen(true),
    sanger: () => setSangerOpen(true),
    detectFeatures: () => setDetectOpen(true),
    tool: (id: string) => setToolId(id),
    openSample,
    toggleLibraryPrimers: () => savePreferences({ showLibraryPrimers: !prefs.showLibraryPrimers }),
    showLibraryPrimers: prefs.showLibraryPrimers,
    openFromNcbi: () => setNcbiOpen(true),
    allowNcbi,
    recent,
    samples,
    hasDocument: !!activeDoc,
  };
  // menuFilter must be stable (OVE memoizes on it); handlers are read through the ref.
  const menuFilter = useMemo(() => buildMenu(handlers), [recent, samples, !!activeDoc, prefs.showLibraryPrimers, allowNcbi]); // eslint-disable-line react-hooks/exhaustive-deps
  const contextMenus = useMemo(() => rightClickOverrides(() => handlers.current.copyAsFasta()), []);

  const onSave = useCallback(
    (opts: { isSaveAs?: boolean }) => (activeDoc ? saveDoc(activeDoc, !!opts?.isSaveAs).then(() => undefined) : undefined),
    [activeDoc, saveDoc],
  );

  const editorHeight = height - STATUS_HEIGHT;

  // Each document's editor draws its own tab strip, scrolled to the start: bring the active
  // tab into sight, or a new product's tab would sit off-screen once a few files are open.
  // Runs when the tab mounts and whenever another document becomes active.
  const revealActiveTab = useCallback((tab: HTMLElement | null) => {
    const strip = tab?.parentElement;
    if (!tab || !strip) return;
    const t = tab.getBoundingClientRect();
    const s = strip.getBoundingClientRect();
    if (t.left < s.left) strip.scrollLeft -= s.left - t.left + 8;
    else if (t.right > s.right) strip.scrollLeft += t.right - s.right + 8;
  }, [active]); // eslint-disable-line react-hooks/exhaustive-deps

  const docTabs = (
      <div className="vt-doctabs" style={{ height: DOCTABS_HEIGHT }}>
        {docs.map((d) => (
          <div
            key={d.editorName}
            ref={d.editorName === active ? revealActiveTab : undefined}
            className={`vt-doctab${d.editorName === active ? " active" : ""}${fresh.includes(d.editorName) ? " vt-doctab-new" : ""}`}
            onClick={() => setActive(d.editorName)}
            onAuxClick={(e) => e.button === 1 && closeDoc(d)}
            title={d.path ?? (d.neverSaved ? `${d.name} (not saved to a file yet)` : d.name)}
            data-testid="doctab"
            data-unsaved={unsavedByEditor[d.editorName] ? "true" : undefined}
          >
            <span>
              {unsavedByEditor[d.editorName] && <><span className="vt-doctab-unsaved" title="Unsaved changes">•</span>{" "}</>}
              {d.name}
            </span>
            <button className="vt-doctab-close" title="Close (Ctrl+W)" onClick={(e) => { e.stopPropagation(); closeDoc(d); }}>×</button>
          </div>
        ))}
        {!docs.length && <span className="vt-brand">Vettore</span>}
      </div>
  );

  const viewBar = (
      <div className="vt-viewbar" style={{ height: VIEWBAR_HEIGHT }}>
        <ViewTabs view={activeDoc?.view ?? null} onSelect={selectView} />
        <span className="vt-viewbar-end">
        {activeDoc && (
          <button className="vt-command-search" data-testid="command-search" onClick={openCommandSearch}
                  title="Find any menu command by name">
            <svg viewBox="0 0 24 24" width="14" height="14" aria-hidden="true" fill="none" stroke="currentColor"
                 strokeWidth={2.2} strokeLinecap="round"><circle cx="11" cy="11" r="6" /><path d="m20 20-4.5-4.5" /></svg>
            Search commands
            <span className="vt-kbd">Ctrl+/</span>
          </button>
        )}
        {activeDoc && (
          <label className="vt-enzyme-set">
            Enzymes:&nbsp;
            <select
              data-testid="enzyme-set"
              value={activeDoc.enzymeSet}
              onChange={(e) => useEnzymeSet(e.target.value as EnzymeSetId)}
            >
              {ENZYME_SETS.map((set) => (
                <option key={set.id} value={set.id}>{set.label}</option>
              ))}
            </select>
          </label>
        )}
        </span>
      </div>
  );

  return (
    <div className={`vt-shell${busy ? " vt-shell-busy" : ""}`} aria-busy={busy > 0}
         data-overlay-view={activeDoc && OVERLAY_VIEWS.includes(activeDoc.view) ? activeDoc.view : undefined}
         onDragOver={(e) => e.preventDefault()} onDropCapture={onDrop}>
      <input
        ref={fileInput}
        type="file"
        multiple
        hidden
        data-testid="file-input"
        accept={ACCEPT}
        onChange={(e) => openBrowserFiles(e.target.files)}
      />
      <div className="vt-editor" style={{ height: editorHeight }}>
        {activeDoc ? (
          <>
            <EditorSlot editorName={activeDoc.editorName}>
              {docTabs}
              {viewBar}
            </EditorSlot>
            {activeDoc.view === "history" && (
              <EditorSlot editorName={activeDoc.editorName} placement="overlay">
                <HistoryView
                  doc={activeDoc}
                  onReopen={(data, from) => openDocument({ ...data, name: `${data.name} (from History)` }, "Reopened", from)}
                />
              </EditorSlot>
            )}
            {activeDoc.view === "lineage" && (
              <EditorSlot editorName={activeDoc.editorName} placement="overlay">
                <LineageView
                  doc={activeDoc}
                  data={editorState(activeDoc.editorName)?.sequenceData as SequenceData}
                  onReopen={(data, from) => openDocument({ ...data, name: `${data.name} (from the Lineage)` }, "Reopened", from)}
                />
              </EditorSlot>
            )}
            {activeDoc.view === "enzymes" && (
              <EditorSlot editorName={activeDoc.editorName} placement="overlay">
                <EnzymesView editorName={activeDoc.editorName} set={activeDoc.enzymeSet} />
              </EditorSlot>
            )}
            <Editor
              key={activeDoc.editorName}
              editorName={activeDoc.editorName}
              height={editorHeight}
              showMenuBar
              hideSingleImport
              ToolBarProps={{ toolList: EDITOR_TOOLS }}
              rightClickOverrides={contextMenus}
              allowPanelTabDraggable={false}
              menuFilter={menuFilter}
              onSave={onSave}
              onSaveAs={(opts: object) => onSave({ ...opts, isSaveAs: true })}
              alwaysAllowSave
              hideStatusBar
              additionalEnzymes={ENZYMES}
              onCreateNewFromSubsequence={(part: SequenceData) => {
                const layer = editorState(activeDoc.editorName)?.selectionLayer;
                const range = layer && layer.start >= 0 ? `${layer.start + 1}–${layer.end + 1}` : "";
                openDocument({ ...part, name: `${activeDoc.name} ${range}`.trim(), circular: false },
                  "New file from selection", `From “${activeDoc.name}”${range ? `, bases ${range}` : ""}.`);
              }}
            />
          </>
        ) : (
          <>
          {docTabs}
          <Welcome recent={recent} samples={samples} onOpen={openFiles} onNew={() => setNewOpen(true)}
                   onRecent={openPath} onPaste={newFromClipboard} onSample={openSample}
                   onNcbi={allowNcbi ? () => setNcbiOpen(true) : undefined} />
          </>
        )}
      </div>
      <div className="vt-status-bar" style={{ height: STATUS_HEIGHT }}>
        {activeDoc && <StatusLine editorName={activeDoc.editorName} />}
        {activeDoc && (
          <span className="vt-status-set" title="Enzyme set shown on the map">
            {ENZYME_SETS.find((e) => e.id === activeDoc.enzymeSet)?.label}
          </span>
        )}
      </div>
      <NoticeStack notices={notices} onDismiss={dismiss} onDismissAll={() => setNotices([])} />
      {/* Remounted on every open so the form never keeps the previous file's name or topology. */}
      {newOpen && <NewSequenceDialog isOpen onClose={() => setNewOpen(false)} onCreate={createNew} />}
      {paste && (
        <PasteDialog
          initialText={paste.text}
          reason={paste.reason}
          onClose={() => setPaste(null)}
          onOpen={(result) => {
            setPaste(null);
            addResult(result, null);
          }}
        />
      )}
      {ncbiOpen && (
        <NcbiDialog
          onClose={() => setNcbiOpen(false)}
          onOpen={(result, accession) => {
            setNcbiOpen(false);
            addResult(result, `${accession}.gb`, accession);
          }}
        />
      )}
      {copyText && <CopyTextDialog title={copyText.title} text={copyText.text} onClose={() => setCopyText(null)} />}
      {saveCopy?.doc.source && (
        <SaveCopyDialog
          name={saveCopy.doc.name}
          source={saveCopy.doc.source}
          onCancel={() => {
            saveCopy.resolve(false);
            setSaveCopy(null);
          }}
          onConfirm={() => {
            saveCopy.resolve(true);
            setSaveCopy(null);
          }}
        />
      )}
      {unsaved && (
        <UnsavedDialog
          name={unsaved.doc.name}
          neverSaved={unsaved.doc.neverSaved}
          onChoose={(choice) => {
            unsaved.resolve(choice);
            setUnsaved(null);
          }}
        />
      )}
      {quit && (
        <QuitDialog
          docs={quit.docs}
          saving={quit.saving}
          onSaveAll={saveAllAndQuit}
          onDiscard={() => {
            endQuit();
            closeWindow();
          }}
          onCancel={endQuit}
        />
      )}
      {detectOpen && activeDoc && (
        <DetectFeaturesDialog
          doc={openDocs.find((d) => d.editorName === activeDoc.editorName)!}
          onClose={() => {
            setDetectOpen(false);
            logHistory(activeDoc.editorName, "Detected common features");
          }}
        />
      )}
      {sangerOpen && (
        <SangerDialog active={openDocs.find((d) => d.editorName === active) ?? null}
                      onClose={() => setSangerOpen(false)} openDocument={openDocument} />
      )}
      {gelOpen && (
        <GelDialog docs={openDocs} active={openDocs.find((d) => d.editorName === active) ?? null}
                   onClose={() => setGelOpen(false)} />
      )}
      {toolId && (() => {
        const tool = toolById(toolId);
        if (!tool) return null;
        const { Component } = tool;
        return (
          <Component
            docs={openDocs}
            active={openDocs.find((d) => d.editorName === active) ?? null}
            onClose={() => { setToolId(null); setLibraryVersion((v) => v + 1); }}
            openDocument={openDocument}
            logHistory={logHistory}
          />
        );
      })()}
      {cloning && (
        <CloningDialog
          action={cloning}
          docs={openDocs}
          active={openDocs.find((d) => d.editorName === active) ?? null}
          onClose={() => setCloning(null)}
          onCreate={createProduct}
        />
      )}
    </div>
  );
}
