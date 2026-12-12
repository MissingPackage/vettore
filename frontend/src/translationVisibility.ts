// The amino acids drawn under the DNA (View → Translations, and its "CDS Feature Translations"
// item) are a way of looking at sequences, not a property of one file: whoever hides them wants
// them hidden in the next file too. The editor keeps that choice per document and forgets it,
// so every newly opened file showed them again. Here the last choice is kept in the preferences
// and applied to every open document and to every document opened later.
// Display only: annotations, the sequence and saved files are never touched.
import { actions } from "@teselagen/ove";
import { store } from "./store";
import { loadPreferences, onPreferencesChange, savePreferences, type Preferences } from "./preferences";

/** The editor's visibility switches that draw amino acids, and the preference that keeps each. */
const SWITCHES = {
  translations: "showTranslations",
  cdsFeatureTranslations: "showCdsFeatureTranslations",
} as const satisfies Record<string, keyof Preferences>;

type Switch = keyof typeof SWITCHES;
export type Shown = Record<Switch, boolean>;

const NAMES = Object.keys(SWITCHES) as Switch[];

/** Documents followed, with the switches as last seen (or last set) in each. */
const followed = new Map<string, Shown>();
/** True while this module itself changes the editors: those changes are not the user's choice. */
let applying = false;
/** The choice as last made in this session. Kept here as well as in the preferences, so that a
 * storage that cannot be written still gives documents opened later the choice just made. */
let current: Shown | null = null;

function visibilityOf(editorName: string): Record<string, unknown> | undefined {
  const editors = (store.getState() as { VectorEditor: Record<string, any> }).VectorEditor;
  return editors[editorName]?.annotationVisibility;
}

function read(editorName: string): Shown | null {
  const visibility = visibilityOf(editorName);
  if (!visibility) return null;
  return Object.fromEntries(NAMES.map((n) => [n, visibility[n] !== false])) as Shown;
}

export function shownFrom(prefs: Preferences): Shown {
  return Object.fromEntries(NAMES.map((n) => [n, prefs[SWITCHES[n]]])) as Shown;
}

const same = (a: Shown, b: Shown) => NAMES.every((n) => a[n] === b[n]);

function apply(editorName: string, shown: Shown) {
  const now = read(editorName);
  applying = true;
  try {
    for (const name of NAMES) {
      if (now?.[name] === shown[name]) continue;
      const action = shown[name] ? actions.annotationVisibilityShow : actions.annotationVisibilityHide;
      store.dispatch(action(name, { editorName }));
    }
  } finally {
    applying = false;
  }
  followed.set(editorName, read(editorName) ?? shown);
}

/** A document was just created: show or hide its amino acids as the user last chose. */
export function followDocument(editorName: string) {
  apply(editorName, current ?? shownFrom(loadPreferences()));
}

/** A document was closed: stop following its editor. */
export function forgetDocument(editorName: string) {
  followed.delete(editorName);
}

// A switch turned in any document (menu, toolbar, right click, Show All / Hide All) becomes the
// preference; the preference listener below then brings the other documents in line.
store.subscribe(() => {
  if (applying) return;
  for (const [editorName, seen] of followed) {
    const now = read(editorName);
    if (!now || same(now, seen)) continue;
    followed.set(editorName, now);
    savePreferences(Object.fromEntries(NAMES.map((n) => [SWITCHES[n], now[n]])) as Partial<Preferences>);
    return;
  }
});

// The preference changed (above, or Restore Defaults in Preferences): every open document follows.
onPreferencesChange((prefs) => {
  const shown = shownFrom(prefs);
  current = shown;
  for (const [editorName, seen] of followed) {
    if (!same(seen, shown)) apply(editorName, shown);
  }
});
