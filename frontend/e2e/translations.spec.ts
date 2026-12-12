import { expect, test, type Page } from "@playwright/test";
import path from "node:path";
import { TOKEN } from "../playwright.config";

// Hiding the amino acids (View → Translations) is a way of looking at sequences, not a property
// of one file: the choice holds in every open document, in the next one opened, and after a
// restart, until it is turned back on. It never touches the document itself.

const data = (name: string) => path.resolve(import.meta.dirname, "../../tests/data", name);

/** Amino-acid rows drawn in the Sequence view of the active document. */
const aminoAcids = (page: Page) => page.locator(".veRowView .veRowViewTranslationsContainer");

async function openInSequenceView(page: Page, file: string, tabs: number) {
  await page.getByTestId("file-input").setInputFiles(data(file));
  await expect(page.locator(".vt-doctab")).toHaveCount(tabs);
  await page.getByTestId("view-sequence").click();
  await expect(page.locator(".veRowView")).toBeVisible();
}

const viewMenuItem = (page: Page, label: RegExp) =>
  page.locator(".bp3-popover .bp3-menu-item", { hasText: label }).first();

/** View → Translations: a click on the item itself turns every amino acid on or off. */
async function toggleTranslations(page: Page) {
  await page.locator(".tg-menu-bar").getByText("View", { exact: true }).click();
  await viewMenuItem(page, /^Translations/).click();
  await page.keyboard.press("Escape");
}

/** View → Translations → CDS Feature Translations. */
async function toggleCdsTranslations(page: Page) {
  await page.locator(".tg-menu-bar").getByText("View", { exact: true }).click();
  await viewMenuItem(page, /^Translations/).hover();
  await viewMenuItem(page, /^CDS Feature Translations/).click();
  await page.keyboard.press("Escape");
}

test("hiding the amino acids holds in every document and after a restart", async ({ page }) => {
  await page.goto(`/?token=${TOKEN}`);
  await openInSequenceView(page, "pFA-KanMX4.dna", 1);
  await expect(aminoAcids(page).first()).toBeVisible();

  await toggleTranslations(page);
  await expect(aminoAcids(page)).toHaveCount(0);
  // Display only: the document has nothing new to save.
  await expect(page.locator(".vt-doctab.active")).not.toContainText("•");
  await expect(page.locator(".vt-doctab.active")).not.toHaveAttribute("data-unsaved", "true");

  // A document opened afterwards starts with them hidden too.
  await openInSequenceView(page, "pFA-KanMX4.dna", 2);
  await expect(page.locator(".veRowView")).toContainText("kanMX");
  await expect(aminoAcids(page)).toHaveCount(0);

  // Turned back on in the second document, they come back in the first as well.
  await toggleTranslations(page);
  await expect(aminoAcids(page).first()).toBeVisible();
  await page.locator(".vt-doctab").first().click();
  await page.getByTestId("view-sequence").click();
  await expect(aminoAcids(page).first()).toBeVisible();

  // Off again, then the window is reopened: still off.
  await toggleTranslations(page);
  await expect(aminoAcids(page)).toHaveCount(0);
  await page.reload();
  await openInSequenceView(page, "pFA-KanMX4.dna", 1);
  await expect(page.locator(".veRowView")).toContainText("kanMX");
  await expect(aminoAcids(page)).toHaveCount(0);

  // Preferences → Restore Defaults shows them again, in every document already open.
  await openInSequenceView(page, "pFA-KanMX4.dna", 2);
  await expect(page.locator(".veRowView")).toContainText("kanMX");
  await expect(aminoAcids(page)).toHaveCount(0);
  await page.locator(".tg-menu-bar").getByText("File", { exact: true }).click();
  await page.locator(".bp3-popover .bp3-menu").getByText("Preferences…", { exact: true }).click();
  await page.getByTestId("pref-reset").click();
  await page.getByTestId("pref-close").click();
  await page.getByTestId("view-sequence").click();
  await expect(aminoAcids(page).first()).toBeVisible();
  await page.locator(".vt-doctab").first().click();
  await page.getByTestId("view-sequence").click();
  await expect(aminoAcids(page).first()).toBeVisible();
});

test("hiding only the CDS translations is remembered on its own", async ({ page }) => {
  await page.goto(`/?token=${TOKEN}`);
  await openInSequenceView(page, "pFA-KanMX4.dna", 1);
  await expect(aminoAcids(page).first()).toBeVisible();

  await openInSequenceView(page, "pFA-KanMX4.dna", 2);
  await toggleCdsTranslations(page);
  await expect(aminoAcids(page)).toHaveCount(0);
  // The other open document follows.
  await page.locator(".vt-doctab").first().click();
  await page.getByTestId("view-sequence").click();
  await expect(page.locator(".veRowView")).toContainText("kanMX");
  await expect(aminoAcids(page)).toHaveCount(0);

  await page.reload();
  await openInSequenceView(page, "pFA-KanMX4.dna", 1);
  await expect(page.locator(".veRowView")).toContainText("kanMX");
  await expect(aminoAcids(page)).toHaveCount(0);
  // Translations as a whole are still on: only the CDS item was turned off.
  const kept = await page.evaluate(() => JSON.parse(localStorage.getItem("vettore-preferences") ?? "{}"));
  expect(kept).toMatchObject({ showTranslations: true, showCdsFeatureTranslations: false });

  await toggleCdsTranslations(page);
  await expect(aminoAcids(page).first()).toBeVisible();
});
