// The layer of checked stars on each photograph's page, read from public/assets/stars/<slug>.json (written by analysis/).
// Stars are placed like markers, from sky coordinates and the photograph's plate solution, so these tests use the same maths.
import { test, expect } from '@playwright/test';
import { readFileSync } from 'node:fs';
import { photos } from '../public/assets/catalog.js';
import { inFrame, toPicture } from '../public/assets/wcs.js';

const entries = Object.entries(photos);
const starFile = slug => JSON.parse(readFileSync(new URL(`../public/assets/stars/${slug}.json`, import.meta.url), 'utf8'));

/** A number as the page's Checked section writes it. analysis/build_site_data.py formats them the same way. */
const format = (key, value) => key.endsWith('_rate') ? `${(value * 100).toFixed(2)}%` : Number.isInteger(value) ? value.toLocaleString('en-US') : String(value);
const summaryValue = (summary, key) => {
  const [kind, name, field] = key.split(':'); // pm:<star>:<field> is a star in the proper-motion list
  return kind === 'pm' ? summary.proper_motion.find(p => p.name === name)?.[field] : summary[key];
};

let problems;
test.beforeEach(({ page }) => {
  problems = [];
  page.on('pageerror', e => problems.push(String(e)));
  page.on('console', m => { if (m.type() === 'error') problems.push(m.text()); });
  page.on('response', r => { if (r.status() >= 400) problems.push(`${r.status()} ${r.url()}`); });
});
test.afterEach(() => { expect(problems).toEqual([]); });

for (const [slug, photo] of entries) {
  const field = starFile(slug), col = Object.fromEntries(field.cols.map((name, i) => [name, i]));
  const at = field.rows.map(row => toPicture(photo.solution, row[col.ra], row[col.dec]));

  test.describe(photo.title, () => {
    test('every checked star falls inside the frame, and the file says how many there are', () => {
      expect(field.rows.length).toBe(field.summary.shown);
      expect(field.rows.length).toBeGreaterThan(500);
      at.forEach((p, i) => expect(inFrame(p), field.rows[i][col.name]).toBe(true));
    });

    test('the numbers in the Checked section are the ones in the star file', async ({ page }) => {
      await page.goto(`/${slug}/`);
      const shown = await page.locator('#checked [data-summary]').evaluateAll(els => els.map(e => [e.dataset.summary, e.textContent]));
      expect(shown.length).toBeGreaterThan(5);
      for (const [key, text] of shown) {
        const value = summaryValue(field.summary, key);
        expect(value, `${key} is in the star file`).not.toBeUndefined();
        expect(text, key).toBe(format(key, value));
      }
    });

    test('the Stars button shows the checked stars, and selecting one says how it was checked', async ({ page }) => {
      await page.goto(`/${slug}/`);
      const stars = page.locator('#t-stars');
      await expect(stars).toHaveAttribute('aria-pressed', 'false');
      await expect(page.locator('.dots')).toBeHidden();
      const fetched = page.waitForResponse(r => r.url().includes(`/assets/stars/${slug}.json`));
      await stars.click();
      await fetched;
      await expect(stars).toHaveAttribute('aria-pressed', 'true');
      await expect(page.locator('.dots')).toBeVisible();

      // The brightest checked star in the opening view that is clear of the markers and controls. A tap picks the nearest star,
      // so a tap right on it picks it unless another star is drawn within a couple of pixels.
      const view = await page.evaluate(() => {
        const box = el => { const r = el.getBoundingClientRect(); return { left: r.left, top: r.top, right: r.right, bottom: r.bottom, width: r.width, height: r.height }; };
        return { world: box(document.querySelector('.world')), stage: box(document.querySelector('.stage')),
                 avoid: [...document.querySelectorAll('.spot button, .spot .tag, .hud > *, .hint')].map(box).filter(b => b.width) };
      });
      const screen = at.map(([fx, fy]) => [view.world.left + fx * view.world.width, view.world.top + fy * view.world.height]);
      const clear = (x, y) => x > view.stage.left + 30 && x < view.stage.right - 30 && y > view.stage.top + 70 && y < view.stage.bottom - 90 &&
        !view.avoid.some(b => x > b.left - 30 && x < b.right + 30 && y > b.top - 30 && y < b.bottom + 30);
      const pick = field.rows.map((row, i) => i).filter(i => clear(...screen[i]) &&
        screen.every(([x, y], j) => j === i || Math.hypot(x - screen[i][0], y - screen[i][1]) > 3))
        .sort((i, j) => field.rows[i][col.v] - field.rows[j][col.v])[0];
      expect(pick, 'a checked star to select').not.toBeUndefined();
      const row = field.rows[pick], name = field.researched[pick]?.name ?? row[col.name];

      await page.mouse.click(...screen[pick]);
      await expect(page.locator('.card h2')).toHaveText(name);
      await expect(page.locator('.card')).toContainText(`Found ${row[col.offset_px].toFixed(1)} px from its catalogue position`);
      expect(await page.evaluate(() => location.hash)).toBe(''); // a star is not one of the marked objects
      await page.locator('.card-close').click();
      await expect(page.locator('.card')).toBeHidden();

      await stars.click();
      await expect(stars).toHaveAttribute('aria-pressed', 'false');
      await expect(page.locator('.dots')).toBeHidden();
    });

    test('opening a marked object still works with the stars shown', async ({ page }) => {
      const id = photo.tour[0];
      await page.goto(`/${slug}/`);
      await page.locator('#t-stars').click();
      await expect(page.locator('.dots')).toBeVisible();
      await page.locator(`#objects tr[data-id="${id}"] a`).click();
      await expect(page.locator('.spot.on')).toHaveAttribute('data-id', id);
      await expect(page).toHaveURL(new RegExp(`#${id}$`));
    });
  });
}
