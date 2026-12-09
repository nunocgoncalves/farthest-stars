// End-to-end checks of what a visitor does: the hub, and each photograph's explorer.
// Photographs and objects are read from the catalogue, so a new photograph is covered without editing this file.
import { test, expect } from '@playwright/test';
import { objects, photos } from '../public/assets/catalog.js';

const entries = Object.entries(photos);

// Any page error, console error or failed request fails the test that caused it.
let problems;
test.beforeEach(({ page }) => {
  problems = [];
  page.on('pageerror', e => problems.push(String(e)));
  page.on('console', m => { if (m.type() === 'error') problems.push(m.text()); });
  page.on('response', r => { if (r.status() >= 400) problems.push(`${r.status()} ${r.url()}`); });
});
test.afterEach(() => { expect(problems).toEqual([]); });

/** What the page shows as selected, in each of the places that show it. */
const selection = page => page.evaluate(() => ({
  address: location.hash,
  marker: document.querySelector('.spot.on')?.dataset.id ?? null,
  row: document.querySelector('#objects tr.on')?.dataset.id ?? null,
  card: document.querySelector('.card').hidden ? null : document.querySelector('.card h2').textContent,
}));
const selected = id => ({ address: `#${id}`, marker: id, row: id, card: objects[id].name });
const nothing = { address: '', marker: null, row: null, card: null };

/** Waits for a flight to end. The photo is marked busy while it flies; watching for it to stop moving is not enough,
    because mid-flight it holds still for a moment at its widest view. */
const settle = page => expect(page.locator('.stage')).not.toHaveAttribute('aria-busy', 'true', { timeout: 8000 });

/** Whether the selected marker ended up where it can be seen: inside the photo's frame and not behind the details card. */
const markerPlacement = page => page.evaluate(() => {
  const box = sel => document.querySelector(sel).getBoundingClientRect();
  const m = box('.spot.on'), within = r => m.left > r.left && m.left < r.right && m.top > r.top && m.top < r.bottom;
  return { inFrame: within(box('.stage')), behindCard: within(box('.card')) };
});
const visible = { inFrame: true, behindCard: false };

/** The first tour stop whose marker can be clicked in the opening view (some sit outside it or under a control). */
const clickableStop = (page, photo) => page.evaluate(ids => ids.find(id => {
  const spot = document.querySelector(`.spot[data-id="${id}"]`), { left, top } = spot.getBoundingClientRect();
  return spot.contains(document.elementFromPoint(left, top));
}), photo.tour);

const overlaps = (page, a, b) => page.evaluate(([a, b]) => {
  const p = document.querySelector(a).getBoundingClientRect(), q = document.querySelector(b).getBoundingClientRect();
  return !(p.right <= q.left || q.right <= p.left || p.bottom <= q.top || q.bottom <= p.top);
}, [a, b]);

const fitsScreenWidth = page => page.evaluate(() => document.documentElement.scrollWidth <= innerWidth);

// A time-lapse (an .entry.film on the hub) has its own page with a film instead of the explorer, and nothing in the catalogue.
test('the hub lists every photograph, newest first, with how many objects it marks, and each entry opens its page', async ({ page }) => {
  await page.goto('/');
  const numbers = await page.locator('.entry .side b').evaluateAll(bs => bs.map(b => Number(b.textContent.replace('No. ', ''))));
  expect(numbers).toEqual([...numbers].sort((a, b) => b - a));
  const listed = await page.locator('.entry:not(.film) h2 a').evaluateAll(links => links.map(a => a.getAttribute('href')));
  expect(listed).toEqual([...entries].sort((a, b) => b[1].no - a[1].no).map(([slug]) => `/${slug}/`));
  const marked = await page.locator('.entry:not(.film)').evaluateAll(list => list.map(entry => [
    entry.querySelector('h2 a').getAttribute('href'),
    [...entry.querySelectorAll('.spec div')].find(row => row.querySelector('dt').textContent === 'Marked')?.querySelector('dd').textContent,
  ]));
  expect(Object.fromEntries(marked)).toEqual(Object.fromEntries(entries.map(([slug, photo]) => [`/${slug}/`, `${Object.keys(photo.spots).length} objects`])));
  expect(await fitsScreenWidth(page)).toBe(true);
  for (const [slug, photo] of entries) {
    await page.goto('/');
    await page.locator(`.entry h2 a[href="/${slug}/"]`).click();
    await expect(page.locator('h1')).toHaveText(photo.title);
  }
});

test('each time-lapse on the hub opens its page, where the film plays and every version of it is served', async ({ page, request }) => {
  await page.goto('/');
  const films = await page.locator('.entry.film h2 a').evaluateAll(links => links.map(a => [a.getAttribute('href'), a.textContent]));
  expect(films.length).toBeGreaterThan(0);
  for (const [href, title] of films) {
    await page.goto('/');
    await page.locator(`.entry.film h2 a[href="${href}"]`).click();
    await expect(page.locator('h1')).toHaveText(title);
    const film = page.locator('video.film');
    await expect.poll(() => film.evaluate(v => !v.error && v.readyState >= 2 && v.currentTime > 0), { timeout: 8000 }).toBe(true);
    for (const src of await film.locator('source').evaluateAll(ss => ss.map(s => s.getAttribute('src')))) {
      expect((await request.get(src)).status()).toBe(200);
    }
    expect(await fitsScreenWidth(page)).toBe(true);
  }
});

for (const [slug, photo] of entries) {
  const ids = Object.keys(photo.spots), url = `/${slug}/`;

  test.describe(photo.title, () => {
    test('marks every catalogued object, in the photo and in the table', async ({ page }) => {
      await page.goto(url);
      const marked = await page.locator('.spot').evaluateAll(spots => spots.map(s => s.dataset.id));
      expect(marked.sort()).toEqual([...ids].sort());
      const rows = await page.locator('#objects tbody tr').evaluateAll(trs => trs.map(tr => [tr.dataset.id, tr.querySelector('th').textContent]));
      expect(Object.fromEntries(rows)).toEqual(Object.fromEntries(ids.map(id => [id, objects[id].name])));
      expect(await fitsScreenWidth(page)).toBe(true);
    });

    test('in the opening view no label is covered by another label, a marker or a control', async ({ page }) => {
      await page.goto(url);
      await page.evaluate(() => document.fonts.ready);
      await page.evaluate(() => Promise.all(document.getAnimations().map(a => a.finished))); // faint markers shrink into place
      const covered = await page.evaluate(() => {
        const box = el => el.getBoundingClientRect();
        const hit = (a, b) => !(a.right <= b.left || b.right <= a.left || a.bottom <= b.top || b.bottom <= a.top);
        // A crosshair is a plus: only its two strokes cover anything, not the square around them.
        const strokes = spot => {
          const r = box(spot.querySelector('svg')), x = (r.left + r.right) / 2, y = (r.top + r.bottom) / 2;
          return [{ left: r.left, right: r.right, top: y - 1, bottom: y + 1 }, { left: x - 1, right: x + 1, top: r.top, bottom: r.bottom }];
        };
        const stage = box(document.querySelector('.stage')), spots = [...document.querySelectorAll('.spot')];
        const shown = spots.filter(s => !s.classList.contains('quiet') && hit(box(s.querySelector('.tag')), stage));
        const controls = [...document.querySelectorAll('.hud-top .btn, .zoom, .readout')];
        return shown.flatMap(s => {
          const tag = box(s.querySelector('.tag'));
          return [
            ...shown.filter(o => o !== s && hit(tag, box(o.querySelector('.tag')))).map(o => `${s.dataset.id} and ${o.dataset.id} labels`),
            ...spots.filter(o => o !== s && strokes(o).some(stroke => hit(tag, stroke))).map(o => `${s.dataset.id} label on ${o.dataset.id} marker`),
            ...controls.filter(c => hit(tag, box(c))).map(c => `${s.dataset.id} label under ${c.id || c.className}`),
          ];
        });
      });
      expect(covered).toEqual([]);
    });

    test('selecting a marker shows its details, table row and address; closing clears them', async ({ page }) => {
      await page.goto(url);
      const id = await clickableStop(page, photo);
      await page.locator(`.spot[data-id="${id}"] button`).click();
      expect(await selection(page)).toEqual(selected(id));
      await settle(page);
      expect(await markerPlacement(page)).toEqual(visible);
      await page.locator('.card-close').click();
      expect(await selection(page)).toEqual(nothing);
    });

    test('a link to an object opens the page on it', async ({ page }) => {
      for (const id of [photo.tour[0], photo.tour.at(-1)]) {
        await page.goto('about:blank'); // a fresh load each time, not a change of anchor on an open page
        await page.goto(`${url}#${id}`);
        await settle(page);
        expect(await selection(page)).toEqual(selected(id));
        expect(await markerPlacement(page)).toEqual(visible);
      }
    });

    test('changing the anchor on an open page moves to that object', async ({ page }) => {
      await page.goto(url);
      await page.evaluate(id => { location.hash = id; }, ids[0]);
      await expect.poll(() => selection(page)).toEqual(selected(ids[0]));
    });

    test('an anchor that is not an object is left alone', async ({ page }) => {
      await page.goto(`${url}#objects`);
      expect(await selection(page)).toEqual({ ...nothing, address: '#objects' });
    });

    test('a name in the table finds the object in the photo', async ({ page }) => {
      await page.goto(url);
      const row = page.locator('#objects tbody tr').last(), id = await row.getAttribute('data-id');
      await row.locator('a').click();
      expect(await selection(page)).toEqual(selected(id));
      await expect(page.locator('.spot.on')).toBeInViewport();
      await settle(page);
      expect(await markerPlacement(page)).toEqual(visible);
    });

    test('Copy link copies the address of the selected object', async ({ page }) => {
      await page.goto(`${url}#${ids[0]}`);
      const button = page.locator('.card [data-share]');
      test.skip(await button.textContent() !== 'Copy link', 'this device offers its share sheet instead');
      await button.click();
      await expect(button).toHaveText('Link copied');
      expect(await page.evaluate(() => navigator.clipboard.readText())).toBe(new URL(`${url}#${ids[0]}`, page.url()).href);
    });

    test('the tour opens its first stop and leaves the address alone', async ({ page }) => {
      await page.goto(url);
      await page.locator('#t-tour').click();
      await expect.poll(() => selection(page), { timeout: 8000 }).toEqual({ ...selected(photo.tour[0]), address: '' });
      await page.locator('#t-tour').click();
      await expect(page.locator('#t-tour')).toHaveText('Tour');
    });

    test('the comparison loads when reached, and its divider follows a click', async ({ page }) => {
      await page.goto(url);
      const pictures = page.locator('#compare img');
      expect(await pictures.evaluateAll(imgs => imgs.map(i => i.hasAttribute('src')))).toEqual([false, false]);
      await page.locator('#compare').scrollIntoViewIfNeeded();
      await expect.poll(() => pictures.evaluateAll(imgs => imgs.every(i => i.complete && i.naturalWidth > 0))).toBe(true);
      const box = await page.locator('#compare').boundingBox();
      await page.mouse.click(box.x + box.width * 0.25, box.y + box.height / 2);
      const position = await page.locator('#compare').evaluate(el => parseFloat(el.style.getPropertyValue('--pos')));
      expect(position).toBeCloseTo(25, 0);
    });

    test('the details card stays clear of the controls on a short desktop window', async ({ page, isMobile }) => {
      test.skip(isMobile, 'on a phone the card sits below the photo');
      await page.setViewportSize({ width: 1100, height: 620 });
      const longest = ids.reduce((a, b) => objects[a].fact.length >= objects[b].fact.length ? a : b);
      await page.goto(`${url}#${longest}`);
      await settle(page);
      expect(await overlaps(page, '.card', '.zoom')).toBe(false);
      expect(await overlaps(page, '.card', '.hud-top')).toBe(false);
    });
  });
}
