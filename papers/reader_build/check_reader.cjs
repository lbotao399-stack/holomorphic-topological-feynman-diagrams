// Headless check of a served reader: every page renders, no KaTeX errors, local links mount their
// targets, figures load. Read-only: PUT /api/document is blocked and counted; playback is disabled.
//   node check_reader.cjs http://127.0.0.1:PORT DOCUMENT.json REPORT.json [SCREENSHOT_DIR]
const fs = require('node:fs'), path = require('node:path'), {execFileSync} = require('node:child_process');
const {chromium} = require('playwright');
const [base, docPath, reportPath, shotDir] = process.argv.slice(2);
const doc = JSON.parse(fs.readFileSync(docPath, 'utf8'));
const blocks = (doc.document || doc).blocks;
const ids = new Set(blocks.map(b => b.id));
const report = {base, pages: [], links: {clicked: [], hashTargets: {checked: 0, failed: []}, external: 0},
  pageErrors: [], consoleErrors: [], blockedWrites: 0, peakTreeRSSMB: 0};

let lastParts = [];
function treeRSS() {
  try {
    const rows = execFileSync('ps', ['-A', '-o', 'pid=,ppid=,rss=']).toString().trim().split('\n')
      .map(l => l.trim().split(/\s+/).map(Number));
    const kids = new Map();
    for (const [pid, ppid] of rows) { if (!kids.has(ppid)) kids.set(ppid, []); kids.get(ppid).push(pid); }
    const rss = new Map(rows.map(([pid, , r]) => [pid, r]));
    let total = 0; const stack = [process.pid]; const parts = [];
    while (stack.length) { const p = stack.pop(); total += rss.get(p) || 0; parts.push([p, Math.round((rss.get(p) || 0) / 1024)]); for (const k of kids.get(p) || []) stack.push(k); }
    lastParts = parts.sort((a, b) => b[1] - a[1]).slice(0, 6);
    return total / 1024;
  } catch (_e) { return 0; }
}
// Hard memory guard: the whole tree (node + Chrome) is sampled every 500 ms; above LIMIT the browser is closed and the
// run is reported as failed.  RSS sums count shared pages several times, so the guard errs on the safe side.
const LIMIT_MB = Number(process.env.CHECK_LIMIT_MB || 1450);
let guardBrowser = null;
report.memoryLimitMB = LIMIT_MB; report.memoryGuardTripped = false;
function sample() {
  const now = Math.round(treeRSS());
  if (now > report.peakTreeRSSMB) { report.peakTreeRSSMB = now; report.peakBreakdownMB = lastParts; }
  if (now > LIMIT_MB && !report.memoryGuardTripped) {
    report.memoryGuardTripped = true;
    if (guardBrowser) guardBrowser.close().catch(() => {});
  }
}
const sampler = setInterval(sample, 500);

(async () => {
  const launchOptions = {executablePath: '/Applications/Google Chrome.app/Contents/MacOS/Google Chrome', headless: true,
    args: ['--disable-gpu', '--disable-extensions', '--renderer-process-limit=1', '--disable-site-isolation-trials',
      '--in-process-gpu', '--mute-audio', '--enable-features=NetworkServiceInProcess2',
      '--disable-features=site-per-process,IsolateOrigins,Translate,MediaRouter,OptimizationHints,AudioServiceOutOfProcess',
      '--disable-background-networking', '--disable-component-update', '--js-flags=--max-old-space-size=384']};
  let browser = null, context = null;
  // A fresh browser per reader page (and per batch of link targets): memory is returned to the system between pages,
  // so the peak is bounded by one page rather than accumulated over the run.
  async function relaunch() {
    if (browser) await browser.close().catch(() => {});
    browser = await chromium.launch(launchOptions); guardBrowser = browser;
    context = await browser.newContext({viewport: {width: 1280, height: 900}});
    await context.addInitScript(() => {
      window.BroadcastChannel = class { postMessage() {} close() {} };
      window.openedLinks = []; window.open = (href) => { window.openedLinks.push(href); return null; };
      HTMLMediaElement.prototype.play = function () { return Promise.reject(Error('playback disabled in QA')); };
    });
    await context.route('**/api/document', route => {
      if (route.request().method() !== 'GET') { report.blockedWrites++; return route.fulfill({status: 409, json: {error: 'read-only QA'}}); }
      return route.continue();
    });
  }
  try {
    report.failedResponses = [];
    // A fresh tab per reader page (and per batch of link targets) keeps the renderer's memory bounded.
    let page = null;
    async function fresh(hash = '') {
      if (report.memoryGuardTripped) throw Error('memory guard tripped');
      await relaunch();
      page = await context.newPage();
      page.on('pageerror', e => report.pageErrors.push(e.message));
      page.on('console', m => { if (m.type() === 'error') report.consoleErrors.push(m.text().slice(0, 300)); });
      page.on('response', r => { if (r.status() >= 400) report.failedResponses.push(`${r.status()} ${r.url()}`); });
      await page.goto(base + '/app/index.html' + hash);
      await page.waitForSelector('[data-page-select] option', {state: 'attached', timeout: 30000});
      sample();
    }
    await fresh();
    const options = (await page.$$eval('[data-page-select]:first-of-type option', os => os.map(o => ({value: o.value, label: o.textContent}))))
      .filter((o, i, all) => all.findIndex(x => x.value === o.value) === i);
    report.pageCount = options.length;
    const seenBlocks = new Set();
    for (const opt of options) {
      await fresh();
      await page.selectOption('[data-page-select] >> nth=0', opt.value);
      await page.waitForTimeout(250);
      await page.waitForFunction(() => !document.querySelector('.loading'), null, {timeout: 20000}).catch(() => {});
      // let every image on the page finish
      await page.evaluate(async () => {
        const imgs = [...document.querySelectorAll('.paper img')];
        for (const img of imgs) { img.loading = 'eager'; img.scrollIntoView(); }
        await Promise.all(imgs.map(img => img.complete ? null : new Promise(r => { img.onload = img.onerror = r; setTimeout(r, 8000); })));
      });
      const info = await page.evaluate(() => {
        const q = s => [...document.querySelectorAll(s)];
        const blocksOnPage = q('.paper [data-block-id]').map(e => e.getAttribute('data-block-id'));
        const imgs = q('.paper img').map(i => ({src: i.getAttribute('src'), ok: i.complete && i.naturalWidth > 0, w: i.naturalWidth,
          shownWidth: Math.round(i.getBoundingClientRect().width)}));
        const rawDollar = q('.paper .block-content').filter(e => /(^|[^\\])\$[^$\s][^$]*\$/.test(e.innerText)).map(e => e.closest('[data-block-id]')?.getAttribute('data-block-id'));
        return {blocks: blocksOnPage.length, blockIds: blocksOnPage, katex: q('.paper .katex').length,
          mathErrors: q('.paper .math-error').map(e => ({block: e.closest('[data-block-id]')?.getAttribute('data-block-id'), title: e.title})),
          katexErrorNodes: q('.paper .katex-error').length, images: imgs, tables: q('.paper table').length,
          localLinks: q('.paper a[href^="#"]').map(a => a.getAttribute('href')),
          externalLinks: q('.paper a[href^="http"]').length, rawDollar,
          firstHeading: (q('.paper .type-heading .block-content')[0] || {}).innerText || ''};
      });
      info.blockIds.forEach(id => seenBlocks.add(id));
      const pageRow = {index: opt.value, label: opt.label, blocks: info.blocks, katex: info.katex, mathErrors: info.mathErrors,
        katexErrorNodes: info.katexErrorNodes, images: info.images.length, imagesBroken: info.images.filter(i => !i.ok),
        tables: info.tables, localLinks: info.localLinks.length, externalLinks: info.externalLinks, rawDollarBlocks: info.rawDollar,
        firstHeading: info.firstHeading.slice(0, 80)};
      report.links.external += info.externalLinks;
      if (shotDir) { fs.mkdirSync(shotDir, {recursive: true}); await page.screenshot({path: path.join(shotDir, `page-${opt.value}.png`), fullPage: false}); }
      // click up to three local links on this page whose targets lie on other pages, and one on the same page
      const hrefs = [...new Set(info.localLinks)];
      const pick = [...hrefs.filter(h => !info.blockIds.includes(decodeURIComponent(h.slice(1)))).slice(0, 3),
        ...hrefs.filter(h => info.blockIds.includes(decodeURIComponent(h.slice(1)))).slice(0, 1)];
      for (const href of pick) {
        const target = decodeURIComponent(href.slice(1));
        let ok = false, err = null;
        try {
          // every click starts from a fresh browser showing the source page
          await fresh();
          await page.selectOption('[data-page-select] >> nth=0', opt.value);
          await page.waitForTimeout(250);
          await page.waitForFunction(() => !document.querySelector('.loading'), null, {timeout: 20000}).catch(() => {});
          const a = page.locator(`.paper a[href="${href}"]`).first();
          await a.scrollIntoViewIfNeeded();
          await a.click({timeout: 5000});
          await page.waitForSelector(`[data-block-id="${target}"]`, {timeout: 8000});
          const hash = await page.evaluate(() => decodeURIComponent(location.hash.slice(1)));
          let visible = false;
          for (let k = 0; k < 40 && !visible; k++) {
            visible = await page.evaluate(t => { const r = document.querySelector(`[data-block-id="${t}"]`).getBoundingClientRect(); return r.bottom > 0 && r.top < innerHeight; }, target);
            if (!visible) await page.waitForTimeout(150);
          }
          ok = hash === target && visible;
          if (!ok) {
            const rect = await page.evaluate(t => { const r = document.querySelector(`[data-block-id="${t}"]`).getBoundingClientRect(); return {top: Math.round(r.top), bottom: Math.round(r.bottom), innerHeight, scrollY: Math.round(scrollY)}; }, target);
            err = `hash=${hash} visible=${visible} rect=${JSON.stringify(rect)}`;
          }
        } catch (e) { err = e.message.split('\n')[0]; }
        report.links.clicked.push({fromPage: opt.value, href, ok, err});
      }
      sample();
      report.pages.push(pageRow);
    }
    // every distinct local target: navigate by hash and require the block to mount
    const allTargets = new Set();
    for (const b of blocks) for (const src of [b.source || '', b.caption || ''])
      for (const m of src.matchAll(/href="#([^"]+)"/g)) allTargets.add(m[1]);
    let n = 0;
    for (const t of allTargets) {
      if (n++ % 6 === 0) await fresh();
      report.links.hashTargets.checked++;
      if (!ids.has(t)) { report.links.hashTargets.failed.push({target: t, reason: 'not a block id'}); continue; }
      await page.evaluate(t => { location.hash = '#' + encodeURIComponent(t); }, t);
      try { await page.waitForSelector(`[data-block-id="${t}"]`, {timeout: 6000}); }
      catch (_e) { report.links.hashTargets.failed.push({target: t, reason: 'did not mount'}); }
    }
    sample();
    report.blocksSeenOnPages = seenBlocks.size;
    report.blocksInDocument = ids.size;
    report.blocksNeverRendered = [...ids].filter(i => !seenBlocks.has(i)).slice(0, 30);
  } finally {
    clearInterval(sampler);
    if (browser) await browser.close().catch(() => {});
  }
  const p = report.pages;
  report.summary = {
    pages: p.length, blocksRendered: report.blocksSeenOnPages, blocksInDocument: report.blocksInDocument,
    katexNodes: p.reduce((a, r) => a + r.katex, 0), mathErrors: p.reduce((a, r) => a + r.mathErrors.length, 0),
    katexErrorNodes: p.reduce((a, r) => a + r.katexErrorNodes, 0),
    images: p.reduce((a, r) => a + r.images, 0), imagesBroken: p.reduce((a, r) => a + r.imagesBroken.length, 0),
    tables: p.reduce((a, r) => a + r.tables, 0), rawDollarBlocks: p.reduce((a, r) => a + r.rawDollarBlocks.length, 0),
    linksClicked: report.links.clicked.length, linksClickedOk: report.links.clicked.filter(l => l.ok).length,
    hashTargetsChecked: report.links.hashTargets.checked, hashTargetsFailed: report.links.hashTargets.failed.length,
    externalLinks: report.links.external, pageErrors: report.pageErrors.length, consoleErrors: report.consoleErrors.length,
    blockedWrites: report.blockedWrites, failedResponses: report.failedResponses.length, peakTreeRSSMB: report.peakTreeRSSMB,
  };
  report.passed = report.summary.mathErrors === 0 && report.summary.katexErrorNodes === 0 && report.summary.imagesBroken === 0 &&
    report.summary.linksClicked === report.summary.linksClickedOk && report.summary.hashTargetsFailed === 0 &&
    report.summary.pageErrors === 0 && report.summary.blocksRendered === report.summary.blocksInDocument &&
    !report.memoryGuardTripped && report.peakTreeRSSMB <= LIMIT_MB;
  report.summary.memoryLimitMB = LIMIT_MB; report.summary.memoryGuardTripped = report.memoryGuardTripped;
  fs.writeFileSync(reportPath, JSON.stringify(report, null, 1));
  console.log(JSON.stringify({passed: report.passed, summary: report.summary}, null, 1));
})().catch(e => {
  clearInterval(sampler);
  console.error(e.stack);
  try { fs.writeFileSync(reportPath, JSON.stringify({...report, crashed: e.message.split('\n')[0]}, null, 1)); } catch (_e) {}
  process.exitCode = 1;
});
