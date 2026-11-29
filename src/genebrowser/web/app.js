/* Gene Browser single-page UI. No dependencies, no network calls except to the local API. */
'use strict';

// ---------------------------------------------------------------------------
// utilities
// ---------------------------------------------------------------------------
const $ = (s, el = document) => el.querySelector(s);
const $$ = (s, el = document) => Array.from(el.querySelectorAll(s));
const ESC = { '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' };
const esc = (s) => String(s ?? '').replace(/[&<>"']/g, (c) => ESC[c]);
const fmt = (n) => (n == null ? '–' : Number(n).toLocaleString());
const pct = (v, d = 1) => (v == null ? '–' : (v * 100).toFixed(d) + '%');
const sci = (v) => (v == null ? '' : v === 0 ? '<1e-300' : Number(v).toExponential(1));
const fmtShort = (n) => (n >= 1e6 ? (n / 1e6).toFixed(n >= 1e7 ? 0 : 1) + 'M' : n >= 1e3 ? (n / 1e3).toFixed(n >= 1e4 ? 0 : 1) + 'k' : String(Math.round(n * 100) / 100));
const fmtBp = (n) => (n >= 1e6 ? (n / 1e6).toFixed(n % 1e6 === 0 ? 0 : 2) + ' Mb' : n >= 1e3 ? (n / 1e3).toFixed(0) + ' kb' : n + ' bp');
const clamp = (v, lo, hi) => Math.max(lo, Math.min(hi, v));
const debounce = (fn, ms) => { let t; return (...a) => { clearTimeout(t); t = setTimeout(() => fn(...a), ms); }; };

async function api(path, opts) {
  const r = await fetch(path, opts);
  let j = null;
  try { j = await r.json(); } catch (_) { /* not json */ }
  if (!r.ok) throw new Error((j && j.error) || r.statusText);
  return j;
}

function niceTicks(max, count = 4) {
  if (!(max > 0)) return [0, 1];
  const raw = max / count, mag = Math.pow(10, Math.floor(Math.log10(raw)));
  const step = [1, 2, 2.5, 5, 10].map((m) => m * mag).find((s) => s >= raw);
  const out = [];
  for (let v = 0; v <= max + step * 0.999; v += step) out.push(+v.toFixed(10));
  return out;
}
function niceRangeTicks(lo, hi, count = 6) {
  const raw = (hi - lo) / count, mag = Math.pow(10, Math.floor(Math.log10(raw)));
  const step = [1, 2, 5, 10].map((m) => m * mag).find((s) => s >= raw);
  const out = [];
  for (let v = Math.ceil(lo / step) * step; v <= hi; v += step) out.push(v);
  return out;
}
const roundedTop = (x, y, w, h, r) => {
  r = Math.min(r, h, w / 2);
  return `M${x},${y + h}V${y + r}Q${x},${y} ${x + r},${y}H${x + w - r}Q${x + w},${y} ${x + w},${y + r}V${y + h}Z`;
};

const KIND = {
  curated: { name: 'Curated trait', color: 'var(--series-1)' },
  clinvar: { name: 'ClinVar', color: 'var(--series-2)' },
  gwas: { name: 'GWAS association', color: 'var(--series-3)' },
};
const TIER_COLOR = (t) => `var(--tier-${t})`;
const SEQ = (f) => (f <= 0 ? 'var(--seq-0)' : `var(--seq-${clamp(Math.ceil(f * 6), 1, 6)})`);
const ICON = {
  flag: '<svg width="13" height="13" viewBox="0 0 16 16" aria-hidden="true"><path d="M8 1.5 15 14H1z" fill="currentColor"/><path d="M8 6v3.6M8 11.4v.1" stroke="#fff" stroke-width="1.6" stroke-linecap="round"/></svg>',
  search: '<svg width="14" height="14" viewBox="0 0 16 16" aria-hidden="true"><circle cx="7" cy="7" r="5" fill="none" stroke="currentColor" stroke-width="1.6"/><path d="m11 11 3.5 3.5" stroke="currentColor" stroke-width="1.6" stroke-linecap="round"/></svg>',
  logo: '<svg width="26" height="26" viewBox="0 0 32 32" aria-hidden="true"><path d="M10 3c0 7 12 9 12 16s-12 6-12 10M22 3c0 7-12 9-12 16s12 6 12 10" fill="none" stroke="var(--series-1)" stroke-width="2.6" stroke-linecap="round"/><path d="M12 8h8M11 13h10M11 19h10M12 24h8" stroke="var(--series-3)" stroke-width="2" stroke-linecap="round"/></svg>',
};
// Two "beads" for the two copies you carry; filled = the allele being counted.
const copiesBadge = (genotype, allele, copies) => {
  const al = (genotype || '').split('');
  const beads = al.map((a) => `<span class="bead${a === allele ? ' on' : ''}">${esc(a)}</span>`).join('');
  const word = copies === 0 ? 'no copies' : copies === 1 ? '1 copy' : `${copies} copies`;
  return `<span class="copies" data-tip="${esc(`Your genotype is <b>${esc(genotype)}</b>: ${word} of the reported allele <b>${esc(allele)}</b> (one from each parent).`)}">${beads}<span class="faint">${word} of ${esc(allele)}</span></span>`;
};
const proxyNote = (t, rs) => {
  const p = t.proxies && t.proxies[rs];
  if (!p) return '';
  return ` <span class="proxytag" data-tip="${esc(`<b>Inferred from ${esc(p.proxy)}</b>${esc(rs)} isn't on your chip. ${esc(p.proxy)} is almost always inherited together with it (r² ${p.r2.EUR} in Europeans, ${p.r2.AFR} in Africans, ${p.r2.EAS} in East Asians). Your ${esc(p.proxy)} genotype ${esc(p.proxy_genotype)} implies ${esc(p.inferred)}.`)}">via ${esc(p.proxy)}</span>`;
};
// Call-quality badge (see qc.py): icon + label + explanation, never colour alone.
const QC_ICON = {
  probable_false_positive: '<svg width="13" height="13" viewBox="0 0 16 16" aria-hidden="true"><circle cx="8" cy="8" r="7" fill="var(--critical)"/><path d="M5.2 5.2l5.6 5.6M10.8 5.2l-5.6 5.6" stroke="#fff" stroke-width="1.8" stroke-linecap="round"/></svg>',
  possible_false_positive: '<svg width="13" height="13" viewBox="0 0 16 16" aria-hidden="true"><path d="M8 1.5 15 14H1z" fill="var(--serious)"/><path d="M8 6v3.6M8 11.4v.1" stroke="#fff" stroke-width="1.6" stroke-linecap="round"/></svg>',
  plausible: '<svg width="13" height="13" viewBox="0 0 16 16" aria-hidden="true"><circle cx="8" cy="8" r="7" fill="var(--series-3)"/><path d="M4.8 8.3l2.2 2.2 4.2-4.6" stroke="#fff" stroke-width="1.8" fill="none" stroke-linecap="round"/></svg>',
};
const qcBadge = (q, showOk = false) => {
  if (!q || (!showOk && q.level === 'plausible')) return '';
  const extra = q.af != null ? `<br><span class="faint">Population frequency ${(q.af * 100).toPrecision(2)}% (${esc(q.af_source || '')})${q.expected_carriers ? ` · carriers: ${esc(q.expected_carriers)}` : ''}${q.expected_homozygotes ? ` · two copies: ${esc(q.expected_homozygotes)}` : ''}</span>` : '';
  return `<span class="qc qc-${q.level}" data-tip="${esc(`<b>${esc(q.label)}</b>${esc(q.reason)}${extra}`)}">${QC_ICON[q.level]}${esc(q.label)}</span>`;
};
// compact = letter chip only (cards); the tier name is in the tooltip and the filter legend.
const tierBadge = (t, inline = false, compact = false) =>
  `<span class="tier${inline ? ' inline' : ''}" data-tip="${esc(`<b>Evidence ${t}: ${state.tiers?.[t]?.name || ''}</b>${esc(state.tiers?.[t]?.blurb || '')}`)}"><i style="background:${TIER_COLOR(t)}">${t}</i>${compact ? '' : esc(state.tiers?.[t]?.name || '')}</span>`;

// ---------------------------------------------------------------------------
// state
// ---------------------------------------------------------------------------
const state = {
  status: null, summary: null, traits: null, hiddenSensitive: 0, genes: null, genomeMap: null,
  tiers: null, categories: null,
  consent: sessionStorage.getItem('gb-consent') === '1',
  clinvarGate: sessionStorage.getItem('gb-clinvar') === '1',
  traitFilter: { cat: 'all', tiers: new Set(['A', 'B', 'C', 'D']), notable: false, q: '', sort: 'category' },
  // GWAS ticks number in the tens of thousands with a full catalog, so they start hidden.
  karyoKinds: new Set(['curated', 'clinvar']),
};
function resetData() {
  Object.assign(state, { summary: null, traits: null, genes: null, genomeMap: null, exploreNames: null });
}
async function ensure(key) {
  if (state[key]) return state[key];
  if (key === 'summary') {
    state.summary = await api('/api/summary');
    state.tiers = state.summary.tiers; state.categories = state.summary.categories;
  } else if (key === 'traits') {
    const t = await api('/api/traits');
    state.traits = t.traits; state.hiddenSensitive = t.hidden_sensitive;
  } else if (key === 'genes') state.genes = await api('/api/genes');
  else if (key === 'genomeMap') state.genomeMap = await api('/api/genome');
  return state[key];
}

// ---------------------------------------------------------------------------
// tooltip, drawer, modal
// ---------------------------------------------------------------------------
const tip = $('#tip');
document.addEventListener('mousemove', (e) => {
  const t = e.target.closest && e.target.closest('[data-tip]');
  if (!t) { tip.style.display = 'none'; return; }
  tip.innerHTML = t.getAttribute('data-tip');
  tip.style.display = 'block';
  const pad = 14, r = tip.getBoundingClientRect();
  let x = e.clientX + pad, y = e.clientY + pad;
  if (x + r.width > innerWidth - 8) x = e.clientX - r.width - pad;
  if (y + r.height > innerHeight - 8) y = e.clientY - r.height - pad;
  tip.style.left = x + 'px'; tip.style.top = y + 'px';
});
document.addEventListener('scroll', () => { tip.style.display = 'none'; }, true);

function openDrawer(html) {
  $('#drawer').innerHTML = `<button class="btn small close" data-action="close-drawer">Close</button>` + html;
  $('#drawer').classList.add('open'); $('#scrim').classList.add('open');
  $('#drawer').scrollTop = 0;
}
function closeDrawer() { $('#drawer').classList.remove('open'); $('#scrim').classList.remove('open'); }
$('#scrim').addEventListener('click', closeDrawer);
document.addEventListener('keydown', (e) => { if (e.key === 'Escape') { closeDrawer(); closeModal(); } });
$('#drawer').addEventListener('click', (e) => { if (e.target.closest('a[href^="#/"]')) closeDrawer(); });

function confirmModal(title, body, okLabel) {
  return new Promise((resolve) => {
    $('#modalbox').innerHTML = `<h2>${esc(title)}</h2><div class="muted">${body}</div>
      <div class="actions"><button class="btn" id="mcancel">Cancel</button><button class="btn primary" id="mok">${esc(okLabel)}</button></div>`;
    $('#modal').classList.add('open');
    $('#mcancel').onclick = () => { closeModal(); resolve(false); };
    $('#mok').onclick = () => { closeModal(); resolve(true); };
  });
}
function closeModal() { $('#modal').classList.remove('open'); }

// theme toggle: system -> light -> dark
function applyTheme() {
  const t = localStorage.getItem('gb-theme');
  if (t) document.documentElement.setAttribute('data-theme', t);
  else document.documentElement.removeAttribute('data-theme');
}
function cycleTheme() {
  const t = localStorage.getItem('gb-theme');
  const next = !t ? 'light' : t === 'light' ? 'dark' : null;
  if (next) localStorage.setItem('gb-theme', next); else localStorage.removeItem('gb-theme');
  applyTheme(); route();
}
applyTheme();

// ---------------------------------------------------------------------------
// shell
// ---------------------------------------------------------------------------
const NAV = [
  ['', 'Overview'],
  'Your DNA', ['synthesis', 'What it adds up to'], ['traits', 'Traits'], ['appearance', 'Visible traits'], ['explore', 'Trait explorer'], ['carrier', 'Carrier & risk'], ['blood', 'Blood types'], ['pgx', 'Drug genes'], ['roh', 'Homozygosity'], ['relatives', 'Compare a relative'], ['genes', 'Genes'], ['genome', 'Genome map'], ['snp', 'SNP lookup'], ['quality', 'File quality'],
  'Story & world', ['story', 'Human story'], ['origins', 'Origins & world map'], ['painting', 'Chromosome painting'], ['ancient', 'Ancient ancestry'], ['anclin', 'Ancient relatives'], ['ancpeoples', 'Ancient peoples'], ['lineage', 'X, Y & mtDNA'],
  'Databases', ['clinvar', 'ClinVar'], ['gwas', 'GWAS associations'], ['pgs', 'Polygenic scores'], ['addtraits', 'Add traits'],
  null, ['glossary', 'Glossary'], ['about', 'About & data'],
];

function renderShell() {
  const s = { ...state.summary, app_mode: state.status && state.status.app_mode };
  const badge = { carrier: s.carrier_count, explore: s.explore_count, traits: s.trait_counts.called, genes: s.gene_count, clinvar: s.clinvar_count, gwas: s.gwas_count, pgs: s.pgs_count };
  $('#app').innerHTML = `
  <div class="shell">
    <aside class="side">
      <div class="brand">${ICON.logo} Gene Browser</div>
      <nav class="nav">${NAV.map((n) => n === null ? '<div class="sep"></div>' : typeof n === 'string' ? `<div class="navhead">${esc(n)}</div>` :
        `<a href="#/${n[0]}" data-nav="${n[0]}">${n[1]}${badge[n[0]] != null ? `<span class="badge">${fmt(badge[n[0]])}</span>` : ''}</a>`).join('')}</nav>
      <div class="foot">For curiosity, not medical advice.<br>Your data stays on this computer.<br>v${esc(s.version)}</div>
    </aside>
    <div class="main" id="main">
      <div class="topbar">
        <span class="file" title="${esc(s.name)}">${esc(s.name)}</span>
        <span class="faint num">${fmt(s.stats.markers)} markers</span>
        <div class="search">${ICON.search}<input id="gsearch" placeholder="Search rsID, gene, trait or chromosome (e.g. rs4988235, LCT, chr7)" autocomplete="off"><div class="suggest" id="suggest"></div></div>
        <a class="btn" href="/api/report.html" data-tip="Download a single offline HTML report">Export report</a>
        <button class="btn" data-action="theme" data-tip="Theme: system / light / dark">Theme</button>
        <button class="btn" data-action="close-file">Close file</button>
        ${s.app_mode ? '<button class="btn" data-action="quit" data-tip="Stop the program">Quit</button>' : ''}
      </div>
      <div class="content" id="content"></div>
    </div>
  </div>`;
  setupSearch();
}

async function closeFile() {
  await api('/api/unload', { method: 'POST' });
  resetData();
  location.hash = '#/';
  boot();
}

function setActiveNav(key) {
  $$('.nav a').forEach((a) => a.classList.toggle('active', a.dataset.nav === key));
}

// global search ----------------------------------------------------------------
function setupSearch() {
  const input = $('#gsearch'), box = $('#suggest');
  let items = [], sel = 0;
  const go = (i) => { if (items[i]) { location.hash = items[i].href; box.style.display = 'none'; input.value = ''; input.blur(); } };
  const update = async () => {
    const q = input.value.trim();
    if (!q) { box.style.display = 'none'; return; }
    const ql = q.toLowerCase();
    items = [];
    if (/^rs\d+$/i.test(q)) items.push({ label: q.toLowerCase(), kind: 'SNP', href: `#/snp/${ql}` });
    const chr = ql.replace(/^chr/, '').toUpperCase();
    if (/^(\d{1,2}|X|Y|MT)$/.test(chr) && (+chr <= 22 || isNaN(+chr))) items.push({ label: `Chromosome ${chr}`, kind: 'Chromosome', href: `#/chromosome/${chr}` });
    await Promise.all([ensure('genes'), ensure('traits')]);
    state.traits.filter((t) => t.title.toLowerCase().includes(ql) || t.id.includes(ql)).slice(0, 5)
      .forEach((t) => items.push({ label: t.title, kind: 'Trait', href: `#/traits/${t.id}` }));
    state.genes.filter((g) => g.gene.toLowerCase().startsWith(ql)).slice(0, 6)
      .forEach((g) => items.push({ label: g.gene, kind: 'Gene', href: `#/gene/${encodeURIComponent(g.gene)}` }));
    const PAGES = [['story', 'Human story', 'history lineage ancestors timeline'], ['appearance', 'Visible traits', 'eye hair skin colour color pigmentation freckles balding face appearance melanin tanning'], ['origins', 'Origins & world map', 'map world origins neanderthal migration ancient'],
      ['lineage', 'X, Y & mtDNA', 'haplogroup maternal paternal mitochondrial y chromosome'], ['carrier', 'Carrier & risk', 'carrier recessive risk odds'],
      ['explore', 'Trait explorer', 'explorer gwas traits'], ['addtraits', 'Add traits', 'add custom pgs polygenic pack'], ['pgs', 'Polygenic scores', 'pgs polygenic score'],
      ['genome', 'Genome map', 'chromosome karyogram map'], ['about', 'About & data', 'about data sources licence privacy'],
      ['ancpeoples', 'Ancient peoples', 'ancient peoples cultures groups archaeology catalogue'],
      ['anclin', 'Ancient relatives', 'ancient relatives haplogroup matches lines']];
    const pageHits = PAGES.filter(([, n, kw]) => n.toLowerCase().includes(ql) || kw.includes(ql)).slice(0, 3)
      .map(([h, n]) => ({ label: n, kind: 'Page', href: `#/${h}` }));
    items.unshift(...pageHits);  // pages first: they're what people usually mean
    items.splice(10);
    if (state.summary.explore_count) {
      if (!state.exploreNames) { try { state.exploreNames = (await api('/api/explore')).items.map((i) => i.trait); } catch (_) { state.exploreNames = []; } }
      state.exploreNames.filter((n) => n.toLowerCase().includes(ql)).slice(0, 4)
        .forEach((n) => items.push({ label: n, kind: 'Explorer', href: `#/explore/${encodeURIComponent(n)}` }));
    }
    // Ancient peoples: the catalogue is one fetch, so it is only pulled once someone types
    // something long enough to be a name rather than a prefix of everything.
    if (ql.length >= 3) {
      if (!peoples.rows) { try { peoples.rows = await api('/api/ancient/catalogue'); } catch (_) { peoples.rows = []; } }
      const hits = peoples.rows.filter((g) => g.label.toLowerCase().includes(ql) || (g.culture || '').toLowerCase().includes(ql));
      hits.sort((a, b) => b.n - a.n);
      hits.slice(0, 4).forEach((g) => items.push({ label: `${g.label} (${fmt(g.n)} people)`, kind: 'Ancient people',
        href: `#/ancgroup/${encodeURIComponent(g.label)}` }));
    }
    if (!items.length && state.summary.gwas_count) items.push({ label: `Search GWAS traits for “${q}”`, kind: 'GWAS', href: `#/gwas?q=${encodeURIComponent(q)}` });
    sel = 0;
    box.innerHTML = items.length ? items.map((it, i) => `<a href="${it.href}" class="${i === 0 ? 'sel' : ''}">${esc(it.label)}<span class="kind">${it.kind}</span></a>`).join('')
      : '<a class="faint">No matches</a>';
    box.style.display = 'block';
  };
  input.addEventListener('input', debounce(update, 120));
  input.addEventListener('keydown', (e) => {
    if (e.key === 'Enter') { e.preventDefault(); go(sel); }
    if (e.key === 'ArrowDown' || e.key === 'ArrowUp') {
      e.preventDefault(); sel = clamp(sel + (e.key === 'ArrowDown' ? 1 : -1), 0, items.length - 1);
      $$('a', box).forEach((a, i) => a.classList.toggle('sel', i === sel));
    }
  });
  input.addEventListener('blur', () => setTimeout(() => { box.style.display = 'none'; }, 150));
}

// ---------------------------------------------------------------------------
// welcome / upload
// ---------------------------------------------------------------------------
function renderWelcome(msg) {
  $('#app').innerHTML = `
  <div class="welcome">
    <div class="brand" style="padding:0 0 1rem">${ICON.logo} Gene Browser</div>
    <h1>Explore your own DNA</h1>
    <p class="muted">Load the raw data file you downloaded from 23andMe, AncestryDNA, MyHeritage or FamilyTreeDNA
      (.txt, .csv, .zip or .gz). It's read into memory on this computer and never uploaded anywhere.</p>
    <div class="notice" style="margin-top:1rem"><b>For curiosity and education, not medical advice.</b>
      Consumer DNA chips make errors, especially for rare variants, and most traits depend on many genes plus environment.
      If something you find concerns you, talk to a doctor or genetic counsellor about clinical confirmation testing.</div>
    <label class="consent"><input type="checkbox" id="consent" ${state.consent ? 'checked' : ''}>
      <span>I understand that Gene Browser is not a medical or diagnostic tool, and that some results may be surprising.</span></label>
    <div class="drop ${state.consent ? '' : 'disabled'}" id="drop">
      <p><b>Drop your raw data file here</b></p>
      <p class="muted">or</p>
      <p><label class="btn primary" style="display:inline-block">Choose file…<input type="file" id="file" hidden></label>
         &nbsp; <button class="btn" id="demo">Try synthetic demo data</button></p>
      <p class="faint" id="loadmsg">${msg ? esc(msg) : ''}</p>
    </div>
    <div class="points">
      <div><b>Private by design</b>The app runs only on 127.0.0.1. Nothing about you is sent anywhere.</div>
      <div><b>Honest evidence grades</b>Every result says how strong the science is, from A (textbook) to D (for fun).</div>
      <div><b>Open data</b>Add ClinVar, the GWAS Catalog and polygenic scores with <code class="cmd">genebrowser db</code>.</div>
    </div>
  </div>`;
  const consent = $('#consent'), drop = $('#drop');
  const ok = () => { if (!consent.checked) { $('#loadmsg').textContent = 'Please tick the box above first.'; return false; } return true; };
  consent.onchange = () => { state.consent = consent.checked; sessionStorage.setItem('gb-consent', consent.checked ? '1' : '0'); drop.classList.toggle('disabled', !consent.checked); };
  const upload = async (file) => {
    if (!ok() || !file) return;
    $('#loadmsg').innerHTML = `Reading ${esc(file.name)}…<div class="spinner"></div>`;
    try {
      await api('/api/load', { method: 'POST', body: file, headers: { 'X-Filename': encodeURIComponent(file.name) } });
      resetData(); boot();
    } catch (e) { $('#loadmsg').textContent = 'Could not read that file: ' + e.message; }
  };
  $('#file').onchange = (e) => upload(e.target.files[0]);
  $('#demo').onclick = async () => {
    if (!ok()) return;
    $('#loadmsg').innerHTML = 'Generating a synthetic genome…<div class="spinner"></div>';
    await api('/api/demo', { method: 'POST' }); resetData(); boot();
  };
  ['dragenter', 'dragover'].forEach((ev) => drop.addEventListener(ev, (e) => { e.preventDefault(); drop.classList.add('over'); }));
  ['dragleave', 'drop'].forEach((ev) => drop.addEventListener(ev, (e) => { e.preventDefault(); drop.classList.remove('over'); }));
  drop.addEventListener('drop', (e) => upload(e.dataTransfer.files[0]));
}

// ---------------------------------------------------------------------------
// charts
// ---------------------------------------------------------------------------
function barChart(el, items, o = {}) {
  const W = Math.max(320, el.clientWidth || 600), H = o.height || 220;
  const m = { t: 10, r: 6, b: 24, l: 44 };
  const iw = W - m.l - m.r, ih = H - m.t - m.b;
  const ticks = niceTicks(o.max ?? Math.max(1e-9, ...items.map((d) => d.value || 0)), 4);
  const top = ticks[ticks.length - 1];
  const bw = iw / items.length, gap = clamp(bw * 0.28, 2, 10);
  const yf = o.yFormat || fmtShort;
  let s = '<g class="grid">';
  ticks.forEach((t) => {
    const y = m.t + ih - (t / top) * ih;
    s += `<line x1="${m.l}" x2="${W - m.r}" y1="${y}" y2="${y}"/><text x="${m.l - 6}" y="${y + 3.5}" text-anchor="end">${yf(t)}</text>`;
  });
  s += '</g>';
  items.forEach((d, i) => {
    const x = m.l + i * bw + gap / 2, w = bw - gap;
    const h = d.value == null ? 0 : (d.value / top) * ih, y = m.t + ih - h;
    s += `<g class="bar" data-tip="${esc(d.tip)}" ${d.href ? `data-href="${esc(d.href)}" style="cursor:pointer"` : ''}>
      <rect x="${m.l + i * bw}" y="${m.t}" width="${bw}" height="${ih}" fill="transparent"/>
      ${h > 0 ? `<path d="${roundedTop(x, y, w, h, 4)}" fill="${d.color || o.color || 'var(--series-1)'}"/>` : ''}</g>
      <text x="${x + w / 2}" y="${H - 7}" text-anchor="middle">${esc(d.label)}</text>`;
  });
  s += `<line x1="${m.l}" x2="${W - m.r}" y1="${m.t + ih}" y2="${m.t + ih}" stroke="var(--text-muted)"/>`;
  el.innerHTML = `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="${esc(o.title || 'bar chart')}">${s}</svg>`;
}

function segBar(segs, height = 26) {
  const total = segs.reduce((a, b) => a + b.value, 0) || 1;
  return `<div class="hbar" style="height:${height}px">${segs.filter((s) => s.value > 0).map((s) =>
    `<div style="width:${(s.value / total) * 100}%;background:${s.color}" data-tip="${esc(`<b>${esc(s.label)}</b>${fmt(s.value)} (${pct(s.value / total)})`)}"></div>`).join('')}</div>`;
}
const legend = (items) => `<div class="legend">${items.map((i) => `<span><span class="sw" style="background:${i.color}"></span>${esc(i.label)}${i.value != null ? ` <span class="faint num">${i.value}</span>` : ''}</span>`).join('')}</div>`;

// ---------------------------------------------------------------------------
// views
// ---------------------------------------------------------------------------
const content = () => $('#content');

async function viewOverview() {
  const s = await ensure('summary');
  const st = s.stats, tc = s.trait_counts;
  const dbNote = (n) => n == null ? `<span class="faint" style="font-size:1rem;font-weight:500">not installed</span>` : fmt(n);
  content().innerHTML = `
    <div class="pagehead"><div><h1>Overview</h1><div class="muted">${esc(st.format)} file · ${esc(st.build)} · inferred chromosomal sex: ${esc(st.inferred_chromosomal_sex)}</div></div></div>
    <div class="tiles">
      <div class="tile"><div class="v">${fmt(st.markers)}</div><div class="k">markers in file</div></div>
      <div class="tile"><div class="v">${pct(st.call_rate)}</div><div class="k">call rate</div></div>
      <div class="tile"><a class="v" href="#/traits">${tc.called}<span class="faint" style="font-size:1rem"> / ${tc.total}</span></a><div class="k">curated traits determined</div></div>
      <div class="tile"><a class="v" href="#/traits?notable=1">${tc.notable}</a><div class="k">worth a closer look</div></div>
      <div class="tile"><a class="v" href="#/explore">${s.explore_count == null ? '<span class="faint" style="font-size:1rem;font-weight:500">needs GWAS</span>' : fmt(s.explore_count)}</a><div class="k">traits in the explorer</div></div>
      <div class="tile"><a class="v" href="#/genes">${fmt(s.gene_count)}</a><div class="k">genes with findings</div></div>
      <div class="tile"><a class="v" href="#/clinvar">${dbNote(s.clinvar_count)}</a><div class="k">ClinVar matches</div></div>
      <div class="tile"><a class="v" href="#/gwas">${dbNote(s.gwas_count)}</a><div class="k">GWAS traits</div></div>
    </div>
    ${tc.hidden_sensitive ? `<div class="notice" style="margin-top:1rem"><b>${tc.hidden_sensitive} sensitive result${tc.hidden_sensitive > 1 ? 's are' : ' is'} hidden.</b>
      Results like APOE (Alzheimer's risk) can be upsetting. You can choose to reveal them on the <a href="#/traits">Traits</a> page.</div>` : ''}
    <h2 style="margin-top:1.4rem">Start exploring</h2>
    <div class="startgrid">${[
      ['#/story', 'Human story', s.highlights && (s.highlights.mt || s.highlights.y) ? `Maternal <span class="nw">${esc(s.highlights.mt || '?')}</span> · paternal <span class="nw">${esc(s.highlights.y || 'n/a')}</span>` : 'Your lines through human history', 'Dated lineages, how you connect to everyone, how ancestors adapted.'],
      ['#/origins', 'Origins & world map', s.highlights && s.highlights.origins ? `Mostly ${esc(s.highlights.origins.name)} (${pct(s.highlights.origins.share, 0)})` : 'Reference populations & map', 'Origins estimate, Neanderthal DNA, migrations and a time slider.'],
      ['#/traits', 'Traits', `${tc.called} of ${tc.total} determined`, 'Curated, evidence-graded single-gene traits.'],
      ['#/explore', 'Trait explorer', s.explore_count == null ? 'Needs the GWAS Catalog' : `${fmt(s.explore_count)} traits`, 'Where you sit for every well-studied trait.'],
      ['#/carrier', 'Carrier & risk', s.highlights && s.highlights.carriers != null ? `${s.highlights.carriers} finding${s.highlights.carriers === 1 ? '' : 's'} to read` : 'Needs ClinVar', 'Recessive carrier status and relative odds.'],
      ['#/addtraits', 'Add traits', 'Polygenic scores, GWAS, your own', 'Find more sources and add them.'],
    ].map(([href, t, big, small]) => `<a class="startcard" href="${href}"><div class="k">${t}</div><div class="v">${big}</div><div class="faint">${small}</div></a>`).join('')}</div>
    <div class="grid2" style="margin-top:1rem">
      <div class="panel"><h2>Worth a closer look</h2>
        ${s.notable.length ? s.notable.slice(0, 8).map((t) => `
          <div style="display:flex;gap:.6rem;align-items:baseline;padding:.4rem 0;border-bottom:1px solid var(--line)">
            <span class="flag" style="margin:0">${ICON.flag}</span>
            <div style="flex:1"><a href="#/traits/${t.id}"><b>${esc(t.title)}</b></a><div class="muted" style="font-size:.88rem">${esc(t.label)}</div></div>
            ${tierBadge(t.evidence, true)}</div>`).join('') : '<p class="muted">Nothing flagged among the curated traits.</p>'}
        <p class="faint" style="font-size:.82rem;margin-bottom:0">“Worth a closer look” means the result differs from the most common one, not that anything is wrong.</p>
      </div>
      <div class="panel"><h2>Curated traits by category and evidence</h2>
        ${legend(['A', 'B', 'C', 'D'].map((t) => ({ label: `${t} · ${s.tiers[t].name}`, color: TIER_COLOR(t) })))}
        ${tc.by_category.map((c) => `<div style="display:grid;grid-template-columns:180px 1fr 2.5rem;gap:.6rem;align-items:center;margin:.45rem 0">
          <a href="#/traits?cat=${c.category}" style="color:var(--text-primary)">${esc(c.name)}</a>
          ${segBar(['A', 'B', 'C', 'D'].map((t) => ({ label: `${c.name}: evidence ${t}`, value: c[t] || 0, color: TIER_COLOR(t) })), 18)}
          <span class="num faint" style="text-align:right">${['A', 'B', 'C', 'D'].reduce((a, t) => a + (c[t] || 0), 0)}</span></div>`).join('')}
      </div>
    </div>
    <div class="grid2" style="margin-top:1rem">
      <div class="panel"><h2>Markers per chromosome</h2><div class="chart" id="c-markers"></div>
        <div class="tablelink"><a href="#/genome">Open genome map →</a></div></div>
      <div class="panel"><h2>Heterozygosity per chromosome</h2><div class="chart" id="c-het"></div>
        <p class="faint" style="font-size:.82rem;margin:.3rem 0 0">Share of two-allele calls where your two copies differ. A single X copy (typical XY) shows as no bar.</p></div>
    </div>
    <div class="panel" style="margin-top:1rem"><h2>Genotype composition</h2>
      ${(() => { const g = s.genotype_classes; const segs = [
        { label: 'Homozygous', value: g.homozygous, color: 'var(--series-1)' },
        { label: 'Heterozygous', value: g.heterozygous, color: 'var(--series-2)' },
        { label: 'Single copy (X/Y/MT)', value: g.haploid, color: 'var(--series-3)' },
        { label: 'No call', value: g.no_call, color: 'var(--text-muted)' },
        { label: 'Indel / other', value: g.other, color: 'var(--seq-2)' }];
        return legend(segs.map((x) => ({ label: x.label, color: x.color, value: fmt(x.value) }))) + segBar(segs); })()}
    </div>`;
  const chroms = s.chromosomes.filter((c) => c.markers > 0);
  barChart($('#c-markers'), chroms.map((c) => ({
    label: c.chrom, value: c.markers, href: `#/chromosome/${c.chrom}`,
    tip: `<b>Chromosome ${esc(c.chrom)}</b>${fmt(c.markers)} markers · ${fmt(c.called)} called<br>${fmt(c.findings)} findings · click to browse`,
  })), { title: 'Markers per chromosome' });
  barChart($('#c-het'), chroms.filter((c) => c.chrom !== 'MT').map((c) => ({
    label: c.chrom, value: c.het_rate, href: `#/chromosome/${c.chrom}`,
    tip: `<b>Chromosome ${esc(c.chrom)}</b>Heterozygosity ${pct(c.het_rate)}`,
  })), { yFormat: (v) => Math.round(v * 100) + '%', title: 'Heterozygosity per chromosome' });
}

// ---- genome map (karyogram) --------------------------------------------------
async function viewGenome() {
  const gm = await ensure('genomeMap');
  const counts = { curated: 0, clinvar: 0, gwas: 0 };
  gm.chromosomes.forEach((c) => c.findings.forEach((f) => counts[f.kind]++));
  content().innerHTML = `
    <div class="pagehead"><div><h1>Genome map</h1>
      <div class="muted">Every chromosome to scale. Shading shows how densely your chip covers each region; ticks mark findings. Click a chromosome to zoom in.</div></div></div>
    <div class="panel karyo">
      <div class="legend" id="kkinds">${Object.entries(KIND).map(([k, v]) => `<label><input type="checkbox" value="${k}" ${state.karyoKinds.has(k) ? 'checked' : ''}><span class="sw" style="background:${v.color}"></span>${v.name} <span class="faint num">${fmt(counts[k])}</span></label>`).join('')}
        <span style="margin-left:auto" class="faint">Marker density: <span class="sw" style="background:var(--seq-1)"></span>low <span class="sw" style="background:var(--seq-6)"></span>high</span></div>
      <div class="chart" id="karyo"></div>
    </div>
    <div class="panel" style="margin-top:1rem"><h2>Findings by chromosome</h2>
      <table class="data"><thead><tr><th>Chromosome</th><th class="n">Length</th><th class="n">Curated</th><th class="n">ClinVar</th><th class="n">GWAS SNPs</th></tr></thead><tbody>
      ${gm.chromosomes.map((c) => { const k = { curated: 0, clinvar: 0, gwas: 0 }; c.findings.forEach((f) => k[f.kind]++);
        return `<tr class="click" data-href="#/chromosome/${c.chrom}"><td>${esc(c.chrom)}</td><td class="n">${fmtBp(c.length)}</td><td class="n">${k.curated}</td><td class="n">${k.clinvar}</td><td class="n">${k.gwas}</td></tr>`; }).join('')}
      </tbody></table></div>`;
  $$('#kkinds input').forEach((i) => i.addEventListener('change', () => {
    i.checked ? state.karyoKinds.add(i.value) : state.karyoKinds.delete(i.value); drawKaryogram($('#karyo'), gm);
  }));
  drawKaryogram($('#karyo'), gm);
}

function drawKaryogram(el, gm) {
  const W = Math.max(720, el.clientWidth || 1000), chroms = gm.chromosomes;
  const colW = W / chroms.length, bodyW = clamp(colW * 0.32, 8, 16);
  const maxLen = Math.max(...chroms.map((c) => c.length)), top = 8, maxH = 360, H = maxH + 40;
  let dmax = 1;
  chroms.forEach((c) => c.density.forEach((d) => { if (c.chrom !== 'MT') dmax = Math.max(dmax, d); }));
  let s = '';
  chroms.forEach((c, i) => {
    const cx = i * colW + colW / 2, x0 = cx - bodyW / 2;
    const h = Math.max(14, (c.length / maxLen) * maxH);
    const nf = { curated: 0, clinvar: 0, gwas: 0 };
    c.findings.forEach((f) => nf[f.kind]++);
    const bh = h / c.density.length;
    const total = c.density.reduce((a, b) => a + b, 0);
    s += `<g class="chr" data-chrom="${c.chrom}" data-tip="${esc(`<b>Chromosome ${c.chrom}</b>${fmtBp(c.length)} · ${fmt(total)} markers<br>${nf.curated} curated · ${nf.clinvar} ClinVar · ${nf.gwas} GWAS SNPs`)}">
      <rect x="${i * colW}" y="0" width="${colW}" height="${H}" fill="transparent"/>
      <clipPath id="kc${i}"><rect x="${x0}" y="${top}" width="${bodyW}" height="${h}" rx="${bodyW / 2}"/></clipPath>
      <g clip-path="url(#kc${i})">${c.density.map((d, j) => `<rect x="${x0}" y="${top + j * bh}" width="${bodyW}" height="${bh + 0.5}" fill="${SEQ(c.chrom === 'MT' ? (d ? 1 : 0) : d / dmax)}"/>`).join('')}</g>
      <rect class="chr-body" x="${x0}" y="${top}" width="${bodyW}" height="${h}" rx="${bodyW / 2}" fill="none"/>`;
    if (c.centromere) {
      const y = top + (c.centromere / c.length) * h, d = 4;
      s += `<path d="M${x0 - 1},${y - d}L${x0 + 3},${y}L${x0 - 1},${y + d}Z M${x0 + bodyW + 1},${y - d}L${x0 + bodyW - 3},${y}L${x0 + bodyW + 1},${y + d}Z" fill="var(--surface-1)"/>`;
    }
    s += `<text x="${cx}" y="${top + h + 16}" text-anchor="middle" style="font-weight:600;fill:var(--text-primary)">${c.chrom}</text></g>`;
    // finding ticks: curated left, ClinVar right, GWAS right-outer.
    // Draw GWAS first (fainter) so the rarer curated / ClinVar ticks sit on top.
    const drawOrder = { gwas: 0, curated: 1, clinvar: 2 };
    c.findings.slice().sort((a, b) => drawOrder[a.kind] - drawOrder[b.kind]).forEach((f) => {
      if (!state.karyoKinds.has(f.kind)) return;
      const y = top + (f.pos / c.length) * h;
      const [a, b] = f.kind === 'curated' ? [x0 - 9, x0 - 2] : f.kind === 'clinvar' ? [x0 + bodyW + 2, x0 + bodyW + 9] : [x0 + bodyW + 10, x0 + bodyW + 16];
      s += `<g class="tick" data-rsid="${esc(f.rsid)}" data-tip="${esc(`<b>${esc(f.label)}</b>${esc(f.rsid)} · chr${c.chrom}:${fmt(f.pos)}<br><span class="faint">${KIND[f.kind].name}</span>`)}">
        <line x1="${a - 2}" x2="${b + 2}" y1="${y}" y2="${y}" stroke="transparent" stroke-width="8"/>
        <line x1="${a}" x2="${b}" y1="${y}" y2="${y}" stroke="${KIND[f.kind].color}" stroke-width="2" stroke-linecap="round"${f.kind === 'gwas' ? ' opacity="0.45"' : ''}/></g>`;
    });
  });
  el.innerHTML = `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="Karyogram of your markers and findings">${s}</svg>`;
  el.querySelector('svg').addEventListener('click', (e) => {
    const t = e.target.closest('.tick');
    if (t) { location.hash = `#/snp/${t.dataset.rsid}`; return; }
    const c = e.target.closest('.chr');
    if (c) location.hash = `#/chromosome/${c.dataset.chrom}`;
  });
}

// ---- chromosome browser ----------------------------------------------------------
const CHROMS = [...Array(22).keys()].map((i) => String(i + 1)).concat(['X', 'Y', 'MT']);

async function viewChromosome(ch, range) {
  const gm = await ensure('genomeMap');
  const meta = gm.chromosomes.find((c) => c.chrom === ch);
  if (!meta) { content().innerHTML = '<div class="empty">Unknown chromosome.</div>'; return; }
  const minSpan = Math.min(50000, meta.length);
  const v = { ch, start: 0, end: meta.length, data: null, req: 0, mOffset: 0 };
  if (range) { const m = range.match(/^(\d+)-(\d+)$/); if (m) { v.start = +m[1]; v.end = Math.min(+m[2], meta.length); } }
  if (v.end - v.start < minSpan) v.end = Math.min(meta.length, v.start + minSpan);
  const kinds = new Set(['curated', 'clinvar', 'gwas']);

  content().innerHTML = `
    <div class="pagehead"><div><h1>Chromosome ${esc(ch)}</h1><div class="muted" id="rangelbl"></div></div></div>
    <div class="panel browser">
      <div class="browser-tools">
        <select id="chrsel">${CHROMS.map((c) => `<option ${c === ch ? 'selected' : ''}>${c}</option>`).join('')}</select>
        <button class="btn small" id="zin">Zoom in</button><button class="btn small" id="zout">Zoom out</button>
        <button class="btn small" id="pl">← Pan</button><button class="btn small" id="pr">Pan →</button>
        <button class="btn small" id="zreset">Whole chromosome</button>
        <span class="faint" style="font-size:.82rem">Scroll to zoom · drag to pan · drag on the overview to select a region</span>
      </div>
      <div class="legend" id="bkinds">${Object.entries(KIND).map(([k, val]) => `<label><input type="checkbox" value="${k}" checked><span class="sw" style="background:${val.color}"></span>${val.name}</label>`).join('')}</div>
      <div class="chart" id="bsvg"></div>
    </div>
    <div class="grid2" style="margin-top:1rem">
      <div class="panel"><h2>Findings in view</h2><div id="bfind"></div></div>
      <div class="panel"><h2>Your markers in view</h2><div id="bmark"></div></div>
    </div>`;

  const setRange = (s, e) => {
    let span = clamp(e - s, minSpan, meta.length);
    s = clamp(s, 0, meta.length - span);
    v.start = Math.round(s); v.end = Math.round(s + span); v.mOffset = 0;
    history.replaceState(null, '', `#/chromosome/${ch}/${v.start}-${v.end}`);
    load();
  };
  const load = debounce(async () => {
    const el = $('#bsvg'); if (!el) return;
    const id = ++v.req;
    const iw = (el.clientWidth || 900) - 104;
    const data = await api(`/api/chromosome/${ch}?start=${v.start}&end=${v.end}&bins=${Math.round(iw / 4)}`);
    if (id !== v.req) return;
    v.data = data; draw(); tables();
  }, 90);

  function draw() {
    const el = $('#bsvg'); if (!el || !v.data) return;
    const W = Math.max(600, el.clientWidth || 900), m = { l: 96, r: 8 }, iw = W - m.l - m.r;
    const span = v.end - v.start, x = (p) => m.l + ((p - v.start) / span) * iw, ox = (p) => m.l + (p / meta.length) * iw;
    const d = v.data;
    $('#rangelbl').textContent = `chr${ch}:${fmt(v.start)}–${fmt(v.end)} · ${fmtBp(span)} shown · ${fmt(d.markers_in_view)} of your markers`;
    const Y = { ov: 8, ruler: 44, mk: 62, mkH: 64, het: 150, hetH: 48, lanes: 222, laneH: 24 };
    const H = Y.lanes + Y.laneH * 3 + 8;
    let s = '';
    // overview
    const dens = meta.density, dmax = Math.max(1, ...dens), bw = iw / dens.length;
    s += `<text class="track-label" x="0" y="${Y.ov + 11}">Overview</text><g id="ov" style="cursor:crosshair">
      <rect x="${m.l}" y="${Y.ov - 4}" width="${iw}" height="22" fill="transparent"/>
      <clipPath id="ovc"><rect x="${m.l}" y="${Y.ov}" width="${iw}" height="14" rx="7"/></clipPath>
      <g clip-path="url(#ovc)">${dens.map((dd, j) => `<rect x="${m.l + j * bw}" y="${Y.ov}" width="${bw + 0.5}" height="14" fill="${SEQ(dd / dmax)}"/>`).join('')}</g>
      <rect x="${m.l}" y="${Y.ov}" width="${iw}" height="14" rx="7" fill="none" stroke="var(--line)"/>
      ${meta.centromere ? `<circle cx="${ox(meta.centromere)}" cy="${Y.ov + 7}" r="2.5" fill="var(--surface-1)"/>` : ''}
      <rect x="${ox(v.start)}" y="${Y.ov - 3}" width="${Math.max(2, ox(v.end) - ox(v.start))}" height="20" rx="4" fill="none" stroke="var(--critical)" stroke-width="2"/>
      <rect id="brush" y="${Y.ov - 3}" height="20" fill="var(--accent)" opacity=".18" width="0"/></g>`;
    // ruler
    const rt = niceRangeTicks(v.start, v.end, Math.max(3, Math.floor(iw / 110)));
    s += `<g class="axis"><line x1="${m.l}" x2="${m.l + iw}" y1="${Y.ruler}" y2="${Y.ruler}"/>${rt.map((t) => `<line x1="${x(t)}" x2="${x(t)}" y1="${Y.ruler - 4}" y2="${Y.ruler}"/><text x="${x(t)}" y="${Y.ruler - 7}" text-anchor="middle">${fmtBp(t)}</text>`).join('')}</g>`;
    s += `<clipPath id="plot"><rect x="${m.l}" y="${Y.mk - 2}" width="${iw}" height="${H - Y.mk}"/></clipPath><g clip-path="url(#plot)"><g id="pan">`;
    // markers track
    const mmax = Math.max(1, ...d.bins.map((b) => b.markers)), bbw = iw / d.bins.length;
    s += `<line x1="${m.l}" x2="${m.l + iw}" y1="${Y.mk + Y.mkH}" y2="${Y.mk + Y.mkH}" stroke="var(--line)"/>`;
    d.bins.forEach((b, i) => {
      if (!b.markers) return;
      const h = (b.markers / mmax) * Y.mkH;
      s += `<g data-tip="${esc(`<b>${fmt(b.markers)} markers</b>chr${ch}:${fmt(b.start)}–${fmt(b.end)}`)}"><rect x="${m.l + i * bbw}" y="${Y.mk}" width="${bbw}" height="${Y.mkH}" fill="transparent"/><path d="${roundedTop(m.l + i * bbw + (bbw > 4 ? 0.5 : 0), Y.mk + Y.mkH - h, Math.max(1, bbw - (bbw > 4 ? 1 : 0)), h, 2)}" fill="var(--seq-4)"/></g>`;
    });
    // heterozygosity track
    s += `<line x1="${m.l}" x2="${m.l + iw}" y1="${Y.het + Y.hetH}" y2="${Y.het + Y.hetH}" stroke="var(--line)"/><line x1="${m.l}" x2="${m.l + iw}" y1="${Y.het}" y2="${Y.het}" stroke="var(--grid)"/>`;
    let path = '', pen = false;
    d.bins.forEach((b, i) => {
      if (b.het == null) { pen = false; return; }
      const px = m.l + (i + 0.5) * bbw, py = Y.het + Y.hetH - b.het * Y.hetH;
      path += (pen ? 'L' : 'M') + px.toFixed(1) + ',' + py.toFixed(1); pen = true;
    });
    s += `<path d="${path}" fill="none" stroke="var(--series-1)" stroke-width="2" stroke-linejoin="round"/>`;
    d.bins.forEach((b, i) => { if (b.het != null) s += `<rect x="${m.l + i * bbw}" y="${Y.het}" width="${bbw}" height="${Y.hetH}" fill="transparent" data-tip="${esc(`<b>Heterozygosity ${pct(b.het)}</b>chr${ch}:${fmt(b.start)}–${fmt(b.end)}`)}"/>`; });
    // findings lanes
    ['curated', 'clinvar', 'gwas'].forEach((k, li) => {
      const y = Y.lanes + li * Y.laneH;
      s += `<line x1="${m.l}" x2="${m.l + iw}" y1="${y + Y.laneH / 2}" y2="${y + Y.laneH / 2}" stroke="var(--grid)"/>`;
      if (!kinds.has(k)) return;
      d.findings.filter((f) => f.kind === k).forEach((f) => {
        const fx = x(f.pos);
        s += `<g class="tick" data-rsid="${esc(f.rsid)}" style="cursor:pointer" data-tip="${esc(`<b>${esc(f.label)}</b>${esc(f.detail || '')}<br><span class="faint">${esc(f.rsid)} · chr${ch}:${fmt(f.pos)}</span>`)}">
          <rect x="${fx - 6}" y="${y}" width="12" height="${Y.laneH}" fill="transparent"/>
          <rect x="${fx - 3}" y="${y + 5}" width="6" height="${Y.laneH - 10}" rx="2" fill="${KIND[k].color}" stroke="var(--surface-1)" stroke-width="1"/></g>`;
      });
    });
    s += '</g></g>';
    s += `<text class="track-label" x="0" y="${Y.mk + 12}">Markers</text>
      <text class="track-label" x="0" y="${Y.het + Y.hetH / 2 + 4}">Heterozyg.</text>
      <text x="${m.l - 4}" y="${Y.het + 4}" text-anchor="end">100%</text><text x="${m.l - 4}" y="${Y.het + Y.hetH}" text-anchor="end">0%</text>
      ${['Curated', 'ClinVar', 'GWAS'].map((n, i) => `<text class="track-label" x="0" y="${Y.lanes + i * Y.laneH + 16}">${n}</text>`).join('')}`;
    el.innerHTML = `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="Chromosome ${ch} browser">${s}</svg>`;
    bindSvg(el.querySelector('svg'), { m, iw, Y, H, ox });
  }

  function bindSvg(svg, g) {
    const toPos = (clientX) => {
      const r = svg.getBoundingClientRect(), sx = (clientX - r.left) * (svg.viewBox.baseVal.width / r.width);
      return { sx, pos: v.start + ((sx - g.m.l) / g.iw) * (v.end - v.start) };
    };
    svg.addEventListener('wheel', (e) => {
      e.preventDefault();
      const { pos } = toPos(e.clientX), f = e.deltaY > 0 ? 1.3 : 1 / 1.3;
      const span = clamp((v.end - v.start) * f, minSpan, meta.length);
      const ratio = (pos - v.start) / (v.end - v.start);
      setRange(pos - ratio * span, pos - ratio * span + span);
    }, { passive: false });
    let drag = null;
    svg.addEventListener('mousedown', (e) => {
      const r = svg.getBoundingClientRect(), sy = (e.clientY - r.top) * (svg.viewBox.baseVal.height / r.height);
      const { sx } = toPos(e.clientX);
      if (sy < g.Y.ruler - 10) drag = { mode: 'brush', sx0: sx };
      else drag = { mode: 'pan', sx0: sx, moved: false };
      e.preventDefault();
    });
    const move = (e) => {
      if (!drag) return;
      const { sx } = toPos(e.clientX);
      if (drag.mode === 'pan') {
        drag.moved = drag.moved || Math.abs(sx - drag.sx0) > 3;
        svg.classList.add('dragging');
        svg.querySelector('#pan').setAttribute('transform', `translate(${sx - drag.sx0},0)`);
      } else {
        const b = svg.querySelector('#brush'), a = Math.min(sx, drag.sx0), w = Math.abs(sx - drag.sx0);
        b.setAttribute('x', a); b.setAttribute('width', w);
      }
    };
    const up = (e) => {
      if (!drag) return;
      const { sx } = toPos(e.clientX);
      const d0 = drag; drag = null; svg.classList.remove('dragging');
      window.removeEventListener('mousemove', move); window.removeEventListener('mouseup', up);
      if (d0.mode === 'pan') {
        if (!d0.moved) {
          const t = e.target.closest('.tick');
          if (t) location.hash = `#/snp/${t.dataset.rsid}`;
          return;
        }
        const dbp = ((sx - d0.sx0) / g.iw) * (v.end - v.start);
        setRange(v.start - dbp, v.end - dbp);
      } else {
        const toChr = (px) => clamp(((px - g.m.l) / g.iw) * meta.length, 0, meta.length);
        if (Math.abs(sx - d0.sx0) < 4) {
          const c = toChr(sx), span = v.end - v.start; setRange(c - span / 2, c + span / 2);
        } else setRange(toChr(Math.min(sx, d0.sx0)), toChr(Math.max(sx, d0.sx0)));
      }
    };
    svg.addEventListener('mousedown', () => { window.addEventListener('mousemove', move); window.addEventListener('mouseup', up); });
  }

  async function tables() {
    const d = v.data;
    const fs = d.findings.filter((f) => kinds.has(f.kind)).sort((a, b) => a.pos - b.pos);
    $('#bfind').innerHTML = fs.length ? `<table class="data"><thead><tr><th>Position</th><th>Finding</th><th>SNP</th></tr></thead><tbody>
      ${fs.slice(0, 200).map((f) => `<tr class="click" data-href="#/snp/${esc(f.rsid)}"><td class="num">${fmt(f.pos)}</td>
        <td><span class="kind-dot" style="background:${KIND[f.kind].color}"></span>${esc(f.label)}<div class="faint" style="font-size:.82rem">${esc(f.detail || '')}</div></td><td class="mono">${esc(f.rsid)}</td></tr>`).join('')}
      </tbody></table>${fs.length > 200 ? `<p class="faint">Showing 200 of ${fmt(fs.length)}; zoom in to see the rest.</p>` : ''}`
      : '<div class="empty">No findings in this region.</div>';
    const mk = await api(`/api/markers?chrom=${ch}&start=${v.start}&end=${v.end}&offset=${v.mOffset}&limit=50`);
    $('#bmark').innerHTML = mk.total ? `<table class="data"><thead><tr><th>SNP</th><th class="n">Position</th><th>Genotype</th><th></th></tr></thead><tbody>
      ${mk.rows.map((r) => `<tr class="click" data-href="#/snp/${esc(r.rsid)}"><td class="mono">${esc(r.rsid)}</td><td class="n">${fmt(r.pos)}</td><td class="mono">${esc(r.genotype)}</td>
        <td>${r.annotated ? `<span class="kind-dot" style="background:${KIND[r.annotated].color}"></span>` : ''}</td></tr>`).join('')}</tbody></table>
      <div class="pager"><span class="faint">${fmt(v.mOffset + 1)}–${fmt(Math.min(mk.total, v.mOffset + 50))} of ${fmt(mk.total)}</span>
        <button class="btn small" id="mprev" ${v.mOffset === 0 ? 'disabled' : ''}>Previous</button><button class="btn small" id="mnext" ${v.mOffset + 50 >= mk.total ? 'disabled' : ''}>Next</button></div>`
      : '<div class="empty">None of your markers fall in this region.</div>';
    const p = $('#mprev'), n = $('#mnext');
    if (p) p.onclick = () => { v.mOffset = Math.max(0, v.mOffset - 50); tables(); };
    if (n) n.onclick = () => { v.mOffset += 50; tables(); };
  }

  $('#chrsel').onchange = (e) => { location.hash = `#/chromosome/${e.target.value}`; };
  const span = () => v.end - v.start, mid = () => (v.start + v.end) / 2;
  $('#zin').onclick = () => setRange(mid() - span() / 4, mid() + span() / 4);
  $('#zout').onclick = () => setRange(mid() - span(), mid() + span());
  $('#pl').onclick = () => setRange(v.start - span() / 2, v.end - span() / 2);
  $('#pr').onclick = () => setRange(v.start + span() / 2, v.end + span() / 2);
  $('#zreset').onclick = () => setRange(0, meta.length);
  $$('#bkinds input').forEach((i) => i.addEventListener('change', () => { i.checked ? kinds.add(i.value) : kinds.delete(i.value); draw(); tables(); }));
  load();
}

// ---- traits ----------------------------------------------------------------------
async function viewTraits(openId, params) {
  await ensure('summary'); await ensure('traits');
  const f = state.traitFilter;
  if (params.get('cat')) f.cat = params.get('cat');
  if (params.get('notable')) f.notable = true;
  const cats = Object.entries(state.categories);
  content().innerHTML = `
    <div class="pagehead"><div><h1>Traits</h1><div class="muted">Hand-curated single-marker findings, each with an evidence grade. Click a card for details.</div></div></div>
    ${state.hiddenSensitive ? `<div class="notice" style="margin-bottom:1rem;display:flex;gap:1rem;align-items:center"><div style="flex:1"><b>${state.hiddenSensitive} sensitive result${state.hiddenSensitive > 1 ? 's' : ''} hidden</b>
      For example APOE, the strongest common genetic risk factor for late-onset Alzheimer's disease. It isn't actionable as a diagnosis and can be upsetting.</div>
      <button class="btn" id="reveal">Reveal…</button></div>` : state.summary.include_sensitive ? `<div class="faint" style="margin-bottom:.8rem">Sensitive results are shown. <button class="btn small" id="hide">Hide them again</button></div>` : ''}
    <div class="filters">
      <span class="chip ${f.cat === 'all' ? 'on' : ''}" data-cat="all">All</span>
      ${cats.map(([k, n]) => `<span class="chip ${f.cat === k ? 'on' : ''}" data-cat="${k}">${esc(n)}</span>`).join('')}
    </div>
    <div class="filters">
      ${['A', 'B', 'C', 'D'].map((t) => `<label class="faint"><input type="checkbox" class="tf" value="${t}" ${f.tiers.has(t) ? 'checked' : ''}> ${tierBadge(t, true)}</label>`).join('')}
      <label><input type="checkbox" id="notable" ${f.notable ? 'checked' : ''}> Worth a closer look only</label>
      <input type="search" id="tq" placeholder="Filter by name or gene" value="${esc(f.q)}">
      <label>Sort <select id="tsort">
        <option value="category">Category</option><option value="evidence">Evidence (strongest first)</option>
        <option value="notable">Worth a closer look first</option><option value="name">Name A–Z</option>
        <option value="added">Added by you first</option></select></label>
      <a class="btn small" href="#/addtraits" style="margin-left:auto">+ Add traits</a>
    </div>
    <div id="tcards"></div>`;
  const draw = () => {
    const q = f.q.toLowerCase();
    const list = state.traits.filter((t) => (f.cat === 'all' || t.category === f.cat) && f.tiers.has(t.evidence) &&
      (!f.notable || (t.flag === 'notable' && t.status === 'called')) &&
      (!q || t.title.toLowerCase().includes(q) || t.genes.join(' ').toLowerCase().includes(q)));
    const order = Object.keys(state.categories);
    const byCat = (a, b) => order.indexOf(a.category) - order.indexOf(b.category) || a.evidence.localeCompare(b.evidence) || a.title.localeCompare(b.title);
    const notable = (t) => (t.status === 'called' && t.flag === 'notable' ? 0 : 1);
    const sorters = {
      category: byCat,
      evidence: (a, b) => a.evidence.localeCompare(b.evidence) || byCat(a, b),
      notable: (a, b) => notable(a) - notable(b) || byCat(a, b),
      name: (a, b) => a.title.localeCompare(b.title),
      added: (a, b) => (a.source === 'built-in') - (b.source === 'built-in') || byCat(a, b),
    };
    list.sort(sorters[f.sort] || byCat);
    $('#tcards').innerHTML = list.length ? `<div class="cards">${list.map((t) => `
      <div class="card ${t.status === 'called' ? '' : 'nodata'}" data-id="${t.id}">
        <div class="top"><div class="t">${esc(t.title)}</div>${tierBadge(t.evidence, false, true)}</div>
        <div class="l">${t.status === 'called' ? esc(t.label) : 'Not determined'}</div>
        ${t.status === 'called' && t.flag === 'notable' ? `<div class="flag">${ICON.flag} Worth a closer look</div>` : ''}${t.qc && t.qc.level !== 'plausible' ? `<div style="margin-top:.35rem">${qcBadge(t.qc)}</div>` : ''}
        ${t.source !== 'built-in' ? `<div class="addedtag">${t.source === 'custom' ? 'Added by you' : 'From pack: ' + esc(t.source.slice(5))}</div>` : ''}
        <div class="g">${esc(t.category_name)} · ${esc(t.genes.join(', '))} · <span class="mono">${Object.entries(t.genotypes).map(([k, v2]) => `<span class="gt">${esc(k)} ${esc(v2)}${proxyNote(t, k)}</span>`).join(' · ')}</span></div>
      </div>`).join('')}</div>` : '<div class="empty">No traits match these filters.</div>';
    $$('#tcards .card').forEach((c) => c.addEventListener('click', () => openTrait(c.dataset.id)));
  };
  $$('.chip[data-cat]').forEach((c) => c.addEventListener('click', () => { f.cat = c.dataset.cat; $$('.chip[data-cat]').forEach((x) => x.classList.toggle('on', x === c)); draw(); }));
  $$('.tf').forEach((i) => i.addEventListener('change', () => { i.checked ? f.tiers.add(i.value) : f.tiers.delete(i.value); draw(); }));
  $('#notable').onchange = (e) => { f.notable = e.target.checked; draw(); };
  $('#tq').oninput = (e) => { f.q = e.target.value; draw(); };
  $('#tsort').value = f.sort;
  $('#tsort').onchange = (e) => { f.sort = e.target.value; draw(); };
  const rv = $('#reveal');
  if (rv) rv.onclick = async () => {
    const ok = await confirmModal('Reveal sensitive results?',
      `<p>This will show results such as your <b>APOE</b> type, which is associated with the risk of late-onset Alzheimer's disease.</p>
       <p>These results are probabilistic, not a diagnosis, and there is no treatment decision that depends on them. Many people with higher-risk
       types never develop the disease. Some people prefer not to know; a genetic counsellor can help if you're unsure.</p>`, 'Show them');
    if (!ok) return;
    await api('/api/sensitive', { method: 'POST', body: JSON.stringify({ include: true }) });
    resetData(); await ensure('summary'); renderShell(); route();
  };
  const hd = $('#hide');
  if (hd) hd.onclick = async () => { await api('/api/sensitive', { method: 'POST', body: JSON.stringify({ include: false }) }); resetData(); await ensure('summary'); renderShell(); route(); };
  draw();
  if (openId) openTrait(openId);
}

function openTrait(id) {
  const t = state.traits.find((x) => x.id === id);
  if (!t) return;
  openDrawer(`
    <div class="faint" style="margin-top:.2rem">${esc(t.category_name)}</div>
    <h1 style="margin-top:.2rem">${esc(t.title)}</h1>
    ${tierBadge(t.evidence, true)}
    <div class="panel" style="margin-top:1rem">
      <div style="font-size:1.1rem;font-weight:600">${t.status === 'called' ? esc(t.label) : 'Not determined'}</div>
      ${t.summary ? `<p class="muted" style="margin:.4rem 0 0">${esc(t.summary)}</p>` : ''}
      ${t.status === 'called' && t.flag === 'notable' ? `<div class="flag">${ICON.flag} Differs from the most common result. Not a diagnosis.</div>` : ''}
    </div>
    <dl class="kv">
      ${Object.entries(t.genotypes).map(([k, val]) => `<dt>${k.startsWith('rs') ? `<a href="#/snp/${esc(k)}" class="mono">${esc(k)}</a>` : esc(k)}</dt><dd class="mono">${esc(val)}</dd>`).join('')}
      <dt>Genes</dt><dd>${t.genes.map((g) => `<a href="#/gene/${encodeURIComponent(g)}">${esc(g)}</a>`).join(', ')}</dd>
      ${t.positions.map((p) => `<dt>Location</dt><dd><a href="#/chromosome/${p.chrom}/${Math.max(0, p.pos - 250000)}-${p.pos + 250000}">chr${esc(p.chrom)}:${fmt(p.pos)}</a></dd>`).join('')}
    </dl>
    ${Object.entries(t.proxies || {}).map(([rs, p]) => `<div class="notice" style="margin:.8rem 0">
      <b>${esc(rs)} was inferred from a proxy SNP</b>
      Your chip doesn't test ${esc(rs)}, but it does test <a href="#/snp/${esc(p.proxy)}" class="mono">${esc(p.proxy)}</a>, which is almost always inherited
      together with it. Your ${esc(p.proxy)} genotype <span class="mono">${esc(p.proxy_genotype)}</span> implies <span class="mono">${esc(p.inferred)}</span> at ${esc(rs)}.
      How reliably, by population group (1000 Genomes):
      <table class="data" style="margin-top:.5rem"><thead><tr><th>Population</th><th class="n">r²</th><th class="n">Exact genotype match</th></tr></thead><tbody>
      ${[['EUR', 'European'], ['AMR', 'Admixed American'], ['SAS', 'South Asian'], ['EAS', 'East Asian'], ['AFR', 'African']].map(([k, n2]) => p.r2[k] == null ? '' :
        `<tr><td>${n2}</td><td class="n">${p.r2[k].toFixed(2)}</td><td class="n">${pct(p.concordance[k], 1)}</td></tr>`).join('')}
      </tbody></table></div>`).join('')}
    ${t.qc && t.qc.level !== 'plausible' ? `<div class="notice" style="margin:.8rem 0"><b>${qcBadge(t.qc)}</b>${esc(t.qc.reason)}</div>` : ''}
    <h3>About</h3><p>${esc(t.description)}</p>
    ${t.caveats ? `<h3>Caveats</h3><p>${esc(t.caveats)}</p>` : ''}
    <h3>Evidence ${t.evidence}: ${esc(t.evidence_name)}</h3><p class="muted">${esc(state.tiers[t.evidence].blurb)}</p>
    <h3>Read more</h3>
    <p>${t.rsids.map((r) => `<a href="https://www.ncbi.nlm.nih.gov/snp/${esc(r)}" target="_blank" rel="noreferrer">dbSNP ${esc(r)}</a>`).join(' · ')}
      ${t.references.map((r) => ` · <a href="${esc(r.url)}" target="_blank" rel="noreferrer">${esc(r.title)}</a>`).join('')}</p>
    <p class="faint" style="font-size:.8rem">External links open public pages and reveal only which SNP you looked up, not your genotype.</p>`);
}

// ---- genes -------------------------------------------------------------------------
async function viewGenes() {
  const genes = await ensure('genes');
  let q = '', sortKey = 'score', asc = false;
  content().innerHTML = `
    <div class="pagehead"><div><h1>Genes</h1><div class="muted">Genes connected to at least one finding in your data: curated traits, ClinVar matches or GWAS associations.</div></div>
      <div class="spacer"></div><input type="search" id="gq" placeholder="Filter genes" style="padding:.42rem .7rem;border-radius:8px;border:1px solid var(--line);background:var(--surface-1)"></div>
    <div class="panel" style="padding:0;overflow:auto;max-height:calc(100vh - 220px)"><table class="data" id="gtable"></table></div>`;
  const score = (g) => g.traits.length * 100 + g.clinvar.length * 10 + g.gwas_traits.length;
  const cols = [['gene', 'Gene'], ['loc', 'Location'], ['traits', 'Curated traits'], ['clinvar', 'ClinVar'], ['gwas', 'GWAS traits'], ['snps', 'Your SNPs']];
  const val = {
    gene: (g) => g.gene, loc: (g) => CHROMS.indexOf(g.chrom) * 1e10 + g.pos, traits: (g) => g.traits.length,
    clinvar: (g) => g.clinvar.length, gwas: (g) => g.gwas_traits.length, snps: (g) => g.rsids.length, score,
  };
  const draw = () => {
    const ql = q.toLowerCase();
    const list = genes.filter((g) => !ql || g.gene.toLowerCase().includes(ql) || g.traits.some((t) => t.title.toLowerCase().includes(ql)));
    list.sort((a, b) => { const x = val[sortKey](a), y = val[sortKey](b); return (x < y ? -1 : x > y ? 1 : 0) * (asc ? 1 : -1); });
    $('#gtable').innerHTML = `<thead><tr>${cols.map(([k, n]) => `<th class="sort${['traits', 'clinvar', 'gwas', 'snps'].includes(k) ? ' n' : ''}" data-k="${k}">${n}${sortKey === k ? (asc ? ' ▲' : ' ▼') : ''}</th>`).join('')}</tr></thead>
      <tbody>${list.slice(0, 1000).map((g) => `<tr class="click" data-g="${esc(g.gene)}"><td><b>${esc(g.gene)}</b></td><td class="num">chr${esc(g.chrom)}:${fmt(g.pos)}</td>
        <td class="n">${g.traits.length ? `${g.traits.length} <span class="faint">${esc(g.traits.map((t) => t.title).join(', ')).slice(0, 60)}</span>` : ''}</td>
        <td class="n">${g.clinvar.length || ''}</td><td class="n">${g.gwas_traits.length || ''}</td><td class="n">${g.rsids.length}</td></tr>`).join('')}</tbody>`;
    $$('#gtable th').forEach((th) => th.addEventListener('click', () => { const k = th.dataset.k; if (sortKey === k) asc = !asc; else { sortKey = k; asc = k === 'gene' || k === 'loc'; } draw(); }));
    $$('#gtable tr[data-g]').forEach((tr) => tr.addEventListener('click', () => { location.hash = `#/gene/${encodeURIComponent(tr.dataset.g)}`; }));
  };
  $('#gq').oninput = (e) => { q = e.target.value; draw(); };
  draw();
}

async function viewGene(name) {
  let g;
  try { g = await api(`/api/gene/${encodeURIComponent(name)}`); } catch (e) {
    content().innerHTML = `<h1>${esc(name)}</h1><div class="empty">${esc(e.message)}. It may not be on your chip, or no installed database links it to a finding.</div>`; return;
  }
  await ensure('traits');
  const traits = state.traits.filter((t) => g.traits.some((x) => x.id === t.id));
  content().innerHTML = `
    <div class="pagehead"><div><div class="faint">Gene</div><h1>${esc(g.gene)}</h1>
      <div class="muted"><a href="#/chromosome/${g.chrom}/${Math.max(0, g.pos - 500000)}-${g.pos + 500000}">chr${esc(g.chrom)}:${fmt(g.pos)}</a> (nearest finding) ·
      <a href="https://www.ncbi.nlm.nih.gov/gene/?term=${encodeURIComponent(g.gene)}%5Bsym%5D+AND+human%5Borgn%5D" target="_blank" rel="noreferrer">NCBI Gene</a> ·
      <a href="https://medlineplus.gov/genetics/gene/${encodeURIComponent(g.gene.toLowerCase())}/" target="_blank" rel="noreferrer">MedlinePlus</a></div></div></div>
    <div class="tiles" style="margin-bottom:1rem">
      <div class="tile"><div class="v">${g.traits.length}</div><div class="k">curated traits</div></div>
      <div class="tile"><div class="v">${g.clinvar.length}</div><div class="k">ClinVar matches</div></div>
      <div class="tile"><div class="v">${g.gwas_traits.length}</div><div class="k">GWAS traits</div></div>
      <div class="tile"><div class="v">${g.rsids.length}</div><div class="k">your SNPs</div></div>
    </div>
    ${traits.length ? `<h2>Curated traits</h2><div class="cards" style="margin-bottom:1rem">${traits.map((t) => `<div class="card" data-href="#/traits/${t.id}"><div class="top"><div class="t">${esc(t.title)}</div>${tierBadge(t.evidence, false, true)}</div><div class="l">${esc(t.label || 'Not determined')}</div></div>`).join('')}</div>` : ''}
    <div class="grid2">
      ${g.clinvar.length ? `<div class="panel"><h2>ClinVar</h2><table class="data"><tbody>${g.clinvar.map((c) => `<tr class="click" data-href="#/snp/${esc(c.rsid)}"><td class="mono">${esc(c.rsid)}</td><td>${esc(c.significance)}</td><td>${'★'.repeat(c.stars)}</td></tr>`).join('')}</tbody></table></div>` : ''}
      ${g.gwas_traits.length ? `<div class="panel"><h2>GWAS traits</h2>${g.gwas_traits.slice(0, 60).map((t) => `<a class="chip" style="display:inline-block;margin:.15rem;color:var(--text-primary)" href="#/gwas/${encodeURIComponent(t)}">${esc(t)}</a>`).join('')}</div>` : ''}
      <div class="panel"><h2>Your SNPs in this gene's findings</h2>${g.rsids.map((r) => `<a class="mono" href="#/snp/${esc(r)}">${esc(r)}</a>`).join(' · ')}</div>
    </div>`;
}





// ---- genetic origins & world map ------------------------------------------------------------
const GROUP_COLOR = { AFR: 'var(--series-1)', EUR: 'var(--series-2)', EAS: 'var(--series-3)', SAS: 'var(--series-4)',
  NAT: 'var(--series-5)', ADM: 'var(--text-muted)' };
const GROUP_NAME = { AFR: 'Sub-Saharan African', EUR: 'European', EAS: 'East Asian', SAS: 'South Asian',
  NAT: 'Indigenous American', ADM: 'Admixed reference samples' };
let WORLD = null;
async function world() { if (!WORLD) WORLD = await (await fetch('/world.json')).json(); return WORLD; }

// Equal Earth projection (Šavrič, Patterson & Jenny 2018): equal-area, so regions keep honest sizes.
function equalEarth(lon, lat) {
  const A1 = 1.340264, A2 = -0.081106, A3 = 0.000893, A4 = 0.003796, M = Math.sqrt(3) / 2;
  const l = (lon * Math.PI) / 180, p = (lat * Math.PI) / 180;
  const t = Math.asin(M * Math.sin(p)), t2 = t * t, t6 = t2 * t2 * t2;
  const x = (l * Math.cos(t)) / (M * (A1 + 3 * A2 * t2 + t6 * (7 * A3 + 9 * A4 * t2)));
  const y = t * (A1 + A2 * t2 + t6 * (A3 + A4 * t2));
  return [x, y];
}
const ancState = { layer: 'origins', variant: null, mt: true, y: true, t: 600, story: null, ancient: false, langs: false, land: false };

function regionalPanel(r) {
  if (!r) return '';
  if (r.status !== 'ok') return `<div class="empty" style="margin-bottom:1rem">${r.status === 'too_few_markers'
    ? `Too few markers shared with the worldwide reference set (${fmt(r.markers)}).` : 'The regional estimate could not be computed.'}</div>`;
  const shown = r.regions.filter((x) => x.share >= 0.01);
  const macros = r.macro.filter((m) => shown.some((x) => x.macro === m.code));
  return `<div class="panel" style="margin-bottom:1rem"><div class="regionhead"><h2>Regional origins</h2>
      <span class="faint">Worldwide reference set · ${fmt(Object.values(r.sizes).reduce((a, b) => a + b, 0))} people in ${Object.keys(r.sizes).length} regions</span></div>
    ${legend(r.macro.filter((m) => m.share >= 0.005).map((m) => ({ label: m.name, color: MACRO_COLOR[m.code], value: pct(m.share, 0) })))}
    ${segBar(shown.map((x) => ({ label: x.name, value: x.share, color: MACRO_COLOR[x.macro] })), 30)}
    <div class="regioncols">${macros.map((m) => `<div><h3 class="nw"><span class="kind-dot" style="background:${MACRO_COLOR[m.code]}"></span>${esc(m.name)}
        <span class="faint num">${pct(m.share, 0)}</span></h3>
      ${shown.filter((x) => x.macro === m.code).map((x) => `<div class="orow${x.share < 0.05 ? ' lowconf' : ''}" style="grid-template-columns:minmax(0,1fr) 5rem 2.8rem 4.8rem">
        <span class="ol ell" data-tip="${esc(`<b>${esc(x.name)}</b>${fmt(r.sizes[x.code])} reference people`)}">${esc(x.name)}</span>
        <span class="ob"><i style="width:${(x.share / shown[0].share) * 100}%;background:${MACRO_COLOR[x.macro]}"></i></span>
        <span class="ov num">${pct(x.share, 0)}</span><span class="faint num nw" style="text-align:right">${pct(x.ci90[0], 0)}–${pct(x.ci90[1], 0)}</span></div>`).join('')}</div>`).join('')}</div>
    <p class="faint" style="font-size:.8rem;margin:.6rem 0 0">${fmt(r.markers)} of the ${fmt(r.shared)} markers your chip shares with the reference set (most informative first).
      Right-hand numbers are 90% ranges from resampling markers. Neighbouring regions overlap genetically, so splits between them are less certain than the totals.
      ${esc(r.citation)}</p></div>`;
}

async function viewOrigins() {
  const [d, w, story] = await Promise.all([api('/api/origins'), world(), api('/api/story').catch(() => null)]);
  d.story = story;
  const est = d.estimate;
  const ok = est && est.status === 'ok';
  const carried = d.variants.filter((v) => v.your_copies);
  if (!ancState.variant && carried.length) ancState.variant = carried[0].rsid;
  content().innerHTML = `
    <div class="pagehead"><div><h1>Genetic origins & world map</h1>
      <div class="muted">Where your DNA most resembles reference populations, where your direct maternal and paternal lines come from,
      and how the variants you carry are distributed around the world.</div></div></div>
    <div class="notice" style="margin-bottom:1rem"><b>What these origin estimates are, and aren't.</b>
      They measure statistical similarity to reference people living in each region today. They are not race, ethnicity, nationality or community
      membership, and they don't define identity. Some populations still have no public reference group (for example, too few Ashkenazi Jewish samples are
      public), so people with that ancestry appear as mixtures of the nearest regions.</div>
    ${regionalPanel(d.regional)}
    ${!ok ? `<div class="empty">${est ? `Too few origin-informative markers on your chip (${fmt(est.markers)} of ${fmt(est.panel)}).` : 'The origins reference panel is not installed in this build.'}</div>` : `
    <div class="grid2">
      <div class="panel"><h2>Continental estimate <span class="faint" style="font-weight:400">(1000 Genomes)</span></h2>
        ${legend(est.continental.filter((c) => c.share >= 0.005).map((c) => ({ label: c.name, color: GROUP_COLOR[c.code], value: pct(c.share, 0) })))}
        ${segBar(est.continental.map((c) => ({ label: c.name, value: c.share, color: GROUP_COLOR[c.code] })), 30)}
        <table class="data" style="margin-top:.8rem"><thead><tr><th>Group</th><th class="n">Estimate</th><th class="n">90% range</th></tr></thead><tbody>
          ${est.continental.map((c) => `<tr class="${c.share > 0 && c.share < 0.1 ? 'lowconf' : ''}"><td><span class="kind-dot" style="background:${GROUP_COLOR[c.code]}"></span>${esc(c.name)}</td>
            <td class="n">${pct(c.share, 1)}${c.share >= 0.005 && c.share < 0.1 ? ' <span class="faint">(low confidence)</span>' : ''}</td><td class="n faint">${pct(c.ci90[0], 0)}–${pct(c.ci90[1], 0)}</td></tr>`).join('')}</tbody></table>
        <p class="faint" style="font-size:.8rem;margin-bottom:0">${fmt(est.markers)} origin-informative markers from your chip (panel of ${fmt(est.panel)}).
          Supervised admixture model; ranges from resampling markers.</p>
        <div class="notice" style="margin-top:.7rem"><b>Small shares are often artifacts.</b> This older estimate only has 1000 Genomes references, which
          lack Central and Eastern European, Middle Eastern, North African and Central Asian samples. When your ancestry isn't represented, it adds small extra
          components to make up the difference. The regional estimate above has those references.</div></div>
      <div class="panel"><h2>Closest reference populations</h2>
        <p class="muted" style="margin-top:0">Your DNA modelled as a mix of all 21 unadmixed reference populations. Neighbouring populations are genetically close,
          so the split between them is less certain than the continental total.</p>
        ${est.populations.filter((p) => p.share >= 0.01).slice(0, 8).map((p) => `<div class="orow you" style="grid-template-columns:minmax(0,20rem) 1fr 3.2rem">
          <span class="ol ell" data-tip="${esc(p.name)}"><span class="kind-dot" style="background:${GROUP_COLOR[p.group]}"></span>${esc(p.name)}</span>
          <span class="ob"><i style="width:${p.share * 100}%;background:${GROUP_COLOR[p.group]}"></i></span><span class="ov num">${pct(p.share, 0)}</span></div>`).join('')}
      </div>
    </div>`}
    <div class="panel" style="margin-top:1rem">
      <div class="maptools">
        <label class="lyr">Map shows <select id="lsel">${[['origins', 'Your origins'], ['history', 'Human history (time slider)'], ['archaic', 'Neanderthal & Denisovan DNA'],
            ['selection', 'Selection stories'], ['variant', 'A variant around the world'], ['studies', 'Where GWAS participants came from']]
            .map(([k, n]) => `<option value="${k}" ${ancState.layer === k ? 'selected' : ''}>${n}</option>`).join('')}</select></label>
        ${d.paths.mt ? `<label><input type="checkbox" id="lmt" ${ancState.mt ? 'checked' : ''}> Maternal line (${esc(d.paths.mt.haplogroup)})</label>` : ''}
        ${d.paths.y ? `<label><input type="checkbox" id="ly" ${ancState.y ? 'checked' : ''}> Paternal line (${esc(d.paths.y.haplogroup)})</label>` : ''}
        <select id="ssel" style="${ancState.layer === 'selection' ? '' : 'display:none'}">${(story && story.stories || []).map((s2) =>
          `<option value="${esc(s2.rsid)}" ${s2.rsid === ancState.story ? 'selected' : ''}>${esc(s2.title)}</option>`).join('')}</select>
        <select id="vsel" style="${ancState.layer === 'variant' ? '' : 'display:none'}">${d.variants.map((v) =>
          `<option value="${esc(v.rsid)}" ${v.rsid === ancState.variant ? 'selected' : ''}>${esc(v.title)}${v.your_copies ? ' (you carry it)' : ''}</option>`).join('')}</select>
      </div>
      <div class="maptools overlays"><span class="faint">Overlays:</span>
        <label><input type="checkbox" id="oanc" ${ancState.ancient ? 'checked' : ''}> Famous ancient genomes</label>
        <label><input type="checkbox" id="oland" ${ancState.land ? 'checked' : ''}> Ice Age land bridges</label>
        <label><input type="checkbox" id="olang" ${ancState.langs ? 'checked' : ''}> Language families</label>
      </div>
      <div id="timebar" style="${ancState.layer === 'history' ? '' : 'display:none'}">
        <input type="range" id="tslider" min="0" max="1000" value="${ancState.t}" aria-label="Years ago">
        <div class="timelabel"><span>300,000 years ago</span><b id="tval"></b><span>today</span></div></div>
      <div id="maplegend"></div>
      <div class="chart" id="map"></div>
      <div id="mapside"></div>
      <p class="faint" style="font-size:.8rem;margin:.4rem 0 0" id="mapnote"></p>
    </div>
    <div class="grid2" style="margin-top:1rem">
      <div class="panel"><h2>Your variants across populations</h2>
        <p class="muted" style="margin-top:0">How common the allele behind each curated trait is in each continental reference group. Disease risk differs between
          groups largely because allele frequencies differ, not because the same genotype acts differently.</p>
        ${variantTable(d.variants)}
      </div>
      <div class="panel"><h2>Who genetic studies are about</h2>${studyPanel(d.studies)}</div>
    </div>
    <div class="panel" style="margin-top:1rem"><h2>Research and community resources</h2>
      <div class="resgrid">${d.resources.map((g) => `<div><h3>${esc(g.group)}</h3>${g.items.map((it) =>
        `<p class="res"><a href="${esc(it.url)}" target="_blank" rel="noreferrer">${esc(it.name)}</a><br><span class="muted">${esc(it.about)}</span></p>`).join('')}</div>`).join('')}</div>
      <p class="faint" style="font-size:.8rem">External sites; Gene Browser isn't affiliated with them and sends them nothing about you.</p></div>`;

  const redraw = () => drawMap($('#map'), w, d);
  $('#lsel').addEventListener('change', (e) => {
    ancState.layer = e.target.value;
    $('#vsel').style.display = ancState.layer === 'variant' ? '' : 'none';
    $('#ssel').style.display = ancState.layer === 'selection' ? '' : 'none';
    $('#timebar').style.display = ancState.layer === 'history' ? '' : 'none'; redraw(); });
  [['oanc', 'ancient'], ['oland', 'land'], ['olang', 'langs']].forEach(([id, key]) => {
    $('#' + id).onchange = (e) => { ancState[key] = e.target.checked; redraw(); }; });
  $('#ssel').onchange = (e) => { ancState.story = e.target.value; redraw(); };
  $('#tslider').addEventListener('input', (e) => { ancState.t = +e.target.value; redraw(); });
  if ($('#lmt')) $('#lmt').onchange = (e) => { ancState.mt = e.target.checked; redraw(); };
  if ($('#ly')) $('#ly').onchange = (e) => { ancState.y = e.target.checked; redraw(); };
  $('#vsel').onchange = (e) => { ancState.variant = e.target.value; redraw(); };
  $$('[data-variant]').forEach((tr) => tr.addEventListener('click', () => {
    ancState.layer = 'variant'; ancState.variant = tr.dataset.variant; viewOrigins().then(() => $('#map').scrollIntoView({ behavior: 'smooth', block: 'center' })); }));
  redraw();
}

function variantTable(vars) {
  if (!vars.length) return '<p class="muted">No population data for curated variants in this build.</p>';
  const groups = ['AFR', 'EUR', 'EAS', 'SAS'];
  const members = { AFR: ['YRI', 'LWK', 'GWD', 'MSL', 'ESN'], EUR: ['CEU', 'TSI', 'FIN', 'GBR', 'IBS'], EAS: ['CHB', 'JPT', 'CHS', 'CDX', 'KHV'], SAS: ['GIH', 'PJL', 'BEB', 'STU', 'ITU'] };
  const gf = (v, g) => members[g].reduce((a, p) => a + (v.freqs[p] || 0), 0) / members[g].length;
  const rows = vars.slice().sort((a, b) => (b.your_copies || 0) - (a.your_copies || 0));
  return `<div style="max-height:420px;overflow:auto"><table class="data"><thead><tr><th>Trait</th><th>Allele</th><th class="n">You</th>
    ${groups.map((g) => `<th class="n" title="${GROUP_NAME[g]}"><span class="kind-dot" style="background:${GROUP_COLOR[g]}"></span>${g}</th>`).join('')}<th class="n">PEL</th></tr></thead><tbody>
    ${rows.map((v) => `<tr class="click" data-variant="${esc(v.rsid)}"><td>${esc(v.title)}</td><td class="mono">${esc(v.allele)}</td>
      <td class="n">${v.your_copies == null ? '–' : v.your_copies}</td>
      ${groups.map((g) => `<td class="n">${pct(gf(v, g), 0)}</td>`).join('')}<td class="n">${pct(v.freqs.PEL || 0, 0)}</td></tr>`).join('')}</tbody></table></div>
    <p class="faint" style="font-size:.8rem;margin-bottom:0">Allele frequency in 1000 Genomes groups (PEL = Peruvians in Lima, mostly Indigenous American). Click a row to map it.</p>`;
}

function studyPanel(st) {
  if (!st) return `<p class="muted">Install the study-ancestry table with <code class="cmd">genebrowser db fetch gwas</code> to see who GWAS participants were.</p>`;
  const total = st.ancestries.reduce((a, b) => a + b.n, 0) || 1;
  return `<p class="muted" style="margin-top:0">Participants in GWAS Catalog studies by reported broad ancestry. Findings transfer best to people who resemble
    the people studied, which is why results are less certain for under-represented groups.</p>
    ${st.ancestries.slice(0, 10).map((a) => `<div class="orow" style="grid-template-columns:minmax(0,14rem) 1fr 3.2rem">
      <span class="ol" style="white-space:normal">${esc(a.ancestry === 'NR' ? 'Not reported' : a.ancestry)}</span><span class="ob"><i style="width:${(a.n / st.ancestries[0].n) * 100}%"></i></span>
      <span class="ov num">${pct(a.n / total, 1)}</span></div>`).join('')}`;
}

function drawMap(el, w, d) {
  const W = Math.max(640, el.clientWidth || 1000), sx = W / (2 * 2.7066), H = Math.round(sx * 2 * 1.3173) + 8;
  const P = (lon, lat) => { const [x, y] = equalEarth(lon, lat); return [W / 2 + x * sx, H / 2 - y * sx]; };
  const st = d.studies;
  const studyN = {};
  if (st) st.countries.forEach((c) => { studyN[(c.country || '').toLowerCase()] = c.n; });
  const smax = Math.max(1, ...Object.values(studyN));
  let s = '';
  // graticule outline
  let outline = '';
  for (let lat = -90; lat <= 90; lat += 5) { const [x, y] = P(180, lat); outline += (lat === -90 ? 'M' : 'L') + x.toFixed(1) + ',' + y.toFixed(1); }
  for (let lat = 90; lat >= -90; lat -= 5) { const [x, y] = P(-180, lat); outline += 'L' + x.toFixed(1) + ',' + y.toFixed(1); }
  s += `<path d="${outline}Z" fill="var(--surface-0)" stroke="var(--line)"/>`;
  w.countries.forEach((c) => {
    let dpath = '';
    c.r.forEach((ring) => { ring.forEach(([lon, lat], i) => { const [x, y] = P(lon, lat); dpath += (i ? 'L' : 'M') + x.toFixed(1) + ',' + y.toFixed(1); }); dpath += 'Z'; });
    let fill = 'var(--surface-2)', tip = esc(c.n || '');
    if (ancState.layer === 'studies' && st) {
      const n = studyN[(c.n || '').toLowerCase()];
      if (n) { fill = SEQ(Math.log10(n) / Math.log10(smax)); tip = esc(`<b>${esc(c.n)}</b>${fmt(n)} GWAS participants recruited`); }
    }
    s += `<path d="${dpath}" fill="${fill}" stroke="var(--line)" stroke-width=".5" data-tip="${tip}"/>`;
  });
  const legendItems = [];
  if (ancState.layer === 'origins' && d.estimate && d.estimate.status === 'ok') {
    const share = {}; d.estimate.populations.forEach((p) => { share[p.code] = p; });
    d.sites.forEach((site) => {
      const p = share[site.code];
      const v = p ? p.share : 0;
      const [x, y] = P(site.lon, site.lat);
      const r = 3 + Math.sqrt(v) * 26;
      s += `<circle cx="${x}" cy="${y}" r="${r}" fill="${GROUP_COLOR[site.group]}" fill-opacity="${site.group === 'ADM' ? 0.35 : 0.75}" stroke="var(--surface-1)" stroke-width="1.5"
        data-tip="${esc(`<b>${esc(site.name)}</b>${p ? `Your model share: ${pct(v, 1)}` : 'Admixed sample (not used as a reference)'}${site.note ? `<br><span class="faint">${esc(site.note)}</span>` : ''}`)}"/>`;
    });
    const nat = share.NAT;
    if (nat) { const [x, y] = P(-70, -5); s += `<circle cx="${x}" cy="${y}" r="${3 + Math.sqrt(nat.share) * 26}" fill="${GROUP_COLOR.NAT}" fill-opacity=".75" stroke="var(--surface-1)" stroke-width="1.5"
      data-tip="${esc(`<b>Indigenous American (approximated)</b>Your model share: ${pct(nat.share, 1)}<br><span class="faint">Estimated from the Peruvian sample; no unadmixed reference</span>`)}"/>`; }
    ['AFR', 'EUR', 'EAS', 'SAS', 'NAT', 'ADM'].forEach((g) => legendItems.push({ label: GROUP_NAME[g], color: GROUP_COLOR[g] }));
    $('#mapnote').textContent = 'Circle size = how much of your DNA the model attributes to each reference sample. Locations are where samples were collected (or, for diaspora samples, their origin region).';
  } else if (ancState.layer === 'variant') {
    const v = d.variants.find((x) => x.rsid === ancState.variant) || d.variants[0];
    if (v) {
      d.sites.forEach((site) => {
        const f = v.freqs[site.code] || 0; const [x, y] = P(site.lon, site.lat);
        s += `<circle cx="${x}" cy="${y}" r="${2 + Math.sqrt(f) * 22}" fill="var(--series-1)" fill-opacity=".7" stroke="var(--surface-1)" stroke-width="1.5"
          data-tip="${esc(`<b>${esc(site.name)}</b>${esc(v.allele)} allele frequency: ${pct(f, 1)}`)}"/>`;
        if (f >= 0.15) s += `<text x="${x}" y="${y + 3.5}" text-anchor="middle" class="maplabel">${Math.round(f * 100)}</text>`;
      });
      $('#mapnote').textContent = `${v.title}: frequency of the ${v.allele} allele (${v.rsid}) in each 1000 Genomes population. Numbers are percent. ${v.your_copies == null ? '' : `You carry ${v.your_copies} cop${v.your_copies === 1 ? 'y' : 'ies'}.`}`;
    }
    legendItems.push({ label: 'Circle area = allele frequency', color: 'var(--series-1)' });
  } else if (ancState.layer === 'archaic') {
    const ov = d.overlays;
    ov.archaic.forEach((a) => {
      const [x, y] = P(a.lon, a.lat), nm = (a.neanderthal[0] + a.neanderthal[1]) / 2, dn = (a.denisovan[0] + a.denisovan[1]) / 2;
      const tip = esc(`<b>${esc(a.region)}</b>Neanderthal: ${a.neanderthal[0]}–${a.neanderthal[1]}% of the genome<br>Denisovan: ${a.denisovan[0]}–${a.denisovan[1]}%`);
      s += `<circle cx="${x - 9}" cy="${y}" r="${3 + Math.sqrt(nm) * 9}" fill="var(--series-2)" fill-opacity=".8" stroke="var(--surface-1)" stroke-width="1.5" data-tip="${tip}"/>`;
      s += `<circle cx="${x + 9}" cy="${y}" r="${3 + Math.sqrt(dn) * 9}" fill="var(--series-3)" fill-opacity=".8" stroke="var(--surface-1)" stroke-width="1.5" data-tip="${tip}"/>`;
    });
    ov.archaic_sites.forEach((site) => {
      const [x, y] = P(site.lon, site.lat);
      s += `<path d="M${x},${y - 7}L${x + 6},${y + 5}L${x - 6},${y + 5}Z" fill="${site.who === 'neanderthal' ? 'var(--series-2)' : 'var(--series-3)'}" stroke="var(--text-primary)" stroke-width="1"
        data-tip="${esc(`<b>${esc(site.name)}</b>~${fmtYears(site.years[0])}–${fmtYears(site.years[1])} years ago<br>${esc(site.text)}<br><span class="faint">${esc(site.source)}</span>`)}"/>`;
    });
    legendItems.push({ label: 'Neanderthal DNA (circle) / site (triangle)', color: 'var(--series-2)' }, { label: 'Denisovan DNA (circle) / site (triangle)', color: 'var(--series-3)' });
    $('#mapnote').textContent = 'Circle area = typical share of the genome from each archaic group (hover for ranges). ' + ov.archaic_note;
    $('#mapside').innerHTML = `<p class="muted" style="margin:0">Everyone outside Africa carries a little Neanderthal DNA from encounters roughly 50,000 years ago; people in New Guinea,
      Australia and the Philippines also carry substantial Denisovan DNA. Some of these inherited pieces still matter today, for example Tibetans' high-altitude EPAS1 variant (Denisovan)
      and immune-gene variants. Your own file can't measure your exact percentage; chip markers aren't chosen to detect archaic segments.</p>`;
  } else if (ancState.layer === 'selection' && d.story) {
    const st2 = d.story.stories.find((x) => x.rsid === ancState.story) || d.story.stories[0];
    if (st2) {
      ancState.story = st2.rsid;
      d.sites.forEach((site) => {
        const f = st2.freqs[site.code] || 0; const [x, y] = P(site.lon, site.lat);
        s += `<circle cx="${x}" cy="${y}" r="${2 + Math.sqrt(f) * 22}" fill="var(--series-3)" fill-opacity=".75" stroke="var(--surface-1)" stroke-width="1.5"
          data-tip="${esc(`<b>${esc(site.name)}</b>${esc(st2.gene)} ${esc(st2.allele)}: ${pct(f, 1)}`)}"/>`;
        if (f >= 0.15) s += `<text x="${x}" y="${y + 3.5}" text-anchor="middle" class="maplabel">${Math.round(f * 100)}</text>`;
      });
      $('#mapnote').textContent = `${st2.title} (${st2.gene}): frequency of the adaptive allele in each population (percent).`;
      $('#mapside').innerHTML = storyCard(st2, true);
    }
    legendItems.push({ label: 'Circle area = frequency of the adaptive allele', color: 'var(--series-3)' });
  } else if (ancState.layer === 'history' && d.story) {
    const t = yearsAt(ancState.t);
    $('#tval').textContent = `${fmtYears(t)} years ago`;
    const H2 = d.story.history;
    if (t <= 26000 && t >= 15000) {
      H2.ice.forEach((ice) => {
        const dp = ice.ring.map(([lon, lat], i) => { const [x, y] = P(lon, lat); return (i ? 'L' : 'M') + x.toFixed(1) + ',' + y.toFixed(1); }).join('') + 'Z';
        s += `<path d="${dp}" fill="var(--seq-1)" fill-opacity=".55" stroke="var(--seq-3)" stroke-dasharray="3 3" data-tip="${esc(`<b>${esc(ice.name)}</b>Approximate extent at the Last Glacial Maximum`)}"/>`;
      });
    }
    const active = [];
    H2.events.forEach((ev) => {
      if (ev.start < t) return; // hasn't happened yet
      const on = ev.end <= t;   // ongoing at this moment
      if (on) active.push(ev);
      const col = on ? 'var(--series-2)' : 'var(--text-muted)';
      const tip = esc(`<b>${esc(ev.title)}</b>${fmtYears(ev.start)}–${fmtYears(ev.end)} years ago${ev.debated ? ' · debated' : ''}<br>${esc(ev.text)}<br><span class="faint">${esc(ev.source)}</span>`);
      if (ev.kind === 'route') {
        const pts = ev.route.map(([lat, lon]) => P(lon, lat));
        s += `<path d="${pts.map(([x, y], i) => (i ? 'L' : 'M') + x.toFixed(1) + ',' + y.toFixed(1)).join('')}" fill="none" stroke="${col}" stroke-width="${on ? 3 : 1.5}"
          stroke-linecap="round" stroke-linejoin="round" opacity="${on ? 0.95 : 0.5}" marker-end="url(#arrow2)" data-tip="${tip}"/>`;
      } else if (ev.kind === 'place') {
        const [x, y] = P(ev.lon, ev.lat);
        s += `<rect x="${x - 5}" y="${y - 5}" width="10" height="10" transform="rotate(45 ${x} ${y})" fill="${col}" opacity="${on ? 1 : 0.55}" stroke="var(--surface-1)" data-tip="${tip}"/>`;
        if (on) s += `<text x="${x + 9}" y="${y + 4}" class="maplabel strong">${esc(ev.title)}</text>`;
      } else if (ev.kind === 'places') {
        ev.places.forEach(([lat, lon, nm]) => { const [x, y] = P(lon, lat);
          s += `<circle cx="${x}" cy="${y}" r="5" fill="${col}" opacity="${on ? 1 : 0.5}" data-tip="${esc(`<b>${esc(nm)}</b>${esc(ev.title)}`)}"/>`; });
      }
    });
    $('#mapnote').textContent = 'Drag the slider through time. Orange = happening at this moment, grey = earlier. ' + H2.note;
    $('#mapside').innerHTML = active.length ? `<div class="evlist">${active.map((ev) => `<div class="ev"><b>${esc(ev.title)}</b>
      <span class="faint">${fmtYears(ev.start)}–${fmtYears(ev.end)} years ago</span>${ev.debated ? ' <span class="debated">debated</span>' : ''}
      <div class="muted">${esc(ev.text)}</div><div class="faint" style="font-size:.78rem">${esc(ev.source)}</div></div>`).join('')}</div>`
      : '<p class="faint">No major event in the dataset at this exact time. Keep scrubbing.</p>';
    legendItems.push({ label: 'Happening now', color: 'var(--series-2)' }, { label: 'Earlier', color: 'var(--text-muted)' }, { label: 'Ice sheets (LGM)', color: 'var(--seq-1)' });
  } else if (ancState.layer === 'studies') {
    $('#mapnote').textContent = st ? 'Shading = number of GWAS participants recruited in each country (log scale). Many large studies recruit in a few countries.' : 'Study recruitment data not installed.';
    legendItems.push({ label: 'Few participants', color: 'var(--seq-1)' }, { label: 'Many participants', color: 'var(--seq-6)' });
  }
  // lineage paths
  const line = (pts, dash, label) => {
    if (!pts || pts.length < 2) return;
    const xy = pts.map((p) => P(p.lon, p.lat));
    s += `<path d="${xy.map(([x, y], i) => (i ? 'L' : 'M') + x.toFixed(1) + ',' + y.toFixed(1)).join('')}" fill="none" stroke="var(--text-primary)" stroke-width="2"
      ${dash ? 'stroke-dasharray="6 4"' : ''} stroke-linejoin="round" marker-end="url(#arrow)" opacity=".85"/>`;
    pts.forEach((p, i) => { const [x, y] = xy[i];
      s += `<circle cx="${x}" cy="${y}" r="4" fill="var(--surface-1)" stroke="var(--text-primary)" stroke-width="1.5"
        data-tip="${esc(`<b>${esc(label)}: ${esc(p.branches.join(', '))}</b>${esc(p.region)} (approximate)`)}"/>`; });
    const [lx, ly] = xy[xy.length - 1];
    s += `<text x="${lx + 7}" y="${ly - 7}" class="maplabel strong">${esc(label)}</text>`;
  };
  // ---- overlays (drawn under lineage lines) ----
  const tNow = ancState.layer === 'history' ? yearsAt(ancState.t) : null;
  const ov = d.overlays;
  if (ov && (ancState.land || (tNow && tNow <= 26000 && tNow >= 8000))) {
    ov.land.forEach((lb) => {
      if (tNow && (tNow > lb.years[0] || tNow < lb.years[1])) return;
      const [x, y] = P(lb.lon, lb.lat);
      s += `<ellipse cx="${x}" cy="${y}" rx="22" ry="11" fill="var(--series-4)" fill-opacity=".45" stroke="var(--series-4)" stroke-dasharray="3 2"
        data-tip="${esc(`<b>${esc(lb.name)}</b>Exposed ~${fmtYears(lb.years[0])}–${fmtYears(lb.years[1])} years ago<br>${esc(lb.text)}<br><span class="faint">${esc(ov.land_note)}</span>`)}"/>
        <text x="${x}" y="${y + 3.5}" text-anchor="middle" class="maplabel">${esc(lb.name)}</text>`;
    });
  }
  if (ov && ancState.ancient) {
    ov.ancient.forEach((g) => {
      if (tNow && g.years < tNow) return; // not alive yet at this point of the slider
      const [x, y] = P(g.lon, g.lat);
      s += `<g data-tip="${esc(`<b>${esc(g.name)}</b>~${fmtYears(g.years)} years ago<br>${esc(g.text)}<br><span class="faint">${esc(g.source)}</span>`)}">
        <circle cx="${x}" cy="${y}" r="9" fill="transparent"/><path d="M${x - 5},${y - 5}h10v10h-10z" fill="var(--surface-1)" stroke="var(--text-primary)" stroke-width="1.5"/>
        <path d="M${x - 2.5},${y}h5M${x},${y - 2.5}v5" stroke="var(--text-primary)" stroke-width="1.2"/></g>`;
    });
    legendItems.push({ label: 'Ancient genome (hover)', color: 'var(--surface-1)' });
  }
  if (ov && ancState.langs) {
    ov.languages.forEach((l) => {
      const [x, y] = P(l.lon, l.lat);
      s += `<text x="${x}" y="${y}" text-anchor="middle" class="maplabel lang" data-tip="${esc(`<b>${esc(l.name)}</b>${esc(l.about)}<br><span class="faint">${esc(ov.lang_note)}</span>`)}">${esc(l.name)}</text>`;
    });
  }
  // In history mode, lineage lines grow with time using dated branch steps.
  const timed = (kind) => {
    const tl = d.story && d.story.timelines && d.story.timelines[kind];
    if (ancState.layer !== 'history' || !tl) return null;
    const t = yearsAt(ancState.t), pts = [];
    tl.steps.forEach((st3) => { if (st3.lat == null || (st3.years != null && st3.years < t)) return;
      const last = pts[pts.length - 1];
      if (last && last.lat === st3.lat && last.lon === st3.lon) { last.branches.push(st3.id); return; }
      pts.push({ lat: st3.lat, lon: st3.lon, region: st3.region, branches: [st3.id] }); });
    return pts;
  };
  if (ancState.mt && d.paths.mt) { line(timed('mt') || d.paths.mt.points, false, `Maternal ${d.paths.mt.haplogroup}`); legendItems.push({ label: 'Maternal line (solid)', color: 'var(--text-primary)' }); }
  if (ancState.y && d.paths.y) { line(timed('y') || d.paths.y.points, true, `Paternal ${d.paths.y.haplogroup}`); legendItems.push({ label: 'Paternal line (dashed)', color: 'var(--text-primary)' }); }
  if (!['selection', 'history'].includes(ancState.layer)) $('#mapside').innerHTML = '';
  el.innerHTML = `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="World map">
    <defs><marker id="arrow" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse">
      <path d="M0,0L10,5L0,10z" fill="var(--text-primary)"/></marker>
      <marker id="arrow2" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="6" markerHeight="6" orient="auto-start-reverse">
      <path d="M0,0L10,5L0,10z" fill="var(--series-2)"/></marker></defs>${s}</svg>`;
  $('#maplegend').innerHTML = legend(legendItems);
  if ((ancState.mt && d.paths.mt) || (ancState.y && d.paths.y)) {
    $('#mapnote').textContent += ' Lineage lines are illustrative routes between approximate branch origins; real migrations were gradual and their details are debated.';
  }
}


// ---- human story -----------------------------------------------------------------------
const yearsAt = (v) => Math.round(Math.exp(Math.log(300000) + (Math.log(100) - Math.log(300000)) * (v / 1000)));
const sliderFor = (years) => Math.round(1000 * (Math.log(years) - Math.log(300000)) / (Math.log(100) - Math.log(300000)));
const fmtYears = (y) => (y == null ? '?' : y >= 10000 ? `${(Math.round(y / 100) * 100).toLocaleString()}` : `${(Math.round(y / 50) * 50).toLocaleString()}`);
const SRC_TAG = { YFull: 'YFull estimate', literature: 'literature range', interpolated: 'approximate (between dated branches)',
  'literature (upper bound)': 'literature (upper bound)', 'YFull (nearest dated ancestor)': 'YFull (nearest dated ancestor)' };

function storyCard(st, compact = false) {
  const groups = { AFR: ['YRI', 'LWK', 'GWD', 'MSL', 'ESN'], EUR: ['CEU', 'TSI', 'FIN', 'GBR', 'IBS'], EAS: ['CHB', 'JPT', 'CHS', 'CDX', 'KHV'], SAS: ['GIH', 'PJL', 'BEB', 'STU', 'ITU'], AMR: ['PEL'] };
  const gname = { AFR: 'African', EUR: 'European', EAS: 'East Asian', SAS: 'South Asian', AMR: 'Peruvian' };
  const rows = Object.entries(groups).map(([g, m]) => [g, m.reduce((a, p) => a + (st.freqs[p] || 0), 0) / m.length]);
  return `<div class="${compact ? 'panel' : 'card'} story" ${compact ? '' : `data-story="${esc(st.rsid)}"`}>
    <div class="top"><div class="t">${esc(st.title)}</div><span class="modetag">${esc(st.gene)}</span></div>
    <div class="s"><b>Selective pressure:</b> ${esc(st.pressure)}${st.debated ? ' <span class="debated">debated</span>' : ''}</div>
    <p class="s">${esc(st.story)}</p>
    ${rows.map(([g, f]) => `<div class="orow" style="grid-template-columns:minmax(0,11rem) 1fr 3rem"><span class="ol" style="white-space:normal">${gname[g]}</span>
      <span class="ob"><i style="width:${f * 100}%;background:var(--series-3)"></i></span><span class="ov num">${pct(f, 0)}</span></div>`).join('')}
    <div class="g">You: ${st.genotype ? `<span class="mono">${esc(st.genotype)}</span>, ${st.your_copies} cop${st.your_copies === 1 ? 'y' : 'ies'} of ${esc(st.allele)}` : 'not on your chip'} · <span class="faint">${esc(st.source)}</span></div>
  </div>`;
}

function timeAxisChart(tls) {
  // Both lineages on one log-scaled time axis: 300,000 years ago -> today.
  const W = 1000, H = 150, L = 110, R = 20, x = (y) => L + (W - L - R) * (Math.log(300000) - Math.log(Math.max(y, 100))) / (Math.log(300000) - Math.log(100));
  let s = '';
  [300000, 100000, 30000, 10000, 3000, 1000, 300].forEach((t) => { s += `<line x1="${x(t)}" x2="${x(t)}" y1="10" y2="${H - 22}" stroke="var(--grid)"/>
    <text x="${x(t)}" y="${H - 6}" text-anchor="middle">${t >= 1000 ? (t / 1000) + 'k' : t}</text>`; });
  s += `<text x="${W - R}" y="${H - 6}" text-anchor="end" class="faint">years ago (log scale)</text>`;
  [['mt', 'Maternal line', 45], ['y', 'Paternal line', 95]].forEach(([k, label, yy]) => {
    const tl = tls[k]; s += `<text x="0" y="${yy + 4}" style="font-weight:600;fill:var(--text-primary)">${label}</text>`;
    if (!tl) { s += `<text x="${L}" y="${yy + 4}" class="faint">not available</text>`; return; }
    const pts = tl.steps.filter((st) => st.years);
    if (!pts.length) return;
    s += `<line x1="${x(pts[0].years)}" x2="${x(pts[pts.length - 1].years)}" y1="${yy}" y2="${yy}" stroke="var(--text-muted)" stroke-width="2" ${k === 'y' ? 'stroke-dasharray="6 4"' : ''}/>`;
    let lastLabelX = -999;
    pts.forEach((st, i) => {
      const px = x(st.years), named = !st.id.includes('-') || st.id === 'A0-T' || i === pts.length - 1;
      s += `<circle cx="${px}" cy="${yy}" r="${i === pts.length - 1 ? 6 : named ? 4 : 2.5}" fill="${i === pts.length - 1 ? 'var(--series-1)' : st.source === 'YFull' ? 'var(--text-primary)' : 'var(--surface-1)'}"
        stroke="var(--text-primary)" stroke-width="1.2" data-tip="${esc(`<b>${esc(st.id)}</b>~${fmtYears(st.years)} years ago${st.range && st.range[0] ? ` (${fmtYears(st.range[0])}–${fmtYears(st.range[1])})` : ''}<br>${esc(st.region || '')}<br><span class="faint">${esc(SRC_TAG[st.source] || '')}</span>`)}"/>`;
      if (named && px - lastLabelX > 46) { s += `<text x="${px}" y="${yy - 11}" text-anchor="middle" class="tl">${esc(st.id)}</text>`; lastLabelX = px; }
    });
  });
  return `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="Your lineages on a time axis">${s}</svg>`;
}

function relativesChart(rows, kind) {
  if (!rows || !rows.length) return '<p class="muted">Not available.</p>';
  const others = rows.filter((r) => !r.yours && r.years);
  const max = Math.log(Math.max(...others.map((r) => r.years), 1000));
  return `${others.map((r) => `<div class="orow" style="grid-template-columns:minmax(0,15rem) 1fr 6.5rem">
      <span class="ol" style="white-space:normal"><b>${esc(r.branch)}</b> <span class="faint">${esc(r.where)}</span></span>
      <span class="ob" data-tip="${esc(`<b>Shared ${kind === 'mt' ? 'maternal' : 'paternal'} ancestor</b>Your line and ${esc(r.branch)} meet at ${esc(r.shared_node)}, ~${fmtYears(r.years)} years ago${r.range && r.range[0] ? ` (${fmtYears(r.range[0])}–${fmtYears(r.range[1])})` : ''}<br><span class="faint">${esc(SRC_TAG[r.source] || r.source)}</span>`)}">
        <i class="${/upper bound|nearest dated/.test(r.source) ? 'bound' : ''}" style="width:${(Math.log(r.years) / max) * 100}%;background:${kind === 'mt' ? 'var(--series-5)' : 'var(--series-7, var(--series-1))'}"></i></span>
      <span class="ov num">${/upper bound|nearest dated/.test(r.source) ? '≤ ' : '~'}${fmtYears(r.years)}</span></div>`).join('')}
    <p class="faint" style="font-size:.8rem">Bar length = time since your ${kind === 'mt' ? 'maternal' : 'paternal'} line last shared an ancestor with each branch (log scale).
      "≤" and striped bars: the meeting point itself is undated, so this is an upper bound. Hover for details.</p>`;
}

async function viewStory() {
  const d = await api('/api/story');
  const tl = d.timelines || {}, rel = d.relatives || {};
  const mtRoot = tl.mt && tl.mt.root, yRoot = tl.y && tl.y.root;
  const need = !d.lineage_installed || !d.ages_installed;
  content().innerHTML = `
    <div class="pagehead"><div><h1>Human story</h1>
      <div class="muted">Your DNA as a thread through human history: where your direct lines branched off, how you connect to everyone else alive,
      and how our ancestors adapted to the places they lived.</div></div>
      <div class="spacer"></div><a class="btn" href="#/origins" data-maplayer="history">Open the history map →</a></div>
    ${need ? `<div class="empty" style="margin-bottom:1rem">Branch ages need the lineage data: run <code class="cmd">genebrowser db fetch lineage</code>, then reload.</div>` : ''}
    <div class="panel thread">
      <h2>The thread that connects everyone</h2>
      <p>Every person alive today descends from one woman whose mitochondrial DNA we all carry, ~${fmtYears(mtRoot ? mtRoot.years : 190000)} years ago
        ${mtRoot && mtRoot.range ? `(${fmtYears(mtRoot.range[0])}–${fmtYears(mtRoot.range[1])})` : ''}, and from one man whose Y chromosome all men carry,
        ~${fmtYears(yRoot && yRoot.years ? yRoot.years : 236000)} years ago, both in Africa. They weren't a couple and weren't alone: they're simply the
        ancestors whose lines happen to survive in everyone. Your two direct lines are one path each through that shared family tree.</p>
      <div class="chart">${timeAxisChart(tl)}</div>
      <p class="faint" style="font-size:.8rem">Filled dots: YFull branch-age estimates. Hollow dots: literature ranges or positions between dated branches.
        ${esc((tl.y || tl.mt || {}).attribution || '')}. All molecular-clock dates are estimates with real uncertainty.</p>
    </div>
    <div class="grid2" style="margin-top:1rem">
      <div class="panel"><h2>Your maternal line meets…</h2>${relativesChart(rel.mt, 'mt')}</div>
      <div class="panel"><h2>Your paternal line meets…</h2>${tl.y ? relativesChart(rel.y, 'y') : '<p class="muted">No Y chromosome in this file. A father, brother or paternal uncle’s test would show this line.</p>'}</div>
    </div>
    <div class="grid2" style="margin-top:1rem">
      ${['mt', 'y'].map((k) => `<div class="panel"><h2>${k === 'mt' ? 'Maternal' : 'Paternal'} line, step by step</h2>
        ${tl[k] ? `<div class="steps">${tl[k].steps.filter((st) => st.years).map((st, i, arr) => `<div class="step${i === arr.length - 1 ? ' you' : ''}">
          <span class="sid mono">${esc(st.id)}</span><span class="sy num">${st.source === 'interpolated' ? '<span class="faint">undated</span>' : `~${fmtYears(st.years)}`}</span>
          <span class="sr">${esc(st.region || '')}${st.note ? ` · <span class="faint">${esc(st.note)}</span>` : ''}</span>
          <span class="ss faint">${esc(SRC_TAG[st.source] || '')}</span></div>`).join('')}</div>` : '<p class="muted">Not available.</p>'}</div>`).join('')}
    </div>
    <h2 style="margin-top:1.6rem">How our ancestors adapted</h2>
    <p class="muted">Natural selection left fingerprints in our DNA. These variants rose or fell with diet, climate and disease, which is why their frequencies differ so much around the world.
      Click a card to see it on the map.</p>
    <div class="cards">${(d.stories || []).map((st) => storyCard(st)).join('')}</div>
    <h2 style="margin-top:1.6rem">Your archaic ancestry</h2>
    <div id="archaic"><div class="spinner"></div></div>
    <h2 style="margin-top:1.6rem">Recent natural selection</h2>
    <div id="recentsel"><div class="spinner"></div></div>
    <h2 style="margin-top:1.6rem">Deep history timeline</h2>
    <div class="panel"><div class="evlist">${d.history.events.slice().sort((a, b) => b.start - a.start).map((ev) => `<div class="ev">
      <b>${esc(ev.title)}</b> <span class="faint">${fmtYears(ev.start)}–${fmtYears(ev.end)} years ago</span>${ev.debated ? ' <span class="debated">debated</span>' : ''}
      <a href="#/origins" data-maplayer="history" data-time="${ev.start}" style="margin-left:.4rem;font-size:.82rem">map</a>
      <div class="muted">${esc(ev.text)}</div><div class="faint" style="font-size:.78rem">${esc(ev.source)}</div></div>`).join('')}</div>
      <p class="faint" style="font-size:.8rem;margin-bottom:0">${esc(d.history.note)}</p></div>`;
  api('/api/archaic').then((a) => { const el = $('#archaic'); if (el) el.innerHTML = archaicPanel(a); }).catch(() => {});
  api('/api/selection').then((s) => { const el = $('#recentsel'); if (el) el.innerHTML = selectionPanel(s); }).catch(() => {});
  $$('[data-story]').forEach((c) => c.addEventListener('click', () => { ancState.layer = 'selection'; ancState.story = c.dataset.story; location.hash = '#/origins'; }));
  $$('[data-maplayer]').forEach((a) => a.addEventListener('click', () => {
    ancState.layer = a.dataset.maplayer; if (a.dataset.time) ancState.t = clamp(sliderFor(+a.dataset.time * 0.97), 0, 1000); }));
}

const ordinal = (n) => { const v = Math.round(n); const s = ['th', 'st', 'nd', 'rd'], m = v % 100; return v + (s[(m - 20) % 10] || s[m] || s[0]); };
function archaicPanel(a) {
  if (!a) return '<div class="empty">The archaic-allele panel isn\'t included in this build.</div>';
  const n = a.results.N, dd = a.results.D;
  const groups = Object.keys(a.group_names);
  const row = (r, g) => { const x = r.groups[g]; return `<tr><td class="nw">${esc(a.group_names[g])}</td>
    <td class="n">${fmt(x.expected)}</td><td><div class="pbar"><i style="left:${clamp(x.percentile, 1, 99)}%"></i></div></td>
    <td class="n nw">${x.expected >= 1 ? ordinal(x.percentile) : '–'}</td><td class="n nw">${x.approx_percent != null ? `~${x.approx_percent.toFixed(1)}%` : '–'}</td></tr>`; };
  const table = (r, label) => `<div class="tablewrap"><table class="archtab"><thead><tr><th class="nw">Typical person</th><th class="n nw">Avg. count</th>
    <th class="nw">Your count</th><th class="n nw">Pctl.</th><th class="n nw">Share</th></tr></thead>
    <tbody>${groups.map((g) => row(r, g)).join('')}</tbody></table></div>
    <p class="faint" style="font-size:.8rem;margin:.4rem 0 0">You carry <b>${fmt(r.count)}</b> ${label} alleles at ${fmt(r.tested)} tag SNPs your chip tested
    (${fmt(r.blocks)} segments). <b>Share</b> = your count ÷ the group's average × its published average share of the genome. A dash means the group carries too few of these alleles to compare.</p>`;
  return `<div class="grid2">
    <div class="panel"><h2>Neanderthal</h2>
      <p class="muted" style="margin-top:0">Everyone whose ancestors left Africa carries roughly 1–2% Neanderthal DNA, from interbreeding about 47,000–60,000 years ago.
      Africans carry a little too, through later back-migration. Compare yourself with the group closest to your origins.</p>
      ${n ? table(n, 'Neanderthal-matching') : '<p class="muted">None of the tag SNPs are on your chip.</p>'}</div>
    <div class="panel"><h2>Denisovan</h2>
      <p class="muted" style="margin-top:0">Denisovans are known mostly from DNA. Their legacy is largest in Papua New Guinea and Australia (3–5%) and small
      in mainland Asia and the Americas. Counts here are tiny and noisy outside those groups.</p>
      ${dd ? table(dd, 'Denisovan-only') : '<p class="muted">None of the tag SNPs are on your chip.</p>'}</div></div>
    ${a.carried_gwas.length ? `<div class="panel" style="margin-top:1rem"><h2>Archaic alleles you carry that appear in GWAS</h2>
      <p class="muted" style="margin-top:0">An association at an archaic allele doesn't mean the archaic version causes it. Many are linked to nearby variants. Archaic
      alleles touch skin, immunity, metabolism and more (e.g. Dannemann &amp; Kelso 2017; Wei et al. 2023).</p>
      <div class="tablewrap"><table><thead><tr><th>SNP</th><th>Type</th><th class="n nw">Copies</th><th>Associated with</th></tr></thead><tbody>
      ${a.carried_gwas.slice(0, 25).map((c) => `<tr><td class="nw"><a href="#/snp/${esc(c.rsid)}">${esc(c.rsid)}</a></td><td class="nw">${c.kind === 'N' ? 'Neanderthal' : 'Denisovan'}</td>
        <td class="n">${c.copies}</td><td>${esc(c.traits.join('; '))}</td></tr>`).join('')}</tbody></table></div></div>` : ''}
    <p class="faint" style="font-size:.8rem">${esc(a.citation)} Linked tags are grouped by segment and treated as inherited together, so percentiles are deliberately conservative.
    Your origins estimate on the Origins page tells you which comparison group fits best.</p>`;
}
function selectionPanel(s) {
  if (!s.installed) return `<div class="empty"><p><b>Selection scores aren't installed.</b> They measure which alleles rose in frequency over the last
    ~2,000–3,000 years in the ancestors of today's British population (Field et al. 2016, <i>Science</i>).</p>
    <p>Download the SDS file from <a href="${esc(s.url)}" target="_blank" rel="noopener">Dryad</a> (CC0, ~90 MB), then run
    <code class="cmd">genebrowser db import selection &lt;file&gt;</code> and reload.</p></div>`;
  if (!s.signals.length) return '<div class="empty">None of the strongest signals are on your chip.</div>';
  return `<div class="panel"><p class="muted" style="margin-top:0">The strongest signals of recent selection in Britain (one per 1 Mb region), from
    Singleton Density Scores. A higher score means faster recent rise. Famous examples are lactase persistence and light pigmentation. Selection in one population's
    recent past says nothing about whether an allele is good for you today.</p>
    <div class="tablewrap"><table><thead><tr><th>SNP</th><th>Gene</th><th class="n">Score</th><th>Rising allele</th><th class="n">Its frequency now</th>
    <th class="n">Your copies</th><th>GWAS traits here</th></tr></thead><tbody>
    ${s.signals.map((x) => `<tr><td class="nw"><a href="#/snp/${esc(x.rsid)}">${esc(x.rsid)}</a></td><td class="nw">${x.gene ? `<i>${esc(x.gene)}</i>` : ''}</td>
      <td class="n">${Math.abs(x.sds).toFixed(1)}</td><td class="mono">${esc(x.rising)}</td><td class="n">${x.rising_freq != null ? pct(x.rising_freq, 0) : ''}</td>
      <td class="n">${x.copies}</td><td>${esc((x.traits || []).join('; '))}</td></tr>`).join('')}</tbody></table></div>
    <p class="faint" style="font-size:.8rem;margin-bottom:0">Field et al. 2016, Science 354:760; data CC0 (Dryad doi:10.5061/dryad.kd58f).</p></div>`;
}

// Where the people who share a line were found. The same Equal Earth projection as the
// origins map, but the points are places rather than populations: one circle per site,
// sized by how many matches were found there.
// Each line keeps its own filters, so changing one map never silently changes the other.
const anclinState = { mt: { ages: null, closeOnly: false }, y: { ages: null, closeOnly: false } };
const AGE_FILL = ['var(--seq-6)', 'var(--seq-5)', 'var(--seq-3)', 'var(--seq-2)'];

function anclinCounts(place, f) {
  const by = f.closeOnly ? place.close_by_age : place.by_age;
  const ages = f.ages;
  let n = 0, top = -1;
  by.forEach((c, i) => {
    if (ages !== null && ages !== i) return;
    n += c;
    if (c && top < 0) top = i;      // oldest bracket present is drawn first in the list
  });
  return { n, band: by.map((c, i) => [i, c]).filter(([i, c]) => c && (ages === null || ages === i)) };
}

function drawAnclinMap(el, w, section, f) {
  const W = Math.max(640, el.clientWidth || 1000), sx = W / (2 * 2.7066), H = Math.round(sx * 2 * 1.3173) + 8;
  const P = (lon, lat) => { const [x, y] = equalEarth(lon, lat); return [W / 2 + x * sx, H / 2 - y * sx]; };
  let outline = '';
  for (let lat = -90; lat <= 90; lat += 5) { const [x, y] = P(180, lat); outline += (lat === -90 ? 'M' : 'L') + x.toFixed(1) + ',' + y.toFixed(1); }
  for (let lat = 90; lat >= -90; lat -= 5) { const [x, y] = P(-180, lat); outline += 'L' + x.toFixed(1) + ',' + y.toFixed(1); }
  let s = `<path d="${outline}Z" fill="var(--surface-0)" stroke="var(--line)"/>`;
  w.countries.forEach((c) => {
    let dpath = '';
    c.r.forEach((ring) => { ring.forEach(([lon, lat], i) => { const [x, y] = P(lon, lat); dpath += (i ? 'L' : 'M') + x.toFixed(1) + ',' + y.toFixed(1); }); dpath += 'Z'; });
    s += `<path d="${dpath}" fill="var(--surface-2)" stroke="var(--line)" stroke-width=".5"/>`;
  });
  const drawn = section.places.map((pl) => ({ pl, ...anclinCounts(pl, f) })).filter((x) => x.n > 0);
  const max = Math.max(1, ...drawn.map((x) => x.n));
  // Biggest first, so a small nearby site still has somewhere to be clicked.
  drawn.sort((a, b) => b.n - a.n);
  drawn.forEach(({ pl, n, band }) => {
    const [x, y] = P(pl.lon, pl.lat);
    const r = 2.5 + Math.sqrt(n / max) * 16;
    const oldest = band.length ? band[band.length - 1][0] : 0;
    const total = f.closeOnly ? pl.close : pl.n;
    const groups = pl.groups.map((g) => `${esc(g[0])} (${g[1]})`).join('<br>');
    const head = n === total ? `${fmt(n)} ${n === 1 ? 'person' : 'people'} on your line`
      : `${fmt(n)} of ${fmt(total)} people on your line match the filter`;
    const tip = esc(`<b>${esc(pl.country)}</b>${head}, oldest ${fmt(pl.oldest)} years ago`
      + `<br><span class="faint">Groups found here, all ages:</span><br>${groups}`
      + (pl.more_groups ? `<br><span class="faint">and ${pl.more_groups} more group${pl.more_groups === 1 ? '' : 's'}</span>` : ''));
    s += `<circle cx="${x.toFixed(1)}" cy="${y.toFixed(1)}" r="${r.toFixed(1)}" fill="${AGE_FILL[oldest]}" fill-opacity=".8"
      stroke="var(--surface-1)" stroke-width="1" data-tip="${tip}"/>`;
  });
  const shown = drawn.reduce((a, x) => a + x.n, 0);
  el.innerHTML = `<svg viewBox="0 0 ${W} ${H}" width="100%" height="${H}" role="img"
    aria-label="Map of where ancient people sharing your line were found">${s}</svg>`;
  return { shown, places: drawn.length };
}

function anclinMapPanel(kind, d) {
  const section = d[kind];
  const what = kind === 'mt' ? 'maternal' : 'paternal';
  return `<div class="panel" style="margin-bottom:1rem"><h2>Where they were found — your ${what} line</h2>
    <div class="filters" id="ancfilt-${kind}">
      <span class="faint">Age</span>
      <button class="chip on" data-age="all">All</button>
      ${d.age_brackets.map((b, i) => `<button class="chip" data-age="${i}">${esc(b)}</button>`).join('')}
      <span style="width:1rem"></span>
      <label><input type="checkbox" id="anccls-${kind}"> Only the closest branch (${fmt(section.closest_count)} people)</label>
    </div>
    <div class="chart" id="ancmap-${kind}"></div>
    <div class="legend faint">
      ${d.age_brackets.map((b, i) => `<span class="nw"><i style="background:${AGE_FILL[i]}"></i>${esc(b)}</span>`).join('')}
      <span>Circle area = people found there. Colour = the oldest of them. Hover for the archaeological groups.</span>
    </div>
    <p class="faint" id="anccount-${kind}" style="font-size:.8rem;margin-bottom:0"></p></div>`;
}

async function wireAnclinMap(kind, d) {
  const el = $(`#ancmap-${kind}`);
  if (!el) return;
  const w = await world();
  const f = anclinState[kind];
  const redraw = () => {
    const r = drawAnclinMap(el, w, d[kind], f);
    $(`#anccount-${kind}`).textContent =
      `${fmt(r.shown)} of ${fmt(d[kind].total)} matches shown, at ${fmt(r.places)} place${r.places === 1 ? '' : 's'}.`
      + ' Each is where the remains were found, which is not always where that person lived their life.';
  };
  $$(`#ancfilt-${kind} .chip`).forEach((c) => c.addEventListener('click', () => {
    f.ages = c.dataset.age === 'all' ? null : +c.dataset.age;
    $$(`#ancfilt-${kind} .chip`).forEach((x) => x.classList.toggle('on', x === c));
    redraw();
  }));
  $(`#anccls-${kind}`).addEventListener('change', (e) => { f.closeOnly = e.target.checked; redraw(); });
  redraw();
}

// ---- ancient relatives ------------------------------------------------------------------
function ancLineageSection(kind, d) {
  if (!d) return '';
  const what = kind === 'mt' ? 'maternal' : 'paternal';
  const line = kind === 'mt' ? 'mother’s mother’s mother' : 'father’s father’s father';
  if (!d.total) {
    return `<div class="panel"><h2>Your ${what} line</h2>
      <p class="muted">No ancient individual in the set sits on your ${what} branch (${esc(d.mine || '')}).</p></div>`;
  }
  const o = d.oldest;
  return `<div class="panel"><h2>Your ${what} line <span class="faint" style="font-weight:400">${esc(d.mine)}</span></h2>
    <p class="muted" style="margin-top:0">Following the ${esc(line)} line back, <b>${fmt(d.total)}</b> ancient people in this set share it somewhere.
      The closest branch you share with any of them is <b>${esc(d.closest_branch)}</b>, which ${fmt(d.closest_count)} of them sit on.</p>
    <div class="tiles" style="margin-bottom:.8rem">
      <div class="tile"><div class="k">Oldest sharing any branch</div><div class="v">${fmt(o.years)} yrs</div>
        <div class="faint" style="font-size:.8rem">${esc(o.group)} — ${esc(o.country)}<br>shares <b>${esc(o.shared)}</b>, a deep branch</div></div>
      <div class="tile"><div class="k">Closest shared branch</div><div class="v">${esc(d.closest_branch)}</div>
        <div class="faint" style="font-size:.8rem">${fmt(d.closest_count)} people</div></div>
      <div class="tile"><div class="k">Found most often in</div><div class="v">${esc((d.by_country[0] || ['—'])[0])}</div>
        <div class="faint" style="font-size:.8rem">${fmt((d.by_country[0] || ['', 0])[1])} of ${fmt(d.total)}</div></div>
    </div>
    <div class="tablewrap"><table><thead><tr><th>Individual</th><th>Archaeological group</th><th>Where</th>
      <th class="n nw">Years ago</th><th class="nw">Their branch</th><th class="nw">Shared</th></tr></thead><tbody>
      ${d.matches.map((m) => `<tr><td class="mono nw">${esc(m.id)}</td><td>${esc(m.group)}</td><td class="nw">${esc(m.country)}</td>
        <td class="n">${fmt(m.years)}</td><td class="mono nw">${esc(m.haplogroup)}</td><td class="mono nw">${esc(m.shared)}</td></tr>`).join('')}
    </tbody></table></div>
    <p class="faint" style="font-size:.8rem;margin-bottom:0">Closest shared branch first, then oldest. Showing ${fmt(d.matches.length)} of ${fmt(d.total)}.</p>
    ${(d.by_group || []).length ? `<h3 style="margin:1.2rem 0 .3rem">The groups they belong to</h3>
      <p class="muted" style="margin-top:0;font-size:.85rem">Your ${esc(what)}-line matches come from ${fmt(d.groups_total)} archaeological groups. Open one to see
        who those people were, when they lived and which lines ran through them.</p>
      <div class="chips">${d.by_group.map((g) => `<a class="chip" href="#/ancgroup/${encodeURIComponent(g[0])}">${esc(g[0])} <span class="faint num">${fmt(g[1])}</span></a>`).join('')}</div>` : ''}
    </div>`;
}
async function viewAncientRelatives() {
  const d = await api('/api/ancient/lineages');
  if (!d) { content().innerHTML = installHint('Lineage trees', 'genebrowser db fetch lineage', 'lineage'); return; }
  content().innerHTML = `
    <div class="pagehead"><div><h1>Ancient people on your lines</h1>
      <div class="muted">Ancient individuals whose maternal or paternal line meets yours, and where and when they lived.</div></div></div>
    <div class="notice" style="margin-bottom:1rem"><b>Sharing a branch is not the same as descent.</b>
      It means you and that person share one direct ancestor — their mother's mother's mother, or father's father's father — at the branch named.
      That ancestor may have lived thousands of years before either of you, and the shallower the shared branch, the more distant the connection.
      These are two single lines out of the thousands of ancestors you had even a few centuries back.</div>
    ${d.mt && d.mt.total ? anclinMapPanel('mt', d) : ''}
    ${d.y && d.y.total ? anclinMapPanel('y', d) : ''}
    ${ancLineageSection('mt', d.mt)}
    ${d.mt && d.y ? '<div style="height:1rem"></div>' : ''}
    ${ancLineageSection('y', d.y)}
    <p class="faint" style="font-size:.8rem;margin-top:1rem">Searched ${fmt(d.people_searched)} ancient individuals with a published haplogroup.
      Data: Allen Ancient DNA Resource (CC0); maternal branches resolved through PhyloTree 17.</p>`;
  anclinState.mt = { ages: null, closeOnly: false };
  anclinState.y = { ages: null, closeOnly: false };
  if (d.mt && d.mt.total) await wireAnclinMap('mt', d);
  if (d.y && d.y.total) await wireAnclinMap('y', d);
}

// ---- the catalogue of ancient peoples -----------------------------------------------------
// Every archaeological group in the set, not only the ones your own lines happen to touch.
// The whole index is fetched once and filtered in the page, which keeps typing instant.
const peoples = { rows: null, q: '', period: '', region: '', explained: false, sort: 'n' };
const AGE_BANDS = [[0, 3000], [3000, 8000], [8000, 20000], [20000, Infinity]];
const AGE_NAMES = ['under 3,000 years', '3,000–8,000', '8,000–20,000', 'over 20,000'];
const bandOf = (years) => AGE_BANDS.findIndex(([lo, hi]) => years >= lo && years < hi);

function peopleMatches() {
  const q = peoples.q.toLowerCase();
  let rows = peoples.rows.filter((g) =>
    (!q || g.label.toLowerCase().includes(q) || (g.culture || '').toLowerCase().includes(q)
      || (g.period || '').toLowerCase().includes(q))
    && (!peoples.period || g.period === peoples.period)
    && (!peoples.region || g.country === peoples.region)
    && (!peoples.explained || g.explained));
  const by = { n: (a, b) => b.n - a.n, old: (a, b) => b.oldest - a.oldest,
    young: (a, b) => a.newest - b.newest, name: (a, b) => a.label.localeCompare(b.label) };
  rows = rows.slice().sort(by[peoples.sort] || by.n);
  return rows;
}

function drawPeoplesMap(el, w, rows) {
  const W = Math.max(640, el.clientWidth || 1000), sx = W / (2 * 2.7066), H = Math.round(sx * 2 * 1.3173) + 8;
  const P = (lon, lat) => { const [x, y] = equalEarth(lon, lat); return [W / 2 + x * sx, H / 2 - y * sx]; };
  let outline = '';
  for (let lat = -90; lat <= 90; lat += 5) { const [x, y] = P(180, lat); outline += (lat === -90 ? 'M' : 'L') + x.toFixed(1) + ',' + y.toFixed(1); }
  for (let lat = 90; lat >= -90; lat -= 5) { const [x, y] = P(-180, lat); outline += 'L' + x.toFixed(1) + ',' + y.toFixed(1); }
  let s = `<path d="${outline}Z" fill="var(--surface-0)" stroke="var(--line)"/>`;
  w.countries.forEach((c) => {
    let d = '';
    c.r.forEach((ring) => { ring.forEach(([lon, lat], i) => { const [x, y] = P(lon, lat); d += (i ? 'L' : 'M') + x.toFixed(1) + ',' + y.toFixed(1); }); d += 'Z'; });
    s += `<path d="${d}" fill="var(--surface-2)" stroke="var(--line)" stroke-width=".5"/>`;
  });
  const max = Math.max(1, ...rows.map((g) => g.n));
  // Biggest first, so a small group beside a large one is still reachable by the pointer.
  rows.slice().sort((a, b) => b.n - a.n).forEach((g) => {
    const [x, y] = P(g.lon, g.lat);
    const r = 2 + Math.sqrt(g.n / max) * 14;
    const tip = esc(`<b>${esc(g.label)}</b>${fmt(g.n)} ${g.n === 1 ? 'person' : 'people'}, ${fmt(g.newest)}–${fmt(g.oldest)} years ago`
      + (g.culture ? `<br>${esc([g.place, g.period, g.culture].filter(Boolean).join(' · '))}` : ''));
    s += `<circle cx="${x.toFixed(1)}" cy="${y.toFixed(1)}" r="${r.toFixed(1)}" fill="${AGE_FILL[bandOf(g.oldest)]}" fill-opacity=".75"
      stroke="var(--surface-1)" stroke-width=".8" data-tip="${tip}" data-href="#/ancgroup/${encodeURIComponent(g.label)}" style="cursor:pointer"/>`;
  });
  el.innerHTML = `<svg viewBox="0 0 ${W} ${H}" width="100%" height="${H}" role="img"
    aria-label="World map of the archaeological groups in the set">${s}</svg>`;
}

const PEOPLE_ROWS = 300;        // enough to scroll through; the filters are how you narrow it

function renderPeoples() {
  const rows = peopleMatches();
  const shown = rows.slice(0, PEOPLE_ROWS);
  $('#peoplecount').textContent = `${fmt(rows.length)} group${rows.length === 1 ? '' : 's'}, `
    + `${fmt(rows.reduce((a, g) => a + g.n, 0))} people` + (rows.length > PEOPLE_ROWS ? ` — listing the first ${PEOPLE_ROWS}.` : '.');
  $('#peoplerows').innerHTML = shown.map((g) => `<tr data-href="#/ancgroup/${encodeURIComponent(g.label)}" style="cursor:pointer">
    <td class="mono">${esc(g.label)}</td><td class="nw">${esc(g.place)}</td>
    <td class="nw">${esc(g.period || '—')}</td>
    <td>${esc(g.culture || '—')}${g.explained ? ' <i class="notedot" data-tip="The glossary has a note on this one"></i>' : ''}</td>
    <td class="n">${fmt(g.n)}</td><td class="n nw">${fmt(g.oldest)}</td><td class="n nw">${fmt(g.newest)}</td></tr>`).join('')
    || '<tr><td colspan="7" class="faint">No group matches that.</td></tr>';
  const el = $('#peoplesmap');
  if (el && WORLD) drawPeoplesMap(el, WORLD, rows.slice(0, 1200));
}

async function viewAncientPeoples() {
  if (!peoples.rows) {
    const d = await api('/api/ancient/catalogue').catch(() => null);
    if (!d) { content().innerHTML = installHint('The ancient people set', 'genebrowser db fetch lineage', 'lineage'); return; }
    peoples.rows = d;
  }
  const rows = peoples.rows;
  const periods = [...new Set(rows.map((g) => g.period).filter(Boolean))].sort();
  const regions = [...new Set(rows.map((g) => g.country))].sort();
  const total = rows.reduce((a, g) => a + g.n, 0);
  content().innerHTML = `
    <div class="pagehead"><div><h1>Ancient peoples</h1>
      <div class="muted">Every archaeological group in the set: ${fmt(rows.length)} of them, ${fmt(total)} people with a published maternal or paternal line.</div></div></div>
    <div class="panel" style="margin-bottom:1rem">
      <div class="filters" style="gap:.6rem">
        <input id="peopleq" placeholder="Search a people, place or period — Yamnaya, Hungary, Viking…" style="min-width:20rem" value="${esc(peoples.q)}">
        <select id="peopleperiod"><option value="">Any period</option>${periods.map((p) => `<option${p === peoples.period ? ' selected' : ''}>${esc(p)}</option>`).join('')}</select>
        <select id="peopleregion"><option value="">Anywhere</option>${regions.map((r) => `<option${r === peoples.region ? ' selected' : ''}>${esc(r)}</option>`).join('')}</select>
        <select id="peoplesort">
          <option value="n"${peoples.sort === 'n' ? ' selected' : ''}>Most people</option>
          <option value="old"${peoples.sort === 'old' ? ' selected' : ''}>Oldest first</option>
          <option value="young"${peoples.sort === 'young' ? ' selected' : ''}>Most recent first</option>
          <option value="name"${peoples.sort === 'name' ? ' selected' : ''}>By name</option>
        </select>
        <label><input type="checkbox" id="peopleexp"${peoples.explained ? ' checked' : ''}> Only ones the glossary explains</label>
      </div>
      <div class="chart" id="peoplesmap" style="margin-top:.6rem"></div>
      <div class="legend faint">${AGE_NAMES.map((b, i) => `<span class="nw"><i style="background:${AGE_FILL[i]}"></i>${esc(b)}</span>`).join('')}
        <span>One circle per group, sized by people sequenced, coloured by its oldest. Click one to open it.</span></div>
      <p class="faint" id="peoplecount" style="font-size:.85rem;margin:.4rem 0 0"></p>
    </div>
    <div class="panel"><div class="tablewrap"><table><thead><tr><th>Group</th><th>Place</th><th>Period</th><th>Culture</th>
      <th class="n nw">People</th><th class="n nw">Oldest</th><th class="n nw">Most recent</th></tr></thead>
      <tbody id="peoplerows"></tbody></table></div>
      <p class="faint" style="font-size:.8rem;margin-bottom:0">Years before present. A dot marks a group the glossary has a note for. Open any row for the people in it.
        Labels come from the Allen Ancient DNA Resource (CC0).</p></div>`;
  await world();
  renderPeoples();
  $('#peopleq').addEventListener('input', debounce((e) => { peoples.q = e.target.value.trim(); renderPeoples(); }, 150));
  $('#peopleperiod').addEventListener('change', (e) => { peoples.period = e.target.value; renderPeoples(); });
  $('#peopleregion').addEventListener('change', (e) => { peoples.region = e.target.value; renderPeoples(); });
  $('#peoplesort').addEventListener('change', (e) => { peoples.sort = e.target.value; renderPeoples(); });
  $('#peopleexp').addEventListener('change', (e) => { peoples.explained = e.target.checked; renderPeoples(); });
}

// ---- one archaeological group, close up --------------------------------------------------
// The tables and the map name groups; this is the page behind the name. The AADR label is
// decoded by the same glossary rules used on hover, and everything else here comes from the
// annotation table: who has been sequenced, when, where, and which lines ran through them.
const bcad = (years) => { const y = 1950 - years; return y < 0 ? `${fmt(-y)} BC` : `AD ${fmt(y)}`; };

function hgRows(rows) {
  if (!rows.length) return '<p class="faint" style="margin:0">None published.</p>';
  const max = Math.max(1, ...rows.map((r) => r[1]));
  return rows.map(([name, n]) => `<div class="orow" style="grid-template-columns:7.5rem 1fr 2.6rem">
    <span class="ol mono">${esc(name)}</span><span class="ob"><i style="width:${(n / max * 100).toFixed(1)}%"></i></span>
    <span class="ov num">${fmt(n)}</span></div>`).join('');
}

// A close-up map. The world projection used elsewhere would put one dot in the middle of
// Europe; at this scale a plain lon/lat window with the latitude squeeze is both honest and
// readable, because the window is only a few degrees across.
function drawGroupMap(el, w, places) {
  const lats = places.map((p) => p.lat), lons = places.map((p) => p.lon);
  // A window of at least a few degrees: a group confined to one valley would otherwise be
  // drawn on an empty rectangle, with no coastline or border to say where on Earth it is.
  const pad = Math.max(1.2, (Math.max(...lats) - Math.min(...lats)) * 0.4, (Math.max(...lons) - Math.min(...lons)) * 0.4);
  const midLat = (Math.max(...lats) + Math.min(...lats)) / 2, midLon = (Math.max(...lons) + Math.min(...lons)) / 2;
  const halfLat = Math.max(3.5, (Math.max(...lats) - Math.min(...lats)) / 2 + pad);
  const halfLon = Math.max(halfLat / Math.cos(midLat * Math.PI / 180) * 0.9, (Math.max(...lons) - Math.min(...lons)) / 2 + pad);
  const north = Math.min(89, midLat + halfLat), south = Math.max(-89, midLat - halfLat);
  const east = midLon + halfLon, west = midLon - halfLon;
  const k = Math.cos((north + south) / 2 * Math.PI / 180);   // degrees of longitude are shorter away from the equator
  const W = Math.max(320, el.clientWidth || 700);
  const scale = Math.min(W / ((east - west) * k), 460 / (north - south));
  const mw = (east - west) * k * scale, H = Math.round((north - south) * scale);
  const x0 = (W - mw) / 2;
  const P = (lon, lat) => [x0 + (lon - west) * k * scale, (north - lat) * scale];
  const cid = `gclip${Math.random().toString(36).slice(2, 8)}`;
  let s = `<clipPath id="${cid}"><rect x="${x0.toFixed(1)}" y="0" width="${mw.toFixed(1)}" height="${H}"/></clipPath>
    <rect x="${x0.toFixed(1)}" y="0" width="${mw.toFixed(1)}" height="${H}" fill="var(--surface-0)" stroke="var(--line)"/>
    <g clip-path="url(#${cid})">`;
  const labels = [];
  w.countries.forEach((c) => {
    let d = '';
    const inside = [];
    c.r.forEach((ring) => {
      if (!ring.some(([lon, lat]) => lon >= west - 10 && lon <= east + 10 && lat >= south - 10 && lat <= north + 10)) return;
      ring.forEach(([lon, lat], i) => {
        const [x, y] = P(lon, lat);
        if (lon >= west && lon <= east && lat >= south && lat <= north) inside.push([x, y]);
        d += (i ? 'L' : 'M') + x.toFixed(1) + ',' + y.toFixed(1);
      });
      d += 'Z';
    });
    if (!d) return;
    s += `<path d="${d}" fill="var(--surface-2)" stroke="var(--text-muted)" stroke-width=".9" stroke-opacity=".55"/>`;
    // Name the countries in view, so a close-up of six circles is still somewhere on Earth.
    if (inside.length >= 3) {
      labels.push([inside.reduce((a, q) => a + q[0], 0) / inside.length,
                   inside.reduce((a, q) => a + q[1], 0) / inside.length, c.n]);
    }
  });
  labels.forEach(([x, y, name]) => {
    s += `<text class="maplabel" x="${x.toFixed(1)}" y="${y.toFixed(1)}" text-anchor="middle">${esc(name)}</text>`;
  });
  s += '</g>';
  const max = Math.max(...places.map((p) => p.n));
  places.forEach((pl) => {
    const [x, y] = P(pl.lon, pl.lat);
    const r = 4 + Math.sqrt(pl.n / max) * 11;
    s += `<circle cx="${x.toFixed(1)}" cy="${y.toFixed(1)}" r="${r.toFixed(1)}" fill="var(--series-1)" fill-opacity=".75"
      stroke="var(--surface-1)" stroke-width="1.5" data-tip="${esc(`<b>${esc(pl.country)} ${pl.lat.toFixed(2)}, ${pl.lon.toFixed(2)}</b>${fmt(pl.n)} ${pl.n === 1 ? 'person' : 'people'} sequenced here`)}"/>`;
  });
  el.innerHTML = `<svg viewBox="0 0 ${W} ${H}" width="100%" height="${H}" role="img"
    aria-label="Map of the sites where this group was found">${s}</svg>`;
}

// Almost everyone with a published haplogroup shares *some* branch with you, usually a node
// tens of thousands of years old, so the headline is the closest branch rather than the total.
function groupYours(d) {
  // .notice puts <b> on its own line, which is right for the heading and wrong mid-sentence.
  const n = (v) => `<span class="strong">${fmt(v)}</span>`;
  const line = (y, what) => {
    const rest = y.n - y.closest_n;
    return `${n(y.closest_n)} of them ${y.closest_n === 1 ? 'sits' : 'sit'} on <span class="mono strong">${esc(y.closest_branch)}</span>, the closest branch
      anyone here shares with your ${what} line${rest ? `; the other ${n(rest)} ${rest === 1 ? 'meets' : 'meet'} it further back` : ''}`;
  };
  const bits = [];
  if (d.yours.mt) bits.push(line(d.yours.mt, 'maternal'));
  if (d.yours.y) bits.push(line(d.yours.y, 'paternal'));
  if (!bits.length) {
    return `<div class="notice" style="margin-bottom:1rem">None of these people sit on either of your two direct lines.
      That says nothing about whether their ancestry reached you: those two lines are a thin slice of your family tree.</div>`;
  }
  return `<div class="notice" style="margin-bottom:1rem"><b>Your own lines run through these people.</b> ${bits.join('. ')}.
    Sharing a branch means one common ancestor on that single line, who may have lived long before either of you.</div>`;
}

// The closest sharers are the interesting ones; a deep node is marked but kept quiet.
const sharedCell = (branch, close, what) => (!branch ? '' :
  `<span class="${close ? '' : 'faint'}">${esc(what)}, at <span class="mono">${esc(branch)}</span></span>`);

async function viewAncientGroup(label) {
  const d = await api(`/api/ancient/group?name=${encodeURIComponent(label)}`).catch(() => null);
  if (!d) { content().innerHTML = `<div class="empty">No archaeological group called <span class="mono">${esc(label)}</span> is in the set.</div>`; return; }
  const a = d.about || {};
  const title = [a.place, a.period, a.culture].filter(Boolean).join(' · ') || label;
  const links = [...(a.links || [])];
  if (a.search) links.push(['Search Wikipedia', a.search]);
  const span = d.oldest === d.newest ? `${fmt(d.oldest)} years ago` : `${fmt(d.oldest)}–${fmt(d.newest)} years ago`;   // oldest first, like the dates below it
  content().innerHTML = `
    <div class="pagehead"><div><h1>${esc(title)}</h1>
      <div class="muted"><span class="mono">${esc(d.label)}</span> — how the Allen Ancient DNA Resource names this group.</div></div>
      <a class="btn" href="#/anclin">Back to your lines</a></div>
    ${groupYours(d)}
    ${a.text || a.notes?.length || links.length ? `<div class="panel" style="margin-bottom:1rem">
      ${a.text ? `<p style="margin-top:0">${esc(a.text)}</p>` : ''}
      ${a.notes?.length ? `<p class="faint">${esc(a.notes.join('; '))}</p>` : ''}
      ${links.length ? `<div class="gpop-l">${links.map((l) => `<a href="${esc(l[1])}" target="_blank" rel="noopener noreferrer">${esc(l[0])} ↗</a>`).join('')}</div>` : ''}
    </div>` : ''}
    <div class="tiles" style="margin-bottom:1rem">
      <div class="tile"><div class="k">People sequenced</div><div class="v">${fmt(d.n)}</div>
        <div class="faint" style="font-size:.8rem">${fmt(d.with_mt)} with a maternal line, ${fmt(d.with_y)} with a paternal one</div></div>
      <div class="tile"><div class="k">When</div><div class="v" style="font-size:1.15rem">${span}</div>
        <div class="faint" style="font-size:.8rem">${esc(bcad(d.oldest))} to ${esc(bcad(d.newest))}</div></div>
      <div class="tile"><div class="k">Where</div><div class="v">${esc(d.by_country[0][0])}</div>
        <div class="faint" style="font-size:.8rem">${fmt(d.places.length)} site${d.places.length === 1 ? '' : 's'}${d.by_country.length > 1 ? `, ${d.by_country.length} countries` : ''}</div></div>
    </div>
    <div class="panel" style="margin-bottom:1rem"><h2>The sites they were found at</h2>
      <div class="chart" id="gmap"></div>
      <p class="faint" style="font-size:.8rem;margin-bottom:0">Circle area = people sequenced at that site. These are find spots, which are not always where a person lived their life.</p></div>
    <div class="twocol" style="margin-bottom:1rem">
      <div class="panel"><h2>Maternal lines among them</h2>
        <p class="muted" style="margin-top:0">Broad branches, and then the exact haplogroups published.</p>
        ${hgRows(d.mt_basal)}
        <div class="faint" style="font-size:.8rem;margin-top:.6rem">Named in full: ${d.mt_full.map((r) => `<span class="mono">${esc(r[0])}</span>&nbsp;${fmt(r[1])}`).join(' · ') || '—'}</div></div>
      <div class="panel"><h2>Paternal lines among them</h2>
        <p class="muted" style="margin-top:0">Only male burials carry one, so these counts are smaller.</p>
        ${hgRows(d.y_basal)}
        <div class="faint" style="font-size:.8rem;margin-top:.6rem">Named in full: ${d.y_full.map((r) => `<span class="mono">${esc(r[0])}</span>&nbsp;${fmt(r[1])}`).join(' · ') || '—'}</div></div>
    </div>
    <div class="panel" style="margin-bottom:1rem"><h2>The people</h2>
      <div class="tablewrap"><table><thead><tr><th>Individual</th><th class="n nw">Years ago</th><th class="nw">Date</th><th>Where</th>
        <th class="nw">Maternal</th><th class="nw">Paternal</th><th class="nw">On your lines</th></tr></thead><tbody>
        ${d.people.map((p) => `<tr><td class="mono nw">${esc(p.id)}</td><td class="n">${fmt(p.years)}</td><td class="nw faint">${esc(bcad(p.years))}</td>
          <td class="nw">${esc(p.country)}</td><td class="mono nw">${esc(p.mt || '—')}</td><td class="mono nw">${esc(p.y || '—')}</td>
          <td class="nw">${[sharedCell(p.shares_mt, p.close_mt, 'maternal'), sharedCell(p.shares_y, p.close_y, 'paternal')].filter(Boolean).join('<br>') || '<span class="faint">—</span>'}</td></tr>`).join('')}
      </tbody></table></div>
      <p class="faint" style="font-size:.8rem;margin-bottom:0">Oldest first. Showing ${fmt(d.shown)} of ${fmt(d.n)}.</p></div>
    ${d.neighbours.length ? `<div class="panel"><h2>Who else was there</h2>
      <p class="muted" style="margin-top:0">Other groups whose people were found within a couple of degrees of these sites, within a couple of thousand years
        either side — neighbours in place and time, whether or not they were related.</p>
      <div class="chips">${d.neighbours.map((g) => `<a class="chip" href="#/ancgroup/${encodeURIComponent(g[0])}">${esc(g[0])} <span class="faint num">${fmt(g[1])}</span></a>`).join('')}</div></div>` : ''}`;
  const el = $('#gmap');
  if (el && d.places.length) drawGroupMap(el, await world(), d.places);
  annotate(content());
}

// ---- visible traits: the evidence, not a verdict ----------------------------------------
// The page deliberately stops short of predicting anyone's appearance. Every claim on it is
// either a frequency (measured) or a row from the GWAS Catalog (published), and the reader
// can follow each one to its paper.
const APPEAR_GROUPS = [['EUR', 'Europe'], ['SAS', 'South Asia'], ['EAS', 'East Asia'],
  ['AFR', 'Africa'], ['ADM', 'Americas']];

function freqGrad(f) {
  if (!f || !f.by_group) return '';
  const cells = APPEAR_GROUPS.filter(([g]) => f.by_group[g] != null).map(([g, name]) => {
    const v = f.by_group[g];
    return `<span class="fg" data-tip="${esc(name)}: the ${esc(f.allele)} allele is at ${pct(v)} on average across the ${esc(g)} reference populations">
      <span class="fgn">${esc(name)}</span><span class="minibar"><i style="width:${(v * 100).toFixed(1)}%"></i></span><span class="fgv">${pct(v, 0)}</span></span>`;
  }).join('');
  return `<div class="freqgrad">${cells}</div>`;
}

// In a table cell the five wrapped bars of freqGrad() are unreadable, so the regions where
// the allele actually turns up are named instead, commonest first.
function freqTop(f, n = 3) {
  if (!f || !f.by_group) return '<span class="faint">–</span>';
  const named = Object.fromEntries(APPEAR_GROUPS);
  const seen = Object.entries(f.by_group).filter(([, v]) => v >= 0.01)
    .sort((a, b) => b[1] - a[1]).slice(0, n);
  if (!seen.length) return '<span class="faint">under 1% everywhere</span>';
  return seen.map(([g, v]) => `${esc(named[g] || g)}&nbsp;${pct(v, 0)}`).join(' · ');
}

function appearNoteCard(a) {
  const gt = a.typed ? `<span class="mono">${esc(a.genotype)}</span>` : '<span class="faint">not on this chip</span>';
  const copies = a.typed && a.derived && /^[ACGT]+$/.test(a.genotype)
    ? a.genotype.split('').filter((c) => c === a.derived).length : null;
  return `<div class="vcard">
    <div class="vhead">
      <div><b>${esc(a.gene)}</b>${a.aka ? ` <span class="faint">${esc(a.aka)}</span>` : ''}
        <a class="mono vrs" href="#/snp/${esc(a.rsid)}">${esc(a.rsid)}</a></div>
      ${a.tier ? `<span class="tier inline" data-tip="Evidence grade ${esc(a.tier)}"><i style="background:${TIER_COLOR(a.tier)}">${esc(a.tier)}</i></span>` : ''}
    </div>
    <div class="vgt">In your file: ${gt}${copies != null
      ? ` <span class="faint">— ${copies === 0 ? 'no copies' : copies === 1 ? 'one copy' : 'two copies'} of ${esc(a.derived)}, the derived allele</span>` : ''}</div>
    <p class="vnote">${esc(a.note)}</p>
    ${freqGrad(a.freq)}
  </div>`;
}

function appearMc1r(m) {
  const row = (r) => `<tr>
    <td class="mono"><a href="#/snp/${esc(r.rsid)}">${esc(r.rsid)}</a></td>
    <td>${esc(r.aka)}</td>
    <td>${r.strength === 'strong' ? '<b>strong (R)</b>' : '<span class="faint">weak (r)</span>'}</td>
    <td class="mono">${esc(r.genotype)}</td>
    <td class="n">${r.copies == null ? '–' : r.copies}</td>
    <td class="faint">${freqTop(r.freq)}</td></tr>`;
  const total = m.strong_copies + m.weak_copies;
  const summary = total === 0
    ? `None of the nine MC1R variants below is present in your file — every one reads as the common allele.`
    : `Your file carries ${m.strong_copies === 0 ? 'no' : m.strong_copies} strong-allele cop${m.strong_copies === 1 ? 'y' : 'ies'} and ${m.weak_copies === 0 ? 'no' : m.weak_copies} weak-allele cop${m.weak_copies === 1 ? 'y' : 'ies'} across the nine positions below.`;
  return `<div class="panel">
    <h2>MC1R, the red-hair gene</h2>
    <p class="muted" style="margin-top:0">${esc(summary)}</p>
    <p class="vnote">${esc(m.note)}</p>
    <div class="tablewrap"><table><thead><tr><th>SNP</th><th>Change</th><th>Class</th>
      <th>Your genotype</th><th class="n nw">Copies</th><th>Where the variant is found</th></tr></thead>
      <tbody>${m.rows.map(row).join('')}</tbody></table></div>
    ${m.untyped.length ? `<p class="faint" style="font-size:.82rem;margin:.5rem 0 0">Not typed in this file: ${m.untyped.map((u) => esc(u.aka)).join(', ')}.</p>` : ''}
  </div>`;
}

function appearSection(s) {
  const rows = s.variants.map((v) => {
    const r = v.rows[0];
    return `<tr>
      <td class="mono"><a href="#/snp/${esc(v.rsid)}">${esc(v.rsid)}</a></td>
      <td>${esc(v.gene || '–')}${v.aka ? ` <span class="faint">${esc(v.aka)}</span>` : ''}</td>
      <td class="mono">${esc(v.genotype || '–')}</td>
      <td class="n">${r.copies == null ? '–' : r.copies} <span class="faint">× ${esc(r.allele)}</span></td>
      <td>${esc(r.reported || r.trait)}</td>
      <td class="n nw">${r.effect == null ? '–' : fmtShort(r.effect)}</td>
      <td class="n nw">${sci(r.p)}</td>
      <td class="n">${v.studies}</td>
      <td>${r.pubmed ? `<a href="https://pubmed.ncbi.nlm.nih.gov/${esc(r.pubmed)}/" target="_blank" rel="noreferrer">PubMed</a>` : ''}</td>
    </tr>`;
  }).join('');
  return `<div class="panel">
    <h2>${esc(s.name)}</h2>
    <p class="muted" style="margin-top:0">${esc(s.blurb)}</p>
    <p class="faint" style="font-size:.85rem">${fmt(s.total_variants)} variant${s.total_variants === 1 ? '' : 's'} in your file have a published association with ${s.traits.length === 1 ? 'this trait' : 'these traits'}${s.total_variants > s.variants.length ? `; the ${s.variants.length} with the most studies behind them are listed` : ''}. Catalogue trait name${s.traits.length === 1 ? '' : 's'}: ${s.traits.map((t) => `<a href="#/gwas/${encodeURIComponent(t)}">${esc(t)}</a>`).join(', ')}.</p>
    <div class="tablewrap"><table><thead><tr><th>SNP</th><th>Gene</th><th>Your genotype</th>
      <th class="n nw">Counted allele</th><th>Reported association</th><th class="n nw">Effect</th>
      <th class="n nw">p</th><th class="n nw">Studies</th><th></th></tr></thead>
      <tbody>${rows}</tbody></table></div>
  </div>`;
}

async function viewAppearance() {
  const d = await api('/api/appearance').catch(() => null);
  if (!d) { content().innerHTML = '<div class="empty"><p>Visible traits could not be read.</p></div>'; return; }
  const sk = await api('/api/skin').catch(() => null);
  const typed = d.annotated.filter((a) => a.typed).length;
  content().innerHTML = `
    <div class="pagehead"><div><h1>Visible traits</h1>
      <div class="muted">What published studies report about the appearance-associated variants in your file: which allele each study counted, what it was associated with, how strong the association was, and in whom.</div></div></div>

    <div class="notice" style="margin-bottom:1rem">
      <b>This page reports evidence, not a verdict.</b>
      An association is a statement about a group of people, not about you: it says that among the
      thousands of people in a study, carriers of one allele differed on average from carriers of the
      other. It does not say which side of that average any individual falls on. Most of these studies
      were run in people of European ancestry, so an allele's listed effect may be weaker, absent or
      simply unmeasured elsewhere. Gene Browser deliberately does not combine these rows into a single
      prediction of what you look like — the number would hide both its own uncertainty and the
      population it came from. The rows are more informative than the guess.
    </div>


    ${!d.gwas_installed ? installHint('The GWAS Catalog', 'genebrowser db fetch gwas', 'gwas') : ''}

    <div class="panel">
      <h2>The well-studied variants</h2>
      <p class="muted" style="margin-top:0">${typed} of ${d.annotated.length} variants with a worked-out mechanism are typed in your file. For each one: what the gene does, what your file reads at that position, and how common the derived allele is in the 1000 Genomes reference populations.</p>
      <div class="vcards">${d.annotated.map(appearNoteCard).join('')}</div>
      <p class="faint" style="font-size:.8rem;margin:.6rem 0 0">Frequencies are the mean across the reference populations of each region (1000 Genomes phase 3 via Ensembl GRCh37). A region is omitted where the allele was not observed.</p>
    </div>

    ${appearMc1r(d.mc1r)}
    ${skinPanel(sk)}
    ${d.sections.map(appearSection).join('')}
    ${d.empty_sections.length ? `<p class="faint">No variant in your file has a published association with: ${d.empty_sections.map(esc).join(', ')}.</p>` : ''}
    <p class="faint" style="font-size:.82rem">Associations come from the NHGRI-EBI GWAS Catalog; p-values and effect sizes are as the catalogue records them, and an effect size is only comparable within one study. Open any SNP for every association recorded against it.</p>`;
}

// ---- skin colour: the published coefficients, not a score ------------------------------
function skinBeta(w) {
  if (w.unstable) return '<td class="n faint" title="Degenerate fit, not interpretable">n/a</td>';
  const v = `${w.beta > 0 ? '+' : ''}${w.beta.toFixed(2)}`;
  return `<td class="n ${w.significant ? (w.beta > 0 ? 'up' : 'down') : 'faint'}">${v}</td>`;
}

function skinRow(v, cats) {
  return `<tr>
    <td><a class="rs" data-href="#/snp/${esc(v.rsid)}">${esc(v.rsid)}</a></td>
    <td class="faint">${esc(v.gene)}</td>
    <td><code>${esc(v.allele)}</code></td>
    <td><code>${v.genotype ? esc(v.genotype) : '--'}</code></td>
    <td class="n">${v.copies === null ? '·' : v.copies}</td>
    <td class="n faint">${v.mean_dosage.toFixed(2)}</td>
    ${cats.map((c) => skinBeta(v.weights[c.id])).join('')}</tr>`;
}

function skinPanel(s) {
  if (!s || !s.installed) return '';
  const cats = s.categories;
  const typed = s.variants.filter((v) => v.typed);
  return `<div class="panel">
    <h2>Skin colour: the published coefficients</h2>
    <p class="muted" style="margin-top:0">Walsh et al. 2017 selected 36 variants for skin colour
    prediction and published what each one contributes to each of five categories. ${s.typed} of
    ${s.total} are typed in your file. Below is your genotype at each, beside the published numbers.</p>
    <div class="notice" style="margin:.4rem 0 1rem">
      <b>These are not added up, and deliberately so.</b> The numbers below come from five separate
      fits, each asking "this category versus all the others", and they are reported in the paper to
      show which variant matters where — they are not the coefficients of the model it deploys, which
      is why no intercepts are published alongside them. Summing them is not a rougher version of that
      model but a different and unsound calculation: do it and rs1426654, the strongest skin
      pigmentation variant known, ends up pushing a genome toward the darkest category precisely
      because it carries none of the dark-associated allele. So this page shows the evidence and
      leaves the arithmetic undone. Nothing here states what colour your skin is.
    </div>
    <div class="tablewrap"><table class="data">
      <thead><tr><th>Variant</th><th>Gene</th><th>Counted</th><th>You</th><th class="n">Copies</th>
        <th class="n">Avg</th>${cats.map((c) => `<th class="n">${esc(c.name)}</th>`).join('')}</tr></thead>
      <tbody>${typed.map((v) => skinRow(v, cats)).join('')}</tbody></table></div>
    <p class="faint" style="font-size:.8rem;margin:.6rem 0 0">
      <b>Counted</b> is the allele the study measured, on the forward strand; <b>Copies</b> is how many
      you carry of it and <b>Avg</b> how many an average person carries across the 26 1000 Genomes
      reference populations, so you can see whether you are unusual at that position. A coefficient is
      shown in colour where p&nbsp;&lt;&nbsp;0.05. <b>n/a</b> marks a degenerate fit: twelve of the
      paper's 180 coefficients run from 11.8 to 23.2 at p&nbsp;&gt;&nbsp;0.99, which is what a logistic
      regression does when an allele is absent from a category in the training data, and they carry no
      information.
      ${s.untyped.length ? `${s.untyped.length} of the 36 are not typed in your file: ${s.untyped.map(esc).join(', ')}.` : ''}
      Source: ${esc(s.source.source)}, doi:${esc(s.source.doi)}, ${esc(s.source.licence)}.
    </p>
  </div>`;
}

// ---- ancient ancestry -------------------------------------------------------------------
const ANC_COLOR = { HG: 'var(--series-3)', ANF: 'var(--series-4)', STEPPE: 'var(--series-2)',
  EAS: 'var(--series-7)', AFR: 'var(--series-1)' };
async function viewAncient() {
  const d = await api('/api/ancient');
  if (!d) { content().innerHTML = '<div class="empty">The ancient reference panel is not included in this build.</div>'; return; }
  if (d.status !== 'ok') { content().innerHTML = `<div class="empty">Only ${fmt(d.markers)} markers are shared with the ancient panel, which is too few.</div>`; return; }
  const shown = d.components.filter((c) => c.share >= 0.005);
  const v = d.validation || {};
  const names = {};
  d.components.forEach((c) => { names[c.code] = c.name; });
  return content().innerHTML = `
    <div class="pagehead"><div><h1>Ancient ancestry</h1>
      <div class="muted">Europe today was formed by three ancient peoples meeting. This estimates how much of your DNA came from each.</div></div></div>
    <div class="notice" style="margin-bottom:1rem"><b>Approximate proportions, not a formal analysis.</b>
      Published figures come from f-statistics with carefully chosen outgroups, which also test whether a model fits at all. This uses the same mixture method
      as the origins pages, so read the percentages as rough. The model is built for European ancestry: the two ancient outgroups exist to catch ancestry the
      European sources cannot explain, not to describe it properly.</div>
    <div class="panel">
      ${legend(shown.map((c) => ({ label: c.name, color: ANC_COLOR[c.code], value: pct(c.share, 0) })))}
      ${segBar(shown.map((c) => ({ label: c.name, value: c.share, color: ANC_COLOR[c.code] })), 34)}
      <div class="anccards">${shown.map((c) => `<div class="anccard">
        <div class="ah"><span class="kind-dot" style="background:${ANC_COLOR[c.code]}"></span><b>${esc(c.name)}</b>
          <span class="av num">${pct(c.share, 0)}</span></div>
        <div class="muted">${esc(c.description)}</div>
        <div class="faint" style="font-size:.78rem;margin-top:.3rem">90% range ${pct(c.range[0], 0)}–${pct(c.range[1], 0)} · ${fmt(c.references)} ancient reference individuals</div>
      </div>`).join('')}</div>
      <p class="faint" style="font-size:.8rem;margin-bottom:0">${fmt(d.markers)} of the ${fmt(d.shared)} markers your chip shares with the panel.
        ${esc(d.model)}. Reference people: Allen Ancient DNA Resource (CC0).</p>
    </div>
    ${Object.keys(v).length ? `<div class="panel" style="margin-top:1rem"><h2>How the model scores on people whose answer is known</h2>
      <p class="muted" style="margin-top:0">The same calculation run on present-day reference groups. These are not your results: they are the check that the
      model behaves as published work says it should, which is why the steppe share rises as you move north and east.</p>
      <div class="tablewrap"><table><thead><tr><th>Group</th>${d.components.map((c) => `<th class="n nw">${esc(c.name.split(' ').slice(-1)[0])}</th>`).join('')}</tr></thead><tbody>
        ${Object.entries(v).map(([grp, row]) => `<tr><td class="nw">${esc(grp)}</td>${d.components.map((c) => `<td class="n">${pct(row[c.code] || 0, 0)}</td>`).join('')}</tr>`).join('')}
      </tbody></table></div></div>` : ''}`;
}

// ---- relatives --------------------------------------------------------------------------
const relState = { result: null, name: '' };
function relKaryogram(d) {
  const chroms = Object.keys(d.lengths);
  const maxLen = Math.max(...Object.values(d.lengths));
  const W = 1000, rowH = 15, lab = 30, H = chroms.length * rowH + 4;
  const x = (bp) => lab + (bp / maxLen) * (W - lab - 6);
  const band = (s, y, h, fill, label) => `<rect x="${x(s.start).toFixed(1)}" y="${y}" width="${Math.max(2, x(s.end) - x(s.start)).toFixed(1)}"
    height="${h}" rx="1.5" fill="${fill}" data-tip="${esc(`<b>Chromosome ${s.chrom}</b>${(s.start / 1e6).toFixed(0)}–${(s.end / 1e6).toFixed(0)} Mb · ${s.mb.toFixed(1)} Mb · ${label}`)}"></rect>`;
  return `<svg viewBox="0 0 ${W} ${H}" class="karyo" role="img" aria-label="Stretches of DNA shared between the two files">
    ${chroms.map((ch, i) => {
      const y = i * rowH + 4;
      return `<text x="${lab - 8}" y="${y + 8}" text-anchor="end" class="axis">${ch}</text>
        <rect x="${lab}" y="${y + 2}" width="${(x(d.lengths[ch]) - lab).toFixed(1)}" height="9" rx="2" fill="var(--grid)"></rect>
        ${d.segments.filter((s) => s.chrom === ch).map((s) => band(s, y + 2, 9, 'var(--series-3)', 'shared on one copy')).join('')}
        ${d.full_segments.filter((s) => s.chrom === ch).map((s) => band(s, y + 2, 9, 'var(--series-1)', 'shared on both copies')).join('')}`;
    }).join('')}</svg>`;
}
function relResult(d) {
  if (d.status === 'too_few_markers') {
    return `<div class="empty">Only ${fmt(d.shared_markers)} markers are present in both files, and at least ${fmt(d.needed)} are needed.
      That usually means the two files come from very different chips, or that one is not raw DNA data.</div>`;
  }
  const rows = [
    ['Kinship coefficient', d.kinship.toFixed(4), 'about 0.25 for a parent or child, 0.125 for a half-sibling or grandparent, 0.0625 for a first cousin'],
    ['DNA shared on one copy', `${d.shared_mb.toFixed(0)} Mb (${d.shared_percent}%)`, `stretches of at least ${d.thresholds.min_segment_mb} Mb`],
    ['Shared on both copies', `${d.full_match_mb.toFixed(0)} Mb (${d.full_match_percent}%)`, 'siblings have about a quarter; a parent and child have none'],
    ['Markers compared', fmt(d.shared_markers), 'present in both files'],
  ];
  return `<div class="bigresult"><span class="bg rel">${esc(d.headline)}</span>
      <div><b>Most likely relationship</b><div class="muted">Compared with <b>${esc(d.name)}</b>. Degree of relationship: ${esc(d.degree)}.</div></div></div>
    <div class="panel"><table class="data"><tbody>${rows.map(([k, v, note]) => `<tr><td class="nw">${esc(k)}</td>
      <td class="n nw"><b>${esc(v)}</b></td><td class="faint">${esc(note)}</td></tr>`).join('')}</tbody></table></div>
    ${d.segments.length ? `<div class="panel" style="margin-top:1rem"><h2>Where the shared DNA sits</h2>
      <div class="chart">${relKaryogram(d)}</div>
      <div class="legend faint"><span class="nw"><i style="background:var(--series-3)"></i>shared on one copy</span>
        <span class="nw"><i style="background:var(--series-1)"></i>shared on both copies</span>
        <span>Lengths are in millions of bases, not centimorgans, so they are not directly comparable to a testing company's "shared cM".</span></div></div>`
      : '<div class="empty" style="margin-top:1rem">No shared stretches long enough to report.</div>'}`;
}
async function viewRelatives() {
  content().innerHTML = `
    <div class="pagehead"><div><h1>Compare with a relative</h1>
      <div class="muted">Load a second person's DNA file to see whether you share DNA, how much, and what relationship fits.</div></div></div>
    <div class="notice" style="margin-bottom:1rem"><b>Only use someone else's file with their permission.</b>
      A DNA file says things about a person's health and family that they may not want shared, and a comparison can reveal relationships nobody expected —
      that is not always welcome news. The second file is read in memory, compared, and discarded: it is never saved on this computer and never sent anywhere.</div>
    <div class="panel"><h2>Second file</h2>
      <p class="muted" style="margin-top:0">A 23andMe, AncestryDNA, MyHeritage or FamilyTreeDNA file, zipped or not.</p>
      <input type="file" id="relfile" accept=".txt,.csv,.zip,.gz">
      <div id="relmsg" class="faint" style="margin-top:.5rem"></div></div>
    <div id="relout" style="margin-top:1rem">${relState.result ? relResult(relState.result) : ''}</div>`;
  $('#relfile').onchange = async (e) => {
    const file = e.target.files[0];
    if (!file) return;
    $('#relmsg').innerHTML = `Comparing ${esc(file.name)}…<div class="spinner"></div>`;
    try {
      const d = await api('/api/relative', { method: 'POST', body: file, headers: { 'X-Filename': encodeURIComponent(file.name) } });
      relState.result = d; relState.name = file.name;
      $('#relmsg').textContent = '';
      $('#relout').innerHTML = relResult(d);
    } catch (err) { $('#relmsg').textContent = 'Could not compare that file: ' + err.message; }
  };
}

// ---- blood types ------------------------------------------------------------------------
// escape first, then turn the surviving **markers** into bold: never the other way round
const mdBold = (s) => esc(s).replace(/\*\*(.+?)\*\*/g, '<b>$1</b>');
async function viewBlood() {
  const d = await api('/api/bloodtypes');
  const abo = d.systems.find((s) => s.system === 'ABO');
  const card = (s) => `<div class="panel blood${s.result ? '' : ' unknown'}">
    <div class="bh"><h2>${esc(s.name)}</h2>${s.result
      ? `<span class="bres">${esc(s.result)}</span>${s.confidence && s.confidence !== 'high' ? `<span class="modetag">${esc(s.confidence)} confidence</span>` : ''}`
      : '<span class="faint">not determined</span>'}</div>
    ${s.markers.length ? `<table class="data bmark"><tbody>${s.markers.map((m) => `<tr>
      <td class="mono nw"><a href="#/snp/${esc(m.rsid)}">${esc(m.rsid)}</a></td>
      <td class="mono nw gt">${esc(m.genotype)}</td><td class="faint">${esc(m.reads)}</td></tr>`).join('')}</tbody></table>` : ''}
    ${(s.notes || []).map((n) => `<p class="muted bn">${mdBold(n)}</p>`).join('')}
    ${(s.caveats || []).length ? `<ul class="tight faint bcav">${s.caveats.map((c) => `<li>${esc(c)}</li>`).join('')}</ul>` : ''}
  </div>`;
  content().innerHTML = `
    <div class="pagehead"><div><h1>Blood types</h1>
      <div class="muted">Blood group antigens read from the markers your chip carries — including the one everybody asks about, and why it isn't there.</div></div></div>
    <div class="notice" style="margin-bottom:1rem"><b>Never use this for a transfusion, surgery or pregnancy care.</b>
      Blood banks type blood serologically every single time, and they are right to. Predicting ABO from chip markers agrees with laboratory typing
      about 97% of the time, and the 3% are real people. Subgroups such as A2, cis-AB and the O2 allele are invisible to these markers.</div>
    ${abo && abo.result ? `<div class="bigresult"><span class="bg">${esc(abo.result)}</span>
      <div><b>Your likely ABO group</b><div class="muted">Rh factor is a separate gene, and cannot be read from this file — see below.</div></div></div>` : ''}
    <div class="bloodgrid">${d.systems.map(card).join('')}</div>
    <p class="faint" style="font-size:.8rem;margin-top:1rem">Markers read on the ${esc(d.strand)} strand.
      Mappings verified against Ensembl GRCh37, dbSNP, ClinVar and UniProt; ABO algorithm and accuracy from Opi et al. 2023 and Yamamoto 2021.</p>`;
}

// ---- what it adds up to -----------------------------------------------------------------
const FLAG_DOT = (f) => `<span class="kind-dot" style="background:${f === 'notable' ? 'var(--serious)' : 'var(--text-muted)'}"></span>`;
async function viewSynthesis() {
  const d = await api('/api/synthesis');
  const kindLabel = { trait: 'Trait', carrier: 'Carrier & risk', drug: 'Drug genes', roh: 'Homozygosity' };
  content().innerHTML = `
    <div class="pagehead"><div><h1>What it adds up to</h1>
      <div class="muted">Your results read together: which findings act on the same system, where your genotype meets something you can change, and what stands out across every page.</div></div></div>
    <div class="notice" style="margin-bottom:1rem"><b>What this can and can't do.</b>
      It groups findings and lists gene-environment pairs that are actually published. It does <strong>not</strong> claim interactions between your genes:
      statistical interaction between variants is rarely replicated in people, and a correlation needs a population, not one genome. Nothing here is medical advice.</div>

    <h2>Stands out</h2>
    ${d.stands_out.length ? `<div class="cards">${d.stands_out.slice(0, 12).map((s) => `<div class="card" data-href="${s.href}">
        <div class="top"><div class="t">${esc(s.title)}</div>${s.evidence ? tierBadge(s.evidence, false, true) : `<span class="modetag">${esc(kindLabel[s.kind] || '')}</span>`}</div>
        <div class="s">${esc(s.detail || '')}</div></div>`).join('')}</div>`
      : '<div class="empty">Nothing flagged as notable. That is the most common result.</div>'}

    <h2 style="margin-top:1.6rem">Things to watch out for</h2>
    <p class="muted">Gene-environment pairs with published evidence, strongest first. These are the places where what you do can matter more than average — which is also why they're worth reading calmly rather than anxiously.</p>
    ${d.exposures.length ? `<div class="exposures">${d.exposures.map((e) => `<div class="expo${e.flag === 'notable' ? ' notable' : ''}">
        <div class="eh"><span class="ex nw">${esc(e.exposure)}</span><span class="et">${esc(e.title)}</span>${e.evidence ? tierBadge(e.evidence, false, true) : ''}</div>
        <div class="er"><b>Your result:</b> ${esc(e.label || e.summary || '–')}</div>
        <div class="muted">${esc(e.why)}</div>
        <div class="ec"><b>Worth considering:</b> ${esc(e.consider)}</div></div>`).join('')}</div>`
      : '<div class="empty">None of these markers are on your chip.</div>'}

    <h2 style="margin-top:1.6rem">Findings that act on the same system</h2>
    <p class="muted">Related results read together. Where several point the same way it is a simple count, not a combined prediction.</p>
    <div class="cards">${d.pathways.map((p) => `<div class="card pathway">
      <div class="top"><div class="t">${esc(p.name)}</div><span class="modetag">${p.n_notable ? `${p.n_notable} of ${p.n} notable` : `${p.n} typical`}</span></div>
      <div class="s">${esc(p.text)}</div>
      <div class="plist">${p.results.map((r) => `<div class="prow" data-href="#/traits/${r.id}" data-tip="${esc(`<b>${r.title}</b>${r.label || ''}${r.summary ? `<br>${r.summary}` : ''}`)}">${FLAG_DOT(r.flag)}<span class="pn ell">${esc(r.title)}</span><span class="pl faint ell">${esc(r.label || r.summary || '')}</span></div>`).join('')}</div>
    </div>`).join('')}</div>

    ${d.pleiotropy.length ? `<h2 style="margin-top:1.6rem">Variants that turn up again and again</h2>
    <p class="muted">Variants you carry that turn up across several different <i>kinds</i> of trait. Counting trait names instead would just rank the variants measured by the biggest studies: a single metabolomics experiment measures thousands of molecules. This still describes what has been studied, not everything a variant does.</p>
    <div class="tablewrap"><table><thead><tr><th>Variant</th><th>Gene</th><th class="n nw">Copies</th><th class="n nw">Kinds</th><th>Kinds of trait</th></tr></thead><tbody>
      ${d.pleiotropy.map((v) => `<tr><td class="nw"><a href="#/snp/${esc(v.rsid)}">${esc(v.rsid)}</a></td><td class="nw">${v.gene ? `<i>${esc(v.gene)}</i>` : ''}</td>
        <td class="n">${v.copies}</td><td class="n">${v.n}</td><td>${esc(v.cats.join(' · '))}</td></tr>`).join('')}</tbody></table></div>` : ''}`;
}

// ---- chromosome painting ----------------------------------------------------------------
const MACRO_COLOR = { EUR: 'var(--series-2)', AFR: 'var(--series-1)', EAS: 'var(--series-3)', CSA: 'var(--series-4)',
  AME: 'var(--series-5)', MENA: 'var(--series-6)', WAS: 'var(--series-7)', OCE: 'var(--series-8)' };
function paintKaryogram(d) {
  const chroms = Object.keys(d.lengths);
  const maxLen = Math.max(...Object.values(d.lengths));
  const W = 1000, rowH = 15, lab = 30, H = chroms.length * rowH + 4;
  const x = (bp) => lab + (bp / maxLen) * (W - lab - 6);
  return `<svg viewBox="0 0 ${W} ${H}" class="karyo" role="img" aria-label="Each chromosome painted by the region it most resembles">
    ${chroms.map((ch, i) => {
      const y = i * rowH + 4;
      const segs = d.segments.filter((s) => s.chrom === ch).map((s) => {
        const w = Math.max(2, x(s.end) - x(s.start));
        const fill = s.region ? MACRO_COLOR[s.region] : 'var(--grid)';
        const tip = `<b>Chromosome ${ch}</b>${(s.start / 1e6).toFixed(0)}–${(s.end / 1e6).toFixed(0)} Mb · ${s.markers} markers<br>${
          s.region ? `${esc(d.macro_names[s.region])} · ${Math.round(s.confidence * 100)}% confident` : `Not confident enough to label (best guess ${esc(d.macro_names[s.runner_up] || '')})`}`;
        return `<rect x="${x(s.start).toFixed(1)}" y="${y}" width="${w.toFixed(1)}" height="9" rx="1.5" fill="${fill}" data-tip="${esc(tip)}"></rect>`;
      }).join('');
      return `<text x="${lab - 8}" y="${y + 8}" text-anchor="end" class="axis">${ch}</text>
        <rect x="${lab}" y="${y + 2}" width="${(x(d.lengths[ch]) - lab).toFixed(1)}" height="5" rx="2" fill="var(--grid)"></rect>${segs}`;
    }).join('')}</svg>`;
}
async function viewPainting() {
  const d = await api('/api/painting');
  if (!d) { content().innerHTML = '<div class="empty">The regional reference panel is not installed in this build.</div>'; return; }
  const shares = Object.entries(d.share);
  const v = d.validation;
  content().innerHTML = `
    <div class="pagehead"><div><h1>Chromosome painting</h1>
      <div class="muted">Each stretch of each chromosome, labelled with the part of the world it most resembles.</div></div></div>
    <div class="notice" style="margin-bottom:1rem"><b>Read this as a broad sketch, not a map of your ancestors.</b>
      Your file doesn't say which copy of each chromosome came from which parent, so every stretch gets one label for both copies.
      Regions inside one continent are far too similar to tell apart stretch by stretch, so painting works at the level of continents and
      large world regions only${v ? `. On reference people held out of the panel, ${Math.round(v.macro_correct * 100)}% of labelled windows land in the right one,
      and ${Math.round(v.unlabelled * 100)}% are left unlabelled` : ''}.</div>
    ${shares.length ? `<div class="panel"><h2>Share of labelled stretches</h2>
      ${legend(shares.map(([m, s]) => ({ label: d.macro_names[m], color: MACRO_COLOR[m], value: pct(s, 0) })))}
      ${segBar(shares.map(([m, s]) => ({ label: d.macro_names[m], value: s, color: MACRO_COLOR[m] })), 30)}</div>` : ''}
    <div class="panel" style="margin-top:1rem"><h2>Your chromosomes</h2>
      <div class="chart">${paintKaryogram(d)}</div>
      <div class="legend faint">${shares.map(([m]) => `<span class="nw"><i style="background:${MACRO_COLOR[m]}"></i>${esc(d.macro_names[m])}</span>`).join('')}
        <span class="nw"><i style="background:var(--grid)"></i>not confident</span>
        <span>Hover a stretch for its position and confidence.</span></div>
      <p class="faint" style="font-size:.8rem;margin-bottom:0">${fmt(d.segments.length)} windows of ${d.window} markers across ${fmt(d.markers)} markers your chip shares with the panel.
        A window is labelled only when one region reaches ${Math.round(d.min_confidence * 100)}% probability; ${fmt(d.unlabelled)} did not.
        Gaps are centromeres and regions the panel doesn't cover.</p></div>`;
}

// ---- runs of homozygosity ---------------------------------------------------------------
const rohState = { shown: false };
const rohColor = (mb) => (mb >= 16 ? 'var(--seq-6)' : mb >= 8 ? 'var(--seq-5)' : mb >= 4 ? 'var(--seq-4)' : 'var(--seq-3)');
function rohKaryogram(d) {
  const chroms = Object.keys(d.lengths);
  const maxLen = Math.max(...Object.values(d.lengths));
  const W = 1000, rowH = 13, lab = 30, H = chroms.length * rowH + 4;
  const x = (bp) => lab + (bp / maxLen) * (W - lab - 6);
  const rows = chroms.map((ch, i) => {
    const y = i * rowH + 4;
    const segs = d.segments.filter((s) => s.chrom === ch).map((s) => `<rect x="${x(s.start).toFixed(1)}" y="${y}" width="${Math.max(2, x(s.end) - x(s.start)).toFixed(1)}"
      height="9" rx="2" fill="${rohColor(s.mb)}" data-tip="${esc(`<b>Chromosome ${ch}</b>${(s.start / 1e6).toFixed(1)}–${(s.end / 1e6).toFixed(1)} Mb · ${s.mb.toFixed(1)} Mb long · ${fmt(s.snps)} SNPs`)}"></rect>`).join('');
    return `<text x="${lab - 8}" y="${y + 8}" text-anchor="end" class="axis">${ch}</text>
      <rect x="${lab}" y="${y + 3}" width="${(x(d.lengths[ch]) - lab).toFixed(1)}" height="4" rx="2" fill="var(--grid)"></rect>${segs}`;
  }).join('');
  return `<svg viewBox="0 0 ${W} ${H}" class="karyo" role="img" aria-label="Runs of homozygosity on each chromosome">${rows}</svg>`;
}
function rohScale(d) {
  const rows = [...d.reference.map((r) => ({ label: r.label, mb: r.mb, you: false })), { label: 'You', mb: d.long_mb, you: true }];
  const max = Math.max(...rows.map((r) => r.mb), 1);
  return `<div class="odds">${rows.map((r) => `<div class="orow${r.you ? ' you' : ''}" style="grid-template-columns:minmax(0,15rem) 1fr 4.5rem">
    <span class="ol ell" data-tip="${esc(r.label)}">${r.you ? '<b>You</b>' : esc(r.label)}</span>
    <span class="ob"><i style="width:${Math.max(r.mb > 0 ? 0.6 : 0, (r.mb / max) * 100)}%;${r.you ? 'background:var(--accent)' : 'background:var(--seq-2)'}"></i></span>
    <span class="ov num nw">${r.you ? '' : '~'}${fmt(Math.round(r.mb))} Mb</span></div>`).join('')}</div>`;
}
async function viewRoh() {
  const intro = `<div class="pagehead"><div><h1>Runs of homozygosity</h1>
      <div class="muted">Long stretches where the DNA you got from your mother and your father is identical, because both copies trace back to one shared ancestor.</div></div></div>`;
  if (!rohState.shown) {
    content().innerHTML = `${intro}
      <div class="panel" style="max-width:52rem"><h2>Before you look</h2>
      <p>Short runs are normal: everyone has them, and they mostly reflect the size and history of the populations your ancestors lived in.
        <b>Long runs can show that your parents are related to each other</b>, for example as cousins, sometimes without their knowing.
        Some people would rather not find that out by surprise.</p>
      <p class="muted">Nothing here is stored or sent anywhere. You can come back to this page later.</p>
      <button class="btn" id="rohshow">Show my results</button></div>`;
    $('#rohshow').onclick = () => { rohState.shown = true; viewRoh(); };
    return;
  }
  const d = await api('/api/roh');
  const maxC = Math.max(1, ...d.classes.map((c) => c.mb));
  content().innerHTML = `${intro}
    <div class="tiles">
      <div class="tile"><div class="k">Total in runs</div><div class="v">${d.total_mb.toFixed(0)} Mb</div><div class="faint" style="font-size:.8rem">${pct(d.froh, 1)} of the ${fmt(d.genome_mb)} Mb your chip spans</div></div>
      <div class="tile"><div class="k">Runs found</div><div class="v">${fmt(d.count)}</div><div class="faint" style="font-size:.8rem">each at least 1 Mb and 100 SNPs</div></div>
      <div class="tile"><div class="k">In long runs (8 Mb+)</div><div class="v">${d.long_mb.toFixed(0)} Mb</div><div class="faint" style="font-size:.8rem">the part that reflects recent shared ancestry</div></div>
    </div>
    <div class="panel" style="margin-top:1rem"><h2>Where the runs are</h2>
      <div class="chart">${rohKaryogram(d)}</div>
      <div class="legend faint">${[['1–4 Mb', 2], ['4–8 Mb', 5], ['8–16 Mb', 10], ['16 Mb+', 20]].map(([l, v]) => `<span class="nw"><i style="background:${rohColor(v)}"></i>${l}</span>`).join('')}
        <span>Hover a run for its position. Gaps in the grey tracks are centromeres and regions chips don't cover.</span></div></div>
    <div class="grid2" style="margin-top:1rem">
      <div class="panel"><h2>By length</h2>
        ${d.classes.map((c) => `<div class="orow" style="grid-template-columns:5.5rem 1fr 7.5rem">
          <span class="ol nw">${c.lo}${c.hi ? `–${c.hi}` : '+'} Mb</span><span class="ob"><i style="width:${(c.mb / maxC) * 100}%;background:${rohColor(c.lo + 0.1)}"></i></span>
          <span class="ov num nw">${fmt(c.count)} · ${c.mb.toFixed(0)} Mb</span></div>`).join('')}
        <p class="muted" style="margin-bottom:0">Short runs come from shared ancestors many centuries back. Populations that were small or isolated for a long time
          (for example Finnish, Ashkenazi Jewish, Indigenous American or many island populations) carry more of them; African populations, the oldest and most
          diverse, carry the fewest. Totals of a few tens of Mb in short runs are typical for people of European ancestry on chips like yours.</p></div>
      <div class="panel"><h2>Long runs, compared</h2>
        <p class="muted" style="margin-top:0">Expected total in long runs for a child of related parents. Real values scatter widely around these averages, and a single
          long run can come from a more distant shared ancestor. This is not a test of anyone's relationship.</p>
        ${rohScale(d)}</div>
    </div>
    <p class="faint" style="font-size:.8rem;margin-top:1rem">Method: PLINK-style sliding-window scan (windows of ${d.settings.window} SNPs, ≤${d.settings.max_het} heterozygous and ≤${d.settings.max_missing} missing calls;
      runs ≥${d.settings.min_kb / 1000} Mb, ≥${d.settings.min_snps} SNPs, ≤1 SNP per ${d.settings.max_kb_per_snp} kb, split at gaps over ${d.settings.max_gap_kb / 1000} Mb).
      Interpretation after Ceballos et al. 2018 (Nat Rev Genet) and McQuillan et al. 2008 (AJHG). Chips undercount short runs.</p>`;
}

// ---- file quality --------------------------------------------------------------------
const QLEVEL = { ok: ['Clean', 'ok'], watch: ['Worth knowing', 'watch'], problem: ['Needs care', 'problem'] };
const qpill = (lvl) => `<span class="qlevel q-${esc(lvl)}"><i></i>${esc((QLEVEL[lvl] || ['?'])[0])}</span>`;

function qCoverage(c) {
  return `<div class="tiles" style="margin-bottom:.8rem">
      <div class="tile"><div class="k">Markers called</div><div class="v">${pct(c.call_rate, 1)}</div>
        <div class="faint" style="font-size:.8rem">${fmt(c.called + c.indels)} of ${fmt(c.markers)}</div></div>
      <div class="tile"><div class="k">Came back blank</div><div class="v">${fmt(c.blank)}</div>
        <div class="faint" style="font-size:.8rem">no genotype reported</div></div>
      <div class="tile"><div class="k">Without a position</div><div class="v">${fmt(c.unmapped)}</div>
        <div class="faint" style="font-size:.8rem">not placed on a chromosome</div></div>
      <div class="tile"><div class="k">Chip-internal IDs</div><div class="v">${fmt(c.internal_ids)}</div>
        <div class="faint" style="font-size:.8rem">no public rsID, so nothing to look up</div></div>
    </div>
    <p class="muted" style="margin-bottom:0">${esc(c.note)}
      ${c.duplicate_rows ? `The file lists ${fmt(c.duplicate_rows)} marker${c.duplicate_rows === 1 ? '' : 's'} more than once; the last row for each was kept.` : ''}</p>`;
}

function qChromosomes(c) {
  const maxHet = Math.max(0.001, ...c.rows.map((r) => r.het_rate));
  return `<p class="muted" style="margin-top:0">The middle chromosome calls ${pct(c.median_call_rate, 1)} of its markers, with
      ${pct(c.median_het, 1)} of them showing two different letters. Each chromosome below is judged against those figures.</p>
    <div class="tablewrap"><table><thead><tr><th>Chr</th><th class="n nw">Markers</th><th class="n nw">Called</th>
      <th class="nw">Two letters differ</th><th>Notes</th></tr></thead><tbody>
      ${c.rows.map((r) => `<tr><td class="mono nw">${esc(r.chrom === '0' ? '—' : r.chrom)}</td><td class="n">${fmt(r.markers)}</td>
        <td class="n">${pct(r.call_rate, 1)}</td>
        <td><span class="minibar"><i style="width:${(r.het_rate / maxHet) * 100}%"></i></span>
          <span class="num faint" style="font-size:.8rem">${pct(r.het_rate, 1)}</span></td>
        <td class="faint">${esc(r.flag || '')}</td></tr>`).join('')}
    </tbody></table></div>
    ${c.flags.length ? `<div class="notice" style="margin-top:.8rem">${c.flags.map((f) => `<div><b>Chromosome ${esc(f.chrom)} — ${esc(f.what)}.</b> ${esc(f.why)}</div>`).join('')}</div>`
    : '<p class="muted" style="margin-bottom:0">No chromosome stands apart from the rest.</p>'}`;
}

function qGaps(c) {
  if (!c.total) return `<p class="muted" style="margin:0">No stretch of ${c.threshold} or more markers in a row came back blank.</p>`;
  return `<p class="muted" style="margin-top:0">${fmt(c.total)} stretch${c.total === 1 ? '' : 'es'} of at least ${c.threshold} consecutive blank markers.
      Nearly always a patch of probes that failed on this chip; a segment missing from both copies of your DNA would look the same from genotypes alone.</p>
    <div class="tablewrap"><table><thead><tr><th>Chr</th><th class="nw">From</th><th class="nw">To</th>
      <th class="n nw">Markers</th><th class="n nw">Span</th></tr></thead><tbody>
      ${c.gaps.map((r) => `<tr><td class="mono nw">${esc(r.chrom)}</td><td class="num nw">${fmtBp(r.start)}</td><td class="num nw">${fmtBp(r.end)}</td>
        <td class="n">${fmt(r.markers)}</td><td class="n nw">${r.mb} Mb</td></tr>`).join('')}
    </tbody></table></div>
    ${c.total > c.gaps.length ? `<p class="faint" style="font-size:.8rem;margin-bottom:0">Longest ${c.gaps.length} of ${fmt(c.total)}.</p>` : ''}`;
}

function qSex(c) {
  return `<div class="tiles" style="margin-bottom:.8rem">
      <div class="tile"><div class="k">Reading</div><div class="v">${esc(c.verdict)}</div>
        <div class="faint" style="font-size:.8rem">from the X and Y markers alone</div></div>
      <div class="tile"><div class="k">X markers with two letters</div><div class="v">${pct(c.x_heterozygosity, 1)}</div>
        <div class="faint" style="font-size:.8rem">of ${fmt(c.x_called)} called</div></div>
      <div class="tile"><div class="k">Y markers called</div><div class="v">${pct(c.y_call_rate, 0)}</div>
        <div class="faint" style="font-size:.8rem">${fmt(c.y_called)} of ${fmt(c.y_markers)}</div></div>
    </div>
    <p class="muted" style="margin-bottom:0">${esc(c.note)}</p>`;
}

function qReference(c) {
  if (c.status !== 'ok') {
    return `<p class="muted" style="margin:0">${c.status === 'no_panel'
      ? 'This check needs the reference panel that ships with the origins feature.'
      : `Only ${fmt(c.shared || 0)} markers in the file are also in the reference panel, too few to check against.`}</p>`;
  }
  return `<div class="tiles" style="margin-bottom:.8rem">
      <div class="tile"><div class="k">Positions agree</div><div class="v">${pct(c.position_agreement, 2)}</div>
        <div class="faint" style="font-size:.8rem">of ${fmt(c.shared)} shared markers</div></div>
      <div class="tile"><div class="k">Alleles agree</div><div class="v">${pct(c.allele_agreement, 2)}</div>
        <div class="faint" style="font-size:.8rem">letters are among the two known there</div></div>
      <div class="tile"><div class="k">Match only when flipped</div><div class="v">${pct(c.flipped, 2)}</div>
        <div class="faint" style="font-size:.8rem">a sign of the opposite strand</div></div>
    </div>
    <p class="muted" style="margin-bottom:0">${esc(c.note)}</p>`;
}

function qHeterozygosity(c) {
  if (c.status !== 'ok') return `<p class="muted" style="margin:0">Your heterozygosity is ${pct(c.observed, 1)}. Comparing it with reference populations needs the origins panel.</p>`;
  const rows = [['Your file', c.panel_observed, true], ...c.expected.map((e) => [e[0], e[1], false])];
  const max = Math.max(...rows.map((r) => r[1]));
  return `<p class="muted" style="margin-top:0">Measured on the ${fmt(c.markers)} reference markers your file called, so your value and the reference values are directly comparable.
      Across the whole chip your figure is ${pct(c.observed, 1)}; it differs because these markers were picked to tell world regions apart rather than to represent the genome.
      That choice also sets the order below, which is <b>not</b> a ranking of how diverse these populations are. What matters is where your own bar falls: a single person's value sits
      among them, while two people's DNA mixed in one sample lands above every one.</p>
    ${rows.map(([name, v, mine]) => `<div class="orow" style="grid-template-columns:14rem 1fr 4rem">
      <span class="ol nw"${mine ? ' style="font-weight:600"' : ''}>${esc(name)}</span>
      <span class="ob"><i style="width:${(v / max) * 100}%;background:${mine ? 'var(--series-2)' : 'var(--seq-3)'}"></i></span>
      <span class="ov num nw">${pct(v, 1)}</span></div>`).join('')}
    <p class="muted" style="margin-bottom:0">${esc(c.note)}</p>`;
}

const QBODY = { coverage: qCoverage, chromosomes: qChromosomes, gaps: qGaps, sex: qSex, reference: qReference, heterozygosity: qHeterozygosity };

async function viewQuality() {
  const d = await api('/api/quality');
  content().innerHTML = `
    <div class="pagehead"><div><h1>File quality</h1>
      <div class="muted">Before reading what your DNA says, six checks on whether the file itself is sound.</div></div>
      <div>${qpill(d.level)}</div></div>
    <div class="panel" style="margin-bottom:1rem"><p style="margin:0">${esc(d.summary)}
      <span class="faint">Read as ${esc(d.format)}, genome build ${esc(d.build)}.</span></p></div>
    ${d.checks.map((c) => `<div class="panel" style="margin-bottom:1rem">
      <h2 style="display:flex;align-items:center;gap:.6rem;justify-content:space-between">${esc(c.title)}${qpill(c.level)}</h2>
      ${(QBODY[c.key] || (() => ''))(c)}</div>`).join('')}
    <p class="faint" style="font-size:.8rem">None of this is a diagnosis. A genotyping file records which letters were read at each marker, not how many copies of a
      chromosome you have — that needs the probe intensities, which consumer files do not include. Extra or missing chromosomes, mosaicism and a mixed sample can only
      be hinted at here, never established. Reference positions and allele frequencies: Allen Ancient DNA Resource v66 (CC0).</p>`;
}

// ---- carrier status & risk ------------------------------------------------------------
const MODE_LABEL = { recessive: 'Autosomal recessive', dominant: 'Autosomal dominant', x_recessive: 'X-linked recessive',
  x_linked: 'X-linked', x_dominant: 'X-linked dominant', mitochondrial: 'Mitochondrial', y_linked: 'Y-linked', unknown: 'Inheritance not recorded' };
const STATUS = {
  carrier: { t: 'Carrier', d: 'One copy of a recessive variant' },
  two_copies: { t: 'Two copies', d: 'Recessive variant on both copies' },
  two_variants: { t: 'Two variants, same gene', d: 'Phase unknown' },
  hemizygous: { t: 'Single X', d: 'X-linked variant, no second copy' },
  dominant: { t: 'Dominant', d: 'One copy may be enough' },
  mitochondrial: { t: 'Mitochondrial', d: 'Maternally inherited' },
  unknown: { t: 'Other', d: 'Inheritance not recorded' },
};
const punnett = () => `<div class="punnett" aria-label="Two carrier parents: 1 in 4 children unaffected, 2 in 4 carriers, 1 in 4 affected">
  <div></div><div class="ph">Parent 1: <b>A</b></div><div class="ph">Parent 1: <b>a</b></div>
  <div class="ph">Parent 2: <b>A</b></div><div class="pc ok">AA<br><span>not a carrier</span></div><div class="pc car">Aa<br><span>carrier</span></div>
  <div class="ph">Parent 2: <b>a</b></div><div class="pc car">aA<br><span>carrier</span></div><div class="pc aff">aa<br><span>affected</span></div></div>`;
const oddsBars = (r) => {
  const max = Math.max(...r.by_copies);
  return `<div class="odds">${r.by_copies.map((v, i) => `<div class="orow${i === r.copies ? ' you' : ''}">
    <span class="ol">${i} cop${i === 1 ? 'y' : 'ies'}${i === r.copies ? ' <b>(you)</b>' : ''}</span>
    <span class="ob"><i style="width:${(v / max) * 100}%"></i></span><span class="ov num">×${v.toFixed(2)}</span></div>`).join('')}</div>`;
};

async function viewCarrier() {
  const d = await api('/api/carrier');
  const hideFP = carrierState.hideFP;
  const shown = d.findings.filter((f) => !hideFP || !f.qc || f.qc.level !== 'probable_false_positive');
  const nFP = d.findings.length - d.findings.filter((f) => !f.qc || f.qc.level !== 'probable_false_positive').length;
  const groups = ['two_copies', 'two_variants', 'hemizygous', 'dominant', 'carrier', 'mitochondrial', 'unknown']
    .map((k) => [k, shown.filter((f) => f.status === k)]).filter(([, l]) => l.length);
  content().innerHTML = `
    <div class="pagehead"><div><h1>Carrier status & risk</h1>
      <div class="muted">What pathogenic variants mean depends on how the condition is inherited, and risk variants are easiest to read as "compared with whom".</div></div></div>
    <div class="grid2">
      <div class="panel"><h2>How recessive inheritance works</h2>
        <p class="muted" style="margin-top:0">Most pathogenic variants found in healthy people are <b>recessive</b>: one copy makes you a carrier, usually without symptoms.
        If two carriers of variants in the <i>same gene</i> have children, each child has a 1 in 4 chance of inheriting two copies.</p>${punnett()}</div>
      <div class="panel"><h2>Before reading further</h2>
        <ul class="tight">
          <li><b>Chips miscall rare variants often.</b> Each finding has a call check. Probable chip errors are hidden by default${nFP ? ` (${nFP} hidden)` : ''}.</li>
          <li><b>Penetrance varies.</b> Many people with a "dominant" pathogenic variant never develop the condition.</li>
          <li><b>Absence means little.</b> Chips test a tiny fraction of known pathogenic variants. Clinical carrier screening sequences whole genes.</li>
          <li>Inheritance comes from the Human Phenotype Ontology; classifications from ClinVar.</li>
        </ul>
        <label class="faint"><input type="checkbox" id="cfp" ${hideFP ? 'checked' : ''}> Hide probable chip errors</label></div>
    </div>
    <h2 style="margin-top:1.4rem">Carrier & pathogenic findings</h2>
    ${!d.clinvar_installed ? installHint('ClinVar', 'genebrowser db fetch clinvar', 'clinvar')
      : !d.inheritance_installed ? installHint('Inheritance data', 'genebrowser db fetch inheritance', 'inheritance')
      : !shown.length ? '<div class="empty">No pathogenic findings to show. That is the most common result, and it does not rule out variants your chip doesn\'t test.</div>'
      : groups.map(([k, list]) => `<h3>${esc(STATUS[k].t)} <span class="faint" style="font-weight:400">· ${esc(STATUS[k].d)}</span></h3>
        <div class="cards">${list.map((f) => `<div class="card" data-href="#/snp/${esc(f.rsids[0])}">
          <div class="top"><div class="t">${esc(f.gene)}</div><span class="modetag">${esc(MODE_LABEL[f.mode] || f.mode)}</span></div>
          <div class="l">${esc(f.headline)}</div><div class="s">${esc(f.meaning)}</div>
          <div class="g"><span class="gt mono">${esc(f.rsids.join(', '))}</span> · ${esc(f.significance)} · ${'★'.repeat(f.stars)}${'☆'.repeat(4 - f.stars)}</div>
          ${f.qc ? `<div style="margin-top:.4rem">${qcBadge(f.qc, true)}</div>` : ''}</div>`).join('')}</div>`).join('')}

    <h2 style="margin-top:1.6rem">Risk factors, as relative odds</h2>
    <p class="muted">For curated risk variants with odds ratios in the GWAS Catalog: your odds compared with someone who has no copies, using the median of the
      published odds ratios. <b>Relative, not absolute.</b> For example, ×1.5 on a condition that affects 2 in 100 people is about 3 in 100.</p>
    ${d.risk_traits.length ? `<div class="cards">${d.risk_traits.map((t) => `<div class="card" data-href="#/traits/${t.id}">
      <div class="top"><div class="t">${esc(t.risk.outcome)}</div>${tierBadge(t.evidence, false, true)}</div>
      <div class="s">${esc(t.title)} · your genotype <span class="mono">${esc(Object.values(t.genotypes)[0])}</span></div>
      ${oddsBars(t.risk)}
      <div class="g">Odds ratio ${t.risk.odds_ratio_per_copy} per copy · median of ${t.risk.studies} stud${t.risk.studies === 1 ? 'y' : 'ies'} · assumes each copy multiplies the odds</div></div>`).join('')}</div>`
      : '<div class="empty">Needs the GWAS Catalog (<code class="cmd">genebrowser db fetch gwas</code>).</div>'}`;
  $('#cfp').onchange = (e) => { carrierState.hideFP = e.target.checked; viewCarrier(); };
}
const carrierState = { hideFP: true };

// ---- drug genes ------------------------------------------------------------------------
async function viewPgx() {
  const d = await api('/api/pgx');
  const card = (g) => {
    const dip = g.diplotypes && g.diplotypes.length ? g.diplotypes : [];
    const head = g.status === 'no_data' ? 'Not tested by your chip'
      : g.status === 'unexplained' ? 'Pattern doesn\'t match a known allele pair'
      : g.phenotype || (g.phenotypes.length ? `One of: ${g.phenotypes.join(' / ')}` : 'No CPIC phenotype for this pair');
    return `<div class="card">
      <div class="top"><div class="t">${esc(g.gene)}</div>${dip.length === 1 ? `<span class="modetag mono nw">${esc(dip[0])}</span>` : ''}</div>
      <div class="l">${esc(head)}</div>
      ${dip.length > 1 ? `<div class="s">Possible allele pairs: <span class="mono">${esc(dip.slice(0, 6).join(', '))}${dip.length > 6 ? '…' : ''}</span></div>` : ''}
      <div class="s">Affects: ${esc(g.drugs)}</div>
      ${g.context ? `<div class="s faint">${esc(g.context)}</div>` : ''}
      <div class="g">${g.tested.length} defining position${g.tested.length === 1 ? '' : 's'} tested · ${g.untested.length} not on your chip${g.assumes_untested_absent ? ' · assumes the untested variants are absent' : ''}</div></div>`;
  };
  content().innerHTML = `
    <div class="pagehead"><div><h1>Drug genes</h1>
      <div class="muted">Star-allele calls for genes with CPIC prescribing guidelines, from the positions your chip tested.</div></div></div>
    <div class="notice" style="margin-bottom:1rem"><b>Never change a medicine because of this page.</b> Arrays miss many defining variants, can't see gene
      deletions or duplications (important for CYP2D6, which is left out for that reason), and assume untested variants are absent. A clinical
      pharmacogenomic test is the only basis for a prescribing decision. Talk to your doctor or pharmacist.</div>
    ${!d.installed ? installHint('CPIC allele definitions', 'genebrowser db fetch pharmacogenes', 'pharmacogenes')
      : `<div class="cards">${d.genes.map(card).join('')}</div>
      <p class="faint" style="margin-top:1rem">Method: every pair of CPIC-defined alleles consistent with your genotypes is a candidate. Pairs needing the fewest
      variants at untested positions are kept, and CPIC's diplotype table gives the phenotype. Data: CPIC database (cpicpgx.org), downloaded to your computer.</p>`}`;
}


// ---- add traits ------------------------------------------------------------------------
const addState = { tab: 'pgs', pgsQ: '', gwasQ: '', prefill: null };

async function refreshAfterChange(goTo) {
  resetData(); await ensure('summary'); renderShell(); location.hash = goTo; if (location.hash === goTo) route();
}

async function viewAddTraits(tabArg) {
  if (tabArg) addState.tab = tabArg;
  await ensure('summary');
  const tabs = [['pgs', 'Polygenic scores'], ['gwas', 'From GWAS associations'], ['create', 'Create your own'], ['import', 'Import a trait pack'], ['mine', 'Your added traits']];
  content().innerHTML = `
    <div class="pagehead"><div><h1>Add traits</h1>
      <div class="muted">Find more sources and add them to your browser. Everything you add is stored on this computer in
      <span class="mono">~/.genebrowser</span> and shows up on the Traits or Polygenic scores pages.</div></div></div>
    <div class="seg" style="margin-bottom:1rem">${tabs.map(([k, n]) => `<button data-tab="${k}" class="${addState.tab === k ? 'on' : ''}">${n}</button>`).join('')}</div>
    <div id="addbody"></div>`;
  $$('.seg [data-tab]').forEach((b) => b.addEventListener('click', () => { addState.tab = b.dataset.tab; viewAddTraits(); }));
  ({ pgs: tabPgs, gwas: tabGwas, create: tabCreate, import: tabImport, mine: tabMine })[addState.tab]();
}

function tabPgs() {
  $('#addbody').innerHTML = `<div class="panel">
    <p class="muted" style="margin-top:0">The <a href="https://www.pgscatalog.org/" target="_blank" rel="noreferrer">PGS Catalog</a> publishes thousands of
      polygenic scores: weighted sums of many variants built for a specific trait. Search by trait, check who the score was built from
      (scores work best for people of similar ancestry), and install. <b>Only your search term is sent to the PGS Catalog.</b></p>
    <form id="pgsf" class="filters"><input type="search" id="pgsq" placeholder="e.g. type 2 diabetes, height, breast cancer, LDL" value="${esc(addState.pgsQ)}" style="min-width:360px">
      <button class="btn primary">Search</button><span class="faint" id="pgsmsg"></span></form>
    <div id="pgsres"></div></div>`;
  const run = async () => {
    const q = $('#pgsq').value.trim(); addState.pgsQ = q; if (q.length < 3) return;
    $('#pgsres').innerHTML = '<div class="spinner"></div>';
    try {
      const rows = await api(`/api/pgs/search?q=${encodeURIComponent(q)}`);
      $('#pgsmsg').textContent = `${rows.length} scores`;
      $('#pgsres').innerHTML = rows.length ? `<div style="overflow:auto"><table class="data"><thead><tr><th>Score</th><th>Trait</th><th class="n">Variants</th>
        <th>Built from (ancestry)</th><th>Publication</th><th></th></tr></thead><tbody>${rows.map((r) => `<tr>
        <td><a href="https://www.pgscatalog.org/score/${esc(r.id)}/" target="_blank" rel="noreferrer" class="mono">${esc(r.id)}</a><div class="faint" style="font-size:.78rem">${esc(r.name || '')}</div></td>
        <td>${esc(r.trait || '')}</td><td class="n">${fmt(r.variants)}</td>
        <td>${Object.entries(r.ancestry || {}).sort((a, b) => b[1] - a[1]).slice(0, 3).map(([k, v]) => `<span class="anc">${esc(k)} ${Math.round(v)}%</span>`).join(' ') || '<span class="faint">not reported</span>'}</td>
        <td>${esc(r.author || '')} ${esc(r.year || '')}<div class="faint" style="font-size:.78rem">${esc(r.journal || '')}</div></td>
        <td>${r.installed ? '<span class="faint">Installed</span>' : `<button class="btn small" data-install="${esc(r.id)}" data-variants="${r.variants || 0}">Install</button>`}</td></tr>`).join('')}</tbody></table></div>
        <p class="faint" style="font-size:.8rem">Scores with hundreds of thousands of variants download tens of MB and cover your chip only partly; smaller scores built from
          genome-wide significant hits often work better on consumer data.</p>` : '<div class="empty">No scores found for that trait.</div>';
      $$('[data-install]').forEach((b) => b.addEventListener('click', async () => {
        const n = +b.dataset.variants;
        if (n > 300000 && !(await confirmModal('Large score', `<p>${fmt(n)} variants: the download may be large and take a few minutes. Continue?</p>`, 'Install'))) return;
        b.disabled = true; b.textContent = 'Installing…';
        try { await api('/api/pgs/install', { method: 'POST', body: JSON.stringify({ id: b.dataset.install }) }); b.outerHTML = '<a href="#/pgs">Installed. View →</a>'; resetData(); await ensure('summary'); renderShell(); setActiveNav('addtraits'); }
        catch (e) { b.disabled = false; b.textContent = 'Retry'; $('#pgsmsg').textContent = e.message; }
      }));
    } catch (e) { $('#pgsres').innerHTML = `<div class="empty">${esc(e.message)}</div>`; }
  };
  $('#pgsf').onsubmit = (e) => { e.preventDefault(); run(); };
  if (addState.pgsQ) run();
}

function tabGwas() {
  $('#addbody').innerHTML = `<div class="panel">
    <p class="muted" style="margin-top:0">Search the GWAS Catalog you've installed for a trait. You'll see its strongest associations at markers on your chip,
      and can turn any of them into a trait card. Single GWAS hits usually have small effects, so they're added as evidence <b>C</b> by default.</p>
    <form id="gsf" class="filters"><input type="search" id="gsq" placeholder="e.g. migraine, hair colour, sleep duration" value="${esc(addState.gwasQ)}" style="min-width:360px">
      <button class="btn primary">Search</button></form><div id="gsres"></div></div>`;
  const run = async () => {
    const q = $('#gsq').value.trim(); addState.gwasQ = q; if (q.length < 3) return;
    $('#gsres').innerHTML = '<div class="spinner"></div>';
    const rows = await api(`/api/gwas/suggest?q=${encodeURIComponent(q)}`);
    $('#gsres').innerHTML = rows.length ? `<div style="overflow:auto"><table class="data"><thead><tr><th>SNP</th><th>Trait</th><th>Gene</th><th>Reported allele</th>
      <th>You</th><th class="n">Effect</th><th class="n">p</th><th></th></tr></thead><tbody>${rows.map((r, i) => `<tr>
      <td><a class="mono" href="#/snp/${esc(r.rsid)}">${esc(r.rsid)}</a></td><td>${esc(r.reported_trait)}</td><td>${esc(r.gene || '')}</td>
      <td class="mono">${esc(r.allele)}${r.note ? ` <span class="faint" title="${esc(r.note)}">*</span>` : ''}</td><td>${copiesBadge(r.genotype, r.allele, r.copies)}</td>
      <td class="n">${r.effect ?? ''} <span class="faint">${esc(r.ci || '')}</span></td><td class="n">${sci(r.p)}</td>
      <td><button class="btn small" data-make="${i}">Make trait card</button></td></tr>`).join('')}</tbody></table></div>`
      : '<div class="empty">No associations at your markers for that search (or the GWAS Catalog isn\'t installed).</div>';
    $$('[data-make]').forEach((b) => b.addEventListener('click', () => {
      const r = rows[+b.dataset.make];
      const dir = /decrease/i.test(r.ci || '') ? 'lower' : 'higher';
      addState.prefill = {
        title: `${r.reported_trait}${r.gene ? ` (${r.gene.split(/[ ,]/)[0]})` : ''}`.slice(0, 115), rsid: r.rsid, allele: r.allele,
        genes: (r.gene || '').split(/\s+-\s+|,\s*/)[0] || '', evidence: 'C', category: 'other',
        description: `GWAS Catalog association: each copy of the ${r.allele} allele at ${r.rsid} was associated with ${dir} ${r.reported_trait} (effect ${r.effect ?? 'n/a'} ${r.ci || ''}, p = ${sci(r.p)}).`,
        url: r.pubmed ? `https://pubmed.ncbi.nlm.nih.gov/${r.pubmed}/` : '',
        labels: { 0: `No copies of the ${dir}-${r.reported_trait} allele`.slice(0, 150), 1: 'One copy', 2: 'Two copies' } };
      addState.tab = 'create'; viewAddTraits();
    }));
  };
  $('#gsf').onsubmit = (e) => { e.preventDefault(); run(); };
  if (addState.gwasQ) run();
}

function tabCreate() {
  const p = addState.prefill || {}; addState.prefill = null;
  const cats = Object.entries(state.categories);
  $('#addbody').innerHTML = `<form class="panel formgrid" id="cf">
    <label class="wide">Title<input name="title" required maxlength="120" value="${esc(p.title || '')}" placeholder="e.g. Asparagus smell detection"></label>
    <label>SNP (rsID)<input name="rsid" required value="${esc(p.rsid || '')}" placeholder="rs4481887"></label>
    <label>Counted allele (forward strand)<select name="allele">${['A', 'C', 'G', 'T'].map((a) => `<option ${p.allele === a ? 'selected' : ''}>${a}</option>`).join('')}</select></label>
    <div class="wide" id="cgeno"></div>
    <label>Category<select name="category">${cats.map(([k, n]) => `<option value="${k}" ${(p.category || 'other') === k ? 'selected' : ''}>${esc(n)}</option>`).join('')}</select></label>
    <label>Evidence tier<select name="evidence">${['A', 'B', 'C', 'D'].map((t) => `<option value="${t}" ${(p.evidence || 'C') === t ? 'selected' : ''}>${t} · ${esc(state.tiers[t].name)}</option>`).join('')}</select></label>
    <label>Genes<input name="genes" value="${esc(p.genes || '')}" placeholder="comma-separated, e.g. LRP1"></label>
    <label>Source link<input name="url" type="url" value="${esc(p.url || '')}" placeholder="https://pubmed.ncbi.nlm.nih.gov/..."></label>
    <label class="wide">What it is<textarea name="description" rows="3">${esc(p.description || '')}</textarea></label>
    <label class="wide">Caveats<textarea name="caveats" rows="2"></textarea></label>
    ${[0, 1, 2].map((n) => `<label>Label for ${n} cop${n === 1 ? 'y' : 'ies'}<input name="l${n}" value="${esc((p.labels || {})[n] || '')}" placeholder="${['No copies', 'One copy', 'Two copies'][n]}"></label>`).join('')}
    <div class="wide faint" style="font-size:.85rem">Mark as worth a closer look:
      ${[0, 1, 2].map((n) => `<label class="inl"><input type="checkbox" name="n${n}"> ${n} cop${n === 1 ? 'y' : 'ies'}</label>`).join('')}</div>
    <div class="wide" style="display:flex;gap:.6rem;align-items:center"><button class="btn primary">Save trait</button><span id="cmsg" class="faint"></span></div>
  </form>
  <p class="faint" style="font-size:.82rem">Tip: write the allele on the forward (+) strand of GRCh37, as in 23andMe and AncestryDNA files. The genotype preview above shows
    what your file has at that SNP, so you can check the allele exists. User-added traits are labelled "Added by you" everywhere.</p>`;
  const f = $('#cf');
  const preview = debounce(async () => {
    const rs = f.rsid.value.trim().toLowerCase();
    if (!/^rs\d+$/.test(rs)) { $('#cgeno').innerHTML = ''; return; }
    const d = await api(`/api/snp/${rs}`);
    $('#cgeno').innerHTML = d.call ? `<span class="faint">Your genotype at ${esc(rs)}:</span> <span class="mono">${esc(d.call.genotype)}</span>
      ${d.call.genotype.includes(f.allele.value) ? copiesBadge(d.call.genotype, f.allele.value, d.call.genotype.split('').filter((x) => x === f.allele.value).length)
        : `<span class="faint">(your file doesn't contain ${esc(f.allele.value)} here; check the allele and strand)</span>`}`
      : `<span class="faint">${esc(rs)} isn't on your chip, so this trait will show "not determined" for you.</span>`;
  }, 250);
  f.rsid.addEventListener('input', preview); f.allele.addEventListener('change', preview); preview();
  f.onsubmit = async (e) => {
    e.preventDefault();
    const body = { title: f.title.value, rsid: f.rsid.value, allele: f.allele.value, category: f.category.value, evidence: f.evidence.value,
      genes: f.genes.value, url: f.url.value, description: f.description.value, caveats: f.caveats.value,
      labels: { 0: f.l0.value, 1: f.l1.value, 2: f.l2.value }, notable: [0, 1, 2].filter((n) => f[`n${n}`].checked) };
    $('#cmsg').textContent = 'Saving…';
    try { const r = await api('/api/custom/save', { method: 'POST', body: JSON.stringify(body) }); await refreshAfterChange(`#/traits/${r.id}`); }
    catch (err) { $('#cmsg').textContent = err.message; }
  };
}

function tabImport() {
  $('#addbody').innerHTML = `<div class="panel">
    <p class="muted" style="margin-top:0">Trait packs are YAML files in the same format as Gene Browser's built-in traits (see CONTRIBUTING.md), so people can share
      collections. Packs are validated before saving and can't run code.</p>
    <p><label class="btn">Choose a .yaml file…<input type="file" id="pf" accept=".yaml,.yml,text/yaml" hidden></label></p>
    <p class="faint">or paste it:</p><textarea id="pt" rows="10" style="width:100%" placeholder="- id: my_trait&#10;  title: ..."></textarea>
    <p><button class="btn primary" id="pi">Import</button> <span class="faint" id="pmsg"></span></p></div>`;
  let name = 'pasted.yaml';
  $('#pf').onchange = async (e) => { const file = e.target.files[0]; if (!file) return; name = file.name; $('#pt').value = await file.text(); };
  $('#pi').onclick = async () => {
    $('#pmsg').textContent = 'Importing…';
    try { const r = await api('/api/custom/import', { method: 'POST', body: JSON.stringify({ name, text: $('#pt').value }) });
      $('#pmsg').textContent = `Imported ${r.imported} traits.`; await refreshAfterChange('#/traits'); }
    catch (err) { $('#pmsg').textContent = err.message; }
  };
}

async function tabMine() {
  const rows = await api('/api/custom');
  $('#addbody').innerHTML = rows.length ? `<div class="panel" style="padding:0"><table class="data"><thead><tr><th>Trait</th><th>SNP</th><th>Source</th><th></th></tr></thead><tbody>
    ${rows.map((t) => `<tr><td><a href="#/traits/${esc(t.id)}">${esc(t.title)}</a></td><td class="mono">${esc(t.rsids.join(', '))}</td>
      <td>${t.source === 'custom' ? 'Added by you' : esc(t.source)}</td><td><button class="btn small" data-del="${esc(t.id)}">Remove</button></td></tr>`).join('')}</tbody></table></div>`
    : '<div class="empty">You haven\'t added any traits yet.</div>';
  $$('[data-del]').forEach((b) => b.addEventListener('click', async () => {
    if (!(await confirmModal('Remove this trait?', '<p>It will be removed from your trait list. You can add it again later.</p>', 'Remove'))) return;
    await api('/api/custom/delete', { method: 'POST', body: JSON.stringify({ id: b.dataset.del }) });
    resetData(); await ensure('summary'); renderShell(); setActiveNav('addtraits'); tabMine();
  }));
}

// ---- trait explorer (GWAS-derived, exploratory) -------------------------------------
const BAND_TEXT = { higher: 'Higher than average', 'somewhat higher': 'Somewhat higher', typical: 'About average',
  'somewhat lower': 'Somewhat lower', lower: 'Lower than average' };
// Neutral position strip: -3..+3 SD, dot = you. No good/bad colouring: "higher" is not better or worse.
const strip = (z, wide = false) => {
  const x = clamp((z + 3) / 6, 0, 1) * 100;
  return `<span class="zstrip${wide ? ' wide' : ''}" data-tip="${esc(`${z >= 0 ? '+' : ''}${z.toFixed(2)} SD from the average person (calibrated)`)}">
    <i class="mid"></i><i class="q" style="left:16.7%"></i><i class="q" style="left:83.3%"></i><b style="left:${x}%"></b></span>`;
};
const defBlock = (d) => (d.definition ? `<div class="panel defpanel"><b>What this trait is.</b> ${esc(d.definition)}
  ${d.synonyms ? `<div class="faint" style="font-size:.82rem">Also called: ${esc(d.synonyms)}</div>` : ''}
  ${d.efo_id ? `<div class="faint" style="font-size:.8rem">Definition from the Experimental Factor Ontology (<a href="https://www.ebi.ac.uk/ols4/search?q=${encodeURIComponent(d.efo_id)}" target="_blank" rel="noreferrer">${esc(d.efo_id)}</a>).</div>` : ''}</div>` : '');
const POP_SHORT = { EUR: 'EUR', EAS: 'EAS', AFR: 'AFR', SAS: 'SAS', AMR: 'AMR', MENA: 'MENA', MIX: 'mixed', OTHER: 'other', UNK: '?' };
const studiedChip = (st) => {
  const tot = Object.values(st || {}).reduce((a, b) => a + b, 0);
  if (!tot) return '';
  const top = Object.entries(st).sort((a, b) => b[1] - a[1]).slice(0, 2);
  return `<span class="anc" data-tip="${esc(`<b>Where the associations were found</b>${Object.entries(st).sort((a, b) => b[1] - a[1]).map(([k, v]) => `${POP_SHORT[k] || k}: ${v}`).join(' · ')}`)}">${top.map(([k, v]) => `${POP_SHORT[k] || k} ${Math.round((v / tot) * 100)}%`).join(' · ')}</span>`;
};
const exploreState = { cat: 'all', q: '', sort: 'evidence', band: 'all', pop: '' };

async function viewExplore(params) {
  const d = await api(`/api/explore?pop=${encodeURIComponent(exploreState.pop)}`);
  if (d === null) {
    content().innerHTML = `<div class="pagehead"><div><h1>Trait explorer</h1></div></div>${installHint('The GWAS Catalog', 'genebrowser db fetch gwas', 'gwas')}`;
    return;
  }
  const f = exploreState;
  if (params.get('q')) f.q = params.get('q');
  content().innerHTML = `
    <div class="pagehead"><div><h1>Trait explorer</h1>
      <div class="muted">${fmt(d.items.length)} traits from the GWAS Catalog, each scored from the independent genetic signals found at markers on your chip.</div></div></div>
    ${f.pop ? `<div class="notice" style="margin-bottom:1rem"><b>Using only ${esc((d.pop_names || {})[f.pop] || f.pop)} studies.</b>
      Associations from studies where at least half the participants were in this group. Fewer traits qualify, but results transfer better if your origins
      resemble that group. Studies of other groups are left out, not contradicted.</div>` : ''}
    <div class="notice" style="margin-bottom:1rem"><b>Exploratory: read the position, not a prediction.</b>
      For each trait, your number of trait-raising alleles is compared with an average person's, using allele frequencies from the original studies.
      Each locus counts equally (effect sizes aren't comparable across studies), one signal per region, autosomes only, and results are calibrated
      across all traits (inflation factor ${d.inflation}). Most traits depend far more on environment and on variants your chip doesn't test.
      Where a proper polygenic score exists, it is better than this.</div>
    <div class="filters">
      <span class="chip ${f.cat === 'all' ? 'on' : ''}" data-cat="all">All <span class="faint">${fmt(d.items.length)}</span></span>
      ${d.categories.map(([c, n]) => `<span class="chip ${f.cat === c ? 'on' : ''}" data-cat="${esc(c)}">${esc(c)} <span class="faint">${fmt(n)}</span></span>`).join('')}
    </div>
    <div class="filters">
      <input type="search" id="xq" placeholder="Search traits: height, sleep, migraine, cholesterol…" value="${esc(f.q)}" style="min-width:340px">
      <label>Sort <select id="xsort">
        <option value="evidence">Most genetic signals</option><option value="high">Highest for you</option>
        <option value="low">Lowest for you</option><option value="az">A–Z</option></select></label>
      <label>Evidence from <select id="xpop"><option value="">All studies</option>${Object.entries(d.pop_names || {}).map(([k, n]) =>
        `<option value="${k}" ${f.pop === k ? 'selected' : ''}>${esc(n)} studies</option>`).join('')}</select></label>
      <label>Show <select id="xband"><option value="all">All results</option><option value="extreme">Only clearly higher or lower</option></select></label>
      <span class="faint" id="xn"></span>
    </div>
    <div class="panel" style="padding:0"><table class="data" id="xt"></table></div>
    <div class="pager" id="xpager"></div>`;
  $('#xsort').value = f.sort; $('#xband').value = f.band;
  let page = 0;
  const per = 100;
  const draw = () => {
    const q = f.q.toLowerCase();
    let list = d.items.filter((it) => (f.cat === 'all' || it.category === f.cat) && (!q || it.trait.toLowerCase().includes(q) || (it.definition || '').toLowerCase().includes(q))
      && (f.band === 'all' || it.band === 'higher' || it.band === 'lower'));
    const sorters = { evidence: (a, b) => b.loci - a.loci, high: (a, b) => b.z - a.z, low: (a, b) => a.z - b.z, az: (a, b) => a.trait.localeCompare(b.trait) };
    list.sort(sorters[f.sort]);
    $('#xn').textContent = `${fmt(list.length)} traits`;
    const pages = Math.max(1, Math.ceil(list.length / per));
    page = Math.min(page, pages - 1);
    const shown = list.slice(page * per, page * per + per);
    $('#xt').innerHTML = `<thead><tr><th>Trait</th><th class="n">Signals</th><th>Where you sit <span class="faint">(lower ← average → higher)</span></th><th>Reading</th><th>Studied in</th></tr></thead><tbody>
      ${shown.map((it) => `<tr class="click" data-href="#/explore/${encodeURIComponent(it.trait)}">
        <td><div>${esc(it.trait)}</div>${it.definition ? `<div class="def">${esc(it.definition.length > 150 ? it.definition.slice(0, 147) + '…' : it.definition)}</div>` : ''}<div class="faint" style="font-size:.76rem">${esc(it.category)}</div></td>
        <td class="n">${fmt(it.loci)}</td><td>${strip(it.z)}</td><td class="band band-${it.band.replace(' ', '-')}">${BAND_TEXT[it.band]}</td><td>${studiedChip(it.studied)}</td></tr>`).join('')
        || '<tr><td colspan="5" class="faint">No traits match.</td></tr>'}</tbody>`;
    $('#xpager').innerHTML = pages > 1 ? `<span class="faint">Page ${page + 1} of ${pages}</span>
      <button class="btn small" id="xprev" ${page === 0 ? 'disabled' : ''}>Previous</button><button class="btn small" id="xnext" ${page >= pages - 1 ? 'disabled' : ''}>Next</button>` : '';
    const pv = $('#xprev'), nx = $('#xnext');
    if (pv) pv.onclick = () => { page--; draw(); $('#main').scrollTop = 0; };
    if (nx) nx.onclick = () => { page++; draw(); $('#main').scrollTop = 0; };
  };
  $$('.chip[data-cat]').forEach((c) => c.addEventListener('click', () => { f.cat = c.dataset.cat; page = 0; $$('.chip[data-cat]').forEach((x) => x.classList.toggle('on', x === c)); draw(); }));
  $('#xq').addEventListener('input', debounce((e) => { f.q = e.target.value; page = 0; draw(); }, 120));
  $('#xsort').onchange = (e) => { f.sort = e.target.value; page = 0; draw(); };
  $('#xband').onchange = (e) => { f.band = e.target.value; page = 0; draw(); };
  $('#xpop').onchange = (e) => { f.pop = e.target.value; content().innerHTML = '<div class="spinner"></div>'; viewExplore(new URLSearchParams()); };
  draw();
}

async function viewExploreTrait(name) {
  let d;
  try { d = await api(`/api/explore/trait?name=${encodeURIComponent(name)}`); } catch (e) { content().innerHTML = `<div class="empty">${esc(e.message)}</div>`; return; }
  content().innerHTML = `
    <div class="pagehead"><div><div class="faint"><a href="#/explore">Trait explorer</a> · ${esc(d.category)}</div><h1>${esc(d.trait)}</h1></div></div>
    ${defBlock(d)}
    <div class="panel">
      <div style="display:flex;flex-wrap:wrap;gap:1.5rem;align-items:center">
        <div><div class="faint">Reading</div><div style="font-size:1.4rem;font-weight:650">${BAND_TEXT[d.band]}</div></div>
        <div style="flex:1;min-width:280px">${strip(d.z, true)}
          <div class="striplabels"><span>lower</span><span>average</span><span>higher</span></div></div>
        <div><div class="faint">Trait-raising alleles</div><div class="num" style="font-size:1.2rem">${fmt(d.raising)} <span class="faint">vs ~${d.expected} on average</span></div></div>
      </div>
      <p class="muted" style="margin:.8rem 0 0">Based on ${fmt(d.loci)} independent signals. Each "trait-raising" allele is the one the studies found to raise the measured value
        or the risk. "Higher" is not better or worse; it depends on the trait. Exploratory only.</p>
    </div>
    <div class="panel" style="margin-top:1rem;padding:0;overflow:auto"><table class="data"><thead><tr><th>SNP</th><th>Gene</th><th>Location</th><th>Your genotype</th><th>Trait-raising copies</th><th class="n">Raising allele frequency</th><th class="n">p</th><th>Study population</th></tr></thead><tbody>
      ${d.snps.map((s) => `<tr><td><a class="mono" href="#/snp/${esc(s.rsid)}">${esc(s.rsid)}</a></td><td>${esc(s.gene || '')}</td>
        <td class="num"><a href="#/chromosome/${esc(s.chrom)}/${Math.max(0, s.pos - 250000)}-${s.pos + 250000}">chr${esc(s.chrom)}:${fmt(s.pos)}</a></td>
        <td class="mono">${esc(s.genotype)}</td>
        <td><span class="copies">${[0, 1].map((i) => `<span class="bead${i < s.raising_allele_copies ? ' on' : ''}">${i < s.raising_allele_copies ? '+' : '·'}</span>`).join('')}<span class="faint">${s.raising_allele_copies} of 2</span></span></td>
        <td class="n">${pct(s.freq, 0)}</td><td class="n">${sci(s.p)}</td><td>${esc(POP_SHORT[s.study_group] || s.study_group || '')}</td></tr>`).join('')}</tbody></table></div>
    <p class="faint" style="margin-top:.8rem">All studies for this trait: <a href="#/gwas/${encodeURIComponent(d.trait)}">GWAS associations →</a></p>`;
}

// ---- sex chromosomes & lineage -----------------------------------------------------
const confBadge = (c) => {
  const t = { high: 'High confidence', moderate: 'Moderate confidence', low: 'Low confidence' }[c] || c;
  const tip = { high: 'Many markers on your chip support this branch.', moderate: 'A few markers support this branch.',
    low: 'Only one or two markers, or conflicting ones. Treat the sub-branch as a guess; the major branch is more reliable.' }[c] || '';
  return `<span class="conf conf-${esc(c)}" data-tip="${esc(tip)}">${esc(t)}</span>`;
};
const crumbs = (path, highlight) => `<div class="crumbs">${path.map((n, i) =>
  `<span class="crumb${n === highlight ? ' on' : ''}">${esc(n)}</span>${i < path.length - 1 ? '<span class="sep">›</span>' : ''}`).join('')}</div>`;
const traitMini = (t) => `<div class="card" data-href="#/traits/${t.id}"><div class="top"><div class="t">${esc(t.title)}</div>${tierBadge(t.evidence, false, true)}</div>
  <div class="l">${t.status === 'called' ? esc(t.label) : 'Not determined'}</div>${t.summary ? `<div class="s">${esc(t.summary)}</div>` : ''}
  ${t.status === 'called' && t.flag === 'notable' ? `<div class="flag">${ICON.flag} Worth a closer look</div>` : ''}</div>`;
const clinvarMini = (rows) => rows.length ? `<table class="data"><thead><tr><th>Gene</th><th>Variant</th><th>Significance</th><th>Call check</th></tr></thead><tbody>
  ${rows.map((r) => `<tr class="click" data-href="#/snp/${esc(r.rsid)}"><td>${esc(r.gene)}</td><td class="mono">${esc(r.rsid)}</td><td>${esc(r.significance)}</td><td>${qcBadge(r.qc, true)}</td></tr>`).join('')}
  </tbody></table>` : '<p class="muted">No ClinVar matches here.</p>';

async function viewLineage() {
  const d = await api('/api/lineage');
  const c = d.counts;
  const fetchHint = installHint('Lineage trees', 'genebrowser db fetch lineage', 'lineage');
  const inh = [
    { k: 'Mitochondrial DNA', who: 'From your mother, her mother, and so on, unchanged except for rare mutations. Everyone has it.',
      n: c.MT.markers, link: '#mt' },
    { k: 'Y chromosome', who: 'Passed from father to son, so it traces the direct paternal line. Only people with a Y chromosome have it.',
      n: c.Y.markers, link: '#y' },
    { k: 'X chromosome', who: d.male ? 'You have one X, from your mother. Variants on it have their full effect because there is no second copy.'
      : 'One X from each parent. A variant on one copy is often balanced by the other.', n: c.X.markers + c.XY.markers, link: '#x' },
    { k: 'Autosomes (1–22)', who: 'Two copies each, one from each parent, reshuffled every generation. Most traits live here.', n: null, link: '#/genome' },
  ];
  const mt = d.mt, y = d.y;
  content().innerHTML = `
    <div class="pagehead"><div><h1>Sex chromosomes & lineage</h1>
      <div class="muted">How the parts of your genome are inherited, what your chip says about your direct maternal and paternal lines,
      and findings on the X chromosome and in mitochondrial DNA.</div></div></div>
    <div class="inh">${inh.map((x) => `<a class="panel inhcard" href="${x.link.startsWith('#/') ? x.link : '#'}" data-jump="${x.link.startsWith('#/') ? '' : x.link.slice(1)}">
      <div class="k">${esc(x.k)}</div><div class="muted">${esc(x.who)}</div>${x.n != null ? `<div class="n">${fmt(x.n)} markers in your file</div>` : ''}</a>`).join('')}</div>

    <div class="panel" style="margin-top:1rem"><h2>Chromosomal sex (from your data)</h2>
      <div class="tiles" style="margin:.4rem 0 .6rem">
        <div class="tile"><div class="v" style="font-size:1.2rem">${esc(d.sex)}</div><div class="k">inferred</div></div>
        <div class="tile"><div class="v">${pct(d.x_heterozygosity, 2)}</div><div class="k">of X markers show two different alleles</div></div>
        <div class="tile"><div class="v">${fmt(d.y_calls)}</div><div class="k">Y markers with a result</div></div>
      </div>
      <p class="muted" style="margin:0">With one X chromosome, X markers almost never show two different alleles (the few that do are usually chip noise or the
      shared X/Y regions). Y markers only give results if a Y chromosome is present. This is a genetic observation, not a statement about gender, and
      some people have other chromosome combinations.</p></div>

    <div class="grid2" style="margin-top:1rem">
      <div class="panel" id="mt"><h2>Maternal line · mtDNA haplogroup</h2>
        ${!d.installed ? fetchHint : !mt || mt.status !== 'ok' ? `<p class="muted">Not enough mitochondrial markers to call a haplogroup (${fmt(mt ? mt.tested : 0)} tested).</p>` : `
        <div class="hg"><span class="hgname">${esc(mt.haplogroup)}</span>${mt.candidates.length
          ? `<span class="conf conf-low" data-tip="${esc("The major branch fits all tested markers. Which sub-branch you belong to can't be told apart with the markers on your chip.")}">Sub-branch uncertain</span>`
          : confBadge(mt.confidence)}</div>
        ${mt.candidates.length ? `<p class="muted" style="margin:.3rem 0">Your markers fit equally well with <b>${mt.candidates.map(esc).join('</b> or <b>')}</b>
          (the same mutation arose independently on different branches), so the shared parent branch is shown.</p>` : ''}
        ${mt.about ? `<p>${esc(mt.about)}</p>` : ''}
        <h3>Path from the root of the human maternal tree</h3>${crumbs(mt.lineage, mt.haplogroup)}
        <dl class="kv"><dt>Mitochondrial markers tested</dt><dd>${fmt(mt.tested)}</dd>
          <dt>Informative for this branch</dt><dd>${fmt(mt.informative)}</dd>
          <dt>Matching mutations</dt><dd class="mono">${mt.found.map(esc).join(', ') || '–'}</dd>
          <dt>Expected but absent</dt><dd class="mono">${mt.missing.map(esc).join(', ') || 'none'}</dd>
          <dt>Unexplained differences</dt><dd class="mono">${mt.extra.map(esc).join(', ') || 'none'}</dd>
          <dt>Fit quality</dt><dd>${(mt.quality * 100).toFixed(0)}%</dd></dl>
        <p class="faint" style="font-size:.82rem">PhyloTree Build 17 (van Oven &amp; Kayser 2009). Chips test a few hundred of the 16,569 mitochondrial positions,
          so this is a broad branch; full mtDNA sequencing would resolve it precisely.</p>`}
      </div>
      <div class="panel" id="y"><h2>Paternal line · Y-DNA haplogroup</h2>
        ${!d.installed ? fetchHint : y && y.status === 'no_y' ? `<p class="muted">Your file has no Y-chromosome results, so there's no paternal Y line to read.
          Y-DNA passes from father to son: a father, brother or paternal uncle's test would show it.</p>` :
          !y || y.status !== 'ok' ? '<p class="muted">Not enough Y markers to call a haplogroup.</p>' : `
        <div class="hg"><span class="hgname">${esc(y.short_name)}</span><span class="muted mono">${esc(y.haplogroup)}</span>${confBadge(y.confidence)}</div>
        ${y.about ? `<p>${esc(y.about)}</p>` : ''}
        <h3>Path from the root of the human paternal tree</h3>${crumbs(y.lineage, y.haplogroup)}
        <dl class="kv"><dt>Y markers tested</dt><dd>${fmt(y.tested)}</dd>
          <dt>Supporting SNPs</dt><dd>${fmt(y.supporting_snps)}</dd>
          <dt>Conflicting SNPs</dt><dd>${fmt(y.conflicting_snps)}</dd>
          <dt>Defining SNPs you carry</dt><dd class="mono">${y.defining_snps.map(esc).join(', ')}</dd></dl>
        <p class="faint" style="font-size:.82rem">ISOGG 2016 Y tree as curated in yhaplo (software developed by 23andMe, Inc.). Newer trees
          (YFull, FTDNA) split these branches much further.</p>`}
      </div>
    </div>

    <div class="panel" id="x" style="margin-top:1rem"><h2>X chromosome</h2>
      <p class="muted">${d.male ? 'With a single X, recessive X-linked variants are not masked by a second copy. That is why conditions like G6PD deficiency, haemophilia and red-green colour blindness are much more common in people with one X.'
        : 'With two X chromosomes, one copy of a recessive X-linked variant usually makes you a carrier, though random X-inactivation can give partial effects.'}</p>
      ${d.x_traits.length ? `<div class="cards">${d.x_traits.map(traitMini).join('')}</div>` : ''}
      <h3 style="margin-top:1rem">ClinVar matches on X</h3>${d.clinvar_installed ? clinvarMini(d.clinvar_x) : '<p class="muted">ClinVar not installed.</p>'}
      <div class="notice" style="margin-top:1rem"><b>Why red-green colour blindness isn't shown</b>
        It's usually caused by rearrangements between the near-identical OPN1LW and OPN1MW genes, which genotyping chips can't read.
        A simple colour-vision test is far more reliable.</div>
    </div>

    <div class="panel" style="margin-top:1rem"><h2>Mitochondrial health findings</h2>
      <p class="muted">Each cell has hundreds of copies of mitochondrial DNA, and sometimes only some carry a variant (heteroplasmy). Chips can't measure
        that proportion, so mitochondrial findings need clinical confirmation. They pass from mother to all her children.</p>
      ${d.mt_traits.length ? `<div class="cards">${d.mt_traits.map(traitMini).join('')}</div>` : ''}
      <h3 style="margin-top:1rem">ClinVar matches in mtDNA</h3>${d.clinvar_installed ? clinvarMini(d.clinvar_mt) : '<p class="muted">ClinVar not installed.</p>'}
    </div>`;
  $$('.inhcard[data-jump]').forEach((a) => { if (a.dataset.jump) a.addEventListener('click', (e) => { e.preventDefault(); document.getElementById(a.dataset.jump)?.scrollIntoView({ behavior: 'smooth' }); }); });
}

// ---- SNP lookup ----------------------------------------------------------------------
async function viewSnp(rsid) {
  content().innerHTML = `
    <div class="pagehead"><div><h1>SNP lookup</h1><div class="muted">Look up any rsID: your genotype plus everything the installed databases say about it.</div></div></div>
    <form id="snpf" class="filters"><input type="search" id="snpq" placeholder="e.g. rs4988235" value="${esc(rsid || '')}"><button class="btn primary">Look up</button></form>
    <div id="snpout">${rsid ? '<div class="spinner"></div>' : '<div class="empty">Enter an rsID above, or click any SNP elsewhere in the app.</div>'}</div>`;
  $('#snpf').onsubmit = (e) => { e.preventDefault(); const q = $('#snpq').value.trim().toLowerCase(); if (q) location.hash = `#/snp/${q}`; };
  if (!rsid) return;
  const d = await api(`/api/snp/${encodeURIComponent(rsid)}`);
  const c = d.call;
  $('#snpout').innerHTML = `
    <div class="panel"><div style="display:flex;gap:2rem;flex-wrap:wrap;align-items:baseline">
      <div><div class="faint">SNP</div><div style="font-size:1.4rem;font-weight:650" class="mono">${esc(d.rsid)}</div></div>
      <div><div class="faint">Your genotype</div><div style="font-size:1.4rem;font-weight:650" class="mono">${c ? esc(c.genotype) : '<span class="faint" style="font-size:1rem">not on your chip</span>'}</div></div>
      ${c ? `<div><div class="faint">Location (GRCh37)</div><a href="#/chromosome/${c.chrom}/${Math.max(0, c.pos - 250000)}-${c.pos + 250000}">chr${esc(c.chrom)}:${fmt(c.pos)}</a></div>` : ''}
      <div style="margin-left:auto;font-size:.88rem"><a href="https://www.ncbi.nlm.nih.gov/snp/${esc(d.rsid)}" target="_blank" rel="noreferrer">dbSNP</a> ·
        <a href="https://www.ncbi.nlm.nih.gov/clinvar/?term=${esc(d.rsid)}" target="_blank" rel="noreferrer">ClinVar</a> ·
        <a href="https://www.ebi.ac.uk/gwas/variants/${esc(d.rsid)}" target="_blank" rel="noreferrer">GWAS Catalog</a> ·
        <a href="https://www.snpedia.com/index.php/${esc(d.rsid.charAt(0).toUpperCase() + d.rsid.slice(1))}" target="_blank" rel="noreferrer">SNPedia</a></div>
    </div><p class="faint" style="font-size:.8rem;margin:.5rem 0 0">Genotypes are on the forward (+) strand. External links reveal only the rsID you looked up.</p></div>
    ${d.traits.length ? `<h2 style="margin-top:1.2rem">Curated traits</h2><div class="cards">${d.traits.map((t) => `<div class="card" data-href="#/traits/${t.id}"><div class="top"><div class="t">${esc(t.title)}</div>${tierBadge(t.evidence, false, true)}</div><div class="l">${esc(t.label || 'Not determined')}</div></div>`).join('')}</div>` : ''}
    ${d.clinvar.length ? `<div class="panel" style="margin-top:1rem"><h2>ClinVar records</h2><table class="data"><thead><tr><th>Gene</th><th>Change</th><th>Significance</th><th>Review</th><th>Conditions</th></tr></thead><tbody>
      ${d.clinvar.map((r) => `<tr><td>${esc(r.gene)}</td><td class="mono">${esc(r.ref)}&gt;${esc(r.alt)}<div class="faint" style="font-size:.8rem">${esc(r.name)}</div></td><td>${esc(r.significance)}</td><td data-tip="${esc(esc(r.review_status))}">${'★'.repeat(r.stars)}${'☆'.repeat(4 - r.stars)}</td><td>${esc((r.phenotypes || '').split('|').slice(0, 3).join('; '))}</td></tr>`).join('')}</tbody></table></div>` : ''}
    ${d.gwas.length ? `<div class="panel" style="margin-top:1rem"><h2>GWAS associations</h2><table class="data"><thead><tr><th>Trait</th><th>Reported allele</th><th class="n">Effect</th><th class="n">p</th><th>Study</th></tr></thead><tbody>
      ${d.gwas.map((r) => `<tr><td><a href="#/gwas/${encodeURIComponent(r.mapped_trait || r.trait)}">${esc(r.trait)}</a></td><td class="mono">${esc(r.risk_allele)}${c ? ` <span class="faint">(you: ${esc(c.genotype)})</span>` : ''}</td><td class="n">${r.effect ?? ''} <span class="faint">${esc(r.ci_text || '')}</span></td><td class="n">${sci(r.p_value)}</td><td>${r.pubmed ? `<a href="https://pubmed.ncbi.nlm.nih.gov/${esc(r.pubmed)}/" target="_blank" rel="noreferrer">PubMed</a>` : ''}</td></tr>`).join('')}</tbody></table></div>` : ''}
    ${d.pgs.length ? `<div class="panel" style="margin-top:1rem"><h2>Polygenic scores using this SNP</h2>${d.pgs.map((p) => `<div><a href="#/pgs">${esc(p.pgs_id)}</a> ${esc(p.trait)} · effect allele <span class="mono">${esc(p.effect_allele)}</span> · weight ${p.weight}</div>`).join('')}</div>` : ''}
    ${!d.traits.length && !d.clinvar.length && !d.gwas.length ? '<div class="empty" style="margin-top:1rem">No curated or database annotations for this SNP. That is normal for most markers. Install ClinVar and the GWAS Catalog for broader coverage.</div>' : ''}`;
}

// ---- ClinVar ---------------------------------------------------------------------------
const installHint = (what, cmd, key) => `<div class="empty"><p><b>${what} — not installed yet.</b></p>
  ${key ? `<p>${installButton(key, 'Install')}</p><p class="faint">Downloaded from the source that publishes it. You can keep using the app meanwhile.</p>`
    : ''}<p class="faint">Or, in a terminal: <code class="cmd">${cmd}</code>, then reload this page.</p></div>`;

async function viewClinvar() {
  const rows = await api('/api/clinvar');
  content().innerHTML = `<div class="pagehead"><div><h1>ClinVar matches</h1><div class="muted">Variants in your file that NCBI ClinVar lists as pathogenic, risk factors, protective or drug-response markers.</div></div></div><div id="cv"></div>`;
  if (rows === null) { $('#cv').innerHTML = installHint('ClinVar', 'genebrowser db fetch clinvar', 'clinvar'); return; }
  const gate = `<div class="notice"><b>Please read before viewing.</b>
    Rare variants reported by consumer chips are <b>often false positives</b>. Studies that re-tested such calls with clinical sequencing found a large share were not real.
    Many listed conditions are recessive, so one copy usually just means you're a carrier. Treat every entry as a question to verify with a professional, not an answer.
    <p style="margin:.7rem 0 0"><button class="btn primary" id="cvok">I understand, show ${rows.length} match${rows.length === 1 ? '' : 'es'}</button></p></div>`;
  if (!state.clinvarGate) {
    $('#cv').innerHTML = gate;
    $('#cvok').onclick = () => { state.clinvarGate = true; sessionStorage.setItem('gb-clinvar', '1'); viewClinvar(); };
    return;
  }
  let sig = 'all', q = '', hideFP = true;
  const groups = { all: 'All', path: 'Pathogenic / likely', risk: 'Risk factor', drug: 'Drug response', prot: 'Protective' };
  const match = (r) => { const s = r.significance.toLowerCase();
    return sig === 'all' || (sig === 'path' && s.includes('pathogenic')) || (sig === 'risk' && s.includes('risk')) || (sig === 'drug' && s.includes('drug')) || (sig === 'prot' && s.includes('protective')); };
  $('#cv').innerHTML = `<div class="filters">${Object.entries(groups).map(([k, n]) => `<span class="chip ${k === sig ? 'on' : ''}" data-s="${k}">${n} <span class="faint">${rows.filter((r) => { const o = sig; sig = k; const m = match(r); sig = o; return m; }).length}</span></span>`).join('')}
    <input type="search" id="cvq" placeholder="Filter by gene or condition"><label><input type="checkbox" id="cvfp" checked> Hide probable false positives <span class="faint">(${rows.filter((r) => r.qc && r.qc.level === "probable_false_positive").length})</span></label></div><p class="faint" style="font-size:.85rem;margin:-.3rem 0 .8rem">The <b>call check</b> column compares each call with how common the variant is in the population. Two copies of a rare variant, or one copy of an ultra-rare one, is far more often a chip error than a real result.</p><div class="panel" style="padding:0;overflow:auto"><table class="data" id="cvt"></table></div>`;
  const draw = () => {
    const ql = q.toLowerCase();
    const list = rows.filter((r) => match(r) && !(hideFP && r.qc && r.qc.level === 'probable_false_positive') && (!ql || r.gene.toLowerCase().includes(ql) || r.phenotypes.join(' ').toLowerCase().includes(ql)));
    $('#cvt').innerHTML = `<thead><tr><th>Gene</th><th>Variant</th><th>Significance</th><th>Review</th><th>Conditions</th><th>You</th><th>Call check</th></tr></thead><tbody>
      ${list.map((r) => `<tr class="click" data-href="#/snp/${esc(r.rsid)}"><td><a href="#/gene/${encodeURIComponent(r.gene)}">${esc(r.gene)}</a></td>
        <td class="mono">${esc(r.rsid)}<div class="faint" style="font-size:.78rem;font-family:inherit">${esc(r.name).slice(0, 70)}</div></td><td>${esc(r.significance)}</td>
        <td data-tip="${esc(esc(r.review_status))}">${'★'.repeat(r.stars)}${'☆'.repeat(4 - r.stars)}</td><td>${esc(r.phenotypes.slice(0, 3).join('; '))}</td>
        <td>${copiesBadge(r.genotype, r.alt || "", r.copies)}</td><td>${qcBadge(r.qc, true)}</td></tr>`).join('') || '<tr><td colspan="7" class="faint">No matches.</td></tr>'}</tbody>`;
  };
  $$('.chip[data-s]').forEach((c) => c.addEventListener('click', () => { sig = c.dataset.s; $$('.chip[data-s]').forEach((x) => x.classList.toggle('on', x === c)); draw(); }));
  $('#cvq').oninput = (e) => { q = e.target.value; draw(); };
  $('#cvfp').onchange = (e) => { hideFP = e.target.checked; draw(); };
  draw();
}

// ---- GWAS --------------------------------------------------------------------------------
async function viewGwas(trait, params) {
  if (trait) return viewGwasTrait(trait);
  const first = await api(`/api/gwas`);
  content().innerHTML = `<div class="pagehead"><div><h1>GWAS associations</h1><div class="muted">Genome-wide significant trait associations (p &lt; 5×10⁻⁸) from the NHGRI-EBI GWAS Catalog at markers in your file.
    Each one nudges a trait by a tiny amount. Everyone carries hundreds of “risk” alleles.</div></div></div><div id="gw"></div>`;
  if (first === null) { $('#gw').innerHTML = installHint('The GWAS Catalog', 'genebrowser db fetch gwas', 'gwas'); return; }
  const q0 = params.get('q') || '';
  $('#gw').innerHTML = `<div class="filters"><input type="search" id="gwq" placeholder="Search traits: sleep, tiredness, coffee, height, neuroticism…" value="${esc(q0)}" style="min-width:380px"><span class="faint" id="gwn"></span></div>
    <div class="panel" style="padding:0;overflow:auto;max-height:calc(100vh - 260px)"><table class="data" id="gwt"></table></div>`;
  const draw = (rows) => {
    $('#gwn').textContent = `${fmt(rows.length)} trait${rows.length === 1 ? '' : 's'}${rows.length >= 2000 ? ' (first 2,000)' : ''}`;
    $('#gwt').innerHTML = `<thead><tr><th>Trait</th><th class="n">Associations tested</th><th>Reported alleles you carry</th><th class="n">Strongest p</th></tr></thead><tbody>
      ${rows.map((r) => { const share = r.tested ? r.risk_alleles / (2 * r.tested) : 0; return `<tr class="click" data-t="${esc(r.trait)}"><td>${esc(r.trait)}${r.also_reported_as && r.also_reported_as.length ? `<div class="faint" style="font-size:.8rem">also reported as: ${esc(r.also_reported_as.join("; "))}</div>` : ""}</td><td class="n">${fmt(r.tested)}</td>
        <td><div style="display:flex;gap:.5rem;align-items:center"><div class="cov" style="width:110px" data-tip="${esc(`${r.risk_alleles} of ${2 * r.tested} reported alleles (${pct(share, 0)})`)}"><i style="width:${share * 100}%"></i></div><span class="faint num">${pct(share, 0)}</span></div></td>
        <td class="n">${sci(r.best_p)}</td></tr>`; }).join('')}</tbody>`;
    $$('#gwt tr[data-t]').forEach((tr) => tr.addEventListener('click', () => { location.hash = `#/gwas/${encodeURIComponent(tr.dataset.t)}`; }));
  };
  const search = debounce(async (q) => draw(await api(`/api/gwas?q=${encodeURIComponent(q)}`)), 150);
  $('#gwq').oninput = (e) => search(e.target.value);
  if (q0) search(q0); else draw(first);
}

async function viewGwasTrait(name) {
  let d;
  try { d = await api(`/api/gwas/trait?name=${encodeURIComponent(name)}`); } catch (e) { content().innerHTML = `<div class="empty">${esc(e.message)}</div>`; return; }
  content().innerHTML = `${''}<div class="pagehead"><div><div class="faint"><a href="#/gwas">GWAS associations</a></div><h1>${esc(d.trait)}</h1>
    <div class="muted">${fmt(d.tested)} associations at your markers · you carry ${d.risk_alleles} of ${2 * d.tested} reported alleles</div></div></div>
    ${defBlock(d)}
    <div class="notice" style="margin-bottom:1rem">Individual associations have small effects and were mostly found in specific populations. Counting alleles is not a risk score; see <a href="#/pgs">Polygenic scores</a> for a weighted approach.</div>
    <div class="panel" style="padding:0;overflow:auto"><table class="data"><thead><tr><th>SNP</th><th>Gene</th><th>Reported allele</th><th>You</th><th class="n">Effect</th><th class="n">p</th><th>Reported as</th><th></th></tr></thead><tbody>
    ${d.hits.map((h) => `<tr><td><a class="mono" href="#/snp/${esc(h.rsid)}">${esc(h.rsid)}</a></td><td>${esc(h.gene)}</td>
      <td class="mono">${esc(h.risk_allele)}${h.freq ? ` <span class="faint">${pct(h.freq, 0)}</span>` : ''}</td><td>${copiesBadge(h.genotype, h.risk_allele, h.copies)}</td>
      <td class="n">${h.effect ?? ''} <span class="faint">${esc(h.ci || '')}</span></td><td class="n">${sci(h.p)}</td><td class="faint">${esc(h.reported_trait)}</td>
      <td>${h.pubmed ? `<a href="https://pubmed.ncbi.nlm.nih.gov/${esc(h.pubmed)}/" target="_blank" rel="noreferrer">PubMed</a>` : ''}</td></tr>`).join('')}
    </tbody></table></div>`;
}

// ---- PGS -----------------------------------------------------------------------------------
async function viewPgs() {
  const rows = await api('/api/pgs');
  content().innerHTML = `<div class="pagehead"><div><h1>Polygenic scores</h1><div class="muted">Weighted sums of many small effects, from the PGS Catalog.</div></div></div><div id="pg"></div>`;
  if (rows === null) { $('#pg').innerHTML = installHint('No polygenic score', 'genebrowser db pgs PGS000001') + '<p class="faint" style="text-align:center">Browse scores at pgscatalog.org and pass any PGS ID.</p>'; return; }
  $('#pg').innerHTML = `<div class="notice" style="margin-bottom:1rem">Consumer chips usually contain only part of a score's variants (see coverage). The percentile is a rough estimate
    from allele frequencies reported by the score's authors, often in a different ancestry from yours. It is hidden when coverage is under 50%.</div>
    <div class="panel" style="padding:0;overflow:auto"><table class="data"><thead><tr><th>Score</th><th>Trait</th><th>Coverage</th><th class="n">Raw score</th><th>Approximate percentile</th></tr></thead><tbody>
    ${rows.map((p) => `<tr><td><a href="https://www.pgscatalog.org/score/${esc(p.pgs_id)}/" target="_blank" rel="noreferrer">${esc(p.pgs_id)}</a><div class="faint" style="font-size:.8rem">${esc(p.name)}</div></td>
      <td>${esc(p.trait)}</td>
      <td><div class="cov" data-tip="${esc(`${fmt(p.matched)} of ${fmt(p.total_variants)} variants found in your file`)}"><i style="width:${p.coverage * 100}%"></i></div><span class="faint num" style="font-size:.8rem">${fmt(p.matched)} / ${fmt(p.total_variants)} (${pct(p.coverage, 0)})</span></td>
      <td class="n">${p.raw_score.toFixed(4)}</td>
      <td>${p.percentile != null && p.coverage >= 0.5 ? `<div style="display:flex;gap:.6rem;align-items:center"><div class="pctl" data-tip="${esc(`About the ${Math.round(p.percentile * 100)}th percentile (z = ${p.z.toFixed(2)})`)}"><i style="left:${p.percentile * 100}%"></i></div><span class="num">~${Math.round(p.percentile * 100)}th</span></div>` : '<span class="faint">not estimated</span>'}</td></tr>`).join('')}
    </tbody></table></div>`;
}

// ---- about -------------------------------------------------------------------------------------
// ---- glossary: explanations attached to the words themselves ---------------------------
// Reading your own genome throws up a lot of vocabulary. Rather than make you leave the page
// to look a word up, every page is scanned after it renders and known terms get a dotted
// underline; hovering or clicking one opens a card with a couple of sentences and a link.
const gloss = { entries: null, byName: null, re: null, group: null, periods: {}, suffixes: {} };
const reEsc = (s) => s.replace(/[.*+?^${}()|[\]\\]/g, '\\$&');

async function loadGlossary() {
  if (gloss.entries) return;
  let d;
  try { d = await api('/api/glossary'); } catch (_) { gloss.entries = []; return; }
  gloss.entries = d.entries;
  gloss.periods = d.periods;
  gloss.suffixes = d.suffixes;
  gloss.byName = new Map();
  const names = [];
  for (const e of d.entries) {
    for (const n of [e.term, ...e.also]) gloss.byName.set(n.toLowerCase(), e);
    names.push(...e.mark);   // some words are too common to underline every time
  }
  names.sort((a, b) => b.length - a.length);
  // Terms contain *, -, ' and accents, so the usual \b boundary will not do.
  gloss.re = new RegExp(`(?<![\\w*'-])(${names.map(reEsc).join('|')})(?![\\w*-])`, 'gi');
  // Ancient-sample group labels: Hungary_MN_AVK, Russia_EBA_Yamnaya, Italy_IA_Rome_o.
  gloss.group = /(?<![\w_])[A-Z][A-Za-z]+(?:_[A-Za-z0-9ÀÖØöøÿ'’.-]+)+(?![\w_])/g;
}

// Decoding a label is the server's job, so that the rules live in one tested place.
const groupCache = new Map();
async function groupCard(label) {
  if (!groupCache.has(label)) {
    try { groupCache.set(label, await api(`/api/glossary/group?label=${encodeURIComponent(label)}`)); }
    catch (_) { groupCache.set(label, null); }
  }
  const g = groupCache.get(label);
  if (!g) return '';
  const bits = [g.place, g.period, g.culture].filter(Boolean);
  const links = [...g.links.map((l) => [l[0], l[1]])];
  if (g.search) links.push(['Search Wikipedia', g.search]);
  return `<div class="gpop-h"><b>${esc(bits.join(' · '))}</b><span class="gkind">ancient sample group</span></div>
    ${g.text ? `<p>${esc(g.text)}</p>` : ''}
    ${g.notes.length ? `<p class="faint">${esc(g.notes.join('; '))}</p>` : ''}
    <p class="faint"><span class="mono">${esc(g.label)}</span> is how the Allen Ancient DNA Resource names this
      group: where the people were found, when they lived, and the archaeological culture they are assigned to.</p>
    <div class="gpop-l"><a href="#/ancgroup/${encodeURIComponent(g.label)}">The people in this group →</a>
      ${links.map((l) => `<a href="${esc(l[1])}" target="_blank" rel="noopener noreferrer">${esc(l[0])} ↗</a>`).join('')}</div>`;
}

function termCard(term) {
  const e = gloss.byName.get(term.toLowerCase());
  if (!e) return '';
  return `<div class="gpop-h"><b>${esc(e.term)}</b><span class="gkind">${esc(e.kind)}</span></div>
    <p>${esc(e.text)}</p>
    <div class="gpop-l">${e.links.map((l) => `<a href="${esc(l[1])}" target="_blank" rel="noopener noreferrer">${esc(l[0])} ↗</a>`).join('')}</div>`;
}

const SKIP_TAGS = new Set(['A', 'CODE', 'INPUT', 'TEXTAREA', 'BUTTON', 'SELECT', 'OPTION', 'SCRIPT', 'STYLE', 'LABEL', 'H1', 'svg']);

function annotate(root) {
  if (!gloss.re || !root) return;
  const texts = [];
  const walk = document.createTreeWalker(root, NodeFilter.SHOW_TEXT);
  while (walk.nextNode()) {
    const n = walk.currentNode;
    if (!n.nodeValue || n.nodeValue.length < 3) continue;
    let p = n.parentElement, skip = false;
    while (p && p !== root) {
      if (SKIP_TAGS.has(p.tagName) || p.classList.contains('gterm') || p.hasAttribute('data-tip')
          || p.hasAttribute('data-href') || p.hasAttribute('data-action')) { skip = true; break; }
      p = p.parentElement;
    }
    if (!skip) texts.push(n);
  }
  // Once per term per panel: enough to notice, not so much that the page turns into a rash.
  const seen = new Set();
  const panelOf = (n) => (n.parentElement && n.parentElement.closest('.panel, .tile, .card, .tablewrap')) || root;
  for (const node of texts) {
    const panel = panelOf(node);
    const text = node.nodeValue;
    const marks = [];
    for (const m of text.matchAll(gloss.group)) {
      if (gloss.periods[m[0].split(/[_.]/)[1]] === undefined && !m[0].includes('_')) continue;
      marks.push({ start: m.index, end: m.index + m[0].length, word: m[0], group: true });
    }
    for (const m of text.matchAll(gloss.re)) {
      const start = m.index, end = start + m[0].length;
      if (marks.some((x) => start < x.end && end > x.start)) continue;
      const hit = gloss.byName.get(m[0].toLowerCase());
      if (!hit) continue;
      marks.push({ start, end, word: m[0], key: hit.term });
    }
    if (!marks.length) continue;
    marks.sort((a, b) => a.start - b.start);
    const frag = document.createDocumentFragment();
    let at = 0, used = false;
    for (const mk of marks) {
      if (mk.start < at) continue;
      if (mk.key) {
        const id = `${mk.key}|${panelKey(panel)}`;
        if (seen.has(id)) continue;
        seen.add(id);
      }
      frag.append(text.slice(at, mk.start));
      const span = document.createElement('span');
      span.className = 'gterm';
      span.tabIndex = 0;
      span.dataset[mk.group ? 'ggroup' : 'gterm'] = mk.word;
      span.textContent = mk.word;
      frag.append(span);
      at = mk.end;
      used = true;
    }
    if (!used) continue;
    frag.append(text.slice(at));
    node.parentNode.replaceChild(frag, node);
  }
}
let panelIds = new WeakMap(), panelN = 0;
function panelKey(el) {
  if (!panelIds.has(el)) panelIds.set(el, ++panelN);
  return panelIds.get(el);
}

// the card itself ------------------------------------------------------------------------
let gpop = null, gpopT = null, gpopFor = null;
function gpopEl() {
  if (!gpop) {
    gpop = document.createElement('div');
    gpop.className = 'gpop';
    gpop.addEventListener('mouseenter', () => clearTimeout(gpopT));
    gpop.addEventListener('mouseleave', hideGloss);
    document.body.appendChild(gpop);
  }
  return gpop;
}
async function showGloss(el) {
  const html = el.dataset.ggroup ? await groupCard(el.dataset.ggroup) : termCard(el.dataset.gterm);
  if (!html || !el.isConnected) return;
  clearTimeout(gpopT);
  gpopFor = el;
  const p = gpopEl();
  p.innerHTML = html;
  p.style.display = 'block';
  const r = el.getBoundingClientRect(), b = p.getBoundingClientRect();
  let x = Math.min(r.left, innerWidth - b.width - 12);
  let y = r.bottom + 8;
  if (y + b.height > innerHeight - 8) y = Math.max(8, r.top - b.height - 8);
  p.style.left = `${Math.max(8, x)}px`;
  p.style.top = `${y}px`;
}
function hideGloss() {
  clearTimeout(gpopT);
  gpopT = setTimeout(() => { if (gpop) gpop.style.display = 'none'; gpopFor = null; }, 180);
}
document.addEventListener('mouseover', (e) => {
  const el = e.target.closest && e.target.closest('.gterm');
  if (el) { clearTimeout(gpopT); if (el !== gpopFor) gpopT = setTimeout(() => showGloss(el), 250); }
  else if (gpopFor && !(e.target.closest && e.target.closest('.gpop'))) hideGloss();
});
document.addEventListener('focusin', (e) => { if (e.target.classList && e.target.classList.contains('gterm')) showGloss(e.target); });
document.addEventListener('keydown', (e) => { if (e.key === 'Escape') hideGloss(); });

// the A-Z page ---------------------------------------------------------------------------
async function viewGlossary() {
  await loadGlossary();
  const kinds = [...new Set(gloss.entries.map((e) => e.kind))];
  content().innerHTML = `
    <div class="pagehead"><div><h1>Glossary</h1>
      <div class="muted">Every term the app explains on hover, in one place.</div></div></div>
    <div class="panel" style="margin-bottom:1rem"><p style="margin:0">Anywhere in the app, a word with a dotted underline has an
      explanation behind it: hover it, or tap it on a touchscreen. Ancient sample labels such as <span class="mono">Hungary_MN_AVK</span>
      are decoded the same way — where the people were found, when they lived and which archaeological culture they are assigned to.</p></div>
    ${kinds.map((k) => `<div class="panel" style="margin-bottom:1rem"><h2>${esc(k[0].toUpperCase() + k.slice(1))}</h2>
      ${gloss.entries.filter((e) => e.kind === k).map((e) => `<div class="gentry">
        <div class="gname">${esc(e.term)}${e.also.length ? `<div class="faint" style="font-weight:400;font-size:.78rem">also ${esc(e.also.slice(0, 3).join(', '))}</div>` : ''}</div>
        <div><p style="margin:0">${esc(e.text)}</p>
          <div class="gpop-l">${e.links.map((l) => `<a href="${esc(l[1])}" target="_blank" rel="noopener noreferrer">${esc(l[0])} ↗</a>`).join('')}</div></div>
      </div>`).join('')}</div>`).join('')}
    <p class="faint" style="font-size:.8rem">These are general summaries, not statements about you. Archaeological cultures are defined by
      pottery, burials and tools: the people who made them were not one genetic population, and none of them is anyone's ancestor in particular.
      Links open the public page for that term and reveal nothing else.</p>`;
}

// ---- installing public databases --------------------------------------------------------
// The databases are downloaded by the app itself, one at a time, with a bar that survives
// moving between pages. Only public reference data is requested; nothing of yours is sent.
const install = { timer: null, job: null, finished: null };

function installBar() {
  let el = $('#installbar');
  if (!el) {
    el = document.createElement('div');
    el.id = 'installbar';
    el.className = 'installbar';
    const main = $('#main');
    if (!main) return null;
    main.insertBefore(el, $('#content'));
  }
  return el;
}

function renderInstall() {
  const el = installBar();
  document.body.classList.toggle('installing', !!install.job);
  if (!el) return;
  const j = install.job || install.finished;
  if (!j) { el.remove(); return; }
  const frac = j.total ? j.downloaded / j.total : 0;
  const size = j.total ? `${(j.downloaded / 1e6).toFixed(0)} of ${(j.total / 1e6).toFixed(0)} MB`
    : j.downloaded ? `${(j.downloaded / 1e6).toFixed(0)} MB` : '';
  if (j.finished && j.ok) {
    el.innerHTML = `<span class="qlevel"><i></i>Installed</span>
      <span><b>${esc(j.title)}</b> is ready${j.records ? ` — ${fmt(j.records)} records` : ''}. Your results have been worked out again.</span>
      <button class="btn" data-action="install-dismiss">Dismiss</button>`;
  } else if (j.finished) {
    el.innerHTML = `<span class="qlevel q-problem"><i></i>Failed</span>
      <span><b>${esc(j.title)}</b> could not be installed. ${esc(j.error)}</span>
      <button class="btn" data-action="install-dismiss">Dismiss</button>`;
  } else {
    el.innerHTML = `<span class="spinner small"></span>
      <span><b>${esc(j.title)}</b> — ${esc(j.phase)}${size ? ` · ${size}` : ''}${j.seconds > 5 ? ` · ${j.seconds}s` : ''}</span>
      <span class="ob" style="flex:1;max-width:18rem"><i style="width:${(frac * 100).toFixed(1)}%"></i></span>
      <span class="faint">You can keep using the app while this runs.</span>`;
  }
}

async function pollInstall() {
  let d;
  try { d = await api('/api/sources'); } catch (_) { return; }
  state.sources = d;
  const j = d.job;
  if (j && !j.finished) {
    install.job = j;
    install.finished = null;
    if (!install.timer) install.timer = setInterval(pollInstall, 1500);
  } else {
    const wasRunning = !!install.job;
    install.job = null;
    clearInterval(install.timer);
    install.timer = null;
    if (wasRunning && j) {
      install.finished = j;
      resetData();                     // every cached view can change with new data
      await ensure('summary');
      renderShell();
      route();
    }
  }
  renderInstall();
}

async function startInstall(key) {
  try {
    const d = await api('/api/sources/install', { method: 'POST', body: JSON.stringify({ source: key }) });
    state.sources = d;
    install.job = d.job;
    install.finished = null;
    renderInstall();
    if (!install.timer) install.timer = setInterval(pollInstall, 1500);
  } catch (e) {
    alert(`Could not start the download: ${e.message}`);
  }
  if ($('#sources')) viewSources();
}

function installButton(key, label) {
  const busy = !!install.job;
  return `<button class="btn" data-action="install" data-source="${esc(key)}"${busy ? ' disabled' : ''}>${esc(label || 'Install')}</button>`;
}

async function viewSources() {
  const d = await api('/api/sources');
  state.sources = d;
  const rows = d.catalogue.map((c) => {
    const have = d.installed[c.key];
    return `<div class="srow">
      <div><b>${esc(c.title)}</b> ${have ? '<span class="qlevel"><i></i>Installed</span>' : ''}
        <div class="muted" style="font-size:.86rem">${esc(c.adds)}</div>
        <div class="faint" style="font-size:.78rem">${esc(c.source)} · ${esc(c.size)} · ${esc(c.minutes)} · ${esc(c.terms)}</div></div>
      <div class="nw">${have ? installButton(c.key, 'Update') : installButton(c.key)}</div>
    </div>`;
  }).join('');
  return `<div class="panel" id="sources"><h2>Public databases</h2>
    <p class="muted" style="margin-top:0">Gene Browser ships with its own curated traits; everything else is downloaded from the
      source that publishes it, when you ask for it. One at a time, straight to this computer, and only public reference data is
      requested — nothing about your file is sent anywhere.</p>
    ${rows}
    <p class="faint" style="font-size:.8rem;margin-bottom:0">Stored in <span class="mono">${esc(state.status.db_path)}</span>.
      The same thing from a terminal: <code class="cmd">genebrowser db fetch clinvar</code>.</p></div>`;
}

async function viewAbout() {
  const [s, st] = [await ensure('summary'), await api('/api/status')];
  const srcs = await viewSources();
  content().innerHTML = `<div class="pagehead"><div><h1>About & data</h1></div></div>
    ${srcs}
    <div class="grid2">
      <div class="panel"><h2>Evidence tiers</h2><table class="data"><tbody>${Object.entries(s.tiers).map(([k, t]) => `<tr><td>${tierBadge(k, true)}</td><td>${esc(t.blurb)}</td></tr>`).join('')}</tbody></table></div>
      <div class="panel"><h2>Installed knowledge</h2>
        ${st.sources.length ? `<table class="data"><thead><tr><th>Source</th><th class="n">Records</th></tr></thead><tbody>${st.sources.map((x) => `<tr><td>${esc(x.name)}<div class="faint" style="font-size:.78rem">${esc(x.license)}</div></td><td class="n">${fmt(x.records)}</td></tr>`).join('')}</tbody></table>`
        : '<p class="muted">Only the built-in curated traits. Add more with the commands below.</p>'}
        <p class="faint" style="font-size:.82rem">Stored in <span class="mono">${esc(st.db_path)}</span>.
          Add more below; polygenic scores are installed from the Polygenic scores page.</p></div>
      <div class="panel"><h2>Not medical advice</h2><p>Gene Browser is for curiosity and education. It does not diagnose anything. Consumer chips make errors, particularly for rare variants;
        most traits depend on many genes, environment and chance; and much research has focused on people of European ancestry.
        If something concerns you, a doctor or genetic counsellor can arrange a validated clinical test.</p></div>
      <div class="panel"><h2>Privacy</h2><p>This app runs on <span class="mono">127.0.0.1</span> and refuses requests for any other host. Your file is parsed in memory and forgotten when you close it or stop the program.
        No analytics, fonts or scripts are loaded from the internet. Links to external sites reveal only the rsID or gene you clicked.</p></div>
    </div>`;
}

// ---------------------------------------------------------------------------
// router
// ---------------------------------------------------------------------------
async function route() {
  if (!state.status || !state.status.loaded) return;
  const raw = location.hash.replace(/^#\/?/, '');
  const [pathPart, query = ''] = raw.split('?');
  const parts = pathPart.split('/').map(decodeURIComponent);
  const params = new URLSearchParams(query);
  const page = parts[0] || '';
  setActiveNav(page === 'chromosome' ? 'genome' : page === 'gene' ? 'genes' : page);
  closeDrawer();
  $('#main').scrollTop = 0;
  const slow = { origins: 'Working out your genetic origins. The first time takes about 20 seconds.', story: 'Tracing your lineages through the human family tree…' }[page];
  content().innerHTML = `<div class="spinner"></div>${slow ? `<p class="faint" style="text-align:center">${slow}</p>` : ''}`;
  try {
    if (page === '') await viewOverview();
    else if (page === 'genome') await viewGenome();
    else if (page === 'chromosome') await viewChromosome((parts[1] || '1').toUpperCase(), parts[2]);
    else if (page === 'traits') await viewTraits(parts[1], params);
    else if (page === 'addtraits') await viewAddTraits(parts[1]);
    else if (page === 'story') await viewStory();
    else if (page === 'origins') await viewOrigins();
    else if (page === 'carrier') await viewCarrier();
    else if (page === 'pgx') await viewPgx();
    else if (page === 'roh') await viewRoh();
    else if (page === 'quality') await viewQuality();
    else if (page === 'appearance') await viewAppearance();
    else if (page === 'painting') await viewPainting();
    else if (page === 'synthesis') await viewSynthesis();
    else if (page === 'blood') await viewBlood();
    else if (page === 'relatives') await viewRelatives();
    else if (page === 'ancient') await viewAncient();
    else if (page === 'anclin') await viewAncientRelatives();
    else if (page === 'ancpeoples') await viewAncientPeoples();
    else if (page === 'ancgroup') await viewAncientGroup(parts.slice(1).join('/'));
    else if (page === 'explore') await (parts[1] ? viewExploreTrait(parts[1]) : viewExplore(params));
    else if (page === 'genes') await viewGenes();
    else if (page === 'lineage') await viewLineage();
    else if (page === 'gene') await viewGene(parts[1]);
    else if (page === 'snp') await viewSnp(parts[1]);
    else if (page === 'clinvar') await viewClinvar();
    else if (page === 'gwas') await viewGwas(parts[1], params);
    else if (page === 'pgs') await viewPgs();
    else if (page === 'about') await viewAbout();
    else if (page === 'glossary') await viewGlossary();
    else content().innerHTML = '<div class="empty">Page not found.</div>';
    await loadGlossary();
    annotate(content());
  } catch (e) {
    if (/No genome loaded/.test(e.message)) { boot(); return; }
    content().innerHTML = `<div class="empty">Something went wrong: ${esc(e.message)}</div>`;
  }
}
window.addEventListener('hashchange', route);
document.addEventListener('click', (e) => {
  const a = e.target.closest('[data-action]');
  if (a) {
    const act = a.dataset.action;
    if (act === 'close-drawer') closeDrawer();
    else if (act === 'theme') cycleTheme();
    else if (act === 'close-file') closeFile();
    else if (act === 'install') startInstall(a.dataset.source);
    else if (act === 'quit') quitApp();
    else if (act === 'install-dismiss') { install.finished = null; renderInstall(); }
    return;
  }
  if (e.target.closest('a[href]')) return; // real links inside clickable rows win
  const h = e.target.closest('[data-href]');
  if (h && !e.target.closest('svg')) location.hash = h.dataset.href;
  else if (h && h.matches('.bar')) location.hash = h.dataset.href;
});
let resizeT;
window.addEventListener('resize', () => { clearTimeout(resizeT); resizeT = setTimeout(() => { if (!/chromosome/.test(location.hash)) route(); }, 250); });

// The packaged program has no console window, so quitting happens here.
async function quitApp() {
  if (!confirm('Stop Gene Browser? Your genome is only held in memory and will be forgotten.')) return;
  try { await api('/api/quit', { method: 'POST' }); } catch (_) { /* the server went away mid-reply */ }
  document.title = 'Gene Browser — stopped';
  $('#app').innerHTML = `<div class="welcome"><div class="brand" style="padding:0 0 1rem">${ICON.logo} Gene Browser</div>
    <h1>Stopped</h1><p class="muted">Your genome was only ever held in memory, and is now gone.
    You can close this tab. Open the program again whenever you like — nothing was saved.</p></div>`;
}

// A file named on the command line is read after the port opens, so the page can show this
// instead of a double-clicked program sitting with nothing on screen.
function renderLoading(name) {
  $('#app').innerHTML = `<div class="welcome"><div class="brand" style="padding:0 0 1rem">${ICON.logo} Gene Browser</div>
    <h1>Reading your file</h1><p class="muted">${esc(name)} — this takes a few seconds for a chip with hundreds of thousands of markers.</p>
    <div class="spinner"></div></div>`;
}

async function boot() {
  state.status = await api('/api/status');
  while (state.status.loading) {
    renderLoading(state.status.loading);
    await new Promise((r) => setTimeout(r, 700));
    state.status = await api('/api/status');
  }
  if (!state.status.loaded) { renderWelcome(state.status.load_error || undefined); return; }
  await ensure('summary');
  renderShell();
  loadGlossary();
  route();
  pollInstall();
}
boot().catch((e) => { $('#app').innerHTML = `<div class="welcome"><div class="empty">Could not reach the Gene Browser server: ${esc(e.message)}</div></div>`; });
