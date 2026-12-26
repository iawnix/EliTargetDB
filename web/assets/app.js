// EliTargetDB v2.0 Full-Stack Interactive Web Portal (API-First + Static Fallback)
import { createPortalV2 } from "./portal_v2.js";

let portalV2 = null;

const state = {
  summary: null,
  l1: null,
  p1: null,
  l2: null,
  l1Filtered: [],
  l1Page: 1,
  p1Filtered: [],
  p1Page: 1,
  pageSize: 25,
  selectedOrthoTid: null,
};

const $ = (sel) => document.querySelector(sel);
const $$ = (sel) => Array.from(document.querySelectorAll(sel));

function esc(str) {
  if (str === null || str === undefined) return "";
  return String(str)
    .replaceAll("&", "&amp;")
    .replaceAll("<", "&lt;")
    .replaceAll(">", "&gt;")
    .replaceAll('"', "&quot;");
}

function fmtNum(n) {
  return typeof n === "number" ? n.toLocaleString("en-US") : "-";
}

function safeUrl(u) {
  if (!u) return "";
  const s = String(u).trim();
  return /^https?:\/\//i.test(s) || s.startsWith("/") ? s : "";
}

function showToast(msg) {
  const el = $("#toast");
  el.textContent = msg;
  el.classList.remove("hidden");
  clearTimeout(showToast._t);
  showToast._t = setTimeout(() => el.classList.add("hidden"), 2200);
}

async function copyText(text, label = "内容") {
  try {
    await navigator.clipboard.writeText(text);
    showToast(`已复制 ${label}`);
  } catch {
    const ta = document.createElement("textarea");
    ta.value = text;
    document.body.appendChild(ta);
    ta.select();
    document.execCommand("copy");
    ta.remove();
    showToast(`已复制 ${label}`);
  }
}

function downloadBlob(filename, content, mime = "text/plain;charset=utf-8") {
  const blob = new Blob([content], { type: mime });
  const a = document.createElement("a");
  a.href = URL.createObjectURL(blob);
  a.download = filename;
  a.click();
  setTimeout(() => URL.revokeObjectURL(a.href), 1500);
}

function tierBadge(tier) {
  if (tier === "Tier1_Structural") return `<span class="badge badge-indigo">Tier1 Structural</span>`;
  if (tier === "Tier1_Biophysical") return `<span class="badge badge-green">Tier1 Biophysical</span>`;
  return `<span class="badge badge-amber">${esc(tier)}</span>`;
}

// =========================================================================
// Navigation & Lazy Loading
// =========================================================================
async function switchTab(tabName) {
  $$(".nav-btn").forEach((b) => b.classList.toggle("active", b.dataset.tab === tabName));
  $$(".tab-panel").forEach((p) => p.classList.toggle("active", p.id === `tab-${tabName}`));

  if (tabName === "layer1" && !state.l1) await ensureLayer1();
  if (tabName === "entities" && portalV2) {
    await ensureLayer1();
    if (portalV2.v2.entSub === "targets") await portalV2.loadEntityTargets(1);
    else await portalV2.loadEntityElicitors(1);
  }
  if (tabName === "targetome") {
    if (portalV2 && portalV2.v2.apiLive) {
      await portalV2.loadTargetomeFromApi(1);
    } else if (!state.p1) {
      await ensureTargetomeP1();
    }
  }
  if (tabName === "orthologs" && !state.l2) await ensureLayer2();
  window.scrollTo({ top: 0, behavior: "smooth" });
}

async function loadJSON(path) {
  const res = await fetch(path);
  if (!res.ok) throw new Error(`HTTP ${res.status} loading ${path}`);
  return res.json();
}

async function ensureLayer1() {
  if (state.l1) return;
  state.l1 = await loadJSON("data/layer1_core.json");
  renderFeaturedExamples();
  applyL1Filters();
}

async function ensureTargetomeP1() {
  if (state.p1) return;
  state.p1 = await loadJSON("data/targetome_p1.json");
  populateP1Dropdowns();
  applyP1Filters();
}

async function ensureLayer2() {
  if (state.l2) return;
  state.l2 = await loadJSON("data/layer2_orthologs.json");
  renderOrthoSidebar();
  if (state.l2.length > 0) selectOrthoSource(state.l2[0].tid);
}

// =========================================================================
// Tab 1: Overview & Featured Examples
// =========================================================================
function renderOverview() {
  const k = state.summary.kpis;
  $("#nav-count-l1").textContent = fmtNum(k.layer1_interactions);
  $("#nav-count-p1").textContent = fmtNum(k.targetome_priority1);
  $("#nav-count-l2").textContent = fmtNum(k.layer2_pairs);

  $("#hl-pfam").textContent = `100% (${k.layer1_targets} 靶标 · ${k.layer1_elicitors} 分子)`;
  $("#hl-smiles").textContent = `${k.layer1_cas_filled || 0} CAS · ${((k.layer1_expert_verified / Math.max(1, k.layer1_interactions)) * 100).toFixed(1)}% 复核`;
  $("#hl-pmid").textContent = `${((k.layer1_with_pmid / Math.max(1, k.layer1_interactions)) * 100).toFixed(1)}% (${k.layer1_with_pmid}/${k.layer1_interactions})`;
  $("#hl-af").textContent = `${((k.targetome_alphafold / Math.max(1, k.targetome_total)) * 100).toFixed(1)}% (${fmtNum(k.targetome_alphafold)})`;
  if ($("#ent-count-t")) $("#ent-count-t").textContent = fmtNum(k.layer1_targets);
  if ($("#ent-count-e")) $("#ent-count-e").textContent = fmtNum(k.layer1_elicitors);

  $("#arch-l0-num").textContent = `${fmtNum(k.targetome_total)} 序列`;
  $("#arch-l1-num").textContent = `${fmtNum(k.layer1_interactions)} 互作`;
  $("#arch-l2-num").textContent = `${fmtNum(k.layer2_pairs)} 对`;

  const dynBindings = {
    "#dyn-hero-crops": fmtNum(k.layer2_crops),
    "#dyn-hero-l0": fmtNum(k.targetome_total),
    "#dyn-l0-sp": fmtNum(k.targetome_swissprot),
    "#dyn-l0-crop7": fmtNum(k.targetome_crop7),
    "#dyn-l0-brakes": fmtNum(k.targetome_brakes),
    "#dyn-l1-targets": fmtNum(k.layer1_targets),
    "#dyn-l1-elicitors": fmtNum(k.layer1_elicitors),
    "#dyn-l1-prodrugs": fmtNum(k.layer1_prodrugs),
    "#dyn-l1-dta": fmtNum(k.layer1_dta_quantitative),
    "#dyn-l2-crops-title": fmtNum(k.layer2_crops),
    "#dyn-l2-crops-desc": fmtNum(k.layer2_crops),
    "#dyn-l2-orthologs": fmtNum(k.layer2_orthologs_conserved),
    "#dyn-feat-l1": fmtNum(k.layer1_interactions),
    "#dyn-chart-crops": fmtNum(k.layer2_crops),
    "#dyn-chart-dta": fmtNum(k.layer1_dta_quantitative),
    "#dyn-chart-l1": fmtNum(k.layer1_interactions),
    "#dyn-p1-count": fmtNum(k.targetome_priority1),
    "#dyn-p12-count": fmtNum(k.targetome_priority12),
    "#dyn-p0-total": fmtNum(k.targetome_total),
    "#dyn-ortho-crops-h": fmtNum(k.layer2_crops),
    "#dyn-ortho-crops-p": fmtNum(k.layer2_crops),
  };
  Object.entries(dynBindings).forEach(([sel, val]) => {
    const el = $(sel);
    if (el) el.textContent = val;
  });

  const cards = [
    { label: "Layer 0 全植物靶标空间", val: fmtNum(k.targetome_total), sub: `含 ${fmtNum(k.targetome_priority1)} 高潜 Priority 1 · ${fmtNum(k.targetome_brakes)} 免疫刹车` },
    { label: "Layer 1 实验验证靶标", val: fmtNum(k.layer1_targets), sub: `覆盖 ${k.layer1_species} 种植物 · ${k.layer1_pockets} 个实测 5Å 口袋` },
    { label: "小分子诱抗剂 / 配体", val: fmtNum(k.layer1_elicitors), sub: `100% 规范 SMILES · 含 ${k.layer1_prodrugs} 组前药映射` },
    { label: "Layer 1 核心互作", val: fmtNum(k.layer1_interactions), sub: `${k.layer1_dta_quantitative} 条定量 pActivity · ${k.layer1_true_negatives} 真阴性` },
    { label: "Layer 2 跨作物同源对", val: fmtNum(k.layer2_pairs), sub: `${fmtNum(k.layer2_orthologs_conserved)} 个保守同源体 · 覆盖 ${k.layer2_crops} 种作物` },
  ];

  $("#kpi-grid").innerHTML = cards
    .map(
      (c) => `
      <div class="kpi-card">
        <div class="kpi-label">${esc(c.label)}</div>
        <div class="kpi-val">${esc(c.val)}</div>
        <div class="kpi-sub">${esc(c.sub)}</div>
      </div>`
    )
    .join("");
}

function renderFeaturedExamples() {
  if (!state.l1) return;
  const { targets, elicitors, interactions } = state.l1;
  // Pick 6 diverse iconic examples (NPR1 ITC, DORN1 eATP, IBI1 R-BABA vs S-BABA, CPK28 Metformin, SABP2 BTH, NPR4 SA crystal)
  const wantedIds = ["ETDB_I0150", "ETDB_I0015", "ETDB_I0011", "ETDB_I0012", "ETDB_I0157", "ETDB_I0006"];
  const picked = wantedIds
    .map((id) => interactions.find((x) => x.id === id))
    .filter(Boolean);
  const items = picked.length >= 6 ? picked : interactions.slice(0, 6);

  $("#featured-grid").innerHTML = items
    .map((it) => {
      const t = targets[it.tid];
      const e = elicitors[it.eid];
      const quantTxt = it.pact != null
        ? `<span class="badge badge-amber">${esc(it.mtype)} ${esc(it.mrel || "=")} ${it.mval} ${esc(it.munit)} (pAct=${it.pact})</span>`
        : it.label === 0
          ? `<span class="badge badge-red">实验真阴性 (Inactive)</span>`
          : tierBadge(it.tier);
      return `
        <article class="feat-card" data-open-l1="${esc(it.id)}">
          <div class="feat-top">
            <span class="feat-pair">${esc(t.gene)} ↔ ${esc(e.name)}</span>
            ${it.label === 0 ? `<span class="badge badge-red">True Neg</span>` : tierBadge(it.tier)}
          </div>
          <div class="cell-sub">${esc(t.species)} · ${esc(t.pathway)}</div>
          <p class="feat-quote">“${esc(it.quote)}”</p>
          <div style="display:flex;justify-content:space-between;align-items:center;gap:8px;flex-wrap:wrap;">
            ${quantTxt}
            <span class="cell-mono" style="color:var(--primary);">${it.pmid ? `PMID:${esc(it.pmid)}` : esc(it.source)}</span>
          </div>
        </article>`;
    })
    .join("");

  $$("[data-open-l1]").forEach((el) => {
    el.addEventListener("click", () => openInteractionDrawer(el.dataset.openL1));
  });
}

// =========================================================================
// Tab 2: Analytics Dashboard (Pure HTML/SVG Bars)
// =========================================================================
function renderAnalytics() {
  const ch = state.summary.charts;

  // 1. Druggable Families (clickable -> jump to targetome filtered!)
  const maxFam = Math.max(...ch.druggable_families.map((d) => d.count), 1);
  $("#chart-families").innerHTML = ch.druggable_families
    .slice(0, 12)
    .map(
      (d) => `
      <div class="bar-row clickable" data-filter-fam="${esc(d.name)}" title="点击筛选 ${esc(d.name)}">
        <div class="bar-label">${esc(d.name)}</div>
        <div class="bar-track"><div class="bar-fill" style="width:${(d.count / maxFam) * 100}%;background:#0f4c3a;"></div></div>
        <div class="bar-num">${fmtNum(d.count)}</div>
      </div>`
    )
    .join("");

  $$("[data-filter-fam]").forEach((el) => {
    el.addEventListener("click", async () => {
      const fam = el.dataset.filterFam;
      await switchTab("targetome");
      $("#p1-family").value = fam;
      $("#p1-only-novel").checked = false;
      if (portalV2 && portalV2.v2.apiLive) {
        await portalV2.loadTargetomeFromApi(1);
      } else {
        applyP1Filters();
      }
    });
  });

  // 2. Crop Orthologs Stacked Bar
  const maxCrop = Math.max(...ch.crop_orthologs.map((d) => d.total), 1);
  $("#chart-crops").innerHTML = ch.crop_orthologs
    .slice(0, 12)
    .map(
      (d) => `
      <div class="bar-row" title="High=${d.high}, Medium=${d.medium}">
        <div class="bar-label">${esc(d.species)}</div>
        <div class="bar-track">
          <div class="bar-fill-hi" style="width:${(d.high / maxCrop) * 100}%;"></div>
          <div class="bar-fill-med" style="width:${(d.medium / maxCrop) * 100}%;"></div>
        </div>
        <div class="bar-num">${d.total}</div>
      </div>`
    )
    .join("") +
    `<div class="cell-sub" style="margin-top:8px;">深绿 = High 口袋高保守 · 浅青 = Medium 保守同源</div>`;

  // 3. pActivity Histogram SVG
  const hist = ch.p_activity_histogram;
  const maxH = Math.max(...hist.map((b) => b.count), 1);
  const w = 520, h = 210, padL = 32, padB = 34, padT = 16;
  const bw = (w - padL - 10) / hist.length;
  const svgBars = hist
    .map((b, i) => {
      const bh = ((h - padB - padT) * b.count) / maxH;
      const x = padL + i * bw + 3;
      const y = h - padB - bh;
      return `
        <g>
          <rect x="${x.toFixed(1)}" y="${y.toFixed(1)}" width="${(bw - 6).toFixed(1)}" height="${bh.toFixed(1)}" rx="3" fill="#b45309" opacity="0.88">
            <title>pActivity ${b.label}: ${b.count} 条</title>
          </rect>
          ${b.count > 0 ? `<text x="${(x + (bw - 6) / 2).toFixed(1)}" y="${(y - 4).toFixed(1)}" text-anchor="middle" font-size="10" fill="#52685f">${b.count}</text>` : ""}
          ${i % 2 === 0 ? `<text x="${(x + (bw - 6) / 2).toFixed(1)}" y="${h - 14}" text-anchor="middle" font-size="9.5" fill="#52685f">${b.lo.toFixed(1)}</text>` : ""}
        </g>`;
    })
    .join("");
  $("#chart-pactivity").innerHTML = `
    <svg viewBox="0 0 ${w} ${h}" width="100%" style="max-height:220px;">
      <line x1="${padL}" y1="${h - padB}" x2="${w - 8}" y2="${h - padB}" stroke="#c8d7cf" />
      ${svgBars}
      <text x="${w / 2}" y="${h - 1}" text-anchor="middle" font-size="10.5" fill="#52685f">pActivity (-log10 M) · 值越大亲和力越强 (6.0 = 1 μM, 9.0 = 1 nM)</text>
    </svg>`;

  // 4. Tiers, Sources & Splits
  const maxSrc = Math.max(...ch.data_sources.map((d) => d.count), 1);
  const splits = ch.benchmark_splits || {};
  const ct = splits.cold_target || {};
  const cs = splits.cold_scaffold || {};
  $("#chart-provenance").innerHTML = `
    <div style="margin-bottom:14px;">
      <div class="cell-sub" style="margin-bottom:6px;font-weight:600;">按数据来源分布</div>
      ${ch.data_sources
        .map(
          (d) => `
          <div class="bar-row">
            <div class="bar-label">${esc(d.name)}</div>
            <div class="bar-track"><div class="bar-fill" style="width:${(d.count / maxSrc) * 100}%;background:#3730a3;"></div></div>
            <div class="bar-num">${d.count}</div>
          </div>`
        )
        .join("")}
    </div>
    <div class="chip-list">
      ${ch.confidence_tiers.map((t) => `<span class="badge badge-green">${esc(t.name)}: ${t.count}</span>`).join("")}
    </div>
    <div class="cell-sub" style="margin-top:12px;">
      <strong>Layer 3 防泄露切分：</strong>
      Cold-Target (Train ${ct.train || 0} / Val ${ct.val || 0} / Test ${ct.test || 0}) ·
      Cold-Scaffold (Train ${cs.train || 0} / Val ${cs.val || 0} / Test ${cs.test || 0})
    </div>`;

  // 5. Pathways
  const maxPw = Math.max(...ch.immune_pathways.map((d) => d.count), 1);
  $("#chart-pathways").innerHTML = `<div style="display:grid;grid-template-columns:repeat(auto-fit,minmax(320px,1fr));gap:0 24px;">${ch.immune_pathways
    .map(
      (d) => `
      <div class="bar-row">
        <div class="bar-label">${esc(d.name)}</div>
        <div class="bar-track"><div class="bar-fill" style="width:${(d.count / maxPw) * 100}%;background:#0d9488;"></div></div>
        <div class="bar-num">${d.count}</div>
      </div>`
    )
    .join("")}</div>`;
}

// =========================================================================
// Tab 3: Layer 1 Core Interactions Explorer
// =========================================================================
function applyL1Filters() {
  if (!state.l1) return;
  const q = ($("#l1-search").value || "").trim().toLowerCase();
  const scope = $("#l1-scope")?.value || "";
  const pathway = $("#l1-pathway")?.value || "";
  const tier = $("#l1-tier").value;
  const src = $("#l1-source").value;
  const onlyQuant = $("#l1-only-quant").checked;
  const onlyNeg = $("#l1-only-neg").checked;
  const onlyProdrug = $("#l1-only-prodrug").checked;
  const { targets, elicitors, interactions } = state.l1;

  state.l1Filtered = interactions.filter((it) => {
    const t = targets[it.tid];
    const e = elicitors[it.eid];
    if (scope && it.scope !== scope) return false;
    if (pathway && t.pathway !== pathway) return false;
    if (tier && it.tier !== tier) return false;
    if (src && it.source !== src) return false;
    if (onlyQuant && it.pact == null) return false;
    if (onlyNeg && it.label !== 0) return false;
    if (onlyProdrug && !e.prodrug) return false;
    if (q) {
      const hay = `${it.id} ${t.gene} ${t.uniprot} ${t.species} ${t.name} ${t.pfam || ""} ${t.pathway} ${e.name} ${e.cas || ""} ${e.smiles} ${it.pmid || ""} ${it.host_path || ""} ${it.quote}`.toLowerCase();
      if (!hay.includes(q)) return false;
    }
    return true;
  });

  state.l1Page = 1;
  renderL1Table();
}

function renderL1Table() {
  const total = state.l1Filtered.length;
  const pages = Math.max(1, Math.ceil(total / state.pageSize));
  state.l1Page = Math.min(state.l1Page, pages);
  const start = (state.l1Page - 1) * state.pageSize;
  const slice = state.l1Filtered.slice(start, start + state.pageSize);
  const { targets, elicitors } = state.l1;

  $("#l1-result-info").textContent = `匹配 ${fmtNum(total)} 条互作记录（第 ${state.l1Page} / ${pages} 页）`;
  renderPager("#l1-pager", state.l1Page, pages, (p) => {
    state.l1Page = p;
    renderL1Table();
  });

  $("#l1-tbody").innerHTML = slice
    .map((it) => {
      const t = targets[it.tid];
      const e = elicitors[it.eid];
      const quantCell = it.pact != null
        ? `<div class="cell-mono"><strong>${esc(it.mtype)} ${esc(it.mrel || "=")} ${it.mval} ${esc(it.munit)}</strong></div>
           <div class="cell-sub">pActivity = ${it.pact} · ${it.label === 1 ? "Active" : "Inactive"}</div>`
        : it.label === 0
          ? `<span class="badge badge-red">True Negative (0)</span>`
          : `<span class="badge badge-green">Active (1)</span>`;

      return `
        <tr data-iid="${esc(it.id)}">
          <td class="cell-mono">${esc(it.id)}</td>
          <td>
            <div class="cell-title"><button class="entity-link" data-jump-tid="${esc(t.id)}">${esc(t.gene)}</button> <span class="cell-mono" style="font-weight:400;color:var(--text-muted);">${esc(t.uniprot)}</span></div>
            <div class="cell-sub">${esc(t.species)} · ${esc(t.tclass)}</div>
          </td>
          <td>
            <div class="cell-title"><button class="entity-link" data-jump-eid="${esc(e.id)}">${esc(e.name)}</button> ${e.prodrug ? `<span class="badge badge-amber">Prodrug</span>` : ""}</div>
            <div class="cell-sub cell-mono">${e.cas ? `CAS:${esc(e.cas)} · ` : ""}${esc((e.smiles || "").slice(0, 36))}${(e.smiles || "").length > 36 ? "…" : ""}</div>
          </td>
          <td>
            ${tierBadge(it.tier)}
            ${it.scope ? `<div class="cell-sub">${esc(it.scope)}</div>` : ""}
          </td>
          <td>${quantCell}</td>
          <td>
            <div>${esc(t.pathway)}</div>
            <div class="cell-sub">${esc(it.source)}${it.pmid ? ` · PMID:${esc(it.pmid)}` : ""}</div>
          </td>
          <td><button class="btn btn-ghost btn-sm">详情</button></td>
        </tr>`;
    })
    .join("");

  $$("#l1-tbody tr").forEach((tr) => {
    tr.addEventListener("click", () => openInteractionDrawer(tr.dataset.iid));
  });
  $$("[data-jump-tid]").forEach((btn) => {
    btn.addEventListener("click", (ev) => {
      ev.stopPropagation();
      if (portalV2) portalV2.openTargetCard(btn.dataset.jumpTid);
    });
  });
  $$("[data-jump-eid]").forEach((btn) => {
    btn.addEventListener("click", (ev) => {
      ev.stopPropagation();
      if (portalV2) portalV2.openElicitorCard(btn.dataset.jumpEid);
    });
  });
}

function openInteractionDrawer(iid) {
  const it = state.l1.interactions.find((x) => x.id === iid);
  if (!it) return;
  const t = state.l1.targets[it.tid];
  const e = state.l1.elicitors[it.eid];
  const activeMet = e.met_id ? state.l1.elicitors[e.met_id] : null;

  $("#drawer-eyebrow").textContent = `Layer 1 互作详情 · ${it.id} · ${it.tier}`;
  $("#drawer-title").textContent = `${t.gene} (${t.species}) ↔ ${e.name}`;

  const pfamBadges = (t.pfam || "")
    .split(";")
    .filter(Boolean)
    .map((p) => `<span class="badge badge-neutral">${esc(p)}</span>`)
    .join("");

  const pubchemImg = e.cid
    ? `<img class="mol-img" src="https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/${e.cid}/PNG?image_size=300x300" alt="${esc(e.name)}" onerror="this.style.display='none'" />`
    : "";

  $("#drawer-body").innerHTML = `
    <div class="detail-section">
      <h4>
        <span>1. 证据链与文献来源</span>
        ${it.label === 0 ? `<span class="badge badge-red">实验真阴性 (label=0)</span>` : `<span class="badge badge-green">活性结合 (label=1)</span>`}
      </h4>
      <div class="quote-box">“${esc(it.quote)}”</div>
      <div class="kv-grid">
        <div><span class="kv-k">证据等级</span><span class="kv-v">${esc(it.tier)}</span></div>
        <div><span class="kv-k">数据来源 / 审核状态</span><span class="kv-v">${esc(it.source)} (${esc(it.status)})</span></div>
        <div><span class="kv-k">互作类型 / 作用模式</span><span class="kv-v">${esc(it.itype)} / ${esc(it.moa)}</span></div>
        <div><span class="kv-k">实验方法</span><span class="kv-v">${esc(it.assay)}</span></div>
        <div><span class="kv-k">定量亲和力</span><span class="kv-v">${it.mval != null ? `${esc(it.mtype)} ${esc(it.mrel || "=")} ${it.mval} ${esc(it.munit)} (pActivity=${it.pact})` : "Binary"}</span></div>
        <div><span class="kv-k">宿主-病原 / 表型</span><span class="kv-v">${esc(it.host_path || it.pheno || "-")}</span></div>
      </div>
      ${it.mut_note ? `<div class="cell-sub" style="margin-top:8px;"><strong>位点突变验证：</strong>${esc(it.mut_note)}</div>` : ""}
      <div class="link-row">
        ${safeUrl(it.url) ? `<a class="btn btn-secondary btn-sm" href="${esc(safeUrl(it.url))}" target="_blank" rel="noopener">打开原始出处 ↗</a>` : ""}
        ${it.pmid ? `<a class="btn btn-ghost btn-sm" href="https://pubmed.ncbi.nlm.nih.gov/${esc(it.pmid)}/" target="_blank" rel="noopener">PubMed ${esc(it.pmid)} ↗</a>` : ""}
        ${it.doi ? `<a class="btn btn-ghost btn-sm" href="https://doi.org/${esc(it.doi)}" target="_blank" rel="noopener">DOI ↗</a>` : ""}
      </div>
    </div>

    <div class="detail-section">
      <h4>
        <span>2. 小分子诱抗剂 / 配体 (${esc(e.id)})</span>
        <button class="btn btn-ghost btn-sm" id="btn-copy-smi">复制 SMILES</button>
      </h4>
      <div class="mol-preview">
        ${pubchemImg}
        <div style="flex:1;min-width:220px;">
          <div class="kv-grid">
            <div><span class="kv-k">化合物名</span><span class="kv-v">${esc(e.name)}</span></div>
            <div><span class="kv-k">FRAC / 化学类</span><span class="kv-v">${esc(e.frac || "-")} · ${esc(e.cclass)}</span></div>
            <div><span class="kv-k">分子式 / MW</span><span class="kv-v">${esc(e.formula || "-")} · ${e.mw ?? "-"} Da</span></div>
            <div><span class="kv-k">XLogP / TPSA</span><span class="kv-v">${e.logp ?? "-"} / ${e.tpsa ?? "-"} Å²</span></div>
            <div><span class="kv-k">HBD / HBA / RotB</span><span class="kv-v">${e.hbd ?? "-"} / ${e.hba ?? "-"} / ${e.rotb ?? "-"}</span></div>
            <div><span class="kv-k">InChIKey</span><span class="kv-v cell-mono">${esc(e.inchikey || "-")}</span></div>
          </div>
        </div>
      </div>
      ${e.prodrug ? `<div class="quote-box" style="border-left-color:#b45309;background:#fffbeb;"><strong>前药提示：</strong>施用母体 SMILES <code>${esc(e.parent_smi)}</code>${activeMet ? ` → 植物体内代谢活化为 <strong>${esc(activeMet.name)}</strong> (${esc(activeMet.id)})` : ""}。对接请使用下方活性形态 SMILES。</div>` : ""}
      ${e.stereo ? `<div class="cell-sub" style="margin-bottom:6px;"><strong>立体化学：</strong>${esc(e.stereo)}</div>` : ""}
      <div class="seq-box" style="max-height:70px;">${esc(e.smiles)}</div>
      <div class="link-row">
        ${e.cid ? `<a class="btn btn-ghost btn-sm" href="https://pubchem.ncbi.nlm.nih.gov/compound/${e.cid}" target="_blank" rel="noopener">PubChem CID:${e.cid} ↗</a>` : ""}
        ${e.chembl ? `<a class="btn btn-ghost btn-sm" href="https://www.ebi.ac.uk/chembl/compound_report_card/${esc(e.chembl)}/" target="_blank" rel="noopener">${esc(e.chembl)} ↗</a>` : ""}
      </div>
    </div>

    <div class="detail-section">
      <h4>
        <span>3. 植物靶标蛋白 (${esc(t.id)})</span>
        <button class="btn btn-ghost btn-sm" id="btn-copy-fasta">复制 FASTA</button>
      </h4>
      <div class="kv-grid">
        <div><span class="kv-k">基因 / UniProt</span><span class="kv-v">${esc(t.gene)} (${esc(t.uniprot)})</span></div>
        <div><span class="kv-k">物种 / 基因位点</span><span class="kv-v">${esc(t.species)} · ${esc(t.gene_id || "-")}</span></div>
        <div><span class="kv-k">靶标类别 / 通路</span><span class="kv-v">${esc(t.tclass)} · ${esc(t.pathway)}</span></div>
        <div><span class="kv-k">亚细胞定位 / 对接 pH</span><span class="kv-v">${esc(t.subloc)} (pH ${t.ph})</span></div>
        <div><span class="kv-k">3D 结构与口袋</span><span class="kv-v">${esc(t.struct_src)} ${t.pdb ? `PDB:${esc(t.pdb)}` : ""} · ${esc(t.pocket_src)}</span></div>
        <div><span class="kv-k">生长-防御权衡 / 寡聚体</span><span class="kv-v">${esc(t.tradeoff)} · ${esc(t.oligomer || "monomer")}</span></div>
      </div>
      ${pfamBadges ? `<div class="chip-list">${pfamBadges}</div>` : ""}
      ${t.go_bp ? `<div class="cell-sub" style="margin-top:8px;"><strong>GO Biological Process：</strong>${esc(t.go_bp)}</div>` : ""}
      ${t.go_mf ? `<div class="cell-sub" style="margin-top:4px;"><strong>GO Molecular Function：</strong>${esc(t.go_mf)}</div>` : ""}
      <div class="seq-box" style="margin-top:10px;">&gt;${esc(t.id)}|${esc(t.uniprot)}|${esc(t.gene)}|${esc(t.species)}<br/>${esc(t.seq)}</div>
      <div class="link-row">
        <a class="btn btn-ghost btn-sm" href="https://www.uniprot.org/uniprotkb/${esc(t.uniprot)}" target="_blank" rel="noopener">UniProt ↗</a>
        ${t.pdb ? `<a class="btn btn-ghost btn-sm" href="https://www.rcsb.org/structure/${esc(t.pdb)}" target="_blank" rel="noopener">RCSB PDB:${esc(t.pdb)} ↗</a>` : ""}
        ${t.af ? `<a class="btn btn-ghost btn-sm" href="https://alphafold.ebi.ac.uk/entry/${esc(t.uniprot)}" target="_blank" rel="noopener">AlphaFold DB ↗</a>` : ""}
      </div>
    </div>
  `;

  $("#btn-copy-smi").onclick = () => copyText(e.smiles, `${e.name} SMILES`);
  $("#btn-copy-fasta").onclick = () => copyText(`>${t.id}|${t.uniprot}|${t.gene}|${t.species}\n${t.seq}\n`, `${t.gene} FASTA`);
  openDrawer();
}

// =========================================================================
// Tab 4: Layer 0 Targetome Priority 1 Discovery
// =========================================================================
function populateP1Dropdowns() {
  const fams = [...new Set(state.p1.map((r) => r.fam))].sort();
  $("#p1-family").innerHTML = `<option value="">全部 Pfam 成药家族 (${fams.length})</option>` +
    fams.map((f) => `<option value="${esc(f)}">${esc(f)}</option>`).join("");

  const spCounts = {};
  state.p1.forEach((r) => { spCounts[r.sp] = (spCounts[r.sp] || 0) + 1; });
  const topSp = Object.entries(spCounts).sort((a, b) => b[1] - a[1]).slice(0, 20);
  $("#p1-species").innerHTML = `<option value="">全部物种 (Top 20)</option>` +
    topSp.map(([s, n]) => `<option value="${esc(s)}">${esc(s)} (${n})</option>`).join("");
}

function applyP1Filters() {
  if (!state.p1) return;
  const q = ($("#p1-search").value || "").trim().toLowerCase();
  const fam = $("#p1-family").value;
  const sp = $("#p1-species").value;
  const onlyBrake = $("#p1-only-brake").checked;
  const onlyNovel = $("#p1-only-novel").checked;
  const onlyPdb = $("#p1-only-pdb").checked;

  state.p1Filtered = state.p1.filter((r) => {
    if (fam && r.fam !== fam) return false;
    if (sp && r.sp !== sp) return false;
    if (onlyBrake && !r.brk) return false;
    if (onlyNovel && r.in_l1) return false;
    if (onlyPdb && !r.pdb) return false;
    if (q) {
      const hay = `${r.acc} ${r.gene} ${r.name} ${r.sp} ${r.fam} ${r.pfam || ""} ${r.go_bp || ""}`.toLowerCase();
      if (!hay.includes(q)) return false;
    }
    return true;
  });

  state.p1Page = 1;
  renderP1Table();
}

function renderP1Table() {
  const total = state.p1Filtered.length;
  const pages = Math.max(1, Math.ceil(total / state.pageSize));
  state.p1Page = Math.min(state.p1Page, pages);
  const start = (state.p1Page - 1) * state.pageSize;
  const slice = state.p1Filtered.slice(start, start + state.pageSize);

  $("#p1-result-info").textContent = `匹配 ${fmtNum(total)} 条 Priority 1 高潜候选靶点（第 ${state.p1Page} / ${pages} 页）`;
  renderPager("#p1-pager", state.p1Page, pages, (p) => {
    state.p1Page = p;
    renderP1Table();
  });

  $("#p1-tbody").innerHTML = slice
    .map(
      (r) => `
      <tr data-acc="${esc(r.acc)}">
        <td>
          <div class="cell-title">${esc(r.gene)}</div>
          <div class="cell-sub cell-mono">${esc(r.acc)} · ${r.len} aa</div>
        </td>
        <td>
          <div>${esc(r.name.slice(0, 72))}${r.name.length > 72 ? "…" : ""}</div>
          <div class="cell-sub">${esc(r.sp)} ${r.rev ? "· Swiss-Prot" : "· TrEMBL"}</div>
        </td>
        <td><span class="badge badge-indigo">${esc(r.fam)}</span></td>
        <td>
          <div class="chip-list" style="margin-top:0;">
            ${r.brk ? `<span class="badge badge-amber">免疫刹车</span>` : ""}
            ${r.in_l1 ? `<span class="badge badge-green">已验证 L1</span>` : `<span class="badge badge-neutral">新候选</span>`}
          </div>
        </td>
        <td>
          <div class="score-wrap">
            <strong>${r.score}</strong>
            <div class="score-mini"><div class="score-mini-fill" style="width:${r.score}%;"></div></div>
          </div>
        </td>
        <td>
          ${r.pdb ? `<span class="badge badge-green">PDB</span>` : r.af ? `<span class="badge badge-neutral">AlphaFold</span>` : "-"}
        </td>
        <td><button class="btn btn-ghost btn-sm">详情</button></td>
      </tr>`
    )
    .join("");

  $$("#p1-tbody tr").forEach((tr) => {
    tr.addEventListener("click", () => openTargetomeDrawer(tr.dataset.acc));
  });
}

function openTargetomeDrawer(acc) {
  const r = state.p1.find((x) => x.acc === acc);
  if (!r) return;

  $("#drawer-eyebrow").textContent = `Layer 0 高潜免疫候选靶点 · Priority 1 (${r.score}/100)`;
  $("#drawer-title").textContent = `${r.gene} (${r.acc}) · ${r.sp}`;

  const breakdown = [
    ["免疫相关注释", r.imm ? "+30" : "0"],
    ["激素通路注释", r.hor ? "+15" : "0"],
    ["负调控免疫刹车", r.brk ? "+15" : "0"],
    [`成药家族 (${r.fam})`, "+20"],
    ["3D 结构可用性", r.pdb ? "+10 (PDB)" : r.af ? "+5 (AlphaFold)" : "0"],
    ["Swiss-Prot 人工审校", r.rev ? "+10" : "0"],
  ];

  $("#drawer-body").innerHTML = `
    <div class="detail-section">
      <h4><span>透明潜力评分拆解（总分 ${r.score} / 100）</span></h4>
      <div class="kv-grid">
        ${breakdown.map(([k, v]) => `<div><span class="kv-k">${esc(k)}</span><span class="kv-v">${esc(v)}</span></div>`).join("")}
      </div>
    </div>

    <div class="detail-section">
      <h4>
        <span>蛋白功能与结构域注释</span>
        <button class="btn btn-ghost btn-sm" id="btn-copy-p1-fasta">复制 FASTA</button>
      </h4>
      <div class="kv-grid">
        <div><span class="kv-k">完整名称</span><span class="kv-v">${esc(r.name)}</span></div>
        <div><span class="kv-k">物种 / TaxID</span><span class="kv-v">${esc(r.sp)} (${r.tax})</span></div>
        <div><span class="kv-k">来源集合</span><span class="kv-v">${esc(r.src)}</span></div>
        <div><span class="kv-k">建议对接 pH / 长度</span><span class="kv-v">pH ${r.ph} · ${r.len} aa</span></div>
        <div><span class="kv-k">PDB 编号</span><span class="kv-v cell-mono">${esc(r.pdb || "暂无（可用 AlphaFold）")}</span></div>
        <div><span class="kv-k">AlphaFold DB</span><span class="kv-v cell-mono">${esc(r.af || "-")}</span></div>
      </div>
      <div class="chip-list">
        ${(r.pfam || "").split(";").filter(Boolean).map((p) => `<span class="badge badge-neutral">${esc(p)}</span>`).join("")}
      </div>
      ${r.go_bp ? `<div class="cell-sub" style="margin-top:8px;"><strong>GO Biological Process：</strong>${esc(r.go_bp)}</div>` : ""}
      <div class="seq-box" style="margin-top:10px;">&gt;${esc(r.acc)}|${esc(r.gene)}|${esc(r.sp)}|${esc(r.fam)}|score=${r.score}<br/>${esc(r.seq)}</div>
      <div class="link-row">
        <a class="btn btn-secondary btn-sm" href="https://www.uniprot.org/uniprotkb/${esc(r.acc)}" target="_blank" rel="noopener">UniProt ↗</a>
        ${r.af ? `<a class="btn btn-ghost btn-sm" href="https://alphafold.ebi.ac.uk/entry/${esc(r.acc)}" target="_blank" rel="noopener">AlphaFold DB ↗</a>` : ""}
      </div>
    </div>
  `;

  $("#btn-copy-p1-fasta").onclick = () =>
    copyText(`>${r.acc}|${r.gene}|${r.sp}|${r.fam}|score=${r.score}\n${r.seq}\n`, `${r.gene} FASTA`);
  openDrawer();
}

// =========================================================================
// Tab 5: Layer 2 Cross-Crop Orthologs Explorer
// =========================================================================
function renderOrthoSidebar() {
  const q = ($("#ortho-search").value || "").trim().toLowerCase();
  const list = state.l2.filter((item) => {
    if (!q) return true;
    return `${item.tid} ${item.gene} ${item.pathway} ${item.src_uniprot}`.toLowerCase().includes(q);
  });

  $("#ortho-source-list").innerHTML = list
    .map(
      (item) => `
      <div class="ortho-item ${item.tid === state.selectedOrthoTid ? "active" : ""}" data-tid="${esc(item.tid)}">
        <div>
          <div class="cell-title">${esc(item.gene)}</div>
          <div class="cell-sub">${esc(item.tid)} · ${esc(item.src_species.split(" ")[0])}</div>
        </div>
        <span class="badge badge-green">${item.orthologs.length} 作物体</span>
      </div>`
    )
    .join("");

  $$("#ortho-source-list .ortho-item").forEach((el) => {
    el.addEventListener("click", () => selectOrthoSource(el.dataset.tid));
  });
}

function selectOrthoSource(tid) {
  state.selectedOrthoTid = tid;
  renderOrthoSidebar();
  const item = state.l2.find((x) => x.tid === tid);
  if (!item) return;

  const hiCnt = item.orthologs.filter((o) => o.conf === "High").length;
  const medCnt = item.orthologs.length - hiCnt;

  $("#ortho-detail").innerHTML = `
    <div style="display:flex;justify-content:space-between;align-items:flex-start;gap:12px;flex-wrap:wrap;margin-bottom:14px;">
      <div>
        <div class="drawer-eyebrow">${esc(item.tid)} · ${esc(item.pathway)}</div>
        <h3 style="margin:4px 0 4px;font-size:1.25rem;">${esc(item.gene)} (${esc(item.src_species)})</h3>
        <div class="cell-sub">UniProt: <a href="https://www.uniprot.org/uniprotkb/${esc(item.src_uniprot)}" target="_blank" rel="noopener">${esc(item.src_uniprot)} ↗</a> · 保留 <strong>${item.orthologs.length}</strong> 个作物同源体（High=${hiCnt} / Medium=${medCnt}）</div>
      </div>
      <button class="btn btn-secondary btn-sm" id="btn-export-ortho-fa">导出该靶标全部作物 FASTA</button>
    </div>

    <div style="margin-bottom:14px;">
      <div class="cell-sub" style="font-weight:600;margin-bottom:6px;">关联迁移的 Tier 1 小分子（共 ${item.elicitors.length} 个）：</div>
      <div class="chip-list">
        ${item.elicitors.slice(0, 18).map((el) => `<span class="badge ${el.label === 0 ? "badge-red" : "badge-green"}">${esc(el.name)}</span>`).join("")}
        ${item.elicitors.length > 18 ? `<span class="badge badge-neutral">+${item.elicitors.length - 18} 更多</span>` : ""}
      </div>
    </div>

    <div class="table-wrap">
      <table class="data-table">
        <thead>
          <tr>
            <th>同源 ID</th>
            <th>作物物种</th>
            <th>Ensembl 基因 ID</th>
            <th>全局一致性</th>
            <th>口袋一致性</th>
            <th>保守等级</th>
            <th>操作</th>
          </tr>
        </thead>
        <tbody>
          ${item.orthologs
            .map(
              (o) => `
              <tr>
                <td class="cell-mono">${esc(o.oid)}</td>
                <td><strong>${esc(o.sp)}</strong></td>
                <td class="cell-mono">${esc(o.gid)}</td>
                <td class="cell-mono">${(o.g_id * 100).toFixed(1)}%</td>
                <td class="cell-mono">${o.p_id != null ? `${(o.p_id * 100).toFixed(1)}%` : "全局门控"}</td>
                <td><span class="badge ${o.conf === "High" ? "badge-green" : "badge-amber"}">${esc(o.conf)}</span></td>
                <td><button class="btn btn-ghost btn-sm" data-copy-oid="${esc(o.oid)}">复制 FASTA</button></td>
              </tr>`
            )
            .join("")}
        </tbody>
      </table>
    </div>
  `;

  $("#btn-export-ortho-fa").onclick = () => {
    const fa = item.orthologs
      .map((o) => `>${o.oid}|${o.gid}|${o.sp}|src=${item.gene}|conf=${o.conf}|gid=${o.g_id}\n${o.seq}`)
      .join("\n") + "\n";
    downloadBlob(`${item.gene}_crop_orthologs.fasta`, fa);
  };

  $$("[data-copy-oid]").forEach((btn) => {
    btn.addEventListener("click", (ev) => {
      ev.stopPropagation();
      const o = item.orthologs.find((x) => x.oid === btn.dataset.copyOid);
      if (o) copyText(`>${o.oid}|${o.gid}|${o.sp}|src=${item.gene}\n${o.seq}\n`, `${o.sp} ${o.gid} FASTA`);
    });
  });
}

// =========================================================================
// Tab 6: Downloads Center
// =========================================================================
function renderDownloads() {
  const files = state.summary.release_files || [];
  $("#download-grid").innerHTML = files
    .map((f) => {
      const kb = f.size_bytes >= 1024 * 1024
        ? `${(f.size_bytes / (1024 * 1024)).toFixed(2)} MB`
        : `${(f.size_bytes / 1024).toFixed(1)} KB`;
      return `
        <div class="dl-card">
          <div class="dl-top">
            <div class="dl-name">${esc(f.file)}</div>
            <a class="btn btn-secondary btn-sm" href="../data/release_v1/${esc(f.file)}" download>下载</a>
          </div>
          <div class="dl-desc">${esc(f.description)}</div>
          <div class="dl-meta">
            <span>记录数: ${fmtNum(f.rows_or_records)}</span>
            <span>大小: ${kb}</span>
            <span title="${esc(f.sha256)}">SHA256: ${esc(f.sha256.slice(0, 14))}…</span>
          </div>
        </div>`;
    })
    .join("");
}

// =========================================================================
// Shared Pager & Drawer Helpers
// =========================================================================
function renderPager(selector, page, totalPages, onPage) {
  const el = $(selector);
  el.innerHTML = `
    <button class="btn btn-ghost btn-sm" ${page <= 1 ? "disabled" : ""} id="${selector.slice(1)}-prev">上一页</button>
    <span class="cell-mono" style="padding:0 6px;">${page} / ${totalPages}</span>
    <button class="btn btn-ghost btn-sm" ${page >= totalPages ? "disabled" : ""} id="${selector.slice(1)}-next">下一页</button>
  `;
  $(`${selector}-prev`).onclick = () => page > 1 && onPage(page - 1);
  $(`${selector}-next`).onclick = () => page < totalPages && onPage(page + 1);
}

function openDrawer() {
  $("#drawer-backdrop").classList.remove("hidden");
  $("#detail-drawer").classList.remove("hidden");
}

function closeDrawer() {
  if (portalV2) portalV2.destroy3DViewer();
  $("#drawer-backdrop").classList.add("hidden");
  $("#detail-drawer").classList.add("hidden");
}

// =========================================================================
// Bootstrap
// =========================================================================
async function init() {
  // Wire navigation
  $$(".nav-btn").forEach((btn) => btn.addEventListener("click", () => switchTab(btn.dataset.tab)));
  $$("[data-jump]").forEach((el) => el.addEventListener("click", () => switchTab(el.dataset.jump)));
  $(".brand").addEventListener("click", () => switchTab("overview"));

  $("#drawer-close").addEventListener("click", closeDrawer);
  $("#drawer-backdrop").addEventListener("click", closeDrawer);
  document.addEventListener("keydown", (e) => { if (e.key === "Escape") closeDrawer(); });

  // Wire Layer 1 filters & export
  ["#l1-search", "#l1-scope", "#l1-pathway", "#l1-tier", "#l1-source", "#l1-only-quant", "#l1-only-neg", "#l1-only-prodrug"].forEach((s) => {
    const el = $(s);
    if (!el) return;
    el.addEventListener("input", applyL1Filters);
    el.addEventListener("change", applyL1Filters);
  });
  $("#btn-export-l1-csv").addEventListener("click", () => {
    if (!state.l1Filtered.length) return;
    const { targets, elicitors } = state.l1;
    const header = ["interaction_id", "target_id", "uniprot_id", "gene_symbol", "species", "immune_pathway", "elicitor_id", "elicitor_name", "cas_number", "active_smiles", "elicitor_scope", "confidence_tier", "activity_label", "metric_type", "metric_value", "metric_unit", "p_activity", "data_source", "pmid", "source_url"];
    const lines = [header.join("\t")];
    state.l1Filtered.forEach((it) => {
      const t = targets[it.tid], e = elicitors[it.eid];
      lines.push([it.id, t.id, t.uniprot, t.gene, t.species, t.pathway, e.id, e.name, e.cas || "", e.smiles, it.scope || "", it.tier, it.label, it.mtype || "", it.mval ?? "", it.munit || "", it.pact ?? "", it.source, it.pmid || "", it.url || ""].join("\t"));
    });
    downloadBlob("elitargetdb_layer1_filtered.tsv", lines.join("\n") + "\n", "text/tab-separated-values;charset=utf-8");
  });

  // Wire Targetome filters & FASTA export (debounced API FTS5 when live, static P1 fallback)
  let tomeTimer = null;
  const triggerTargetomeFilter = (immediate = false) => {
    clearTimeout(tomeTimer);
    const run = () => {
      if (portalV2 && portalV2.v2.apiLive) {
        portalV2.loadTargetomeFromApi(1);
      } else {
        applyP1Filters();
      }
    };
    if (immediate) run();
    else tomeTimer = setTimeout(run, 250);
  };
  if ($("#p1-search")) $("#p1-search").addEventListener("input", () => triggerTargetomeFilter(false));
  ["#p1-priority", "#p1-family", "#p1-species", "#p1-only-brake", "#p1-only-novel", "#p1-only-pdb"].forEach((s) => {
    const el = $(s);
    if (!el) return;
    el.addEventListener("change", () => triggerTargetomeFilter(true));
  });
  $("#btn-export-p1-fasta").addEventListener("click", () => {
    if (portalV2 && portalV2.v2.apiLive && portalV2.v2.tomeLastItems.length) {
      showToast("全库 FASTA 请在下载中心获取 07 / 08 文件，或点击单条详情复制 FASTA");
      return;
    }
    if (!state.p1Filtered.length) return;
    const fa = state.p1Filtered.map((r) => `>${r.acc}|${r.gene}|${r.sp}|${r.fam}|score=${r.score}\n${r.seq}`).join("\n") + "\n";
    downloadBlob("elitargetdb_priority1_filtered.fasta", fa);
  });

  $("#ortho-search").addEventListener("input", renderOrthoSidebar);

  // Initialize v2.0 full-stack controller
  portalV2 = createPortalV2({ state, copyText, showToast, openDrawer, renderPager, tierBadge, switchTab });
  portalV2.wireV2Events();

  // Initial load: auto-detect FastAPI backend, fallback seamlessly to static JSON
  try {
    const isLive = await portalV2.detectApi();
    state.summary = isLive ? await loadJSON("/api/v1/stats") : await loadJSON("data/summary.json");
    renderOverview();
    renderAnalytics();
    renderDownloads();

    // Pre-populate Layer 0 Pfam family dropdown from summary for live FTS5 mode
    if (isLive && state.summary.charts?.druggable_families) {
      const fams = state.summary.charts.druggable_families.map((d) => d.name);
      $("#p1-family").innerHTML = `<option value="">全部 Pfam 成药家族 (${fams.length})</option>` +
        fams.map((f) => `<option value="${esc(f)}">${esc(f)}</option>`).join("");
    }

    await ensureLayer1();
    await portalV2.handleHashRoute();
  } catch (err) {
    console.error(err);
    $("#kpi-grid").innerHTML = `<div class="card" style="padding:18px;grid-column:1/-1;color:#b91c1c;">
      <strong>无法加载前端数据：</strong>请通过 FastAPI 后端或本地 HTTP 服务打开本页面，例如：<br/>
      <code>PYTHONPATH=src .venv/bin/uvicorn elitargetdb.api.main:app --port 8000</code> 然后访问 <code>http://localhost:8000/web/</code>
    </div>`;
  }
}

init();
