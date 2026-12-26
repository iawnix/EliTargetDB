// EliTargetDB v2.0 Full-Stack Extension Module
// Entity-Centric Target/Elicitor Cards, 3Dmol.js Pocket Viewer, Full 51k FTS5 Targetome,
// Sequence & SMILES Search Tools, Community Submissions & Deep-Link Routing.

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
  if (/^https?:\/\//i.test(s) || s.startsWith("/")) return s;
  return "";
}

function debounce(fn, ms = 250) {
  let t = null;
  return (...args) => {
    clearTimeout(t);
    t = setTimeout(() => fn(...args), ms);
  };
}

function parseResidueNumbers(residues) {
  if (!Array.isArray(residues)) return [];
  const nums = [];
  residues.forEach((r) => {
    const m = String(r).match(/(\d+)/);
    if (m) nums.push(Number(m[1]));
  });
  return [...new Set(nums)];
}

export function createPortalV2(ctx) {
  const { state, copyText, showToast, openDrawer, renderPager, tierBadge, switchTab } = ctx;

  const v2 = {
    apiLive: false,
    entSub: "targets",
    entTPage: 1,
    entEPage: 1,
    tomePage: 1,
    tomeLastItems: [],
    current3dViewer: null,
    surfaceOn: false,
    controllers: {},
  };

  function destroy3DViewer() {
    if (v2.current3dViewer) {
      try {
        v2.current3dViewer.clear();
        const canvas = $("#target-3dmol-canvas canvas");
        if (canvas) {
          const gl = canvas.getContext("webgl") || canvas.getContext("webgl2");
          if (gl) gl.getExtension("WEBGL_lose_context")?.loseContext();
        }
      } catch {
        // Ignore teardown errors
      }
      v2.current3dViewer = null;
      v2.surfaceOn = false;
    }
  }

  async function apiGet(path, params = {}, abortKey = null) {
    const u = new URL(path, window.location.origin);
    Object.entries(params).forEach(([k, v]) => {
      if (v !== undefined && v !== null && v !== "" && v !== false) {
        u.searchParams.set(k, String(v));
      }
    });
    let signal = undefined;
    if (abortKey) {
      if (v2.controllers[abortKey]) v2.controllers[abortKey].abort();
      v2.controllers[abortKey] = new AbortController();
      signal = v2.controllers[abortKey].signal;
    }
    const res = await fetch(u.toString(), { signal });
    if (!res.ok) {
      const txt = await res.text();
      throw new Error(`HTTP ${res.status}: ${txt}`);
    }
    return res.json();
  }

  async function apiPost(path, body) {
    const res = await fetch(path, {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify(body),
    });
    const data = await res.json().catch(() => ({}));
    if (!res.ok) throw new Error(data.detail || `HTTP ${res.status}`);
    return data;
  }

  async function detectApi() {
    const pill = $("#api-status-pill");
    try {
      const res = await fetch("/api/v1/health", { cache: "no-store" });
      if (res.ok) {
        const d = await res.json();
        v2.apiLive = d.status === "ok";
      }
    } catch {
      v2.apiLive = false;
    }
    if (pill) {
      pill.textContent = v2.apiLive ? "Live FastAPI · FTS5" : "Static Mode";
      pill.classList.add(v2.apiLive ? "live" : "static");
    }
    return v2.apiLive;
  }

  // =========================================================================
  // 3Dmol.js Interactive Receptor + Ligand + 5Å Pocket Viewer
  // =========================================================================
  async function mount3DViewer(containerId, target) {
    destroy3DViewer();
    const el = document.getElementById(containerId);
    if (!el) return;
    if (typeof window.$3Dmol === "undefined") {
      el.innerHTML = `<div style="color:#cbd5e1;padding:24px;font-size:0.85rem;">3Dmol.js 未加载（离线环境）。您仍可通过下方 RCSB PDB / AlphaFold DB 外链或本地 <code>data/structures/receptors/</code> 查看结构。</div>`;
      return;
    }

    let structText = null;
    let fmt = "pdb";
    try {
      if (target.has_local_pdb && target.pdb_id && v2.apiLive) {
        const r = await fetch(`/api/v1/structures/pdb/${encodeURIComponent(target.pdb_id)}`);
        if (r.ok) structText = await r.text();
      }
      if (!structText && target.pdb_id) {
        const r = await fetch(`https://files.rcsb.org/download/${encodeURIComponent(target.pdb_id.toUpperCase())}.pdb`);
        if (r.ok) structText = await r.text();
      }
      if (!structText && target.uniprot_id) {
        const r = await fetch(`https://alphafold.ebi.ac.uk/files/AF-${encodeURIComponent(target.uniprot_id)}-F1-model_v4.pdb`);
        if (r.ok) structText = await r.text();
      }
    } catch {
      structText = null;
    }

    if (!structText) {
      el.innerHTML = `<div style="color:#cbd5e1;padding:24px;font-size:0.85rem;">未能在线获取 3D 结构文件（${esc(target.pdb_id || target.alphafold_id || "无结构")}）。</div>`;
      return;
    }

    el.innerHTML = "";
    const viewer = window.$3Dmol.createViewer(el, { backgroundColor: "#0f172a" });
    viewer.addModel(structText, fmt);
    viewer.setStyle({}, { cartoon: { color: "#94a3b8", opacity: 0.92 } });

    // Highlight co-crystallized ligand (hetatm excluding water)
    viewer.setStyle({ hetflag: true, resn: ["HOH", "WAT"], invert: false }, {});
    viewer.setStyle(
      { hetflag: true, not: { resn: ["HOH", "WAT"] } },
      { stick: { colorscheme: "orangeCarbon", radius: 0.22 }, sphere: { radius: 0.35, colorscheme: "orangeCarbon" } }
    );

    // Highlight 5Å binding pocket residues
    const pocketResi = parseResidueNumbers(target.pocket_residues);
    if (pocketResi.length > 0) {
      viewer.addStyle({ resi: pocketResi }, { stick: { colorscheme: "greenCarbon", radius: 0.16 } });
      viewer.zoomTo({ resi: pocketResi }, 500);
    } else if (target.pdb_id) {
      viewer.zoomTo({ hetflag: true, not: { resn: ["HOH", "WAT"] } }, 400);
      if (!viewer.selectedAtoms({ hetflag: true, not: { resn: ["HOH", "WAT"] } }).length) {
        viewer.zoomTo();
      }
    } else {
      viewer.zoomTo();
    }
    viewer.render();
    v2.current3dViewer = viewer;
    v2.surfaceOn = false;

    const btnReset = $("#btn-3d-reset");
    const btnSurf = $("#btn-3d-surface");
    if (btnReset) {
      btnReset.onclick = () => {
        viewer.zoomTo(pocketResi.length ? { resi: pocketResi } : {});
        viewer.render();
      };
    }
    if (btnSurf) {
      btnSurf.onclick = () => {
        v2.surfaceOn = !v2.surfaceOn;
        viewer.removeAllSurfaces();
        if (v2.surfaceOn) {
          const sel = pocketResi.length ? { resi: pocketResi } : { hetflag: false };
          viewer.addSurface(window.$3Dmol.SurfaceType.VDW, { opacity: 0.42, color: "#14b8a6" }, sel);
        }
        viewer.render();
      };
    }
  }

  // =========================================================================
  // Target Entity Detail Drawer (#/target/ETDB_T0001)
  // =========================================================================
  async function openTargetCard(targetId) {
    let data = null;
    if (v2.apiLive) {
      try {
        data = await apiGet(`/api/v1/targets/${encodeURIComponent(targetId)}`);
      } catch (err) {
        showToast(`加载靶标失败：${err.message}`);
        return;
      }
    } else if (state.l1 && state.l1.targets[targetId]) {
      const t = state.l1.targets[targetId];
      const ints = state.l1.interactions
        .filter((x) => x.tid === targetId)
        .map((x) => {
          const e = state.l1.elicitors[x.eid];
          return {
            interaction_id: x.id,
            elicitor_id: e.id,
            elicitor_name: e.name,
            cas_number: e.cas,
            confidence_tier: x.tier,
            elicitor_scope: x.scope,
            activity_label: x.label,
            metric_type: x.mtype,
            metric_value: x.mval,
            metric_unit: x.munit,
            p_activity: x.pact,
            pmid: x.pmid,
            citation_short: x.cite,
          };
        });
      data = {
        target: {
          target_id: t.id,
          gene_symbol: t.gene,
          protein_name: t.name,
          species_name: t.species,
          uniprot_id: t.uniprot,
          gene_id: t.gene_id,
          target_class: t.tclass,
          immune_pathway: t.pathway,
          sub_pathway: t.sub_pathway,
          subcellular_location: t.subloc,
          docking_ph: t.ph,
          pdb_id: t.pdb,
          pdb_ligand_id: t.pdb_lig,
          alphafold_id: t.af,
          structure_source: t.struct_src,
          pocket_source: t.pocket_src,
          pocket_residues: (() => { try { return JSON.parse(t.pocket_res || "[]"); } catch { return []; } })(),
          pfam_domains: t.pfam,
          go_biological_process: t.go_bp,
          go_molecular_function: t.go_mf,
          notes: t.notes,
          sequence: t.seq,
          has_local_pdb: false,
        },
        interactions: ints,
        orthologs: [],
      };
    }
    if (!data) return;

    const t = data.target;
    window.history.replaceState(null, "", `#/target/${encodeURIComponent(t.target_id)}`);
    $("#drawer-eyebrow").textContent = `Target Entity Card · ${t.target_id} · ${t.immune_pathway}`;
    $("#drawer-title").textContent = `${t.gene_symbol} — ${t.protein_name}`;

    const pfamBadges = (t.pfam_domains || "")
      .split(";")
      .filter(Boolean)
      .map((p) => `<span class="badge badge-neutral">${esc(p)}</span>`)
      .join("");
    const pocketRes = Array.isArray(t.pocket_residues) ? t.pocket_residues : [];

    $("#drawer-body").innerHTML = `
      <div class="detail-section">
        <h4>
          <span>1. 3D 结构与结合口袋视图（${esc(t.pdb_id ? `Holo PDB:${t.pdb_id}` : t.alphafold_id || "AlphaFold")}）</span>
          <span class="badge badge-green">${esc(t.pocket_source || "Pending")} · pH ${t.docking_ph}</span>
        </h4>
        <div class="viewer3d-wrap">
          <div class="viewer3d-toolbar">
            <span>橙色棍状 = 配体 · 绿色棍状 = 5Å 口袋残基 (${pocketRes.length}) · 鼠标左键旋转 / 滚轮缩放</span>
            <div style="display:flex;gap:6px;">
              <button class="btn btn-ghost btn-sm" id="btn-3d-surface" style="padding:3px 8px;font-size:0.74rem;">切换口袋表面</button>
              <button class="btn btn-ghost btn-sm" id="btn-3d-reset" style="padding:3px 8px;font-size:0.74rem;">重置视角</button>
            </div>
          </div>
          <div id="target-3dmol-canvas" class="viewer3d-canvas"></div>
        </div>
        ${pocketRes.length ? `<div class="cell-sub"><strong>5Å 结合口袋残基：</strong><code>${esc(pocketRes.slice(0, 24).join(", "))}${pocketRes.length > 24 ? " …" : ""}</code></div>` : ""}
      </div>

      <div class="detail-section">
        <h4>
          <span>2. 靶标蛋白元数据与序列</span>
          <button class="btn btn-ghost btn-sm" id="btn-t-copy-fa">复制 FASTA</button>
        </h4>
        <div class="kv-grid">
          <div><span class="kv-k">永久编号 / UniProt</span><span class="kv-v cell-mono">${esc(t.target_id)} · ${esc(t.uniprot_id)}</span></div>
          <div><span class="kv-k">物种 / 基因位点</span><span class="kv-v">${esc(t.species_name)} · ${esc(t.gene_id || "-")}</span></div>
          <div><span class="kv-k">受控通路 / 子通路</span><span class="kv-v">${esc(t.immune_pathway)} (${esc(t.sub_pathway || "-")})</span></div>
          <div><span class="kv-k">靶标类别 / 亚细胞定位</span><span class="kv-v">${esc(t.target_class)} · ${esc(t.subcellular_location)}</span></div>
        </div>
        ${pfamBadges ? `<div class="chip-list" style="margin-top:8px;">${pfamBadges}</div>` : ""}
        ${t.notes ? `<div class="quote-box" style="margin-top:8px;">${esc(t.notes)}</div>` : ""}
        <div class="seq-box" style="margin-top:8px;">&gt;${esc(t.target_id)}|${esc(t.uniprot_id)}|${esc(t.gene_symbol)}|${esc(t.species_name)}<br/>${esc(t.sequence)}</div>
        <div class="link-row">
          <a class="btn btn-ghost btn-sm" href="https://www.uniprot.org/uniprotkb/${esc(t.uniprot_id)}" target="_blank" rel="noopener">UniProt ↗</a>
          ${t.pdb_id ? `<a class="btn btn-ghost btn-sm" href="https://www.rcsb.org/structure/${esc(t.pdb_id)}" target="_blank" rel="noopener">RCSB PDB:${esc(t.pdb_id)} ↗</a>` : ""}
          ${t.uniprot_id ? `<a class="btn btn-ghost btn-sm" href="https://alphafold.ebi.ac.uk/entry/${esc(t.uniprot_id)}" target="_blank" rel="noopener">AlphaFold DB ↗</a>` : ""}
        </div>
      </div>

      <div class="detail-section">
        <h4><span>3. 关联小分子诱抗剂 / 配体 (${data.interactions.length})</span></h4>
        <div style="display:grid;gap:8px;">
          ${data.interactions
            .map(
              (it) => `
            <div class="hit-card">
              <div class="hit-top">
                <button class="entity-link" data-open-elicitor="${esc(it.elicitor_id)}">${esc(it.elicitor_name)} (${esc(it.elicitor_id)}) →</button>
                <div>
                  ${it.activity_label === 0 ? `<span class="badge badge-red">True Neg</span>` : tierBadge(it.confidence_tier)}
                  ${it.p_activity != null ? `<span class="badge badge-amber">pAct=${it.p_activity}</span>` : ""}
                </div>
              </div>
              <div class="cell-sub">${esc(it.elicitor_scope || "")} · ${esc(it.citation_short || "")}${it.pmid ? ` · PMID:${esc(it.pmid)}` : ""}${it.cas_number ? ` · CAS:${esc(it.cas_number)}` : ""}</div>
            </div>`
            )
            .join("")}
        </div>
      </div>

      ${
        data.orthologs && data.orthologs.length
          ? `<div class="detail-section">
              <h4><span>4. Layer 2 跨作物保守同源体 (${data.orthologs.length})</span></h4>
              <div class="chip-list">
                ${data.orthologs
                  .slice(0, 18)
                  .map(
                    (o) =>
                      `<span class="badge ${o.transfer_confidence === "High" ? "badge-green" : "badge-amber"}">${esc(o.species_name)} · ${esc(o.gene_id)} (${(o.global_seq_identity * 100).toFixed(0)}%)</span>`
                  )
                  .join("")}
                ${data.orthologs.length > 18 ? `<span class="cell-sub">… 共 ${data.orthologs.length} 个保守同源体</span>` : ""}
              </div>
            </div>`
          : ""
      }
    `;

    $("#btn-t-copy-fa").onclick = () => copyText(`>${t.target_id}|${t.uniprot_id}|${t.gene_symbol}|${t.species_name}\n${t.sequence}\n`, `${t.gene_symbol} FASTA`);
    $$("[data-open-elicitor]").forEach((b) => (b.onclick = () => openElicitorCard(b.dataset.openElicitor)));
    openDrawer();
    mount3DViewer("target-3dmol-canvas", t);
  }

  // =========================================================================
  // Elicitor Entity Detail Drawer (#/elicitor/ETDB_E0001)
  // =========================================================================
  async function openElicitorCard(elicitorId) {
    let data = null;
    if (v2.apiLive) {
      try {
        data = await apiGet(`/api/v1/elicitors/${encodeURIComponent(elicitorId)}`);
      } catch (err) {
        showToast(`加载诱抗剂失败：${err.message}`);
        return;
      }
    } else if (state.l1 && state.l1.elicitors[elicitorId]) {
      const e = state.l1.elicitors[elicitorId];
      const ints = state.l1.interactions
        .filter((x) => x.eid === elicitorId)
        .map((x) => {
          const t = state.l1.targets[x.tid];
          return {
            target_id: t.id,
            gene_symbol: t.gene,
            species_name: t.species,
            immune_pathway: t.pathway,
            confidence_tier: x.tier,
            activity_label: x.label,
            p_activity: x.pact,
            pmid: x.pmid,
            citation_short: x.cite,
          };
        });
      data = {
        elicitor: {
          elicitor_id: e.id,
          name: e.name,
          cas_number: e.cas,
          frac_group: e.frac,
          chemical_class: e.cclass,
          source_type: e.src_type,
          commercial_status: e.comm,
          is_prodrug: e.prodrug,
          parent_smiles: e.parent_smi,
          canonical_smiles: e.smiles,
          inchikey: e.inchikey,
          pubchem_cid: e.cid,
          chembl_id: e.chembl,
          molecular_formula: e.formula,
          molecular_weight: e.mw,
          xlogp: e.logp,
          hbd: e.hbd,
          hba: e.hba,
          tpsa: e.tpsa,
          rotatable_bonds: e.rotb,
          stereochemistry_note: e.stereo,
          notes: e.notes,
        },
        active_metabolite: e.met_id && state.l1.elicitors[e.met_id] ? { elicitor_id: e.met_id, name: state.l1.elicitors[e.met_id].name } : null,
        parent_prodrugs: [],
        interactions: ints,
      };
    }
    if (!data) return;

    const e = data.elicitor;
    window.history.replaceState(null, "", `#/elicitor/${encodeURIComponent(e.elicitor_id)}`);
    $("#drawer-eyebrow").textContent = `Elicitor Entity Card · ${e.elicitor_id} · ${e.frac_group || "Non-FRAC"}`;
    $("#drawer-title").textContent = e.name;

    const imgHtml = e.pubchem_cid
      ? `<img class="mol-img" src="https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/${e.pubchem_cid}/PNG?image_size=300x300" alt="${esc(e.name)}" onerror="this.style.display='none'" />`
      : "";

    $("#drawer-body").innerHTML = `
      <div class="detail-section">
        <h4>
          <span>1. 化学结构与物化描述符</span>
          <button class="btn btn-ghost btn-sm" id="btn-e-copy-smi">复制 SMILES</button>
        </h4>
        <div class="mol-preview">
          ${imgHtml}
          <div style="flex:1;min-width:220px;">
            <div class="kv-grid">
              <div><span class="kv-k">永久编号 / CAS</span><span class="kv-v cell-mono">${esc(e.elicitor_id)} · ${esc(e.cas_number || "-")}</span></div>
              <div><span class="kv-k">FRAC / 化学类</span><span class="kv-v">${esc(e.frac_group || "Non-FRAC")} · ${esc(e.chemical_class)}</span></div>
              <div><span class="kv-k">分子式 / MW</span><span class="kv-v">${esc(e.molecular_formula || "-")} · ${e.molecular_weight ?? "-"} Da</span></div>
              <div><span class="kv-k">XLogP / TPSA</span><span class="kv-v">${e.xlogp ?? "-"} / ${e.tpsa ?? "-"} Å²</span></div>
              <div><span class="kv-k">HBD / HBA / RotB</span><span class="kv-v">${e.hbd ?? "-"} / ${e.hba ?? "-"} / ${e.rotatable_bonds ?? "-"}</span></div>
              <div><span class="kv-k">InChIKey</span><span class="kv-v cell-mono">${esc(e.inchikey || "-")}</span></div>
            </div>
          </div>
        </div>
        ${
          e.is_prodrug && data.active_metabolite
            ? `<div class="quote-box" style="border-left-color:#b45309;background:#fffbeb;">
                <strong>前药代谢活化链路：</strong>施用母体 <code>${esc(e.parent_smiles)}</code> → 植物体内转化为活性代谢物
                <button class="entity-link" data-open-elicitor="${esc(data.active_metabolite.elicitor_id)}">${esc(data.active_metabolite.name)} (${esc(data.active_metabolite.elicitor_id)}) →</button>
              </div>`
            : ""
        }
        ${
          data.parent_prodrugs && data.parent_prodrugs.length
            ? `<div class="quote-box" style="border-left-color:#0d9488;background:#f0fdfa;">
                <strong>对应商业前药：</strong>${data.parent_prodrugs
                  .map((p) => `<button class="entity-link" data-open-elicitor="${esc(p.elicitor_id)}">${esc(p.name)} (${esc(p.elicitor_id)})</button>`)
                  .join(" · ")}
              </div>`
            : ""
        }
        <div class="seq-box" style="max-height:70px;">${esc(e.canonical_smiles || e.active_smiles)}</div>
        <div class="link-row">
          ${e.pubchem_cid ? `<a class="btn btn-ghost btn-sm" href="https://pubchem.ncbi.nlm.nih.gov/compound/${e.pubchem_cid}" target="_blank" rel="noopener">PubChem CID:${e.pubchem_cid} ↗</a>` : ""}
          ${e.chembl_id ? `<a class="btn btn-ghost btn-sm" href="https://www.ebi.ac.uk/chembl/compound_report_card/${esc(e.chembl_id)}/" target="_blank" rel="noopener">${esc(e.chembl_id)} ↗</a>` : ""}
          <button class="btn btn-secondary btn-sm" id="btn-find-sim-smi">用该分子搜相似诱抗剂 →</button>
        </div>
      </div>

      <div class="detail-section">
        <h4><span>2. 已验证植物免疫靶标 (${data.interactions.length})</span></h4>
        <div style="display:grid;gap:8px;">
          ${data.interactions
            .map(
              (it) => `
            <div class="hit-card">
              <div class="hit-top">
                <button class="entity-link" data-open-target="${esc(it.target_id)}">${esc(it.gene_symbol)} · ${esc(it.species_name)} (${esc(it.target_id)}) →</button>
                <div>
                  ${it.activity_label === 0 ? `<span class="badge badge-red">True Neg</span>` : tierBadge(it.confidence_tier)}
                  ${it.p_activity != null ? `<span class="badge badge-amber">pAct=${it.p_activity}</span>` : ""}
                </div>
              </div>
              <div class="cell-sub">${esc(it.immune_pathway || "")} · ${esc(it.citation_short || "")}${it.pmid ? ` · PMID:${esc(it.pmid)}` : ""}</div>
            </div>`
            )
            .join("")}
        </div>
      </div>
    `;

    $("#btn-e-copy-smi").onclick = () => copyText(e.canonical_smiles || e.active_smiles, `${e.name} SMILES`);
    $("#btn-find-sim-smi").onclick = async () => {
      $("#drawer-close").click();
      await switchTab("tools");
      $("#tool-smi-input").value = e.canonical_smiles || e.active_smiles;
      runSmilesSearch();
    };
    $$("[data-open-target]").forEach((b) => (b.onclick = () => openTargetCard(b.dataset.openTarget)));
    $$("[data-open-elicitor]").forEach((b) => (b.onclick = () => openElicitorCard(b.dataset.openElicitor)));
    openDrawer();
  }

  // =========================================================================
  // Tab 4: Entity-Centric Tables (Targets & Elicitors)
  // =========================================================================
  async function loadEntityTargets(page = 1) {
    v2.entTPage = page;
    const q = ($("#ent-t-search")?.value || "").trim();
    const pathway = $("#ent-t-pathway")?.value || "";
    const hasPocket = $("#ent-t-pocket")?.checked || false;

    let total = 0, pages = 1, items = [];
    try {
      if (v2.apiLive) {
        const res = await apiGet("/api/v1/targets", { q, pathway, has_pocket: hasPocket || undefined, page, page_size: 20 }, "ent-targets");
        total = res.total; pages = res.total_pages; items = res.items;
      } else if (state.l1) {
        let all = Object.values(state.l1.targets).map((t) => ({
          target_id: t.id, gene_symbol: t.gene, protein_name: t.name, species_name: t.species,
          uniprot_id: t.uniprot, target_class: t.tclass, immune_pathway: t.pathway,
          pdb_id: t.pdb, alphafold_id: t.af, pocket_source: t.pocket_src, has_pocket: t.has_pocket,
          interaction_count: state.l1.interactions.filter((x) => x.tid === t.id).length,
          ortholog_count: 0,
        }));
        if (pathway) all = all.filter((x) => x.immune_pathway === pathway);
        if (hasPocket) all = all.filter((x) => x.has_pocket);
        if (q) all = all.filter((x) => `${x.target_id} ${x.gene_symbol} ${x.protein_name} ${x.species_name} ${x.uniprot_id}`.toLowerCase().includes(q.toLowerCase()));
        total = all.length; pages = Math.max(1, Math.ceil(total / 20));
        items = all.slice((page - 1) * 20, page * 20);
      }
    } catch (err) {
      if (err.name === "AbortError") return;
      showToast(`靶标列表加载失败：${err.message}`);
      return;
    }

    $("#ent-t-info").textContent = `共 ${fmtNum(total)} 个验证靶标（第 ${page} / ${pages} 页）`;
    renderPager("#ent-t-pager", page, pages, (p) => loadEntityTargets(p));
    $("#ent-t-tbody").innerHTML = items
      .map(
        (t) => `
      <tr data-ent-tid="${esc(t.target_id)}">
        <td class="cell-mono">${esc(t.target_id)}</td>
        <td>
          <div class="cell-title">${esc(t.gene_symbol)} <span class="cell-mono" style="font-weight:400;color:var(--text-muted);">${esc(t.uniprot_id)}</span></div>
          <div class="cell-sub">${esc(t.protein_name)}</div>
        </td>
        <td><div>${esc(t.species_name)}</div><div class="cell-sub">${esc(t.target_class)}</div></td>
        <td><span class="badge badge-indigo">${esc(t.immune_pathway)}</span></td>
        <td>
          ${t.pdb_id ? `<span class="badge badge-green">PDB:${esc(t.pdb_id)}</span>` : `<span class="badge badge-neutral">AlphaFold</span>`}
          ${t.has_pocket ? `<div class="cell-sub">5Å 口袋已标定</div>` : ""}
        </td>
        <td class="cell-mono">${t.interaction_count} 互作 · ${t.ortholog_count} 同源</td>
        <td><button class="btn btn-ghost btn-sm">3D &amp; 详情</button></td>
      </tr>`
      )
      .join("");
    $$("#ent-t-tbody tr").forEach((tr) => (tr.onclick = () => openTargetCard(tr.dataset.entTid)));
  }

  async function loadEntityElicitors(page = 1) {
    v2.entEPage = page;
    const q = ($("#ent-e-search")?.value || "").trim();
    const frac = $("#ent-e-frac")?.value || "";
    const prodrug = $("#ent-e-prodrug")?.checked || false;
    const onlyCas = $("#ent-e-cas")?.checked || false;

    let total = 0, pages = 1, items = [];
    try {
      if (v2.apiLive) {
        const res = await apiGet("/api/v1/elicitors", { q, frac_group: frac, only_prodrug: prodrug, only_cas: onlyCas, page, page_size: 20 }, "ent-elicitors");
        total = res.total; pages = res.total_pages; items = res.items;
      } else if (state.l1) {
        let all = Object.values(state.l1.elicitors).map((e) => ({
          elicitor_id: e.id, name: e.name, chemical_class: e.cclass, frac_group: e.frac,
          cas_number: e.cas, molecular_formula: e.formula, molecular_weight: e.mw,
          source_type: e.src_type, commercial_status: e.comm, is_prodrug: e.prodrug,
          interaction_count: state.l1.interactions.filter((x) => x.eid === e.id).length,
        }));
        if (frac) all = all.filter((x) => x.frac_group === frac);
        if (prodrug) all = all.filter((x) => x.is_prodrug);
        if (onlyCas) all = all.filter((x) => x.cas_number);
        if (q) all = all.filter((x) => `${x.elicitor_id} ${x.name} ${x.cas_number || ""} ${x.chemical_class}`.toLowerCase().includes(q.toLowerCase()));
        total = all.length; pages = Math.max(1, Math.ceil(total / 20));
        items = all.slice((page - 1) * 20, page * 20);
      }
    } catch (err) {
      if (err.name === "AbortError") return;
      showToast(`诱抗剂列表加载失败：${err.message}`);
      return;
    }

    $("#ent-e-info").textContent = `共 ${fmtNum(total)} 个小分子诱抗剂/配体（第 ${page} / ${pages} 页）`;
    renderPager("#ent-e-pager", page, pages, (p) => loadEntityElicitors(p));
    $("#ent-e-tbody").innerHTML = items
      .map(
        (e) => `
      <tr data-ent-eid="${esc(e.elicitor_id)}">
        <td class="cell-mono">${esc(e.elicitor_id)}</td>
        <td>
          <div class="cell-title">${esc(e.name)} ${e.is_prodrug ? `<span class="badge badge-amber">Prodrug</span>` : ""}</div>
          <div class="cell-sub">${esc(e.chemical_class)}</div>
        </td>
        <td class="cell-mono">${esc(e.cas_number || "-")} <div class="cell-sub">${esc(e.frac_group || "Non-FRAC")}</div></td>
        <td class="cell-mono">${esc(e.molecular_formula || "-")} <div class="cell-sub">${e.molecular_weight ?? "-"} Da</div></td>
        <td><div>${esc(e.commercial_status)}</div><div class="cell-sub">${esc(e.source_type)}</div></td>
        <td class="cell-mono">${e.interaction_count} 互作</td>
        <td><button class="btn btn-ghost btn-sm">结构 &amp; 详情</button></td>
      </tr>`
      )
      .join("");
    $$("#ent-e-tbody tr").forEach((tr) => (tr.onclick = () => openElicitorCard(tr.dataset.entEid)));
  }

  // =========================================================================
  // Tab 5: Full 51,593 Layer 0 Targetome via FastAPI FTS5
  // =========================================================================
  async function loadTargetomeFromApi(page = 1) {
    if (!v2.apiLive) return false;
    v2.tomePage = page;
    const q = ($("#p1-search")?.value || "").trim();
    const priority = $("#p1-priority")?.value || "";
    const family = $("#p1-family")?.value || "";
    const species = $("#p1-species")?.value || "";
    const onlyBrake = $("#p1-only-brake")?.checked || false;
    const onlyNovel = $("#p1-only-novel")?.checked || false;
    const onlyPdb = $("#p1-only-pdb")?.checked || false;

    let res = null;
    try {
      res = await apiGet("/api/v1/targetome", {
        q, priority, family, species,
        only_brake: onlyBrake, only_novel: onlyNovel, only_pdb: onlyPdb,
        page, page_size: 25,
      }, "targetome");
    } catch (err) {
      if (err.name === "AbortError") return true;
      showToast(`靶标池检索失败：${err.message}`);
      return true;
    }
    v2.tomeLastItems = res.items;

    $("#p1-result-info").textContent = `FTS5 实时匹配 ${fmtNum(res.total)} 条全植物候选靶标（第 ${res.page} / ${res.total_pages} 页）`;
    renderPager("#p1-pager", res.page, res.total_pages, (p) => loadTargetomeFromApi(p));
    $("#p1-tbody").innerHTML = res.items
      .map(
        (r) => `
      <tr data-acc="${esc(r.uniprot_id)}">
        <td>
          <div class="cell-title cell-mono">${esc(r.uniprot_id)}</div>
          <div class="cell-sub">${esc(r.gene_symbol || "-")} · ${r.reviewed ? "Swiss-Prot" : "TrEMBL"}</div>
        </td>
        <td>
          <div class="cell-title">${esc(r.protein_name)}</div>
          <div class="cell-sub">${esc(r.species_name)} · ${r.seq_length} aa</div>
        </td>
        <td><span class="badge badge-neutral">${esc(r.druggable_family)}</span></td>
        <td>
          ${r.is_negative_regulator_brake ? `<span class="badge badge-red">免疫刹车</span> ` : ""}
          ${r.in_layer1_validated ? `<span class="badge badge-green">已验证</span>` : `<span class="badge badge-indigo">新靶点</span>`}
        </td>
        <td class="cell-mono"><strong>${r.priority_score}</strong> / 100</td>
        <td>${r.pdb_ids ? `<span class="badge badge-green">PDB</span>` : `<span class="badge badge-neutral">AlphaFold</span>`}</td>
        <td><button class="btn btn-ghost btn-sm">详情</button></td>
      </tr>`
      )
      .join("");

    $$("#p1-tbody tr").forEach((tr) => {
      tr.onclick = async () => {
        let d = null;
        try {
          d = await apiGet(`/api/v1/targetome/${encodeURIComponent(tr.dataset.acc)}`);
        } catch (err) {
          showToast(`详情加载失败：${err.message}`);
          return;
        }
        destroy3DViewer();
        $("#drawer-eyebrow").textContent = `Layer 0 候选靶标 · ${d.uniprot_id} · ${d.elicitor_target_priority}`;
        $("#drawer-title").textContent = `${d.gene_symbol || d.uniprot_id} — ${d.protein_name}`;
        $("#drawer-body").innerHTML = `
          <div class="detail-section">
            <h4><span>候选靶标属性与潜力评分</span><span class="badge badge-indigo">Score ${d.priority_score} / 100</span></h4>
            <div class="kv-grid">
              <div><span class="kv-k">UniProt / 物种</span><span class="kv-v">${esc(d.uniprot_id)} · ${esc(d.species_name)}</span></div>
              <div><span class="kv-k">Pfam 成药家族</span><span class="kv-v">${esc(d.druggable_family)}</span></div>
              <div><span class="kv-k">优先级 / 刹车标记</span><span class="kv-v">${esc(d.elicitor_target_priority)} · brake=${d.is_negative_regulator_brake}</span></div>
              <div><span class="kv-k">对接 pH / 长度</span><span class="kv-v">pH ${d.docking_ph} · ${d.seq_length} aa</span></div>
            </div>
            ${d.pfam_domains ? `<div class="cell-sub" style="margin-top:8px;"><strong>Pfam：</strong><code>${esc(d.pfam_domains)}</code></div>` : ""}
            ${d.go_biological_process ? `<div class="cell-sub" style="margin-top:6px;"><strong>GO BP：</strong>${esc(d.go_biological_process)}</div>` : ""}
            <div class="seq-box" style="margin-top:10px;">&gt;${esc(d.uniprot_id)}|${esc(d.gene_symbol || "")}|${esc(d.species_name)}<br/>${esc(d.sequence)}</div>
            <div class="link-row">
              ${safeUrl(d.uniprot_url) ? `<a class="btn btn-ghost btn-sm" href="${esc(safeUrl(d.uniprot_url))}" target="_blank" rel="noopener">UniProt ↗</a>` : ""}
              ${safeUrl(d.alphafold_url) ? `<a class="btn btn-ghost btn-sm" href="${esc(safeUrl(d.alphafold_url))}" target="_blank" rel="noopener">AlphaFold DB ↗</a>` : ""}
              <button class="btn btn-secondary btn-sm" id="btn-tome-copy-fa">复制 FASTA</button>
            </div>
          </div>`;
        $("#btn-tome-copy-fa").onclick = () => copyText(`>${d.uniprot_id}|${d.gene_symbol || ""}|${d.species_name}\n${d.sequence}\n`, `${d.uniprot_id} FASTA`);
        openDrawer();
      };
    });
    return true;
  }

  // =========================================================================
  // Tab 7: Sequence & SMILES Interactive Search Tools
  // =========================================================================
  async function runSequenceSearch() {
    const out = $("#tool-seq-results");
    if (!v2.apiLive) {
      out.innerHTML = `<div class="quote-box">序列比对工具需要启动 FastAPI 后端服务（<code>uvicorn elitargetdb.api.main:app</code>）。</div>`;
      return;
    }
    const seq = ($("#tool-seq-input").value || "").trim();
    const scope = $("#tool-seq-scope").value;
    const minId = Number($("#tool-seq-minid").value);
    if (seq.length < 12) {
      showToast("请输入至少 12 个氨基酸残基");
      return;
    }
    out.innerHTML = `<div class="empty-state" style="padding:20px;">正在检索 ${esc(scope)} 序列库...</div>`;
    try {
      const res = await apiPost("/api/v1/search/sequence", { sequence: seq, scope, top_k: 20, min_identity: minId });
      if (!res.hits.length) {
        out.innerHTML = `<div class="empty-state" style="padding:20px;">在 ${fmtNum(res.database_size)} 条序列中未找到一致性 ≥ ${(minId * 100).toFixed(0)}% 的匹配。</div>`;
        return;
      }
      out.innerHTML =
        `<div class="cell-sub">查询长度 ${res.query_length} aa · 搜索库规模 ${fmtNum(res.database_size)} · 命中 ${res.total_hits} 条（展示 Top ${res.hits.length}）</div>` +
        res.hits
          .map(
            (h) => `
          <div class="hit-card">
            <div class="hit-top">
              ${
                h.layer === "Layer 1"
                  ? `<button class="entity-link" data-tool-tid="${esc(h.record_id)}">${esc(h.gene_symbol)} (${esc(h.record_id)}) →</button>`
                  : h.source_target_id
                    ? `<button class="entity-link" data-tool-tid="${esc(h.source_target_id)}">${esc(h.gene_symbol)} → 源靶标 ${esc(h.source_target_id)}</button>`
                    : `<strong>${esc(h.gene_symbol)} (${esc(h.record_id)})</strong>`
              }
              <div>
                <span class="badge badge-green">Identity ${(h.identity * 100).toFixed(1)}%</span>
                <span class="badge badge-neutral">Cov ${(h.query_coverage * 100).toFixed(0)}%</span>
              </div>
            </div>
            <div class="cell-sub">${esc(h.species_name)} · ${esc(h.pathway_or_family)} · ${h.seq_length} aa</div>
            ${
              h.known_elicitors && h.known_elicitors.length
                ? `<div class="chip-list" style="margin-top:6px;">
                    <span class="cell-sub">关联诱抗剂：</span>
                    ${h.known_elicitors
                      .slice(0, 5)
                      .map((e) => `<button class="badge badge-amber" style="border:none;cursor:pointer;" data-tool-eid="${esc(e.elicitor_id)}">${esc(e.name)}</button>`)
                      .join("")}
                  </div>`
                : ""
            }
          </div>`
          )
          .join("");
      $$("[data-tool-tid]").forEach((b) => (b.onclick = () => openTargetCard(b.dataset.toolTid)));
      $$("[data-tool-eid]").forEach((b) => (b.onclick = () => openElicitorCard(b.dataset.toolEid)));
    } catch (err) {
      out.innerHTML = `<div class="quote-box" style="border-left-color:#b91c1c;">检索出错：${esc(err.message)}</div>`;
    }
  }

  async function runSmilesSearch() {
    const out = $("#tool-smi-results");
    if (!v2.apiLive) {
      out.innerHTML = `<div class="quote-box">化学相似检索需要启动 FastAPI 后端服务。</div>`;
      return;
    }
    const smiles = ($("#tool-smi-input").value || "").trim();
    const minSim = Number($("#tool-smi-minsim").value);
    if (smiles.length < 3) {
      showToast("请输入有效 SMILES");
      return;
    }
    out.innerHTML = `<div class="empty-state" style="padding:20px;">正在计算化学指纹 Tanimoto 相似度...</div>`;
    try {
      const res = await apiPost("/api/v1/search/smiles", { smiles, top_k: 20, min_similarity: minSim });
      if (!res.hits.length) {
        out.innerHTML = `<div class="empty-state" style="padding:20px;">未找到相似度 ≥ ${minSim} 的诱抗剂，可适当降低阈值。</div>`;
        return;
      }
      out.innerHTML =
        `<div class="cell-sub">检索引擎：<code>${esc(res.engine)}</code> · 库规模 ${res.database_size} · 命中 ${res.total_hits} 条</div>` +
        res.hits
          .map(
            (h) => `
          <div class="hit-card">
            <div class="hit-top">
              <button class="entity-link" data-tool-eid="${esc(h.elicitor_id)}">${esc(h.name)} (${esc(h.elicitor_id)}) →</button>
              <div>
                <span class="badge ${h.match_type === "exact" ? "badge-green" : "badge-indigo"}">Tanimoto ${h.tanimoto.toFixed(2)} (${esc(h.match_type)})</span>
                ${h.cas_number ? `<span class="badge badge-neutral">CAS:${esc(h.cas_number)}</span>` : ""}
              </div>
            </div>
            <div class="cell-sub cell-mono">${esc(h.smiles.slice(0, 72))}${h.smiles.length > 72 ? "…" : ""}</div>
            ${
              h.known_targets && h.known_targets.length
                ? `<div class="chip-list" style="margin-top:6px;">
                    <span class="cell-sub">已知靶标：</span>
                    ${h.known_targets
                      .slice(0, 5)
                      .map((t) => `<button class="badge badge-green" style="border:none;cursor:pointer;" data-tool-tid="${esc(t.target_id)}">${esc(t.gene_symbol)} (${esc(t.species_name.split(" ")[0])})</button>`)
                      .join("")}
                  </div>`
                : ""
            }
          </div>`
          )
          .join("");
      $$("[data-tool-tid]").forEach((b) => (b.onclick = () => openTargetCard(b.dataset.toolTid)));
      $$("[data-tool-eid]").forEach((b) => (b.onclick = () => openElicitorCard(b.dataset.toolEid)));
    } catch (err) {
      out.innerHTML = `<div class="quote-box" style="border-left-color:#b91c1c;">检索出错：${esc(err.message)}</div>`;
    }
  }

  // =========================================================================
  // Wire All v2.0 Controls, Submissions & Hash Deep-Links
  // =========================================================================
  function wireV2Events() {
    // Entity subtabs
    $$(".entity-sub-btn").forEach((btn) => {
      btn.addEventListener("click", () => {
        v2.entSub = btn.dataset.sub;
        $$(".entity-sub-btn").forEach((b) => {
          const active = b.dataset.sub === v2.entSub;
          b.classList.toggle("active", active);
          b.classList.toggle("btn-secondary", active);
          b.classList.toggle("btn-ghost", !active);
        });
        $("#entity-targets-pane").classList.toggle("hidden", v2.entSub !== "targets");
        $("#entity-elicitors-pane").classList.toggle("hidden", v2.entSub !== "elicitors");
        if (v2.entSub === "targets") loadEntityTargets(1);
        else loadEntityElicitors(1);
      });
    });

    const debouncedT = debounce(() => loadEntityTargets(1), 250);
    const debouncedE = debounce(() => loadEntityElicitors(1), 250);
    if ($("#ent-t-search")) $("#ent-t-search").addEventListener("input", debouncedT);
    ["#ent-t-pathway", "#ent-t-pocket"].forEach((s) => {
      if ($(s)) $(s).addEventListener("change", () => loadEntityTargets(1));
    });
    if ($("#ent-e-search")) $("#ent-e-search").addEventListener("input", debouncedE);
    ["#ent-e-frac", "#ent-e-prodrug", "#ent-e-cas"].forEach((s) => {
      if ($(s)) $(s).addEventListener("change", () => loadEntityElicitors(1));
    });

    // Tools: Sequence & SMILES examples + run buttons
    const btnSeq = $("#btn-run-seq-search");
    if (btnSeq) btnSeq.addEventListener("click", runSequenceSearch);
    const btnSmi = $("#btn-run-smi-search");
    if (btnSmi) btnSmi.addEventListener("click", runSmilesSearch);

    const exNpr1 = $("#btn-seq-ex-npr1");
    if (exNpr1) {
      exNpr1.addEventListener("click", async () => {
        if (state.l1?.targets?.ETDB_T0001) {
          $("#tool-seq-input").value = `>AtNPR1_slice\n${state.l1.targets.ETDB_T0001.seq.slice(40, 220)}`;
          runSequenceSearch();
        }
      });
    }
    const exLore = $("#btn-seq-ex-lore");
    if (exLore) {
      exLore.addEventListener("click", async () => {
        const lore = Object.values(state.l1?.targets || {}).find((t) => t.gene === "LORE");
        if (lore) {
          $("#tool-seq-input").value = `>AtLORE_ectodomain\n${lore.seq.slice(30, 220)}`;
          runSequenceSearch();
        }
      });
    }
    $$("[data-smi-ex]").forEach((btn) => {
      btn.addEventListener("click", () => {
        $("#tool-smi-input").value = btn.dataset.smiEx;
        runSmilesSearch();
      });
    });

    // BibTeX copy
    const btnBib = $("#btn-copy-bibtex");
    if (btnBib) btnBib.addEventListener("click", () => copyText($("#bibtex-box").textContent, "BibTeX 引用"));

    // Community Submission Form
    const form = $("#submission-form");
    if (form) {
      form.addEventListener("submit", async (ev) => {
        ev.preventDefault();
        const st = $("#submission-status");
        if (!v2.apiLive) {
          st.textContent = "请通过 FastAPI 后端访问页面以提交投稿。";
          return;
        }
        const fd = new FormData(form);
        const payload = Object.fromEntries(fd.entries());
        st.textContent = "提交中...";
        try {
          const res = await apiPost("/api/v1/submissions", payload);
          st.textContent = res.message;
          st.style.color = "#166534";
          form.reset();
          showToast(`投稿 #${res.submission_id} 已入队`);
        } catch (err) {
          st.textContent = `提交失败：${err.message}`;
          st.style.color = "#b91c1c";
        }
      });
    }
  }

  async function handleHashRoute() {
    const hash = window.location.hash || "";
    const mT = hash.match(/^#\/target\/([A-Za-z0-9_.\-]+)/);
    if (mT) {
      await openTargetCard(decodeURIComponent(mT[1]));
      return;
    }
    const mE = hash.match(/^#\/elicitor\/([A-Za-z0-9_.\-]+)/);
    if (mE) {
      await openElicitorCard(decodeURIComponent(mE[1]));
    }
  }

  return {
    v2,
    detectApi,
    destroy3DViewer,
    openTargetCard,
    openElicitorCard,
    loadEntityTargets,
    loadEntityElicitors,
    loadTargetomeFromApi,
    wireV2Events,
    handleHashRoute,
  };
}
