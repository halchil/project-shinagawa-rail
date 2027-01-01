"use strict";
const D = window.DATA, $ = (s) => document.querySelector(s), ROOT = "../../";
const esc = (s) => String(s ?? "").replace(/[&<>"']/g, (c) => `&#${c.charCodeAt(0)};`);
const P = Object.fromEntries(D.paper_registry.map((p) => [p["論文ID"], p]));
const plink = (i) => (P[i] ? `<a href="#paper/${i}" data-tip="${esc(P[i]["日本語タイトル"])}">${i}</a>` : esc(i));
const ids = (s) => String(s || "").split("; ").filter(Boolean).map(plink).join(", ") || "なし";
const href = (p) => (/^https?:/.test(p) ? p : ROOT + p);
const file = (p, t) => (p ? `<a href="${esc(href(p))}">${esc(t || p)}</a>` : "なし");
const tag = (s) => {
  const c = /支持されない|棄却/.test(s) ? "no" : /部分|書誌のみ|未解決/.test(s) ? "part" : /^(支持|解決|本文)/.test(s) ? "ok" : /作業稿|抄録|一部/.test(s) ? "work" : /凍結/.test(s) ? "hold" : "";
  return `<span class="tag ${c}">${esc(s)}</span>`;
};
const FMT = {
  "論文ID": plink, "日本語タイトル": (v, r) => `<a href="#paper/${r["論文ID"]}">${esc(v)}</a>`, "進捗率": (v) => `${Math.round(v * 100)}%`,
  "依存論文": ids, "後続論文": ids, "使用論文": ids, "関連論文": ids, "解決予定論文": ids, "発見元論文": ids, "検証担当論文": ids, "引用論文": ids, "論文": ids, "入力元論文": ids, "出力先論文": ids,
  "研究ステータス": tag, "現在の状態": tag, "状態": tag, "確認状況": tag, "検証ステータス": tag, "担当論文の状態": tag, "重要度": tag, "研究優先度": tag, "データ区分": (v) => `<span data-tip="${esc(D.class_ja[v])}">${esc(v)}</span>`,
  "URL": (v) => file(v, "開く"), "実装先": (v) => file(v), "保存先": (v) => file(v), "結果": (v) => (v === "未実行" ? v : file(v, "summary.json")),
};
const NUM = new Set(["進捗率", "現在値", "下限", "上限", "参考文献数", "数値実験数", "年", "Level"]);
const COLS = {
  papers: ["論文ID", "旧論文ID", "日本語タイトル", "大分類", "研究分野", "研究ステータス", "進捗率", "研究優先度", "依存論文", "出力パラメータ"],
  parameters: ["パラメータID", "変数名", "日本語名称", "単位", "現在値", "下限", "上限", "データ区分", "出典確認状態", "感度分析結果", "研究優先度", "検証担当論文", "検証ステータス"],
  hypotheses: ["仮説ID", "仮説内容", "現在の状態", "検証結果", "帰無仮説", "支持条件", "棄却条件", "関連論文"],
  algorithms: ["アルゴリズムID", "名称", "数学的背景", "入力", "出力", "計算量", "実装先", "使用論文", "バージョン"],
  data: ["データID", "名称", "対象地域", "対象年度", "単位", "ライセンス", "加工方法", "品質", "URL", "使用論文"],
  experiments: ["実験ID", "研究目的", "論文", "関連仮説", "使用モデル", "データ種別", "乱数シード", "実行日時", "結果", "再現性"],
  literature: ["文献ID", "題名", "著者", "年", "領域", "確認状況", "主な結果", "本研究との差分", "引用論文", "URL"],
  issues: ["課題ID", "課題内容", "発見元論文", "重要度", "影響範囲", "解決予定論文", "状態", "備考"],
};
const state = {};

function table(id, rows, cols, filters) {
  const s = (state[id] ??= { q: "", f: {}, sort: null, dir: 1 });
  const el = document.createElement("section");
  el.innerHTML = `<div class="tools"><input type="search" placeholder="全項目を検索" aria-label="検索" value="${esc(s.q)}">${filters.map((f) => `<select aria-label="${f}" data-f="${f}"><option value="">${f}: すべて</option>${[...new Set(rows.map((r) => String(r[f] ?? "")))].sort().map((v) => `<option${s.f[f] === v ? " selected" : ""}>${esc(v)}</option>`).join("")}</select>`).join("")}<output></output></div><div class="wrap"><table><thead><tr>${cols.map((c) => `<th scope="col"><button data-c="${c}">${c}<span></span></button></th>`).join("")}</tr></thead><tbody></tbody></table></div>`;
  const draw = () => {
    let r = rows.filter((x) => (!s.q || s.q.toLowerCase().split(/\s+/).every((w) => Object.values(x).join(" ").toLowerCase().includes(w))) && Object.entries(s.f).every(([k, v]) => !v || String(x[k] ?? "") === v));
    if (s.sort) r = [...r].sort((a, b) => { const x = a[s.sort], y = b[s.sort]; return s.dir * (typeof x === "number" && typeof y === "number" ? x - y : String(x ?? "").localeCompare(String(y ?? ""), "ja", { numeric: true })); });
    el.querySelector("tbody").innerHTML = r.map((x) => `<tr>${cols.map((c) => `<td class="${NUM.has(c) ? "num" : ""}">${FMT[c] ? FMT[c](x[c] ?? "", x) : esc(x[c])}</td>`).join("")}</tr>`).join("") || `<tr><td colspan="${cols.length}">条件に合う項目がありません。検索語か絞り込みを変えてください。</td></tr>`;
    el.querySelector("output").textContent = `${r.length} / ${rows.length} 件`;
    el.querySelectorAll("th").forEach((h) => { const c = h.firstChild.dataset.c; h.setAttribute("aria-sort", s.sort === c ? (s.dir > 0 ? "ascending" : "descending") : "none"); h.querySelector("span").textContent = s.sort === c ? (s.dir > 0 ? " ▲" : " ▼") : ""; });
  };
  el.querySelector("input").oninput = (e) => { s.q = e.target.value.trim(); draw(); };
  el.querySelectorAll("select").forEach((x) => (x.onchange = () => { s.f[x.dataset.f] = x.value; draw(); }));
  el.querySelector("thead").onclick = (e) => { const b = e.target.closest("button"); if (!b) return; s.dir = s.sort === b.dataset.c ? -s.dir : 1; s.sort = b.dataset.c; draw(); };
  draw();
  return el;
}

const count = (rows, k) => { const m = new Map(); rows.forEach((r) => m.set(r[k], (m.get(r[k]) || 0) + 1)); return [...m]; };
function bars(items, { fmt = (v) => v, max } = {}) {
  const h = 30, lw = 178, W = 520, m = max || Math.max(1, ...items.map((i) => i[1])), w = W - lw - 56;
  return `<svg viewBox="0 0 ${W} ${items.length * h + 4}" role="img">${items.map(([k, v], i) => `<g data-tip="${esc(k)}: ${fmt(v)}"><rect x="0" y="${i * h}" width="${W}" height="${h}" fill="transparent"/><text x="${lw - 10}" y="${i * h + 20}" text-anchor="end" font-size="13">${esc(k)}</text><path d="M${lw} ${i * h + 7}h${Math.max(0, (w * v) / m - 4)}q4 0 4 4v8q0 4 -4 4h-${Math.max(0, (w * v) / m - 4)}z" fill="#1f6fb2" ${v ? "" : 'opacity="0"'}/><text x="${lw + (w * v) / m + 8}" y="${i * h + 20}" font-size="13">${fmt(v)}</text></g>`).join("")}<line x1="${lw}" x2="${lw}" y1="0" y2="${items.length * h}" stroke="#9db9cb"/></svg>`;
}

const page = (t, lead, ...els) => { const m = $("#main"); m.innerHTML = `<h1>${t}</h1><p class="lead">${lead}</p>`; els.forEach((e) => (typeof e === "string" ? m.insertAdjacentHTML("beforeend", e) : m.append(e))); };
const list = (id, t, lead, rows, f) => () => page(t, lead, table(id, rows, COLS[id], f));

const V = {
  overview: ["概要", () => {
    const s = D.stats, core = D.parameter_registry.filter((p) => p["使用論文"] === "000; 001"), ev = Object.fromEntries(count(core, "データ区分"));
    const maj = count(D.paper_registry, "大分類").sort((a, b) => b[1] - a[1]);
    const prog = maj.map(([k]) => { const r = D.paper_registry.filter((p) => p["大分類"] === k); return [k, r.reduce((a, p) => a + p["進捗率"], 0) / r.length]; });
    const g = D.gates, gk = Object.keys(g[0]).slice(1);
    page("研究全体の概要", "第000論文は、すべての個別研究を統合する最終論文である。現在のv0.1は初期仮説として凍結し、仮定パラメータを個別研究の結果で置き換えていく。",
      `<div class="card kpi">${[["総論文数", s["総論文数"]], ["完了", s["完了論文数"]], ["執筆中(作業稿)", s["執筆中論文数"]], ["平均進捗率", (s["平均進捗率"] * 100).toFixed(1) + "%"], ["実証・確認済みパラメータ", s["実データ・確認済み(A,B)"]], ["仮定・未確認パラメータ", s["仮定(C)"] + s["未確認(F)"]], ["第000論文へ反映済み", `${s["第000論文へ反映済み"]} / ${s["第000論文のパラメータ数"]}`], ["未解決課題", s["未解決課題数"]]].map(([k, v]) => `<div><b>${v}</b><span>${k}</span></div>`).join("")}</div>
      <div class="grid"><section class="card"><h2>分野別の論文数</h2>${bars(maj)}</section><section class="card"><h2>第000論文 72パラメータの根拠区分</h2>${bars(Object.entries(D.class_ja).map(([k, v]) => [v, ev[k] || 0]))}</section>
      <section class="card"><h2>分野別の平均進捗率</h2>${bars(prog, { fmt: (v) => Math.round(v * 100) + "%", max: 1 })}</section><section class="card"><h2>進捗の関門</h2><table><thead><tr><th style="padding:6px 10px">関門</th>${g.map((r) => `<th style="padding:6px 10px">${r["論文ID"]}</th>`).join("")}</tr></thead><tbody>${gk.map((k) => `<tr><td>${k}</td>${g.map((r) => `<td>${r[k] ? "済" : "未"}</td>`).join("")}</tr>`).join("")}</tbody></table><p class="muted">進捗率は、成果物の有無で判定した「済」の割合。未着手の研究は0%。</p></section></div>`);
  }],
  papers: ["論文", list("papers", "論文一覧", "題名を選ぶと、本文、PDF、コード、実験結果、関連研究に進める。未着手の研究は暫定案であり、確定した計画ではない。", D.paper_registry, ["大分類", "研究ステータス", "研究優先度"])],
  roadmap: ["ロードマップ", () => {
    const depth = {}, f = (i) => (depth[i] ??= Math.max(0, ...String(P[i]["依存論文"]).split("; ").filter(Boolean).map((d) => f(d) + 1)));
    const r = D.paper_registry.filter((p) => !["000"].includes(p["論文ID"])), cols = [];
    r.forEach((p) => (cols[f(p["論文ID"])] ??= []).push(p));
    const o = { "最高": 0, "高": 1, "中": 2, "低": 3 };
    page("研究ロードマップ", "着手の前提となる依存の深さで段階に分けた。段階が同じ研究は並行して進められる。日程は定めていない。",
      `<div class="grid" style="grid-template-columns:repeat(auto-fit,minmax(250px,1fr))">${cols.map((c, i) => `<section class="card"><h2>第${i + 1}段階(${c.length}件)</h2>${c.sort((a, b) => o[a["研究優先度"]] - o[b["研究優先度"]]).map((p) => `<p style="margin:0 0 8px">${plink(p["論文ID"])} ${esc(p["日本語タイトル"].split(" ― ")[0])} ${["最高", "高"].includes(p["研究優先度"]) ? `<span class="tag part">優先度 ${p["研究優先度"]}</span>` : ""}</p>`).join("")}</section>`).join("")}<section class="card"><h2>最終統合</h2><p>${plink("000")} 個別研究の結果を反映して改訂する</p></section></div>`);
  }],
  graph: ["依存関係", () => {
    const depth = {}, f = (i) => (depth[i] ??= Math.max(0, ...String(P[i]["依存論文"]).split("; ").filter(Boolean).map((d) => f(d) + 1)));
    const nodes = D.paper_registry.filter((p) => p["論文ID"] !== "000").map((p) => p["論文ID"]), cols = [];
    nodes.forEach((i) => (cols[f(i)] ??= []).push(i));
    const pos = {}, W = 1180, hh = 27, H = Math.max(...cols.map((c) => c.length)) * hh + 30, dx = (W - 170) / cols.length;
    for (let k = 1; k < cols.length; k++) { const y = (i) => { const d = String(P[i]["依存論文"]).split("; ").filter(Boolean).map((j) => cols[f(j)].indexOf(j) / cols[f(j)].length); return d.reduce((a, b) => a + b, 0) / d.length; }; cols[k].sort((a, b) => y(a) - y(b)); }
    cols.forEach((c, x) => c.forEach((i, y) => (pos[i] = [20 + x * dx, 20 + (y + 0.5) * ((H - 30) / c.length)])));
    pos["000"] = [W - 60, H / 2];
    const e = D.dependency_registry.filter((d) => d["依存の種類"] !== "凍結版の参照");
    page("論文の依存関係", "実線は研究着手の前提、薄い線は第000論文への反復更新。番号に触れると関係する線だけが濃くなり、選ぶと詳細を開く。",
      `<div class="card"><svg viewBox="0 0 ${W} ${H}" id="g" role="img" aria-label="依存関係グラフ">${e.map((d) => { const [a, b] = [d["入力元論文"], d["出力先論文"]], [x1, y1] = pos[a], [x2, y2] = pos[b], it = d["依存の種類"] === "反復更新"; return `<path data-a="${a}" data-b="${b}" d="M${x1 + 40} ${y1}C${(x1 + x2) / 2 + 30} ${y1} ${(x1 + x2) / 2} ${y2} ${x2} ${y2}" fill="none" stroke="${it ? "#cfe3ef" : "#5b86a5"}" stroke-width="${it ? 0.8 : 1.4}"/>`; }).join("")}${Object.entries(pos).map(([i, [x, y]]) => `<a href="#paper/${i}" data-n="${i}" data-tip="${i} ${esc(P[i]["日本語タイトル"])}"><rect x="${x}" y="${y - 10}" width="40" height="20" rx="4" fill="${i === "000" ? "#0b2545" : i === "001" ? "#1f6fb2" : "#dff1fa"}" stroke="#8fbcd5"/><text x="${x + 20}" y="${y + 4.5}" text-anchor="middle" font-size="12" style="fill:${["000", "001"].includes(i) ? "#fff" : "#15324f"}">${i}</text></a>`).join("")}</svg></div>`);
    const g = $("#g"), hl = (n) => g.querySelectorAll("path").forEach((p) => (p.style.opacity = !n || p.dataset.a === n || p.dataset.b === n ? 1 : 0.12));
    g.querySelectorAll("a").forEach((a) => { a.onmouseenter = a.onfocus = () => hl(a.dataset.n); a.onmouseleave = a.onblur = () => hl(); });
    $("#main").append(table("deps", D.dependency_registry, ["入力元論文", "出力先論文", "受け渡す変数", "依存内容", "依存の種類", "必須依存か", "検証状態"], ["依存の種類"]));
  }],
  parameters: ["パラメータ", list("parameters", "パラメータ管理", "区分は A 実データ、B 確認済み文献、C 仮定、D 導出、E 実験による推定、F 未確認情報。上限と下限は探索範囲であり信頼区間ではない。", D.parameter_registry, ["データ区分", "使用論文", "研究優先度", "検証ステータス"])],
  hypotheses: ["仮説", list("hypotheses", "仮説の検証状況", "「支持」はモデルと仮定の範囲での判定であり、現実の文明で実証されたという意味ではない。", D.hypothesis_registry, ["現在の状態", "関連論文"])],
  algorithms: ["アルゴリズム", list("algorithms", "アルゴリズム一覧", "実装とテストの場所。", D.algorithm_registry, ["使用論文"])],
  data: ["データ", list("data", "データソース一覧", "出典、年度、ライセンス、加工方法。", D.dataset_registry, ["ライセンス"])],
  experiments: ["実験", list("experiments", "数値実験一覧", "合成データの実験は、実在のインフラを表さない。", D.experiment_registry, ["論文", "使用モデル"])],
  literature: ["文献", list("literature", "参考文献", "DOIを照合した文献。「書誌のみ」は実在だけを確認し、内容は確認していない。", D.literature_registry, ["確認状況", "領域", "引用論文"])],
  issues: ["課題", list("issues", "未解決課題", "第000論文の課題は既知の検証候補であり、実装上の誤りと断定したものではない。", D.issue_registry, ["重要度", "発見元論文", "状態"])],
};

function paper(i) {
  const p = P[i];
  if (!p) return page("論文が見つかりません", `番号 ${esc(i)} は登録されていません。<a href="#papers">論文一覧へ戻る</a>`);
  const ex = D.experiment_registry.filter((e) => e["論文"] === i), hy = D.hypothesis_registry.filter((h) => h["関連論文"] === i), pr = D.parameter_registry.filter((x) => x["検証担当論文"] === i);
  const row = (k, v) => `<dt>${k}</dt><dd>${v}</dd>`, t = (k) => row(k, esc(p[k]) || "なし");
  page(`${i} ${esc(p["日本語タイトル"])}`, esc(p["英語タイトル"]), `<div class="grid"><section class="card"><h2>成果物</h2><dl>${row("本文", file(p["論文ファイル"], "Markdown"))}${row("PDF", file(p["PDF"], "PDFを開く"))}${row("コード", String(p["コード"]).split("; ").filter(Boolean).map((x) => file(x)).join("<br>") || "なし")}${row("実験結果", ex.map((e) => file(e["保存先"], `${e["実験ID"]} ${e["研究目的"]}`)).join("<br>") || "なし")}${row("データ", esc(p["データ"]) || "なし")}</dl></section>
  <section class="card"><h2>状態</h2><dl>${row("ステータス", tag(p["研究ステータス"]))}${row("進捗率", Math.round(p["進捗率"] * 100) + "%")}${["旧論文ID", "研究優先度", "技術的難易度", "データ取得難易度", "査読状態", "テスト状態", "現在のバージョン", "更新日"].map(t).join("")}${row("文献", `${p["参考文献数"]}件(本文確認 ${p["原文確認済み文献数"]}、抄録確認 ${p["抄録確認文献数"]})`)}</dl></section></div>
  <div class="grid"><section class="card"><h2>研究内容</h2><dl>${["研究目的", "Research Question", "研究仮説", "期待される成果", "主な使用理論", "必要データ", "未解決課題", "次回作業"].map(t).join("")}</dl></section><section class="card"><h2>関連研究</h2><dl>${row("依存", ids(p["依存論文"]))}${row("後続", ids(p["後続論文"]))}${t("第000論文への影響")}${row("検証を担当するパラメータ", pr.map((x) => `${esc(x["日本語名称"])}(${x["データ区分"]})`).join("、") || "なし")}</dl></section></div>`, hy.length ? `<section class="card"><h2>仮説</h2>${hy.map((h) => `<p>${esc(h["仮説ID"])} ${tag(h["現在の状態"])} ${esc(h["仮説内容"])}</p>`).join("")}</section>` : "");
}

function route() {
  const [k, a] = decodeURIComponent(location.hash.slice(1) || "overview").split("/");
  $("#nav").innerHTML = Object.entries(V).map(([i, [n]]) => `<a href="#${i}"${i === k || (k === "paper" && i === "papers") ? ' aria-current="page"' : ""}>${n}</a>`).join("");
  $("#tip").hidden = true;
  k === "paper" ? paper(a) : (V[k] || V.overview)[1]();
  window.scrollTo(0, 0);
}
document.addEventListener("mousemove", (e) => { const t = e.target.closest?.("[data-tip]"), b = $("#tip"); b.hidden = !t; if (t) { b.textContent = t.dataset.tip; b.style.left = Math.min(e.clientX + 14, innerWidth - b.offsetWidth - 8) + "px"; b.style.top = Math.min(e.clientY + 16, innerHeight - b.offsetHeight - 8) + "px"; } });
$("#foot").textContent = `更新日 ${D.meta.updated} / 生成: scripts/build_management.py / 正本: management/research_registry.yaml ほか`;
addEventListener("hashchange", route);
route();
