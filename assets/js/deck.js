(function () {
  "use strict";

  const isPrint = /[?&](print-pdf|pdf)\b/i.test(window.location.search);
  const root = document.documentElement;
  const deckTitle = document.querySelector("#s01-cover .cover-title").textContent.trim();
  const menu = document.getElementById("deck-menu");
  const menuGrid = document.getElementById("menu-grid");
  const menuSearch = document.getElementById("menu-search");
  const menuEmpty = document.getElementById("menu-empty");
  const btnMenu = document.getElementById("btn-menu");
  const btnLabs = document.getElementById("btn-labs");
  let labsOnly = false;
  const btnFull = document.getElementById("btn-full");
  const menuClose = document.getElementById("menu-close");

  function updateCoverDate() {
    const dateEl = document.getElementById("cover-date");
    if (!dateEl) return;
    const now = new Date();
    const year = now.getFullYear();
    const month = String(now.getMonth() + 1).padStart(2, "0");
    const day = String(now.getDate()).padStart(2, "0");
    dateEl.textContent = `${year}年${month}月${day}日`;
    dateEl.setAttribute("datetime", `${year}-${month}-${day}`);
  }

  updateCoverDate();
  window.setInterval(updateCoverDate, 60 * 1000);

  if (isPrint) {
    document.body.classList.add("is-print-build");
  }

  const aliases = {
    "s10a-contig": "s10-assembly",
    "s16a-venn-groups": "s16-venn-group",
    "s29b-function-potential": "s29-function-readout",
    "calc-trim": "s08a-qc-purpose",
    "calc-yield": "s08a-qc-purpose",
    "calc-weighted": "s08-qc",
    "calc-window": "s10-assembly",
    "calc-cluster": "s13a-gene-catalog-example",
    "calc-fisher": "s25c-lefse-steps",
    "calc-ties": "s32b-correlation-demo",
    "s34-binning": "calc-network",
    "calc-bin": "calc-network",
    "s35-checkm": "calc-network",
    "calc-markers": "calc-network",
    "calc-quality": "calc-network",
    "s05-sequencing-process": "s02-three-questions",
    "s07-sequencing-analysis": "s02-three-questions",
    "s08-to-metagenomics": "s02-three-questions",
    "s04-sequencing-principle": "s06c-library-structure",
    "s06-sequencing-steps": "s06c-library-structure",
    "s06b-library-definition": "s06c-library-structure",
    "s06d-library-workflow-1": "s06c-library-structure",
    "s06e-library-workflow-2": "s06c-library-structure",
    "s06f-pcr": "s06c-library-structure",
    "s06g-pcr-free": "s06c-library-structure",
    "s06h-qubit": "s06c-library-structure",
    "s04b-read-fastq": "s07-fastq",
    "s03-objects": "s04-pipeline-map",
    "s05-reading-questions": "s04-pipeline-map",
    "s36-recap": "s04-pipeline-map",
    "s06-wetlab": "s08a-qc-purpose",
    "s08b-qc-read-trim": "s08a-qc-purpose",
    "s08c-host-removal": "s08a-qc-purpose",
    "s09-qc-limits": "s08a-qc-purpose",
    "s10a-kmer": "s10-assembly",
    "s10b-k-choice": "s10-assembly",
    "s10c-assembly-limits": "s10-assembly",
    "s11-n50": "s11a-n50-example",
    "s11c-gene-terms": "s12-gene-prediction",
    "s12a-prodigal-operation": "s12-gene-prediction",
    "s12b-rrna-trna": "s12-gene-prediction",
    "s12c-gene-level-overview": "s12-gene-prediction",
    "s13b-abundance-why": "s14-abundance",
    "s13c-length-normalization": "s14-abundance",
    "s13d-depth-normalization": "s14-abundance",
    "s13e-tpm-example": "s14-abundance",
    "s17b-gene-r": "s14-abundance",
    "s17c-species-overview": "s03-taxonomy",
    "s18-taxonomy-assignment": "s03-taxonomy",
    "s22-distances": "s21-ordination",
    "s25b-species-r": "calc-anosim",
    "s23-anosim-permanova": "calc-anosim",
    "s23a-anosim-design": "calc-anosim",
    "calc-counter": "s22-anova",
    "calc-spread": "calc-permanova",
    "s25c-function-overview": "s26-annotation",
    "s28-databases-2": "s26-annotation",
    "s29b-function-r": "s29-function-readout",
    "s33b-association-r": "s33-network",
    "s33c-binning-overview": "calc-network",
    "s35b-binning-tools": "calc-network",
    "s37-writing": "calc-network",
    "s38-checklist": "calc-network",
    "s40-appendix": "calc-network"
  };
  function redirectOldLink() {
    const from = location.hash.slice(2);
    if (Object.hasOwn(aliases, from)) location.replace("#/" + aliases[from]);
  }
  redirectOldLink();
  window.addEventListener("hashchange", redirectOldLink);

  const reader = document.getElementById("reader");
  const readerBody = reader.querySelector(".reader-body");
  const readerHeading = reader.querySelector("h2");
  reader.querySelector(".menu-close").addEventListener("click", () => reader.close());
  reader.addEventListener("click", (event) => {
    if (event.target === reader) reader.close();
    if (event.target.matches("img")) event.target.classList.toggle("enlarged");
  });
  reader.addEventListener("close", () => {
    readerBody.replaceChildren();
  });

  function useReadingMode() {
    document.querySelector(".slides").addEventListener("click", (event) => {
      if (event.altKey || Reveal.isOverview()) return;
      const button = event.target.closest(".plate, [data-reading], [data-picture]");
      if (!button) return;
      event.preventDefault();
      const topic = button.dataset.reading;
      reader.classList.toggle("picture", !topic);
      if (topic) {
        const article = document.getElementById("read-" + topic).content.cloneNode(true);
        const title = article.querySelector("h2");
        readerHeading.textContent = title.textContent;
        title.remove();
        readerBody.replaceChildren(article);
      } else {
        const figure = button.querySelector("img");
        const img = new Image();
        img.src = figure ? figure.src : button.dataset.picture;
        img.alt = figure ? figure.alt : button.textContent;
        readerHeading.textContent = img.alt;
        readerBody.replaceChildren(img);
      }
      reader.showModal();
      readerBody.scrollTo(0, 0);
    });
  }


  function slideAccent(slide) {
    if (!slide) return "#0b7772";
    const value = getComputedStyle(slide).getPropertyValue("--accent").trim();
    return value || "#0b7772";
  }

  function updateChrome(slide) {
    const accent = slideAccent(slide);
    root.style.setProperty("--current-accent", accent);
    document.body.classList.toggle("is-closing", slide && slide.classList.contains("closing"));
    document.body.classList.toggle("is-cover", slide && slide.id === "s01-cover");
    document.querySelectorAll(".menu-link").forEach((el) => {
      const current = Number(el.dataset.index) === Reveal.getIndices().h;
      el.classList.toggle("is-current", current);
      if (current) el.setAttribute("aria-current", "page");
      else el.removeAttribute("aria-current");
    });
  }

  function buildMenu(slides) {
    if (!menuGrid) return;
    const groups = new Map();
    slides.forEach((slide, index) => {
      const part = slide.dataset.part || "其他";
      const nav = slide.dataset.nav || slide.id;
      if (!groups.has(part)) groups.set(part, []);
      groups.get(part).push({ index, nav, id: slide.id });
    });
    const frag = document.createDocumentFragment();
    groups.forEach((items, part) => {
      const group = document.createElement("section");
      group.className = "menu-group";
      group.style.setProperty("--group-accent", getComputedStyle(slides[items[0].index]).getPropertyValue("--accent-deep") || "#0b7772");
      group.style.setProperty("--group-tint", getComputedStyle(slides[items[0].index]).getPropertyValue("--accent-soft") || "#d7ebe5");
      const heading = document.createElement("h3");
      heading.textContent = part;
      group.appendChild(heading);
      items.forEach((item) => {
        const link = document.createElement("button");
        link.type = "button";
        link.className = "menu-link" + (slides[item.index].classList.contains("wb-page") ? " menu-lab" : "");
        link.dataset.index = String(item.index);
        link.dataset.slideId = item.id;
        link.innerHTML = '<span class="num">' + String(item.index + 1).padStart(2, "0") + '</span><span>' + escapeHtml(item.nav) + '</span>';
        link.addEventListener("click", () => {
          if (Reveal.isOverview()) Reveal.toggleOverview(false);
          Reveal.slide(item.index);
          closeMenu();
        });
        group.appendChild(link);
      });
      frag.appendChild(group);
    });
    menuGrid.appendChild(frag);
    const terms = slides.map(slide => {
      const aliases = [];
      if (/^calc-(shannon|anova)$/.test(slide.id) || slide.id==="s22-anova")
        aliases.push("α 多样性 α多样性 alpha diversity alpha多样性 阿尔法多样性");
      if (/^calc-(beta|pcoa|stress|anosim|permanova)$/.test(slide.id) || slide.id==="s21a-phylogeny" || slide.id==="s22-anova" || slide.id==="s20b-beta")
        aliases.push("β 多样性 β多样性 beta diversity beta多样性 贝塔多样性");
      return [slide.dataset.nav, slide.dataset.part, slide.textContent, ...aliases].join(" ").toLowerCase();
    });
    menuSearch.addEventListener("input", () => {
      const query = menuSearch.value.trim().toLowerCase();
      for (const link of menuGrid.querySelectorAll(".menu-link")) {
        link.hidden = (labsOnly && !link.classList.contains("menu-lab")) || !terms[link.dataset.index].includes(query);
      }
      for (const group of menuGrid.children) {
        group.hidden = !group.querySelector(".menu-link:not([hidden])");
      }
      menuEmpty.hidden = !!menuGrid.querySelector(".menu-link:not([hidden])");
      menu.querySelector(".menu-panel").scrollTop = 0;
    });
  }

  function escapeHtml(value) {
    return String(value).replace(/[&<>"']/g, (ch) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" }[ch]));
  }

  let lastFocusedBeforeMenu = null;

  function openMenu(onlyLabs = false) {
    if (!menu) return;
    labsOnly = onlyLabs;
    menu.querySelector("#menu-title").textContent = labsOnly ? "演算表" : "课件目录";
    menu.querySelector(".eyebrow").textContent = labsOnly
      ? menuGrid.querySelectorAll(".menu-lab").length + " 个演算示例"
      : deckTitle + " · " + Reveal.getSlides().length + " 页";
    menuSearch.dispatchEvent(new Event("input"));
    lastFocusedBeforeMenu = document.activeElement;
    document.querySelector(".reveal").inert = true;
    menu.classList.add("is-open");
    menu.setAttribute("aria-hidden", "false");
    if (btnMenu) btnMenu.setAttribute("aria-expanded", "true");
    const current = menu.querySelector(".menu-link.is-current:not([hidden])") ||
      [...menuGrid.querySelectorAll(".menu-link:not([hidden])")].find(el => Number(el.dataset.index) >= Reveal.getIndices().h) ||
      menu.querySelector(".menu-link:not([hidden])");
    if (current) {
      current.focus({ preventScroll: true });
      current.scrollIntoView({ block: "center" });
    }
  }

  function closeMenu() {
    if (!menu) return;
    labsOnly = false;
    document.querySelector(".reveal").inert = false;
    if (btnMenu) btnMenu.setAttribute("aria-expanded", "false");
    const previousSlide = lastFocusedBeforeMenu?.closest(".slides > section");
    const target = previousSlide && previousSlide !== Reveal.getCurrentSlide()
      ? btnMenu : lastFocusedBeforeMenu;
    target?.focus({ preventScroll: true });
    if (menu.contains(document.activeElement)) btnMenu.focus({ preventScroll: true });
    menu.classList.remove("is-open");
    menu.setAttribute("aria-hidden", "true");
    if (menuSearch.value) {
      menuSearch.value = "";
      menuSearch.dispatchEvent(new Event("input"));
    }
  }

  function toggleMenu() {
    if (!menu) return;
    if (menu.classList.contains("is-open")) closeMenu();
    else openMenu();
  }

  if (btnMenu) {
    btnMenu.addEventListener("click", (event) => {
      event.stopPropagation();
      toggleMenu();
    });
  }
  if (menuClose) menuClose.addEventListener("click", closeMenu);
  btnLabs.addEventListener("click", () => openMenu(true));
  if (menu) {
    menu.addEventListener("click", (event) => {
      if (event.target === menu) closeMenu();
    });
  }

  window.addEventListener("keydown", (event) => {
    if (reader.open) {
      event.stopImmediatePropagation();
      if (event.key === "Escape") {event.preventDefault(); reader.close();}
      return;
    }
    if (event.target.closest?.(".wb-surface input") && !(event.ctrlKey || event.metaKey)) {
      if (event.key === "Escape") { event.preventDefault(); event.target.blur(); event.stopImmediatePropagation(); }
      return;
    }
    if ((event.ctrlKey || event.metaKey) && event.shiftKey && event.key.toLowerCase() === "f") {
      event.preventDefault();
      event.stopImmediatePropagation();
      if (!menu.classList.contains("is-open")) openMenu();
      menu.querySelector(".menu-panel").scrollTop = 0;
      menuSearch.focus();
      menuSearch.select();
      return;
    }
    if (event.key === "Escape" && menu && menu.classList.contains("is-open")) {
      event.preventDefault();
      event.stopImmediatePropagation();
      closeMenu();
      return;
    }
    if ((event.key === "m" || event.key === "M") && !event.ctrlKey && !event.metaKey && !event.altKey) {
      const tag = (event.target && event.target.tagName) || "";
      if (tag !== "INPUT" && tag !== "TEXTAREA") {
        event.preventDefault();
        event.stopImmediatePropagation();
        toggleMenu();
      }
    }
    if (menu.classList.contains("is-open")) {
      event.stopImmediatePropagation();
      if (event.isComposing) return;
      if (event.target === menuSearch && (event.key === "Enter" || event.key === "ArrowDown")) {
        event.preventDefault();
        const result = menuGrid.querySelector(".menu-link:not([hidden])");
        if (event.key === "Enter") result?.click();
        else result?.focus();
        return;
      }
      const items = [...menu.querySelectorAll("input, button:not([hidden])")];
      const i = items.indexOf(menu.contains(document.activeElement)
        ? document.activeElement : menu.querySelector(".menu-link.is-current"));
      if (event.key === "ArrowDown" || event.key === "ArrowUp" || event.key === "Tab") {
        event.preventDefault();
        const backwards = event.key === "ArrowUp" || (event.key === "Tab" && event.shiftKey);
        items[(i + (backwards ? -1 : 1) + items.length) % items.length].focus();
      }
    }
  }, true);

  function updateFullscreenLabel() {
    if (!btnFull) return;
    const isFull = Boolean(document.fullscreenElement);
    btnFull.lastElementChild.textContent = isFull ? "退出全屏" : "全屏";
    btnFull.title = isFull ? "退出全屏（Esc）" : "切换全屏（F）";
  }

  if (btnFull) {
    btnFull.addEventListener("click", async () => {
      try {
        if (!document.fullscreenElement) await document.documentElement.requestFullscreen();
        else await document.exitFullscreen();
      } catch (err) {
        // Fullscreen may be blocked in embedded previews; keyboard F still works in supported browsers.
        btnFull.title = "当前环境不允许全屏，可按 F 重试";
      }
    });
    document.addEventListener("fullscreenchange", updateFullscreenLabel);
  }

  function addJumpHandlers() {
    document.querySelectorAll("[data-jump]").forEach((node) => {
      node.addEventListener("click", (event) => {
        const targetId = node.getAttribute("data-jump");
        const slides = Reveal.getSlides();
        const index = slides.findIndex((slide) => slide.id === targetId);
        if (index >= 0) {
          event.preventDefault();
          event.stopPropagation();
          Reveal.slide(index);
        }
      });
    });
  }

  function initCorrelationDemo() {
    const demo = document.getElementById("corr-demo");
    if (!demo) return;
    const input = demo.querySelector("#corr-demo-input");
    const output = demo.querySelector("#corr-demo-output");
    const detail = demo.querySelector("#corr-demo-detail");
    const progress = demo.querySelector("#corr-demo-progress");
    const rows = [...input.querySelectorAll("tbody tr")].map((row) => ({
      element: row,
      name: row.querySelector("th").textContent.trim(),
      kind: row.dataset.demoKind,
      values: [...row.querySelectorAll("td")].map((cell) => Number(cell.textContent.trim()))
    }));
    const taxa = rows.filter((row) => row.kind === "taxon" && !row.name.startsWith("其他"));
    const metrics = rows.filter((row) => row.kind === "metric").map((row) => ({
      ...row,
      name: row.name.replace(/（模拟值）$/, "")
    }));
    const samples = [...input.querySelectorAll("thead th")].slice(1).map((cell) => cell.textContent.trim());
    const tasks = taxa.flatMap((taxon, ti) => metrics.map((metric, mi) => ({ taxon, metric, ti, mi })));
    const computed = new Set();
    let timer = null;

    output.innerHTML = "<thead><tr><th>类群</th>" + metrics.map((m) => `<th>${escapeHtml(m.name)}</th>`).join("") + "</tr></thead><tbody>" +
      taxa.map((taxon, ti) => `<tr><th>${escapeHtml(taxon.name.replace(/ \(%\)$/, ""))}</th>${metrics.map((metric, mi) => `<td><button type="button" data-corr-cell="${ti},${mi}" aria-label="${escapeHtml(taxon.name)} 与 ${escapeHtml(metric.name)} 的 Spearman 相关"></button></td>`).join("")}</tr>`).join("") + "</tbody>";

    function ranks(values) {
      const ordered = values.map((value, index) => ({ value, index })).sort((a, b) => a.value - b.value);
      const result = Array(values.length);
      for (let start = 0; start < ordered.length;) {
        let end = start + 1;
        while (end < ordered.length && ordered[end].value === ordered[start].value) end++;
        const average = (start + 1 + end) / 2;
        for (let i = start; i < end; i++) result[ordered[i].index] = average;
        start = end;
      }
      return result;
    }

    function pearson(x, y) {
      const meanX = x.reduce((sum, value) => sum + value, 0) / x.length;
      const meanY = y.reduce((sum, value) => sum + value, 0) / y.length;
      let numerator = 0, squareX = 0, squareY = 0;
      for (let i = 0; i < x.length; i++) {
        const dx = x[i] - meanX, dy = y[i] - meanY;
        numerator += dx * dy;
        squareX += dx * dx;
        squareY += dy * dy;
      }
      return numerator / Math.sqrt(squareX * squareY);
    }

    function exactP(rankX, rankY, observed) {
      const work = rankY.slice();
      let extreme = 0, total = 0;
      function visit(index) {
        if (index === work.length) {
          if (Math.abs(pearson(rankX, work)) >= Math.abs(observed) - 1e-10) extreme++;
          total++;
          return;
        }
        for (let j = index; j < work.length; j++) {
          [work[index], work[j]] = [work[j], work[index]];
          visit(index + 1);
          [work[index], work[j]] = [work[j], work[index]];
        }
      }
      visit(0);
      return { p: extreme / total, extreme, total };
    }

    function statistics(taxon, metric) {
      const rankX = ranks(taxon.values), rankY = ranks(metric.values);
      const differences = rankX.map((value, index) => value - rankY[index]);
      const sumSquares = differences.reduce((sum, value) => sum + value * value, 0);
      const rho = pearson(rankX, rankY);
      const permutation = exactP(rankX, rankY, rho);
      return { rankX, rankY, differences, sumSquares, rho, ...permutation };
    }

    function heatColor(value) {
      const end = value >= 0 ? [213, 83, 66] : [57, 119, 174];
      const amount = Math.min(1, Math.abs(value));
      const rgb = end.map((channel) => Math.round(255 + (channel - 255) * amount));
      return `rgb(${rgb.join(",")})`;
    }

    function render(index) {
      const task = tasks[index];
      if (!task) return;
      const { taxon, metric, ti, mi } = task;
      const result = statistics(taxon, metric);
      const cell = output.querySelector(`[data-corr-cell="${ti},${mi}"]`);
      const symbol = result.p < 0.01 ? "**" : result.p < 0.05 ? "*" : "";
      cell.textContent = result.rho.toFixed(2) + symbol;
      cell.parentElement.style.backgroundColor = heatColor(result.rho);
      cell.parentElement.title = `${taxon.name} × ${metric.name}，ρ=${result.rho.toFixed(2)}，p=${result.p.toFixed(3)}`;
      cell.dataset.done = "true";
      output.querySelectorAll("td.is-current").forEach((node) => node.classList.remove("is-current"));
      cell.parentElement.classList.add("is-current");
      computed.add(index);
      progress.textContent = `${computed.size} / ${tasks.length} 格已计算`;
      input.querySelectorAll("tbody tr").forEach((row) => row.classList.remove("is-used"));
      taxon.element.classList.add("is-used");
      metric.element.classList.add("is-used");
      const fmt = (arr) => arr.map((v) => Number.isInteger(v) ? String(v) : v.toFixed(1)).join(", ");
      detail.innerHTML = `<strong>${escapeHtml(taxon.name)} × ${escapeHtml(metric.name)}</strong><br>` +
        `样本：${samples.join("，")}<br>` +
        `丰度原值：${fmt(taxon.values)}；指标原值：${fmt(metric.values)}<br>` +
        `秩 X：${fmt(result.rankX)}；秩 Y：${fmt(result.rankY)}<br>` +
        `d=秩X−秩Y：${fmt(result.differences)}；Σd²=${result.sumSquares}<br>` +
        `<span class="calc-formula">ρ=1−6Σd²/[n(n²−1)]=1−6×${result.sumSquares}/[5×24]=${result.rho.toFixed(2)}</span>` +
        `双侧精确置换 p=${result.extreme}/${result.total}=${result.p.toFixed(3)}${symbol ? `，${symbol}（按原图阈值）` : "，未达 p&lt;0.05"}`;
    }

    function stop() {
      if (timer) window.clearInterval(timer);
      timer = null;
      const play = demo.querySelector('[data-corr-action="play"]');
      if (play) play.textContent = "播放计算";
    }

    function step() {
      const next = tasks.findIndex((_, index) => !computed.has(index));
      if (next < 0) { stop(); return; }
      render(next);
      if (computed.size === tasks.length) stop();
    }

    demo.querySelector('[data-corr-action="step"]').addEventListener("click", step);
    demo.querySelector('[data-corr-action="play"]').addEventListener("click", () => {
      if (timer) { stop(); return; }
      if (computed.size === tasks.length) {
        computed.clear();
        output.querySelectorAll("[data-corr-cell]").forEach((cell) => {
          cell.textContent = "";
          delete cell.dataset.done;
          cell.parentElement.style.backgroundColor = "";
        });
        progress.textContent = `0 / ${tasks.length} 格已计算`;
      }
      demo.querySelector('[data-corr-action="play"]').textContent = "暂停";
      timer = window.setInterval(step, 850);
    });
    demo.querySelector('[data-corr-action="reset"]').addEventListener("click", () => {
      stop();
      computed.clear();
      output.querySelectorAll("[data-corr-cell]").forEach((cell) => {
        cell.textContent = "";
        delete cell.dataset.done;
        cell.parentElement.style.backgroundColor = "";
      });
      output.querySelectorAll("td.is-current").forEach((node) => node.classList.remove("is-current"));
      input.querySelectorAll("tbody tr").forEach((row) => row.classList.remove("is-used"));
      progress.textContent = `0 / ${tasks.length} 格已计算`;
      detail.textContent = "按“单步”或“播放计算”，从 Cupriavidus × CRP 开始。";
    });
    output.addEventListener("click", (event) => {
      const button = event.target.closest("[data-corr-cell]");
      if (!button) return;
      const [ti, mi] = button.dataset.corrCell.split(",").map(Number);
      render(ti * metrics.length + mi);
    });
    Reveal.on("slidechanged", (event) => {
      if (event.currentSlide.id !== "s32b-correlation-demo") stop();
    });
  }

  // Reflow the same slides and keep the current index when rotating a phone.
  const portrait = matchMedia("(max-aspect-ratio: 4/5)");
  function canvasSize() {
    return portrait.matches && !isPrint
      ? { width: 800, height: 1490 }
      : { width: 1600, height: 900 };
  }

  function initialize() {
    Reveal.initialize({
      ...canvasSize(),
      margin: 0.025,
      minScale: 0.1,
      maxScale: 2.2,
      center: false,
      hash: true,
      history: false,
      controls: true,
      controlsTutorial: false,
      progress: true,
      slideNumber: false,
      transition: "fade",
      transitionSpeed: "fast",
      backgroundTransition: "fade",
      scrollActivationWidth: 0,
      pdfMaxPagesPerSlide: 1,
      pdfSeparateFragments: false,
      pdfPageHeightOffset: 0,
      autoPlayMedia: false,
      overview: true,
      touch: true,
      keyboard: true,
      keyboardCondition: () => !reader.open && !menu.classList.contains("is-open") && !/INPUT|TEXTAREA/.test(document.activeElement.tagName),
      help: true,
      viewDistance: 3,
      mobileViewDistance: 3,
      plugins: [window.RevealZoom].filter(Boolean)
    }).then(() => {
      const slides = Reveal.getSlides();
      const total = slides.length;
      slides.forEach((slide, index) => {
        const folio = slide.querySelector('.folio-num');
        if (folio) folio.textContent = `${String(index + 1).padStart(2, '0')} / ${String(total).padStart(2, '0')}`;
      });
      const menuEyebrow = menu?.querySelector('.eyebrow');
      if (menuEyebrow) menuEyebrow.textContent = `${deckTitle} · ${total} 页`;
      Reveal.registerKeyboardShortcut("Ctrl + Shift + F", "搜索课件");
      buildMenu(slides);
      initCorrelationDemo();
      document.getElementById("btn-map").addEventListener("click", () => {
        if (Reveal.isOverview()) Reveal.toggleOverview(false);
        Reveal.slide(slides.findIndex(slide => slide.id === "s04-pipeline-map"));
      });
      addJumpHandlers();
      updateChrome(Reveal.getCurrentSlide());
      updateFullscreenLabel();
      useReadingMode();
      portrait.addEventListener("change", () => Reveal.configure(canvasSize()));
      if (!isPrint) {
        Reveal.on("slidechanged", (event) => updateChrome(event.currentSlide));
        Reveal.on("ready", (event) => updateChrome(event.currentSlide));
      }
      document.body.classList.add("deck-ready");
    }).catch((err) => {
      console.error("Reveal initialization failed:", err);
      document.body.classList.add("deck-error");
    });
  }

  if (document.readyState === "loading") {
    document.addEventListener("DOMContentLoaded", initialize);
  } else {
    initialize();
  }
})();
