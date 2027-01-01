/* Shared progressive-enhancement script for RTrans Quarto reports.
 *
 * Enhancements are DOM-only: no network access, no external libraries.
 * All values rendered into controls come from the already-rendered report
 * (so server-side redaction is preserved for table exports and captions).
 */
(function () {
  "use strict";

  function byId(id) {
    return document.getElementById(id);
  }

  function el(tag, className, text) {
    var node = document.createElement(tag);
    if (className) node.className = className;
    if (text !== undefined && text !== null) node.textContent = String(text);
    return node;
  }

  function cleanText(value) {
    return String(value === undefined || value === null ? "" : value)
      .replace(/\u00a0/g, " ")
      .replace(/\s+/g, " ")
      .trim();
  }

  function readLabels() {
    var box = byId("rtrans-report-i18n");
    var d = box ? box.dataset : {};
    return {
      summary: d.labelSummary || "Summary report",
      model: d.labelModel || "Model report",
      models: d.labelModels || "Models",
      modelLabel: d.labelModelLabel || "Model",
      organism: d.labelOrganism || "Organism",
      slug: d.labelSlug || "Slug",
      sections: d.labelSections || "Sections",
      tables: d.labelTables || "Tables",
      figures: d.labelFigures || "Figures",
      filterPlaceholder: d.labelFilterPlaceholder || "Filter rows…",
      filterLabel: d.labelFilterLabel || "Filter table rows",
      exportCsv: d.labelExportCsv || "Export CSV",
      rows: d.labelRows || "rows",
      noRows: d.labelNoRows || "No matching rows",
      backToTop: d.labelBackToTop || "Back to top",
      close: d.labelClose || "Close",
      openFigure: d.labelOpenFigure || "Open figure",
      localMode: d.labelLocalMode || "Local mode",
      redacted: d.labelRedacted || "Redacted",
      navLabel: d.labelNavLabel || "Report sections"
    };
  }

  function reportLocale() {
    var meta = byId("rtrans-locale-meta");
    var loc = (meta && meta.dataset.locale) || document.documentElement.lang || "en";
    loc = String(loc).toLowerCase();
    return loc || "en";
  }

  function formatInt(value, locale) {
    var n = Number(value);
    if (!isFinite(n)) return String(value);
    try {
      return n.toLocaleString(locale || undefined);
    } catch (err) {
      return String(n);
    }
  }

  function directSections(main) {
    var out = [];
    var children = main.children || [];
    for (var i = 0; i < children.length; i += 1) {
      if (children[i].tagName === "SECTION" && children[i].classList.contains("level2")) {
        out.push(children[i]);
      }
    }
    return out;
  }

  function headingText(section) {
    var heading = null;
    for (var i = 0; i < section.children.length; i += 1) {
      if (section.children[i].tagName === "H2") {
        heading = section.children[i];
        break;
      }
    }
    if (!heading) return "";
    var clone = heading.cloneNode(true);
    var anchors = clone.querySelectorAll(".anchorjs-link");
    for (var j = 0; j < anchors.length; j += 1) anchors[j].parentNode.removeChild(anchors[j]);
    return cleanText(clone.textContent);
  }

  function initHero(main, labels) {
    var header = byId("title-block-header");
    if (!header) return;
    var ctx = byId("rtrans-report-context");
    var kind = (ctx && ctx.dataset.reportKind === "model") ? "model" : "summary";
    var titleNode = header.querySelector("h1.title");
    var titleWrap = header.querySelector(".quarto-title") || header;

    var top = el("div", "rt-hero-top");
    top.appendChild(el("span", "rt-hero-eyebrow", "RTrans · " + (kind === "model" ? labels.model : labels.summary)));
    var localeMeta = byId("rtrans-locale-meta");
    if (localeMeta && localeMeta.dataset.locale) {
      top.appendChild(el("span", "rt-badge", String(localeMeta.dataset.locale).toUpperCase()));
    }
    if (titleNode && titleNode.parentNode) {
      titleNode.parentNode.insertBefore(top, titleNode);
    } else {
      titleWrap.insertBefore(top, titleWrap.firstChild);
    }

    var badges = el("div", "rt-hero-badges");
    if (kind === "model" && ctx) {
      if (ctx.dataset.model) badges.appendChild(el("span", "rt-badge", ctx.dataset.model));
      if (ctx.dataset.slug && ctx.dataset.slug !== ctx.dataset.model) {
        badges.appendChild(el("span", "rt-badge", labels.slug + ": " + ctx.dataset.slug));
      }
      if (ctx.dataset.organism) badges.appendChild(el("span", "rt-badge", ctx.dataset.organism));
    }
    var redactionMeta = byId("rtrans-redaction-meta");
    var redactionStatus = redactionMeta ? String(redactionMeta.dataset.redactionStatus || "") : "";
    if (redactionMeta) {
      var isRedacted = redactionStatus && redactionStatus !== "disabled" && redactionStatus !== "off" && redactionStatus !== "none";
      badges.appendChild(el(
        "span",
        "rt-badge " + (isRedacted ? "rt-badge--warn" : "rt-badge--ok"),
        isRedacted ? labels.redacted : labels.localMode
      ));
    }
    if (badges.childNodes.length) {
      if (titleNode && titleNode.parentNode === titleWrap) {
        titleNode.parentNode.insertBefore(badges, titleNode.nextSibling);
      } else {
        titleWrap.appendChild(badges);
      }
    }

    var sections = directSections(main);
    var tableCount = main.querySelectorAll("table").length;
    var figureCount = main.querySelectorAll("img.rtrans-fig, .cell-output-display img, figure img").length;
    var locale = reportLocale();
    var kpis = [];
    if (kind === "model" && ctx) {
      kpis.push({ label: labels.modelLabel, value: ctx.dataset.model || ctx.dataset.slug || "—" });
      kpis.push({ label: labels.organism, value: ctx.dataset.organism || "—" });
    } else if (ctx) {
      var modelCount = Number(ctx.dataset.modelCount || 0);
      kpis.push({ label: labels.models, value: isFinite(modelCount) ? formatInt(modelCount, locale) : "—" });
    }
    kpis.push({ label: labels.sections, value: formatInt(sections.length, locale) });
    kpis.push({ label: labels.tables, value: formatInt(tableCount, locale) });
    kpis.push({ label: labels.figures, value: formatInt(figureCount, locale) });

    var grid = el("div", "rt-kpi-grid");
    for (var i = 0; i < kpis.length; i += 1) {
      var card = el("div", "rt-kpi");
      var value = el("div", "rt-kpi-value", kpis[i].value);
      value.title = kpis[i].value;
      card.appendChild(value);
      card.appendChild(el("div", "rt-kpi-label", kpis[i].label));
      grid.appendChild(card);
    }
    header.appendChild(grid);
  }

  function initJumpNav(main, labels) {
    var sections = directSections(main);
    if (!sections.length) return;
    var header = byId("title-block-header");
    var nav = el("nav", "rt-jump-nav");
    nav.id = "rt-jump-nav";
    nav.setAttribute("aria-label", labels.navLabel);
    var links = [];
    for (var i = 0; i < sections.length; i += 1) {
      var sec = sections[i];
      if (!sec.id) sec.id = "rt-section-" + String(i + 1);
      var label = headingText(sec) || (String(i + 1));
      var link = el("a", "rt-jump-link", label);
      link.href = "#" + sec.id;
      link.title = label;
      nav.appendChild(link);
      links.push({ link: link, section: sec });
    }
    if (header && header.parentNode) {
      header.parentNode.insertBefore(nav, header.nextSibling);
    } else {
      main.insertBefore(nav, main.firstChild);
    }

    var ticking = false;
    function updateActive() {
      ticking = false;
      if (!links.length) return;
      var activeIndex = 0;
      var threshold = 130;
      for (var j = 0; j < links.length; j += 1) {
        var rect = links[j].section.getBoundingClientRect();
        if (rect.top <= threshold) activeIndex = j;
        else break;
      }
      for (var k = 0; k < links.length; k += 1) {
        links[k].link.classList.toggle("rt-active", k === activeIndex);
      }
    }
    function onScroll() {
      if (ticking) return;
      ticking = true;
      if (window.requestAnimationFrame) window.requestAnimationFrame(updateActive);
      else window.setTimeout(updateActive, 50);
    }
    window.addEventListener("scroll", onScroll, { passive: true });
    window.addEventListener("resize", onScroll, { passive: true });
    updateActive();
  }

  function parseNumberToken(text) {
    var s = cleanText(text);
    if (!s) return null;
    if (/^(?:na|n\/a|nan|—|–|-)$/i.test(s)) return null;
    s = s.replace(/%$/, "");
    if (!/^[-+]?\d+(?:[.,]\d+)?(?:[eE][-+]?\d+)?$/.test(s)) return null;
    var n = Number(s.replace(",", "."));
    return isFinite(n) ? n : null;
  }

  function isMissingToken(text) {
    var s = cleanText(text);
    return !s || /^(?:na|n\/a|nan|—|–|-)$/i.test(s);
  }

  function cellText(row, col) {
    var cell = row.children[col];
    return cell ? cleanText(cell.textContent) : "";
  }

  function csvCell(value) {
    var text = cleanText(value);
    if (/[",\r\n]/.test(text)) return '"' + text.replace(/"/g, '""') + '"';
    return text;
  }

  function slugify(value) {
    return String(value || "table")
      .toLowerCase()
      .replace(/[^a-z0-9]+/g, "_")
      .replace(/^_+|_+$/g, "")
      .slice(0, 60) || "table";
  }

  function downloadCsv(table, fallbackName) {
    var rows = [];
    var trs = table.querySelectorAll("tr");
    for (var i = 0; i < trs.length; i += 1) {
      var tr = trs[i];
      if (tr.classList.contains("rt-hidden")) continue;
      if (tr.closest && tr.closest("thead") && tr.querySelector("th") === null) continue;
      var cells = [];
      for (var j = 0; j < tr.children.length; j += 1) {
        var cell = tr.children[j];
        if (cell.tagName !== "TH" && cell.tagName !== "TD") continue;
        cells.push(csvCell(cell.textContent));
      }
      if (cells.length) rows.push(cells.join(","));
    }
    if (!rows.length) return;
    var caption = table.querySelector("caption");
    var name = caption ? slugify(caption.textContent) : slugify(fallbackName);
    var blob = new Blob(["\ufeff" + rows.join("\r\n") + "\r\n"], { type: "text/csv;charset=utf-8" });
    if (window.navigator && window.navigator.msSaveOrOpenBlob) {
      window.navigator.msSaveOrOpenBlob(blob, name + ".csv");
      return;
    }
    var url = URL.createObjectURL(blob);
    var a = document.createElement("a");
    a.href = url;
    a.download = name + ".csv";
    a.style.display = "none";
    document.body.appendChild(a);
    a.click();
    window.setTimeout(function () {
      document.body.removeChild(a);
      URL.revokeObjectURL(url);
    }, 100);
  }

  function enhanceTables(main, labels, locale) {
    var wraps = main.querySelectorAll(".table-wrap");
    for (var wi = 0; wi < wraps.length; wi += 1) {
      var wrap = wraps[wi];
      if (wrap.dataset.rtEnhanced === "1") continue;
      var table = wrap.querySelector("table");
      if (!table) continue;
      var rows = table.querySelectorAll("tbody > tr");
      if (!rows.length) continue;
      wrap.dataset.rtEnhanced = "1";

      var shell = el("div", "rt-table-shell");
      wrap.parentNode.insertBefore(shell, wrap);
      var toolbar = el("div", "rt-table-toolbar");
      shell.appendChild(toolbar);
      shell.appendChild(wrap);

      var emptyNote = el("div", "rt-empty-note rt-hidden", labels.noRows);
      var total = rows.length;
      var rowCount = el("span", "rt-row-count");

      var search = el("input", "rt-table-search");
      search.type = "search";
      search.placeholder = labels.filterPlaceholder;
      search.setAttribute("aria-label", labels.filterLabel);

      var exportBtn = el("button", "rt-export-btn", labels.exportCsv);
      exportBtn.type = "button";
      exportBtn.addEventListener("click", function (evt) {
        evt.preventDefault();
        var currentTable = evt.currentTarget.closest(".rt-table-shell").querySelector("table");
        if (currentTable) {
          var reportTitle = (byId("title-block-header") && byId("title-block-header").querySelector("h1.title"));
          downloadCsv(currentTable, (reportTitle ? reportTitle.textContent : "rtrans") + " table");
        }
      });

      toolbar.appendChild(search);
      toolbar.appendChild(exportBtn);
      toolbar.appendChild(rowCount);
      shell.appendChild(emptyNote);

      function updateCount() {
        var shown = 0;
        for (var r = 0; r < rows.length; r += 1) {
          if (!rows[r].classList.contains("rt-hidden")) shown += 1;
        }
        rowCount.textContent = shown === total
          ? formatInt(total, locale) + " " + labels.rows
          : formatInt(shown, locale) + " / " + formatInt(total, locale) + " " + labels.rows;
        emptyNote.classList.toggle("rt-hidden", shown !== 0);
      }

      search.addEventListener("input", function () {
        var terms = cleanText(search.value).toLowerCase().split(" ").filter(Boolean);
        for (var r = 0; r < rows.length; r += 1) {
          var text = cleanText(rows[r].textContent).toLowerCase();
          var match = true;
          for (var t = 0; t < terms.length; t += 1) {
            if (text.indexOf(terms[t]) === -1) {
              match = false;
              break;
            }
          }
          rows[r].classList.toggle("rt-hidden", !match);
        }
        updateCount();
      });

      var headers = table.querySelectorAll("thead th");
      var collator = null;
      try {
        collator = new Intl.Collator(locale || undefined, { numeric: true, sensitivity: "base" });
      } catch (err) {
        collator = null;
      }
      for (var hi = 0; hi < headers.length; hi += 1) {
        (function (th, col) {
          if (!cleanText(th.textContent)) return;
          th.classList.add("rt-sortable");
          th.tabIndex = 0;
          function sortColumn() {
            var tbody = table.tBodies[0];
            if (!tbody) return;
            var current = th.classList.contains("rt-sort-asc") ? "asc" :
              (th.classList.contains("rt-sort-desc") ? "desc" : null);
            var dir = current === "asc" ? "desc" : "asc";
            var numeric = true;
            var anyNumeric = false;
            var rowList = Array.prototype.slice.call(rows);
            for (var r = 0; r < rowList.length; r += 1) {
              var raw = cellText(rowList[r], col);
              if (isMissingToken(raw)) continue;
              var num = parseNumberToken(raw);
              if (num !== null) anyNumeric = true;
              else numeric = false;
            }
            numeric = numeric && anyNumeric;
            rowList.sort(function (a, b) {
              var av = cellText(a, col);
              var bv = cellText(b, col);
              var am = isMissingToken(av);
              var bm = isMissingToken(bv);
              if (am && bm) return 0;
              if (am) return 1;
              if (bm) return -1;
              var cmp;
              if (numeric) {
                var an = parseNumberToken(av);
                var bn = parseNumberToken(bv);
                cmp = (an === null ? 0 : an) - (bn === null ? 0 : bn);
                if (cmp === 0) cmp = collator ? collator.compare(av, bv) : (av < bv ? -1 : (av > bv ? 1 : 0));
              } else if (collator) {
                cmp = collator.compare(av, bv);
              } else {
                cmp = av < bv ? -1 : (av > bv ? 1 : 0);
              }
              return dir === "asc" ? cmp : -cmp;
            });
            for (var r = 0; r < rowList.length; r += 1) tbody.appendChild(rowList[r]);
            for (var h = 0; h < headers.length; h += 1) {
              headers[h].classList.remove("rt-sort-asc", "rt-sort-desc");
              if (headers[h].setAttribute) headers[h].setAttribute("aria-sort", "none");
            }
            th.classList.add(dir === "asc" ? "rt-sort-asc" : "rt-sort-desc");
            if (th.setAttribute) th.setAttribute("aria-sort", dir === "asc" ? "ascending" : "descending");
          }
          th.addEventListener("click", sortColumn);
          th.addEventListener("keydown", function (evt) {
            if (evt.key === "Enter" || evt.key === " ") {
              evt.preventDefault();
              sortColumn();
            }
          });
        })(headers[hi], hi);
      }
      updateCount();
    }
  }

  function initLightbox(main, labels) {
    var images = main.querySelectorAll("img.rtrans-fig, .cell-output-display img, figure img");
    if (!images.length) return;
    var overlay = null;
    var overlayImg = null;
    var overlayCaption = null;
    var closeBtn = null;
    var lastFocus = null;

    function ensureOverlay() {
      if (overlay) return;
      overlay = el("div", "rt-lightbox");
      overlay.setAttribute("role", "dialog");
      overlay.setAttribute("aria-modal", "true");
      closeBtn = el("button", "rt-lightbox-close", "×");
      closeBtn.type = "button";
      closeBtn.setAttribute("aria-label", labels.close);
      overlayImg = el("img", "rt-lightbox-img");
      overlayCaption = el("div", "rt-lightbox-caption");
      overlay.appendChild(closeBtn);
      overlay.appendChild(overlayImg);
      overlay.appendChild(overlayCaption);
      document.body.appendChild(overlay);
      closeBtn.addEventListener("click", closeLightbox);
      overlay.addEventListener("click", function (evt) {
        if (evt.target === overlay) closeLightbox();
      });
      document.addEventListener("keydown", function (evt) {
        if (evt.key === "Escape" && overlay.classList.contains("rt-open")) closeLightbox();
      });
    }

    function openLightbox(img) {
      ensureOverlay();
      lastFocus = document.activeElement;
      overlayImg.src = img.currentSrc || img.src;
      overlayImg.alt = img.alt || "";
      var cap = "";
      var figure = img.closest ? img.closest("figure") : null;
      if (figure) {
        var figcap = figure.querySelector("figcaption");
        if (figcap) cap = cleanText(figcap.textContent);
      }
      if (!cap && img.alt) cap = img.alt;
      overlayCaption.textContent = cap;
      overlayCaption.style.display = cap ? "block" : "none";
      overlay.classList.add("rt-open");
      closeBtn.focus();
    }

    function closeLightbox() {
      if (!overlay) return;
      overlay.classList.remove("rt-open");
      overlayImg.removeAttribute("src");
      if (lastFocus && typeof lastFocus.focus === "function") lastFocus.focus();
    }

    for (var i = 0; i < images.length; i += 1) {
      (function (img) {
        if (img.dataset.rtZoom === "1") return;
        img.dataset.rtZoom = "1";
        img.classList.add("rt-zoomable");
        img.tabIndex = 0;
        img.setAttribute("role", "button");
        img.setAttribute("aria-label", labels.openFigure + (img.alt ? ": " + img.alt : ""));
        img.addEventListener("click", function (evt) {
          evt.preventDefault();
          openLightbox(img);
        });
        img.addEventListener("keydown", function (evt) {
          if (evt.key === "Enter" || evt.key === " ") {
            evt.preventDefault();
            openLightbox(img);
          }
        });
      })(images[i]);
    }
  }

  function initBackToTop(labels) {
    var btn = el("button", "rt-to-top", "↑");
    btn.type = "button";
    btn.setAttribute("aria-label", labels.backToTop);
    btn.title = labels.backToTop;
    document.body.appendChild(btn);
    function update() {
      if (window.scrollY > 420) btn.classList.add("rt-visible");
      else btn.classList.remove("rt-visible");
    }
    btn.addEventListener("click", function () {
      var reduce = window.matchMedia && window.matchMedia("(prefers-reduced-motion: reduce)").matches;
      window.scrollTo({ top: 0, behavior: reduce ? "auto" : "smooth" });
    });
    window.addEventListener("scroll", update, { passive: true });
    update();
  }

  function init() {
    var main = document.querySelector("main.content") || document.querySelector("main") || document.body;
    if (!main) return;
    var labels = readLabels();
    var locale = reportLocale();
    initHero(main, labels);
    initJumpNav(main, labels);
    enhanceTables(main, labels, locale);
    initLightbox(main, labels);
    initBackToTop(labels);
    document.documentElement.classList.add("rt-report-ready");
  }

  if (document.readyState === "loading") {
    document.addEventListener("DOMContentLoaded", init);
  } else {
    init();
  }
})();
