/* MetaboCatalyst docs: version menu, version banner and light/dark toggle.

   The site on GitHub Pages is laid out as
       <root>/dev/  <root>/0.2/  <root>/stable/  <root>/versions.json
   versions.json (written by tools/docs/update_versions.py) is a list of
       {"version": "0.2", "name": "0.2 (stable)", "url": "stable/", "preferred": true}
   with url relative to <root>. This page's own folder is found from the docs-version meta tag
   (or "stable"), which gives <root> without hard-coding the site's address. */
(function () {
  "use strict";

  function ready(fn) {
    if (document.readyState !== "loading") fn();
    else document.addEventListener("DOMContentLoaded", fn);
  }

  /* ---------- light / dark toggle ---------- */
  function currentTheme() {
    var set = document.documentElement.getAttribute("data-theme");
    if (set) return set;
    return window.matchMedia && window.matchMedia("(prefers-color-scheme: dark)").matches ? "dark" : "light";
  }

  function addThemeToggle() {
    var host = document.querySelector(".wy-side-nav-search");
    if (!host) return;
    var btn = document.createElement("button");
    btn.type = "button";
    btn.className = "mc-theme-toggle";
    function label() {
      btn.textContent = currentTheme() === "dark" ? "☀ Light mode" : "☾ Dark mode";
    }
    btn.addEventListener("click", function () {
      var next = currentTheme() === "dark" ? "light" : "dark";
      document.documentElement.setAttribute("data-theme", next);
      try { localStorage.setItem("mc-theme", next); } catch (e) {}
      label();
    });
    label();
    host.appendChild(btn);
  }

  /* ---------- versions ---------- */
  function locate() {
    var meta = document.querySelector('meta[name="docs-version"]');
    var own = meta ? meta.getAttribute("content") : null;
    var path = window.location.pathname;
    var candidates = [own, "stable"].filter(Boolean);
    for (var i = 0; i < candidates.length; i++) {
      var marker = "/" + candidates[i] + "/";
      var at = path.lastIndexOf(marker);
      if (at !== -1) {
        return { folder: candidates[i], own: own, root: path.slice(0, at + 1), page: path.slice(at + marker.length) };
      }
    }
    return null;
  }

  function el(tag, attrs, text) {
    var e = document.createElement(tag);
    for (var k in attrs) if (Object.prototype.hasOwnProperty.call(attrs, k)) e.setAttribute(k, attrs[k]);
    if (text) e.textContent = text;
    return e;
  }

  /* Go to the same page in another version, or that version's home page if the page isn't there. */
  function switchTo(root, url, page, evt) {
    evt.preventDefault();
    var target = root + url + page;
    var home = root + url;
    if (!page) { window.location.href = home; return; }
    fetch(target, { method: "HEAD" })
      .then(function (r) { window.location.href = r.ok ? target : home; })
      .catch(function () { window.location.href = home; });
  }

  function addBanner(here, versions, preferred) {
    var content = document.querySelector(".rst-content [role='main']") || document.querySelector(".rst-content");
    if (!content || !preferred || here.folder === "stable") return;
    var mine = versions.filter(function (v) { return v.version === here.own; })[0];
    if (mine && mine.preferred) return;
    var banner = el("div", { "class": "mc-version-banner", role: "note" });
    var link = el("a", { href: here.root + preferred.url + here.page }, "the stable version (" + preferred.version + ")");
    link.addEventListener("click", function (e) { switchTo(here.root, preferred.url, here.page, e); });
    banner.appendChild(document.createTextNode(
      here.own === "dev"
        ? "You are reading the development version, built from the main branch. For the latest release, see "
        : "You are reading the documentation for an older version, " + here.own + ". For the latest release, see "));
    banner.appendChild(link);
    banner.appendChild(document.createTextNode("."));
    content.insertBefore(banner, content.firstChild);
  }

  function addVersionMenu() {
    var box = document.querySelector(".mc-versions");
    var here = locate();
    if (!box || !here) return;   // e.g. a local build opened from disk: no menu
    fetch(here.root + "versions.json", { cache: "no-cache" })
      .then(function (r) { if (!r.ok) throw new Error(r.status); return r.json(); })
      .then(function (versions) {
        if (!Array.isArray(versions) || !versions.length) return;
        var list = box.querySelector(".mc-versions-list");
        var preferred = versions.filter(function (v) { return v.preferred; })[0];
        versions.forEach(function (v) {
          var dd = el("dd");
          var isCurrent = here.folder === "stable" ? v.preferred : v.version === here.own;
          if (isCurrent) dd.className = "mc-current";
          var a = el("a", { href: here.root + v.url + here.page }, v.name || v.version);
          a.addEventListener("click", function (e) { switchTo(here.root, v.url, here.page, e); });
          dd.appendChild(a);
          list.appendChild(dd);
        });
        var cur = box.querySelector(".mc-versions-current");
        if (cur) cur.textContent = "v: " + (here.folder === "stable" && preferred ? "stable (" + preferred.version + ")" : here.own);
        box.hidden = false;
        addBanner(here, versions, preferred);
      })
      .catch(function () { /* versions.json unavailable: keep the menu hidden */ });
  }

  ready(function () {
    addThemeToggle();
    addVersionMenu();
  });
})();
