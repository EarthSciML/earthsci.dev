// Site-wide behaviour: theme toggle, dismissable menus, sidebar on phones.
(function () {
  "use strict";
  var KEY = "esml-theme";
  var root = document.documentElement;
  function current() { return root.getAttribute("data-theme") || "system"; }
  function apply(mode) {
    if (mode === "system") root.removeAttribute("data-theme");
    else root.setAttribute("data-theme", mode);
    try { if (mode === "system") localStorage.removeItem(KEY); else localStorage.setItem(KEY, mode); } catch (e) {}
    sync();
    document.dispatchEvent(new CustomEvent("esml:themechange", { detail: { mode: mode } }));
  }
  function sync() {
    var mode = current();
    document.querySelectorAll("[data-theme-toggle]").forEach(function (b) {
      b.dataset.mode = mode;
      b.setAttribute("aria-label", "Color theme: " + mode + ". Change theme.");
      b.title = "Theme: " + mode;
    });
  }
  document.addEventListener("click", function (e) {
    var b = e.target.closest("[data-theme-toggle]");
    if (b) apply({ system: "light", light: "dark", dark: "system" }[current()]);
    // Close open menus when clicking outside them.
    document.querySelectorAll("details[data-dismiss][open]").forEach(function (d) {
      if (!d.contains(e.target)) d.open = false;
    });
  });
  document.addEventListener("keydown", function (e) {
    if (e.key !== "Escape") return;
    document.querySelectorAll("details[data-dismiss][open]").forEach(function (d) { d.open = false; });
  });
  // The page sidebar is a <details>: always open on wide screens, collapsed
  // on phones.
  var mq = window.matchMedia("(max-width: 780px)");
  function side() { document.querySelectorAll("[data-side]").forEach(function (d) { d.open = !mq.matches; }); }
  if (mq.addEventListener) mq.addEventListener("change", side);
  // The sidebar tree is cached per section at build time; mark this page.
  function here() {
    var path = location.pathname.replace(/index\.html$/, "");
    document.querySelectorAll("[data-side-nav] a").forEach(function (a) {
      if (a.getAttribute("href") !== path) return;
      a.setAttribute("aria-current", "page");
      // Scroll only the sidebar (not the page) so a deep link is in view.
      var box = a.closest(".doc-side");
      if (box && box.scrollHeight > box.clientHeight) box.scrollTop = Math.max(0, a.offsetTop - box.clientHeight / 2);
    });
  }
  function boot() { sync(); side(); here(); }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", boot);
  else boot();
})();
