/*
 * A large, labelled light/dark switch placed just below the sidebar search box.
 * It drives Quarto's own color-scheme toggle (window.quartoToggleColorScheme),
 * so the reader's choice is remembered exactly as before. Light is the default.
 */
(function () {
  "use strict";

  function isDark() { return document.body.classList.contains("quarto-dark"); }

  function build() {
    if (typeof window.quartoToggleColorScheme !== "function") return; // no dark theme available
    const anchor = document.querySelector("#quarto-sidebar .sidebar-search") || document.querySelector("#quarto-sidebar .sidebar-header");
    if (!anchor || document.querySelector(".scheme-switch")) return;

    const wrap = document.createElement("div");
    wrap.className = "scheme-switch";
    wrap.innerHTML =
      '<span class="scheme-label scheme-light" aria-hidden="true">☀ Light</span>' +
      '<button type="button" class="scheme-track" role="switch" aria-label="Dark mode">' +
      '<span class="scheme-knob"></span></button>' +
      '<span class="scheme-label scheme-dark" aria-hidden="true">Dark ☾</span>';
    anchor.insertAdjacentElement("afterend", wrap);

    const btn = wrap.querySelector(".scheme-track");
    const sync = () => {
      const d = isDark();
      btn.setAttribute("aria-checked", d ? "true" : "false");
      wrap.classList.toggle("is-dark", d);
    };
    const flip = () => { window.quartoToggleColorScheme(); setTimeout(sync, 30); };
    btn.addEventListener("click", flip);
    wrap.querySelector(".scheme-light").addEventListener("click", () => { if (isDark()) flip(); });
    wrap.querySelector(".scheme-dark").addEventListener("click", () => { if (!isDark()) flip(); });
    sync();
    // stay in sync if the original toggle (e.g., in the mobile menu) is used
    new MutationObserver(sync).observe(document.body, { attributes: true, attributeFilter: ["class"] });
  }

  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", build); else build();
})();
