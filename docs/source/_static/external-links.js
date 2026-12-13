// Open every link that leaves this documentation (GitHub, the EPICC builder,
// tool websites, ...) in a new window or tab. Links between pages of the
// documentation open in place. reStructuredText has no way to set a link's
// target, so this adds it in the HTML pages.
document.addEventListener("DOMContentLoaded", function () {
  document.querySelectorAll("a[href]").forEach(function (a) {
    if (/^https?:$/.test(a.protocol) && a.host !== window.location.host) {
      a.target = "_blank";
      a.rel = "noopener";
    }
  });
});
