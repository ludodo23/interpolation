document.addEventListener("DOMContentLoaded", () => {
  const match = location.pathname.match(/^(.*\/)(en|fr)\/(.*)$/);
  if (!match) return;
  const target = match[2] === "en" ? "fr" : "en";
  const link = document.createElement("a");
  link.textContent = target.toUpperCase();
  link.lang = target;
  link.hreflang = target;
  link.href = match[1] + target + "/" + match[3] + location.search + location.hash.replace(/course-(en|fr)-/g, "course-" + target + "-").replace(/api-(fr-)?family-/g, target === "fr" ? "api-fr-family-" : "api-family-");
  link.setAttribute("aria-label", target === "fr" ? "Lire en français" : "Read in English");
  Object.assign(link.style, {position:"fixed", top:"8px", right:"12px", zIndex:"10000", background:"#fff", color:"#222", border:"1px solid #888", borderRadius:"4px", padding:"6px 12px"});
  document.body.appendChild(link);
});
