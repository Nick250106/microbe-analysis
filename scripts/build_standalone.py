#!/usr/bin/env python3
"""Bundle the dashboard HTML, CSS, JavaScript, SVG, and JSON into one file."""

import base64
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
DOCS = ROOT / "docs"
OUTPUT = ROOT / "microbiome-dashboard-standalone.html"


def read_json(name: str):
    return json.loads((DOCS / "data" / name).read_text(encoding="utf-8"))


def main() -> None:
    html = (DOCS / "index.html").read_text(encoding="utf-8")
    css = (DOCS / "styles.css").read_text(encoding="utf-8")
    javascript = (DOCS / "dashboard.js").read_text(encoding="utf-8")

    records = read_json("microbiome_data.json")
    phyla = read_json("phylum_composition.json")
    alpha = read_json("alpha_comparison.json")

    svg = (DOCS / "assets" / "ad-gut-brain.svg").read_bytes()
    svg_data_uri = "data:image/svg+xml;base64," + base64.b64encode(svg).decode("ascii")

    old_fetch = """      const [response,phylumResponse,alphaResponse]=await Promise.all([
        fetch("./data/microbiome_data.json"),
        fetch("./data/phylum_composition.json"),
        fetch("./data/alpha_comparison.json")
      ]);
      if (!response.ok) throw new Error(`無法讀取微生物數據 (HTTP ${response.status})。`);
      data=await response.json();
      if (!phylumResponse.ok) throw new Error(`無法讀取菌門組成數據 (HTTP ${phylumResponse.status})。`);
      phylumComposition=await phylumResponse.json();
      if (!Array.isArray(phylumComposition) || phylumComposition.some(item=>!item || typeof item.Taxa!=="string" || !Number.isFinite(Number(item.Percentage)))) {
        throw new Error("菌門組成數據格式不正確。");
      }
      if (!alphaResponse.ok) throw new Error(`無法讀取 alpha 多樣性比較數據 (HTTP ${alphaResponse.status})。`);
      alphaComparisons=await alphaResponse.json();
      if (!Array.isArray(alphaComparisons) || alphaComparisons.some(item=>!item || typeof item.Comparison!=="string" || !Number.isFinite(Number(item.AdjustedPValue)))) {
        throw new Error("Alpha 多樣性比較數據格式不正確。");
      }"""
    embedded_fetch = """      data=window.__MICROBIOME_DATA__.records;
      phylumComposition=window.__MICROBIOME_DATA__.phyla;
      alphaComparisons=window.__MICROBIOME_DATA__.alpha;
      if (!Array.isArray(phylumComposition) || phylumComposition.some(item=>!item || typeof item.Taxa!=="string" || !Number.isFinite(Number(item.Percentage)))) {
        throw new Error("菌門組成數據格式不正確。");
      }
      if (!Array.isArray(alphaComparisons) || alphaComparisons.some(item=>!item || typeof item.Comparison!=="string" || !Number.isFinite(Number(item.AdjustedPValue)))) {
        throw new Error("Alpha 多樣性比較數據格式不正確。");
      }"""
    if old_fetch not in javascript:
        raise SystemExit("Could not locate the external-fetch block in dashboard.js.")
    javascript = javascript.replace(old_fetch, embedded_fetch)

    embedded_data = json.dumps(
        {"records": records, "phyla": phyla, "alpha": alpha},
        ensure_ascii=False,
        separators=(",", ":"),
    ).replace("</", "<\\/")

    html = html.replace('<link rel="stylesheet" href="styles.css" />', f"<style>\n{css}\n</style>")
    html = html.replace('src="assets/ad-gut-brain.svg"', f'src="{svg_data_uri}"')
    html = html.replace(
        '<script src="dashboard.js"></script>',
        f'<script>window.__MICROBIOME_DATA__={embedded_data};</script>\n<script>\n{javascript}\n</script>',
    )

    OUTPUT.write_text(html, encoding="utf-8")
    print(f"Wrote standalone dashboard: {OUTPUT} ({OUTPUT.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
