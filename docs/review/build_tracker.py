"""Build the eveHap review tracker page from TASKS.md.

Usage: build_tracker.py TASKS.md STATUS.json OUT.html
STATUS.json maps task id -> "done" | "in-progress"; anything absent is open.
"""

import html
import json
import re
import sys
from pathlib import Path
from typing import Any

tasks_path, status_path, out_path = (Path(p) for p in sys.argv[1:4])
status = json.loads(status_path.read_text()) if status_path.exists() else {}

TASK = re.compile(r"^- \[[ x]\] \*\*([A-Z]\d+)\*\* (.*?)(?: _\((.*)\)_)?\s*$")
cats: list[dict[str, Any]] = []
cur: dict[str, Any] | None = None
task: dict[str, Any] | None = None
for line in tasks_path.read_text().splitlines():
    if line.startswith("## ") and re.match(r"## [A-Z]\. ", line):
        cur = {"key": line[3], "title": line[6:].replace(" (P0)", ""), "tasks": []}
        cats.append(cur)
        task = None
    elif line.startswith("## "):
        cur, task = None, None
    elif cur is not None and (m := TASK.match(line)):
        task = {"id": m[1], "title": m[2], "who": m[3] or "", "body": []}
        cur["tasks"].append(task)
    elif cur is not None and task is not None and line.startswith("  "):
        task["body"].append(line.strip())


def fmt(text: str) -> str:
    text = html.escape(text, quote=False)
    text = re.sub(r"`([^`]+)`", r"<code>\1</code>", text)
    return re.sub(r"\*\*([^*]+)\*\*", r"<strong>\1</strong>", text)


LABEL = {"done": "Done", "in-progress": "In progress", "open": "Open"}
total = sum(len(c["tasks"]) for c in cats)
done = sum(1 for c in cats for t in c["tasks"] if status.get(t["id"]) == "done")

rows, nav = [], []
for c in cats:
    n_done = sum(1 for t in c["tasks"] if status.get(t["id"]) == "done")
    nav.append(
        f'<a href="#cat-{c["key"].lower()}"><b>{c["key"]}</b> {html.escape(c["title"])}'
        f' <span class="n">{n_done}/{len(c["tasks"])}</span></a>'
    )
    rows.append(
        f'<section id="cat-{c["key"].lower()}"><h2><span class="k">{c["key"]}</span> '
        f'{html.escape(c["title"])} <span class="n">{n_done} of {len(c["tasks"])} done</span></h2>'
    )
    for t in c["tasks"]:
        st = status.get(t["id"], "open")
        who = t["who"]
        verified = "reviewer-verified" in who
        ev = "verified" if verified else ("suspected" if "suspected" in who else "")
        ev_html = f'<span class="ev {ev}">{ev}</span>' if ev else ""
        lead = '<span class="ev lead">lead reproduced</span>' if "lead reproduced" in who else ""
        reviewers = html.escape(who.split(";")[0])
        rows.append(
            f'<details class="t {st}" data-status="{st}"><summary>'
            f'<span class="id">{t["id"]}</span><span class="ti">{fmt(t["title"])}</span>'
            f'<span class="meta">{ev_html}{lead}<span class="st {st}">{LABEL[st]}</span></span>'
            f'</summary><p class="who">{reviewers}</p><p>{fmt(" ".join(t["body"]))}</p></details>'
        )
    rows.append("</section>")

page = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>eveHap Review Tracker</title>
<link href="https://fonts.googleapis.com/css2?family=IBM+Plex+Sans:wght@400;500;600&family=IBM+Plex+Mono:wght@400;500&display=swap" rel="stylesheet">
<style>
/* Layout: one reading column; category index on top, then task rows that open for detail. */
:root {{
  --bg: #f6f7f5; --panel: #ffffff; --ink: #1b2422; --muted: #5d6b67; --line: #d9dfdb;
  --accent: #0f6b5c; --ok: #1f7a3d; --warn: #9a6200; --crit: #a8321f;
  --body: "IBM Plex Sans", system-ui, sans-serif; --mono: "IBM Plex Mono", ui-monospace, monospace;
}}
@media (prefers-color-scheme: dark) {{
  :root:not([data-theme="light"]) {{
    --bg: #131917; --panel: #1b2321; --ink: #e4ebe8; --muted: #97a6a1; --line: #2e3a37;
    --accent: #5cc4b0; --ok: #6fcf8d; --warn: #e0a84a; --crit: #f08a78; color-scheme: dark;
  }}
}}
:root[data-theme="dark"] {{
  --bg: #131917; --panel: #1b2321; --ink: #e4ebe8; --muted: #97a6a1; --line: #2e3a37;
  --accent: #5cc4b0; --ok: #6fcf8d; --warn: #e0a84a; --crit: #f08a78; color-scheme: dark;
}}
* {{ box-sizing: border-box; }}
body {{ margin: 0; background: var(--bg); color: var(--ink); font: 15px/1.5 var(--body); }}
main {{ max-width: 920px; margin: 0 auto; padding: 32px 16px 64px; display: flex; flex-direction: column; gap: 24px; }}
h1 {{ font-size: 26px; font-weight: 600; margin: 0; text-wrap: balance; }}
header p {{ margin: 6px 0 0; color: var(--muted); max-width: 65ch; }}
.bar {{ height: 8px; background: var(--line); border-radius: 4px; overflow: hidden; margin-top: 14px; }}
.bar i {{ display: block; height: 100%; background: var(--ok); width: {100 * done / max(total, 1):.1f}%; }}
.count {{ font-variant-numeric: tabular-nums; color: var(--muted); margin-top: 6px; font-size: 13px; }}
nav {{ display: flex; flex-wrap: wrap; gap: 8px; }}
nav a {{ text-decoration: none; color: var(--ink); background: var(--panel); border: 1px solid var(--line);
  border-radius: 6px; padding: 5px 10px; font-size: 13px; }}
nav a b {{ color: var(--accent); font-family: var(--mono); }}
nav a:focus-visible, summary:focus-visible, button:focus-visible {{ outline: 2px solid var(--accent); outline-offset: 2px; }}
.n {{ color: var(--muted); font-size: 12px; font-weight: 400; font-variant-numeric: tabular-nums; }}
.filters {{ display: flex; gap: 8px; flex-wrap: wrap; }}
button {{ font: inherit; font-size: 13px; color: var(--ink); background: var(--panel); border: 1px solid var(--line);
  border-radius: 6px; padding: 5px 12px; cursor: pointer; }}
button[aria-pressed="true"] {{ border-color: var(--accent); color: var(--accent); font-weight: 500; }}
section {{ display: flex; flex-direction: column; gap: 6px; }}
h2 {{ font-size: 17px; font-weight: 600; margin: 8px 0 4px; display: flex; gap: 10px; align-items: baseline; flex-wrap: wrap; }}
h2 .k {{ font-family: var(--mono); color: var(--accent); }}
details.t {{ background: var(--panel); border: 1px solid var(--line); border-left: 4px solid var(--crit); border-radius: 6px; }}
details.t.in-progress {{ border-left-color: var(--warn); }}
details.t.done {{ border-left-color: var(--ok); }}
details.t.done .ti {{ color: var(--muted); }}
summary {{ display: flex; gap: 12px; align-items: baseline; padding: 9px 12px; cursor: pointer; list-style: none; flex-wrap: wrap; }}
summary::-webkit-details-marker {{ display: none; }}
.id {{ font-family: var(--mono); font-weight: 500; min-width: 3.2ch; color: var(--accent); }}
.ti {{ flex: 1 1 320px; min-width: 0; }}
.meta {{ display: flex; gap: 6px; flex-wrap: wrap; align-items: center; }}
.ev, .st {{ font-size: 11px; padding: 1px 7px; border-radius: 10px; border: 1px solid var(--line); color: var(--muted); white-space: nowrap; }}
.ev.lead {{ color: var(--accent); border-color: var(--accent); }}
.st.open {{ color: var(--crit); border-color: var(--crit); }}
.st.in-progress {{ color: var(--warn); border-color: var(--warn); }}
.st.done {{ color: var(--ok); border-color: var(--ok); }}
details p {{ margin: 0; padding: 0 12px 10px calc(12px + 3.2ch + 12px); max-width: 78ch; overflow-wrap: anywhere; }}
details p.who {{ color: var(--muted); font-size: 13px; padding-bottom: 4px; }}
code {{ font-family: var(--mono); font-size: 0.88em; background: var(--bg); padding: 0 3px; border-radius: 3px; }}
@media (max-width: 480px) {{ details p {{ padding-left: 12px; }} }}
</style>
</head>
<body>
<main>
<header>
<h1>eveHap Review Tracker</h1>
<p>Merged findings from five independent reviewers on 2026-12-02, against v0.1.1 (<code>01b3117</code>).
The source list is <code>TASKS.md</code> in the repository; full reports are in <code>docs/review/2026-12-02/</code>.
Target release: 1.0.0.</p>
<div class="bar" role="img" aria-label="{done} of {total} tasks done"><i></i></div>
<div class="count">{done} of {total} tasks done</div>
</header>
<nav aria-label="Categories">{''.join(nav)}</nav>
<div class="filters" role="group" aria-label="Filter by status">
<button type="button" id="f-all" data-f="all" aria-pressed="true">All</button>
<button type="button" id="f-open" data-f="open" aria-pressed="false">Open</button>
<button type="button" id="f-progress" data-f="in-progress" aria-pressed="false">In progress</button>
<button type="button" id="f-done" data-f="done" aria-pressed="false">Done</button>
</div>
{''.join(rows)}
</main>
<script>
document.querySelectorAll('.filters button').forEach(function (b) {{
  b.addEventListener('click', function () {{
    document.querySelectorAll('.filters button').forEach(function (o) {{ o.setAttribute('aria-pressed', String(o === b)); }});
    var f = b.dataset.f;
    document.querySelectorAll('details.t').forEach(function (d) {{
      d.hidden = f !== 'all' && d.dataset.status !== f;
    }});
  }});
}});
</script>
</body>
</html>
"""
out_path.parent.mkdir(parents=True, exist_ok=True)
out_path.write_text(page)
print(f"{len(cats)} categories, {total} tasks, {done} done -> {out_path}")
